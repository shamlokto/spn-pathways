#!/usr/bin/env python3
"""Shard 3 compound structure fetcher (mol-zerg-3).

Covers sorted data/raw/compounds_meta.json keys indices [440:660],
skipping any compound already present in data/chem_structures.json.

Outputs:
  - data/raw/kegg/zerg_structures_shard_3.json
  - data/raw/kegg/mol/Cxxxxx.mol (fallback for compounds without PubChem SMILES)
"""

from __future__ import annotations

import glob
import json
import os
import re
import sys
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Dict, List, Optional, Tuple

ROOT = Path("/Users/shamlokto/.gemini/antigravity/scratch/spn-pathways")
META_PATH = ROOT / "data" / "raw" / "compounds_meta.json"
CHEM_PATH = ROOT / "data" / "chem_structures.json"
COMPOUNDS_DIR = ROOT / "data" / "raw" / "kegg" / "compounds"
MOL_DIR = ROOT / "data" / "raw" / "kegg" / "mol"
OUT_PATH = ROOT / "data" / "raw" / "kegg" / "zerg_structures_shard_3.json"

SLICE_START = 440
SLICE_END = 660
PUBCHEM_CHUNK = 100
KEGG_SLEEP_SEC = 1.55
PUBCHEM_SLEEP_SEC = 0.25
USER_AGENT = "spn-pathways-mol-zerg-3/1.0 (Streptococcus pneumoniae D39 pathway studio)"


def atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp", dir=str(path.parent))
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(text)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp_name, path)
    except BaseException:
        try:
            os.unlink(tmp_name)
        except OSError:
            pass
        raise


def atomic_write_json(path: Path, data: object) -> None:
    atomic_write_text(path, json.dumps(data, indent=2, sort_keys=True) + "\n")


def parse_kegg_dblinks(target_ids: set[str]) -> Dict[str, Dict[str, Optional[object]]]:
    """Parse PubChem SID and ChEBI ID from cached KEGG flatfile DBLINKS sections."""
    parsed: Dict[str, Dict[str, Optional[object]]] = {}
    for txt_path in sorted(glob.glob(str(COMPOUNDS_DIR / "*.txt"))):
        text = Path(txt_path).read_text(encoding="utf-8", errors="replace")
        for block in text.split("\n///"):
            entry_m = re.search(r"^ENTRY\s+(C\d{5})\b", block, re.M)
            if not entry_m:
                continue
            cpd_id = entry_m.group(1)
            if cpd_id not in target_ids:
                continue
            sid: Optional[int] = None
            chebi: Optional[str] = None
            in_dblinks = False
            for line in block.splitlines():
                if not line:
                    continue
                if not line[0].isspace():
                    in_dblinks = line.startswith("DBLINKS")
                    content = line[len("DBLINKS"):].strip() if in_dblinks else ""
                elif in_dblinks:
                    content = line.strip()
                else:
                    continue
                if not content:
                    continue
                if content.startswith("PubChem:"):
                    m = re.search(r"PubChem:\s*(\d+)", content)
                    if m:
                        sid = int(m.group(1))
                elif content.startswith("ChEBI:"):
                    m = re.search(r"ChEBI:\s*(\d+)", content)
                    if m:
                        chebi = f"CHEBI:{m.group(1)}"
            parsed[cpd_id] = {"sid": sid, "chebi": chebi}
    return parsed


def http_request(
    url: str,
    data: Optional[bytes] = None,
    timeout: int = 30,
    retries: int = 3,
    accept_404: bool = False,
) -> Tuple[int, str]:
    headers = {"User-Agent": USER_AGENT}
    if data is not None:
        headers["Content-Type"] = "application/x-www-form-urlencoded"
    last_err: Optional[BaseException] = None
    for attempt in range(1, retries + 1):
        req = urllib.request.Request(url, data=data, headers=headers, method="POST" if data is not None else "GET")
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.status, resp.read().decode("utf-8", errors="replace")
        except urllib.error.HTTPError as e:
            body = e.read().decode("utf-8", errors="replace")
            if accept_404 and e.code == 404:
                return 404, body
            if e.code in (429, 500, 502, 503, 504) and attempt < retries:
                backoff = min(10.0, 1.5 * (2 ** (attempt - 1)))
                print(f"  [retry {attempt}/{retries}] HTTP {e.code} for {url}; sleeping {backoff:.1f}s", file=sys.stderr)
                time.sleep(backoff)
                last_err = e
                continue
            raise
        except (urllib.error.URLError, TimeoutError, OSError) as e:
            last_err = e
            if attempt < retries:
                backoff = min(10.0, 1.5 * (2 ** (attempt - 1)))
                print(f"  [retry {attempt}/{retries}] {e} for {url}; sleeping {backoff:.1f}s", file=sys.stderr)
                time.sleep(backoff)
                continue
            raise
    assert last_err is not None
    raise last_err


def chunked(items: List[int], size: int) -> List[List[int]]:
    return [items[i : i + size] for i in range(0, len(items), size)]


def fetch_sids_to_cids(sids: List[int]) -> Dict[int, List[int]]:
    url = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/substance/sid/cids/JSON"
    mapping: Dict[int, List[int]] = {}
    unique_sids = sorted(set(sids))
    chunks = chunked(unique_sids, PUBCHEM_CHUNK)
    for idx, batch in enumerate(chunks, 1):
        if idx > 1:
            time.sleep(PUBCHEM_SLEEP_SEC)
        payload = urllib.parse.urlencode({"sid": ",".join(str(s) for s in batch)}).encode("utf-8")
        status, body = http_request(url, data=payload, timeout=45, retries=3, accept_404=True)
        print(f"  Step A batch {idx}/{len(chunks)} ({len(batch)} SIDs) -> HTTP {status}")
        if status == 404:
            continue
        doc = json.loads(body)
        for info in doc.get("InformationList", {}).get("Information", []):
            sid = info.get("SID")
            cids = info.get("CID") or []
            if isinstance(sid, int) and isinstance(cids, list):
                mapping[sid] = [int(c) for c in cids if isinstance(c, int) and c > 0]
    return mapping


def fetch_cids_to_smiles(cids: List[int]) -> Dict[int, str]:
    url = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/property/IsomericSMILES,ConnectivitySMILES/JSON"
    smiles_map: Dict[int, str] = {}
    unique_cids = sorted(set(cids))
    chunks = chunked(unique_cids, PUBCHEM_CHUNK)
    for idx, batch in enumerate(chunks, 1):
        if idx > 1:
            time.sleep(PUBCHEM_SLEEP_SEC)
        payload = urllib.parse.urlencode({"cid": ",".join(str(c) for c in batch)}).encode("utf-8")
        status, body = http_request(url, data=payload, timeout=45, retries=3, accept_404=True)
        print(f"  Step B batch {idx}/{len(chunks)} ({len(batch)} CIDs) -> HTTP {status}")
        if status == 404:
            continue
        doc = json.loads(body)
        for prop in doc.get("PropertyTable", {}).get("Properties", []):
            cid = prop.get("CID")
            smi = (
                prop.get("IsomericSMILES")
                or prop.get("SMILES")
                or prop.get("ConnectivitySMILES")
            )
            if isinstance(cid, int) and isinstance(smi, str) and smi.strip():
                smiles_map[cid] = smi.strip()
    return smiles_map


def is_valid_mol(text: str) -> bool:
    return bool(text) and ("M  END" in text) and ("V2000" in text or "V3000" in text)


def fetch_kegg_mol(cpd_id: str) -> Optional[str]:
    mol_path = MOL_DIR / f"{cpd_id}.mol"
    if mol_path.exists():
        existing = mol_path.read_text(encoding="utf-8", errors="replace")
        if is_valid_mol(existing):
            return f"data/raw/kegg/mol/{cpd_id}.mol"
    url = f"https://rest.kegg.jp/get/cpd:{cpd_id}/mol"
    try:
        status, body = http_request(url, data=None, timeout=30, retries=3, accept_404=True)
    except urllib.error.HTTPError as e:
        print(f"    KEGG mol {cpd_id}: HTTP {e.code}")
        return None
    if status == 200 and is_valid_mol(body):
        atomic_write_text(mol_path, body)
        return f"data/raw/kegg/mol/{cpd_id}.mol"
    print(f"    KEGG mol {cpd_id}: HTTP {status}, valid_mol={is_valid_mol(body)}")
    return None


def main() -> int:
    meta = json.loads(META_PATH.read_text(encoding="utf-8"))
    chem = json.loads(CHEM_PATH.read_text(encoding="utf-8"))
    all_keys = sorted(meta.keys())
    slice_keys = all_keys[SLICE_START:SLICE_END]
    target_keys = [k for k in slice_keys if k not in chem]
    skipped_keys = [k for k in slice_keys if k in chem]

    print(
        f"Shard 3 slice [{SLICE_START}:{SLICE_END}]: {len(slice_keys)} total "
        f"({slice_keys[0]}..{slice_keys[-1]}), {len(skipped_keys)} already in chem_structures.json, "
        f"{len(target_keys)} to resolve."
    )

    dblinks = parse_kegg_dblinks(set(target_keys))
    sids = [int(dblinks[k]["sid"]) for k in target_keys if k in dblinks and dblinks[k]["sid"] is not None]
    print(f"Parsed {len(dblinks)}/{len(target_keys)} flatfiles; {len(sids)} have PubChem SID.")

    # Step A: SID -> CIDs
    print("Step A: PubChem SID -> CID batch lookup...")
    sid_to_cids = fetch_sids_to_cids(sids) if sids else {}
    all_cids: List[int] = []
    for cids in sid_to_cids.values():
        all_cids.extend(cids)
    print(f"  Mapped {len(sid_to_cids)}/{len(set(sids))} SIDs to {len(set(all_cids))} unique CIDs.")

    # Step B: CID -> SMILES
    print("Step B: PubChem CID -> SMILES batch lookup...")
    cid_to_smiles = fetch_cids_to_smiles(all_cids) if all_cids else {}
    print(f"  Retrieved SMILES for {len(cid_to_smiles)}/{len(set(all_cids))} unique CIDs.")

    results: Dict[str, Dict[str, object]] = {}
    need_kegg: List[Tuple[str, Optional[int], Optional[int]]] = []
    pubchem_ok = 0

    for cpd_id in target_keys:
        info = dblinks.get(cpd_id, {})
        sid = info.get("sid") if isinstance(info.get("sid"), int) else None
        cids = sid_to_cids.get(sid, []) if sid is not None else []
        chosen_cid: Optional[int] = None
        chosen_smiles: Optional[str] = None
        for cid in cids:
            if cid in cid_to_smiles:
                chosen_cid = cid
                chosen_smiles = cid_to_smiles[cid]
                break
        if chosen_smiles is not None:
            results[cpd_id] = {
                "smiles": chosen_smiles,
                "cid": chosen_cid,
                "sid": sid,
                "mol_path": None,
                "source": "PubChem",
            }
            pubchem_ok += 1
        else:
            need_kegg.append((cpd_id, cids[0] if cids else None, sid))

    print(f"Step B summary: {pubchem_ok} resolved via PubChem, {len(need_kegg)} need KEGG .mol fallback.")

    # Step C: KEGG .mol fallback for compounds without PubChem SMILES
    MOL_DIR.mkdir(parents=True, exist_ok=True)
    kegg_ok = 0
    unresolved: List[str] = []
    if need_kegg:
        print(f"Step C: Fetching {len(need_kegg)} KEGG .mol files at 1/{KEGG_SLEEP_SEC:.2f}s ...")
        for idx, (cpd_id, cid, sid) in enumerate(need_kegg, 1):
            if idx > 1:
                time.sleep(KEGG_SLEEP_SEC)
            mol_rel = fetch_kegg_mol(cpd_id)
            if mol_rel is not None:
                results[cpd_id] = {
                    "smiles": None,
                    "cid": cid,
                    "sid": sid,
                    "mol_path": mol_rel,
                    "source": "KEGG-mol",
                }
                kegg_ok += 1
                print(f"  [{idx}/{len(need_kegg)}] {cpd_id} -> {mol_rel}")
            else:
                unresolved.append(cpd_id)
                print(f"  [{idx}/{len(need_kegg)}] {cpd_id} -> UNRESOLVED")

    atomic_write_json(OUT_PATH, results)
    print(
        f"DONE shard 3: wrote {len(results)} entries to {OUT_PATH} "
        f"(PubChem SMILES={pubchem_ok}, KEGG-mol={kegg_ok}, unresolved={len(unresolved)})"
    )
    if unresolved:
        print(f"Unresolved IDs ({len(unresolved)}): {unresolved}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
