#!/usr/bin/env python3
"""Shard 2 structure fetcher for spn-pathways (sorted compounds_meta keys [220:440]).

Owns:
  - scripts/zerg_fetch_shard2.py
  - data/raw/kegg/zerg_structures_shard_2.json
  - atomic writes of data/raw/kegg/mol/Cxxxxx.mol for unresolved shard-2 compounds only.

Does NOT modify data/raw/compounds_meta.json or data/chem_structures.json.
"""

from __future__ import annotations

import json
import os
import pathlib
import re
import sys
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
from typing import Dict, List, Optional, Tuple

ROOT = pathlib.Path("/Users/shamlokto/.gemini/antigravity/scratch/spn-pathways")
COMPOUNDS_META_PATH = ROOT / "data/raw/compounds_meta.json"
CHEM_STRUCTURES_PATH = ROOT / "data/chem_structures.json"
KEGG_COMPOUNDS_DIR = ROOT / "data/raw/kegg/compounds"
KEGG_MOL_DIR = ROOT / "data/raw/kegg/mol"
OUT_JSON_PATH = ROOT / "data/raw/kegg/zerg_structures_shard_2.json"

SLICE_START = 220
SLICE_END = 440
BATCH_SIZE = 100
KEGG_SLEEP_SEC = 1.55  # <= 0.65 req/s per shard (<= 2.6 req/s across 4 shards)
USER_AGENT = "spn-pathways-mol-zerg-2/1.0 (Streptococcus pneumoniae D39 pathway studio)"


def atomic_write_text(path: pathlib.Path, content: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp", dir=str(path.parent))
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as f:
            f.write(content)
            f.flush()
            os.fsync(f.fileno())
        os.replace(tmp_name, path)
    except Exception:
        try:
            os.unlink(tmp_name)
        except OSError:
            pass
        raise


def http_post_form_json(url: str, data: Dict[str, str], retries: int = 3) -> Dict:
    encoded = urllib.parse.urlencode(data).encode("utf-8")
    headers = {
        "Content-Type": "application/x-www-form-urlencoded",
        "Accept": "application/json",
        "User-Agent": USER_AGENT,
    }
    last_err: Optional[Exception] = None
    for attempt in range(1, retries + 1):
        req = urllib.request.Request(url, data=encoded, headers=headers, method="POST")
        try:
            with urllib.request.urlopen(req, timeout=60) as resp:
                raw = resp.read().decode("utf-8")
                return json.loads(raw)
        except urllib.error.HTTPError as e:
            body = ""
            try:
                body = e.read().decode("utf-8", errors="replace")[:300]
            except Exception:
                pass
            last_err = RuntimeError(f"HTTP {e.code} on {url}: {body}")
            if e.code in (429, 500, 502, 503, 504) and attempt < retries:
                time.sleep(1.5 * attempt)
                continue
            if e.code == 404:
                return {}
            raise last_err from e
        except Exception as e:
            last_err = e
            if attempt < retries:
                time.sleep(1.5 * attempt)
                continue
            raise
    if last_err:
        raise last_err
    return {}


def http_get_text(url: str, retries: int = 3) -> Tuple[int, str]:
    headers = {"User-Agent": USER_AGENT}
    for attempt in range(1, retries + 1):
        req = urllib.request.Request(url, headers=headers, method="GET")
        try:
            with urllib.request.urlopen(req, timeout=45) as resp:
                return resp.status, resp.read().decode("utf-8", errors="replace")
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return 404, ""
            if e.code in (429, 500, 502, 503, 504) and attempt < retries:
                time.sleep(2.0 * attempt)
                continue
            return e.code, ""
        except Exception:
            if attempt < retries:
                time.sleep(2.0 * attempt)
                continue
            return -1, ""
    return -1, ""


def parse_local_kegg_flatfiles(target_ids: set[str]) -> Dict[str, Dict[str, List[int]]]:
    parsed: Dict[str, Dict[str, List[int]]] = {}
    for p in sorted(KEGG_COMPOUNDS_DIR.glob("*.txt")):
        text = p.read_text(encoding="utf-8", errors="replace")
        for block in text.split("///"):
            m = re.search(r"^ENTRY\s+(C\d{5})\b", block, re.M)
            if not m:
                continue
            cpd_id = m.group(1)
            if cpd_id not in target_ids:
                continue
            pc = re.search(r"PubChem:\s*([0-9 ]+)", block)
            ch = re.search(r"ChEBI:\s*([0-9 ]+)", block)
            sids = [int(x) for x in pc.group(1).split()] if pc else []
            chebis = [int(x) for x in ch.group(1).split()] if ch else []
            parsed[cpd_id] = {"sids": sids, "chebis": chebis}
    return parsed


def chunks(items: List[int], size: int) -> List[List[int]]:
    return [items[i : i + size] for i in range(0, len(items), size)]


def main() -> int:
    dry_run = "--dry-run" in sys.argv

    compounds_meta = json.loads(COMPOUNDS_META_PATH.read_text(encoding="utf-8"))
    sorted_keys = sorted(compounds_meta.keys())
    slice_keys = sorted_keys[SLICE_START:SLICE_END]

    chem_structures = (
        json.loads(CHEM_STRUCTURES_PATH.read_text(encoding="utf-8"))
        if CHEM_STRUCTURES_PATH.exists()
        else {}
    )
    skip_set = set(chem_structures.keys())
    target_keys = [k for k in slice_keys if k not in skip_set]
    target_set = set(target_keys)

    print(
        f"[shard 2] total_keys={len(sorted_keys)} slice=[{SLICE_START}:{SLICE_END}] "
        f"({len(slice_keys)} keys, {slice_keys[0]}..{slice_keys[-1]}), "
        f"skipped_existing={len(slice_keys) - len(target_keys)}, to_resolve={len(target_keys)}"
    )

    xrefs = parse_local_kegg_flatfiles(target_set)
    sid_to_cpds: Dict[int, List[str]] = {}
    cpd_primary_sid: Dict[str, Optional[int]] = {}
    for cpd_id in target_keys:
        sids = xrefs.get(cpd_id, {}).get("sids", [])
        cpd_primary_sid[cpd_id] = sids[0] if sids else None
        for sid in sids:
            sid_to_cpds.setdefault(sid, []).append(cpd_id)

    unique_sids = sorted(sid_to_cpds.keys())
    print(f"[shard 2] parsed xrefs for {len(xrefs)}/{len(target_keys)}, unique PubChem SIDs={len(unique_sids)}")

    if dry_run:
        return 0

    # Step A: Batch SID -> CID via PubChem PUG REST
    sid_to_cid: Dict[int, int] = {}
    for batch_idx, batch in enumerate(chunks(unique_sids, BATCH_SIZE), start=1):
        sid_str = ",".join(str(s) for s in batch)
        url = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/substance/sid/cids/JSON"
        payload = http_post_form_json(url, {"sid": sid_str})
        infos = payload.get("InformationList", {}).get("Information", [])
        found = 0
        for info in infos:
            sid = info.get("SID")
            cids = info.get("CID") or []
            if sid is not None and cids:
                try:
                    sid_to_cid[int(sid)] = int(cids[0])
                    found += 1
                except (ValueError, TypeError):
                    pass
        print(f"[shard 2] Step A batch {batch_idx}: {len(batch)} SIDs -> {found} CIDs")
        time.sleep(0.25)

    cpd_to_cid: Dict[str, int] = {}
    for cpd_id in target_keys:
        for sid in xrefs.get(cpd_id, {}).get("sids", []):
            if sid in sid_to_cid:
                cpd_to_cid[cpd_id] = sid_to_cid[sid]
                break

    unique_cids = sorted(set(cpd_to_cid.values()))
    print(f"[shard 2] Step A total: {len(cpd_to_cid)}/{len(target_keys)} compounds mapped to {len(unique_cids)} unique CIDs")

    # Step B: Batch CID -> IsomericSMILES / SMILES / ConnectivitySMILES via PubChem PUG REST
    cid_to_smiles: Dict[int, str] = {}
    for batch_idx, batch in enumerate(chunks(unique_cids, BATCH_SIZE), start=1):
        cid_str = ",".join(str(c) for c in batch)
        url = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/property/IsomericSMILES,ConnectivitySMILES/JSON"
        payload = http_post_form_json(url, {"cid": cid_str})
        props = payload.get("PropertyTable", {}).get("Properties", [])
        found = 0
        for row in props:
            cid = row.get("CID")
            smiles = (
                row.get("IsomericSMILES")
                or row.get("SMILES")
                or row.get("ConnectivitySMILES")
            )
            if cid is not None and isinstance(smiles, str) and smiles.strip():
                cid_to_smiles[int(cid)] = smiles.strip()
                found += 1
        print(f"[shard 2] Step B batch {batch_idx}: {len(batch)} CIDs -> {found} SMILES")
        time.sleep(0.25)

    # Assemble results & collect compounds needing Step C (KEGG /mol)
    results: Dict[str, Dict] = {}
    need_kegg_mol: List[str] = []

    for cpd_id in target_keys:
        sid = cpd_primary_sid.get(cpd_id)
        cid = cpd_to_cid.get(cpd_id)
        smiles = cid_to_smiles.get(cid) if cid is not None else None
        if smiles:
            results[cpd_id] = {
                "smiles": smiles,
                "cid": cid,
                "sid": sid,
                "mol_path": None,
                "source": "PubChem",
            }
        else:
            need_kegg_mol.append(cpd_id)

    print(
        f"[shard 2] After PubChem: {len(results)} resolved with SMILES, "
        f"{len(need_kegg_mol)} need KEGG /mol fallback: {need_kegg_mol}"
    )

    # Step C: Polite KEGG /mol fallback for unresolved compounds
    KEGG_MOL_DIR.mkdir(parents=True, exist_ok=True)
    mol_fetched = 0
    mol_cached = 0
    unresolved: List[str] = []
    first_http_call = True

    for cpd_id in need_kegg_mol:
        mol_path = KEGG_MOL_DIR / f"{cpd_id}.mol"
        rel_mol_path = f"data/raw/kegg/mol/{cpd_id}.mol"
        sid = cpd_primary_sid.get(cpd_id)
        cid = cpd_to_cid.get(cpd_id)

        if mol_path.exists() and mol_path.stat().st_size > 20:
            existing_text = mol_path.read_text(encoding="utf-8", errors="replace")
            if "M  END" in existing_text:
                mol_cached += 1
                results[cpd_id] = {
                    "smiles": None,
                    "cid": cid,
                    "sid": sid,
                    "mol_path": rel_mol_path,
                    "source": "KEGG-mol",
                }
                continue

        if not first_http_call:
            time.sleep(KEGG_SLEEP_SEC)
        first_http_call = False

        url = f"https://rest.kegg.jp/get/cpd:{cpd_id}/mol"
        status, text = http_get_text(url)
        if status == 200 and "M  END" in text:
            atomic_write_text(mol_path, text)
            mol_fetched += 1
            results[cpd_id] = {
                "smiles": None,
                "cid": cid,
                "sid": sid,
                "mol_path": rel_mol_path,
                "source": "KEGG-mol",
            }
            print(f"[shard 2] Step C OK: {cpd_id} -> {rel_mol_path} ({len(text)} bytes)")
        else:
            unresolved.append(cpd_id)
            print(f"[shard 2] Step C MISS: {cpd_id} (HTTP {status}, len={len(text)})")

    # Sort output keys deterministically
    ordered_results = {k: results[k] for k in sorted(results.keys())}
    atomic_write_text(OUT_JSON_PATH, json.dumps(ordered_results, indent=2) + "\n")

    n_smiles = sum(1 for v in ordered_results.values() if v.get("smiles"))
    n_mol = sum(1 for v in ordered_results.values() if v.get("mol_path"))
    print(
        f"[shard 2] DONE: resolved={len(ordered_results)}/{len(target_keys)} "
        f"(smiles={n_smiles}, mol={n_mol} [fetched={mol_fetched}, cached={mol_cached}], "
        f"unresolved={len(unresolved)}: {unresolved}) -> {OUT_JSON_PATH}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
