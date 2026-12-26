#!/usr/bin/env python3
"""Shard 4 structure fetcher for mol-zerg-4.

Covers sorted data/raw/compounds_meta.json keys [660:877]
PLUS explicit priority compounds: C00498, C00089, C00352.

Skips any compound ID already present in data/chem_structures.json.
Does NOT modify compounds_meta.json or chem_structures.json.

Outputs:
  - data/raw/kegg/zerg_structures_shard_4.json
  - data/raw/kegg/mol/Cxxxxx.mol (atomic writes, fallback for non-PubChem)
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

ROOT = Path("/Users/shamlokto/.gemini/antigravity/scratch/spn-pathways")
META_PATH = ROOT / "data/raw/compounds_meta.json"
CHEM_PATH = ROOT / "data/chem_structures.json"
CPD_DIR = ROOT / "data/raw/kegg/compounds"
MOL_DIR = ROOT / "data/raw/kegg/mol"
OUT_PATH = ROOT / "data/raw/kegg/zerg_structures_shard_4.json"

SLICE_START = 660
SLICE_END = 877
EXTRA_IDS = ["C00498", "C00089", "C00352"]

BATCH_SIZE = 100
KEGG_SLEEP_SEC = 1.55  # <= 0.65 req/s per shard (<= 2.6 req/s across 4 shards)
USER_AGENT = "spn-pathways-zerg-shard4/1.0 (Streptococcus pneumoniae D39 pathway studio)"


def parse_kegg_compound_cache() -> dict[str, dict[str, object]]:
    """Parse PubChem SID(s) and ChEBI ID from cached KEGG compound flatfiles."""
    parsed: dict[str, dict[str, object]] = {}
    for txt_path in sorted(glob.glob(str(CPD_DIR / "*.txt"))):
        raw = Path(txt_path).read_text(encoding="utf-8", errors="replace")
        for block in raw.split("///"):
            m_entry = re.search(r"^ENTRY\s+(C\d{5})\b", block, re.M)
            if not m_entry:
                continue
            cpd_id = m_entry.group(1)
            sids: list[int] = []
            chebi_ids: list[str] = []
            in_dblinks = False
            for line in block.splitlines():
                if line.startswith("DBLINKS"):
                    in_dblinks = True
                    content = line[len("DBLINKS"):].strip()
                elif in_dblinks and line.startswith("            "):
                    content = line.strip()
                elif in_dblinks and re.match(r"^[A-Z_]+", line):
                    in_dblinks = False
                    content = ""
                else:
                    content = ""
                if not content:
                    continue
                if content.startswith("PubChem:"):
                    for tok in content.split(":", 1)[1].split():
                        if tok.isdigit():
                            sids.append(int(tok))
                elif content.startswith("ChEBI:"):
                    for tok in content.split(":", 1)[1].split():
                        if tok.isdigit():
                            chebi_ids.append(tok)
            parsed[cpd_id] = {
                "sids": sids,
                "chebi": chebi_ids[0] if chebi_ids else None,
            }
    return parsed


def http_post_json(url: str, form_data: dict[str, str], retries: int = 3) -> dict | None:
    encoded = urllib.parse.urlencode(form_data).encode("utf-8")
    for attempt in range(1, retries + 1):
        req = urllib.request.Request(
            url,
            data=encoded,
            headers={
                "Content-Type": "application/x-www-form-urlencoded",
                "User-Agent": USER_AGENT,
            },
            method="POST",
        )
        try:
            with urllib.request.urlopen(req, timeout=45) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            if e.code in (429, 500, 502, 503, 504) and attempt < retries:
                time.sleep(1.5 * attempt)
                continue
            body = e.read().decode("utf-8", errors="replace")[:300]
            print(f"[warn] POST {url} HTTP {e.code}: {body}", file=sys.stderr)
            return None
        except Exception as e:
            if attempt < retries:
                time.sleep(1.5 * attempt)
                continue
            print(f"[warn] POST {url} failed: {e}", file=sys.stderr)
            return None
    return None


def http_get_text(url: str, retries: int = 3) -> str | None:
    for attempt in range(1, retries + 1):
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT}, method="GET")
        try:
            with urllib.request.urlopen(req, timeout=45) as resp:
                return resp.read().decode("utf-8", errors="replace")
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            if e.code in (429, 500, 502, 503, 504) and attempt < retries:
                time.sleep(2.0 * attempt)
                continue
            print(f"[warn] GET {url} HTTP {e.code}", file=sys.stderr)
            return None
        except Exception as e:
            if attempt < retries:
                time.sleep(2.0 * attempt)
                continue
            print(f"[warn] GET {url} failed: {e}", file=sys.stderr)
            return None
    return None


def atomic_write_text(dest: Path, text: str) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(prefix=f".{dest.name}.", suffix=".tmp", dir=str(dest.parent))
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp_name, dest)
    except Exception:
        if os.path.exists(tmp_name):
            os.unlink(tmp_name)
        raise


def is_valid_molfile(text: str | None) -> bool:
    if not text:
        return False
    return ("M  END" in text) and (("V2000" in text) or ("V3000" in text))


def fetch_sids_to_cids(sids: list[int]) -> dict[int, list[int]]:
    url = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/substance/sid/cids/JSON"
    sid_to_cids: dict[int, list[int]] = {}
    unique_sids = sorted(set(sids))
    for i in range(0, len(unique_sids), BATCH_SIZE):
        batch = unique_sids[i : i + BATCH_SIZE]
        data = http_post_json(url, {"sid": ",".join(str(s) for s in batch)})
        if data:
            infos = data.get("InformationList", {}).get("Information", [])
            for info in infos:
                sid = info.get("SID")
                cids = info.get("CID") or []
                clean_cids = [int(c) for c in cids if isinstance(c, int) and c > 0]
                if isinstance(sid, int) and clean_cids:
                    sid_to_cids[sid] = clean_cids
        print(f"[Step A] batch {i // BATCH_SIZE + 1}: {len(batch)} SIDs -> total mapped {len(sid_to_cids)}")
        if i + BATCH_SIZE < len(unique_sids):
            time.sleep(0.3)
    return sid_to_cids


def fetch_cids_to_smiles(cids: list[int]) -> dict[int, str]:
    url = (
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/property/"
        "IsomericSMILES,ConnectivitySMILES/JSON"
    )
    cid_to_smiles: dict[int, str] = {}
    unique_cids = sorted(set(cids))
    for i in range(0, len(unique_cids), BATCH_SIZE):
        batch = unique_cids[i : i + BATCH_SIZE]
        data = http_post_json(url, {"cid": ",".join(str(c) for c in batch)})
        if data:
            props = data.get("PropertyTable", {}).get("Properties", [])
            for prop in props:
                cid = prop.get("CID")
                smiles = (
                    prop.get("IsomericSMILES")
                    or prop.get("SMILES")
                    or prop.get("ConnectivitySMILES")
                )
                if isinstance(cid, int) and smiles and isinstance(smiles, str):
                    cid_to_smiles[cid] = smiles.strip()
        print(f"[Step B] batch {i // BATCH_SIZE + 1}: {len(batch)} CIDs -> total SMILES {len(cid_to_smiles)}")
        if i + BATCH_SIZE < len(unique_cids):
            time.sleep(0.3)
    return cid_to_smiles


def main() -> int:
    meta = json.loads(META_PATH.read_text(encoding="utf-8"))
    chem = json.loads(CHEM_PATH.read_text(encoding="utf-8"))
    all_keys = sorted(meta.keys())
    slice_keys = all_keys[SLICE_START:SLICE_END]
    target_ids = sorted(set(slice_keys + EXTRA_IDS))
    skipped_phase_a = [k for k in target_ids if k in chem]
    pending_ids = [k for k in target_ids if k not in chem]

    print(
        f"Shard 4 target={len(target_ids)} (slice [{SLICE_START}:{SLICE_END}]={len(slice_keys)} "
        f"+ extras={EXTRA_IDS}), skipped_phase_a={len(skipped_phase_a)}, pending={len(pending_ids)}"
    )

    kegg_cache = parse_kegg_compound_cache()

    # Step A: SID -> CID
    sid_list: list[int] = []
    for cpd_id in pending_ids:
        entry = kegg_cache.get(cpd_id) or {}
        for sid in entry.get("sids", []):
            sid_list.append(int(sid))

    sid_to_cids = fetch_sids_to_cids(sid_list)

    # Step B: CID -> SMILES (consider all candidate CIDs returned for our SIDs)
    all_cids: list[int] = []
    for cids in sid_to_cids.values():
        all_cids.extend(cids)
    cid_to_smiles = fetch_cids_to_smiles(all_cids)

    results: dict[str, dict[str, object]] = {}
    need_kegg_mol: list[str] = []

    for cpd_id in pending_ids:
        entry = kegg_cache.get(cpd_id) or {}
        sids: list[int] = entry.get("sids", [])  # type: ignore[assignment]
        primary_sid = sids[0] if sids else None
        chosen_sid: int | None = primary_sid
        chosen_cid: int | None = None
        chosen_smiles: str | None = None

        for sid in sids:
            for cid in sid_to_cids.get(sid, []):
                if chosen_cid is None:
                    chosen_cid = cid
                    chosen_sid = sid
                if cid in cid_to_smiles:
                    chosen_cid = cid
                    chosen_sid = sid
                    chosen_smiles = cid_to_smiles[cid]
                    break
            if chosen_smiles:
                break

        mol_file = MOL_DIR / f"{cpd_id}.mol"
        mol_rel = f"data/raw/kegg/mol/{cpd_id}.mol" if mol_file.exists() else None

        if chosen_smiles:
            results[cpd_id] = {
                "smiles": chosen_smiles,
                "cid": chosen_cid,
                "sid": chosen_sid,
                "mol_path": mol_rel,
                "source": "PubChem",
            }
        else:
            need_kegg_mol.append(cpd_id)

    print(
        f"[Step A+B summary] PubChem SMILES resolved={len(results)}, "
        f"falling back to KEGG .mol={len(need_kegg_mol)}: {need_kegg_mol}"
    )

    # Step C: KEGG .mol fallback at polite 0.65 req/s
    MOL_DIR.mkdir(parents=True, exist_ok=True)
    mol_fetched = 0
    unresolved: list[str] = []
    for idx, cpd_id in enumerate(need_kegg_mol):
        if idx > 0:
            time.sleep(KEGG_SLEEP_SEC)
        mol_file = MOL_DIR / f"{cpd_id}.mol"
        entry = kegg_cache.get(cpd_id) or {}
        sids: list[int] = entry.get("sids", [])  # type: ignore[assignment]
        primary_sid = sids[0] if sids else None
        chosen_cid = None
        for sid in sids:
            if sid_to_cids.get(sid):
                chosen_cid = sid_to_cids[sid][0]
                primary_sid = sid
                break

        if mol_file.exists() and is_valid_molfile(mol_file.read_text(encoding="utf-8", errors="replace")):
            mol_fetched += 1
            results[cpd_id] = {
                "smiles": None,
                "cid": chosen_cid,
                "sid": primary_sid,
                "mol_path": f"data/raw/kegg/mol/{cpd_id}.mol",
                "source": "KEGG-mol",
            }
            print(f"[Step C] cached {cpd_id}.mol")
            continue

        url = f"https://rest.kegg.jp/get/cpd:{cpd_id}/mol"
        mol_text = http_get_text(url)
        if is_valid_molfile(mol_text):
            assert mol_text is not None
            atomic_write_text(mol_file, mol_text)
            mol_fetched += 1
            results[cpd_id] = {
                "smiles": None,
                "cid": chosen_cid,
                "sid": primary_sid,
                "mol_path": f"data/raw/kegg/mol/{cpd_id}.mol",
                "source": "KEGG-mol",
            }
            print(f"[Step C] fetched {cpd_id}.mol ({len(mol_text)} bytes)")
        else:
            unresolved.append(cpd_id)
            print(f"[Step C] UNRESOLVED {cpd_id} (no valid molfile from KEGG)")

    # Sort output keys cleanly and write atomically
    ordered = {k: results[k] for k in sorted(results.keys())}
    atomic_write_text(OUT_PATH, json.dumps(ordered, indent=2) + "\n")

    n_smiles = sum(1 for v in ordered.values() if v.get("smiles"))
    n_mol = sum(1 for v in ordered.values() if v.get("mol_path"))
    print(
        f"[DONE] shard 4 -> {OUT_PATH}\n"
        f"  total entries: {len(ordered)}\n"
        f"  SMILES resolved: {n_smiles}\n"
        f"  .mol files: {n_mol}\n"
        f"  skipped (Phase A): {len(skipped_phase_a)}\n"
        f"  unresolved ({len(unresolved)}): {unresolved}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
