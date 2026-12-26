#!/usr/bin/env python3
"""Shard 1 fetcher (indices [0:220] of sorted compounds_meta.json keys).

Reads cached KEGG compound flat files to extract PubChem SIDs and ChEBI IDs,
skips compounds already present in data/chem_structures.json, batch-converts
SIDs -> CIDs -> IsomericSMILES/ConnectivitySMILES via PubChem PUG REST POST,
and falls back to polite KEGG /mol downloads (0.65 req/s) for any misses.

Writes ONLY data/raw/kegg/zerg_structures_shard_1.json and atomic .mol files
under data/raw/kegg/mol/.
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

BASE = Path("/Users/shamlokto/.gemini/antigravity/scratch/spn-pathways")
COMPOUNDS_META = BASE / "data" / "raw" / "compounds_meta.json"
CHEM_STRUCTURES = BASE / "data" / "chem_structures.json"
KEGG_COMPOUNDS_DIR = BASE / "data" / "raw" / "kegg" / "compounds"
MOL_DIR = BASE / "data" / "raw" / "kegg" / "mol"
OUT_JSON = BASE / "data" / "raw" / "kegg" / "zerg_structures_shard_1.json"

SLICE_START = 0
SLICE_END = 220
BATCH_SIZE = 100
KEGG_SLEEP_SEC = 1.55
USER_AGENT = "spn-pathways-zerg-shard1/1.0 (academic pathway atlas builder)"


def parse_kegg_dblinks(target_ids: set[str]) -> tuple[dict[str, int], dict[str, str]]:
    """Parse PubChem SID and ChEBI ID from cached KEGG compound flat files."""
    sids: dict[str, int] = {}
    chebis: dict[str, str] = {}

    for path in sorted(glob.glob(str(KEGG_COMPOUNDS_DIR / "*.txt"))):
        text = Path(path).read_text(encoding="utf-8", errors="replace")
        for block in text.split("///"):
            m = re.search(r"^ENTRY\s+(C\d{5})\b", block, re.M)
            if not m:
                continue
            cpd_id = m.group(1)
            if cpd_id not in target_ids:
                continue

            in_dblinks = False
            for line in block.splitlines():
                if line.startswith("DBLINKS"):
                    in_dblinks = True
                    rest = line[12:].strip()
                elif in_dblinks and line.startswith("            "):
                    rest = line.strip()
                else:
                    in_dblinks = False
                    continue

                if rest.startswith("PubChem:"):
                    vals = rest.split(":", 1)[1].strip().split()
                    if vals and vals[0].isdigit():
                        sids[cpd_id] = int(vals[0])
                elif rest.startswith("ChEBI:"):
                    vals = rest.split(":", 1)[1].strip().split()
                    if vals:
                        chebis[cpd_id] = vals[0]

    return sids, chebis


def post_json(url: str, form_data: dict[str, str], retries: int = 3) -> dict | None:
    """POST form-encoded data and parse JSON response with polite retries."""
    body = urllib.parse.urlencode(form_data).encode("utf-8")
    req = urllib.request.Request(
        url,
        data=body,
        headers={
            "User-Agent": USER_AGENT,
            "Content-Type": "application/x-www-form-urlencoded",
            "Accept": "application/json",
        },
        method="POST",
    )
    for attempt in range(1, retries + 1):
        try:
            with urllib.request.urlopen(req, timeout=60) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except urllib.error.HTTPError as exc:
            err_body = exc.read().decode("utf-8", errors="replace")[:300]
            print(f"  [HTTP {exc.code}] {url} attempt {attempt}: {err_body}", file=sys.stderr)
            if exc.code == 404:
                return None
            if attempt < retries:
                time.sleep(2.0 * attempt)
        except Exception as exc:
            print(f"  [ERR] {url} attempt {attempt}: {exc}", file=sys.stderr)
            if attempt < retries:
                time.sleep(2.0 * attempt)
    return None


def fetch_kegg_mol(cpd_id: str, retries: int = 2) -> str | None:
    """Fetch molfile text from KEGG REST API."""
    url = f"https://rest.kegg.jp/get/cpd:{cpd_id}/mol"
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    for attempt in range(1, retries + 1):
        try:
            with urllib.request.urlopen(req, timeout=30) as resp:
                text = resp.read().decode("utf-8", errors="replace")
                if text.strip() and ("M  END" in text or "V2000" in text or "V3000" in text):
                    return text
                return None
        except urllib.error.HTTPError as exc:
            if exc.code == 404:
                return None
            print(f"  [KEGG HTTP {exc.code}] {cpd_id} attempt {attempt}", file=sys.stderr)
            if attempt < retries:
                time.sleep(2.0 * attempt)
        except Exception as exc:
            print(f"  [KEGG ERR] {cpd_id} attempt {attempt}: {exc}", file=sys.stderr)
            if attempt < retries:
                time.sleep(2.0 * attempt)
    return None


def atomic_write_text(dest: Path, content: str) -> None:
    """Write text atomically using a temp file in the same directory."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_path = tempfile.mkstemp(prefix=dest.name + ".", suffix=".tmp", dir=str(dest.parent))
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(content)
        os.replace(tmp_path, dest)
    except Exception:
        if os.path.exists(tmp_path):
            os.unlink(tmp_path)
        raise


def main() -> None:
    compounds_meta = json.loads(COMPOUNDS_META.read_text(encoding="utf-8"))
    chem_structures = json.loads(CHEM_STRUCTURES.read_text(encoding="utf-8"))

    all_keys = sorted(compounds_meta.keys())
    slice_keys = all_keys[SLICE_START:SLICE_END]
    need_keys = [k for k in slice_keys if k not in chem_structures]
    skipped = len(slice_keys) - len(need_keys)

    print(
        f"Shard 1 [{SLICE_START}:{SLICE_END}]: {len(slice_keys)} total, "
        f"{skipped} already in chem_structures.json, {len(need_keys)} to resolve."
    )

    sids_map, chebis_map = parse_kegg_dblinks(set(need_keys))
    print(f"Parsed locally: {len(sids_map)} PubChem SIDs, {len(chebis_map)} ChEBI IDs.")

    # Step A: Batch SID -> CID
    sid_to_cids: dict[int, list[int]] = {}
    unique_sids = sorted({sids_map[k] for k in need_keys if k in sids_map})
    for i in range(0, len(unique_sids), BATCH_SIZE):
        batch = unique_sids[i : i + BATCH_SIZE]
        print(f"Step A: POST SID->CID batch {i // BATCH_SIZE + 1} ({len(batch)} SIDs)")
        data = post_json(
            "https://pubchem.ncbi.nlm.nih.gov/rest/pug/substance/sid/cids/JSON",
            {"sid": ",".join(str(s) for s in batch)},
        )
        if data and "InformationList" in data:
            for info in data["InformationList"].get("Information", []):
                sid = info.get("SID")
                cids = info.get("CID") or []
                if sid is not None and cids:
                    sid_to_cids[int(sid)] = [int(c) for c in cids]
        if i + BATCH_SIZE < len(unique_sids):
            time.sleep(0.3)

    cpd_to_cids: dict[str, list[int]] = {}
    for k in need_keys:
        sid = sids_map.get(k)
        if sid and sid in sid_to_cids:
            cpd_to_cids[k] = sid_to_cids[sid]

    print(f"Step A resolved CIDs for {len(cpd_to_cids)}/{len(need_keys)} compounds.")

    # Step B: Batch CID -> SMILES
    all_cids = sorted({c for cids in cpd_to_cids.values() for c in cids})
    cid_to_smiles: dict[int, str] = {}
    for i in range(0, len(all_cids), BATCH_SIZE):
        batch = all_cids[i : i + BATCH_SIZE]
        print(f"Step B: POST CID->SMILES batch {i // BATCH_SIZE + 1} ({len(batch)} CIDs)")
        data = post_json(
            "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/property/"
            "IsomericSMILES,ConnectivitySMILES/JSON",
            {"cid": ",".join(str(c) for c in batch)},
        )
        if data and "PropertyTable" in data:
            for prop in data["PropertyTable"].get("Properties", []):
                cid = prop.get("CID")
                smiles = (
                    prop.get("IsomericSMILES")
                    or prop.get("SMILES")
                    or prop.get("ConnectivitySMILES")
                )
                if cid is not None and smiles:
                    cid_to_smiles[int(cid)] = smiles
        if i + BATCH_SIZE < len(all_cids):
            time.sleep(0.3)

    results: dict[str, dict] = {}
    missing_for_kegg: list[str] = []

    for k in need_keys:
        sid = sids_map.get(k)
        resolved = False
        for cid in cpd_to_cids.get(k, []):
            smiles = cid_to_smiles.get(cid)
            if smiles:
                results[k] = {
                    "smiles": smiles,
                    "cid": cid,
                    "sid": sid,
                    "mol_path": None,
                    "source": "PubChem",
                }
                resolved = True
                break
        if not resolved:
            missing_for_kegg.append(k)

    print(
        f"Step B resolved PubChem SMILES for {len(results)}/{len(need_keys)} compounds; "
        f"{len(missing_for_kegg)} remaining for KEGG /mol fallback."
    )

    # Step C: Polite KEGG /mol fallback for anything without PubChem CID/SMILES
    mol_count = 0
    unresolved: list[str] = []
    MOL_DIR.mkdir(parents=True, exist_ok=True)

    for idx, k in enumerate(missing_for_kegg):
        mol_file = MOL_DIR / f"{k}.mol"
        rel_mol_path = f"data/raw/kegg/mol/{k}.mol"
        if mol_file.exists() and mol_file.stat().st_size > 0:
            results[k] = {
                "smiles": None,
                "cid": cpd_to_cids[k][0] if k in cpd_to_cids else None,
                "sid": sids_map.get(k),
                "mol_path": rel_mol_path,
                "source": "KEGG-mol",
            }
            mol_count += 1
            continue

        if idx > 0:
            time.sleep(KEGG_SLEEP_SEC)
        mol_text = fetch_kegg_mol(k)
        if mol_text:
            atomic_write_text(mol_file, mol_text)
            results[k] = {
                "smiles": None,
                "cid": cpd_to_cids[k][0] if k in cpd_to_cids else None,
                "sid": sids_map.get(k),
                "mol_path": rel_mol_path,
                "source": "KEGG-mol",
            }
            mol_count += 1
            print(f"  [KEGG-mol] {k} saved ({len(mol_text)} bytes)")
        else:
            unresolved.append(k)
            name = compounds_meta.get(k, {}).get("name", "")
            print(f"  [UNRESOLVED] {k} ({name}) sid={sids_map.get(k)} chebi={chebis_map.get(k)}")

    # Sort output keys cleanly and write atomically
    ordered_results = {k: results[k] for k in sorted(results.keys())}
    atomic_write_text(OUT_JSON, json.dumps(ordered_results, indent=2) + "\n")

    pubchem_count = sum(1 for v in ordered_results.values() if v["source"] == "PubChem")
    print(
        f"DONE shard 1: {pubchem_count} PubChem SMILES, {mol_count} KEGG .mol files, "
        f"{len(unresolved)} unresolved -> {OUT_JSON}"
    )
    if unresolved:
        print("Unresolved IDs:", ", ".join(unresolved))


if __name__ == "__main__":
    main()
