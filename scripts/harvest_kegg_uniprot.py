#!/usr/bin/env python3
"""Harvest and parse Streptococcus pneumoniae D39 (KEGG: spd, UniProt: UP000001452).

Usage:
  Fetch core KEGG + UniProt + KGML + reactions + compounds (requires network):
    python3 scripts/harvest_kegg_uniprot.py --fetch-core
  Fetch KEGG compound .mol files for all D39 reaction compounds (requires network):
    python3 scripts/harvest_kegg_uniprot.py --fetch-mol
  Parse raw cached files into project JSON outputs (offline / sandbox-safe):
    python3 scripts/harvest_kegg_uniprot.py --parse
  Optional SMILES extraction from cached .mol files using RDKit (if available):
    /Users/shamlokto/.local/bin/uv run --offline --with rdkit python scripts/harvest_kegg_uniprot.py --enrich-smiles
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Set, Tuple

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
RAW_KEGG = DATA_DIR / "raw" / "kegg"
RAW_KGML = RAW_KEGG / "kgml"
RAW_RXN_DIR = RAW_KEGG / "reactions"
RAW_CPD_DIR = RAW_KEGG / "compounds"
RAW_MOL_DIR = RAW_KEGG / "mol"
RAW_UNIPROT = DATA_DIR / "raw" / "uniprot"

REF_DIR = Path("/Users/shamlokto/.gemini/antigravity/scratch/spn_cell_envelope/data")
REF_SPD_UNIPROT = REF_DIR / "spd_to_uniprot.json"
REF_CORE = REF_DIR / "core.json"

USER_AGENT = "spn-pathways-harvester/1.0 (academic research; polite <=2.8 req/s)"
MIN_REQUEST_INTERVAL = 0.36  # <= 2.78 req/s (under the 3 req/s ceiling)

_last_request_ts = 0.0


def polite_get(url: str, timeout: int = 45, retries: int = 3) -> bytes:
    """HTTP GET respecting <=3 req/s rate limit with retry/backoff."""
    global _last_request_ts
    last_err: Optional[Exception] = None
    for attempt in range(1, retries + 1):
        elapsed = time.monotonic() - _last_request_ts
        if elapsed < MIN_REQUEST_INTERVAL:
            time.sleep(MIN_REQUEST_INTERVAL - elapsed)
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        try:
            _last_request_ts = time.monotonic()
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read()
        except urllib.error.HTTPError as e:
            last_err = e
            if e.code in (400, 404):
                raise
            wait = min(10.0, 1.5 * attempt)
            print(f"  [HTTP {e.code}] {url} (attempt {attempt}/{retries}, sleep {wait:.1f}s)", file=sys.stderr)
            time.sleep(wait)
        except Exception as e:
            last_err = e
            wait = min(10.0, 1.5 * attempt)
            print(f"  [ERR {e}] {url} (attempt {attempt}/{retries}, sleep {wait:.1f}s)", file=sys.stderr)
            time.sleep(wait)
    assert last_err is not None
    raise last_err


def polite_get_with_headers(url: str, timeout: int = 60, retries: int = 3) -> Tuple[bytes, Any]:
    """HTTP GET returning (body, headers) respecting <=3 req/s."""
    global _last_request_ts
    last_err: Optional[Exception] = None
    for attempt in range(1, retries + 1):
        elapsed = time.monotonic() - _last_request_ts
        if elapsed < MIN_REQUEST_INTERVAL:
            time.sleep(MIN_REQUEST_INTERVAL - elapsed)
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        try:
            _last_request_ts = time.monotonic()
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read(), resp.headers
        except urllib.error.HTTPError as e:
            last_err = e
            if e.code in (400, 404):
                raise
            wait = min(10.0, 1.5 * attempt)
            print(f"  [HTTP {e.code}] {url} (attempt {attempt}/{retries}, sleep {wait:.1f}s)", file=sys.stderr)
            time.sleep(wait)
        except Exception as e:
            last_err = e
            wait = min(10.0, 1.5 * attempt)
            print(f"  [ERR {e}] {url} (attempt {attempt}/{retries}, sleep {wait:.1f}s)", file=sys.stderr)
            time.sleep(wait)
    assert last_err is not None
    raise last_err


def fetch_to_file(url: str, dest: Path, force: bool = False) -> bool:
    if dest.exists() and dest.stat().st_size > 0 and not force:
        return False
    dest.parent.mkdir(parents=True, exist_ok=True)
    data = polite_get(url)
    dest.write_bytes(data)
    return True


def parse_tsv_pairs(path: Path) -> List[Tuple[str, str]]:
    if not path.exists():
        return []
    out: List[Tuple[str, str]] = []
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.strip():
            continue
        parts = line.split("\t")
        if len(parts) >= 2:
            out.append((parts[0].strip(), parts[1].strip()))
    return out


def strip_kegg_prefix(val: str) -> str:
    return val.split(":", 1)[1] if ":" in val else val


def chunked(seq: List[str], n: int) -> Iterable[List[str]]:
    for i in range(0, len(seq), n):
        yield seq[i : i + n]


def extract_kgml_reaction_ids(kgml_dir: Path) -> Set[str]:
    """Extract D39 reaction IDs from KGML <reaction> tags and <entry type='gene'> only."""
    rids: Set[str] = set()
    if not kgml_dir.exists():
        return rids
    for xml_path in sorted(kgml_dir.glob("*.xml")):
        try:
            tree = ET.parse(xml_path)
        except ET.ParseError:
            continue
        root = tree.getroot()
        for rxn in root.findall("reaction"):
            name = rxn.attrib.get("name", "")
            for tok in name.split():
                rid = strip_kegg_prefix(tok)
                if re.match(r"^R\d{5}$", rid):
                    rids.add(rid)
        for entry in root.findall("entry"):
            if entry.attrib.get("type") != "gene":
                continue
            rxn_attr = entry.attrib.get("reaction", "")
            for tok in rxn_attr.split():
                rid = strip_kegg_prefix(tok)
                if re.match(r"^R\d{5}$", rid):
                    rids.add(rid)
    return rids


def extract_equation_compound_ids(rxn_dir: Path) -> Set[str]:
    cpds: Set[str] = set()
    if not rxn_dir.exists():
        return cpds
    for txt in sorted(rxn_dir.glob("*.txt")):
        for entry in parse_kegg_flatfile_entries(txt.read_text(encoding="utf-8", errors="replace")):
            eq = " ".join(entry.get("EQUATION", []))
            for m in re.findall(r"\bC\d{5}\b", eq):
                cpds.add(m)
            for line in entry.get("RCLASS", []):
                for m in re.findall(r"\bC\d{5}\b", line):
                    cpds.add(m)
    return cpds


def collect_union_reactions() -> Tuple[Set[str], Dict[str, Set[str]]]:
    """Compute union of D39 reactions via ALL three joins."""
    join_sources: Dict[str, Set[str]] = defaultdict(set)

    # Join 1: link/rn/spd
    for _gene, rn in parse_tsv_pairs(RAW_KEGG / "link_rn_spd.tsv"):
        rid = strip_kegg_prefix(rn)
        if re.match(r"^R\d{5}$", rid):
            join_sources[rid].add("link_rn_spd")

    # Join 2: link/ko/spd join link/rn/ko
    ko_to_rn: Dict[str, Set[str]] = defaultdict(set)
    for ko, rn in parse_tsv_pairs(RAW_KEGG / "link_rn_ko.tsv"):
        ko_id = strip_kegg_prefix(ko)
        rid = strip_kegg_prefix(rn)
        if re.match(r"^R\d{5}$", rid):
            ko_to_rn[ko_id].add(rid)
    for _gene, ko in parse_tsv_pairs(RAW_KEGG / "link_ko_spd.tsv"):
        ko_id = strip_kegg_prefix(ko)
        for rid in ko_to_rn.get(ko_id, ()):
            join_sources[rid].add("ko_rn")

    # Join 3: KGML <reaction> entries in all spd pathways
    for rid in extract_kgml_reaction_ids(RAW_KGML):
        join_sources[rid].add("kgml")

    return set(join_sources.keys()), join_sources


def parse_kegg_flatfile_entries(text: str) -> List[Dict[str, List[str]]]:
    entries: List[Dict[str, List[str]]] = []
    current: Dict[str, List[str]] = {}
    last_key: Optional[str] = None
    for raw_line in text.splitlines():
        if raw_line.startswith("///"):
            if current:
                entries.append(current)
                current = {}
                last_key = None
            continue
        if not raw_line.strip():
            continue
        if len(raw_line) >= 12 and raw_line[:12].strip():
            key = raw_line[:12].strip()
            val = raw_line[12:].strip()
            current.setdefault(key, []).append(val)
            last_key = key
        elif last_key is not None:
            current[last_key].append(raw_line[12:].strip())
    if current:
        entries.append(current)
    return entries


def parse_next_link(link_header: Optional[str]) -> Optional[str]:
    if not link_header:
        return None
    m = re.search(r'<([^>]+)>;\s*rel="next"', link_header)
    return m.group(1) if m else None


def fetch_uniprot_proteome(force: bool = False) -> int:
    RAW_UNIPROT.mkdir(parents=True, exist_ok=True)
    meta_path = RAW_UNIPROT / "fetch_meta.json"
    if meta_path.exists() and not force:
        info = json.loads(meta_path.read_text(encoding="utf-8"))
        print(f"UniProt UP000001452 already cached: {info.get('total_entries')} entries in {info.get('pages')} pages")
        return info.get("total_entries", 0)

    # Clear old pages on force
    for old in RAW_UNIPROT.glob("up000001452_page_*.json"):
        old.unlink()

    url: Optional[str] = (
        "https://rest.uniprot.org/uniprotkb/search?"
        "query=proteome:UP000001452&format=json&size=500"
    )
    page = 1
    total = 0
    while url:
        print(f"Fetching UniProt UP000001452 page {page}...")
        body, headers = polite_get_with_headers(url, timeout=90)
        page_path = RAW_UNIPROT / f"up000001452_page_{page:02d}.json"
        page_path.write_bytes(body)
        payload = json.loads(body.decode("utf-8"))
        n = len(payload.get("results", []))
        total += n
        print(f"  saved {n} entries (running total: {total})")
        link_hdr = headers.get("Link") or headers.get("link")
        url = parse_next_link(link_hdr)
        page += 1

    meta_path.write_text(
        json.dumps({"proteome": "UP000001452", "pages": page - 1, "total_entries": total}, indent=2),
        encoding="utf-8",
    )
    return total


def cmd_fetch_core(force: bool = False) -> None:
    RAW_KEGG.mkdir(parents=True, exist_ok=True)
    RAW_KGML.mkdir(parents=True, exist_ok=True)
    RAW_RXN_DIR.mkdir(parents=True, exist_ok=True)
    RAW_CPD_DIR.mkdir(parents=True, exist_ok=True)

    bulk_endpoints = [
        ("info_spd.txt", "https://rest.kegg.jp/info/spd"),
        ("list_spd.tsv", "https://rest.kegg.jp/list/spd"),
        ("list_pathway_spd.tsv", "https://rest.kegg.jp/list/pathway/spd"),
        ("link_pathway_spd.tsv", "https://rest.kegg.jp/link/pathway/spd"),
        ("link_ko_spd.tsv", "https://rest.kegg.jp/link/ko/spd"),
        ("link_ec_spd.tsv", "https://rest.kegg.jp/link/enzyme/spd"),
        ("link_rn_ec.tsv", "https://rest.kegg.jp/link/reaction/enzyme"),
        ("link_rn_spd.tsv", "https://rest.kegg.jp/link/reaction/spd"),
        ("link_rn_ko.tsv", "https://rest.kegg.jp/link/reaction/ko"),
        ("conv_uniprot_spd.tsv", "https://rest.kegg.jp/conv/uniprot/spd"),
        ("list_reaction.tsv", "https://rest.kegg.jp/list/reaction"),
        ("list_compound.tsv", "https://rest.kegg.jp/list/compound"),
        ("link_chebi_compound.tsv", "https://rest.kegg.jp/link/chebi/compound"),
        ("link_pubchem_compound.tsv", "https://rest.kegg.jp/link/pubchem/compound"),
        ("link_rclass_reaction.tsv", "https://rest.kegg.jp/link/rclass/reaction"),
        ("list_rclass.tsv", "https://rest.kegg.jp/list/rclass"),
    ]
    print("=== Step 1: KEGG bulk tables ===")
    for fname, url in bulk_endpoints:
        dest = RAW_KEGG / fname
        try:
            fetched = fetch_to_file(url, dest, force=force)
            status = "fetched" if fetched else "cached"
            print(f"  {fname}: {status} ({dest.stat().st_size} bytes)")
        except urllib.error.HTTPError as e:
            if e.code in (400, 404):
                print(f"  [SKIP HTTP {e.code}] {fname}: {url}", file=sys.stderr)
                if not dest.exists():
                    dest.write_text("", encoding="utf-8")
            else:
                raise

    print("=== Step 2: UniProtKB proteome UP000001452 ===")
    fetch_uniprot_proteome(force=force)

    print("=== Step 3: KGML files for all spd pathways ===")
    pw_ids = [strip_kegg_prefix(pw) for pw, _name in parse_tsv_pairs(RAW_KEGG / "list_pathway_spd.tsv")]
    print(f"  Found {len(pw_ids)} spd pathways")
    kgml_failed: List[Dict[str, str]] = []
    fetched_cnt = 0
    for idx, pw_id in enumerate(pw_ids, 1):
        dest = RAW_KGML / f"{pw_id}.xml"
        if dest.exists() and dest.stat().st_size > 0 and not force:
            continue
        url = f"https://rest.kegg.jp/get/{pw_id}/kgml"
        try:
            fetch_to_file(url, dest, force=force)
            fetched_cnt += 1
        except Exception as e:
            kgml_failed.append({"pathway": pw_id, "error": str(e)})
            print(f"  [WARN] KGML failed {pw_id}: {e}", file=sys.stderr)
        if idx % 20 == 0 or idx == len(pw_ids):
            print(f"  KGML progress: {idx}/{len(pw_ids)} (newly fetched: {fetched_cnt}, failed: {len(kgml_failed)})")
    (RAW_KEGG / "kgml_failed.json").write_text(json.dumps(kgml_failed, indent=2), encoding="utf-8")

    print("=== Step 4: Union reactions (link/rn/spd U ko->rn U KGML) ===")
    rxn_ids, join_sources = collect_union_reactions()
    rxn_list = sorted(rxn_ids)
    j1 = sum(1 for r in rxn_list if "link_rn_spd" in join_sources[r])
    j2 = sum(1 for r in rxn_list if "ko_rn" in join_sources[r])
    j3 = sum(1 for r in rxn_list if "kgml" in join_sources[r])
    print(f"  Union total: {len(rxn_list)} (link/rn/spd={j1}, ko->rn={j2}, kgml={j3})")
    (RAW_KEGG / "union_reaction_ids.json").write_text(json.dumps(rxn_list, indent=2), encoding="utf-8")

    # Determine which reaction IDs are already cached across all existing batch files
    cached_rids: Set[str] = set()
    for txt_path in sorted(RAW_RXN_DIR.glob("*.txt")):
        for entry in parse_kegg_flatfile_entries(txt_path.read_text(encoding="utf-8", errors="replace")):
            e_line = (entry.get("ENTRY") or [""])[0]
            m = re.match(r"^(R\d{5})\b", e_line)
            if m:
                cached_rids.add(m.group(1))
    missing_rxns = [r for r in rxn_list if (force or r not in cached_rids)]
    print(f"  RXN cached on disk: {len(cached_rids & set(rxn_list))}/{len(rxn_list)}, to fetch: {len(missing_rxns)}")

    rxn_failed: List[Dict[str, str]] = []
    batches = list(chunked(missing_rxns, 10))
    for i, batch in enumerate(batches, 1):
        dest = RAW_RXN_DIR / f"d39_batch_{i:03d}.txt"
        url = "https://rest.kegg.jp/get/" + "+".join(f"rn:{r}" for r in batch)
        try:
            fetch_to_file(url, dest, force=True)
        except Exception as e:
            rxn_failed.append({"batch": f"{i:03d}", "ids": ",".join(batch), "error": str(e)})
            print(f"  [WARN] RXN batch {i} failed: {e}", file=sys.stderr)
        if i % 10 == 0 or i == len(batches):
            print(f"  RXN batches: {i}/{len(batches)} (failed: {len(rxn_failed)})")
    (RAW_KEGG / "rxn_failed.json").write_text(json.dumps(rxn_failed, indent=2), encoding="utf-8")

    print("=== Step 5: Compound flatfiles for all D39 reaction compounds ===")
    cpd_set: Set[str] = set()
    rxn_set = set(rxn_list)
    for txt_path in sorted(RAW_RXN_DIR.glob("*.txt")):
        for entry in parse_kegg_flatfile_entries(txt_path.read_text(encoding="utf-8", errors="replace")):
            e_line = (entry.get("ENTRY") or [""])[0]
            m = re.match(r"^(R\d{5})\b", e_line)
            if not m or m.group(1) not in rxn_set:
                continue
            eq = " ".join(entry.get("EQUATION", []))
            for cm in re.findall(r"\bC\d{5}\b", eq):
                cpd_set.add(cm)
            for line in entry.get("RCLASS", []):
                for cm in re.findall(r"\bC\d{5}\b", line):
                    cpd_set.add(cm)
    # Also ensure key Fig. S13A/C and cofactor compounds are included
    cpd_set.update(STANDARD_COFACTOR_LABELS.keys())
    cpd_list = sorted(c for c in cpd_set if re.match(r"^C\d{5}$", c))
    print(f"  Unique reaction/cofactor compounds: {len(cpd_list)}")
    (RAW_KEGG / "reaction_compound_ids.json").write_text(json.dumps(cpd_list, indent=2), encoding="utf-8")

    cached_cpds: Set[str] = set()
    for txt_path in sorted(RAW_CPD_DIR.glob("*.txt")):
        for entry in parse_kegg_flatfile_entries(txt_path.read_text(encoding="utf-8", errors="replace")):
            e_line = (entry.get("ENTRY") or [""])[0]
            m = re.match(r"^(C\d{5})\b", e_line)
            if m:
                cached_cpds.add(m.group(1))
    missing_cpds = [c for c in cpd_list if (force or c not in cached_cpds)]
    print(f"  CPD cached on disk: {len(cached_cpds & set(cpd_list))}/{len(cpd_list)}, to fetch: {len(missing_cpds)}")

    cpd_failed: List[Dict[str, str]] = []
    cbatches = list(chunked(missing_cpds, 10))
    for i, batch in enumerate(cbatches, 1):
        dest = RAW_CPD_DIR / f"d39_batch_{i:03d}.txt"
        url = "https://rest.kegg.jp/get/" + "+".join(f"cpd:{c}" for c in batch)
        try:
            fetch_to_file(url, dest, force=True)
        except Exception as e:
            cpd_failed.append({"batch": f"{i:03d}", "ids": ",".join(batch), "error": str(e)})
            print(f"  [WARN] CPD batch {i} failed: {e}", file=sys.stderr)
        if i % 20 == 0 or i == len(cbatches):
            print(f"  CPD batches: {i}/{len(cbatches)} (failed: {len(cpd_failed)})")
    (RAW_KEGG / "cpd_failed.json").write_text(json.dumps(cpd_failed, indent=2), encoding="utf-8")
    print("=== Core fetch complete ===")


def cmd_fetch_mol(force: bool = False) -> None:
    RAW_MOL_DIR.mkdir(parents=True, exist_ok=True)
    ids_path = RAW_KEGG / "reaction_compound_ids.json"
    if not ids_path.exists():
        raise SystemExit("Run --fetch-core first to produce reaction_compound_ids.json")
    cpd_list: List[str] = json.loads(ids_path.read_text(encoding="utf-8"))
    failed_path = RAW_KEGG / "mol_failed.json"
    prev_failed: Dict[str, str] = {}
    if failed_path.exists() and not force:
        for item in json.loads(failed_path.read_text(encoding="utf-8")):
            prev_failed[item["id"]] = item["error"]

    mol_failed: List[Dict[str, str]] = []
    fetched = 0
    skipped_cached = 0
    for idx, cid in enumerate(cpd_list, 1):
        dest = RAW_MOL_DIR / f"{cid}.mol"
        if dest.exists() and dest.stat().st_size > 0 and not force:
            skipped_cached += 1
            continue
        if cid in prev_failed and not force:
            mol_failed.append({"id": cid, "error": prev_failed[cid]})
            continue
        url = f"https://rest.kegg.jp/get/cpd:{cid}/mol"
        try:
            data = polite_get(url, timeout=30, retries=2)
            text = data.decode("utf-8", errors="replace")
            if "M  END" in text or "V2000" in text or "V3000" in text:
                dest.write_bytes(data)
                fetched += 1
            else:
                mol_failed.append({"id": cid, "error": "empty_or_non_mol_response"})
        except urllib.error.HTTPError as e:
            mol_failed.append({"id": cid, "error": f"HTTP {e.code}"})
        except Exception as e:
            mol_failed.append({"id": cid, "error": str(e)})
        if idx % 50 == 0 or idx == len(cpd_list):
            print(f"  MOL progress: {idx}/{len(cpd_list)} (fetched={fetched}, cached={skipped_cached}, failed={len(mol_failed)})")
            # Checkpoint failures progressively
            failed_path.write_text(json.dumps(mol_failed, indent=2), encoding="utf-8")

    failed_path.write_text(json.dumps(mol_failed, indent=2), encoding="utf-8")
    print(f"=== MOL fetch complete: fetched={fetched}, cached={skipped_cached}, failed={len(mol_failed)} ===")


# ---------------------------------------------------------------------------
# Cofactor classification & curation tables
# ---------------------------------------------------------------------------

STANDARD_COFACTOR_LABELS: Dict[str, str] = {
    "C00001": "H2O",
    "C00002": "ATP",
    "C00003": "NAD+",
    "C00004": "NADH",
    "C00005": "NADPH",
    "C00006": "NADP+",
    "C00007": "O2",
    "C00008": "ADP",
    "C00009": "Pi",
    "C00010": "CoA",
    "C00011": "CO2",
    "C00013": "PPi",
    "C00014": "NH3",
    "C00015": "UDP",
    "C00016": "FAD",
    "C00018": "PLP",
    "C00019": "SAM",
    "C00020": "AMP",
    "C00021": "SAH",
    "C00024": "Acetyl-CoA",
    "C00025": "L-Glu",
    "C00026": "2-Oxoglutarate",
    "C00027": "H2O2",
    "C00028": "Acceptor",
    "C00030": "Reduced acceptor",
    "C00035": "GDP",
    "C00044": "GTP",
    "C00055": "CMP",
    "C00061": "FMN",
    "C00063": "CTP",
    "C00075": "UTP",
    "C00080": "H+",
    "C00083": "Malonyl-CoA",
    "C00091": "Succinyl-CoA",
    "C00101": "THF",
    "C00105": "UMP",
    "C00112": "CDP",
    "C00125": "Ferricytochrome c",
    "C00126": "Ferrocytochrome c",
    "C00131": "dATP",
    "C00134": "Putrescine",
    "C00138": "Reduced ferredoxin",
    "C00139": "Oxidized ferredoxin",
    "C00143": "5,10-CH2-THF",
    "C00144": "GMP",
    "C00173": "Acyl-ACP",
    "C00206": "dADP",
    "C00229": "ACP",
    "C00234": "10-CHO-THF",
    "C00239": "dCMP",
    "C00286": "dGTP",
    "C00288": "HCO3-",
    "C00342": "Thioredoxin",
    "C00343": "Thioredoxin disulfide",
    "C00360": "dAMP",
    "C00361": "dGDP",
    "C00362": "dGMP",
    "C00363": "dTDP",
    "C00364": "dTMP",
    "C00365": "dUMP",
    "C00399": "Ubiquinone",
    "C00390": "Ubiquinol",
    "C00415": "DHF",
    "C00440": "5-CH3-THF",
    "C00445": "5,10-CH=THF",
    "C00458": "dCTP",
    "C00459": "dTTP",
    "C00460": "dUTP",
    "C00531": "Und-PP",
    "C00705": "dCDP",
    "C01209": "Malonyl-ACP",
    "C01352": "FADH2",
    "C01847": "FMNH2",
    "C03121": "Und-P",
    "C03939": "Acetyl-ACP",
    "C04574": "Und-PP",
    "C05745": "Acyl-ACP",
    "C17556": "Und-P",
    "C00689": "alpha,alpha'-Trehalose 6-phosphate",
}
# Fix C00689 out of cofactors
STANDARD_COFACTOR_LABELS.pop("C00689", None)
# Note KEGG IDs for Und-P / Und-PP (C17556 = Und-P, C04574 = di-trans,poly-cis-Undecaprenyl diphosphate)
COFACTOR_IDS_CORE: Set[str] = {
    "C00001", "C00002", "C00003", "C00004", "C00005", "C00006", "C00007",
    "C00008", "C00009", "C00010", "C00011", "C00013", "C00014", "C00015",
    "C00016", "C00018", "C00019", "C00020", "C00021", "C00027", "C00028",
    "C00030", "C00035", "C00044", "C00055", "C00061", "C00063", "C00075",
    "C00080", "C00101", "C00105", "C00112", "C00125", "C00126", "C00138",
    "C00139", "C00143", "C00144", "C00229", "C00234", "C00288", "C00342",
    "C00343", "C00363", "C00390", "C00399", "C00415", "C00440", "C00445",
    "C00459", "C01352", "C01847",
}

# Paired cofactors: only treat as cofactor pair if BOTH partners appear on opposite sides
COFACTOR_PAIRS: List[Tuple[Set[str], Set[str]]] = [
    ({"C00002"}, {"C00008", "C00020"}),  # ATP / ADP or AMP
    ({"C00063"}, {"C00112", "C00055"}),  # CTP / CDP or CMP
    ({"C00075"}, {"C00015", "C00105"}),  # UTP / UDP or UMP
    ({"C00044"}, {"C00035", "C00144"}),  # GTP / GDP or GMP
    ({"C00459"}, {"C00363", "C00364"}),  # dTTP / dTDP or dTMP
    ({"C00460"}, {"C00365"}),            # dUTP / dUMP
    ({"C00003"}, {"C00004"}),            # NAD+ / NADH
    ({"C00006"}, {"C00005"}),            # NADP+ / NADPH
    ({"C00016"}, {"C01352"}),            # FAD / FADH2
    ({"C00061"}, {"C01847"}),            # FMN / FMNH2
    ({"C00024"}, {"C00010"}),            # Acetyl-CoA / CoA
    ({"C00091"}, {"C00010"}),            # Succinyl-CoA / CoA
    ({"C00083"}, {"C00010"}),            # Malonyl-CoA / CoA
    ({"C00173", "C01209", "C03939", "C05745"}, {"C00229"}),  # Acyl-ACP / ACP
    ({"C00025"}, {"C00026"}),            # L-Glu / 2-Oxoglutarate (transamination)
    ({"C00019"}, {"C00021"}),            # SAM / SAH
    ({"C00101"}, {"C00415", "C00143", "C00440", "C00234", "C00445"}),  # THF family
    ({"C04574", "C00531"}, {"C17556", "C03121"}),  # Und-PP / Und-P
    ({"C00342"}, {"C00343"}),            # Thioredoxin red / ox
    ({"C00138"}, {"C00139"}),            # Ferredoxin red / ox
    ({"C00028"}, {"C00030"}),            # Acceptor / reduced
]

# Known cofactor RCLASS IDs (KEGG RCLASS entries that represent currency/cofactor transforms)
KNOWN_COFACTOR_RCLASSES: Set[str] = {
    "RC00001",  # ATP-ADP / NTP-NDP
    "RC00002",  # ATP-AMP / NTP-NMP
    "RC00004",  # CoA / acyl-CoA
    "RC00005",  # UDP/dTDP sugar transfer
    "RC00006",  # NAD+/NADH, NADP+/NADPH
    "RC00008",  # O2 / H2O etc.
    "RC00010",  # SAM/SAH
    "RC00012",  # FAD/FADH2
    "RC00015",  # CoA/ACP
    "RC00020",  # Pi / PPi
    "RC00041",  # L-Glu / 2-oxoglutarate (sometimes main in GdhA!)
}

# Small inorganic/currency species always treated as cofactors when paired with organic main species
SMALL_INORGANIC_COFACTORS: Set[str] = {
    "C00001", "C00007", "C00009", "C00011", "C00013", "C00014", "C00027", "C00080", "C00288"
}

# Curated Fig. S13A/C + key metabolic anchor display names & honest nomenclature notes
CURATED_LOCUS_OVERRIDES: Dict[str, Dict[str, str]] = {
    "spd_0377": {"gene": "lysC", "display_protein": "Aspartokinase 3"},
    "spd_0900": {"gene": "asd", "display_protein": "Asd"},
    "spd_1195": {"gene": "hom", "display_protein": "Hom"},
    "spd_1406": {
        "gene": "metA",
        "display_protein": "MetA",
        "note": "KEGG/UniProt verified locus for MetA (homoserine O-succinyltransferase/O-acetyltransferase, EC 2.3.1.31 / 2.3.1.46).",
    },
    "spd_1408": {
        "note": (
            "Older/Fig. S13A references sometimes cite spd_1408 for MetA; in KEGG/UniProt D39 "
            "(NC_008533.2 / UP000001452), spd_1408 is annotated as a hypothetical protein, while metA is spd_1406."
        ),
    },
    "spd_1353": {"gene": "metB", "display_protein": "MetB"},
    "spd_1352": {"gene": "metC", "display_protein": "MetC"},
    "spd_0510": {"gene": "metE", "display_protein": "MetE"},
    "spd_1194": {"gene": "thrB", "display_protein": "ThrB"},
    "spd_1877": {"gene": "thrC", "display_protein": "ThrC"},
    "spd_0409": {"gene": "ilvA", "display_protein": "IlvA"},
    "spd_0404": {"gene": "ilvI", "display_protein": "IlvI"},
    "spd_0405": {"gene": "ilvH", "display_protein": "IlvH"},
    "spd_0406": {"gene": "ilvC", "display_protein": "IlvC"},
    "spd_1956": {"gene": "ilvD", "display_protein": "IlvD"},
    "spd_0749": {"gene": "ilvE", "display_protein": "IlvE"},
    "spd_0901": {"gene": "dapA", "display_protein": "DapA"},
    "spd_1387": {"gene": "dapB", "display_protein": "DapB"},
    "spd_1923": {"gene": "dapH", "display_protein": "DapH"},
    "spd_0041": {
        "gene": "dapX",
        "display_protein": "DapX",
        "note": "Labeled DapX in Fig. S13A (acetyl-DAP pathway); annotated as araT (aromatic amino acid aminotransferase) in KEGG/UniProt.",
    },
    "spd_1922": {
        "gene": "dapL",
        "display_protein": "DapL",
        "note": (
            "Labeled DapL in Fig. S13A (acetyl-DAP pathway); in KEGG/UniProt D39, SPD_1922 is annotated as "
            "a peptidase M20/M25/M40 family protein (EC 3.5.1.47, KO K05823, R02733: N-acetyldiaminopimelate "
            "deacetylase / DapE family) rather than LL-DAP aminotransferase (EC 2.6.1.83)."
        ),
    },
    "spd_1775": {"gene": "lysA", "display_protein": "LysA"},
    "spd_1667": {"gene": "amiF", "display_protein": "AmiF"},
    "spd_1668": {"gene": "amiE", "display_protein": "AmiE"},
    "spd_1669": {"gene": "amiD", "display_protein": "AmiD"},
    "spd_1670": {"gene": "amiC", "display_protein": "AmiC"},
    "spd_1671": {"gene": "amiA", "display_protein": "AmiA"},
    "spd_0411": {"gene": "lysX", "display_protein": "LysX"},
    "spd_0412": {"gene": "lysY", "display_protein": "LysY"},
    "spd_1098": {"gene": "glnP", "display_protein": "GlnP"},
    "spd_1099": {"gene": "glnQ", "display_protein": "GlnQ"},
    "spd_1158": {"gene": "gdhA", "display_protein": "GdhA"},
    "spd_0448": {"gene": "glnA", "display_protein": "GlnA"},
    "spd_1853": {"gene": "ackA", "display_protein": "AckA"},
    "spd_0244": {
        "gene": "cdsA",
        "display_protein": "CdsA",
        "note": "KEGG/UniProt verified locus for CdsA (phosphatidate cytidylyltransferase, EC 2.7.7.41, 7 TM helices).",
    },
    "spd_0290": {
        "note": (
            "Brief/draft references sometimes cite spd_0290 for CdsA; in KEGG/UniProt D39 "
            "(NC_008533.2 / UP000001452), spd_0290 is a PfkB family carbohydrate kinase (EC 2.7.1.45, R01541), "
            "while cdsA is spd_0244."
        ),
    },
}


# ---------------------------------------------------------------------------
# Parsing helpers
# ---------------------------------------------------------------------------

def parse_equation_side(side_str: str) -> List[Tuple[str, float]]:
    """Parse one side of a KEGG equation into [(Cxxxxx, stoich), ...]."""
    items: List[Tuple[str, float]] = []
    for raw_term in re.split(r"\s+\+\s+", side_str.strip()):
        term = raw_term.strip()
        if not term:
            continue
        # Match optional stoichiometric coefficient: e.g. "2 C00002", "(n+1) C00001", "n C00001"
        m = re.match(r"^(?:(\d+(?:\.\d+)?)\s+|\(?(?:n|m|n\+1|n-1|2n)\)?\s+)?([CG]\d{5})\b", term)
        if not m:
            continue
        stoich_str, cid = m.group(1), m.group(2)
        if not cid.startswith("C"):
            # Skip glycan Gxxxxx if not a C-number, or keep? Keep Cxxxxx primarily
            # Wait: let's keep Gxxxxx too so no reaction side is silently dropped!
            pass
        stoich = float(stoich_str) if stoich_str else 1.0
        if stoich.is_integer():
            stoich = int(stoich)  # type: ignore[assignment]
        items.append((cid, stoich))
    return items


def parse_rclass_pairs(rclass_lines: List[str]) -> Tuple[List[str], List[Tuple[str, str, str]]]:
    """Return (rclass_ids, [(rc_id, cpd1, cpd2), ...])."""
    rc_ids: List[str] = []
    pairs: List[Tuple[str, str, str]] = []
    for line in rclass_lines:
        parts = line.split()
        if not parts:
            continue
        rc_id = parts[0]
        if re.match(r"^RC\d{5}$", rc_id) and rc_id not in rc_ids:
            rc_ids.append(rc_id)
        for tok in parts[1:]:
            if "_" in tok:
                a, b = tok.split("_", 1)
                if re.match(r"^C\d{5}$", a) and re.match(r"^C\d{5}$", b):
                    pairs.append((rc_id, a, b))
    return rc_ids, pairs


def infer_transporter_type(product: str, gene: str, keywords: Set[str], tm_helices: int, cc_func: str) -> Optional[str]:
    text = f"{product} {gene} {cc_func}".lower()
    has_transport_kw = ("transport" in keywords) or ("pts system" in text) or ("transporter" in text) or ("permease" in text) or ("antiporter" in text) or ("symporter" in text) or ("flippase" in text) or ("efflux" in text) or ("porin" in text) or ("channel" in text) or ("abc " in text)
    if not has_transport_kw and tm_helices < 2:
        return None
    if re.search(r"\bpts\b|phosphotransferase system.*(?:eiic|eiib|eiia|subunit)", text):
        return "PTS"
    if re.search(r"\babc\b|atp-binding cassette|binding-protein-dependent", text):
        return "ABC"
    if re.search(r"\bmfs\b|major facilitator", text):
        return "MFS"
    if re.search(r"\bapc\b|amino acid-polyamine-organocation|amino acid permease", text):
        return "APC"
    if re.search(r"\bmate\b|multidrug and toxic compound extrusion", text):
        return "MATE"
    if re.search(r"\brnd\b|resistance-nodulation-division", text):
        return "RND"
    if re.search(r"\bsmr\b|small multidrug resistance", text):
        return "SMR"
    if re.search(r"\bflippase\b|mviN|murj|wzx", text):
        return "flippase"
    if re.search(r"\batpase\b.*(?:p-type|v-type|f-type|transport|export|import|ca2\+|mg2\+|na\+|k\+|h\+)", text):
        return "ATPase"
    if re.search(r"\bantiporter\b", text):
        return "antiporter"
    if re.search(r"\bsymporter\b", text):
        return "symporter"
    if re.search(r"\bpermease\b|\btransporter\b|\bchannel\b|\befflux\b|\bcarrier\b", text):
        return "transporter"
    return None


def infer_compartment(subcell_texts: List[str], keywords: Set[str], tm_helices: int, signal_peptide: bool, product: str) -> str:
    joined = " | ".join(subcell_texts).lower()
    prod_l = product.lower()
    # Explicit UniProt subcellular location / keywords first
    if "lipoprotein" in keywords or "lipoprotein" in prod_l:
        return "lipoprotein"
    if "cell wall" in joined or "cell wall" in keywords or "peptidoglycan" in joined:
        if "anchored" in joined or "sortase" in prod_l or "surface" in joined or "lp_xtg" in prod_l:
            return "cell_wall"
    if tm_helices >= 1 or "multi-pass membrane" in keywords or "single-pass membrane" in keywords or "membrane" in joined:
        if "cell membrane" in joined or "membrane" in joined or tm_helices >= 1:
            return "membrane"
    if "secreted" in joined or "extracellular" in joined or "secreted" in keywords:
        return "extracellular"
    if signal_peptide and tm_helices == 0:
        if "cell wall" in joined or "choline binding" in prod_l or "choline-binding" in prod_l:
            return "cell_wall"
        return "extracellular"
    if "cytoplasm" in joined or "cytoplasm" in keywords:
        return "cytoplasm"
    if tm_helices == 0 and not signal_peptide:
        return "cytoplasm" if joined or keywords else "unknown"
    return "unknown"


def load_uniprot_by_locus() -> Tuple[Dict[str, Dict[str, Any]], Dict[str, Dict[str, Any]]]:
    """Load cached UP000001452 JSON pages indexed by lowercase locus and UniProt accession."""
    by_locus: Dict[str, Dict[str, Any]] = {}
    by_acc: Dict[str, Dict[str, Any]] = {}
    pages = sorted(RAW_UNIPROT.glob("up000001452_page_*.json"))
    for p in pages:
        payload = json.loads(p.read_text(encoding="utf-8"))
        for entry in payload.get("results", []):
            acc = entry.get("primaryAccession", "")
            if acc:
                by_acc[acc] = entry
            # Extract ordered locus names
            loci: List[str] = []
            for g in entry.get("genes", []):
                for oln in g.get("orderedLocusNames", []):
                    val = oln.get("value", "")
                    if val:
                        loci.append(val.lower())
            # Also check KEGG cross-refs
            for xref in entry.get("uniProtKBCrossReferences", []):
                if xref.get("database") == "KEGG":
                    kid = xref.get("id", "")
                    if kid.lower().startswith("spd:"):
                        loci.append(kid.split(":", 1)[1].lower())
            for loc in loci:
                # Prefer reviewed or longer/better annotated if collision
                if loc not in by_locus:
                    by_locus[loc] = entry
                else:
                    old_type = by_locus[loc].get("entryType", "")
                    new_type = entry.get("entryType", "")
                    if "reviewed" in new_type.lower() and "unreviewed" in new_type.lower() is False and "unreviewed" in old_type.lower():
                        by_locus[loc] = entry
    return by_locus, by_acc


def extract_uniprot_details(entry: Optional[Dict[str, Any]]) -> Dict[str, Any]:
    if not entry:
        return {
            "uniprot": None,
            "gene": None,
            "product": None,
            "ec": [],
            "tm_helices": 0,
            "signal_peptide": False,
            "subcell_texts": [],
            "keywords": set(),
            "cc_function": "",
            "is_lipoprotein_signal": False,
        }
    acc = entry.get("primaryAccession")
    gene = None
    for g in entry.get("genes", []):
        gn = g.get("geneName", {})
        if gn.get("value"):
            gene = gn["value"]
            break
    # Protein description
    desc = entry.get("proteinDescription", {})
    product = None
    ec_list: List[str] = []
    rec = desc.get("recommendedName")
    if rec:
        product = rec.get("fullName", {}).get("value")
        for ec in rec.get("ecNumbers", []):
            if ec.get("value"):
                ec_list.append(ec["value"])
    if not product:
        for sub in desc.get("submissionNames", []):
            val = sub.get("fullName", {}).get("value")
            if val:
                product = val
            for ec in sub.get("ecNumbers", []):
                if ec.get("value") and ec["value"] not in ec_list:
                    ec_list.append(ec["value"])
            if product:
                break

    # Features: TRANSMEM, SIGNAL, LIPID
    tm_helices = 0
    signal_peptide = False
    is_lipo = False
    for ft in entry.get("features", []):
        ft_type = ft.get("type", "")
        if ft_type == "Transmembrane":
            tm_helices += 1
        elif ft_type == "Signal":
            signal_peptide = True
        elif ft_type == "Lipid moiety-binding region":
            is_lipo = True

    # Comments: SUBCELLULAR LOCATION, FUNCTION, CATALYTIC ACTIVITY EC
    subcell_texts: List[str] = []
    cc_func_parts: List[str] = []
    for c in entry.get("comments", []):
        ctype = c.get("commentType", "")
        if ctype == "SUBCELLULAR LOCATION":
            for sl in c.get("subcellularLocations", []):
                loc_val = sl.get("location", {}).get("value")
                if loc_val:
                    subcell_texts.append(loc_val)
                topo_val = sl.get("topology", {}).get("value")
                if topo_val:
                    subcell_texts.append(topo_val)
        elif ctype == "FUNCTION":
            for t in c.get("texts", []):
                if t.get("value"):
                    cc_func_parts.append(t["value"])
        elif ctype == "CATALYTIC ACTIVITY":
            ec = c.get("reaction", {}).get("ecNumber")
            if ec and ec not in ec_list:
                ec_list.append(ec)

    keywords = {kw.get("name", "").lower() for kw in entry.get("keywords", []) if kw.get("name")}
    if is_lipo:
        keywords.add("lipoprotein")

    return {
        "uniprot": acc,
        "gene": gene,
        "product": product,
        "ec": ec_list,
        "tm_helices": tm_helices,
        "signal_peptide": signal_peptide,
        "subcell_texts": subcell_texts,
        "keywords": keywords,
        "cc_function": " ".join(cc_func_parts),
        "is_lipoprotein_signal": is_lipo,
    }


def make_display_protein(gene: Optional[str], product: str, locus_lower: str) -> str:
    ov = CURATED_LOCUS_OVERRIDES.get(locus_lower)
    if ov and "display_protein" in ov:
        return ov["display_protein"]
    if gene and not re.match(r"^spd_\d+", gene, re.I) and not re.match(r"^SPD_RS\d+", gene, re.I):
        # Capitalize first letter nicely (e.g. ackA -> AckA)
        return gene[0].upper() + gene[1:] if len(gene) > 1 else gene.upper()
    if product:
        # Shorten noisy prefixes
        short = re.sub(r"\s*\[EC:[^\]]+\]", "", product).strip()
        if len(short) > 60:
            short = short[:57].rstrip() + "..."
        return short
    return locus_lower.upper()


def parse_kgml_all(pw_names: Dict[str, str]) -> Tuple[Dict[str, Any], Dict[str, Set[str]], Dict[str, Dict[str, Tuple[Set[str], Set[str]]]]]:
    """Parse all KGML XMLs.

    Returns:
      - pathways_out: dict ready for data/d39_pathways_kegg.json
      - rxn_to_pathways: Rxxxxx -> set of spdXXXXX
      - kgml_rxn_roles: Rxxxxx -> {pw_id: (substrate_cpds, product_cpds)}
    """
    pathways_out: Dict[str, Any] = {}
    rxn_to_pathways: Dict[str, Set[str]] = defaultdict(set)
    kgml_rxn_roles: Dict[str, Dict[str, Tuple[Set[str], Set[str]]]] = defaultdict(dict)

    for xml_path in sorted(RAW_KGML.glob("*.xml")):
        pw_id = xml_path.stem
        try:
            tree = ET.parse(xml_path)
        except ET.ParseError as e:
            print(f"  [WARN] Bad XML {xml_path.name}: {e}", file=sys.stderr)
            continue
        root = tree.getroot()
        entries: List[Dict[str, Any]] = []
        for el in root.findall("entry"):
            g = el.find("graphics")
            gfx = None
            if g is not None:
                gfx = {
                    "name": g.attrib.get("name", ""),
                    "type": g.attrib.get("type", ""),
                    "x": _to_num(g.attrib.get("x")),
                    "y": _to_num(g.attrib.get("y")),
                    "width": _to_num(g.attrib.get("width")),
                    "height": _to_num(g.attrib.get("height")),
                    "fgcolor": g.attrib.get("fgcolor", ""),
                    "bgcolor": g.attrib.get("bgcolor", ""),
                }
                coords_attr = g.attrib.get("coords")
                if coords_attr:
                    gfx["coords"] = coords_attr
            ent_obj = {
                "id": el.attrib.get("id", ""),
                "name": el.attrib.get("name", ""),
                "type": el.attrib.get("type", ""),
                "link": el.attrib.get("link", ""),
                "reaction": el.attrib.get("reaction", ""),
                "graphics": gfx,
            }
            # Extract clean gene loci / reaction IDs / compound IDs
            toks = [strip_kegg_prefix(t) for t in ent_obj["name"].split()]
            if ent_obj["type"] == "gene":
                ent_obj["genes"] = [t.lower() for t in toks]
            elif ent_obj["type"] == "compound":
                ent_obj["compounds"] = [t for t in toks if re.match(r"^[CG]\d{5}$", t)]
            if ent_obj["reaction"] and ent_obj["type"] == "gene":
                ent_obj["reactions"] = [
                    strip_kegg_prefix(t) for t in ent_obj["reaction"].split() if re.match(r"^R\d{5}$", strip_kegg_prefix(t))
                ]
                for rid in ent_obj["reactions"]:
                    rxn_to_pathways[rid].add(pw_id)
            elif ent_obj["reaction"]:
                ent_obj["reactions"] = [
                    strip_kegg_prefix(t) for t in ent_obj["reaction"].split() if re.match(r"^R\d{5}$", strip_kegg_prefix(t))
                ]
            entries.append(ent_obj)

        relations: List[Dict[str, Any]] = []
        for rel in root.findall("relation"):
            subtypes = [
                {"name": st.attrib.get("name", ""), "value": st.attrib.get("value", "")}
                for st in rel.findall("subtype")
            ]
            relations.append({
                "entry1": rel.attrib.get("entry1", ""),
                "entry2": rel.attrib.get("entry2", ""),
                "type": rel.attrib.get("type", ""),
                "subtypes": subtypes,
            })

        reactions: List[Dict[str, Any]] = []
        for rxn in root.findall("reaction"):
            r_ids = [
                strip_kegg_prefix(t) for t in rxn.attrib.get("name", "").split()
                if re.match(r"^R\d{5}$", strip_kegg_prefix(t))
            ]
            r_type = rxn.attrib.get("type", "irreversible")
            subs = []
            for s in rxn.findall("substrate"):
                cid = strip_kegg_prefix(s.attrib.get("name", ""))
                subs.append({"id": s.attrib.get("id", ""), "cpd": cid})
            prods = []
            for p in rxn.findall("product"):
                cid = strip_kegg_prefix(p.attrib.get("name", ""))
                prods.append({"id": p.attrib.get("id", ""), "cpd": cid})
            sub_cpds = {x["cpd"] for x in subs if re.match(r"^C\d{5}$", x["cpd"])}
            prod_cpds = {x["cpd"] for x in prods if re.match(r"^C\d{5}$", x["cpd"])}
            for rid in r_ids:
                rxn_to_pathways[rid].add(pw_id)
                kgml_rxn_roles[rid][pw_id] = (sub_cpds, prod_cpds)
            reactions.append({
                "id": rxn.attrib.get("id", ""),
                "name": rxn.attrib.get("name", ""),
                "reaction_ids": r_ids,
                "type": r_type,
                "substrates": subs,
                "products": prods,
            })

        title = root.attrib.get("title") or pw_names.get(pw_id, pw_id)
        pathways_out[pw_id] = {
            "id": pw_id,
            "name": root.attrib.get("name", f"path:{pw_id}"),
            "org": root.attrib.get("org", "spd"),
            "number": root.attrib.get("number", pw_id.replace("spd", "")),
            "title": title,
            "image": root.attrib.get("image", ""),
            "link": root.attrib.get("link", ""),
            "entries": entries,
            "relations": relations,
            "reactions": reactions,
            "stats": {
                "n_entries": len(entries),
                "n_genes": sum(1 for e in entries if e["type"] == "gene"),
                "n_compounds": sum(1 for e in entries if e["type"] == "compound"),
                "n_relations": len(relations),
                "n_reactions": len(reactions),
            },
        }
    return pathways_out, rxn_to_pathways, kgml_rxn_roles


def _to_num(val: Optional[str]) -> Optional[float]:
    if val is None or val == "":
        return None
    try:
        f = float(val)
        return int(f) if f.is_integer() else f
    except ValueError:
        return None


def classify_reaction_sides(
    subs: List[Tuple[str, float]],
    prods: List[Tuple[str, float]],
    rclass_pairs: List[Tuple[str, str, str]],
    kgml_roles: Dict[str, Tuple[Set[str], Set[str]]],
    cpd_primary_name: Dict[str, str],
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]], List[Dict[str, Any]], List[Dict[str, Any]]]:
    """Separate main_substrates / main_products from cofactors_in / cofactors_out."""
    sub_ids = {cid for cid, _ in subs}
    prod_ids = {cid for cid, _ in prods}

    cof_sub_ids: Set[str] = set()
    cof_prod_ids: Set[str] = set()

    # 1. Standard paired cofactors (only when partner exists on opposite side)
    for left_set, right_set in COFACTOR_PAIRS:
        if (sub_ids & left_set) and (prod_ids & right_set):
            # Special case: if L-Glu/2-OG is the ONLY organic pair, keep as main (handled by safety guard)
            cof_sub_ids.update(sub_ids & left_set)
            cof_prod_ids.update(prod_ids & right_set)
        if (sub_ids & right_set) and (prod_ids & left_set):
            cof_sub_ids.update(sub_ids & right_set)
            cof_prod_ids.update(prod_ids & left_set)

    # 2. Small inorganic species & universal cofactors
    for cid in sub_ids:
        if cid in SMALL_INORGANIC_COFACTORS or cid in COFACTOR_IDS_CORE:
            cof_sub_ids.add(cid)
    for cid in prod_ids:
        if cid in SMALL_INORGANIC_COFACTORS or cid in COFACTOR_IDS_CORE:
            cof_prod_ids.add(cid)

    # 3. KEGG RCLASS signal: explicitly known cofactor RCLASS pairs mark cofactors;
    #    non-cofactor RCLASS pairs protect main substrates/products unless already a clear currency pair.
    main_rc_subs: Set[str] = set()
    main_rc_prods: Set[str] = set()
    for rc_id, c1, c2 in rclass_pairs:
        if rc_id in KNOWN_COFACTOR_RCLASSES:
            if rc_id == "RC00041":
                continue  # L-Glu/2-OG can be main in glutamate dehydrogenase
            if c1 in sub_ids and c2 in prod_ids:
                if c1 in COFACTOR_IDS_CORE or c1 in STANDARD_COFACTOR_LABELS:
                    cof_sub_ids.add(c1)
                if c2 in COFACTOR_IDS_CORE or c2 in STANDARD_COFACTOR_LABELS:
                    cof_prod_ids.add(c2)
            elif c2 in sub_ids and c1 in prod_ids:
                if c2 in COFACTOR_IDS_CORE or c2 in STANDARD_COFACTOR_LABELS:
                    cof_sub_ids.add(c2)
                if c1 in COFACTOR_IDS_CORE or c1 in STANDARD_COFACTOR_LABELS:
                    cof_prod_ids.add(c1)
        else:
            if c1 in sub_ids and c2 in prod_ids:
                if c1 not in COFACTOR_IDS_CORE and c1 not in SMALL_INORGANIC_COFACTORS:
                    main_rc_subs.add(c1)
                if c2 not in COFACTOR_IDS_CORE and c2 not in SMALL_INORGANIC_COFACTORS:
                    main_rc_prods.add(c2)
            elif c2 in sub_ids and c1 in prod_ids:
                if c2 not in COFACTOR_IDS_CORE and c2 not in SMALL_INORGANIC_COFACTORS:
                    main_rc_subs.add(c2)
                if c1 not in COFACTOR_IDS_CORE and c1 not in SMALL_INORGANIC_COFACTORS:
                    main_rc_prods.add(c1)

    cof_sub_ids -= main_rc_subs
    cof_prod_ids -= main_rc_prods

    # 4. KGML substrate/product roles: if KGML explicitly lists species as main path nodes
    #    in any pathway (and they aren't H2O/Pi/PPi/H+/ATP/ADP/NAD(P)), prefer keeping them main.
    kgml_main_subs: Set[str] = set()
    kgml_main_prods: Set[str] = set()
    for _pw, (ks, kp) in kgml_roles.items():
        kgml_main_subs.update(ks)
        kgml_main_prods.update(kp)
    for cid in (sub_ids & kgml_main_subs):
        if cid not in SMALL_INORGANIC_COFACTORS and cid not in COFACTOR_IDS_CORE:
            cof_sub_ids.discard(cid)
    for cid in (prod_ids & kgml_main_prods):
        if cid not in SMALL_INORGANIC_COFACTORS and cid not in COFACTOR_IDS_CORE:
            cof_prod_ids.discard(cid)

    # Reverse orientation check for KGML (reversible reactions)
    for cid in (sub_ids & kgml_main_prods):
        if cid not in SMALL_INORGANIC_COFACTORS and cid not in COFACTOR_IDS_CORE:
            cof_sub_ids.discard(cid)
    for cid in (prod_ids & kgml_main_subs):
        if cid not in SMALL_INORGANIC_COFACTORS and cid not in COFACTOR_IDS_CORE:
            cof_prod_ids.discard(cid)

    main_subs = [(cid, st) for cid, st in subs if cid not in cof_sub_ids]
    main_prods = [(cid, st) for cid, st in prods if cid not in cof_prod_ids]

    # 5. Safety guard: never leave main_substrates or main_products empty if side is non-empty.
    if not main_subs and subs:
        # Prefer KGML/non-H2O/non-H+ species
        cands = [x for x in subs if x[0] not in {"C00001", "C00080"}] or list(subs)
        # Prefer non-ATP/Pi/PPi if organic/other exists
        better = [x for x in cands if x[0] not in {"C00009", "C00013", "C00002", "C00008", "C00020"}]
        if better:
            keep = {x[0] for x in better}
            main_subs = [x for x in subs if x[0] in keep]
        else:
            main_subs = [cands[0]]
        for cid, _ in main_subs:
            cof_sub_ids.discard(cid)

    if not main_prods and prods:
        cands = [x for x in prods if x[0] not in {"C00001", "C00080"}] or list(prods)
        better = [x for x in cands if x[0] not in {"C00009", "C00013", "C00002", "C00008", "C00020"}]
        if better:
            keep = {x[0] for x in better}
            main_prods = [x for x in prods if x[0] in keep]
        else:
            main_prods = [cands[0]]
        for cid, _ in main_prods:
            cof_prod_ids.discard(cid)

    def fmt_main(items: List[Tuple[str, float]]) -> List[Dict[str, Any]]:
        return [
            {
                "id": cid,
                "name": cpd_primary_name.get(cid, STANDARD_COFACTOR_LABELS.get(cid, cid)),
                "stoich": st,
            }
            for cid, st in items
        ]

    def fmt_cof(items: List[Tuple[str, float]], cof_set: Set[str]) -> List[Dict[str, Any]]:
        return [
            {
                "id": cid,
                "label": STANDARD_COFACTOR_LABELS.get(cid, cpd_primary_name.get(cid, cid)),
                "stoich": st,
            }
            for cid, st in items
            if cid in cof_set
        ]

    return (
        fmt_main(main_subs),
        fmt_main(main_prods),
        fmt_cof(subs, cof_sub_ids),
        fmt_cof(prods, cof_prod_ids),
    )


def cmd_parse() -> None:
    print("=== Parsing raw KEGG + UniProt into project JSONs ===")

    # 1. Load local reference files (for cross-linking)
    ref_spd_to_up: Dict[str, List[str]] = {}
    if REF_SPD_UNIPROT.exists():
        raw_ref = json.loads(REF_SPD_UNIPROT.read_text(encoding="utf-8"))
        for k, v in raw_ref.items():
            ref_spd_to_up[k.lower()] = v if isinstance(v, list) else [v]
    ref_core_genes: Dict[str, Dict[str, Any]] = {}
    if REF_CORE.exists():
        core_data = json.loads(REF_CORE.read_text(encoding="utf-8"))
        for k, v in core_data.get("genes", {}).items():
            ref_core_genes[k.lower()] = v

    # 2. Load KEGG bulk tables
    spd_list_entries: Dict[str, Dict[str, str]] = {}
    for line in (RAW_KEGG / "list_spd.tsv").read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.strip():
            continue
        parts = line.split("\t")
        if len(parts) < 2:
            continue
        locus = strip_kegg_prefix(parts[0]).lower()
        # KEGG list/spd format: spd:SPD_0001 \t CDS \t 1..1356 \t dnaA; chromosomal replication initiator protein
        if len(parts) >= 4:
            gtype, coords, desc = parts[1].strip(), parts[2].strip(), parts[3].strip()
        else:
            gtype, coords, desc = "", "", parts[1].strip()
        gene_sym = None
        product = desc
        if ";" in desc:
            left, right = desc.split(";", 1)
            left = left.strip()
            if re.match(r"^[A-Za-z][A-Za-z0-9_-]{1,12}$", left.split(",")[0].strip()):
                gene_sym = left.split(",")[0].strip()
            product = right.strip()
        # Clean EC tag from product
        ec_from_desc = re.findall(r"\[EC:([^\]]+)\]", desc)
        ecs: List[str] = []
        for group in ec_from_desc:
            for tok in re.split(r"[\s,;]+", group.strip()):
                if tok:
                    ecs.append(tok)
        spd_list_entries[locus] = {
            "type": gtype,
            "coords": coords,
            "kegg_gene": gene_sym or "",
            "kegg_product": re.sub(r"\s*\[EC:[^\]]+\]", "", product).strip(),
            "kegg_desc_ec": ",".join(ecs),
        }

    pw_names: Dict[str, str] = {}
    for pw, name in parse_tsv_pairs(RAW_KEGG / "list_pathway_spd.tsv"):
        pw_id = strip_kegg_prefix(pw)
        clean_name = re.sub(r"\s*-\s*Streptococcus pneumoniae D39$", "", name).strip()
        pw_names[pw_id] = clean_name

    gene_to_pathways: Dict[str, Set[str]] = defaultdict(set)
    for g, pw in parse_tsv_pairs(RAW_KEGG / "link_pathway_spd.tsv"):
        gene_to_pathways[strip_kegg_prefix(g).lower()].add(strip_kegg_prefix(pw))

    gene_to_ko: Dict[str, Set[str]] = defaultdict(set)
    ko_to_genes: Dict[str, Set[str]] = defaultdict(set)
    for g, ko in parse_tsv_pairs(RAW_KEGG / "link_ko_spd.tsv"):
        loc = strip_kegg_prefix(g).lower()
        ko_id = strip_kegg_prefix(ko)
        gene_to_ko[loc].add(ko_id)
        ko_to_genes[ko_id].add(loc)

    gene_to_ec: Dict[str, Set[str]] = defaultdict(set)
    for g, ec in parse_tsv_pairs(RAW_KEGG / "link_ec_spd.tsv"):
        gene_to_ec[strip_kegg_prefix(g).lower()].add(strip_kegg_prefix(ec))

    gene_to_uniprot_kegg: Dict[str, List[str]] = defaultdict(list)
    for up_file in (RAW_KEGG / "conv_uniprot_spd.tsv", RAW_KEGG / "link_uniprot_spd.tsv"):
        for g, up in parse_tsv_pairs(up_file):
            gene_to_uniprot_kegg[strip_kegg_prefix(g).lower()].append(strip_kegg_prefix(up))

    # Reaction <-> gene from ALL three joins
    rxn_to_genes: Dict[str, Set[str]] = defaultdict(set)
    rxn_join_sources: Dict[str, Set[str]] = defaultdict(set)

    # Join 1: link/rn/spd
    for g, rn in parse_tsv_pairs(RAW_KEGG / "link_rn_spd.tsv"):
        loc = strip_kegg_prefix(g).lower()
        rid = strip_kegg_prefix(rn)
        if re.match(r"^R\d{5}$", rid):
            rxn_to_genes[rid].add(loc)
            rxn_join_sources[rid].add("link_rn_spd")

    # Join 2: link/ko/spd join link/rn/ko
    ko_to_rn: Dict[str, Set[str]] = defaultdict(set)
    for ko, rn in parse_tsv_pairs(RAW_KEGG / "link_rn_ko.tsv"):
        ko_id = strip_kegg_prefix(ko)
        rid = strip_kegg_prefix(rn)
        if re.match(r"^R\d{5}$", rid):
            ko_to_rn[ko_id].add(rid)
    for ko_id, rids in ko_to_rn.items():
        genes_for_ko = ko_to_genes.get(ko_id, set())
        if not genes_for_ko:
            continue
        for rid in rids:
            rxn_to_genes[rid].update(genes_for_ko)
            rxn_join_sources[rid].add("ko_rn")

    # Join 3: KGML files (gene-mapped entries + <reaction> tags only — NOT non-D39 ortholog boxes)
    pathways_out, kgml_rxn_to_pws, kgml_rxn_roles = parse_kgml_all(pw_names)
    for pw_id, pw_obj in pathways_out.items():
        for ent in pw_obj["entries"]:
            if ent.get("type") != "gene":
                continue
            rids = ent.get("reactions", [])
            ent_genes = ent.get("genes", [])
            for rid in rids:
                rxn_join_sources[rid].add("kgml")
                for g in ent_genes:
                    if g.startswith("spd_"):
                        rxn_to_genes[rid].add(g)
        for rxn in pw_obj["reactions"]:
            for rid in rxn.get("reaction_ids", []):
                rxn_join_sources[rid].add("kgml")

    # Load bulk compound names, ChEBI links, reaction names fallback
    cpd_list_names: Dict[str, List[str]] = {}
    for cid_raw, names_raw in parse_tsv_pairs(RAW_KEGG / "list_compound.tsv"):
        cid = strip_kegg_prefix(cid_raw)
        names = [n.strip() for n in names_raw.split(";") if n.strip()]
        if names:
            cpd_list_names[cid] = names

    cpd_chebi: Dict[str, str] = {}
    for cid_raw, ch_raw in parse_tsv_pairs(RAW_KEGG / "link_chebi_compound.tsv"):
        cid = strip_kegg_prefix(cid_raw)
        ch_num = strip_kegg_prefix(ch_raw)
        if cid not in cpd_chebi and ch_num:
            cpd_chebi[cid] = f"CHEBI:{ch_num}"

    cpd_pubchem: Dict[str, str] = {}
    for cid_raw, pc_raw in parse_tsv_pairs(RAW_KEGG / "link_pubchem_compound.tsv"):
        cid = strip_kegg_prefix(cid_raw)
        pc_num = strip_kegg_prefix(pc_raw)
        if cid not in cpd_pubchem and pc_num:
            cpd_pubchem[cid] = pc_num

    rxn_list_fallback: Dict[str, Tuple[str, str]] = {}
    for rid_raw, desc in parse_tsv_pairs(RAW_KEGG / "list_reaction.tsv"):
        rid = strip_kegg_prefix(rid_raw)
        if ";" in desc:
            name_part, eq_part = desc.split(";", 1)
            rxn_list_fallback[rid] = (name_part.strip(), eq_part.strip())
        else:
            rxn_list_fallback[rid] = ("", desc.strip())

    # 3. Parse compound flatfiles -> data/raw/compounds_meta.json
    # Preserve existing smiles if previously enriched
    existing_cpd_meta: Dict[str, Dict[str, Any]] = {}
    cpd_meta_path = DATA_DIR / "raw" / "compounds_meta.json"
    if cpd_meta_path.exists():
        try:
            existing_cpd_meta = json.loads(cpd_meta_path.read_text(encoding="utf-8"))
        except Exception:
            existing_cpd_meta = {}

    cpd_entries_parsed: Dict[str, Dict[str, List[str]]] = {}
    for txt_path in sorted(RAW_CPD_DIR.glob("*.txt")):
        for entry in parse_kegg_flatfile_entries(txt_path.read_text(encoding="utf-8", errors="replace")):
            e_line = (entry.get("ENTRY") or [""])[0]
            m = re.match(r"^(C\d{5})\b", e_line)
            if m:
                cpd_entries_parsed[m.group(1)] = entry

    # Build primary name lookup for reaction formatting
    cpd_primary_name: Dict[str, str] = {}
    for cid, names in cpd_list_names.items():
        cpd_primary_name[cid] = names[0]
    for cid, entry in cpd_entries_parsed.items():
        raw_names = " ".join(entry.get("NAME", []))
        names = [n.strip().rstrip(";") for n in raw_names.split(";") if n.strip().rstrip(";")]
        if names:
            cpd_primary_name[cid] = names[0]

    # 4. Parse reaction flatfiles -> data/d39_reactions.json
    rxn_flat_parsed: Dict[str, Dict[str, List[str]]] = {}
    for txt_path in sorted(RAW_RXN_DIR.glob("*.txt")):
        for entry in parse_kegg_flatfile_entries(txt_path.read_text(encoding="utf-8", errors="replace")):
            e_line = (entry.get("ENTRY") or [""])[0]
            m = re.match(r"^(R\d{5})\b", e_line)
            if m:
                rxn_flat_parsed[m.group(1)] = entry

    # Also build rclass link map fallback
    rxn_to_rc_bulk: Dict[str, List[str]] = defaultdict(list)
    for r_raw, rc_raw in parse_tsv_pairs(RAW_KEGG / "link_rclass_reaction.tsv"):
        rxn_to_rc_bulk[strip_kegg_prefix(r_raw)].append(strip_kegg_prefix(rc_raw))

    reactions_out: Dict[str, Dict[str, Any]] = {}
    gene_to_reactions: Dict[str, Set[str]] = defaultdict(set)
    referenced_compounds: Set[str] = set()

    all_rxn_ids = sorted(rxn_join_sources.keys())
    for rid in all_rxn_ids:
        entry = rxn_flat_parsed.get(rid, {})
        # Name
        names_raw = " ".join(entry.get("NAME", []))
        name_list = [n.strip().rstrip(";") for n in names_raw.split(";") if n.strip().rstrip(";")]
        rxn_name = name_list[0] if name_list else rxn_list_fallback.get(rid, ("", ""))[0]
        # Definition / Equation
        eq_text = " ".join(entry.get("EQUATION", [])).strip()
        if not eq_text:
            eq_text = rxn_list_fallback.get(rid, ("", ""))[1]
        def_text = " ".join(entry.get("DEFINITION", [])).strip()
        if not rxn_name and def_text:
            rxn_name = def_text[:120]

        # ECs
        ecs: List[str] = []
        for line in entry.get("ENZYME", []):
            for tok in line.split():
                if tok not in ecs:
                    ecs.append(tok)

        # Pathways (union of KGML and KEGG reaction PATHWAY field filtered to spd)
        pws: Set[str] = set(kgml_rxn_to_pws.get(rid, set()))
        for line in entry.get("PATHWAY", []):
            m = re.match(r"^rn(\d{5})\b", line.strip())
            if m:
                spd_pw = f"spd{m.group(1)}"
                if spd_pw in pathways_out:
                    pws.add(spd_pw)

        # RCLASS
        rc_ids, rc_pairs = parse_rclass_pairs(entry.get("RCLASS", []))
        for rc in rxn_to_rc_bulk.get(rid, []):
            if rc not in rc_ids:
                rc_ids.append(rc)

        # Split equation
        left_str, right_str = "", ""
        if "<=>" in eq_text:
            left_str, right_str = eq_text.split("<=>", 1)
            reversible = True
        elif "=>" in eq_text:
            left_str, right_str = eq_text.split("=>", 1)
            reversible = False
        elif "=" in eq_text:
            left_str, right_str = eq_text.split("=", 1)
            reversible = True
        else:
            reversible = True

        # Check KGML reversibility override if all KGML occurrences agree
        kgml_roles = kgml_rxn_roles.get(rid, {})
        subs = parse_equation_side(left_str)
        prods = parse_equation_side(right_str)
        for cid, _ in subs + prods:
            if re.match(r"^C\d{5}$", cid):
                referenced_compounds.add(cid)

        main_subs, main_prods, cof_in, cof_out = classify_reaction_sides(
            subs, prods, rc_pairs, kgml_roles, cpd_primary_name
        )

        # Prefer human-readable equation from DEFINITION when available
        eq_display = def_text if def_text else eq_text

        genes_sorted = sorted(g for g in rxn_to_genes.get(rid, set()) if g.startswith("spd_"))
        for g in genes_sorted:
            gene_to_reactions[g].add(rid)

        reactions_out[rid] = {
            "id": rid,
            "name": rxn_name or rid,
            "ec": ecs,
            "genes": genes_sorted,
            "cazy_family": None,
            "cazy_mechanism": None,
            "reversible": reversible,
            "main_substrates": main_subs,
            "main_products": main_prods,
            "cofactors_in": cof_in,
            "cofactors_out": cof_out,
            "pathways": sorted(pws),
            "equation_text": eq_display,
            "equation_kegg": eq_text,
            "rclass": rc_ids,
            "join_sources": sorted(rxn_join_sources[rid]),
            "source": "KEGG",
        }

    # 5. Build data/raw/compounds_meta.json
    # Include all compounds referenced in D39 reactions + standard cofactors + any already cached in compounds/
    all_cpd_ids = sorted(
        referenced_compounds | set(STANDARD_COFACTOR_LABELS.keys()) | set(cpd_entries_parsed.keys())
    )
    compounds_meta: Dict[str, Dict[str, Any]] = {}
    for cid in all_cpd_ids:
        entry = cpd_entries_parsed.get(cid, {})
        names_raw = " ".join(entry.get("NAME", []))
        names = [n.strip().rstrip(";") for n in names_raw.split(";") if n.strip().rstrip(";")]
        if not names:
            names = cpd_list_names.get(cid, [STANDARD_COFACTOR_LABELS.get(cid, cid)])
        primary = names[0] if names else cid
        formula = " ".join(entry.get("FORMULA", [])).strip() or None
        chebi = cpd_chebi.get(cid)
        if not chebi:
            for line in entry.get("DBLINKS", []):
                m = re.search(r"ChEBI:\s*(\d+)", line)
                if m:
                    chebi = f"CHEBI:{m.group(1)}"
                    break
        mol_file = RAW_MOL_DIR / f"{cid}.mol"
        mol_path = f"data/raw/kegg/mol/{cid}.mol" if mol_file.exists() and mol_file.stat().st_size > 0 else None
        prev_smiles = existing_cpd_meta.get(cid, {}).get("smiles")
        pubchem_sid = cpd_pubchem.get(cid)
        compounds_meta[cid] = {
            "id": cid,
            "name": primary,
            "names": names,
            "formula": formula,
            "mol_path": mol_path,
            "smiles": prev_smiles,
            "chebi": chebi,
            "pubchem_sid": pubchem_sid,
            "is_cofactor": cid in COFACTOR_IDS_CORE or cid in SMALL_INORGANIC_COFACTORS,
            "source": "KEGG",
        }

    # 6. Build data/d39_genes.json
    up_by_locus, up_by_acc = load_uniprot_by_locus()
    all_loci = sorted(set(spd_list_entries.keys()) | set(up_by_locus.keys()) | set(gene_to_reactions.keys()))
    # Focus on D39 spd_ loci
    all_loci = [loc for loc in all_loci if re.match(r"^spd_", loc)]

    genes_out: Dict[str, Dict[str, Any]] = {}
    for loc in all_loci:
        kinfo = spd_list_entries.get(loc, {})
        up_entry = up_by_locus.get(loc)
        if up_entry is None:
            # Try KEGG UniProt link or local reference map
            for acc in gene_to_uniprot_kegg.get(loc, []) + ref_spd_to_up.get(loc, []):
                if acc in up_by_acc:
                    up_entry = up_by_acc[acc]
                    break
        up_info = extract_uniprot_details(up_entry)
        uniprot_acc = up_info["uniprot"]
        if not uniprot_acc:
            cand = gene_to_uniprot_kegg.get(loc, []) + ref_spd_to_up.get(loc, [])
            if cand:
                uniprot_acc = cand[0]

        ref_core = ref_core_genes.get(loc, {})
        sources: List[str] = []
        if loc in spd_list_entries:
            sources.append("KEGG")
        if up_entry is not None or uniprot_acc:
            sources.append("UniProt")
        if ref_core:
            sources.append("spn_cell_envelope")

        gene_sym = (
            CURATED_LOCUS_OVERRIDES.get(loc, {}).get("gene")
            or kinfo.get("kegg_gene")
            or up_info["gene"]
            or ref_core.get("gene")
            or loc
        )
        product = (
            kinfo.get("kegg_product")
            or up_info["product"]
            or ref_core.get("protein_name")
            or ref_core.get("description")
            or ""
        )
        display_protein = make_display_protein(gene_sym if gene_sym != loc else None, product, loc)

        # Merge ECs
        ecs: List[str] = []
        for e in sorted(gene_to_ec.get(loc, set())):
            if e not in ecs:
                ecs.append(e)
        for e in kinfo.get("kegg_desc_ec", "").split(","):
            if e and e not in ecs:
                ecs.append(e)
        for e in up_info["ec"]:
            if e and e not in ecs:
                ecs.append(e)

        tm_helices = up_info["tm_helices"]
        if tm_helices == 0 and isinstance(ref_core.get("topology"), dict):
            ref_tm = ref_core["topology"].get("n_tm")
            if isinstance(ref_tm, int) and ref_tm > 0:
                tm_helices = ref_tm
        signal_peptide = bool(up_info["signal_peptide"])
        compartment = infer_compartment(
            up_info["subcell_texts"], up_info["keywords"], tm_helices, signal_peptide, product
        )
        transporter_type = infer_transporter_type(
            product, gene_sym, up_info["keywords"], tm_helices, up_info["cc_function"]
        )

        rec: Dict[str, Any] = {
            "locus": loc,
            "locus_upper": loc.upper(),
            "gene": gene_sym,
            "display_protein": display_protein,
            "product": product,
            "uniprot": uniprot_acc,
            "ec": ecs,
            "ko": sorted(gene_to_ko.get(loc, set())),
            "cazy": [],
            "reactions": sorted(gene_to_reactions.get(loc, set())),
            "pathways": sorted(gene_to_pathways.get(loc, set())),
            "compartment": compartment,
            "tm_helices": tm_helices,
            "signal_peptide": signal_peptide,
            "transporter_type": transporter_type,
            "sources": sources,
        }
        note = CURATED_LOCUS_OVERRIDES.get(loc, {}).get("note")
        if note:
            rec["note"] = note
        if up_info["subcell_texts"]:
            rec["subcellular_location_raw"] = sorted(set(up_info["subcell_texts"]))
        if kinfo.get("type"):
            rec["feature_type"] = kinfo["type"]
        if kinfo.get("coords"):
            rec["coords"] = kinfo["coords"]
        genes_out[loc] = rec

    # 7. Write all outputs
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    (DATA_DIR / "d39_genes.json").write_text(json.dumps(genes_out, indent=2), encoding="utf-8")
    (DATA_DIR / "d39_reactions.json").write_text(json.dumps(reactions_out, indent=2), encoding="utf-8")
    (DATA_DIR / "d39_pathways_kegg.json").write_text(json.dumps(pathways_out, indent=2), encoding="utf-8")
    cpd_meta_path.write_text(json.dumps(compounds_meta, indent=2), encoding="utf-8")

    # Summary stats
    j1 = sum(1 for r in reactions_out.values() if "link_rn_spd" in r["join_sources"])
    j2 = sum(1 for r in reactions_out.values() if "ko_rn" in r["join_sources"])
    j3 = sum(1 for r in reactions_out.values() if "kgml" in r["join_sources"])
    only_kgml = sum(1 for r in reactions_out.values() if r["join_sources"] == ["kgml"])
    only_ko = sum(1 for r in reactions_out.values() if r["join_sources"] == ["ko_rn"])
    n_tm = sum(1 for g in genes_out.values() if g["tm_helices"] > 0)
    n_sig = sum(1 for g in genes_out.values() if g["signal_peptide"])
    n_tx = sum(1 for g in genes_out.values() if g["transporter_type"])
    n_mol = sum(1 for c in compounds_meta.values() if c["mol_path"])
    n_chebi = sum(1 for c in compounds_meta.values() if c["chebi"])
    n_smiles = sum(1 for c in compounds_meta.values() if c["smiles"])
    n_empty_main = sum(1 for r in reactions_out.values() if not r["main_substrates"] or not r["main_products"])

    print(f"Wrote data/d39_genes.json: {len(genes_out)} loci (TM>0: {n_tm}, signal: {n_sig}, transporters: {n_tx})")
    print(f"Wrote data/d39_reactions.json: {len(reactions_out)} reactions (link_rn_spd={j1}, ko_rn={j2}, kgml={j3}; ko_only={only_ko}, kgml_only={only_kgml}, empty_main={n_empty_main})")
    print(f"Wrote data/d39_pathways_kegg.json: {len(pathways_out)} pathways")
    print(f"Wrote data/raw/compounds_meta.json: {len(compounds_meta)} compounds (mol={n_mol}, chebi={n_chebi}, smiles={n_smiles})")


def cmd_enrich_smiles() -> None:
    """Populate smiles in data/raw/compounds_meta.json from local .mol files via RDKit."""
    from rdkit import Chem  # type: ignore[import-not-found]
    from rdkit import RDLogger  # type: ignore[import-not-found]
    RDLogger.DisableLog("rdApp.*")

    cpd_meta_path = DATA_DIR / "raw" / "compounds_meta.json"
    meta = json.loads(cpd_meta_path.read_text(encoding="utf-8"))
    ok = 0
    failed = 0
    for cid, rec in meta.items():
        if rec.get("smiles"):
            ok += 1
            continue
        mp = rec.get("mol_path")
        if not mp:
            continue
        mol_file = ROOT / mp
        if not mol_file.exists():
            continue
        mol = Chem.MolFromMolFile(str(mol_file), sanitize=True, removeHs=True)
        if mol is None:
            mol = Chem.MolFromMolFile(str(mol_file), sanitize=False, removeHs=True)
            if mol is not None:
                try:
                    Chem.SanitizeMol(mol)
                except Exception:
                    mol = None
        if mol is not None:
            try:
                rec["smiles"] = Chem.MolToSmiles(mol, isomericSmiles=True)
                ok += 1
            except Exception:
                failed += 1
        else:
            failed += 1
    cpd_meta_path.write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print(f"RDKit SMILES enrichment complete: smiles_present={ok}, failed_mol_parse={failed}, total={len(meta)}")


def main() -> None:
    ap = argparse.ArgumentParser(description="Harvest & parse D39 KEGG + UniProt data")
    ap.add_argument("--fetch-core", action="store_true", help="Fetch KEGG tables, UniProt UP000001452, KGML, reactions, compounds")
    ap.add_argument("--fetch-mol", action="store_true", help="Fetch KEGG /mol files for D39 reaction compounds")
    ap.add_argument("--parse", action="store_true", help="Parse cached raw files into JSON outputs (offline)")
    ap.add_argument("--enrich-smiles", action="store_true", help="Compute SMILES from cached .mol files using RDKit (offline)")
    ap.add_argument("--force", action="store_true", help="Re-fetch cached files")
    args = ap.parse_args()

    if not (args.fetch_core or args.fetch_mol or args.parse or args.enrich_smiles):
        ap.print_help()
        return

    if args.fetch_core:
        cmd_fetch_core(force=args.force)
    if args.fetch_mol:
        cmd_fetch_mol(force=args.force)
    if args.parse:
        cmd_parse()
    if args.enrich_smiles:
        cmd_enrich_smiles()


if __name__ == "__main__":
    main()
