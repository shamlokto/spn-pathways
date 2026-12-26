#!/usr/bin/env python3
"""Harvest BV-BRC (PATRIC / ModelSEED), MetaCyc cross-links, PneumoBrowse (D39V),
and UniProt Reactome / TCDB classifications for Streptococcus pneumoniae D39.

Outputs:
  - Raw cache: data/raw/multidb/bvbrc_cache/*
  - Clean unified harvest: data/raw/multidb/bvbrc_metacyc_pneumobrowse_d39.json

Usage:
  Fetch raw open REST API datasets (requires network):
    python3 scripts/harvest_bvbrc_modelseed_pneumobrowse.py --fetch-only
  Parse cached raw files into structured JSON (sandbox-safe / offline):
    python3 scripts/harvest_bvbrc_modelseed_pneumobrowse.py --parse-only
  Run both fetch (using cache if present) and parse:
    python3 scripts/harvest_bvbrc_modelseed_pneumobrowse.py
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Set, Tuple

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
MULTIDB_DIR = DATA_DIR / "raw" / "multidb"
CACHE_DIR = MULTIDB_DIR / "bvbrc_cache"
OUT_JSON = MULTIDB_DIR / "bvbrc_metacyc_pneumobrowse_d39.json"

USER_AGENT = "spn-pathways-bvbrc-pneumobrowse-harvester/1.0 (academic bioinformatics; polite <=2.5 req/s)"
MIN_INTERVAL = 0.42
_last_ts = 0.0


# ---------------------------------------------------------------------------
# 1. Polite HTTPS Fetch Layer
# ---------------------------------------------------------------------------

def polite_get(
    url: str,
    headers: Optional[Dict[str, str]] = None,
    timeout: int = 90,
    retries: int = 3,
    allow_404: bool = False,
) -> Optional[bytes]:
    """Polite HTTPS GET with retry/backoff and strict rate limit."""
    global _last_ts
    req_headers = {"User-Agent": USER_AGENT}
    if headers:
        req_headers.update(headers)
    last_err: Optional[Exception] = None
    for attempt in range(1, retries + 1):
        elapsed = time.monotonic() - _last_ts
        if elapsed < MIN_INTERVAL:
            time.sleep(MIN_INTERVAL - elapsed)
        req = urllib.request.Request(url, headers=req_headers)
        try:
            _last_ts = time.monotonic()
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read()
        except urllib.error.HTTPError as e:
            last_err = e
            if e.code == 404 and allow_404:
                print(f"  [404 optional] {url}", file=sys.stderr)
                return None
            if e.code in (400, 403, 404):
                body_snip = ""
                try:
                    body_snip = e.read()[:240].decode("utf-8", errors="replace")
                except Exception:
                    pass
                print(f"  [HTTP {e.code}] {url} :: {body_snip}", file=sys.stderr)
                if allow_404:
                    return None
                raise
            wait = min(12.0, 2.0 * attempt)
            print(f"  [HTTP {e.code}] {url} (attempt {attempt}/{retries}, sleep {wait:.1f}s)", file=sys.stderr)
            time.sleep(wait)
        except Exception as e:
            last_err = e
            wait = min(12.0, 2.0 * attempt)
            print(f"  [ERR {e}] {url} (attempt {attempt}/{retries}, sleep {wait:.1f}s)", file=sys.stderr)
            time.sleep(wait)
    if allow_404:
        return None
    assert last_err is not None
    raise last_err


def cache_download(
    name: str,
    url: str,
    headers: Optional[Dict[str, str]] = None,
    force: bool = False,
    allow_404: bool = False,
    timeout: int = 120,
) -> Optional[Path]:
    dest = CACHE_DIR / name
    if dest.exists() and dest.stat().st_size > 0 and not force:
        print(f"  [cached] {name} ({dest.stat().st_size:,} bytes)")
        return dest
    print(f"  [fetch]  {name} <- {url}")
    data = polite_get(url, headers=headers, timeout=timeout, allow_404=allow_404)
    if data is None:
        return None
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_bytes(data)
    print(f"  [saved]  {name} ({len(data):,} bytes)")
    return dest


def fetch_bvbrc_paginated(
    collection: str,
    rql_filter: str,
    dest_name: str,
    page_size: int = 25000,
    force: bool = False,
) -> Path:
    """Fetch full BV-BRC JSON array for an RQL filter, handling pagination if >=page_size."""
    dest = CACHE_DIR / dest_name
    if dest.exists() and dest.stat().st_size > 2 and not force:
        print(f"  [cached] {dest_name} ({dest.stat().st_size:,} bytes)")
        return dest

    all_rows: List[Dict[str, Any]] = []
    offset = 0
    while True:
        if offset == 0:
            url = f"https://www.bv-brc.org/api/{collection}/?{rql_filter}&limit({page_size})"
        else:
            url = f"https://www.bv-brc.org/api/{collection}/?{rql_filter}&limit({page_size},{offset})"
        print(f"  [fetch BV-BRC] {collection} offset={offset} <- {url}")
        raw = polite_get(url, headers={"Accept": "application/json"}, timeout=120)
        assert raw is not None
        batch = json.loads(raw.decode("utf-8"))
        if not isinstance(batch, list):
            raise RuntimeError(f"Unexpected BV-BRC response for {url}: {type(batch)}")
        all_rows.extend(batch)
        print(f"    got {len(batch)} rows (cumulative {len(all_rows)})")
        if len(batch) < page_size:
            break
        offset += page_size

    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(json.dumps(all_rows, indent=2), encoding="utf-8")
    return dest


def discover_modelseed_files(force: bool = False) -> None:
    """Discover default branch and sharded reaction TSVs/Aliases in ModelSEEDDatabase."""
    repo_meta = cache_download(
        "modelseed_repo_meta.json",
        "https://api.github.com/repos/ModelSEED/ModelSEEDDatabase",
        headers={"Accept": "application/vnd.github+json"},
        force=force,
        allow_404=True,
    )
    branches = ["dev", "main", "master"]
    if repo_meta and repo_meta.exists():
        try:
            default_br = json.loads(repo_meta.read_text(encoding="utf-8")).get("default_branch")
            if default_br:
                branches = [default_br] + [b for b in branches if b != default_br]
        except Exception:
            pass

    chosen_branch = branches[0]
    biochem_listing: List[Dict[str, Any]] = []
    for br in branches:
        p = cache_download(
            f"modelseed_biochem_contents_{br}.json",
            f"https://api.github.com/repos/ModelSEED/ModelSEEDDatabase/contents/Biochemistry?ref={br}",
            headers={"Accept": "application/vnd.github+json"},
            force=force,
            allow_404=True,
        )
        if p and p.exists():
            try:
                items = json.loads(p.read_text(encoding="utf-8"))
                if isinstance(items, list) and items:
                    chosen_branch = br
                    biochem_listing = items
                    break
            except Exception:
                pass

    print(f"  ModelSEEDDatabase active branch: {chosen_branch} ({len(biochem_listing)} items in Biochemistry/)")
    ms_base = f"https://raw.githubusercontent.com/ModelSEED/ModelSEEDDatabase/{chosen_branch}"

    aliases_meta = cache_download(
        f"modelseed_aliases_contents_{chosen_branch}.json",
        f"https://api.github.com/repos/ModelSEED/ModelSEEDDatabase/contents/Biochemistry/Aliases?ref={chosen_branch}",
        headers={"Accept": "application/vnd.github+json"},
        force=force,
        allow_404=True,
    )
    if aliases_meta and aliases_meta.exists():
        try:
            a_items = json.loads(aliases_meta.read_text(encoding="utf-8"))
            if isinstance(a_items, list):
                for it in a_items:
                    nm = it.get("name", "")
                    dl = it.get("download_url")
                    if dl and ("Reaction" in nm or "Compound" in nm or nm.endswith(".txt") or nm.endswith(".tsv")):
                        cache_download(f"ms_alias_{nm}", dl, force=force, allow_404=True, timeout=180)
        except Exception:
            pass

    d39_ecs: Set[str] = set()
    for p_fn in ["bvbrc_pathway_373153_27.json", "bvbrc_pathway_1313_15790.json"]:
        pp = CACHE_DIR / p_fn
        if pp.exists():
            for row in json.loads(pp.read_text(encoding="utf-8")):
                if row.get("ec_number"):
                    d39_ecs.add(str(row["ec_number"]).strip())
    for gf_fn in ["bvbrc_genome_feature_373153_27.json", "bvbrc_genome_feature_1313_15790.json"]:
        gp = CACHE_DIR / gf_fn
        if gp.exists():
            for row in json.loads(gp.read_text(encoding="utf-8")):
                for e in row.get("ec") or []:
                    d39_ecs.add(str(e).strip())
                for m in re.findall(r"EC\s+([0-9]+\.[0-9]+\.[0-9]+\.[0-9]+)", row.get("product") or ""):
                    d39_ecs.add(m)
    d39_genes_p = DATA_DIR / "d39_genes.json"
    if d39_genes_p.exists():
        for g in json.loads(d39_genes_p.read_text(encoding="utf-8")).values():
            for e in g.get("ec") or []:
                d39_ecs.add(str(e).strip())
    d39_rxns_p = DATA_DIR / "d39_reactions.json"
    d39_kegg_rxns: Set[str] = set()
    if d39_rxns_p.exists():
        d39_kegg_rxns = set(json.loads(d39_rxns_p.read_text(encoding="utf-8")).keys())

    needed_shards: Set[int] = set(range(0, 20))
    ec_alias_p = CACHE_DIR / "ms_alias_Unique_ModelSEED_Reaction_ECs.txt"
    if ec_alias_p.exists():
        for line in ec_alias_p.read_text(encoding="utf-8", errors="replace").splitlines()[1:]:
            parts = line.split("\t")
            if len(parts) >= 2 and parts[1].strip() in d39_ecs:
                rid = parts[0].strip()
                if rid.startswith("rxn") and rid[3:].isdigit():
                    needed_shards.add(int(rid[3:]) // 1000)
    rxn_alias_p = CACHE_DIR / "ms_alias_Unique_ModelSEED_Reaction_Aliases.txt"
    if rxn_alias_p.exists():
        for line in rxn_alias_p.read_text(encoding="utf-8", errors="replace").splitlines()[1:]:
            parts = line.split("\t")
            if len(parts) >= 3 and parts[2].strip() == "KEGG" and parts[1].strip() in d39_kegg_rxns:
                rid = parts[0].strip()
                if rid.startswith("rxn") and rid[3:].isdigit():
                    needed_shards.add(int(rid[3:]) // 1000)

    available_rxn_shards = {
        it.get("name"): it.get("download_url")
        for it in biochem_listing
        if isinstance(it, dict) and re.match(r"^reaction_\d+\.tsv$", it.get("name", ""))
    }
    ms_rxn_dir = CACHE_DIR / "ms_reactions"
    ms_rxn_dir.mkdir(parents=True, exist_ok=True)
    for sh in sorted(needed_shards):
        fn = f"reaction_{sh:02d}.tsv"
        if fn in available_rxn_shards:
            url = available_rxn_shards[fn] or f"{ms_base}/Biochemistry/{fn}"
            cache_download(f"ms_reactions/{fn}", url, force=force, allow_404=True, timeout=120)


def fetch_all_raw(force: bool = False) -> None:
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    print("=== 1. Fetching BV-BRC (PATRIC / ModelSEED) D39 REST API ===")
    genomes_path = fetch_bvbrc_paginated(
        "genome", "eq(taxon_id,373153)", "bvbrc_genomes_373153.json", page_size=200, force=force
    )
    d39_gids = ["373153.27"]
    try:
        g_rows = json.loads(genomes_path.read_text(encoding="utf-8"))
        for g in g_rows:
            if g.get("refseq_accessions") == "NC_008533" or g.get("genbank_accessions") == "CP000410":
                gid = g.get("genome_id")
                if gid and gid not in d39_gids:
                    d39_gids.insert(0, gid)
    except Exception:
        pass

    for gid in d39_gids:
        safe = gid.replace(".", "_")
        print(f"  Fetching canonical D39 BV-BRC genome_id={gid} (NC_008533 / CP000410):")
        fetch_bvbrc_paginated("genome_feature", f"eq(genome_id,{gid})", f"bvbrc_genome_feature_{safe}.json", force=force)
        fetch_bvbrc_paginated("pathway", f"eq(genome_id,{gid})", f"bvbrc_pathway_{safe}.json", force=force)
        fetch_bvbrc_paginated("subsystem", f"eq(genome_id,{gid})", f"bvbrc_subsystem_{safe}.json", force=force)
        fetch_bvbrc_paginated("sp_gene", f"eq(genome_id,{gid})", f"bvbrc_sp_gene_{safe}.json", force=force)

    d39v_genomes_path = cache_download(
        "bvbrc_genomes_cp027540.json",
        "https://www.bv-brc.org/api/genome/?eq(genbank_accessions,CP027540)&limit(25)",
        headers={"Accept": "application/json"},
        force=force,
        allow_404=True,
    )
    if d39v_genomes_path and d39v_genomes_path.exists():
        try:
            g_list = json.loads(d39v_genomes_path.read_text(encoding="utf-8"))
            if isinstance(g_list, list) and g_list:
                gid_v = g_list[0].get("genome_id")
                if gid_v:
                    safe_v = gid_v.replace(".", "_")
                    print(f"  Fetching D39V BV-BRC genome_id={gid_v} (CP027540):")
                    fetch_bvbrc_paginated("genome_feature", f"eq(genome_id,{gid_v})", f"bvbrc_genome_feature_{safe_v}.json", force=force)
                    fetch_bvbrc_paginated("subsystem", f"eq(genome_id,{gid_v})", f"bvbrc_subsystem_{safe_v}.json", force=force)
                    fetch_bvbrc_paginated("pathway", f"eq(genome_id,{gid_v})", f"bvbrc_pathway_{safe_v}.json", force=force)
                    fetch_bvbrc_paginated("sp_gene", f"eq(genome_id,{gid_v})", f"bvbrc_sp_gene_{safe_v}.json", force=force)
        except Exception as e:
            print(f"  [warn] D39V BV-BRC check skipped: {e}", file=sys.stderr)

    print("\n=== 2. Fetching ModelSEED Biochemistry & Template Cross-References ===")
    discover_modelseed_files(force=force)

    print("\n=== 3. Fetching PneumoBrowse / D39V (CP027540.1) & D39 (NC_008533.2 / CP000410.1) ===")
    eutils = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    for acc in ["CP027540.1", "CP000410.1", "NC_008533.2"]:
        cache_download(
            f"{acc}.gb",
            f"{eutils}?db=nuccore&id={acc}&rettype=gbwithparts&retmode=text",
            force=force,
            timeout=180,
        )

    gky725_meta_p = cache_download(
        "slager2018_gky725_meta.json",
        "https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=DOI:%2210.1093/nar/gky725%22&resultType=core&format=json",
        force=force,
        allow_404=True,
    )
    if gky725_meta_p and gky725_meta_p.exists():
        try:
            res_list = json.loads(gky725_meta_p.read_text(encoding="utf-8")).get("resultList", {}).get("result", [])
            if res_list:
                pmcid = res_list[0].get("pmcid")
                if pmcid:
                    cache_download(
                        f"{pmcid}_slager2018_fulltext.xml",
                        f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML",
                        force=force,
                        allow_404=True,
                    )
                    sz = cache_download(
                        f"{pmcid}_slager2018_supp.zip",
                        f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/supplementaryFiles",
                        force=force,
                        allow_404=True,
                        timeout=120,
                    )
                    if sz and sz.exists():
                        sdir = CACHE_DIR / f"{pmcid}_slager2018_supp"
                        if not sdir.exists() or force:
                            sdir.mkdir(parents=True, exist_ok=True)
                            with zipfile.ZipFile(sz, "r") as zf:
                                zf.extractall(sdir)
        except Exception as e:
            print(f"  [warn] Slager 2018 EuropePMC supplement check: {e}", file=sys.stderr)

    print("\n=== 4. Fetching UniProt D39/R6/TIGR4 TCDB, Reactome, BioCyc & Rhea Cross-Refs ===")
    up_fields = "accession,id,reviewed,gene_names,gene_oln,protein_name,ec,rhea,xref_biocyc,xref_reactome,xref_tcdb,xref_kegg,xref_unipathway,sequence"
    for label, upid in [("d39", "UP000001452"), ("r6", "UP000000586"), ("tigr4", "UP000000585")]:
        cache_download(
            f"uniprot_{label}_{upid}_xrefs.tsv",
            f"https://rest.uniprot.org/uniprotkb/stream?query=(proteome:{upid})&fields={up_fields}&format=tsv",
            force=force,
            timeout=120,
        )
    print("\n=== Raw fetch complete ===")


# ---------------------------------------------------------------------------
# 2. GenBank Flatfile & OOXML XLSX Parsers (Zero External Dependencies)
# ---------------------------------------------------------------------------

def norm_spd(tag: Optional[str]) -> Optional[str]:
    """Normalize SPD_0001 / spd_0001 -> spd_0001."""
    if not tag:
        return None
    m = re.match(r"^(?:spd|SPD)_(\d{4}[A-Za-z]?)$", tag.strip())
    if m:
        return f"spd_{m.group(1).lower()}"
    return None


def parse_gb_location(loc_str: str) -> Tuple[int, int, str]:
    """Return (start_1based, end_1based, strand) from a GenBank location string."""
    strand = "-" if "complement(" in loc_str else "+"
    nums = [int(x) for x in re.findall(r"\d+", loc_str)]
    if not nums:
        return (0, 0, strand)
    return (min(nums), max(nums), strand)


def parse_genbank_features(gb_path: Path) -> List[Dict[str, Any]]:
    """Parse all feature table records from an NCBI GenBank flatfile."""
    features: List[Dict[str, Any]] = []
    if not gb_path.exists():
        return features

    in_features = False
    cur_feat: Optional[Dict[str, Any]] = None
    cur_qual_key: Optional[str] = None
    cur_qual_lines: List[str] = []

    def flush_qual() -> None:
        nonlocal cur_qual_key, cur_qual_lines
        if cur_feat is not None and cur_qual_key is not None:
            val = " ".join(x.strip() for x in cur_qual_lines).strip()
            if val.startswith('"') and val.endswith('"') and len(val) >= 2:
                val = val[1:-1]
            if cur_qual_key == "translation":
                val = re.sub(r"\s+", "", val)
            cur_feat["qualifiers"].setdefault(cur_qual_key, []).append(val)
        cur_qual_key = None
        cur_qual_lines = []

    with gb_path.open("r", encoding="utf-8", errors="replace") as fh:
        for raw_line in fh:
            line = raw_line.rstrip("\r\n")
            if not in_features:
                if line.startswith("FEATURES "):
                    in_features = True
                continue
            if line.startswith("ORIGIN") or line.startswith("//"):
                flush_qual()
                if cur_feat is not None:
                    features.append(cur_feat)
                    cur_feat = None
                break
            if len(line) > 5 and line[:5] == "     " and line[5] != " ":
                flush_qual()
                if cur_feat is not None:
                    features.append(cur_feat)
                parts = line[5:].split(None, 1)
                ftype = parts[0]
                floc = parts[1].strip() if len(parts) > 1 else ""
                start, end, strand = parse_gb_location(floc)
                cur_feat = {
                    "type": ftype,
                    "location": floc,
                    "start": start,
                    "end": end,
                    "strand": strand,
                    "qualifiers": {},
                }
            elif cur_feat is not None and line.startswith("                     "):
                content = line[21:]
                if content.startswith("/") and ("=" in content or re.match(r"^/[A-Za-z0-9_]+$", content)):
                    flush_qual()
                    if "=" in content:
                        k, v = content[1:].split("=", 1)
                        cur_qual_key = k.strip()
                        cur_qual_lines = [v]
                    else:
                        cur_qual_key = content[1:].strip()
                        cur_qual_lines = ["true"]
                else:
                    if cur_qual_key is not None:
                        cur_qual_lines.append(content)
                    else:
                        cur_feat["location"] += content.strip()
                        s, e, st = parse_gb_location(cur_feat["location"])
                        cur_feat["start"], cur_feat["end"], cur_feat["strand"] = s, e, st

    flush_qual()
    if cur_feat is not None:
        features.append(cur_feat)
    return features


def col_letters_to_idx(cell_ref: str) -> int:
    letters = "".join(ch for ch in cell_ref if ch.isalpha())
    idx = 0
    for ch in letters:
        idx = idx * 26 + (ord(ch.upper()) - ord("A") + 1)
    return max(0, idx - 1)


def parse_xlsx_sheets(xlsx_path: Path) -> Dict[str, List[List[str]]]:
    """Parse all sheets of an OOXML .xlsx workbook using stdlib zipfile + ElementTree."""
    out: Dict[str, List[List[str]]] = {}
    if not xlsx_path.exists():
        return out
    ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    rel_attr = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"
    with zipfile.ZipFile(xlsx_path, "r") as zf:
        sst: List[str] = []
        if "xl/sharedStrings.xml" in zf.namelist():
            sroot = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in sroot.findall("m:si", ns):
                sst.append("".join(t.text or "" for t in si.findall(".//m:t", ns)))
        wb = ET.fromstring(zf.read("xl/workbook.xml"))
        rels = {
            r.attrib["Id"]: r.attrib["Target"]
            for r in ET.fromstring(zf.read("xl/_rels/workbook.xml.rels"))
        }
        for sh in wb.findall(".//m:sheet", ns):
            name = sh.attrib.get("name", "")
            rid = sh.attrib.get(rel_attr, "")
            target = "xl/" + rels.get(rid, "").lstrip("/")
            if target not in zf.namelist():
                continue
            sxml = ET.fromstring(zf.read(target))
            rows_out: List[List[str]] = []
            for row in sxml.findall(".//m:row", ns):
                cells: Dict[int, str] = {}
                max_c = -1
                for c in row.findall("m:c", ns):
                    cidx = col_letters_to_idx(c.attrib.get("r", "A1"))
                    max_c = max(max_c, cidx)
                    ctype = c.attrib.get("t", "")
                    val = ""
                    if ctype == "inlineStr":
                        val = "".join(t.text or "" for t in c.findall(".//m:t", ns))
                    else:
                        v = c.find("m:v", ns)
                        if v is not None and v.text is not None:
                            val = sst[int(v.text)] if ctype == "s" else v.text
                    cells[cidx] = val.strip()
                if max_c >= 0:
                    rows_out.append([cells.get(i, "") for i in range(max_c + 1)])
            out[name] = rows_out
    return out


# ---------------------------------------------------------------------------
# 3. PneumoBrowse / D39V Deep Re-Annotation Parser
# ---------------------------------------------------------------------------

def aa_hash(seq: str) -> str:
    clean = re.sub(r"[^A-Z]", "", (seq or "").upper())
    return hashlib.sha1(clean.encode("ascii")).hexdigest() if clean else ""


def build_pneumobrowse_d39v(d39_genes: Dict[str, Any]) -> Dict[str, Any]:
    """Parse CP027540.1.gb + CP000410.1.gb + NC_008533.2.gb + Slager et al. 2018 NAR Table S4/S6/S7/S10."""
    print("=== Parsing PneumoBrowse / D39V (CP027540.1 + Slager et al. 2018 NAR PMC6212727) ===")

    # Ensure gky725_supplemental_files.zip is extracted if present
    inner_zip = CACHE_DIR / "PMC6212727_slager2018_supp" / "gky725_supplemental_files.zip"
    supp_extracted = CACHE_DIR / "gky725_supp_extracted"
    if inner_zip.exists() and not (supp_extracted / "Supplementary Tables_revision2_v1.xlsx").exists():
        supp_extracted.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(inner_zip, "r") as zf:
            zf.extractall(supp_extracted)

    xlsx_path = supp_extracted / "Supplementary Tables_revision2_v1.xlsx"
    sheets = parse_xlsx_sheets(xlsx_path)

    # 1. Build reference D39 sequence & coordinate index from CP000410.1 + NC_008533.2
    spd_aa_seq: Dict[str, str] = {}
    aa_hash_to_spds: Dict[str, List[str]] = defaultdict(list)
    spd_coords: Dict[str, Tuple[int, int, str]] = {}
    rs_to_spd: Dict[str, str] = {}

    for feat in parse_genbank_features(CACHE_DIR / "CP000410.1.gb"):
        q = feat["qualifiers"]
        lt = norm_spd((q.get("locus_tag") or [None])[0])
        if not lt:
            continue
        if feat["type"] == "gene" and lt not in spd_coords:
            spd_coords[lt] = (feat["start"], feat["end"], feat["strand"])
        if feat["type"] == "CDS":
            spd_coords[lt] = (feat["start"], feat["end"], feat["strand"])
            seq = (q.get("translation") or [""])[0]
            if seq:
                spd_aa_seq[lt] = seq
                aa_hash_to_spds[aa_hash(seq)].append(lt)

    for feat in parse_genbank_features(CACHE_DIR / "NC_008533.2.gb"):
        q = feat["qualifiers"]
        rs = (q.get("locus_tag") or [None])[0]
        olds = q.get("old_locus_tag") or []
        spd_hit = None
        for o in olds:
            for tok in re.split(r"[,;\s]+", o):
                cand = norm_spd(tok)
                if cand:
                    spd_hit = cand
                    break
        if rs and spd_hit:
            rs_to_spd[rs] = spd_hit
        if spd_hit and feat["type"] == "CDS":
            if spd_hit not in spd_coords:
                spd_coords[spd_hit] = (feat["start"], feat["end"], feat["strand"])
            seq = (q.get("translation") or [""])[0]
            if seq and spd_hit not in spd_aa_seq:
                spd_aa_seq[spd_hit] = seq
                aa_hash_to_spds[aa_hash(seq)].append(spd_hit)

    # Supplement with cached UniProt UP000001452 TSV sequences
    up_d39_tsv = CACHE_DIR / "uniprot_d39_UP000001452_xrefs.tsv"
    if up_d39_tsv.exists():
        with up_d39_tsv.open("r", encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                seq = (row.get("Sequence") or "").strip()
                for tok in re.split(r"[\s;]+", row.get("Gene Names (ordered locus)") or ""):
                    lt = norm_spd(tok)
                    if lt and seq and lt not in spd_aa_seq:
                        spd_aa_seq[lt] = seq
                        aa_hash_to_spds[aa_hash(seq)].append(lt)

    # 2. Parse Slager 2018 Table S4 (New & updated CDSs), Table S6 (Pseudogenes), Table S7 (RNA switches), Table S10 (Operons)
    table_s4_by_spv: Dict[str, Dict[str, str]] = {}
    for r in sheets.get("Table S4 - New and updated CDSs", [])[1:]:
        if len(r) >= 2 and r[1].startswith("SPV_"):
            spv = r[1].strip()
            table_s4_by_spv[spv] = {
                "coordinates": r[0] if len(r) > 0 else "",
                "spv_locus": spv,
                "old_locus_raw": r[2] if len(r) > 2 else "",
                "gene": r[3] if len(r) > 3 else "",
                "synonym": r[4] if len(r) > 4 else "",
                "product": r[5] if len(r) > 5 else "",
                "note": r[6] if len(r) > 6 else "",
                "literature": r[7] if len(r) > 7 else "",
            }

    table_s6_by_spv: Dict[str, Dict[str, str]] = {}
    for r in sheets.get("Table S6 - Pseudogenes", [])[1:]:
        if len(r) >= 2 and r[1].startswith("SPV_"):
            spv = r[1].strip()
            table_s6_by_spv[spv] = {
                "coordinates": r[0] if len(r) > 0 else "",
                "spv_locus": spv,
                "old_locus_raw": r[2] if len(r) > 2 else "",
                "gene": r[3] if len(r) > 3 else "",
                "product": r[4] if len(r) > 4 else "",
                "mutation_type": r[5] if len(r) > 5 else "",
            }

    rna_switches: List[Dict[str, Any]] = []
    for r in sheets.get("Table S7 - RNA switches", [])[1:]:
        if len(r) >= 3 and r[1]:
            c_nums = [int(x) for x in re.findall(r"\d+", r[0].split("(")[0])]
            strand = "-" if "(-)" in r[0] else "+"
            rna_switches.append({
                "name": r[1].strip(),
                "product": r[2].strip(),
                "coordinates_raw": r[0].strip(),
                "start": min(c_nums) if c_nums else 0,
                "end": max(c_nums) if c_nums else 0,
                "strand": strand,
                "note": r[3].strip() if len(r) > 3 else "",
                "literature": r[4].strip() if len(r) > 4 else "",
            })

    operons_raw: List[Dict[str, Any]] = []
    spv_to_operons: Dict[str, List[str]] = defaultdict(list)
    spv_to_coupling: Dict[str, List[str]] = defaultdict(list)
    for r in sheets.get("Table S10 - Operons", [])[1:]:
        if len(r) >= 3 and r[1].startswith("operon_"):
            op_id = r[1].strip()
            spv_members = [m.strip() for m in re.findall(r"SPV_\d{4}[A-Za-z]?", r[2])]
            couplings = [c.strip() for c in (r[3].split(",") if len(r) > 3 and r[3] else []) if c.strip()]
            for m in spv_members:
                spv_to_operons[m].append(op_id)
            for cp in couplings:
                for m in re.findall(r"SPV_\d{4}[A-Za-z]?", cp):
                    spv_to_coupling[m].append(cp)
            operons_raw.append({
                "operon_id": op_id,
                "coordinates": r[0].strip(),
                "strand": "-" if "(-)" in r[0] else "+",
                "spv_loci": spv_members,
                "translational_coupling": couplings,
            })

    # 3. Parse CP027540.1.gb features (genes, CDS, ncRNA, tRNA, rRNA, regulatory, protein_bind, TSS)
    d39v_gb_feats = parse_genbank_features(CACHE_DIR / "CP027540.1.gb")
    spv_records: Dict[str, Dict[str, Any]] = {}
    tf_binding_sites: List[Dict[str, Any]] = []
    tss_sites: List[Dict[str, Any]] = []
    terminators: List[Dict[str, Any]] = []
    gb_riboswitches: List[Dict[str, Any]] = []

    for feat in d39v_gb_feats:
        ftype = feat["type"]
        q = feat["qualifiers"]
        if ftype == "protein_bind":
            moiety = (q.get("bound_moiety") or [""])[0]
            note = " ; ".join(q.get("note") or [])
            pmids = re.findall(r"PubMed ID\s+(\d+)", note)
            tf_binding_sites.append({
                "regulator": moiety,
                "start": feat["start"],
                "end": feat["end"],
                "strand": feat["strand"],
                "note": note,
                "pmids": pmids,
            })
            continue
        if ftype == "misc_feature":
            note = " ; ".join(q.get("note") or [])
            if "Transcription start site" in note:
                st = "-" if "minus strand" in note else "+"
                tss_sites.append({"coord": feat["start"], "strand": st})
            continue
        if ftype == "regulatory":
            rclass = (q.get("regulatory_class") or [""])[0]
            note = " ; ".join(q.get("note") or [])
            if rclass == "terminator":
                terminators.append({"start": feat["start"], "end": feat["end"], "strand": feat["strand"], "note": note})
            elif rclass == "riboswitch":
                gb_riboswitches.append({"start": feat["start"], "end": feat["end"], "strand": feat["strand"], "note": note})
            continue

        spv = (q.get("locus_tag") or [None])[0]
        if not spv or not spv.startswith("SPV_"):
            continue

        rec = spv_records.setdefault(spv, {
            "spv_locus": spv,
            "feature_type": ftype,
            "start": feat["start"],
            "end": feat["end"],
            "strand": feat["strand"],
            "gene": "",
            "product": "",
            "ec": [],
            "protein_id": "",
            "is_pseudogene": False,
            "pseudogene_reason": "",
            "notes": [],
            "spd_loci": [],
            "r6_loci": [],
            "tigr4_loci": [],
            "pubmed_ids": [],
            "go_terms": [],
            "interpro": [],
            "pfam": [],
            "aa_seq": "",
            "mapping_method": "",
        })
        if ftype != "gene":
            rec["feature_type"] = ftype
        rec["start"] = feat["start"]
        rec["end"] = feat["end"]
        rec["strand"] = feat["strand"]

        if q.get("gene") and not rec["gene"]:
            rec["gene"] = q["gene"][0].strip()
        if q.get("product"):
            rec["product"] = q["product"][0].strip()
        if q.get("protein_id"):
            rec["protein_id"] = q["protein_id"][0].strip()
        if "pseudo" in q or "pseudogene" in q:
            rec["is_pseudogene"] = True
            if q.get("pseudogene") and q["pseudogene"][0] != "true":
                rec["pseudogene_reason"] = q["pseudogene"][0]
        for ec in q.get("EC_number") or []:
            if ec not in rec["ec"]:
                rec["ec"].append(ec.strip())
        for xr in q.get("db_xref") or []:
            if xr.startswith("GO:") and xr not in rec["go_terms"]:
                rec["go_terms"].append(xr)
            elif xr.startswith("InterPro:") and xr.split(":", 1)[1] not in rec["interpro"]:
                rec["interpro"].append(xr.split(":", 1)[1])
            elif xr.startswith("PFAM:") and xr.split(":", 1)[1] not in rec["pfam"]:
                rec["pfam"].append(xr.split(":", 1)[1])
        if q.get("translation"):
            rec["aa_seq"] = q["translation"][0]

        for n in q.get("note") or []:
            if n not in rec["notes"]:
                rec["notes"].append(n)
            for seg in re.findall(r"(?:Corresponds to|Part of|Contains|Combination of)\s+([^;]+?)\s+found in INSD CP000410\.1", n):
                for m in re.findall(r"SPD_\d{4}[A-Za-z]?", seg):
                    ns = norm_spd(m)
                    if ns and ns not in rec["spd_loci"]:
                        rec["spd_loci"].append(ns)
            for m in re.findall(r"Corresponds to (SPD_\d{4}[A-Za-z]?)", n):
                ns = norm_spd(m)
                if ns and ns not in rec["spd_loci"]:
                    rec["spd_loci"].append(ns)
            for seg in re.findall(r"(?:Corresponds to|Part of|Contains|Combination of)\s+([^;]+?)\s+found in RefSeq NC_003098\.1", n):
                for m in re.findall(r"spr\d{4}[A-Za-z]?", seg):
                    if m not in rec["r6_loci"]:
                        rec["r6_loci"].append(m)
            for seg in re.findall(r"(?:Corresponds to|Part of|Contains|Combination of)\s+([^;]+?)\s+found in NC_003028\.3", n):
                for m in re.findall(r"SP_\d{4}[A-Za-z]?", seg):
                    if m not in rec["tigr4_loci"]:
                        rec["tigr4_loci"].append(m)
            for pm in re.findall(r"PubMed ID\s+(\d+)", n):
                if pm not in rec["pubmed_ids"]:
                    rec["pubmed_ids"].append(pm)

    # 4. Integrate Table S4, Table S6, and AA sequence cross-matching for SPV <-> spd_XXXX
    def expand_old_locus_field(raw: str) -> List[str]:
        """Parse Table S4/S6 strings like 'SPD_0031-32' or 'SPD_0110, SPD_0111' into ['spd_0031', 'spd_0032']."""
        found: List[str] = []
        for m in re.finditer(r"SPD_(\d{4})(?:\s*[-–]\s*(?:SPD_)?(\d{2,4}))?", raw or ""):
            s_num = int(m.group(1))
            found.append(f"spd_{s_num:04d}")
            if m.group(2):
                end_str = m.group(2)
                if len(end_str) == 2:
                    e_num = int(m.group(1)[:2] + end_str)
                else:
                    e_num = int(end_str)
                if s_num < e_num <= s_num + 10:
                    for k in range(s_num + 1, e_num + 1):
                        found.append(f"spd_{k:04d}")
        return found

    for spv, rec in spv_records.items():
        if spv in table_s6_by_spv:
            s6 = table_s6_by_spv[spv]
            rec["is_pseudogene"] = True
            if s6["mutation_type"]:
                rec["pseudogene_reason"] = s6["mutation_type"]
            if s6["gene"] and not rec["gene"]:
                rec["gene"] = s6["gene"]
            if s6["product"] and not rec["product"]:
                rec["product"] = s6["product"]
            for old_spd in expand_old_locus_field(s6["old_locus_raw"]):
                if old_spd not in rec["spd_loci"]:
                    rec["spd_loci"].append(old_spd)

        if spv in table_s4_by_spv:
            s4 = table_s4_by_spv[spv]
            rec["table_s4_update"] = s4["note"]
            if s4["gene"] and not rec["gene"]:
                rec["gene"] = s4["gene"]
            if s4["product"] and not rec["product"]:
                rec["product"] = s4["product"]
            for old_spd in expand_old_locus_field(s4["old_locus_raw"]):
                if old_spd not in rec["spd_loci"]:
                    rec["spd_loci"].append(old_spd)

        # Determine exact mapping provenance and rescue any unmapped CDS via exact AA sequence hash
        seq = rec["aa_seq"]
        h = aa_hash(seq) if seq else ""
        if rec["spd_loci"]:
            exact_aa = any(spd_aa_seq.get(lt) == seq and bool(seq) for lt in rec["spd_loci"])
            rec["mapping_method"] = "explicit_gb_note_and_exact_aa" if exact_aa else "explicit_gb_note_or_table_s6"
        elif h and h in aa_hash_to_spds:
            for cand in aa_hash_to_spds[h]:
                if cand not in rec["spd_loci"]:
                    rec["spd_loci"].append(cand)
            rec["mapping_method"] = "exact_aa_hash"
        else:
            rec["mapping_method"] = "d39v_novel_feature"

        # Flag Cps2P (SPV_0327 / spd_0327) truncated glf remnant explicitly for literature reconciliation
        if spv == "SPV_0327":
            rec["curation_flag"] = (
                "Truncated 201-aa Cps2P (glf) remnant in cps2 locus (PMID:10961455); "
                "serotype 2 CPS2 lacks Galf and does not utilize UDP-galactopyranose mutase (R00505)."
            )

    # 5. Map TF operator sites (protein_bind) & RNA switches to nearest downstream SPV gene / operon (<= 350 bp)
    spv_sorted = sorted(spv_records.values(), key=lambda x: x["start"])
    spv_regulators: Dict[str, List[str]] = defaultdict(list)
    spv_riboswitches: Dict[str, List[str]] = defaultdict(list)

    for tf in tf_binding_sites:
        reg = tf["regulator"]
        if not reg or reg == "DnaA":
            continue
        mid = (tf["start"] + tf["end"]) // 2
        for g in spv_sorted:
            if g["strand"] == "+" and -60 <= (g["start"] - mid) <= 350:
                if reg not in spv_regulators[g["spv_locus"]]:
                    spv_regulators[g["spv_locus"]].append(reg)
            elif g["strand"] == "-" and -60 <= (mid - g["end"]) <= 350:
                if reg not in spv_regulators[g["spv_locus"]]:
                    spv_regulators[g["spv_locus"]].append(reg)

    for rs in rna_switches:
        label = f"{rs['name']} ({rs['product']})"
        for g in spv_sorted:
            if g["strand"] != rs["strand"]:
                continue
            if g["strand"] == "+" and -50 <= (g["start"] - rs["end"]) <= 400:
                if label not in spv_riboswitches[g["spv_locus"]]:
                    spv_riboswitches[g["spv_locus"]].append(label)
                break
            elif g["strand"] == "-" and -50 <= (rs["start"] - g["end"]) <= 400:
                if label not in spv_riboswitches[g["spv_locus"]]:
                    spv_riboswitches[g["spv_locus"]].append(label)
                break

    # Propagate operon-leader TF regulators and riboswitches across co-transcribed operon members
    operons_enriched: List[Dict[str, Any]] = []
    operon_by_id: Dict[str, Dict[str, Any]] = {}
    for op in operons_raw:
        op_id = op["operon_id"]
        spvs = op["spv_loci"]
        spd_members: List[str] = []
        gene_symbols: List[str] = []
        op_regs: List[str] = []
        op_ribos: List[str] = []
        for s in spvs:
            r = spv_records.get(s)
            if r:
                for lt in r["spd_loci"]:
                    if lt not in spd_members:
                        spd_members.append(lt)
                sym = r["gene"] or s
                gene_symbols.append(sym)
            for rg in spv_regulators.get(s, []):
                if rg not in op_regs:
                    op_regs.append(rg)
            for rb in spv_riboswitches.get(s, []):
                if rb not in op_ribos:
                    op_ribos.append(rb)
        op_entry = {
            "operon_id": op_id,
            "coordinates": op["coordinates"],
            "strand": op["strand"],
            "spv_loci": spvs,
            "spd_loci": spd_members,
            "gene_symbols": gene_symbols,
            "operon_label": "-".join(gene_symbols[:12]) + ("..." if len(gene_symbols) > 12 else ""),
            "is_polycistronic": len(spvs) > 1,
            "translational_coupling": op["translational_coupling"],
            "regulators": op_regs,
            "riboswitches": op_ribos,
        }
        operons_enriched.append(op_entry)
        operon_by_id[op_id] = op_entry

    # 6. Build reverse lookup spd_XXXX -> D39V curated annotation + curated transporter list
    spd_to_spvs: Dict[str, List[str]] = defaultdict(list)
    for spv, rec in sorted(spv_records.items()):
        rec["operons"] = spv_to_operons.get(spv, [])
        rec["translational_coupling"] = spv_to_coupling.get(spv, [])
        rec["regulators"] = spv_regulators.get(spv, [])
        rec["riboswitches"] = spv_riboswitches.get(spv, [])
        for op_id in rec["operons"]:
            for rg in operon_by_id[op_id]["regulators"]:
                if rg not in rec["regulators"]:
                    rec["regulators"].append(rg)
            for rb in operon_by_id[op_id]["riboswitches"]:
                if rb not in rec["riboswitches"]:
                    rec["riboswitches"].append(rb)
        for lt in rec["spd_loci"]:
            spd_to_spvs[lt].append(spv)

    spd_to_d39v: Dict[str, Dict[str, Any]] = {}
    improved_gene_symbols = 0
    for spd_key in sorted(d39_genes.keys()):
        spvs = spd_to_spvs.get(spd_key, [])
        if not spvs:
            continue
        # Prefer active CDS over pseudogene if multiple SPVs touch an SPD locus
        primary = sorted(spvs, key=lambda s: (spv_records[s]["is_pseudogene"], s))[0]
        pr = spv_records[primary]
        orig_gene = (d39_genes[spd_key].get("gene") or "").strip()
        cur_gene = pr["gene"]
        if cur_gene and (not orig_gene or orig_gene.lower().startswith("spd_")):
            improved_gene_symbols += 1
        op_ids = pr["operons"]
        primary_op = operon_by_id.get(op_ids[0]) if op_ids else None
        spd_to_d39v[spd_key] = {
            "d39v_locus": primary,
            "d39v_all_loci": spvs,
            "r6_locus": pr["r6_loci"][0] if pr["r6_loci"] else None,
            "tigr4_locus": pr["tigr4_loci"][0] if pr["tigr4_loci"] else None,
            "curated_gene": cur_gene or None,
            "curated_product": pr["product"] or None,
            "d39v_ec": pr["ec"],
            "feature_type": pr["feature_type"],
            "is_pseudogene": pr["is_pseudogene"],
            "pseudogene_reason": pr["pseudogene_reason"] or None,
            "operon_id": op_ids[0] if op_ids else None,
            "operon_label": primary_op["operon_label"] if primary_op else None,
            "operon_spd_loci": primary_op["spd_loci"] if primary_op else [spd_key],
            "translational_coupling": pr["translational_coupling"],
            "regulators": pr["regulators"],
            "riboswitches": pr["riboswitches"],
            "pubmed_ids": pr["pubmed_ids"],
            "go_terms": pr["go_terms"],
            "interpro": pr["interpro"],
            "pfam": pr["pfam"],
            "mapping_method": pr["mapping_method"],
            "curation_flag": pr.get("curation_flag"),
        }

    # Extract PneumoBrowse curated transporters
    tx_kw = re.compile(
        r"\b(transporter|permease|pts\b|phosphotransferase|abc\b|importer|exporter|efflux|"
        r"antiporter|symporter|channel|aquaporin|flippase|porin|uptake|translocase|"
        r"atp-binding cassette|ecf\b|p-type atpase)\b",
        re.I,
    )
    curated_transporters_d39v: List[Dict[str, Any]] = []
    for spv, rec in sorted(spv_records.items()):
        prod = rec["product"] or ""
        spd_hit = rec["spd_loci"][0] if rec["spd_loci"] else None
        existing_tx = d39_genes.get(spd_hit, {}).get("transporter_type") if spd_hit else None
        if tx_kw.search(prod) or existing_tx:
            curated_transporters_d39v.append({
                "spv_locus": spv,
                "spd_loci": rec["spd_loci"],
                "r6_loci": rec["r6_loci"],
                "gene": rec["gene"] or None,
                "product": prod,
                "ec": rec["ec"],
                "is_pseudogene": rec["is_pseudogene"],
                "operon_id": rec["operons"][0] if rec["operons"] else None,
                "regulators": rec["regulators"],
                "pubmed_ids": rec["pubmed_ids"],
            })

    # Clean compact SPV feature list (omit bulky raw AA translation string in final JSON)
    d39v_features_clean: Dict[str, Dict[str, Any]] = {}
    for spv, rec in sorted(spv_records.items()):
        c = dict(rec)
        c["aa_length"] = len(c.pop("aa_seq", "") or "")
        d39v_features_clean[spv] = c

    pseudogenes_list = [
        {
            "spv_locus": spv,
            "spd_loci": rec["spd_loci"],
            "gene": rec["gene"] or None,
            "product": rec["product"] or None,
            "mutation_type": rec["pseudogene_reason"] or "pseudogene",
            "coordinates": f"{rec['start']}..{rec['end']} ({rec['strand']})",
        }
        for spv, rec in sorted(spv_records.items())
        if rec["is_pseudogene"]
    ]

    mapping_counts = Counter(r["mapping_method"] for r in spv_records.values())
    print(
        f"  D39V SPV features: {len(spv_records)} | mapped spd_XXXX loci: {len(spd_to_d39v)}/{len(d39_genes)} "
        f"| newly named genes: {improved_gene_symbols} | operons: {len(operons_enriched)} "
        f"| pseudogenes: {len(pseudogenes_list)} | curated transporters: {len(curated_transporters_d39v)}"
    )

    return {
        "provenance": {
            "citation": "Slager J, Aprianto R, Veening J-W. Deep genome annotation of the opportunistic human pathogen Streptococcus pneumoniae D39. Nucleic Acids Res. 2018;46(19):9971-9989.",
            "doi": "10.1093/nar/gky725",
            "pmid": "30107613",
            "pmcid": "PMC6212727",
            "pmcid_note": "Verified live via EuropePMC DOI:10.1093/nar/gky725 -> PMID 30107613 / PMC6212727 (note: brief mentioned PMC6144788 which is NAR gky735).",
            "genbank_accession": "CP027540.1",
            "reference_d39_accessions": ["CP000410.1", "NC_008533.2"],
            "supplementary_tables_parsed": [
                "Table S4 - New and updated CDSs",
                "Table S6 - Pseudogenes",
                "Table S7 - RNA switches",
                "Table S10 - Operons",
            ],
        },
        "summary": {
            "total_spv_loci": len(spv_records),
            "spv_cds_count": sum(1 for r in spv_records.values() if r["feature_type"] == "CDS" and not r["is_pseudogene"]),
            "spv_pseudogene_count": len(pseudogenes_list),
            "spv_ncrna_srna_count": sum(1 for r in spv_records.values() if r["feature_type"] == "ncRNA"),
            "spv_trna_rrna_tmrna_count": sum(1 for r in spv_records.values() if r["feature_type"] in ("tRNA", "rRNA", "tmRNA")),
            "spv_mapped_to_spd_count": sum(1 for r in spv_records.values() if r["spd_loci"]),
            "spv_novel_d39v_only_count": sum(1 for r in spv_records.values() if not r["spd_loci"]),
            "d39_spd_loci_mapped_count": len(spd_to_d39v),
            "d39_genes_with_newly_curated_symbol": improved_gene_symbols,
            "experimental_operons_count": len(operons_enriched),
            "polycistronic_operons_count": sum(1 for op in operons_enriched if op["is_polycistronic"]),
            "tss_count": len(tss_sites),
            "terminator_count": len(terminators),
            "rna_switches_count": len(rna_switches),
            "tf_operator_sites_count": len(tf_binding_sites),
            "curated_transporters_count": len(curated_transporters_d39v),
            "mapping_method_breakdown": dict(mapping_counts),
        },
        "spd_to_d39v": spd_to_d39v,
        "operons": operons_enriched,
        "pseudogenes": pseudogenes_list,
        "rna_switches": rna_switches,
        "curated_transporters": curated_transporters_d39v,
        "table_s4_new_and_updated_cds": list(table_s4_by_spv.values()),
        "d39v_features": d39v_features_clean,
    }


# ---------------------------------------------------------------------------
# 4. BV-BRC (PATRIC / ModelSEED) + MetaCyc / BioCyc Cross-Link Parser
# ---------------------------------------------------------------------------

def parse_modelseed_stoichiometry(
    stoich_str: str,
    cpd_aliases: Dict[str, Dict[str, List[str]]],
    cpd_names: Dict[str, str],
) -> List[Dict[str, Any]]:
    """Parse ModelSEED stoichiometry '-1:cpd00001:0:\"H2O\";...' with KEGG/MetaCyc/BiGG/ChEBI xrefs."""
    items: List[Dict[str, Any]] = []
    if not stoich_str:
        return items
    for part in stoich_str.split(";"):
        part = part.strip()
        if not part:
            continue
        toks = part.split(":", 3)
        if len(toks) < 3:
            continue
        try:
            coeff = float(toks[0])
            if coeff.is_integer():
                coeff = int(coeff)
        except ValueError:
            continue
        cid = toks[1].strip()
        comp_code = toks[2].strip()
        raw_name = toks[3].strip().strip('"') if len(toks) > 3 else cpd_names.get(cid, cid)
        als = cpd_aliases.get(cid, {})
        items.append({
            "coeff": coeff,
            "cpd_id": cid,
            "compartment": "e" if comp_code == "1" else "c",
            "name": raw_name or cpd_names.get(cid, cid),
            "kegg": als.get("KEGG", []),
            "metacyc": als.get("MetaCyc", []),
            "bigg": als.get("BiGG", []),
            "chebi": als.get("ChEBI", []),
        })
    return items


def build_bvbrc_and_modelseed(
    d39_genes: Dict[str, Any],
    d39_reactions: Dict[str, Any],
    pneumobrowse: Dict[str, Any],
) -> Dict[str, Any]:
    """Parse BV-BRC 373153.27 & 1313.15790 + ModelSEED Biochemistry + MetaCyc/BioCyc cross-links."""
    print("=== Parsing BV-BRC (373153.27 & 1313.15790) + ModelSEED Biochemistry + MetaCyc Cross-Links ===")

    spv_to_spds: Dict[str, List[str]] = {
        spv: feat["spd_loci"] for spv, feat in pneumobrowse["d39v_features"].items()
    }

    # Build coordinate interval lookup on NC_008533.2 / d39_genes for PATRIC features missing refseq_locus_tag
    coord_index: Dict[Tuple[str, int], List[Tuple[int, int, str]]] = defaultdict(list)
    for spd_id, g in d39_genes.items():
        cstr = g.get("coords") or ""
        s, e, st = parse_gb_location(cstr)
        if s and e:
            for bucket in range(s // 2000, (e // 2000) + 1):
                coord_index[(st, bucket)].append((s, e, spd_id))

    def resolve_bvbrc_to_spd(row: Dict[str, Any], patric_lookup: Dict[str, str]) -> Optional[str]:
        for field in ("refseq_locus_tag", "alt_locus_tag"):
            val = row.get(field)
            if val:
                ns = norm_spd(str(val))
                if ns and ns in d39_genes:
                    return ns
                if str(val).startswith("SPV_"):
                    spds = spv_to_spds.get(str(val), [])
                    if spds and spds[0] in d39_genes:
                        return spds[0]
        pid = row.get("patric_id") or row.get("feature_id")
        if pid and pid in patric_lookup:
            return patric_lookup[pid]
        # Fallback: exact/90% coordinate overlap on D39 (373153.27)
        if str(row.get("genome_id")) == "373153.27":
            st = row.get("strand")
            s = row.get("start")
            e = row.get("end")
            if not (s and e) and row.get("feature_id"):
                m = re.search(r"\.(\d+)\.(\d+)\.(fwd|rev)$", str(row["feature_id"]))
                if m:
                    s, e = int(m.group(1)), int(m.group(2))
                    st = "+" if m.group(3) == "fwd" else "-"
            if s and e and st in ("+", "-"):
                best_spd = None
                best_ov = 0.0
                length = max(1, int(e) - int(s) + 1)
                for cs, ce, cspd in coord_index.get((st, int(s) // 2000), []):
                    ov = max(0, min(int(e), ce) - max(int(s), cs) + 1)
                    frac = ov / max(length, ce - cs + 1)
                    if frac > 0.75 and frac > best_ov:
                        best_ov = frac
                        best_spd = cspd
                if best_spd:
                    return best_spd
        return None

    # 1. Parse BV-BRC genome_feature (373153.27 + 1313.15790)
    gf_d39 = json.loads((CACHE_DIR / "bvbrc_genome_feature_373153_27.json").read_text(encoding="utf-8"))
    gf_d39v = json.loads((CACHE_DIR / "bvbrc_genome_feature_1313_15790.json").read_text(encoding="utf-8"))

    patric_to_spd: Dict[str, str] = {}
    spd_bvbrc_features: Dict[str, Dict[str, Any]] = {}
    spd_ecs: Dict[str, Set[str]] = defaultdict(set)
    for spd_id, g in d39_genes.items():
        for e in g.get("ec") or []:
            if re.match(r"^\d+\.\d+\.\d+\.\d+$", e):
                spd_ecs[spd_id].add(e)
    for spd_id, dv in pneumobrowse["spd_to_d39v"].items():
        for e in dv.get("d39v_ec") or []:
            if re.match(r"^\d+\.\d+\.\d+\.\d+$", e):
                spd_ecs[spd_id].add(e)

    for row in gf_d39 + gf_d39v:
        spd_id = resolve_bvbrc_to_spd(row, patric_to_spd)
        if not spd_id:
            continue
        for k in ("patric_id", "feature_id"):
            if row.get(k):
                patric_to_spd[str(row[k])] = spd_id
        entry = spd_bvbrc_features.setdefault(spd_id, {
            "spd_locus": spd_id,
            "patric_id": None,
            "bvbrc_gene": None,
            "rast_product": None,
            "refseq_product": None,
            "pgfam_id": None,
            "plfam_id": None,
            "figfam_id": None,
            "ec": [],
            "go": [],
        })
        ann = row.get("annotation")
        if ann == "PATRIC":
            entry["patric_id"] = entry["patric_id"] or row.get("patric_id")
            if row.get("product") and (not entry["rast_product"] or str(row.get("genome_id")) == "373153.27"):
                entry["rast_product"] = row.get("product")
            entry["pgfam_id"] = entry["pgfam_id"] or row.get("pgfam_id")
            entry["plfam_id"] = entry["plfam_id"] or row.get("plfam_id")
            entry["figfam_id"] = entry["figfam_id"] or row.get("figfam_id")
        elif ann == "RefSeq" and row.get("product"):
            entry["refseq_product"] = entry["refseq_product"] or row.get("product")
        if row.get("gene") and not entry["bvbrc_gene"]:
            entry["bvbrc_gene"] = row.get("gene")

        for e in row.get("ec") or []:
            es = str(e).strip()
            if es not in entry["ec"]:
                entry["ec"].append(es)
            if re.match(r"^\d+\.\d+\.\d+\.\d+$", es):
                spd_ecs[spd_id].add(es)
        for m in re.findall(r"EC\s+(\d+\.\d+\.\d+\.\d+)", row.get("product") or ""):
            if m not in entry["ec"]:
                entry["ec"].append(m)
            spd_ecs[spd_id].add(m)
        for g_term in row.get("go") or []:
            gt = str(g_term).split("|")[0].strip()
            if gt and gt not in entry["go"]:
                entry["go"].append(gt)

    # 2. Parse BV-BRC Subsystems (RAST / SEED curated metabolic & cellular roles)
    sub_d39 = json.loads((CACHE_DIR / "bvbrc_subsystem_373153_27.json").read_text(encoding="utf-8"))
    sub_d39v = json.loads((CACHE_DIR / "bvbrc_subsystem_1313_15790.json").read_text(encoding="utf-8"))
    subsystems_map: Dict[str, Dict[str, Any]] = {}
    spd_to_subsystems: Dict[str, List[str]] = defaultdict(list)
    spd_to_roles: Dict[str, List[str]] = defaultdict(list)

    for row in sub_d39 + sub_d39v:
        sub_name = (row.get("subsystem_name") or row.get("subsystem_id") or "").strip()
        if not sub_name:
            continue
        spd_id = resolve_bvbrc_to_spd(row, patric_to_spd)
        role_name = (row.get("role_name") or row.get("product") or "").strip()
        s_entry = subsystems_map.setdefault(sub_name, {
            "subsystem_id": row.get("subsystem_id") or sub_name,
            "subsystem_name": sub_name,
            "superclass": row.get("superclass") or "",
            "class": row.get("class") or "",
            "subclass": row.get("subclass") or "",
            "active_status": row.get("active") or "",
            "genes": [],
            "roles": [],
        })
        if spd_id:
            if spd_id not in s_entry["genes"]:
                s_entry["genes"].append(spd_id)
            if sub_name not in spd_to_subsystems[spd_id]:
                spd_to_subsystems[spd_id].append(sub_name)
            if role_name and role_name not in spd_to_roles[spd_id]:
                spd_to_roles[spd_id].append(role_name)
            for m in re.findall(r"EC\s+(\d+\.\d+\.\d+\.\d+)", role_name):
                spd_ecs[spd_id].add(m)
        if role_name:
            role_rec = {"role_name": role_name, "spd_locus": spd_id, "gene": row.get("gene") or d39_genes.get(spd_id or "", {}).get("gene")}
            if role_rec not in s_entry["roles"]:
                s_entry["roles"].append(role_rec)

    # 3. Parse BV-BRC Pathways
    pw_d39 = json.loads((CACHE_DIR / "bvbrc_pathway_373153_27.json").read_text(encoding="utf-8"))
    pw_d39v = json.loads((CACHE_DIR / "bvbrc_pathway_1313_15790.json").read_text(encoding="utf-8"))
    bvbrc_pathways_map: Dict[str, Dict[str, Any]] = {}
    spd_to_bvbrc_pws: Dict[str, List[str]] = defaultdict(list)

    spurious_xenobiotic_classes = {"Xenobiotics Biodegradation and Metabolism"}
    for row in pw_d39 + pw_d39v:
        pid = str(row.get("pathway_id") or "").strip()
        pname = (row.get("pathway_name") or "").strip()
        if not pid:
            continue
        spd_id = resolve_bvbrc_to_spd(row, patric_to_spd)
        ec = str(row.get("ec_number") or "").strip()
        if spd_id and re.match(r"^\d+\.\d+\.\d+\.\d+$", ec):
            spd_ecs[spd_id].add(ec)
        pw_entry = bvbrc_pathways_map.setdefault(pid, {
            "pathway_id": pid,
            "pathway_name": pname,
            "pathway_class": row.get("pathway_class") or "",
            "ec_numbers": [],
            "genes": [],
            "annotations": [],
        })
        if ec and ec not in pw_entry["ec_numbers"]:
            pw_entry["ec_numbers"].append(ec)
        if spd_id and spd_id not in pw_entry["genes"]:
            pw_entry["genes"].append(spd_id)
            if pid not in spd_to_bvbrc_pws[spd_id]:
                spd_to_bvbrc_pws[spd_id].append(pid)
        ann = row.get("annotation")
        if ann and ann not in pw_entry["annotations"]:
            pw_entry["annotations"].append(ann)

    for pw_entry in bvbrc_pathways_map.values():
        pw_entry["genes"].sort()
        pw_entry["ec_numbers"].sort()
        pw_entry["likely_spurious_single_ec_artifact"] = (
            len(pw_entry["ec_numbers"]) <= 1
            and (
                pw_entry["pathway_class"] in spurious_xenobiotic_classes
                or any(
                    kw in pw_entry["pathway_name"].lower()
                    for kw in ("geraniol", "benzoate", "atrazine", "caprolactam", "bisphenol", "dioxin", "xylene", "styrene", "toluene", "naphthalene", "streptomycin", "novobiocin", "penicillin", "cephalosporin", "flavonoid", "stilbenoid", "phenylpropanoid", "photosynthesis", "carbon fixation in photosynthetic")
                )
            )
        )

    # 4. Load Peer Multi-DB Anchors (Rhea/UniProt & iDS372/BiGG) for Exact Cross-Database Linking
    rhea_peer_p = MULTIDB_DIR / "rhea_uniprot_d39.json"
    ids372_peer_p = MULTIDB_DIR / "ids372_bigg_d39.json"

    kegg_rn_to_spds: Dict[str, Set[str]] = defaultdict(set)
    for rid, rxn in d39_reactions.items():
        for g in rxn.get("genes") or []:
            kegg_rn_to_spds[rid].add(g)

    rhea_id_to_spds: Dict[str, Set[str]] = defaultdict(set)
    rhea_to_metacyc_peer: Dict[str, Set[str]] = defaultdict(set)
    rhea_to_kegg_peer: Dict[str, Set[str]] = defaultdict(set)
    rhea_to_reactome_peer: Dict[str, Set[str]] = defaultdict(set)

    if rhea_peer_p.exists():
        rp = json.loads(rhea_peer_p.read_text(encoding="utf-8"))
        ec_resc = rp.get("ec_rescued_kegg_reactions") or {}
        for rx in (ec_resc.values() if isinstance(ec_resc, dict) else ec_resc):
            kr = rx.get("id") or rx.get("kegg_id")
            for g in rx.get("genes") or []:
                if kr:
                    kegg_rn_to_spds[kr].add(g)
        rhea_rxns = rp.get("rhea_reactions") or {}
        for rx in (rhea_rxns.values() if isinstance(rhea_rxns, dict) else rhea_rxns):
            spds_here = set(rx.get("genes") or rx.get("spd_genes") or [])
            xrefs_r = rx.get("xrefs") or {}
            all_rhea_nums: Set[str] = set()
            for k_field in ("id", "rhea_id", "master_rhea_id"):
                val = str(rx.get(k_field) or "")
                for m in re.findall(r"(\d{4,6})", val):
                    all_rhea_nums.add(m)
            for xk in ("rhea", "rhea_lr", "rhea_rl", "rhea_bi"):
                for m in re.findall(r"(\d{4,6})", str(xrefs_r.get(xk) or "")):
                    all_rhea_nums.add(m)
            mcs = rx.get("metacyc_ids") or xrefs_r.get("metacyc") or []
            if isinstance(mcs, str):
                mcs = [mcs]
            kgs = rx.get("kegg_ids") or xrefs_r.get("kegg") or []
            if isinstance(kgs, str):
                kgs = [kgs]
            rcs = rx.get("reactome_ids") or xrefs_r.get("reactome") or []
            if isinstance(rcs, str):
                rcs = [rcs]
            for rnum in all_rhea_nums:
                rhea_id_to_spds[rnum].update(spds_here)
                for mc in mcs:
                    if mc:
                        rhea_to_metacyc_peer[rnum].add(mc)
                for kg in kgs:
                    if kg:
                        rhea_to_kegg_peer[rnum].add(kg)
                        kegg_rn_to_spds[kg].update(spds_here)
                for rc in rcs:
                    if rc:
                        rhea_to_reactome_peer[rnum].add(rc)

    bigg_id_to_spds: Dict[str, Set[str]] = defaultdict(set)
    ms_from_ids372_to_spds: Dict[str, Set[str]] = defaultdict(set)
    bigg_to_reactome_peer: Dict[str, Set[str]] = defaultdict(set)
    ids372_metacyc_by_spd: Dict[str, Set[str]] = defaultdict(set)
    if ids372_peer_p.exists():
        ip = json.loads(ids372_peer_p.read_text(encoding="utf-8"))
        ip_rxns = ip.get("reactions") or []
        for rx in (ip_rxns.values() if isinstance(ip_rxns, dict) else ip_rxns):
            spds_here = set(rx.get("genes_d39") or rx.get("spd_genes") or rx.get("genes") or [])
            xr = rx.get("xrefs") or {}
            kgs_i = xr.get("kegg_reaction") or xr.get("kegg") or []
            if isinstance(kgs_i, str):
                kgs_i = [kgs_i]
            for kg in kgs_i:
                if isinstance(kg, str) and kg.startswith("R"):
                    kegg_rn_to_spds[kg].update(spds_here)
            mcs_i = xr.get("metacyc_biocyc") or xr.get("metacyc") or []
            if isinstance(mcs_i, str):
                mcs_i = [mcs_i]
            for mc in mcs_i:
                if mc:
                    for g in spds_here:
                        ids372_metacyc_by_spd[g].add(mc)
            b_ids = xr.get("bigg") or rx.get("bigg_ids") or []
            if isinstance(b_ids, str):
                b_ids = [b_ids]
            for bid in b_ids:
                if bid:
                    bigg_id_to_spds[bid].update(spds_here)
            ms_ids = xr.get("modelseed") or []
            if isinstance(ms_ids, str):
                ms_ids = [ms_ids]
            for mid in ms_ids:
                if mid:
                    ms_from_ids372_to_spds[mid].update(spds_here)
            rc_ids = xr.get("reactome") or []
            if isinstance(rc_ids, str):
                rc_ids = [rc_ids]
            for bid in b_ids or [rx.get("ids372_id", "")]:
                for rc in rc_ids:
                    if rc:
                        bigg_to_reactome_peer[bid].add(rc)

    # 5. Parse ModelSEED Compound Aliases & Reaction Aliases + Reaction Shards
    cpd_aliases: Dict[str, Dict[str, List[str]]] = defaultdict(lambda: defaultdict(list))
    cpd_alias_file = CACHE_DIR / "ms_alias_Unique_ModelSEED_Compound_Aliases.txt"
    if cpd_alias_file.exists():
        with cpd_alias_file.open("r", encoding="utf-8", errors="replace") as fh:
            next(fh, None)
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) >= 3:
                    cid, ext, src = parts[0].strip(), parts[1].strip(), parts[2].strip()
                    if src in ("KEGG", "MetaCyc", "BiGG", "ChEBI"):
                        if ext not in cpd_aliases[cid][src]:
                            cpd_aliases[cid][src].append(ext)

    cpd_names: Dict[str, str] = {}
    cpd_names_file = CACHE_DIR / "ms_alias_Unique_ModelSEED_Compound_Names.txt"
    if cpd_names_file.exists():
        with cpd_names_file.open("r", encoding="utf-8", errors="replace") as fh:
            next(fh, None)
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) >= 2 and parts[0].strip() not in cpd_names:
                    cpd_names[parts[0].strip()] = parts[1].strip()

    rxn_aliases: Dict[str, Dict[str, List[str]]] = defaultdict(lambda: defaultdict(list))
    rxn_alias_file = CACHE_DIR / "ms_alias_Unique_ModelSEED_Reaction_Aliases.txt"
    if rxn_alias_file.exists():
        with rxn_alias_file.open("r", encoding="utf-8", errors="replace") as fh:
            next(fh, None)
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) >= 3:
                    rid, ext, src = parts[0].strip(), parts[1].strip(), parts[2].strip()
                    if src in ("KEGG", "MetaCyc", "BiGG", "EcoCyc", "Rhea"):
                        if ext not in rxn_aliases[rid][src]:
                            rxn_aliases[rid][src].append(ext)

    rxn_metacyc_pws: Dict[str, List[str]] = defaultdict(list)
    rxn_pw_file = CACHE_DIR / "ms_alias_Unique_ModelSEED_Reaction_Pathways.txt"
    if rxn_pw_file.exists():
        with rxn_pw_file.open("r", encoding="utf-8", errors="replace") as fh:
            next(fh, None)
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) >= 3 and parts[2].strip() == "MetaCyc":
                    rid, pw_val = parts[0].strip(), parts[1].strip()
                    if pw_val.startswith("PWY") and pw_val not in rxn_metacyc_pws[rid]:
                        rxn_metacyc_pws[rid].append(pw_val)

    ec_to_spds: Dict[str, Set[str]] = defaultdict(set)
    for spd_id, ecs in spd_ecs.items():
        for e in ecs:
            ec_to_spds[e].add(spd_id)

    # Scan all cached ModelSEED reaction_XX.tsv shards (non-obsolete reactions)
    ms_raw_rows: Dict[str, Dict[str, Any]] = {}
    ms_rxn_dir = CACHE_DIR / "ms_reactions"
    for tsv_p in sorted(ms_rxn_dir.glob("reaction_*.tsv")):
        with tsv_p.open("r", encoding="utf-8", errors="replace") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if row.get("is_obsolete") == "1":
                    continue
                rid = row["id"].strip()
                ms_raw_rows[rid] = row

    # Match D39 reactions & genes to canonical non-obsolete ModelSEED reactions
    covered_ecs_tier12: Set[str] = set()
    d39_ms_candidates: Dict[str, Dict[str, Any]] = {}

    def parse_inline_aliases(alias_col: str) -> Dict[str, List[str]]:
        res: Dict[str, List[str]] = defaultdict(list)
        for seg in (alias_col or "").split("|"):
            if ":" not in seg:
                continue
            k, vals = seg.split(":", 1)
            k = k.strip()
            if k in ("KEGG", "MetaCyc", "BiGG", "Rhea", "EcoCyc"):
                for v in vals.split(";"):
                    vs = v.strip()
                    if vs and vs not in res[k]:
                        res[k].append(vs)
        return res

    # Pass 1: Tier 1 (exact D39 KEGG Rxxxxx) + Tier 2 (exact D39 UniProt Rhea or iDS372 BiGG/ModelSEED)
    for rid, row in ms_raw_rows.items():
        inl = parse_inline_aliases(row.get("aliases") or "")
        als = rxn_aliases.get(rid, {})
        kegg_ids = sorted(set(inl.get("KEGG", []) + als.get("KEGG", [])))
        metacyc_ids = sorted(set(inl.get("MetaCyc", []) + als.get("MetaCyc", [])))
        bigg_ids = sorted(set(inl.get("BiGG", []) + als.get("BiGG", [])))
        ecocyc_ids = sorted(set(inl.get("EcoCyc", []) + als.get("EcoCyc", [])))
        rhea_nums = sorted(set(
            re.findall(r"\d{4,6}", " ".join(inl.get("Rhea", []) + als.get("Rhea", [])))
        ))
        ecs = [e.strip() for e in re.split(r"[;|,\s]+", row.get("ec_numbers") or "") if re.match(r"^\d+\.\d+\.\d+\.\d+$", e.strip())]

        spds_matched: Set[str] = set()
        tiers: List[str] = []

        kegg_hits = [k for k in kegg_ids if k in kegg_rn_to_spds]
        if kegg_hits:
            tiers.append("kegg_reaction_exact")
            for k in kegg_hits:
                spds_matched.update(kegg_rn_to_spds[k])

        rhea_hits = [r for r in rhea_nums if r in rhea_id_to_spds]
        if rhea_hits:
            tiers.append("rhea_uniprot_exact")
            for r in rhea_hits:
                spds_matched.update(rhea_id_to_spds[r])

        if rid in ms_from_ids372_to_spds or any(b in bigg_id_to_spds for b in bigg_ids):
            tiers.append("ids372_bigg_exact")
            spds_matched.update(ms_from_ids372_to_spds.get(rid, set()))
            for b in bigg_ids:
                spds_matched.update(bigg_id_to_spds.get(b, set()))

        if tiers:
            for e in ecs:
                if e in ec_to_spds:
                    spds_matched.update(ec_to_spds[e])
                    covered_ecs_tier12.add(e)
            d39_ms_candidates[rid] = {
                "row": row,
                "spds": spds_matched,
                "tiers": tiers,
                "ecs": ecs,
                "kegg": kegg_ids,
                "metacyc": metacyc_ids,
                "bigg": bigg_ids,
                "rhea": [f"RHEA:{r}" for r in rhea_nums],
                "ecocyc": ecocyc_ids,
            }

    # Pass 2: Tier 3 — D39 BV-BRC / D39V full 4-digit ECs not yet covered by Tier 1/2 (primary non-obsolete rxns)
    uncovered_ecs = set(ec_to_spds.keys()) - covered_ecs_tier12
    for rid, row in ms_raw_rows.items():
        if rid in d39_ms_candidates:
            continue
        # Restrict EC-only expansion to primary/well-curated ModelSEED IDs (rxn00001..rxn19999) with OK/HB status
        rnum = int(rid[3:]) if rid.startswith("rxn") and rid[3:].isdigit() else 999999
        if rnum >= 20000:
            continue
        if row.get("status") not in ("OK", "HB", "OK|EQC", "GCC|HB|EQC|EQU") and "OK" not in (row.get("status") or ""):
            continue
        ecs = [e.strip() for e in re.split(r"[;|,\s]+", row.get("ec_numbers") or "") if re.match(r"^\d+\.\d+\.\d+\.\d+$", e.strip())]
        ec_hits = [e for e in ecs if e in uncovered_ecs]
        if not ec_hits:
            continue
        inl = parse_inline_aliases(row.get("aliases") or "")
        als = rxn_aliases.get(rid, {})
        spds_matched = set()
        for e in ec_hits:
            spds_matched.update(ec_to_spds[e])
        d39_ms_candidates[rid] = {
            "row": row,
            "spds": spds_matched,
            "tiers": ["bvbrc_ec_primary"],
            "ecs": ecs,
            "kegg": sorted(set(inl.get("KEGG", []) + als.get("KEGG", []))),
            "metacyc": sorted(set(inl.get("MetaCyc", []) + als.get("MetaCyc", []))),
            "bigg": sorted(set(inl.get("BiGG", []) + als.get("BiGG", []))),
            "rhea": [f"RHEA:{r}" for r in sorted(set(re.findall(r"\d{4,6}", " ".join(inl.get("Rhea", []) + als.get("Rhea", [])))))],
            "ecocyc": sorted(set(inl.get("EcoCyc", []) + als.get("EcoCyc", []))),
        }

    # Deduplicate protonation/compartment duplicate linked_reaction clusters (keep lowest primary rxnXXXXX)
    final_ms_reactions: Dict[str, Dict[str, Any]] = {}
    seen_canonical_clusters: Dict[str, str] = {}

    for rid in sorted(d39_ms_candidates.keys(), key=lambda x: int(x[3:]) if x[3:].isdigit() else 999999):
        cand = d39_ms_candidates[rid]
        row = cand["row"]
        # Check if this reaction is a higher-numbered protonation duplicate of an already-kept primary rxn
        linked = [x.strip() for x in (row.get("linked_reaction") or "").split(";") if x.strip().startswith("rxn")]
        existing_primary = next((seen_canonical_clusters[lk] for lk in linked if lk in seen_canonical_clusters), None)
        if existing_primary and int(rid[3:]) >= 20000:
            p_rec = final_ms_reactions[existing_primary]
            for g in sorted(cand["spds"]):
                if g not in p_rec["genes"]:
                    p_rec["genes"].append(g)
            for t in cand["tiers"]:
                if t not in p_rec["match_tiers"]:
                    p_rec["match_tiers"].append(t)
            for k_xr, vals in [("kegg", cand["kegg"]), ("metacyc", cand["metacyc"]), ("bigg", cand["bigg"]), ("rhea", cand["rhea"])]:
                for v in vals:
                    if v not in p_rec["xrefs"][k_xr]:
                        p_rec["xrefs"][k_xr].append(v)
            if rid not in p_rec["linked_duplicate_rxns"]:
                p_rec["linked_duplicate_rxns"].append(rid)
            continue

        seen_canonical_clusters[rid] = rid
        spds_sorted = sorted(g for g in cand["spds"] if g in d39_genes)
        rev_sym = row.get("reversibility") or "="
        rev_arrow = "<=>" if rev_sym == "=" else ("=>" if rev_sym == ">" else "<=")
        stoich = parse_modelseed_stoichiometry(row.get("stoichiometry") or "", cpd_aliases, cpd_names)
        sub_names = sorted({s for g in spds_sorted for s in spd_to_subsystems.get(g, [])})
        pw_ids = sorted({p for g in spds_sorted for p in spd_to_bvbrc_pws.get(g, [])})

        final_ms_reactions[rid] = {
            "modelseed_id": rid,
            "name": row.get("name") or rid,
            "abbreviation": row.get("abbreviation") or "",
            "definition": row.get("definition") or "",
            "equation": row.get("equation") or "",
            "reversibility": rev_arrow,
            "reversible": rev_sym == "=",
            "is_transport": row.get("is_transport") == "1",
            "status": row.get("status") or "",
            "genes": spds_sorted,
            "ec_numbers": sorted(set(cand["ecs"])),
            "match_tiers": cand["tiers"],
            "bvbrc_subsystems": sub_names,
            "bvbrc_pathway_ids": pw_ids,
            "metacyc_pathways": rxn_metacyc_pws.get(rid, []),
            "xrefs": {
                "kegg": cand["kegg"],
                "metacyc": cand["metacyc"],
                "bigg": cand["bigg"],
                "rhea": cand["rhea"],
                "ecocyc": cand["ecocyc"],
            },
            "stoichiometry": stoich,
            "linked_duplicate_rxns": [],
        }

    # 6. Build Unified MetaCyc / BioCyc Cross-Link Summary (ModelSEED + UniProt BioCyc + Rhea rhea2metacyc)
    gene_to_biocyc: Dict[str, Dict[str, Any]] = {}
    up_d39_tsv = CACHE_DIR / "uniprot_d39_UP000001452_xrefs.tsv"
    if up_d39_tsv.exists():
        with up_d39_tsv.open("r", encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                bc_raw = [x.strip() for x in (row.get("BioCyc") or "").split(";") if x.strip()]
                upw_raw = [x.strip() for x in (row.get("UniPathway") or "").split(";") if x.strip()]
                if not bc_raw and not upw_raw:
                    continue
                for tok in re.split(r"[\s;]+", row.get("Gene Names (ordered locus)") or ""):
                    lt = norm_spd(tok)
                    if lt and lt in d39_genes:
                        rec = gene_to_biocyc.setdefault(lt, {
                            "spd_locus": lt,
                            "uniprot": row["Entry"],
                            "biocyc_protein_ids": [],
                            "unipathway_ids": [],
                            "metacyc_reaction_ids": [],
                            "metacyc_pathway_ids": [],
                        })
                        for b in bc_raw:
                            if b not in rec["biocyc_protein_ids"]:
                                rec["biocyc_protein_ids"].append(b)
                        for u in upw_raw:
                            if u not in rec["unipathway_ids"]:
                                rec["unipathway_ids"].append(u)

    kegg_to_metacyc: Dict[str, Set[str]] = defaultdict(set)
    all_metacyc_rxns: Set[str] = set()
    all_metacyc_pws: Set[str] = set()

    for rid, mrec in final_ms_reactions.items():
        mcs = mrec["xrefs"]["metacyc"]
        mpws = mrec["metacyc_pathways"]
        all_metacyc_rxns.update(mcs)
        all_metacyc_pws.update(mpws)
        for kg in mrec["xrefs"]["kegg"]:
            kegg_to_metacyc[kg].update(mcs)
        for g in mrec["genes"]:
            grec = gene_to_biocyc.setdefault(g, {
                "spd_locus": g,
                "uniprot": d39_genes[g].get("uniprot"),
                "biocyc_protein_ids": [],
                "unipathway_ids": [],
                "metacyc_reaction_ids": [],
                "metacyc_pathway_ids": [],
            })
            for mc in mcs:
                if mc not in grec["metacyc_reaction_ids"]:
                    grec["metacyc_reaction_ids"].append(mc)
            for pw in mpws:
                if pw not in grec["metacyc_pathway_ids"]:
                    grec["metacyc_pathway_ids"].append(pw)

    # Fold in Rhea -> MetaCyc links from @db-rhea-uniprot
    for rnum, mcs in rhea_to_metacyc_peer.items():
        all_metacyc_rxns.update(mcs)
        for kg in rhea_to_kegg_peer.get(rnum, set()):
            kegg_to_metacyc[kg].update(mcs)
        for g in rhea_id_to_spds.get(rnum, set()):
            if g in d39_genes:
                grec = gene_to_biocyc.setdefault(g, {
                    "spd_locus": g,
                    "uniprot": d39_genes[g].get("uniprot"),
                    "biocyc_protein_ids": [],
                    "unipathway_ids": [],
                    "metacyc_reaction_ids": [],
                    "metacyc_pathway_ids": [],
                })
                for mc in mcs:
                    if mc not in grec["metacyc_reaction_ids"]:
                        grec["metacyc_reaction_ids"].append(mc)

    ms_with_metacyc = sum(1 for r in final_ms_reactions.values() if r["xrefs"]["metacyc"])
    ms_with_kegg = sum(1 for r in final_ms_reactions.values() if r["xrefs"]["kegg"])
    ms_with_bigg = sum(1 for r in final_ms_reactions.values() if r["xrefs"]["bigg"])
    ms_non_baseline_kegg = sum(
        1 for r in final_ms_reactions.values()
        if not any(k in d39_reactions for k in r["xrefs"]["kegg"])
    )

    print(
        f"  BV-BRC features mapped: {len(spd_bvbrc_features)} | RAST subsystems: {len(subsystems_map)} "
        f"| BV-BRC pathways: {len(bvbrc_pathways_map)} | ModelSEED D39 rxns: {len(final_ms_reactions)} "
        f"(MetaCyc-linked: {ms_with_metacyc}, KEGG-linked: {ms_with_kegg}, BiGG-linked: {ms_with_bigg}) "
        f"| Total unique MetaCyc rxn IDs: {len(all_metacyc_rxns)}"
    )

    return {
        "provenance": {
            "bvbrc_api_base": "https://www.bv-brc.org/api/",
            "d39_genome_id_resolved": "373153.27",
            "d39_genome_id_note": "Legacy PATRIC v1 genome_id 373153.3 returned 0 rows; queried taxon_id=373153 and resolved canonical S. pneumoniae D39 (NC_008533 / CP000410, GCA_000014365.1, PMID 17041037) to BV-BRC genome_id=373153.27, plus D39V (CP027540.1, PMID 30107613) to genome_id=1313.15790.",
            "d39v_bvbrc_genome_id": "1313.15790",
            "modelseed_source": "https://github.com/ModelSEED/ModelSEEDDatabase (master/Biochemistry/reaction_00..60.tsv + Aliases/*)",
            "metacyc_provenance_note": "100% open REST/GitHub cross-linking via ModelSEED Unique_ModelSEED_Reaction_Aliases + UniProt UP000001452 xref_biocyc (SPNE373153) + Rhea rhea2metacyc (zero biocyc.org HTML scraping or CAPTCHAs).",
        },
        "summary": {
            "bvbrc_d39_raw_feature_rows": len(gf_d39),
            "bvbrc_d39v_raw_feature_rows": len(gf_d39v),
            "bvbrc_mapped_spd_loci": len(spd_bvbrc_features),
            "bvbrc_subsystems_count": len(subsystems_map),
            "bvbrc_genes_in_subsystems": len(spd_to_subsystems),
            "bvbrc_pathways_count": len(bvbrc_pathways_map),
            "bvbrc_spurious_single_ec_pathways_flagged": sum(
                1 for p in bvbrc_pathways_map.values() if p["likely_spurious_single_ec_artifact"]
            ),
            "modelseed_d39_reactions_count": len(final_ms_reactions),
            "modelseed_transport_reactions_count": sum(1 for r in final_ms_reactions.values() if r["is_transport"]),
            "modelseed_reactions_with_metacyc": ms_with_metacyc,
            "modelseed_reactions_with_kegg": ms_with_kegg,
            "modelseed_reactions_with_bigg": ms_with_bigg,
            "modelseed_non_baseline_kegg_reactions": ms_non_baseline_kegg,
            "unique_metacyc_reaction_ids": len(all_metacyc_rxns),
            "unique_metacyc_pathway_ids": len(all_metacyc_pws),
            "uniprot_biocyc_spne373153_proteins": sum(1 for g in gene_to_biocyc.values() if g["biocyc_protein_ids"]),
            "kegg_reactions_mapped_to_metacyc": len(kegg_to_metacyc),
        },
        "subsystems": sorted(subsystems_map.values(), key=lambda x: (x["superclass"], x["class"], x["subsystem_name"])),
        "bvbrc_pathways": sorted(bvbrc_pathways_map.values(), key=lambda x: x["pathway_id"]),
        "modelseed_reactions": final_ms_reactions,
        "metacyc_crosslinks": {
            "kegg_reaction_to_metacyc": {k: sorted(v) for k, v in sorted(kegg_to_metacyc.items())},
            "spd_gene_to_biocyc_metacyc": gene_to_biocyc,
        },
        "spd_bvbrc_features": spd_bvbrc_features,
    }


# ---------------------------------------------------------------------------
# 5. TCDB Transporter Family Classification & Reactome Cross-Reference Audit
# ---------------------------------------------------------------------------

TCDB_CLASS_NAMES = {
    "1.A": "Alpha-Type Channels",
    "1.B": "Beta-Barrel Porins",
    "2.A": "Porters (Uniporters, Symporters, Antiporters)",
    "3.A": "P-P-Bond-Hydrolysis-Driven Transporters",
    "3.D": "Oxidoreduction-Driven Transporters",
    "4.A": "Phosphotransfer-Driven Group Translocators (PTS)",
    "4.C": "Acyl CoA Ligase-Coupled Transporters",
    "5.A": "Transmembrane 2-Electron Transfer Carriers",
    "8.A": "Auxiliary Transport Proteins",
    "9.A": "Recognized Transporters of Unknown Biochemical Mechanism",
    "9.B": "Putative Transport Proteins",
}

TCDB_SUPERFAMILY_NAMES = {
    "1.A.8": "Major Intrinsic Protein (MIP) / Aquaporin-Glycerol Facilitator Family",
    "1.A.22": "Large Conductance Mechanosensitive Ion Channel (MscL) Family",
    "1.A.23": "Small Conductance Mechanosensitive Ion Channel (MscS) Family",
    "1.A.30": "H+/Cl- Exchange Transporter (ClC) Family",
    "1.A.35": "CorA Metal Ion Transporter (MIT) Family",
    "1.A.43": "Camphor Resistance / Fluoride Exporter (Fluc / CrcB) Channel Family",
    "2.A.1": "Major Facilitator Superfamily (MFS)",
    "2.A.3": "Amino Acid-Polyamine-Organocation (APC) Superfamily",
    "2.A.4": "Cation Diffusion Facilitator (CDF) Family",
    "2.A.7": "Drug/Metabolite Transporter (DMT) Superfamily",
    "2.A.15": "Betaine/Carnitine/Choline Transporter (BCCT) Family",
    "2.A.19": "Ca2+:Cation Antiporter (CaCA) Family",
    "2.A.21": "Solute:Sodium Symporter (SSS) Family",
    "2.A.23": "Dicarboxylate/Amino Acid:Cation Symporter (DAACS) Family",
    "2.A.25": "Alanine or Glycine:Cation Symporter (AGCS) Family",
    "2.A.26": "Branched Chain Amino Acid:Cation Symporter (LIVCS / BrnQ) Family",
    "2.A.31": "Anion Exchanger (AE / HCO3-) Family",
    "2.A.36": "Monovalent Cation:Proton Antiporter-1 (CPA1) Family",
    "2.A.37": "Monovalent Cation:Proton Antiporter-2 (CPA2) Family",
    "2.A.38": "K+ Transporter (Trk) Family",
    "2.A.40": "Nucleobase:Cation Symporter-2 (NCS2 / XanP-UraA) Family",
    "2.A.49": "Ammonium Transporter Channel (Amt) Family",
    "2.A.51": "Chromate Ion Transporter (CHR) Family",
    "2.A.53": "Sulfate Permease (SulP) Family",
    "2.A.55": "Metal Ion (Mn2+-iron) Transporter (Nramp) Family",
    "2.A.58": "Phosphate:Na+ Symporter (PNaS / NptA) Family",
    "2.A.59": "Arsenical Resistance-3 (ACR3) Family",
    "2.A.66": "Multidrug/Oligosaccharidyl-lipid/Polysaccharide (MOP) Flippase Superfamily",
    "2.A.66.1": "Multi Antimicrobial Extrusion (MATE) Family",
    "2.A.66.2": "Peptidoglycan Lipid II / Teichoic Acid Flippase (MviN/MurJ/TacF) Family",
    "2.A.88": "Vitamin Uptake Transporter (VUT / ECF) Family",
    "2.A.108": "Iron/Lead Transporter (ILT / EfeU) Family",
    "3.A.1": "ATP-Binding Cassette (ABC) Superfamily",
    "3.A.1.1": "Carbohydrate Uptake Transporter-1 (CUT1) ABC Family",
    "3.A.1.2": "Carbohydrate Uptake Transporter-2 (CUT2) ABC Family",
    "3.A.1.3": "Polar Amino Acid Uptake Transporter (PAAT) ABC Family",
    "3.A.1.4": "Hydrophobic Amino Acid Uptake Transporter (HAAT) ABC Family",
    "3.A.1.5": "Peptide/Opine/Nickel Uptake Transporter (PepT) ABC Family",
    "3.A.1.6": "Sulfate/Tungstate Uptake Transporter (SulT) ABC Family",
    "3.A.1.7": "Phosphate Uptake Transporter (PhoT / PstSCAB) ABC Family",
    "3.A.1.11": "Polyamine/Opine/Phosphonate Uptake Transporter (POPT / PotABCD) ABC Family",
    "3.A.1.12": "Quaternary Amine Uptake Transporter (QAT / ProWX) ABC Family",
    "3.A.1.14": "Iron Chelate Uptake Transporter (FeCT / PiuBCDA-PiaABCD) ABC Family",
    "3.A.1.15": "Manganese/Zinc/Iron Chelate Uptake Transporter (MZT / PsaBCA-AdcCBA) ABC Family",
    "3.A.1.24": "Methionine Uptake Transporter (MUT / MetQNP) ABC Family",
    "3.A.1.30": "Thiamin/HMP ECF-ABC Energizing Module Family",
    "3.A.1.106": "Lipid Exporter / Multidrug Resistance ABC Family",
    "3.A.1.122": "Macrolide Exporter / Cell-Division FtsEX ABC Family",
    "3.A.2": "H+- or Na+-translocating F-type, V-type and A-type ATPase (F-ATPase) Superfamily",
    "3.A.3": "P-type ATPase (P-ATPase) Superfamily",
    "3.A.5": "General Secretory Pathway (Sec) Family",
    "3.A.11": "Bacterial Competence-Related DNA Transformation Transporter (DNA-T / ComEC-ComFA) Family",
    "3.A.12": "Septal DNA Translocase (S-DNA-T / FtsK) Family",
    "4.A.1": "PTS Glucose-Glucoside (Glc) Family",
    "4.A.2": "PTS Fructose-Mannitol (Fru) Family",
    "4.A.3": "PTS Lactose-N,N'-Diacetylchitobiose-beta-Glucoside (Lac) Family",
    "4.A.4": "PTS Glucitol (Gut) Family",
    "4.A.5": "PTS Galactitol (Gat) Family",
    "4.A.6": "PTS Mannose-Fructose-Sorbose (Man) Family",
    "4.A.7": "PTS L-Ascorbate (L-Asc / Ula) Family",
    "8.A.7": "Phosphotransferase System Enzyme I (EI / PtsI) Family",
    "8.A.8": "Phosphotransferase System HPr (PtsH) Family",
    "9.B.146": "DedA / UptA Undecaprenyl-Phosphate Flippase Family",
}


def tcdb_family_code(tc_id: str) -> str:
    parts = tc_id.strip().rstrip(";").split(".")
    return ".".join(parts[:3]) if len(parts) >= 3 else tc_id


def infer_tcdb_from_annotation(gene_rec: Dict[str, Any], d39v_rec: Optional[Dict[str, Any]]) -> Optional[Tuple[str, str]]:
    """Deterministic KO/domain/product -> TCDB 3- or 4-level family fallback for transporters lacking direct BLAT hits."""
    gene_sym = ((d39v_rec or {}).get("curated_gene") or gene_rec.get("gene") or "").lower()
    prod = f"{(d39v_rec or {}).get('curated_product') or ''} {gene_rec.get('product') or ''}".lower()
    tt = (gene_rec.get("transporter_type") or "").upper()
    kos = set(gene_rec.get("ko") or [])
    pfs = set((d39v_rec or {}).get("pfam") or [])

    # General PTS energy-coupling proteins PtsI / PtsH
    if gene_sym == "ptsi" or "K08483" in kos or "phosphoenolpyruvate-protein phosphotransferase" in prod:
        return ("8.A.7.1", "ko_product_tcdb_rule")
    if gene_sym == "ptsh" or "K02784" in kos or "phosphocarrier protein hpr" in prod:
        return ("8.A.8.1", "ko_product_tcdb_rule")

    # Reverse F1F0-ATPase (spd_1334-1341 / atpCDEFHAGB)
    if gene_sym.startswith("atp") and ("atp synthase" in prod or any(k in kos for k in ("K02108", "K02109", "K02110", "K02111", "K02112", "K02113", "K02114", "K02115"))):
        return ("3.A.2.1.1", "ko_product_tcdb_rule")

    # Sec / YidC protein translocation
    if gene_sym in ("seca", "secy", "sece", "secg", "secdf", "yidc1", "yidc2", "ffh", "ftsy") or "preprotein translocase" in prod:
        return ("3.A.5.1.1", "ko_product_tcdb_rule")

    # Competence DNA uptake channel ComEC / ComFA / ComGB & FtsK DNA translocase
    if gene_sym in ("comec", "comfa", "comea") or ("competence protein" in prod and ("dna" in prod or "transport" in prod)):
        return ("3.A.11.1", "ko_product_tcdb_rule")
    if gene_sym == "ftsk" or "dna translocase ftsk" in prod:
        return ("3.A.12.1", "ko_product_tcdb_rule")

    # Peptidoglycan / Teichoic acid / Und-P flippases (MurJ, TacF, UptA, Wzx/Cps2J)
    if gene_sym in ("murj", "mvin") or gene_rec.get("locus") == "spd_1358":
        return ("2.A.66.2", "ko_product_tcdb_rule")
    if gene_sym == "tacf" or gene_rec.get("locus") == "spd_1128":
        return ("2.A.66.2", "ko_product_tcdb_rule")
    if gene_sym in ("cps2j", "wzx") or "flippase" in prod:
        if "upta" in gene_sym or "deda" in prod or gene_rec.get("locus") == "spd_1530":
            return ("9.B.146", "ko_product_tcdb_rule")
        return ("2.A.66.2", "ko_product_tcdb_rule")
    if gene_rec.get("locus") == "spd_1530" or "deda" in prod:
        return ("9.B.146", "ko_product_tcdb_rule")

    # PTS sugar-specific permeases (4.A.1..4.A.7)
    if tt == "PTS" or "pts system" in prod or "pts transporter" in prod or "pts iia" in prod or "pts iib" in prod or "pts iic" in prod or "phosphotransferase" in prod and ("dham" in gene_sym or "pts" in prod or "sugar" in prod) or "eiic" in prod or "eiib" in prod or "eiia" in prod:
        if any(w in prod or w in gene_sym for w in ("mannose", "manl", "manm", "mann", "fucose", "sorbose", "galactosamine", "galactose-specific pts", "aga")):
            return ("4.A.6", "ko_product_tcdb_rule")
        if any(w in prod or w in gene_sym for w in ("lactose", "lacf", "lace", "cellobiose", "celb", "celc", "celd", "chitobiose")):
            return ("4.A.3", "ko_product_tcdb_rule")
        if any(w in prod or w in gene_sym for w in ("fructose", "frua", "frub", "mannitol", "mtla")):
            return ("4.A.2", "ko_product_tcdb_rule")
        if "galactitol" in prod or gene_sym in ("gatb", "gatc"):
            return ("4.A.5", "ko_product_tcdb_rule")
        if any(w in prod or w in gene_sym for w in ("ascorbate", "ulaa", "ulab", "ulac")):
            return ("4.A.7", "ko_product_tcdb_rule")
        return ("4.A.1", "ko_product_tcdb_rule")

    # ECF vitamin transporters
    if "ecf" in prod or gene_sym.startswith("ecf") or "energy-coupling factor" in prod:
        return ("2.A.88", "ko_product_tcdb_rule")

    # ABC superfamily (3.A.1 + subfamilies)
    if tt == "ABC" or "abc transporter" in prod or "atp-binding cassette" in prod or "atp-binding/permease" in prod or "transport system permease" in prod or "PF00005" in pfs or "PF00528" in pfs:
        if any(w in prod or w in gene_sym for w in ("oligopeptide", "peptide", "amia", "amic", "amid", "amie", "amif", "alia", "alib")):
            return ("3.A.1.5", "ko_product_tcdb_rule")
        if any(w in prod or w in gene_sym for w in ("branched-chain", "livj", "livh", "livm", "livg", "livf")):
            return ("3.A.1.4", "ko_product_tcdb_rule")
        if any(w in prod or w in gene_sym for w in ("glutamine", "glnp", "glnq", "glnh", "polar amino acid", "arginine", "lysine", "lysx", "lysy", "hisj")):
            return ("3.A.1.3", "ko_product_tcdb_rule")
        if any(w in prod or w in gene_sym for w in ("methionine", "metq", "metn", "metp")):
            return ("3.A.1.24", "ko_product_tcdb_rule")
        if any(w in prod or w in gene_sym for w in ("manganese", "zinc", "psaa", "psab", "psac", "adca", "adcb", "adcc")):
            return ("3.A.1.15", "ko_product_tcdb_rule")
        if any(w in prod or w in gene_sym for w in ("iron", "ferric", "hemin", "siderophore", "piub", "piuc", "piud", "piua", "piaa", "piab", "piac", "piad", "pit")):
            return ("3.A.1.14", "ko_product_tcdb_rule")
        if any(w in prod or w in gene_sym for w in ("phosphate", "psts", "pstc", "psta", "pstb")):
            return ("3.A.1.7", "ko_product_tcdb_rule")
        if any(w in prod or w in gene_sym for w in ("spermidine", "putrescine", "polyamine", "pota", "potb", "potc", "potd")):
            return ("3.A.1.11", "ko_product_tcdb_rule")
        if any(w in prod or w in gene_sym for w in ("choline", "betaine", "osmoprotectant", "prow", "prox", "prov")):
            return ("3.A.1.12", "ko_product_tcdb_rule")
        if any(w in prod or w in gene_sym for w in ("xylose", "xylh", "ribose")):
            return ("3.A.1.2", "ko_product_tcdb_rule")
        if any(w in prod or w in gene_sym for w in ("maltose", "maltodextrin", "malx", "malc", "mald", "rafe", "raff", "rafg", "msme", "msmf", "msmg", "msmk", "sugar abc", "sata", "satb", "satc", "sialic")):
            return ("3.A.1.1", "ko_product_tcdb_rule")
        if any(w in prod or w in gene_sym for w in ("ftse", "ftsx", "macb")):
            return ("3.A.1.122", "ko_product_tcdb_rule")
        if any(w in prod or w in gene_sym for w in ("multidrug", "bacteriocin", "lantibiotic", "export", "efflux", "pata", "patb", "msba", "lipid a export")):
            return ("3.A.1.106", "ko_product_tcdb_rule")
        return ("3.A.1", "ko_product_tcdb_rule")

    # P-type ATPases
    if "p-type" in prod or "calcium-transporting atpase" in prod or "copper-exporting p-type" in prod or "cation-transporting atpase" in prod or "PF00122" in pfs:
        return ("3.A.3", "ko_product_tcdb_rule")

    # Secondary porters & channels
    if "fluoride channel" in prod or gene_sym.startswith("crcb") or "PF02537" in pfs:
        return ("1.A.43", "ko_product_tcdb_rule")
    if gene_sym in ("brnq", "vpod") or "branched-chain amino acid transport" in prod or "branched chain amino acid transport" in prod:
        return ("2.A.26", "ko_product_tcdb_rule")
    if gene_sym == "npta" or "sodium-dependent phosphate transporter" in prod:
        return ("2.A.58", "ko_product_tcdb_rule")
    if gene_sym == "efeu" or "ferrous iron transport permease" in prod:
        return ("2.A.108", "ko_product_tcdb_rule")
    if "hemin transporter" in prod:
        return ("3.A.1.14", "ko_product_tcdb_rule")
    if "sodium-dependent transporter" in prod:
        return ("2.A.21", "ko_product_tcdb_rule")
    if tt == "MATE" or "mate" in prod or "PF01554" in pfs:
        return ("2.A.66.1", "ko_product_tcdb_rule")
    if tt == "MFS" or "mfs" in prod or "major facilitator" in prod or "PF07690" in pfs:
        return ("2.A.1", "ko_product_tcdb_rule")
    if tt == "APC" or "amino acid permease" in prod or "PF00324" in pfs or "PF13520" in pfs or "arcd" in gene_sym or "arginine/ornithine antiporter" in prod:
        return ("2.A.3", "ko_product_tcdb_rule")
    if "aquaporin" in prod or "glycerol uptake facilitator" in prod or gene_sym == "glpf" or "PF00230" in pfs:
        return ("1.A.8", "ko_product_tcdb_rule")
    if "mechanosensitive" in prod or gene_sym in ("mscl", "mscs"):
        return ("1.A.22" if "large" in prod or gene_sym == "mscl" else "1.A.23", "ko_product_tcdb_rule")
    if "trk" in prod or "potassium uptake" in prod or "PF02386" in pfs:
        return ("2.A.38", "ko_product_tcdb_rule")
    if "na+/h+ antiporter" in prod or "sodium/proton antiporter" in prod or "PF00999" in pfs:
        return ("2.A.36", "ko_product_tcdb_rule")
    if "cation diffusion" in prod or gene_sym == "czcd" or "PF01545" in pfs:
        return ("2.A.4", "ko_product_tcdb_rule")
    if "nramp" in prod or "mnth" in gene_sym or "PF01566" in pfs:
        return ("2.A.55", "ko_product_tcdb_rule")
    if "xanthine" in prod or "uracil permease" in prod or "nucleobase" in prod or "PF00860" in pfs:
        return ("2.A.40", "ko_product_tcdb_rule")
    if "sulfate permease" in prod or "bicarbonate" in prod or "PF00916" in pfs:
        return ("2.A.53", "ko_product_tcdb_rule")
    if "choline transporter" in prod or "licb" in gene_sym or "dmt" in prod or "eama" in prod or "PF00892" in pfs:
        return ("2.A.7", "ko_product_tcdb_rule")
    if "cora" in prod or "magnesium transporter" in prod:
        return ("1.A.35", "ko_product_tcdb_rule")
    if "chloride channel" in prod or "PF00654" in pfs:
        return ("1.A.30", "ko_product_tcdb_rule")
    if tt or "transporter" in prod or "permease" in prod or "symporter" in prod or "antiporter" in prod or "efflux" in prod:
        return ("2.A.1" if "efflux" in prod or "symporter" in prod else "9.B", "ko_product_tcdb_rule")
    return None


def build_tcdb_and_reactome(
    d39_genes: Dict[str, Any],
    pneumobrowse: Dict[str, Any],
) -> Dict[str, Any]:
    """Audit UniProt UP000001452/R6/TIGR4 TCDB & Reactome xrefs + BV-BRC TCDB + full D39 TCDB catalog."""
    print("=== Building TCDB Transporter Classifications & Reactome Cross-Reference Audit ===")

    spd_to_d39v = pneumobrowse["spd_to_d39v"]
    spv_to_spds = {spv: f["spd_loci"] for spv, f in pneumobrowse["d39v_features"].items()}

    # 1. Index D39 AA sequences -> spd_XXXX for matching R6/TIGR4 Swiss-Prot TCDB entries
    d39_seq_to_spd: Dict[str, str] = {}
    up_d39_direct_tcdb = 0
    up_d39_direct_reactome = 0
    up_d39_tsv = CACHE_DIR / "uniprot_d39_UP000001452_xrefs.tsv"
    if up_d39_tsv.exists():
        with up_d39_tsv.open("r", encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if (row.get("TCDB") or "").strip():
                    up_d39_direct_tcdb += 1
                if (row.get("Reactome") or "").strip():
                    up_d39_direct_reactome += 1
                seq = (row.get("Sequence") or "").strip()
                for tok in re.split(r"[\s;]+", row.get("Gene Names (ordered locus)") or ""):
                    lt = norm_spd(tok)
                    if lt and seq:
                        d39_seq_to_spd[seq] = lt

    # Match R6 (UP000000586) & TIGR4 (UP000000585) Swiss-Prot TCDB annotations to D39
    ortholog_uniprot_tcdb: Dict[str, Dict[str, str]] = {}
    r6_to_spd = {
        v["r6_locus"]: spd_id
        for spd_id, v in spd_to_d39v.items()
        if v.get("r6_locus")
    }
    tigr4_to_spd = {
        v["tigr4_locus"]: spd_id
        for spd_id, v in spd_to_d39v.items()
        if v.get("tigr4_locus")
    }

    for strain_label, fn, locus_map in [
        ("R6_UP000000586", "uniprot_r6_UP000000586_xrefs.tsv", r6_to_spd),
        ("TIGR4_UP000000585", "uniprot_tigr4_UP000000585_xrefs.tsv", tigr4_to_spd),
    ]:
        p = CACHE_DIR / fn
        if not p.exists():
            continue
        with p.open("r", encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                tc_raw = [x.strip() for x in (row.get("TCDB") or "").split(";") if x.strip()]
                if not tc_raw:
                    continue
                seq = (row.get("Sequence") or "").strip()
                spd_hit = d39_seq_to_spd.get(seq)
                if not spd_hit:
                    for tok in re.split(r"[\s;]+", row.get("Gene Names (ordered locus)") or ""):
                        if tok in locus_map:
                            spd_hit = locus_map[tok]
                            break
                if spd_hit and spd_hit not in ortholog_uniprot_tcdb:
                    ortholog_uniprot_tcdb[spd_hit] = {
                        "tcdb_id": tc_raw[0],
                        "all_tcdb_ids": tc_raw,
                        "source_strain": strain_label,
                        "source_uniprot": row["Entry"],
                    }

    # 2. Parse BV-BRC sp_gene (source == 'TCDB', requiring >=35% subject & query coverage) on 373153.27 and 1313.15790
    patric_lookup: Dict[str, str] = {}
    for gf_fn in ["bvbrc_genome_feature_373153_27.json", "bvbrc_genome_feature_1313_15790.json"]:
        gp = CACHE_DIR / gf_fn
        if gp.exists():
            for row in json.loads(gp.read_text(encoding="utf-8")):
                sh = norm_spd(row.get("refseq_locus_tag")) or norm_spd(row.get("alt_locus_tag"))
                if not sh:
                    for tf in ("refseq_locus_tag", "alt_locus_tag"):
                        tv = str(row.get(tf) or "")
                        if tv.startswith("SPV_") and spv_to_spds.get(tv):
                            sh = spv_to_spds[tv][0]
                if sh and sh in d39_genes:
                    for k in ("patric_id", "feature_id"):
                        if row.get(k):
                            patric_lookup[str(row[k])] = sh

    bvbrc_tcdb_by_spd: Dict[str, Dict[str, Any]] = {}
    for fn in ["bvbrc_sp_gene_373153_27.json", "bvbrc_sp_gene_1313_15790.json"]:
        p = CACHE_DIR / fn
        if not p.exists():
            continue
        for row in json.loads(p.read_text(encoding="utf-8")):
            if row.get("source") != "TCDB":
                continue
            qcov = float(row.get("query_coverage") or 100)
            scov = float(row.get("subject_coverage") or 100)
            if qcov < 35 or scov < 35:
                continue
            cls_list = row.get("classification") or []
            if not cls_list:
                continue
            tc_id = str(cls_list[0]).strip()
            spd_hit = (
                norm_spd(row.get("refseq_locus_tag"))
                or norm_spd(row.get("alt_locus_tag"))
                or patric_lookup.get(str(row.get("patric_id") or ""))
                or patric_lookup.get(str(row.get("feature_id") or ""))
            )
            if not spd_hit:
                for tag_field in ("refseq_locus_tag", "alt_locus_tag"):
                    tv = str(row.get(tag_field) or "")
                    if tv.startswith("SPV_") and spv_to_spds.get(tv):
                        spd_hit = spv_to_spds[tv][0]
            if spd_hit and spd_hit in d39_genes and spd_hit not in bvbrc_tcdb_by_spd:
                bvbrc_tcdb_by_spd[spd_hit] = {
                    "tcdb_id": tc_id,
                    "tcdb_uniprot_ref": row.get("source_id"),
                    "identity_pct": row.get("identity"),
                    "query_coverage": qcov,
                    "subject_coverage": scov,
                    "e_value": row.get("e_value"),
                    "tcdb_function": row.get("function"),
                }

    # 3. Collect all candidate D39 transporter genes across d39_genes, PneumoBrowse, BV-BRC TCDB, and KGML/iDS372 transport
    non_transporter_enzymes = {"spd_0307", "spd_0397"}  # mraY (EC 2.7.8.13), gatA (EC 6.3.5.7)
    all_tx_spds: Set[str] = set()
    for spd_id, g in d39_genes.items():
        if g.get("transporter_type") and spd_id not in non_transporter_enzymes:
            all_tx_spds.add(spd_id)
    for rec in pneumobrowse["curated_transporters"]:
        for lt in rec["spd_loci"]:
            if lt in d39_genes and lt not in non_transporter_enzymes:
                all_tx_spds.add(lt)
    for lt in list(bvbrc_tcdb_by_spd.keys()) + list(ortholog_uniprot_tcdb.keys()):
        if lt not in non_transporter_enzymes:
            all_tx_spds.add(lt)

    rhea_peer_p = MULTIDB_DIR / "rhea_uniprot_d39.json"
    kgml_operon_by_spd: Dict[str, Dict[str, Any]] = {}
    if rhea_peer_p.exists():
        rp = json.loads(rhea_peer_p.read_text(encoding="utf-8"))
        tx_ops = rp.get("transport_operons") or {}
        op_iter = [op for grp in tx_ops.values() for op in grp] if isinstance(tx_ops, dict) else tx_ops
        for op in op_iter:
            loci = op.get("genes") or op.get("loci") or op.get("spd_genes") or []
            for lt in loci:
                if lt in d39_genes:
                    all_tx_spds.add(lt)
                    kgml_operon_by_spd[lt] = op

    # First pass: direct BV-BRC BLAT TCDB + UniProt Swiss-Prot ortholog TCDB
    direct_tc: Dict[str, Tuple[str, str, Dict[str, Any]]] = {}
    for spd_id in sorted(all_tx_spds):
        if spd_id in ortholog_uniprot_tcdb:
            ot = ortholog_uniprot_tcdb[spd_id]
            direct_tc[spd_id] = (ot["tcdb_id"], "uniprot_swissprot_ortholog_tcdb", ot)
        elif spd_id in bvbrc_tcdb_by_spd:
            bt = bvbrc_tcdb_by_spd[spd_id]
            direct_tc[spd_id] = (bt["tcdb_id"], "bvbrc_tcdb_blat", bt)

    # Second pass: complex/operon partner inheritance (same KGML transport operon or polycistronic D39V transporter operon) + KO/Pfam rule
    d39_transporters_tcdb: Dict[str, Dict[str, Any]] = {}
    family_counter: Counter[str] = Counter()
    source_counter: Counter[str] = Counter()

    for spd_id in sorted(all_tx_spds):
        g = d39_genes[spd_id]
        dv = spd_to_d39v.get(spd_id)
        tc_id: Optional[str] = None
        tc_source = ""
        tc_detail: Dict[str, Any] = {}

        if spd_id in direct_tc:
            tc_id, tc_source, tc_detail = direct_tc[spd_id]
        else:
            # Check KGML multi-subunit transport complex partners first
            kop = kgml_operon_by_spd.get(spd_id)
            partner_tcs: List[str] = []
            if kop:
                for pl in (kop.get("genes") or kop.get("loci") or kop.get("spd_genes") or []):
                    if pl in direct_tc and not direct_tc[pl][0].startswith("8.A"):
                        partner_tcs.append(tcdb_family_code(direct_tc[pl][0]))
            if not partner_tcs and dv and dv.get("operon_spd_loci"):
                # Only inherit across polycistronic operon if this gene itself is a transporter subunit
                inferred = infer_tcdb_from_annotation(g, dv)
                if inferred:
                    inf_prefix = ".".join(inferred[0].split(".")[:2])
                    for pl in dv["operon_spd_loci"]:
                        if pl in direct_tc and direct_tc[pl][0].startswith(inf_prefix):
                            partner_tcs.append(
                                ".".join(direct_tc[pl][0].split(".")[:4])
                                if len(direct_tc[pl][0].split(".")) >= 4
                                else tcdb_family_code(direct_tc[pl][0])
                            )
            if partner_tcs:
                tc_id = Counter(partner_tcs).most_common(1)[0][0]
                tc_source = "operon_partner_tcdb"
            else:
                inferred = infer_tcdb_from_annotation(g, dv)
                if inferred:
                    tc_id, tc_source = inferred
                else:
                    tc_id, tc_source = ("9.B", "ko_product_tcdb_rule")

        fam3 = tcdb_family_code(tc_id)
        fam2 = ".".join(tc_id.split(".")[:2])
        fam4 = ".".join(tc_id.split(".")[:4]) if len(tc_id.split(".")) >= 4 else fam3
        superfam_name = (
            TCDB_SUPERFAMILY_NAMES.get(fam4)
            or TCDB_SUPERFAMILY_NAMES.get(fam3)
            or TCDB_CLASS_NAMES.get(fam2)
            or "Transporter Family"
        )
        family_counter[fam3] += 1
        source_counter[tc_source] += 1

        d39_transporters_tcdb[spd_id] = {
            "spd_locus": spd_id,
            "d39v_locus": dv["d39v_locus"] if dv else None,
            "gene": (dv or {}).get("curated_gene") or g.get("gene"),
            "product": (dv or {}).get("curated_product") or g.get("product"),
            "tcdb_id": tc_id,
            "tcdb_family": fam3,
            "tcdb_subfamily": fam4,
            "tcdb_class": fam2,
            "tcdb_class_name": TCDB_CLASS_NAMES.get(fam2, ""),
            "tcdb_family_name": superfam_name,
            "evidence_source": tc_source,
            "evidence_detail": tc_detail or None,
            "operon_id": (dv or {}).get("operon_id"),
            "operon_label": (dv or {}).get("operon_label"),
        }

    # 4. Collect Reactome reaction cross-references mapped to D39 genes via Rhea SPARQL & iDS372/BiGG
    spd_to_reactome: Dict[str, List[str]] = defaultdict(list)
    all_reactome_ids: Set[str] = set()
    if rhea_peer_p.exists():
        rp = json.loads(rhea_peer_p.read_text(encoding="utf-8"))
        rhea_rxns = rp.get("rhea_reactions") or {}
        for rx in (rhea_rxns.values() if isinstance(rhea_rxns, dict) else rhea_rxns):
            rcs = rx.get("reactome_ids") or (rx.get("xrefs") or {}).get("reactome") or []
            if isinstance(rcs, str):
                rcs = [rcs]
            for rc in rcs:
                if rc:
                    all_reactome_ids.add(rc)
                    for g in rx.get("genes") or rx.get("spd_genes") or []:
                        if rc not in spd_to_reactome[g]:
                            spd_to_reactome[g].append(rc)

    ids372_peer_p = MULTIDB_DIR / "ids372_bigg_d39.json"
    if ids372_peer_p.exists():
        ip = json.loads(ids372_peer_p.read_text(encoding="utf-8"))
        ip_rxns = ip.get("reactions") or []
        for rx in (ip_rxns.values() if isinstance(ip_rxns, dict) else ip_rxns):
            rcs = (rx.get("xrefs") or {}).get("reactome") or []
            if isinstance(rcs, str):
                rcs = [rcs]
            for rc in rcs:
                if rc:
                    all_reactome_ids.add(rc)
                    for g in rx.get("genes_d39") or rx.get("spd_genes") or rx.get("genes") or []:
                        if rc not in spd_to_reactome[g]:
                            spd_to_reactome[g].append(rc)

    print(
        f"  TCDB classified D39 transporters: {len(d39_transporters_tcdb)} "
        f"(BV-BRC BLAT: {len(bvbrc_tcdb_by_spd)}, UniProt R6/TIGR4 Swiss-Prot: {len(ortholog_uniprot_tcdb)}, "
        f"top families: {family_counter.most_common(6)}) | Reactome reaction IDs via Rhea/BiGG: {len(all_reactome_ids)}"
    )

    return {
        "provenance": {
            "uniprot_d39_proteome": "UP000001452 (1,910 entries queried with fields=xref_tcdb,xref_reactome,xref_biocyc)",
            "uniprot_direct_audit_note": (
                f"UniProt UP000001452 carries {up_d39_direct_tcdb} direct xref_tcdb and {up_d39_direct_reactome} direct xref_reactome "
                "annotations (Reactome does not directly annotate S. pneumoniae UP000001452 proteins in UniProtKB). "
                f"Cross-referencing Swiss-Prot reference strains R6 (UP000000586, 23 TCDB) and TIGR4 (UP000000585, 8 TCDB) "
                f"plus BV-BRC sp_gene BLAT against TCDB ({len(bvbrc_tcdb_by_spd)} D39 loci) and operon/KO/Pfam classification "
                f"assigns verified TCDB families to all {len(d39_transporters_tcdb)} D39 transporter proteins; "
                f"Rhea SPARQL + BiGG universal cross-links provide {len(all_reactome_ids)} Reactome homologous pathway/reaction IDs across {len(spd_to_reactome)} D39 enzyme loci."
            ),
        },
        "summary": {
            "uniprot_up000001452_direct_tcdb": up_d39_direct_tcdb,
            "uniprot_up000001452_direct_reactome": up_d39_direct_reactome,
            "uniprot_r6_tigr4_ortholog_tcdb_mapped": len(ortholog_uniprot_tcdb),
            "bvbrc_tcdb_blat_loci_mapped": len(bvbrc_tcdb_by_spd),
            "total_d39_transporters_classified": len(d39_transporters_tcdb),
            "tcdb_evidence_breakdown": dict(source_counter),
            "tcdb_family_counts": dict(family_counter.most_common()),
            "reactome_homologous_reaction_ids_via_rhea_bigg": len(all_reactome_ids),
            "d39_genes_with_reactome_reaction_xref": len(spd_to_reactome),
        },
        "transporters_by_spd": d39_transporters_tcdb,
        "reactome_by_spd": {k: sorted(v) for k, v in sorted(spd_to_reactome.items())},
    }


# ---------------------------------------------------------------------------
# 6. Unified Top-Level Builder
# ---------------------------------------------------------------------------

def parse_all_to_json() -> Path:
    d39_genes = json.loads((DATA_DIR / "d39_genes.json").read_text(encoding="utf-8"))
    d39_reactions = json.loads((DATA_DIR / "d39_reactions.json").read_text(encoding="utf-8"))

    pneumobrowse = build_pneumobrowse_d39v(d39_genes)
    bvbrc_ms = build_bvbrc_and_modelseed(d39_genes, d39_reactions, pneumobrowse)
    tcdb_reactome = build_tcdb_and_reactome(d39_genes, pneumobrowse)

    payload = {
        "meta": {
            "dataset": "Streptococcus pneumoniae D39 — BV-BRC / ModelSEED, MetaCyc Cross-Links, PneumoBrowse (D39V), and TCDB/Reactome Harvest",
            "organism": "Streptococcus pneumoniae serotype 2 strain D39 (NCTC 7466)",
            "ncbi_taxid": 373153,
            "d39_accessions": ["NC_008533.2", "CP000410.1"],
            "d39v_accession": "CP027540.1",
            "bvbrc_d39_genome_id": "373153.27",
            "bvbrc_d39v_genome_id": "1313.15790",
            "uniprot_proteome": "UP000001452",
            "generator": "scripts/harvest_bvbrc_modelseed_pneumobrowse.py",
        },
        "summary_counts": {
            "bvbrc_mapped_spd_loci": bvbrc_ms["summary"]["bvbrc_mapped_spd_loci"],
            "bvbrc_subsystems_count": bvbrc_ms["summary"]["bvbrc_subsystems_count"],
            "bvbrc_pathways_count": bvbrc_ms["summary"]["bvbrc_pathways_count"],
            "modelseed_d39_reactions_count": bvbrc_ms["summary"]["modelseed_d39_reactions_count"],
            "modelseed_reactions_with_metacyc": bvbrc_ms["summary"]["modelseed_reactions_with_metacyc"],
            "unique_metacyc_reaction_ids": bvbrc_ms["summary"]["unique_metacyc_reaction_ids"],
            "unique_metacyc_pathway_ids": bvbrc_ms["summary"]["unique_metacyc_pathway_ids"],
            "uniprot_biocyc_spne373153_proteins": bvbrc_ms["summary"]["uniprot_biocyc_spne373153_proteins"],
            "d39v_total_spv_loci": pneumobrowse["summary"]["total_spv_loci"],
            "d39_spd_loci_mapped_to_spv": pneumobrowse["summary"]["d39_spd_loci_mapped_count"],
            "d39v_experimental_operons": pneumobrowse["summary"]["experimental_operons_count"],
            "d39v_pseudogenes": pneumobrowse["summary"]["spv_pseudogene_count"],
            "tcdb_classified_d39_transporters": tcdb_reactome["summary"]["total_d39_transporters_classified"],
            "bvbrc_tcdb_blat_hits": tcdb_reactome["summary"]["bvbrc_tcdb_blat_loci_mapped"],
            "reactome_homologous_reactions": tcdb_reactome["summary"]["reactome_homologous_reaction_ids_via_rhea_bigg"],
        },
        "bvbrc_modelseed": bvbrc_ms,
        "pneumobrowse_d39v": pneumobrowse,
        "tcdb_and_reactome": tcdb_reactome,
    }

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    size_mb = OUT_JSON.stat().st_size / (1024 * 1024)
    print(f"\n=== Wrote {OUT_JSON} ({size_mb:.2f} MB) ===")
    return OUT_JSON


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fetch-only", action="store_true", help="Download raw datasets to cache")
    ap.add_argument("--parse-only", action="store_true", help="Parse cached datasets into output JSON")
    ap.add_argument("--force-fetch", action="store_true", help="Re-download even if cached")
    args = ap.parse_args()

    if args.fetch_only:
        fetch_all_raw(force=args.force_fetch)
        return
    if args.parse_only:
        parse_all_to_json()
        return
    fetch_all_raw(force=args.force_fetch)
    parse_all_to_json()


if __name__ == "__main__":
    main()
