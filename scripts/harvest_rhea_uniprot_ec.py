#!/usr/bin/env python3
"""Harvest 100% of UniProt/Rhea biochemical & transport reactions, EC-rescued KEGG reactions,
and multi-subunit ABC (spd02010) + PTS (spd02060) transport systems for Streptococcus pneumoniae D39.

Outputs:
  - data/raw/multidb/rhea_uniprot_d39.json
  - data/raw/multidb/rhea_cache/rhea2kegg_reaction.tsv
  - data/raw/multidb/rhea_cache/rhea2metacyc.tsv
  - data/raw/multidb/rhea_cache/rhea2ec.tsv
  - data/raw/multidb/rhea_cache/rhea-directions.tsv

Usage:
  Offline parse from cached raw files (sandbox-safe):
    python3 scripts/harvest_rhea_uniprot_ec.py
  Refresh network caches first (requires HTTPS):
    python3 scripts/harvest_rhea_uniprot_ec.py --fetch
"""

from __future__ import annotations

import argparse
import glob
import hashlib
import json
import re
import subprocess
import sys
import xml.etree.ElementTree as ET
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
RAW_KEGG = DATA_DIR / "raw" / "kegg"
RAW_KGML = RAW_KEGG / "kgml"
RAW_RXN_DIR = RAW_KEGG / "reactions"
RAW_UNIPROT = DATA_DIR / "raw" / "uniprot"
MULTIDB_DIR = DATA_DIR / "raw" / "multidb"
RHEA_CACHE = MULTIDB_DIR / "rhea_cache"

REF_SPD_UNIPROT = Path("/Users/shamlokto/.gemini/antigravity/scratch/spn_cell_envelope/data/spd_to_uniprot.json")

# Import shared KEGG flatfile & cofactor separation helpers from harvest_kegg_uniprot.py
sys.path.insert(0, str(ROOT / "scripts"))
from harvest_kegg_uniprot import (  # type: ignore[import-not-found]
    COFACTOR_IDS_CORE,
    COFACTOR_PAIRS,
    SMALL_INORGANIC_COFACTORS,
    classify_reaction_sides,
    parse_equation_side,
    parse_kegg_flatfile_entries,
    parse_rclass_pairs,
    parse_tsv_pairs,
    strip_kegg_prefix,
)

# Common currency ChEBI / KEGG manual overrides for pH 7.3 microspecies frequently used in Rhea
MANUAL_CHEBI_TO_KEGG: Dict[str, str] = {
    "CHEBI:15377": "C00001",   # H2O
    "CHEBI:30616": "C00002",   # ATP(4-)
    "CHEBI:15422": "C00002",   # ATP
    "CHEBI:57540": "C00003",   # NAD(1-)
    "CHEBI:15846": "C00003",   # NAD+
    "CHEBI:57945": "C00004",   # NADH(2-)
    "CHEBI:16908": "C00004",   # NADH
    "CHEBI:57783": "C00005",   # NADPH(4-)
    "CHEBI:16474": "C00005",   # NADPH
    "CHEBI:58349": "C00006",   # NADP(3-)
    "CHEBI:18009": "C00006",   # NADP+
    "CHEBI:15379": "C00007",   # O2
    "CHEBI:456216": "C00008",  # ADP(3-)
    "CHEBI:16761": "C00008",   # ADP
    "CHEBI:43474": "C00009",   # hydrogenphosphate / Pi
    "CHEBI:18367": "C00009",   # phosphate
    "CHEBI:57287": "C00010",   # CoA(4-)
    "CHEBI:15346": "C00010",   # CoA
    "CHEBI:16526": "C00011",   # CO2
    "CHEBI:33019": "C00013",   # diphosphate(3-) / PPi
    "CHEBI:29888": "C00013",   # diphosphate
    "CHEBI:28938": "C00014",   # NH4+
    "CHEBI:16134": "C00014",   # NH3
    "CHEBI:58223": "C00015",   # UDP(3-)
    "CHEBI:57692": "C00016",   # FAD(3-)
    "CHEBI:58210": "C00061",   # FMN(3-)
    "CHEBI:57856": "C01847",   # FMNH2(2-)
    "CHEBI:57618": "C01352",   # FADH2(2-)
    "CHEBI:59789": "C00019",   # S-adenosyl-L-methionine
    "CHEBI:57844": "C00021",   # S-adenosyl-L-homocysteine
    "CHEBI:456215": "C00020",  # AMP(2-)
    "CHEBI:15361": "C00022",   # pyruvate
    "CHEBI:57288": "C00024",   # acetyl-CoA(4-)
    "CHEBI:29985": "C00025",   # L-glutamate(1-)
    "CHEBI:16810": "C00026",   # 2-oxoglutarate(2-)
    "CHEBI:16240": "C00027",   # H2O2
    "CHEBI:57600": "C00029",   # UDP-alpha-D-glucose(2-)
    "CHEBI:58189": "C00035",   # GDP(3-)
    "CHEBI:37565": "C00044",   # GTP(4-)
    "CHEBI:60377": "C00055",   # CMP(2-)
    "CHEBI:37563": "C00063",   # CTP(4-)
    "CHEBI:58053": "C00112",   # CDP(3-)
    "CHEBI:46398": "C00075",   # UTP(4-)
    "CHEBI:57865": "C00105",   # UMP(2-)
    "CHEBI:15378": "C00080",   # H+
    "CHEBI:17544": "C00288",   # HCO3-
    "CHEBI:58702": "C00074",   # PEP
    "CHEBI:58289": "C00631",   # 2-phospho-D-glycerate
    "CHEBI:58272": "C00197",   # 3-phospho-D-glycerate
    "CHEBI:57604": "C00236",   # 3-phospho-D-glyceroyl phosphate
    "CHEBI:58017": "C00119",   # PRPP
    "CHEBI:58759": "C00345",   # 6-phospho-D-gluconate
    "CHEBI:58121": "C00199",   # D-ribulose 5-phosphate
    "CHEBI:58273": "C00117",   # D-ribose 5-phosphate
    "CHEBI:57737": "C00083",   # malonyl-CoA(5-)
    "CHEBI:57384": "C00100",   # propanoyl-CoA(4-)
    "CHEBI:57292": "C00091",   # succinyl-CoA(5-)
    "CHEBI:58115": "C00144",   # GMP(2-)
    "CHEBI:246422": "C00365",  # dUMP(2-)
    "CHEBI:61555": "C00460",   # dUTP(4-)
    "CHEBI:57464": "C00655",   # XMP
    "CHEBI:58052": "C00130",   # IMP
    "CHEBI:58228": "C00169",   # carbamoyl phosphate
    "CHEBI:597326": "C00018",  # pyridoxal 5'-phosphate
    "CHEBI:57586": "C00120",   # biotin
    "CHEBI:57498": "C00498",   # ADP-glucose
    "CHEBI:57705": "C00043",   # UDP-GlcNAc
    "CHEBI:58225": "C00052",   # UDP-D-galactose
    "CHEBI:57905": "C00364",   # dTMP
    "CHEBI:58369": "C00363",   # dTDP
    "CHEBI:37568": "C00459",   # dTTP
    "CHEBI:58556": "C17556",   # undecaprenyl phosphate
    "CHEBI:57723": "C04574",   # undecaprenyl diphosphate
    "CHEBI:29988": "C00049",   # L-aspartate
    "CHEBI:32551": "C00047",   # L-lysine
    "CHEBI:32682": "C00062",   # L-arginine
    "CHEBI:58359": "C00064",   # L-glutamine
    "CHEBI:58048": "C00152",   # L-asparagine
    "CHEBI:57926": "C00073",   # L-methionine
    "CHEBI:57972": "C00041",   # L-alanine
    "CHEBI:57305": "C00037",   # glycine
    "CHEBI:33384": "C00065",   # L-serine
    "CHEBI:35235": "C00097",   # L-cysteine
    "CHEBI:58045": "C00407",   # L-isoleucine
    "CHEBI:57427": "C00123",   # L-leucine
    "CHEBI:57762": "C00183",   # L-valine
    "CHEBI:57912": "C00188",   # L-threonine
    "CHEBI:60039": "C00148",   # L-proline
    "CHEBI:57595": "C00135",   # L-histidine
    "CHEBI:58095": "C00079",   # L-phenylalanine
    "CHEBI:58315": "C00082",   # L-tyrosine
    "CHEBI:57842": "C00078",   # L-tryptophan
}

COFACTOR_LABELS_SHORT: Dict[str, str] = {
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
    "C00019": "SAM",
    "C00020": "AMP",
    "C00021": "SAH",
    "C00022": "Pyruvate",
    "C00024": "Acetyl-CoA",
    "C00027": "H2O2",
    "C00035": "GDP",
    "C00044": "GTP",
    "C00055": "CMP",
    "C00061": "FMN",
    "C00063": "CTP",
    "C00074": "PEP",
    "C00075": "UTP",
    "C00080": "H+",
    "C00105": "UMP",
    "C00112": "CDP",
    "C00144": "GMP",
    "C00288": "HCO3-",
    "C00363": "dTDP",
    "C00364": "dTMP",
    "C00365": "dUMP",
    "C00459": "dTTP",
    "C00460": "dUTP",
    "C01352": "FADH2",
    "C01847": "FMNH2",
}


def norm_cpd_name(name: str) -> str:
    s = name.strip().lower()
    s = re.sub(r"\((?:in|out|side\s*[12])\)$", "", s).strip()
    s = re.sub(r"\(\d*[+-]\)$", "", s).strip()
    s = re.sub(r"\s+zwitterion$", "", s).strip()
    s = re.sub(r"^an?\s+", "", s).strip()
    return s


def load_compound_dictionaries() -> Tuple[Dict[str, str], Dict[str, str], Dict[str, str]]:
    """Return (cpd_primary_name, chebi_to_cpd, norm_name_to_cpd)."""
    cpd_primary_name: Dict[str, str] = {}
    norm_name_to_cpd: Dict[str, str] = {}

    for cpd_raw, names_raw in parse_tsv_pairs(RAW_KEGG / "list_compound.tsv"):
        cid = strip_kegg_prefix(cpd_raw)
        synonyms = [x.strip() for x in names_raw.split(";") if x.strip()]
        if synonyms:
            cpd_primary_name[cid] = synonyms[0]
        for syn in synonyms:
            nn = norm_cpd_name(syn)
            if nn and nn not in norm_name_to_cpd:
                norm_name_to_cpd[nn] = cid

    # Overlay project compounds_meta.json names where available
    meta_path = DATA_DIR / "raw" / "compounds_meta.json"
    if meta_path.exists():
        cmeta = json.loads(meta_path.read_text(encoding="utf-8"))
        for cid, info in cmeta.items():
            if isinstance(info, dict) and info.get("name"):
                cpd_primary_name.setdefault(cid, info["name"])
                nn = norm_cpd_name(info["name"])
                if nn and nn not in norm_name_to_cpd:
                    norm_name_to_cpd[nn] = cid

    chebi_to_cpd: Dict[str, str] = dict(MANUAL_CHEBI_TO_KEGG)
    conv_path = RHEA_CACHE / "kegg_conv_chebi_compound.tsv"
    if conv_path.exists():
        for cpd_raw, ch_raw in parse_tsv_pairs(conv_path):
            cid = strip_kegg_prefix(cpd_raw)
            chid = "CHEBI:" + strip_kegg_prefix(ch_raw)
            chebi_to_cpd.setdefault(chid, cid)

    return cpd_primary_name, chebi_to_cpd, norm_name_to_cpd


# ---------------------------------------------------------------------------
# Task 1 & 4: UniProt UP000001452 + Rhea SPARQL/TSV Cross-References
# ---------------------------------------------------------------------------

def load_rhea_caches(
    chebi_to_cpd: Dict[str, str],
    norm_name_to_cpd: Dict[str, str],
) -> Tuple[
    Dict[str, Dict[str, str]],
    Dict[str, str],
    Dict[str, Dict[str, List[str]]],
    Dict[str, Dict[str, Any]],
    Dict[str, Dict[str, List[Dict[str, Any]]]],
    Dict[str, str],
]:
    """Load Rhea direction quartets, xrefs (KEGG, MetaCyc, EcoCyc, EC, GO, Reactome),
    batch TSV equations/ChEBIs, and exact SPARQL LHS/RHS participants.
    """
    # 1. Batch TSVs from www.rhea-db.org
    tsv_info: Dict[str, Dict[str, Any]] = {}
    for p in sorted(glob.glob(str(RHEA_CACHE / "rhea_batch_*.tsv"))):
        lines = Path(p).read_text(encoding="utf-8").splitlines()
        for line in lines[1:]:
            if not line.strip():
                continue
            cols = line.split("\t")
            rid = cols[0].strip()
            eq = cols[1].strip() if len(cols) > 1 else ""
            ch_ids = [x.strip() for x in (cols[2] if len(cols) > 2 else "").split(";") if x.strip()]
            ch_names = [x.strip() for x in (cols[3] if len(cols) > 3 else "").split(";") if x.strip()]
            ecs = [x.replace("EC:", "").strip() for x in (cols[4] if len(cols) > 4 else "").split(";") if x.strip()]
            tsv_info[rid] = {
                "equation": eq,
                "chebi_ids": ch_ids,
                "chebi_names": ch_names,
                "ec": ecs,
            }

    # 2. SPARQL direction quartets & xrefs
    quartets: Dict[str, Dict[str, str]] = {}  # master -> {un, lr, rl, bi}
    any_to_master: Dict[str, str] = {}
    master_xrefs: Dict[str, Dict[str, Set[str]]] = defaultdict(lambda: defaultdict(set))

    sparql_path = RHEA_CACHE / "rhea_sparql_xrefs.json"
    if sparql_path.exists():
        sp = json.loads(sparql_path.read_text(encoding="utf-8"))
        for b in sp.get("direction_bindings", []):
            m = "RHEA:" + b["master"]["value"].rsplit("/", 1)[-1]
            lr = "RHEA:" + b["lr"]["value"].rsplit("/", 1)[-1]
            rl = "RHEA:" + b["rl"]["value"].rsplit("/", 1)[-1]
            bi = "RHEA:" + b["bi"]["value"].rsplit("/", 1)[-1]
            # Ensure lr is the smaller numeric ID of the directional pair (standard Rhea convention: UN+1=LR, UN+2=RL, UN+3=BI)
            if int(lr.split(":")[1]) > int(rl.split(":")[1]):
                lr, rl = rl, lr
            quartets[m] = {"un": m, "lr": lr, "rl": rl, "bi": bi}
            for x in (m, lr, rl, bi):
                any_to_master[x] = m
            q_id = "RHEA:" + b["queried"]["value"].rsplit("/", 1)[-1]
            any_to_master[q_id] = m

        for b in sp.get("xref_bindings", []):
            rxn_id = "RHEA:" + b["rxn"]["value"].rsplit("/", 1)[-1]
            m = any_to_master.get(rxn_id, rxn_id)
            obj = b["o"]["value"]
            if "kegg.reaction/" in obj:
                master_xrefs[m]["kegg"].add(obj.rsplit("/", 1)[-1])
            elif "biocyc/" in obj:
                tail = obj.rsplit("/", 1)[-1]
                if tail.startswith("METACYC:"):
                    master_xrefs[m]["metacyc"].add(tail.split(":", 1)[1])
                elif tail.startswith("ECOCYC:"):
                    ecocyc_id = tail.split(":", 1)[1]
                    master_xrefs[m]["ecocyc"].add(ecocyc_id)
                else:
                    master_xrefs[m]["biocyc_other"].add(tail)
            elif "uniprot.org/enzyme/" in obj:
                master_xrefs[m]["ec"].add(obj.rsplit("/", 1)[-1])
            elif "reactome/" in obj:
                master_xrefs[m]["reactome"].add(obj.rsplit("/", 1)[-1])
            elif "obo/GO_" in obj:
                master_xrefs[m]["go"].add(obj.rsplit("/", 1)[-1].replace("_", ":"))
            elif "macie/" in obj:
                master_xrefs[m]["macie"].add(obj.rsplit("/", 1)[-1])

    # Merge TSV ECs into master_xrefs
    for rid, info in tsv_info.items():
        m = any_to_master.get(rid, rid)
        for ec in info["ec"]:
            master_xrefs[m]["ec"].add(ec)

    # Export standard Rhea TSV files inside rhea_cache for downstream compatibility
    write_rhea_tsv_tables(quartets, master_xrefs)

    # 3. Exact LHS/RHS participants + ChEBI conjugate/SMILES mapping
    master_sides: Dict[str, Dict[str, List[Dict[str, Any]]]] = defaultdict(lambda: {"L": [], "R": []})
    chebi_smiles: Dict[str, str] = {}
    part_path = RHEA_CACHE / "rhea_sparql_participants.json"
    if part_path.exists():
        rows = json.loads(part_path.read_text(encoding="utf-8"))
        # Group conjugate ChEBIs and SMILES first
        conj_map: Dict[str, Set[str]] = defaultdict(set)
        seen_side_items: Set[Tuple[str, str, str, str]] = set()
        for r in rows:
            ch_uri = r.get("chebi", {}).get("value", "")
            chid = ("CHEBI:" + ch_uri.rsplit("_", 1)[-1]) if "CHEBI_" in ch_uri else r.get("cpdAcc", {}).get("value", "")
            if chid.startswith("CHEBI:") and "smiles" in r:
                chebi_smiles[chid] = r["smiles"]["value"]
            if chid.startswith("CHEBI:") and "conjChebi" in r:
                c_uri = r["conjChebi"]["value"]
                if "CHEBI_" in c_uri:
                    conj_map[chid].add("CHEBI:" + c_uri.rsplit("_", 1)[-1])

        # Resolve ChEBI -> KEGG Cxxxxx via conjugate acid/base when direct is absent
        for chid, conjs in conj_map.items():
            if chid not in chebi_to_cpd:
                for c in sorted(conjs):
                    if c in chebi_to_cpd:
                        chebi_to_cpd[chid] = chebi_to_cpd[c]
                        break

        for r in rows:
            m = "RHEA:" + r["master"]["value"].rsplit("/", 1)[-1]
            side_uri = r["side"]["value"]
            side_key = "L" if side_uri.endswith("_L") else "R"
            cpd_name = r.get("cpdName", {}).get("value", "")
            cpd_acc = r.get("cpdAcc", {}).get("value", "")
            ch_uri = r.get("chebi", {}).get("value", "")
            chid = ("CHEBI:" + ch_uri.rsplit("_", 1)[-1]) if "CHEBI_" in ch_uri else (cpd_acc if cpd_acc.startswith("CHEBI:") else "")
            dedup_key = (m, side_key, cpd_acc or chid, cpd_name)
            if dedup_key in seen_side_items:
                continue
            seen_side_items.add(dedup_key)

            coef_raw = r.get("coef", {}).get("value")
            try:
                stoich: Any = int(coef_raw) if coef_raw and coef_raw.isdigit() else (float(coef_raw) if coef_raw else 1)
            except ValueError:
                stoich = 1

            kegg_cpd = chebi_to_cpd.get(chid)
            if not kegg_cpd and cpd_name:
                kegg_cpd = norm_name_to_cpd.get(norm_cpd_name(cpd_name))
                if kegg_cpd and chid.startswith("CHEBI:"):
                    chebi_to_cpd[chid] = kegg_cpd

            master_sides[m][side_key].append(
                {
                    "chebi": chid or None,
                    "rhea_accession": cpd_acc or None,
                    "kegg_cpd": kegg_cpd,
                    "name": cpd_name or chid or cpd_acc,
                    "stoich": stoich,
                    "smiles": chebi_smiles.get(chid),
                }
            )

    clean_xrefs: Dict[str, Dict[str, List[str]]] = {
        m: {k: sorted(v) for k, v in d.items()} for m, d in master_xrefs.items()
    }
    return quartets, any_to_master, clean_xrefs, tsv_info, master_sides, chebi_smiles


def write_rhea_tsv_tables(
    quartets: Dict[str, Dict[str, str]],
    master_xrefs: Dict[str, Dict[str, Set[str]]],
) -> None:
    RHEA_CACHE.mkdir(parents=True, exist_ok=True)
    # 1. rhea-directions.tsv
    dir_lines = ["RHEA_ID_MASTER\tRHEA_ID_LR\tRHEA_ID_RL\tRHEA_ID_BI"]
    for m in sorted(quartets.keys(), key=lambda x: int(x.split(":")[1])):
        q = quartets[m]
        dir_lines.append(f"{q['un']}\t{q['lr']}\t{q['rl']}\t{q['bi']}")
    (RHEA_CACHE / "rhea-directions.tsv").write_text("\n".join(dir_lines) + "\n", encoding="utf-8")

    # 2. rhea2kegg_reaction.tsv
    kegg_lines = ["RHEA_ID\tMASTER_ID\tID"]
    for m in sorted(master_xrefs.keys(), key=lambda x: int(x.split(":")[1])):
        for kid in sorted(master_xrefs[m].get("kegg", set())):
            kegg_lines.append(f"{m}\t{m}\t{kid}")
    (RHEA_CACHE / "rhea2kegg_reaction.tsv").write_text("\n".join(kegg_lines) + "\n", encoding="utf-8")

    # 3. rhea2metacyc.tsv (includes METACYC primary + ECOCYC fallback frame IDs, which share MetaCyc IDs)
    mc_lines = ["RHEA_ID\tMASTER_ID\tID\tNAMESPACE"]
    for m in sorted(master_xrefs.keys(), key=lambda x: int(x.split(":")[1])):
        seen_mc: Set[str] = set()
        for mid in sorted(master_xrefs[m].get("metacyc", set())):
            mc_lines.append(f"{m}\t{m}\t{mid}\tMETACYC")
            seen_mc.add(mid)
        for eid in sorted(master_xrefs[m].get("ecocyc", set())):
            if eid not in seen_mc:
                mc_lines.append(f"{m}\t{m}\t{eid}\tECOCYC")
    (RHEA_CACHE / "rhea2metacyc.tsv").write_text("\n".join(mc_lines) + "\n", encoding="utf-8")

    # 4. rhea2ec.tsv
    ec_lines = ["RHEA_ID\tMASTER_ID\tID"]
    for m in sorted(master_xrefs.keys(), key=lambda x: int(x.split(":")[1])):
        for ec in sorted(master_xrefs[m].get("ec", set())):
            ec_lines.append(f"{m}\t{m}\t{ec}")
    (RHEA_CACHE / "rhea2ec.tsv").write_text("\n".join(ec_lines) + "\n", encoding="utf-8")


def split_rhea_main_and_cofactors(
    lhs: List[Dict[str, Any]],
    rhs: List[Dict[str, Any]],
    cpd_primary_name: Dict[str, str],
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]], List[Dict[str, Any]], List[Dict[str, Any]]]:
    """Separate main_substrates / main_products from cofactors_in / cofactors_out for a Rhea reaction."""
    lhs_kegg = {x["kegg_cpd"] for x in lhs if x.get("kegg_cpd")}
    rhs_kegg = {x["kegg_cpd"] for x in rhs if x.get("kegg_cpd")}

    cof_in_kegg: Set[str] = set()
    cof_out_kegg: Set[str] = set()

    for left_set, right_set in COFACTOR_PAIRS:
        if (lhs_kegg & left_set) and (rhs_kegg & right_set):
            cof_in_kegg.update(lhs_kegg & left_set)
            cof_out_kegg.update(rhs_kegg & right_set)
        if (lhs_kegg & right_set) and (rhs_kegg & left_set):
            cof_in_kegg.update(lhs_kegg & right_set)
            cof_out_kegg.update(rhs_kegg & left_set)

    for cid in lhs_kegg:
        if cid in SMALL_INORGANIC_COFACTORS or cid in COFACTOR_IDS_CORE:
            cof_in_kegg.add(cid)
    for cid in rhs_kegg:
        if cid in SMALL_INORGANIC_COFACTORS or cid in COFACTOR_IDS_CORE:
            cof_out_kegg.add(cid)

    # Safety guard: ensure at least 1 main substrate and 1 main product remain
    if lhs and all(x.get("kegg_cpd") in cof_in_kegg and x.get("kegg_cpd") is not None for x in lhs):
        # Keep the largest/non-inorganic species as main
        for x in lhs:
            if x.get("kegg_cpd") not in SMALL_INORGANIC_COFACTORS:
                cof_in_kegg.discard(x["kegg_cpd"])
                break
        else:
            cof_in_kegg.discard(lhs[0]["kegg_cpd"])

    if rhs and all(x.get("kegg_cpd") in cof_out_kegg and x.get("kegg_cpd") is not None for x in rhs):
        for x in rhs:
            if x.get("kegg_cpd") not in SMALL_INORGANIC_COFACTORS:
                cof_out_kegg.discard(x["kegg_cpd"])
                break
        else:
            cof_out_kegg.discard(rhs[0]["kegg_cpd"])

    main_subs: List[Dict[str, Any]] = []
    main_prods: List[Dict[str, Any]] = []
    cofs_in: List[Dict[str, Any]] = []
    cofs_out: List[Dict[str, Any]] = []

    for item in lhs:
        kcid = item.get("kegg_cpd")
        cid = kcid or item.get("chebi") or item.get("rhea_accession") or item["name"]
        disp = cpd_primary_name.get(kcid, item["name"]) if kcid else item["name"]
        if kcid and kcid in cof_in_kegg:
            cofs_in.append({"id": kcid, "label": COFACTOR_LABELS_SHORT.get(kcid, disp), "stoich": item["stoich"]})
        else:
            main_subs.append({"id": cid, "name": disp, "stoich": item["stoich"], "chebi": item.get("chebi")})

    for item in rhs:
        kcid = item.get("kegg_cpd")
        cid = kcid or item.get("chebi") or item.get("rhea_accession") or item["name"]
        disp = cpd_primary_name.get(kcid, item["name"]) if kcid else item["name"]
        if kcid and kcid in cof_out_kegg:
            cofs_out.append({"id": kcid, "label": COFACTOR_LABELS_SHORT.get(kcid, disp), "stoich": item["stoich"]})
        else:
            main_prods.append({"id": cid, "name": disp, "stoich": item["stoich"], "chebi": item.get("chebi")})

    return main_subs, main_prods, cofs_in, cofs_out


def harvest_uniprot_and_rhea(
    d39_genes: Dict[str, Any],
    existing_rxns: Dict[str, Any],
    cpd_primary_name: Dict[str, str],
    chebi_to_cpd: Dict[str, str],
    norm_name_to_cpd: Dict[str, str],
) -> Tuple[Dict[str, Any], Dict[str, Any], Dict[str, Any], Set[str], Dict[str, Set[str]]]:
    """Parse all 1,910 D39 UniProtKB entries, map 100% to spd_XXXX, and extract all Rhea & non-Rhea catalytic activities."""
    # Build multi-source UniProt -> spd_XXXX lookup
    u2s: Dict[str, Set[str]] = defaultdict(set)
    if REF_SPD_UNIPROT.exists():
        ref_map = json.loads(REF_SPD_UNIPROT.read_text(encoding="utf-8"))
        for spd_upper, accs in ref_map.items():
            for a in accs:
                u2s[a].add(spd_upper.lower())

    for spd, g in d39_genes.items():
        if g.get("uniprot"):
            u2s[g["uniprot"]].add(spd)

    for spd_raw, up_raw in parse_tsv_pairs(RAW_KEGG / "conv_uniprot_spd.tsv"):
        u2s[strip_kegg_prefix(up_raw)].add(strip_kegg_prefix(spd_raw).lower())

    quartets, any_to_master, master_xrefs, tsv_info, master_sides, _chebi_smiles = load_rhea_caches(
        chebi_to_cpd, norm_name_to_cpd
    )

    entries: List[Dict[str, Any]] = []
    for p in sorted(RAW_UNIPROT.glob("up000001452_page_*.json")):
        entries.extend(json.loads(p.read_text(encoding="utf-8")).get("results", []))

    protein_locus_map: Dict[str, Any] = {}
    rhea_reactions: Dict[str, Dict[str, Any]] = {}
    non_rhea_reactions: Dict[str, Dict[str, Any]] = {}
    uniprot_full_ecs: Dict[str, Set[str]] = defaultdict(set)  # EC -> set(spd_XXXX)
    all_biocyc_proteins: Set[str] = set()

    total_cat_comments = 0
    rhea_cat_comments = 0
    non_rhea_cat_comments = 0

    for entry in entries:
        acc = entry["primaryAccession"]
        sec_accs = entry.get("secondaryAccessions", [])
        spds: Set[str] = set()

        gene_symbol = None
        for g in entry.get("genes", []):
            if not gene_symbol and g.get("geneName", {}).get("value"):
                gene_symbol = g["geneName"]["value"]
            for oln in g.get("orderedLocusNames", []):
                v = oln.get("value", "").lower()
                if v.startswith("spd_"):
                    spds.add(v)
            for orf in g.get("orfNames", []):
                v = orf.get("value", "").lower()
                if v.startswith("spd_"):
                    spds.add(v)

        biocyc_ids: List[str] = []
        tcdb_ids: List[str] = []
        reactome_ids: List[str] = []
        go_mf_ids: List[str] = []
        cazy_ids: List[str] = []

        for xr in entry.get("uniProtKBCrossReferences", []):
            db = xr.get("database", "")
            xid = xr.get("id", "")
            if db == "KEGG" and xid.lower().startswith("spd:"):
                spds.add(xid.split(":", 1)[1].lower())
            elif db == "BioCyc" and xid:
                biocyc_ids.append(xid)
                all_biocyc_proteins.add(xid)
            elif db == "TCDB" and xid:
                tcdb_ids.append(xid)
            elif db == "Reactome" and xid:
                reactome_ids.append(xid)
            elif db == "CAZy" and xid:
                cazy_ids.append(xid)
            elif db == "GO" and xid:
                props = {pr.get("key"): pr.get("value", "") for pr in xr.get("properties", [])}
                if props.get("GoTerm", "").startswith("F:"):
                    go_mf_ids.append(xid)

        for a in [acc] + sec_accs:
            spds.update(u2s.get(a, set()))

        valid_spds = sorted(s for s in spds if s in d39_genes)

        # Collect protein-level ECs
        prot_ecs: List[str] = []
        pdesc = entry.get("proteinDescription", {})
        product_name = ""
        for blk in [pdesc.get("recommendedName")] + pdesc.get("alternativeNames", []) + pdesc.get("submissionNames", []):
            if not blk:
                continue
            if not product_name and blk.get("fullName", {}).get("value"):
                product_name = blk["fullName"]["value"]
            for ec_obj in blk.get("ecNumbers", []):
                ev = ec_obj.get("value")
                if ev and ev not in prot_ecs:
                    prot_ecs.append(ev)
        for comp in pdesc.get("includes", []) + pdesc.get("contains", []):
            rec = comp.get("recommendedName", {})
            for ec_obj in rec.get("ecNumbers", []):
                ev = ec_obj.get("value")
                if ev and ev not in prot_ecs:
                    prot_ecs.append(ev)

        entry_rhea_ids: List[str] = []
        for c in entry.get("comments", []):
            if c.get("commentType") != "CATALYTIC ACTIVITY":
                continue
            total_cat_comments += 1
            rxn = c.get("reaction", {})
            rxn_name = (rxn.get("name") or "").strip()
            ec_num = (rxn.get("ecNumber") or "").strip()
            if ec_num and ec_num not in prot_ecs:
                prot_ecs.append(ec_num)

            xref_list = rxn.get("reactionCrossReferences") or rxn.get("dbReferences") or []
            rhea_hits: List[str] = []
            rhea_comp_hits: List[str] = []
            chebi_hits: List[str] = []
            for xr in xref_list:
                db = xr.get("database", "")
                xid = xr.get("id", "")
                if db == "Rhea":
                    if xid.startswith("RHEA:"):
                        rhea_hits.append(xid)
                    elif xid.startswith("RHEA-COMP:"):
                        rhea_comp_hits.append(xid)
                elif db == "ChEBI" and xid.startswith("CHEBI:"):
                    chebi_hits.append(xid)

            # Parse physiologicalReactions directionality
            phys_dirs: List[Dict[str, Any]] = []
            for pr in c.get("physiologicalReactions", []):
                dtype = pr.get("directionType", "")
                pr_rheas = [
                    xr.get("id", "")
                    for xr in (pr.get("reactionCrossReferences") or pr.get("dbReferences") or [])
                    if xr.get("database") == "Rhea" and xr.get("id", "").startswith("RHEA:")
                ]
                pr_evs = [
                    {"code": ev.get("evidenceCode"), "source": ev.get("source"), "id": ev.get("id")}
                    for ev in pr.get("evidences", [])
                ]
                phys_dirs.append({"direction": dtype, "rhea_ids": pr_rheas, "evidences": pr_evs})

            evidences = [
                {"code": ev.get("evidenceCode"), "source": ev.get("source"), "id": ev.get("id")}
                for ev in rxn.get("evidences", [])
            ]

            if rhea_hits:
                rhea_cat_comments += 1
                for raw_rid in rhea_hits:
                    master_rid = any_to_master.get(raw_rid, raw_rid)
                    if master_rid not in entry_rhea_ids:
                        entry_rhea_ids.append(master_rid)

                    if master_rid not in rhea_reactions:
                        q = quartets.get(master_rid, {"un": master_rid, "lr": None, "rl": None, "bi": None})
                        xr_bundle = master_xrefs.get(master_rid, {})
                        tsv_row = tsv_info.get(master_rid, {})
                        eq_text = tsv_row.get("equation") or rxn_name
                        sides = master_sides.get(master_rid, {"L": [], "R": []})
                        lhs_parts = sides["L"]
                        rhs_parts = sides["R"]

                        # Determine physiological direction & reversibility
                        dir_types = {pd["direction"] for pd in phys_dirs if pd.get("direction")}
                        if "left-to-right" in dir_types and "right-to-left" not in dir_types:
                            phys_dir = "left-to-right"
                            reversible = False
                        elif "right-to-left" in dir_types and "left-to-right" not in dir_types:
                            phys_dir = "right-to-left"
                            reversible = False
                            lhs_parts, rhs_parts = rhs_parts, lhs_parts
                        else:
                            phys_dir = "bidirectional" if "bidirectional" in dir_types else "undirected"
                            reversible = True

                        main_subs, main_prods, cofs_in, cofs_out = split_rhea_main_and_cofactors(
                            lhs_parts, rhs_parts, cpd_primary_name
                        )

                        kegg_rns = xr_bundle.get("kegg", [])
                        metacyc_rns = sorted(set(xr_bundle.get("metacyc", [])) | set(xr_bundle.get("ecocyc", [])))
                        all_ecs = sorted(set(xr_bundle.get("ec", [])) | ({ec_num} if ec_num else set()))

                        is_transport = (
                            any(ec.startswith("7.") for ec in all_ecs)
                            or "(in)" in eq_text
                            or "(out)" in eq_text
                            or "[side 1]" in eq_text.lower()
                            or "[side 2]" in eq_text.lower()
                        )

                        rhea_reactions[master_rid] = {
                            "id": master_rid,
                            "name": product_name or eq_text,
                            "ec": all_ecs,
                            "genes": list(valid_spds),
                            "uniprot_accessions": [acc],
                            "reversible": reversible,
                            "physiological_direction": phys_dir,
                            "physiological_reactions": list(phys_dirs),
                            "is_transport": is_transport,
                            "main_substrates": main_subs,
                            "main_products": main_prods,
                            "cofactors_in": cofs_in,
                            "cofactors_out": cofs_out,
                            "chebi_substrates": lhs_parts,
                            "chebi_products": rhs_parts,
                            "uniprot_chebi_participants": sorted(set(chebi_hits)),
                            "rhea_comp_participants": sorted(set(rhea_comp_hits)),
                            "equation_text": eq_text,
                            "uniprot_reaction_name": rxn_name,
                            "xrefs": {
                                "rhea": master_rid,
                                "rhea_lr": q.get("lr"),
                                "rhea_rl": q.get("rl"),
                                "rhea_bi": q.get("bi"),
                                "kegg": kegg_rns,
                                "metacyc": metacyc_rns,
                                "metacyc_direct": xr_bundle.get("metacyc", []),
                                "ecocyc": xr_bundle.get("ecocyc", []),
                                "reactome": xr_bundle.get("reactome", []),
                                "go": xr_bundle.get("go", []),
                                "macie": xr_bundle.get("macie", []),
                                "biocyc_proteins": list(biocyc_ids),
                            },
                            "in_baseline_d39_reactions": any(r in existing_rxns for r in kegg_rns),
                            "baseline_kegg_matches": [r for r in kegg_rns if r in existing_rxns],
                            "evidences": list(evidences),
                            "source": "UniProt/Rhea",
                        }
                    else:
                        rec = rhea_reactions[master_rid]
                        for s in valid_spds:
                            if s not in rec["genes"]:
                                rec["genes"].append(s)
                        rec["genes"].sort()
                        if acc not in rec["uniprot_accessions"]:
                            rec["uniprot_accessions"].append(acc)
                        if ec_num and ec_num not in rec["ec"]:
                            rec["ec"].append(ec_num)
                            rec["ec"].sort()
                        for bp in biocyc_ids:
                            if bp not in rec["xrefs"]["biocyc_proteins"]:
                                rec["xrefs"]["biocyc_proteins"].append(bp)
                        for pd in phys_dirs:
                            if pd not in rec["physiological_reactions"]:
                                rec["physiological_reactions"].append(pd)
                        for ev in evidences:
                            if ev not in rec["evidences"]:
                                rec["evidences"].append(ev)
            else:
                non_rhea_cat_comments += 1
                key_hash = hashlib.sha1(f"{ec_num}|{rxn_name}".encode("utf-8")).hexdigest()[:8].upper()
                nr_id = f"UNIPROT_CAT_{key_hash}"
                if nr_id not in non_rhea_reactions:
                    non_rhea_reactions[nr_id] = {
                        "id": nr_id,
                        "name": product_name or rxn_name,
                        "ec": [ec_num] if ec_num else [],
                        "genes": list(valid_spds),
                        "uniprot_accessions": [acc],
                        "is_transport": ec_num.startswith("7.") or "side 1" in rxn_name.lower() or "translocat" in rxn_name.lower(),
                        "equation_text": rxn_name,
                        "chebi_participants": sorted(set(chebi_hits)),
                        "biocyc_proteins": list(biocyc_ids),
                        "evidences": list(evidences),
                        "source": "UniProt_CatalyticActivity",
                    }
                else:
                    nrec = non_rhea_reactions[nr_id]
                    for s in valid_spds:
                        if s not in nrec["genes"]:
                            nrec["genes"].append(s)
                    nrec["genes"].sort()
                    if acc not in nrec["uniprot_accessions"]:
                        nrec["uniprot_accessions"].append(acc)

        for ec_val in prot_ecs:
            if "-" not in ec_val:
                for s in valid_spds:
                    uniprot_full_ecs[ec_val].add(s)

        protein_locus_map[acc] = {
            "uniprot": acc,
            "loci": valid_spds,
            "gene": gene_symbol or (d39_genes[valid_spds[0]].get("gene") if valid_spds else None),
            "product": product_name or (d39_genes[valid_spds[0]].get("product") if valid_spds else ""),
            "ec": prot_ecs,
            "rhea_ids": entry_rhea_ids,
            "biocyc_protein": biocyc_ids,
            "tcdb": tcdb_ids,
            "reactome": reactome_ids,
            "cazy": cazy_ids,
            "go_molecular_function": go_mf_ids,
        }

    stats = {
        "total_cat_comments": total_cat_comments,
        "rhea_cat_comments": rhea_cat_comments,
        "non_rhea_cat_comments": non_rhea_cat_comments,
        "all_biocyc_proteins_count": len(all_biocyc_proteins),
    }
    return protein_locus_map, rhea_reactions, non_rhea_reactions, all_biocyc_proteins, uniprot_full_ecs


# ---------------------------------------------------------------------------
# Task 2: Rescue KEGG D39 EC-Linked Reactions Missing from d39_reactions.json
# ---------------------------------------------------------------------------

def rescue_ec_linked_kegg_reactions(
    d39_genes: Dict[str, Any],
    existing_rxns: Dict[str, Any],
    rhea_reactions: Dict[str, Dict[str, Any]],
    uniprot_full_ecs: Dict[str, Set[str]],
    cpd_primary_name: Dict[str, str],
) -> Dict[str, Dict[str, Any]]:
    """Join link_ec_spd.tsv (and UniProt full 4-digit ECs) with link_rn_ec.tsv to rescue all D39 EC-linked KEGG reactions."""
    kegg_ec_to_spd: Dict[str, Set[str]] = defaultdict(set)
    for spd_raw, ec_raw in parse_tsv_pairs(RAW_KEGG / "link_ec_spd.tsv"):
        spd = strip_kegg_prefix(spd_raw).lower()
        ec = strip_kegg_prefix(ec_raw)
        if spd in d39_genes and "-" not in ec:
            kegg_ec_to_spd[ec].add(spd)

    ec_to_rn: Dict[str, Set[str]] = defaultdict(set)
    for ec_raw, rn_raw in parse_tsv_pairs(RAW_KEGG / "link_rn_ec.tsv"):
        ec = strip_kegg_prefix(ec_raw)
        rn = strip_kegg_prefix(rn_raw)
        if re.match(r"^R\d{5}$", rn):
            ec_to_rn[ec].add(rn)

    # Reverse index: KEGG Rxxxxx -> D39 Rhea master IDs
    kegg_to_rhea: Dict[str, List[str]] = defaultdict(list)
    for m_rid, rinfo in rhea_reactions.items():
        for krn in rinfo["xrefs"].get("kegg", []):
            kegg_to_rhea[krn].append(m_rid)

    # D39 spd pathways set
    d39_pw_nums = {strip_kegg_prefix(pw).replace("spd", "") for pw, _ in parse_tsv_pairs(RAW_KEGG / "list_pathway_spd.tsv")}

    # Load all cached KEGG reaction flatfiles (including ec_rescue_batch_*.txt)
    flat_entries: Dict[str, Dict[str, List[str]]] = {}
    for txt_path in sorted(RAW_RXN_DIR.glob("*.txt")):
        for entry in parse_kegg_flatfile_entries(txt_path.read_text(encoding="utf-8", errors="replace")):
            e_line = (entry.get("ENTRY") or [""])[0]
            m = re.match(r"^(R\d{5})\b", e_line)
            if m:
                flat_entries[m.group(1)] = entry

    # Fallback names/equations from list_reaction.tsv
    list_rxn_fallback: Dict[str, str] = {}
    for rn_raw, desc in parse_tsv_pairs(RAW_KEGG / "list_reaction.tsv"):
        list_rxn_fallback[strip_kegg_prefix(rn_raw)] = desc

    # Collect missing reactions and their D39 genes/EC provenance
    candidates: Dict[str, Dict[str, Any]] = {}
    for ec, spds in kegg_ec_to_spd.items():
        for rn in ec_to_rn.get(ec, set()):
            if rn in existing_rxns:
                continue
            c = candidates.setdefault(rn, {"ecs": set(), "genes": set(), "sources": set()})
            c["ecs"].add(ec)
            c["genes"].update(spds)
            c["sources"].add("kegg_link_ec_spd")

    for ec, spds in uniprot_full_ecs.items():
        for rn in ec_to_rn.get(ec, set()):
            if rn in existing_rxns:
                continue
            c = candidates.setdefault(rn, {"ecs": set(), "genes": set(), "sources": set()})
            c["ecs"].add(ec)
            c["genes"].update(spds)
            c["sources"].add("uniprot_full_ec")

    rescued: Dict[str, Dict[str, Any]] = {}
    for rn in sorted(candidates.keys()):
        cinfo = candidates[rn]
        entry = flat_entries.get(rn, {})

        # Reaction name & human-readable equation
        names_raw = " ".join(entry.get("NAME", []))
        rxn_names = [x.strip().rstrip(";") for x in names_raw.split(";") if x.strip()]
        eq_human = " ".join(entry.get("DEFINITION", [])).strip()
        eq_kegg = " ".join(entry.get("EQUATION", [])).strip()

        if not rxn_names and rn in list_rxn_fallback:
            parts = [x.strip() for x in list_rxn_fallback[rn].split(";") if x.strip()]
            if len(parts) >= 2:
                rxn_names = parts[:-1]
                eq_human = eq_human or parts[-1]
            elif parts:
                eq_human = eq_human or parts[0]

        primary_name = rxn_names[0] if rxn_names else (eq_human or rn)

        # Parse equation Cxxxxx stoichiometry & cofactor separation
        reversible = "<=>" in eq_kegg or "<=>" in eq_human
        arrow_re = r"\s*<=>\s*|\s*=>\s*|\s*<=\s*|\s*=\s*"
        subs_parsed: List[Tuple[str, float]] = []
        prods_parsed: List[Tuple[str, float]] = []
        if eq_kegg:
            sides = re.split(arrow_re, eq_kegg, maxsplit=1)
            if len(sides) == 2:
                subs_parsed = parse_equation_side(sides[0])
                prods_parsed = parse_equation_side(sides[1])

        rc_ids, rc_pairs = parse_rclass_pairs(entry.get("RCLASS", []))
        main_subs, main_prods, cofs_in, cofs_out = classify_reaction_sides(
            subs_parsed, prods_parsed, rc_pairs, {}, cpd_primary_name
        )

        # Pathways listed on KEGG reaction flatfile that exist in D39 spdXXXXX
        d39_pws: List[str] = []
        all_rn_pws: List[str] = []
        for pline in entry.get("PATHWAY", []):
            for m in re.finditer(r"\brn(\d{5})\b", pline):
                num = m.group(1)
                all_rn_pws.append(f"rn{num}")
                if num in d39_pw_nums and f"spd{num}" not in d39_pws:
                    d39_pws.append(f"spd{num}")

        rhea_matches = sorted(kegg_to_rhea.get(rn, []))
        prov = (
            "kegg_link_ec_spd"
            if "kegg_link_ec_spd" in cinfo["sources"]
            else "uniprot_full_ec"
        )

        # Specificity classification to assist @lit-adjudicator
        max_ec_breadth = max((len(ec_to_rn.get(ec, set())) for ec in cinfo["ecs"]), default=1)
        if rhea_matches:
            specificity = "rhea_uniprot_confirmed"
        elif max_ec_breadth <= 3 or d39_pws:
            specificity = "d39_pathway_or_specific_ec"
        else:
            specificity = "broad_ec_alternate_substrate"

        rescued[rn] = {
            "id": rn,
            "name": primary_name,
            "ec": sorted(cinfo["ecs"]),
            "genes": sorted(cinfo["genes"]),
            "cazy_family": None,
            "cazy_mechanism": None,
            "reversible": reversible,
            "main_substrates": main_subs,
            "main_products": main_prods,
            "cofactors_in": cofs_in,
            "cofactors_out": cofs_out,
            "pathways": d39_pws,
            "kegg_reference_pathways": all_rn_pws,
            "equation_text": eq_human or eq_kegg,
            "equation_kegg": eq_kegg,
            "rclass": rc_ids,
            "join_sources": sorted(cinfo["sources"]),
            "ec_rescue_provenance": prov,
            "ec_specificity": specificity,
            "rhea_confirmed": bool(rhea_matches),
            "rhea_xrefs": rhea_matches,
            "source": "KEGG_EC_RESCUE",
        }

    return rescued


# ---------------------------------------------------------------------------
# Task 3: Curated + KGML-Verified D39 PTS (spd02060) & ABC (spd02010) Systems
# ---------------------------------------------------------------------------

def parse_kgml_summary(xml_path: Path) -> Dict[str, Any]:
    """Extract raw KGML gene, group, compound, and PCrel/PPrel statistics for provenance verification."""
    root = ET.parse(xml_path).getroot()
    genes_in_xml: Set[str] = set()
    cpds_in_xml: Set[str] = set()
    n_groups = 0
    for e in root.findall("entry"):
        etype = e.attrib.get("type")
        if etype == "gene":
            for tok in e.attrib.get("name", "").split():
                if tok.lower().startswith("spd:"):
                    genes_in_xml.add(tok.split(":", 1)[1].lower())
        elif etype == "compound":
            for tok in e.attrib.get("name", "").split():
                cid = strip_kegg_prefix(tok)
                if re.match(r"^[CG]\d{5}$", cid):
                    cpds_in_xml.add(cid)
        elif etype == "group":
            n_groups += 1
    return {
        "pathway_id": xml_path.stem,
        "title": root.attrib.get("title", ""),
        "unique_d39_loci": sorted(genes_in_xml),
        "unique_d39_loci_count": len(genes_in_xml),
        "unique_compounds_count": len(cpds_in_xml),
        "groups_count": n_groups,
        "relations_count": len(root.findall("relation")),
        "kgml_reactions_attr_count": len(root.findall("reaction")),
    }


def build_pts_and_abc_systems(
    d39_genes: Dict[str, Any],
    cpd_primary_name: Dict[str, str],
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]], Dict[str, Dict[str, Any]], Dict[str, Any]]:
    """Build complete multi-subunit D39 PTS (spd02060) and ABC (spd02010 + D39 genome) operons and transport reactions."""
    kgml_pts_summary = parse_kgml_summary(RAW_KGML / "spd02060.xml")
    kgml_abc_summary = parse_kgml_summary(RAW_KGML / "spd02010.xml")

    def cpd_name(cid: str, fallback: str) -> str:
        return fallback or cpd_primary_name.get(cid, cid)

    # 1. PTS Phosphotransferase Operons & Reactions
    # General cytoplasmic PTS energy-coupling cascade: PtsI (Enzyme I, spd_1039) + PtsH (HPr, spd_1040)
    PTS_GENERAL_GENES = ["spd_1039", "spd_1040"]

    pts_specs: List[Dict[str, Any]] = [
        {
            "operon_id": "PTS_GENERAL_EI_HPR",
            "symbol": "PtsIH",
            "display_name": "General PTS Phosphocarrier Cascade (Enzyme I PtsI & HPr PtsH)",
            "genes": ["spd_1039", "spd_1040"],
            "subunits": {"EI": ["spd_1039"], "HPr": ["spd_1040"]},
            "ec": ["2.7.3.9"],
            "ko": ["K08483", "K02784"],
            "in_spd02060": True,
            "notes": "Transfers phosphoryl group from PEP (via PtsI His-P and HPr His15-P) to all sugar-specific EIIA domains.",
            "transports": [],
        },
        {
            "operon_id": "PTS_MANLMN",
            "symbol": "ManLMN",
            "display_name": "ManLMN Broad-Specificity Glucose/Mannose/GlcNAc/Galactose PTS",
            "genes": ["spd_0262", "spd_0263", "spd_0264"],
            "subunits": {"EIIAB": ["spd_0264"], "EIIC": ["spd_0263"], "EIID": ["spd_0262"]},
            "ec": ["2.7.1.191", "2.7.1.199", "2.7.1.193"],
            "ko": ["K02794", "K02795", "K02796"],
            "in_spd02060": True,
            "notes": "Principal D39 glucose/mannose/GlcNAc/galactose/glucosamine importer and CCR master sensor (Bidossi et al. 2012 PLoS One).",
            "transports": [
                ("PTS_MANLMN_GLC", "C00031", "D-Glucose", "C00092", "D-Glucose 6-phosphate", ["R02738"], "RHEA:20848"),
                ("PTS_MANLMN_MAN", "C00159", "D-Mannose", "C00275", "D-Mannose 6-phosphate", ["R02629"], None),
                ("PTS_MANLMN_GLCNAC", "C00140", "N-Acetyl-D-glucosamine", "C00357", "N-Acetyl-D-glucosamine 6-phosphate", ["R02059"], None),
                ("PTS_MANLMN_GLCN", "C00329", "D-Glucosamine", "C00352", "D-Glucosamine 6-phosphate", ["R01960"], None),
                ("PTS_MANLMN_GAL", "C00124", "D-Galactose", "C01113", "D-Galactose 6-phosphate", [], None),
            ],
        },
        {
            "operon_id": "PTS_NAGP",
            "symbol": "NagP (PtsG)",
            "display_name": "NagP / PtsG N-Acetylglucosamine & Glucose PTS EIIBC",
            "genes": ["spd_1496"],
            "subunits": {"EIIBC": ["spd_1496"]},
            "ec": ["2.7.1.199", "2.7.1.193", "2.7.1.191"],
            "ko": ["K02779"],
            "in_spd02060": True,
            "notes": "Glc/GlcNAc-family EIIBC permease (SPD_1496, adjacent to nanAB locus); mediates high-affinity GlcNAc & D-glucose PTS uptake.",
            "transports": [
                ("PTS_NAGP_GLCNAC", "C00140", "N-Acetyl-D-glucosamine", "C00357", "N-Acetyl-D-glucosamine 6-phosphate", ["R02059"], None),
                ("PTS_NAGP_GLC", "C00031", "D-Glucose", "C00092", "D-Glucose 6-phosphate", ["R02738"], "RHEA:20848"),
            ],
        },
        {
            "operon_id": "PTS_LACFE",
            "symbol": "LacFE (LacFE-1 / LacFE-2)",
            "display_name": "LacFE Lactose & Galactose PTS (lacFE-1 & lacFE-2 Operons)",
            "genes": ["spd_0426", "spd_0428", "spd_1047", "spd_1048"],
            "subunits": {"EIIA": ["spd_0426", "spd_1048"], "EIIBC": ["spd_0428", "spd_1047"]},
            "ec": ["2.7.1.207"],
            "ko": ["K02786", "K02788"],
            "in_spd02060": True,
            "notes": "Imports lactose as lactose 6'-phosphate for tagatose-6-phosphate pathway (LacG + LacABCD); also imports galactose at lower affinity.",
            "transports": [
                ("PTS_LACFE_LAC", "C00243", "Lactose", "C05396", "Lactose 6'-phosphate", ["R04393"], None),
            ],
        },
        {
            "operon_id": "PTS_CELBCD",
            "symbol": "CelBCD",
            "display_name": "CelBCD Cellobiose / Beta-Glucoside / Chitobiose PTS Systems",
            "genes": ["spd_0232", "spd_0233", "spd_0234", "spd_0279", "spd_0281", "spd_0283", "spd_0424", "spd_1831", "spd_1832", "spd_1833"],
            "subunits": {
                "EIIA": ["spd_0279_or_0281", "spd_0232", "spd_0281", "spd_1833"],
                "EIIB": ["spd_0233", "spd_0279", "spd_1832"],
                "EIIC": ["spd_0234", "spd_0283", "spd_0424", "spd_1831"],
            },
            "ec": ["2.7.1.196", "2.7.1.205"],
            "ko": ["K02759", "K02760", "K02761"],
            "in_spd02060": True,
            "notes": "Three paralogous EIIABC operons (spd_0279-0283 with bglA-1, spd_1831-1833, spd_0232-0234) plus orphan EIIC spd_0424 for beta-1,4-glucosides & chitobiose.",
            "transports": [
                ("PTS_CELBCD_CELLOBIOSE", "C00185", "Cellobiose", "C04534", "6-Phospho-beta-D-glucosyl-(1,4)-D-glucose", ["R04394"], None),
                ("PTS_CELBCD_CHITOBIOSE", "C01674", "N,N'-Diacetylchitobiose", "C21152", "N,N'-Diacetylchitobiose 6'-phosphate", ["R11172"], None),
            ],
        },
        {
            "operon_id": "PTS_BGLP",
            "symbol": "BglP",
            "display_name": "BglP Beta-Glucoside (Arbutin / Salicin) PTS EIIABC",
            "genes": ["spd_0502"],
            "subunits": {"EIIABC": ["spd_0502"]},
            "ec": ["2.7.1.211"],
            "ko": ["K02757"],
            "in_spd02060": True,
            "notes": "Fused EIIABC permease encoded adjacent to 6-phospho-beta-glucosidase bglA-2 (spd_0503).",
            "transports": [
                ("PTS_BGLP_ARBUTIN", "C06186", "Arbutin", "C06187", "Arbutin 6-phosphate", ["R05133"], None),
                ("PTS_BGLP_SALICIN", "C01451", "Salicin", "C06188", "Salicin 6-phosphate", ["R05134"], None),
            ],
        },
        {
            "operon_id": "PTS_SCRA",
            "symbol": "ScrA",
            "display_name": "ScrA Sucrose-Specific PTS EIIABC",
            "genes": ["spd_1532"],
            "subunits": {"EIIABC": ["spd_1532"]},
            "ec": ["2.7.1.211"],
            "ko": ["K02810"],
            "in_spd02060": True,
            "notes": "Encoded in the scrK-scrA-scrB-scrR sucrose utilization operon (spd_1531-1535).",
            "transports": [
                ("PTS_SCRA_SUCROSE", "C00089", "Sucrose", "C16688", "Sucrose 6-phosphate", ["R00803"], None),
            ],
        },
        {
            "operon_id": "PTS_TREP",
            "symbol": "TreP",
            "display_name": "TreP Trehalose-Specific PTS EIIABC",
            "genes": ["spd_1664"],
            "subunits": {"EIIABC": ["spd_1664"]},
            "ec": ["2.7.1.201"],
            "ko": ["K02819"],
            "in_spd02060": True,
            "notes": "Encoded in the treC-treP-treR trehalose utilization operon (spd_1663-1665); generates trehalose 6-phosphate cleaved by TreC.",
            "transports": [
                ("PTS_TREP_TREHALOSE", "C01083", "alpha,alpha-Trehalose", "C00689", "alpha,alpha'-Trehalose 6-phosphate", ["R02777"], None),
            ],
        },
        {
            "operon_id": "PTS_FRUA",
            "symbol": "FruA",
            "display_name": "FruA Fructose-Specific PTS EIIABC (1-Phosphorylation)",
            "genes": ["spd_0773"],
            "subunits": {"EIIABC": ["spd_0773"]},
            "ec": ["2.7.1.202"],
            "ko": ["K02770"],
            "in_spd02060": True,
            "notes": "Encoded in fruR-fruK-fruA operon (spd_0771-0773); phosphorylates D-fructose at C-1 to D-fructose 1-phosphate (substrate of FruK spd_0772).",
            "transports": [
                ("PTS_FRUA_FRUCTOSE", "C00095", "D-Fructose", "C01094", "D-Fructose 1-phosphate", ["R02739"], None),
            ],
        },
        {
            "operon_id": "PTS_MALP_EXP5",
            "symbol": "Exp5 (MalP-PTS)",
            "display_name": "Exp5 Maltose-Specific PTS EIIABC",
            "genes": ["spd_0661"],
            "subunits": {"EIIABC": ["spd_0661"]},
            "ec": ["2.7.1.208"],
            "ko": ["K20108"],
            "in_spd02060": True,
            "notes": "Fused maltose/alpha-glucoside PTS EIIABC transporter producing maltose 6'-phosphate.",
            "transports": [
                ("PTS_EXP5_MALTOSE", "C00208", "Maltose", "C02995", "Maltose 6'-phosphate", ["R03920"], None),
            ],
        },
        {
            "operon_id": "PTS_MTLAF",
            "symbol": "MtlAF",
            "display_name": "MtlAF D-Mannitol PTS (MtlA EIIBC & MtlF/MtlA2 EIIA)",
            "genes": ["spd_0360", "spd_0362"],
            "subunits": {"EIIA": ["spd_0362"], "EIIBC": ["spd_0360"]},
            "ec": ["2.7.1.197"],
            "ko": ["K02798", "K02800"],
            "in_spd02060": True,
            "notes": "Encoded with mannitol-1-phosphate 5-dehydrogenase mtlD (spd_0363).",
            "transports": [
                ("PTS_MTLAF_MANNITOL", "C00392", "D-Mannitol", "C00644", "D-Mannitol 1-phosphate", ["R02703"], None),
            ],
        },
        {
            "operon_id": "PTS_AGAVWEF",
            "symbol": "AgaVWEF (GadVWEF)",
            "display_name": "AgaVWEF N-Acetylgalactosamine & Galactosamine PTS EIIABCD",
            "genes": ["spd_0293", "spd_0295", "spd_0296", "spd_0297"],
            "subunits": {"EIIA": ["spd_0293"], "EIIB": ["spd_0295"], "EIIC": ["spd_0296"], "EIID": ["spd_0297"]},
            "ec": ["2.7.1.194", "2.7.1.-"],
            "ko": ["K02744", "K02745", "K02746", "K02747"],
            "in_spd02060": True,
            "notes": "Imports mucin-derived GalNAc and D-galactosamine as 6-phospho esters.",
            "transports": [
                ("PTS_AGAVWEF_GALNAC", "C01132", "N-Acetyl-D-galactosamine", "C06376", "N-Acetyl-D-galactosamine 6-phosphate", ["R05237"], None),
                ("PTS_AGAVWEF_GALN", "C02262", "D-Galactosamine", "C06377", "D-Galactosamine 6-phosphate", ["R05238"], None),
            ],
        },
        {
            "operon_id": "PTS_GATABC",
            "symbol": "GatABC (Gal-PTS)",
            "display_name": "Galactose-Specific PTS EIIABC (SPD_0559-0561 / SPD_1057)",
            "genes": ["spd_0559", "spd_0560", "spd_0561", "spd_1057"],
            "subunits": {"EIIA": ["spd_0559"], "EIIB": ["spd_0560", "spd_1057"], "EIIC": ["spd_0561"]},
            "ec": ["2.7.1.204"],
            "ko": ["K20112", "K20113", "K20114"],
            "in_spd02060": True,
            "notes": "Dedicated D-galactose PTS feeding D-galactose 6-phosphate directly into the tagatose-6-phosphate pathway (LacAB -> LacC -> LacD).",
            "transports": [
                ("PTS_GATABC_GAL", "C00124", "D-Galactose", "C01113", "D-Galactose 6-phosphate", [], None),
            ],
        },
        {
            "operon_id": "PTS_MANFAM_HOST_1",
            "symbol": "GalMan-PTS (SPD_0066-0069)",
            "display_name": "Mucin Galactose/Mannose-Family PTS EIIABCD (SPD_0066-0069, bgaA Locus)",
            "genes": ["spd_0066", "spd_0067", "spd_0068", "spd_0069"],
            "subunits": {"EIIA": ["spd_0069"], "EIIB": ["spd_0066"], "EIIC": ["spd_0067"], "EIID": ["spd_0068"]},
            "ec": ["2.7.1.191", "2.7.1.204"],
            "ko": ["K02793", "K02795", "K02796"],
            "in_spd02060": True,
            "notes": "Encoded immediately downstream of surface beta-galactosidase bgaA (spd_0562/spd_0065 region); imports host-glycan galactose & hexosamines.",
            "transports": [
                ("PTS_SPD0066_GAL", "C00124", "D-Galactose", "C01113", "D-Galactose 6-phosphate", [], None),
            ],
        },
        {
            "operon_id": "PTS_MANFAM_HOST_2",
            "symbol": "ManFam-PTS-2 (SPD_1989-1992)",
            "display_name": "Mannose/Fucose-Family Host-Glycan PTS EIIABCD (SPD_1989-1992)",
            "genes": ["spd_1989", "spd_1990", "spd_1991", "spd_1992"],
            "subunits": {"EIIA": ["spd_1992"], "EIIB": ["spd_1991"], "EIIC": ["spd_1990"], "EIID": ["spd_1989"]},
            "ec": ["2.7.1.191"],
            "ko": ["K02793", "K02795", "K02796"],
            "in_spd02060": True,
            "notes": "Encoded in the fucose/blood-group glycan utilization island (spd_1985-1995).",
            "transports": [
                ("PTS_SPD1989_MAN", "C00159", "D-Mannose", "C00275", "D-Mannose 6-phosphate", ["R02629"], None),
            ],
        },
        {
            "operon_id": "PTS_ULAABC",
            "symbol": "UlaABC (UlaABC-1 / UlaBC-2)",
            "display_name": "UlaABC L-Ascorbate PTS Systems (SPD_1845-1847 & SPD_1959-1960)",
            "genes": ["spd_1845", "spd_1846", "spd_1847", "spd_1959", "spd_1960"],
            "subunits": {"EIIA": ["spd_1845"], "EIIB": ["spd_1846", "spd_1960"], "EIIC": ["spd_1847", "spd_1959"]},
            "ec": ["2.7.1.194"],
            "ko": ["K02821", "K02822", "K03475"],
            "in_spd02060": True,
            "notes": "Imports L-ascorbate as L-ascorbate 6-phosphate for anaerobic/pentose-phosphate catabolism via UlaDEFG.",
            "transports": [
                ("PTS_ULAABC_ASCORBATE", "C00072", "L-Ascorbate", "C16186", "L-Ascorbate 6-phosphate", ["R07978"], None),
            ],
        },
    ]

    # 2. ABC Transporter Operons & Biochemical Equations
    abc_specs: List[Dict[str, Any]] = [
        {
            "operon_id": "ABC_AMIACDEF_ALIAB",
            "symbol": "AmiACDEF (+ AliA, AliB)",
            "display_name": "AmiACDEF / AliAB Oligopeptide ABC Importer",
            "direction": "import",
            "genes": ["spd_1667", "spd_1668", "spd_1669", "spd_1670", "spd_1671", "spd_0334", "spd_1357"],
            "subunits": {
                "SBP": ["spd_1671", "spd_0334", "spd_1357"],
                "permease": ["spd_1669", "spd_1670"],
                "ATPase": ["spd_1667", "spd_1668"],
            },
            "shared_atpase": None,
            "ec": ["7.4.2.6"],
            "ko": ["K15580", "K15581", "K15582", "K15583", "K10823"],
            "in_spd02010": True,
            "notes": "Major nutritional oligopeptide salvage ABC importer using 3 paralogous lipoproteins AmiA (spd_1671), AliA (spd_0334), and AliB (spd_1357); essential when de novo Lys/Gln/BCAA pathways are disrupted (Zik et al. 2025 Science).",
            "transports": [
                ("ABC_AMIACDEF_OLIGOPEPTIDE", "C00012", "Oligopeptide", "C00012", "Oligopeptide", "RHEA:30555"),
            ],
        },
        {
            "operon_id": "ABC_APPABCD",
            "symbol": "AppABCD (SPD_1167-1170)",
            "display_name": "Secondary Oligopeptide/Peptide ABC Importer (SPD_1167-1170)",
            "direction": "import",
            "genes": ["spd_1167", "spd_1168", "spd_1169", "spd_1170"],
            "subunits": {"SBP": ["spd_1170"], "permease": ["spd_1168", "spd_1169"], "ATPase": ["spd_1167"]},
            "shared_atpase": None,
            "ec": ["7.4.2.6"],
            "ko": ["K02031", "K02032", "K02033", "K02034", "K02035"],
            "in_spd02010": False,
            "notes": "Oligopeptide/quorum-sensing peptide ABC importer annotated in spd02024.",
            "transports": [
                ("ABC_APPABCD_PEPTIDE", "C00012", "Peptide", "C00012", "Peptide", None),
            ],
        },
        {
            "operon_id": "ABC_LYSXY",
            "symbol": "LysXY",
            "display_name": "LysXY High-Affinity L-Lysine ABC Importer",
            "direction": "import",
            "genes": ["spd_0411", "spd_0412"],
            "subunits": {"SBP_permease_fused": ["spd_0412"], "ATPase": ["spd_0411"]},
            "shared_atpase": None,
            "ec": ["7.4.2.1"],
            "ko": ["K17073", "K17074", "K17076"],
            "in_spd02010": True,
            "notes": "Dedicated L-lysine salvage ABC importer (LysX ATPase + LysY fused SBP-permease); synthetically lethal with acetyl-DAP de novo lysine biosynthesis (Fig. S13A, Zik et al. 2025 Science).",
            "transports": [
                ("ABC_LYSXY_LYS", "C00047", "L-Lysine", "C00047", "L-Lysine", "RHEA:29819"),
            ],
        },
        {
            "operon_id": "ABC_GLNPQ",
            "symbol": "GlnPQ",
            "display_name": "GlnPQ Major L-Glutamine & L-Glutamate ABC Importer",
            "direction": "import",
            "genes": ["spd_1098", "spd_1099"],
            "subunits": {"SBP_permease_fused": ["spd_1098"], "ATPase": ["spd_1099"]},
            "shared_atpase": None,
            "ec": ["7.4.2.1"],
            "ko": ["K10036", "K10037", "K10038"],
            "in_spd02010": True,
            "notes": "Primary L-glutamine & L-glutamate salvage ABC importer (Fig. S13C; GlnP has two tandem substrate-binding domains fused to transmembrane permease).",
            "transports": [
                ("ABC_GLNPQ_GLN", "C00064", "L-Glutamine", "C00064", "L-Glutamine", "RHEA:29839"),
                ("ABC_GLNPQ_GLU", "C00025", "L-Glutamate", "C00025", "L-Glutamate", "RHEA:29843"),
            ],
        },
        {
            "operon_id": "ABC_GLNHMP_2",
            "symbol": "GlnHP-2 (SPD_0528-0530)",
            "display_name": "Polar Amino Acid (Asp/Glu/Gln) ABC Importer (SPD_0528-0530)",
            "direction": "import",
            "genes": ["spd_0528", "spd_0529", "spd_0530"],
            "subunits": {"SBP": ["spd_0530"], "permease": ["spd_0528", "spd_0529"], "ATPase": []},
            "shared_atpase": "spd_1099",
            "ec": ["7.4.2.1"],
            "ko": ["K10039", "K10040"],
            "in_spd02010": True,
            "notes": "Polar amino acid SBP + heterodimeric permease complex mapped in spd02010 Group 774 to L-Asp/L-Glu/L-Gln.",
            "transports": [
                ("ABC_SPD0528_ASP", "C00049", "L-Aspartate", "C00049", "L-Aspartate", "RHEA:29847"),
            ],
        },
        {
            "operon_id": "ABC_ARTPQM",
            "symbol": "ArtPQM (SPD_1226 / SPD_0719-0720)",
            "display_name": "ArtPQM Polar/Basic Amino Acid (Arg/His/Lys) ABC Importer",
            "direction": "import",
            "genes": ["spd_0719", "spd_0720", "spd_1226"],
            "subunits": {"SBP": ["spd_1226"], "permease": ["spd_0719"], "ATPase": ["spd_0720"]},
            "shared_atpase": None,
            "ec": ["7.4.2.1"],
            "ko": ["K23059", "K17077", "K23060"],
            "in_spd02010": True,
            "notes": "Essential L-arginine & L-histidine importer (D39 is auxotrophic for Arg & His de novo synthesis).",
            "transports": [
                ("ABC_ARTPQM_ARG", "C00062", "L-Arginine", "C00062", "L-Arginine", "RHEA:29823"),
                ("ABC_ARTPQM_HIS", "C00135", "L-Histidine", "C00135", "L-Histidine", "RHEA:29831"),
            ],
        },
        {
            "operon_id": "ABC_LIVJHMGF",
            "symbol": "LivJHMGF",
            "display_name": "LivJHMGF Branched-Chain Amino Acid (Leu/Ile/Val) ABC Importer",
            "direction": "import",
            "genes": ["spd_0652", "spd_0653", "spd_0654", "spd_0655", "spd_0656"],
            "subunits": {"SBP": ["spd_0652"], "permease": ["spd_0653", "spd_0654"], "ATPase": ["spd_0655", "spd_0656"]},
            "shared_atpase": None,
            "ec": ["7.4.2.2"],
            "ko": ["K01999", "K01997", "K01998", "K01995", "K01996"],
            "in_spd02010": True,
            "notes": "5-subunit branched-chain amino acid ABC importer required for full pneumococcal virulence (Basavanna et al. 2009).",
            "transports": [
                ("ABC_LIVJHMGF_LEU", "C00123", "L-Leucine", "C00123", "L-Leucine", "RHEA:29875"),
                ("ABC_LIVJHMGF_ILE", "C00407", "L-Isoleucine", "C00407", "L-Isoleucine", "RHEA:29879"),
                ("ABC_LIVJHMGF_VAL", "C00183", "L-Valine", "C00183", "L-Valine", "RHEA:29883"),
            ],
        },
        {
            "operon_id": "ABC_TCYJLN",
            "symbol": "TcyJLN (SPD_0150 / SPD_1289-1290)",
            "display_name": "TcyJLN L-Cystine ABC Importer",
            "direction": "import",
            "genes": ["spd_0150", "spd_1289", "spd_1290"],
            "subunits": {"SBP": ["spd_0150"], "permease": ["spd_1290"], "ATPase": ["spd_1289"]},
            "shared_atpase": None,
            "ec": ["7.4.2.1"],
            "ko": ["K02424", "K10009", "K10010"],
            "in_spd02010": True,
            "notes": "Primary L-cystine sulfur salvage ABC importer (spd02010 Group 775).",
            "transports": [
                ("ABC_TCYJLN_CYSTINE", "C00491", "L-Cystine", "C00491", "L-Cystine", None),
            ],
        },
        {
            "operon_id": "ABC_METQNP",
            "symbol": "MetQNP (SPD_0151-0154)",
            "display_name": "MetQNP Methionine ABC Importer",
            "direction": "import",
            "genes": ["spd_0151", "spd_0153", "spd_0154"],
            "subunits": {"SBP": ["spd_0151"], "permease": ["spd_0154"], "ATPase": ["spd_0153"]},
            "shared_atpase": None,
            "ec": ["7.4.2.11"],
            "ko": ["K02073", "K02072", "K02071"],
            "in_spd02010": True,
            "notes": "High-affinity D- and L-methionine lipoprotein-dependent ABC importer (Basavanna et al. 2013; spd02010 Group 780).",
            "transports": [
                ("ABC_METQNP_LMET", "C00073", "L-Methionine", "C00073", "L-Methionine", "RHEA:25776"),
                ("ABC_METQNP_DMET", "C00855", "D-Methionine", "C00855", "D-Methionine", "RHEA:29895"),
            ],
        },
        {
            "operon_id": "ABC_AATB_AA",
            "symbol": "AatB-ABC (SPD_1328-1330 & SPD_0616-0618)",
            "display_name": "Polar Amino Acid ABC Importers (AatB SPD_1328-1330 & SPD_0616-0618)",
            "direction": "import",
            "genes": ["spd_1328", "spd_1329", "spd_1330", "spd_0616", "spd_0617", "spd_0618", "spd_0540", "spd_0108", "spd_0109"],
            "subunits": {
                "SBP": ["spd_1328", "spd_0540", "spd_0109"],
                "permease": ["spd_1330", "spd_0617", "spd_0618"],
                "ATPase": ["spd_1329", "spd_0616", "spd_0108"],
            },
            "shared_atpase": None,
            "ec": ["7.4.2.1"],
            "ko": ["K02028", "K02029", "K02030"],
            "in_spd02010": False,
            "notes": "Additional polar amino acid ABC importers present in the D39 proteome (EC 7.4.2.1).",
            "transports": [
                ("ABC_AATB_SER", "C00065", "L-Serine", "C00065", "L-Serine", None),
            ],
        },
        {
            "operon_id": "ABC_MALXCD_MSMK",
            "symbol": "MalXCD + MsmK",
            "display_name": "MalXCD + MsmK Maltose / Maltodextrin ABC Importer",
            "direction": "import",
            "genes": ["spd_1934", "spd_1935", "spd_1936", "spd_1409"],
            "subunits": {"SBP": ["spd_1934"], "permease": ["spd_1935", "spd_1936"], "ATPase": ["spd_1409"]},
            "shared_atpase": "spd_1409",
            "ec": ["7.5.2.1"],
            "ko": ["K15770", "K15771", "K15772", "K10112"],
            "in_spd02010": True,
            "notes": "Imports maltodextrins (maltose through maltoheptaose) energized by the shared multi-sugar ATPase MsmK (spd_1409; Marion et al. 2011).",
            "transports": [
                ("ABC_MALXCD_MALTODEXTRIN", "C01935", "Maltodextrin", "C01935", "Maltodextrin", None),
                ("ABC_MALXCD_MALTOSE", "C00208", "Maltose", "C00208", "Maltose", "RHEA:29955"),
            ],
        },
        {
            "operon_id": "ABC_RAFEFG_MSMK",
            "symbol": "RafEFG + MsmK",
            "display_name": "RafEFG + MsmK Raffinose / Melibiose / Isomaltotriose ABC Importer",
            "direction": "import",
            "genes": ["spd_1675", "spd_1676", "spd_1677", "spd_1409"],
            "subunits": {"SBP": ["spd_1677"], "permease": ["spd_1676", "spd_1675"], "ATPase": ["spd_1409"]},
            "shared_atpase": "spd_1409",
            "ec": ["7.5.2.-"],
            "ko": ["K10117", "K10118", "K10119", "K10112"],
            "in_spd02010": True,
            "notes": "Alpha-galactoside (raffinose, melibiose, stachyose, isomaltotriose) ABC importer energized by MsmK (spd_1409).",
            "transports": [
                ("ABC_RAFEFG_RAFFINOSE", "C00492", "Raffinose", "C00492", "Raffinose", None),
                ("ABC_RAFEFG_MELIBIOSE", "C05402", "Melibiose", "C05402", "Melibiose", None),
            ],
        },
        {
            "operon_id": "ABC_SATABC_MSMK",
            "symbol": "SatABC + MsmK",
            "display_name": "SatABC + MsmK Sialic Acid (Neu5Ac) & Host Amino-Sugar ABC Importers",
            "direction": "import",
            "genes": ["spd_1500", "spd_1501", "spd_1502", "spd_1493", "spd_1494", "spd_1495", "spd_1409"],
            "subunits": {
                "SBP": ["spd_1502", "spd_1495"],
                "permease": ["spd_1500", "spd_1501", "spd_1493", "spd_1494"],
                "ATPase": ["spd_1409"],
            },
            "shared_atpase": "spd_1409",
            "ec": ["7.5.2.-"],
            "ko": ["K02025", "K02026", "K02027", "K10112"],
            "in_spd02010": True,
            "notes": "Primary Neu5Ac sialic acid ABC importer (SatABC spd_1500-1502) and companion nan-locus oligosaccharide ABC importer (spd_1493-1495), both energized by MsmK (Marion et al. 2011).",
            "transports": [
                ("ABC_SATABC_NEU5AC", "C00270", "N-Acetylneuraminate", "C00270", "N-Acetylneuraminate", None),
            ],
        },
        {
            "operon_id": "ABC_NGT_SUSX_MSMK",
            "symbol": "NgtSP1P2 & SusX + MsmK",
            "display_name": "NgtSP1P2 (SPD_0088-0090) & SusX (SPD_1583-1585) Host-Glycan ABC Importers",
            "direction": "import",
            "genes": ["spd_0088", "spd_0089", "spd_0090", "spd_1583", "spd_1584", "spd_1585", "spd_1409"],
            "subunits": {
                "SBP": ["spd_0090", "spd_1585"],
                "permease": ["spd_0088", "spd_0089", "spd_1583", "spd_1584"],
                "ATPase": ["spd_1409"],
            },
            "shared_atpase": "spd_1409",
            "ec": ["7.5.2.-"],
            "ko": ["K17318", "K17319", "K17320", "K10120", "K10121", "K10122", "K10112"],
            "in_spd02010": True,
            "notes": "Imports EndoD-released complex N-glycan cores / galacto-N-biose (SPD_0088-0090, Robb et al. 2017) and sucrose/fructooligosaccharides (SPD_1583-1585), energized by MsmK.",
            "transports": [
                ("ABC_NGT_GALACTO_N_BIOSE", "C20573", "Galacto-N-biose", "C20573", "Galacto-N-biose", None),
            ],
        },
        {
            "operon_id": "ABC_NUPABC_TMPC",
            "symbol": "NupABC / TmpC (SPD_0739-0742)",
            "display_name": "TmpC / NupABC General Nucleoside ABC Importer",
            "direction": "import",
            "genes": ["spd_0739", "spd_0740", "spd_0741", "spd_0742"],
            "subunits": {"SBP": ["spd_0739"], "permease": ["spd_0741", "spd_0742"], "ATPase": ["spd_0740"]},
            "shared_atpase": None,
            "ec": ["7.6.2.-"],
            "ko": ["K07335", "K23535", "K23536", "K23537"],
            "in_spd02010": True,
            "notes": "Ribonucleoside & deoxyribonucleoside salvage ABC importer (spd02010 Group 792: adenosine, guanosine, uridine, cytidine, inosine).",
            "transports": [
                ("ABC_NUPABC_ADENOSINE", "C00212", "Adenosine", "C00212", "Adenosine", None),
                ("ABC_NUPABC_URIDINE", "C00299", "Uridine", "C00299", "Uridine", None),
                ("ABC_NUPABC_GUANOSINE", "C00387", "Guanosine", "C00387", "Guanosine", None),
                ("ABC_NUPABC_CYTIDINE", "C00475", "Cytidine", "C00475", "Cytidine", None),
            ],
        },
        {
            "operon_id": "ABC_PSABCA",
            "symbol": "PsaBCA",
            "display_name": "PsaBCA High-Affinity Manganese (Mn2+) ABC Importer",
            "direction": "import",
            "genes": ["spd_1461", "spd_1462", "spd_1463"],
            "subunits": {"SBP": ["spd_1463"], "permease": ["spd_1462"], "ATPase": ["spd_1461"]},
            "shared_atpase": None,
            "ec": ["7.2.2.5"],
            "ko": ["K19971", "K19972", "K10830"],
            "in_spd02010": True,
            "notes": "Essential Mn2+ uptake system required for SodA oxidative stress defense and virulence (McAllister et al. 2004; PsaA = spd_1463).",
            "transports": [
                ("ABC_PSABCA_MN2", "C00034", "Mn2+", "C00034", "Mn2+", "RHEA:29755"),
            ],
        },
        {
            "operon_id": "ABC_ADCCBA_LMB",
            "symbol": "AdcCBA (+ AdcAII / Lmb)",
            "display_name": "AdcCBA / AdcAII (Lmb) Zinc (Zn2+) ABC Importer",
            "direction": "import",
            "genes": ["spd_1997", "spd_1998", "spd_1999", "spd_0888"],
            "subunits": {"SBP": ["spd_1997", "spd_0888"], "permease": ["spd_1998"], "ATPase": ["spd_1999"]},
            "shared_atpase": None,
            "ec": ["7.2.2.20"],
            "ko": ["K09815", "K09816", "K09817"],
            "in_spd02010": True,
            "notes": "Dual-SBP (AdcA spd_1997 + AdcAII/Lmb spd_0888) Zn2+ ABC importer essential for pneumococcal metal homeostasis (Bayle et al. 2011).",
            "transports": [
                ("ABC_ADCCBA_ZN2", "C00038", "Zn2+", "C00038", "Zn2+", "RHEA:60856"),
            ],
        },
        {
            "operon_id": "ABC_PIUBCDA",
            "symbol": "PiuBCDA",
            "display_name": "PiuBCDA Iron / Heme ABC Importer",
            "direction": "import",
            "genes": ["spd_1649", "spd_1650", "spd_1651", "spd_1652"],
            "subunits": {"SBP": ["spd_1652"], "permease": ["spd_1649", "spd_1650"], "ATPase": ["spd_1651"]},
            "shared_atpase": None,
            "ec": ["7.2.2.7", "7.2.2.16"],
            "ko": ["K25282", "K25283", "K25284", "K25285"],
            "in_spd02010": False,
            "notes": "Major pneumococcal iron/heme ABC importer (Brown et al. 2001 Mol Microbiol); omitted from KEGG spd02010 XML despite full K25282-K25285 operon in D39!",
            "transports": [
                ("ABC_PIUBCDA_FE3", "C14819", "Fe3+", "C14819", "Fe3+", "RHEA:19317"),
                ("ABC_PIUBCDA_HEME", "C00032", "Heme", "C00032", "Heme", None),
            ],
        },
        {
            "operon_id": "ABC_PIAABCD",
            "symbol": "PiaABCD",
            "display_name": "PiaABCD Ferrichrome / Hydroxamate-Iron ABC Importer",
            "direction": "import",
            "genes": ["spd_0915", "spd_0916", "spd_0917", "spd_0918"],
            "subunits": {"SBP": ["spd_0915"], "permease": ["spd_0916", "spd_0917"], "ATPase": ["spd_0918"]},
            "shared_atpase": None,
            "ec": ["7.2.2.17"],
            "ko": ["K25286", "K23186", "K23187", "K23188"],
            "in_spd02010": True,
            "notes": "Hydroxamate siderophore / ferrichrome Fe3+ ABC importer; synthetically attenuating with PiuBCDA (Brown et al. 2001; spd02010 Group 790).",
            "transports": [
                ("ABC_PIAABCD_FERRICHROME", "C06230", "Ferrichrome", "C06230", "Ferrichrome", None),
            ],
        },
        {
            "operon_id": "ABC_PIT_FE3",
            "symbol": "PitABCD & SPD_1607-1609",
            "display_name": "PitABCD (SPD_0223-0227) & SPD_1607-1609 Ferric Iron (Fe3+) ABC Importers",
            "direction": "import",
            "genes": ["spd_0223", "spd_0224", "spd_0225", "spd_0226", "spd_0227", "spd_1607", "spd_1608", "spd_1609"],
            "subunits": {
                "SBP": ["spd_0226", "spd_0227", "spd_1609"],
                "permease": ["spd_0223", "spd_0224", "spd_1607"],
                "ATPase": ["spd_0225", "spd_1608"],
            },
            "shared_atpase": None,
            "ec": ["7.2.2.7"],
            "ko": ["K02010", "K02011", "K02012"],
            "in_spd02010": True,
            "notes": "Ferric iron Fe3+ ABC importers (spd02010 Group 783).",
            "transports": [
                ("ABC_PIT_FE3_IMPORT", "C14819", "Fe3+", "C14819", "Fe3+", "RHEA:19317"),
            ],
        },
        {
            "operon_id": "ABC_PSTSCAB",
            "symbol": "PstSCAB (Pst1 & Pst2)",
            "display_name": "PstSCAB Inorganic Phosphate ABC Importers (SPD_1910-1913 & SPD_1228-1232)",
            "direction": "import",
            "genes": ["spd_1910", "spd_1911", "spd_1912", "spd_1913", "spd_1228", "spd_1229", "spd_1230", "spd_1231", "spd_1232"],
            "subunits": {
                "SBP": ["spd_1910", "spd_1232"],
                "permease": ["spd_1911", "spd_1912", "spd_1230", "spd_1231"],
                "ATPase": ["spd_1913", "spd_1228", "spd_1229"],
            },
            "shared_atpase": None,
            "ec": ["7.3.2.1"],
            "ko": ["K02036", "K02037", "K02038", "K02040"],
            "in_spd02010": True,
            "notes": "Two complete PstSCAB operons (constitutive Pst2 spd_1910-1913 and PhoU/PnpRS-inducible Pst1 spd_1228-1232; Zheng et al. 2016).",
            "transports": [
                ("ABC_PSTSCAB_PI", "C00009", "Orthophosphate", "C00009", "Orthophosphate", "RHEA:29767"),
            ],
        },
        {
            "operon_id": "ABC_POTABCD",
            "symbol": "PotABCD",
            "display_name": "PotABCD Spermidine / Putrescine Polyamine ABC Importer",
            "direction": "import",
            "genes": ["spd_1218", "spd_1219", "spd_1220", "spd_1221"],
            "subunits": {"SBP": ["spd_1218"], "permease": ["spd_1219", "spd_1220"], "ATPase": ["spd_1221"]},
            "shared_atpase": None,
            "ec": ["7.6.2.11"],
            "ko": ["K11069", "K11070", "K11071", "K11072"],
            "in_spd02010": True,
            "notes": "Imports spermidine and putrescine across the cytoplasmic membrane (spd02010 Group 777).",
            "transports": [
                ("ABC_POTABCD_SPERMIDINE", "C00315", "Spermidine", "C00315", "Spermidine", "RHEA:29983"),
                ("ABC_POTABCD_PUTRESCINE", "C00134", "Putrescine", "C00134", "Putrescine", "RHEA:29987"),
            ],
        },
        {
            "operon_id": "ABC_PROVWX",
            "symbol": "ProVWX",
            "display_name": "ProVWX Choline / Glycine Betaine / Proline ABC Importer",
            "direction": "import",
            "genes": ["spd_1642", "spd_1643"],
            "subunits": {"SBP_permease_fused": ["spd_1642"], "ATPase": ["spd_1643"]},
            "shared_atpase": None,
            "ec": ["7.6.2.9"],
            "ko": ["K05845", "K05846", "K05847"],
            "in_spd02010": True,
            "notes": "Quaternary amine osmoprotectant (glycine betaine, choline, L-proline) ABC importer (spd02010 Group 778; complements LicB choline permease).",
            "transports": [
                ("ABC_PROVWX_BETAINE", "C00719", "Betaine", "C00719", "Betaine", "RHEA:29891"),
                ("ABC_PROVWX_CHOLINE", "C00114", "Choline", "C00114", "Choline", "RHEA:29995"),
            ],
        },
        {
            "operon_id": "ABC_ECF_BIOY",
            "symbol": "EcfAA'T + BioY",
            "display_name": "ECF Micronutrient Vitamin/Biotin/Cobalt ABC Importer (BioY + EcfT-CbiO1-CbiO2)",
            "direction": "import",
            "genes": ["spd_0684", "spd_2046", "spd_2047", "spd_2048", "spd_0435", "spd_0627", "spd_1266"],
            "subunits": {
                "S_component": ["spd_0684", "spd_0435", "spd_0627", "spd_1266"],
                "T_component": ["spd_2046"],
                "ATPase": ["spd_2047", "spd_2048"],
            },
            "shared_atpase": None,
            "ec": ["7.6.2.-"],
            "ko": ["K03523", "K16785", "K16786", "K16787"],
            "in_spd02010": True,
            "notes": "Energy-coupling factor (ECF) shared energizing module (spd_2046-2048) coupled to BioY biotin S-component (spd_0684) and vitamin S-components (spd02010 Group 785).",
            "transports": [
                ("ABC_ECF_BIOTIN", "C00120", "Biotin", "C00120", "Biotin", None),
            ],
        },
        {
            "operon_id": "ABC_EXPORTERS_KGML",
            "symbol": "ComAB / PatAB / FtsEX / Export-ABCs",
            "display_name": "KGML spd02010 Peptide, Drug & Cell-Envelope ABC Exporters/Machinery",
            "direction": "export",
            "genes": [
                "spd_0049", "spd_0659", "spd_0660", "spd_0804", "spd_0805",
                "spd_1191", "spd_1192", "spd_1263", "spd_1264", "spd_1621", "spd_1622", "spd_1900", "spd_1902",
            ],
            "subunits": {
                "ComA_CSP_exporter": ["spd_0049"],
                "FtsEX_division_regulator": ["spd_0659", "spd_0660"],
                "SPD_0804_0805_envelope_ABC": ["spd_0804", "spd_0805"],
                "PatAB_efflux": ["spd_1900", "spd_1902"],
                "heterodimeric_efflux_ABCs": ["spd_1191", "spd_1192", "spd_1263", "spd_1264", "spd_1621", "spd_1622"],
            },
            "shared_atpase": None,
            "ec": ["7.6.2.2", "7.4.2.5"],
            "ko": ["K12292", "K09811", "K09812", "K19083", "K19084", "K18887", "K18888", "K18889", "K18890", "K18891", "K18892", "K14698", "K14699"],
            "in_spd02010": True,
            "notes": "Covers remaining spd02010 export/machinery loci (100% of spd02010.xml loci accounted for!).",
            "transports": [
                ("ABC_COMAB_CSP_EXPORT", "C00012", "Competence-stimulating peptide (CSP)", "C00012", "Competence-stimulating peptide (CSP)", None),
            ],
        },
    ]

    pts_operons: List[Dict[str, Any]] = []
    abc_operons: List[Dict[str, Any]] = []
    transport_reactions: Dict[str, Dict[str, Any]] = {}

    # Build PTS operons and PTS group-translocation reactions
    for spec in pts_specs:
        valid_genes = sorted({g for g in spec["genes"] if g in d39_genes})
        clean_subunits = {
            role: [g for g in gl if g in d39_genes]
            for role, gl in spec["subunits"].items()
        }
        rxn_ids_for_op: List[str] = []
        subs_summary: List[Dict[str, str]] = []

        for rxn_id, sub_cid, sub_label, prod_cid, prod_label, kegg_rns, rhea_id in spec["transports"]:
            rxn_ids_for_op.append(rxn_id)
            sname = cpd_name(sub_cid, sub_label)
            pname = cpd_name(prod_cid, prod_label)
            subs_summary.append({"substrate_cpd": sub_cid, "substrate": sname, "product_cpd": prod_cid, "product": pname})
            full_genes = sorted(set(valid_genes) | set(PTS_GENERAL_GENES))

            transport_reactions[rxn_id] = {
                "id": rxn_id,
                "transport_class": "PTS",
                "operon_id": spec["operon_id"],
                "operon": spec["symbol"],
                "name": f"{spec['symbol']} PTS group translocation: {sname} -> {pname}",
                "ec": list(spec["ec"]),
                "genes": full_genes,
                "eii_genes": valid_genes,
                "pts_general_genes": list(PTS_GENERAL_GENES),
                "cazy_family": None,
                "cazy_mechanism": None,
                "reversible": False,
                "compartment_transition": "ext -> cyt (group translocation)",
                "main_substrates": [{"id": sub_cid, "name": f"{sname} (ext)", "stoich": 1, "compartment": "ext"}],
                "main_products": [{"id": prod_cid, "name": f"{pname} (cyt)", "stoich": 1, "compartment": "cyt"}],
                "cofactors_in": [{"id": "C00074", "label": "PEP", "stoich": 1}],
                "cofactors_out": [{"id": "C00022", "label": "Pyruvate", "stoich": 1}],
                "pathways": ["spd02060"],
                "equation_text": f"{sname}_ext + PEP -> {pname}_cyt + Pyruvate",
                "equation_kegg": f"{sub_cid}[e] + C00074[c] => {prod_cid}[c] + C00022[c]",
                "xrefs": {
                    "kegg_phosphotransfer_reaction": kegg_rns,
                    "rhea": rhea_id,
                    "ko": list(spec["ko"]),
                },
                "source": "KEGG_KGML_spd02060_curated",
            }

        pts_operons.append({
            "operon_id": spec["operon_id"],
            "symbol": spec["symbol"],
            "display_name": spec["display_name"],
            "genes": valid_genes,
            "pts_general_cascade": list(PTS_GENERAL_GENES),
            "subunits": clean_subunits,
            "ec": list(spec["ec"]),
            "ko": list(spec["ko"]),
            "in_spd02060": spec["in_spd02060"],
            "substrates": subs_summary,
            "reaction_ids": rxn_ids_for_op,
            "notes": spec["notes"],
        })

    # Build ABC operons and ATP-hydrolyzing transport reactions
    for spec in abc_specs:
        valid_genes = sorted({g for g in spec["genes"] if g in d39_genes})
        clean_subunits = {
            role: [g for g in gl if g in d39_genes]
            for role, gl in spec["subunits"].items()
        }
        rxn_ids_for_op = []
        subs_summary = []
        is_import = spec["direction"] == "import"
        src_comp = "ext" if is_import else "cyt"
        dst_comp = "cyt" if is_import else "ext"

        for rxn_id, sub_cid, sub_label, prod_cid, prod_label, rhea_id in spec["transports"]:
            rxn_ids_for_op.append(rxn_id)
            sname = cpd_name(sub_cid, sub_label)
            pname = cpd_name(prod_cid, prod_label)
            subs_summary.append({"substrate_cpd": sub_cid, "substrate": sname, "direction": spec["direction"]})

            transport_reactions[rxn_id] = {
                "id": rxn_id,
                "transport_class": "ABC",
                "operon_id": spec["operon_id"],
                "operon": spec["symbol"],
                "direction": spec["direction"],
                "name": f"{spec['symbol']} ABC {'import' if is_import else 'export'}: {sname}",
                "ec": list(spec["ec"]),
                "genes": valid_genes,
                "shared_atpase": spec["shared_atpase"],
                "cazy_family": None,
                "cazy_mechanism": None,
                "reversible": False,
                "compartment_transition": f"{src_comp} -> {dst_comp}",
                "main_substrates": [{"id": sub_cid, "name": f"{sname} ({src_comp})", "stoich": 1, "compartment": src_comp}],
                "main_products": [{"id": prod_cid, "name": f"{pname} ({dst_comp})", "stoich": 1, "compartment": dst_comp}],
                "cofactors_in": [
                    {"id": "C00002", "label": "ATP", "stoich": 1},
                    {"id": "C00001", "label": "H2O", "stoich": 1},
                ],
                "cofactors_out": [
                    {"id": "C00008", "label": "ADP", "stoich": 1},
                    {"id": "C00009", "label": "Pi", "stoich": 1},
                ],
                "pathways": ["spd02010"] if spec["in_spd02010"] else [],
                "equation_text": f"{sname}_{src_comp} + ATP + H2O -> {pname}_{dst_comp} + ADP + Pi",
                "equation_kegg": f"{sub_cid}[{src_comp[0]}] + C00002[c] + C00001[c] => {prod_cid}[{dst_comp[0]}] + C00008[c] + C00009[c]",
                "xrefs": {
                    "rhea": rhea_id,
                    "ko": list(spec["ko"]),
                },
                "source": "KEGG_KGML_spd02010_curated" if spec["in_spd02010"] else "D39_proteome_ABC_curated",
            }

        abc_operons.append({
            "operon_id": spec["operon_id"],
            "symbol": spec["symbol"],
            "display_name": spec["display_name"],
            "direction": spec["direction"],
            "genes": valid_genes,
            "shared_atpase": spec["shared_atpase"],
            "subunits": clean_subunits,
            "ec": list(spec["ec"]),
            "ko": list(spec["ko"]),
            "in_spd02010": spec["in_spd02010"],
            "substrates": subs_summary,
            "reaction_ids": rxn_ids_for_op,
            "notes": spec["notes"],
        })

    # Verify 100% coverage of KGML spd02060 & spd02010 gene entries
    covered_pts_loci = {g for op in pts_operons for g in op["genes"]} | {"spd_0772"}  # spd_0772 is cytoplasmic 1-PFK FruK shown on spd02060
    covered_abc_loci = {g for op in abc_operons for g in op["genes"]}
    missing_pts_kgml = sorted(set(kgml_pts_summary["unique_d39_loci"]) - covered_pts_loci)
    missing_abc_kgml = sorted(set(kgml_abc_summary["unique_d39_loci"]) - covered_abc_loci)

    kgml_coverage = {
        "spd02060": {
            **kgml_pts_summary,
            "unassigned_kgml_loci": missing_pts_kgml,
            "note_spd_0772": "spd_0772 (fruK, 1-phosphofructokinase R00756) is a cytoplasmic kinase downstream of FruA PTS on spd02060.",
        },
        "spd02010": {
            **kgml_abc_summary,
            "unassigned_kgml_loci": missing_abc_kgml,
        },
    }
    return pts_operons, abc_operons, transport_reactions, kgml_coverage


def collect_new_compounds(
    rhea_reactions: Dict[str, Dict[str, Any]],
    ec_rescued: Dict[str, Dict[str, Any]],
    transport_reactions: Dict[str, Dict[str, Any]],
    cpd_primary_name: Dict[str, str],
) -> Dict[str, Dict[str, Any]]:
    """Collect any compound IDs referenced in Rhea, EC-rescued KEGG, or ABC/PTS reactions not yet in compounds_meta.json."""
    meta_path = DATA_DIR / "raw" / "compounds_meta.json"
    existing_cpds = json.loads(meta_path.read_text(encoding="utf-8")) if meta_path.exists() else {}

    new_cpds: Dict[str, Dict[str, Any]] = {}

    def register(cid: str, name: str, chebi: Optional[str] = None, smiles: Optional[str] = None, src: str = "") -> None:
        if not cid or cid in existing_cpds:
            return
        if cid not in new_cpds:
            new_cpds[cid] = {
                "id": cid,
                "name": cpd_primary_name.get(cid, name) if re.match(r"^C\d{5}$", cid) else name,
                "kegg_cpd": cid if re.match(r"^C\d{5}$", cid) else None,
                "chebi": chebi,
                "smiles": smiles,
                "sources": [src] if src else [],
            }
        else:
            if chebi and not new_cpds[cid].get("chebi"):
                new_cpds[cid]["chebi"] = chebi
            if smiles and not new_cpds[cid].get("smiles"):
                new_cpds[cid]["smiles"] = smiles
            if src and src not in new_cpds[cid]["sources"]:
                new_cpds[cid]["sources"].append(src)

    for r in rhea_reactions.values():
        for p in r["chebi_substrates"] + r["chebi_products"]:
            cid = p.get("kegg_cpd") or p.get("chebi") or p.get("rhea_accession")
            if cid:
                register(cid, p.get("name", cid), p.get("chebi"), p.get("smiles"), "Rhea/UniProt")

    for r in ec_rescued.values():
        for s in r["main_substrates"] + r["main_products"]:
            register(s["id"], s["name"], None, None, "KEGG_EC_RESCUE")
        for c in r["cofactors_in"] + r["cofactors_out"]:
            register(c["id"], c["label"], None, None, "KEGG_EC_RESCUE")

    for r in transport_reactions.values():
        for s in r["main_substrates"] + r["main_products"]:
            clean_nm = re.sub(r"\s*\((?:ext|cyt)\)$", "", s["name"])
            register(s["id"], clean_nm, None, None, r["transport_class"])

    return new_cpds


def main() -> None:
    ap = argparse.ArgumentParser(description="Harvest D39 UniProt/Rhea, EC-rescued KEGG reactions, and ABC/PTS transporters.")
    ap.add_argument("--fetch", action="store_true", help="Refresh HTTPS caches before parsing.")
    args = ap.parse_args()

    if args.fetch:
        subprocess.run([sys.executable, str(RHEA_CACHE / "fetch_rhea_and_kegg.py")], check=True)
        subprocess.run([sys.executable, str(RHEA_CACHE / "fetch_rhea_xrefs_sparql.py")], check=True)
        subprocess.run([sys.executable, str(RHEA_CACHE / "fetch_rhea_participants_sparql.py")], check=True)

    d39_genes = json.loads((DATA_DIR / "d39_genes.json").read_text(encoding="utf-8"))
    existing_rxns = json.loads((DATA_DIR / "d39_reactions.json").read_text(encoding="utf-8"))
    cpd_primary_name, chebi_to_cpd, norm_name_to_cpd = load_compound_dictionaries()

    protein_locus_map, rhea_reactions, non_rhea_reactions, biocyc_proteins, uniprot_full_ecs = harvest_uniprot_and_rhea(
        d39_genes, existing_rxns, cpd_primary_name, chebi_to_cpd, norm_name_to_cpd
    )

    ec_rescued = rescue_ec_linked_kegg_reactions(
        d39_genes, existing_rxns, rhea_reactions, uniprot_full_ecs, cpd_primary_name
    )

    pts_operons, abc_operons, transport_reactions, kgml_coverage = build_pts_and_abc_systems(
        d39_genes, cpd_primary_name
    )

    new_compounds = collect_new_compounds(
        rhea_reactions, ec_rescued, transport_reactions, cpd_primary_name
    )

    # Compute rich summary metrics
    mapped_proteins = sum(1 for p in protein_locus_map.values() if p["loci"])
    proteins_with_rhea = sum(1 for p in protein_locus_map.values() if p["rhea_ids"])
    rhea_with_kegg = sum(1 for r in rhea_reactions.values() if r["xrefs"]["kegg"])
    rhea_with_metacyc = sum(1 for r in rhea_reactions.values() if r["xrefs"]["metacyc"])
    total_metacyc_rxn_ids = len({m for r in rhea_reactions.values() for m in r["xrefs"]["metacyc"]})
    total_kegg_from_rhea = len({k for r in rhea_reactions.values() for k in r["xrefs"]["kegg"]})
    rhea_novel_vs_baseline = sum(1 for r in rhea_reactions.values() if not r["in_baseline_d39_reactions"])
    rhea_transport_cnt = sum(1 for r in rhea_reactions.values() if r["is_transport"])

    ec_from_kegg_link = sum(1 for r in ec_rescued.values() if r["ec_rescue_provenance"] == "kegg_link_ec_spd")
    ec_from_uniprot_only = sum(1 for r in ec_rescued.values() if r["ec_rescue_provenance"] == "uniprot_full_ec")
    ec_rhea_confirmed = sum(1 for r in ec_rescued.values() if r["rhea_confirmed"])
    ec_specific_or_pw = sum(
        1 for r in ec_rescued.values() if r["ec_specificity"] in ("rhea_uniprot_confirmed", "d39_pathway_or_specific_ec")
    )

    pts_rxn_cnt = sum(1 for r in transport_reactions.values() if r["transport_class"] == "PTS")
    abc_rxn_cnt = sum(1 for r in transport_reactions.values() if r["transport_class"] == "ABC")

    summary_counts = {
        "uniprot_total_proteins": len(protein_locus_map),
        "uniprot_mapped_to_spd": mapped_proteins,
        "uniprot_unmapped_proteins": len(protein_locus_map) - mapped_proteins,
        "uniprot_proteins_with_rhea_reactions": proteins_with_rhea,
        "uniprot_unique_rhea_master_reactions": len(rhea_reactions),
        "uniprot_rhea_transport_reactions": rhea_transport_cnt,
        "uniprot_non_rhea_catalytic_reactions": len(non_rhea_reactions),
        "rhea_reactions_with_kegg_xref": rhea_with_kegg,
        "rhea_unique_kegg_reaction_ids": total_kegg_from_rhea,
        "rhea_reactions_with_metacyc_xref": rhea_with_metacyc,
        "rhea_unique_metacyc_reaction_ids": total_metacyc_rxn_ids,
        "uniprot_biocyc_spne373153_proteins": len(biocyc_proteins),
        "rhea_novel_not_in_baseline_d39_reactions": rhea_novel_vs_baseline,
        "ec_rescued_kegg_reactions_total": len(ec_rescued),
        "ec_rescued_from_kegg_link_ec_spd": ec_from_kegg_link,
        "ec_rescued_from_uniprot_full_ec_only": ec_from_uniprot_only,
        "ec_rescued_rhea_confirmed": ec_rhea_confirmed,
        "ec_rescued_specific_or_d39_pathway": ec_specific_or_pw,
        "pts_operons_count": len(pts_operons),
        "pts_transport_reactions_count": pts_rxn_cnt,
        "abc_operons_count": len(abc_operons),
        "abc_transport_reactions_count": abc_rxn_cnt,
        "total_transport_operons_count": len(pts_operons) + len(abc_operons),
        "total_transport_reactions_count": len(transport_reactions),
        "new_compounds_discovered": len(new_compounds),
    }

    payload = {
        "meta": {
            "organism": "Streptococcus pneumoniae D39 (serotype 2)",
            "proteome_id": "UP000001452",
            "kegg_org": "spd",
            "genome_accessions": ["CP000410.1", "NC_008533.2"],
            "sources": [
                "UniProtKB Proteome UP000001452 (data/raw/uniprot/up000001452_page_01..04.json, 1,910 proteins)",
                "Rhea REST & SIB SPARQL (https://www.rhea-db.org / https://sparql.rhea-db.org/sparql)",
                "KEGG Enzyme-Reaction Join (data/raw/kegg/link_ec_spd.tsv x link_rn_ec.tsv + reaction flatfiles)",
                "KEGG KGML spd02010.xml (ABC transporters) & spd02060.xml (Phosphotransferase system PTS)",
            ],
            "rhea_tsv_exports": [
                "data/raw/multidb/rhea_cache/rhea2kegg_reaction.tsv",
                "data/raw/multidb/rhea_cache/rhea2metacyc.tsv",
                "data/raw/multidb/rhea_cache/rhea2ec.tsv",
                "data/raw/multidb/rhea_cache/rhea-directions.tsv",
            ],
        },
        "summary_counts": summary_counts,
        "kgml_transport_coverage": kgml_coverage,
        "rhea_reactions": rhea_reactions,
        "uniprot_non_rhea_reactions": non_rhea_reactions,
        "ec_rescued_kegg_reactions": ec_rescued,
        "transport_operons": {
            "pts_operons": pts_operons,
            "abc_operons": abc_operons,
        },
        "transport_reactions": transport_reactions,
        "new_compounds": new_compounds,
        "protein_locus_map": protein_locus_map,
    }

    MULTIDB_DIR.mkdir(parents=True, exist_ok=True)
    out_path = MULTIDB_DIR / "rhea_uniprot_d39.json"
    out_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")

    print("=== D39 UniProt + Rhea + EC-Rescue + ABC/PTS Harvest Complete ===")
    for k, v in summary_counts.items():
        print(f"  {k}: {v}")
    print(f"  spd02060 unassigned KGML loci: {kgml_coverage['spd02060']['unassigned_kgml_loci']}")
    print(f"  spd02010 unassigned KGML loci: {kgml_coverage['spd02010']['unassigned_kgml_loci']}")
    print(f"Saved: {out_path} ({out_path.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
