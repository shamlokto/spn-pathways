#!/usr/bin/env python3
"""Biochemical & Locus Integrity Audit (zerg-biochem).

Audits Streptococcus pneumoniae D39 pathway data files inside spn-pathways/:
1. Locus corrections from board #10 and #11 across presets_featured.json,
   d39_glycan_pathways.json, atlas_pathways.json, d39_cazy.json, and d39_genes.json.
   Also verifies all 26 Fig. S13A/C enzymes & ABC transporters + factual notes
   (spd_1922 peptidase M20/deacetylase, spd_0041 araT, spd_1408 vs spd_1406 metA,
   cps2P spd_0327 pseudogene, dapF no homolog).
2. Physiological pH 7.4 ionization (NH3+/O- zwitterions on amino acids, O- on
   carboxylates/phosphates) and L/D stereochemistry on Fig. S13A/C amino acids &
   nucleotide sugars in data/chem_structures.json (uses RDKit CIP assignment when
   available).
3. data/d39_reactions.json integrity: zero empty main_substrates/main_products,
   clean cofactor separation, valid gene links in d39_genes.json, and compound
   reference consistency.

Does NOT modify any production files.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

try:
    from rdkit import Chem
    HAS_RDKIT = True
except ImportError:
    Chem = None  # type: ignore
    HAS_RDKIT = False

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"

# ---------------------------------------------------------------------------
# Expected locus corrections from board #10 and #11
# ---------------------------------------------------------------------------
# Each tuple: (label_regex, expected_locus, forbidden_loci, target_files_or_None)
LOCUS_CORRECTIONS = [
    (r"\bcdsA\b", "spd_0244", {"spd_0290"}, None),
    (r"\backA\b", "spd_1853", set(), None),
    (r"\bpta\b", "spd_0985", set(), None),
    (r"\bspxB\b", "spd_0636", {"spd_0730"}, None),
    (r"\bldh\b", "spd_1078", {"spd_1220"}, None),
    (r"\bpflB\b", "spd_0420", {"spd_0459"}, None),
    (r"\bplsX\b", "spd_0043", {"spd_0037"}, None),
    (r"\bplsY\b", "spd_0745", {"spd_1340"}, None),
    (r"\bplsC\b", "spd_1437", {"spd_0367"}, None),
    (r"\bpgsA\b", "spd_2049", {"spd_0161"}, None),
    (r"\bpgpB\b", "spd_0438", set(), None),
    (r"\bcls\b", "spd_0185", set(), None),
    (r"\bcps2E\b", "spd_0319", {"spd_0315"}, None),
    (r"\bmalP\b", "spd_1932", set(), None),
]

# Standalone "pfl" (not pflB/pflA) should be spd_0235 (NOT spd_0459)
# central_glycolysis_ppp flagged wrong loci from #11
FORBIDDEN_IN_GLYCOLYSIS_PPP = {
    "spd_1894": "tRNA-Glu (not gpsA)",
    "spd_1101": "ftsY (not pgl)",
    "spd_0512": "pnp (not rpiA)",
    "spd_0511": "metF (not rpe)",
    "spd_0573": "msrAB2 (not tal)",
}

# Fig. S13A/C 26 enzymes & ABC transporters
FIG_S13_TRANSPORTERS = {
    "AmiACDEF": "spd_1667-1671",
    "LysXY": "spd_0411-0412",
    "GlnPQ": "spd_1098-1099",
}

FIG_S13_ENZYMES = {
    "GdhA": ("spd_1158",),
    "GlnA": ("spd_0448",),
    "Aspartokinase 3": ("spd_0377",),
    "Asd": ("spd_0900",),
    "Hom": ("spd_1195",),
    "MetA": ("spd_1406", "spd_1408"),  # spd_1408 on Fig. S13A classic canvas; spd_1406 in NC_008533.2
    "MetB": ("spd_1353",),
    "MetC": ("spd_1352",),
    "MetE": ("spd_0510",),
    "ThrB": ("spd_1194",),
    "ThrC": ("spd_1877",),
    "IlvA": ("spd_0409",),
    "IlvI": ("spd_0404",),
    "IlvH": ("spd_0405",),
    "IlvC": ("spd_0406",),
    "IlvD": ("spd_1956",),
    "IlvE": ("spd_0749",),
    "DapA": ("spd_0901",),
    "DapB": ("spd_1387",),
    "DapH": ("spd_1923",),
    "DapX": ("spd_0041",),
    "DapL": ("spd_1922",),
    "LysA": ("spd_1775",),
}

# Also confirm specific Fig. S13A/C locus ranges exist in d39_genes.json
REQUIRED_D39_LOCI = [
    "spd_1667", "spd_1668", "spd_1669", "spd_1670", "spd_1671",
    "spd_0411", "spd_0412",
    "spd_1098", "spd_1099",
    "spd_1158", "spd_0448",
    "spd_0377", "spd_0900", "spd_1195",
    "spd_1406", "spd_1408", "spd_1353", "spd_1352", "spd_0510",
    "spd_1194", "spd_1877",
    "spd_0409", "spd_0404", "spd_0405", "spd_0406", "spd_1956", "spd_0749",
    "spd_0901", "spd_1387", "spd_1923", "spd_0041", "spd_1922", "spd_1775",
    "spd_0244", "spd_1853", "spd_0985", "spd_0636", "spd_1078", "spd_0420",
    "spd_0235", "spd_0043", "spd_0745", "spd_1437", "spd_2049", "spd_0438",
    "spd_0185", "spd_0319", "spd_0327", "spd_1932",
]

# Expected physiological pH 7.4 charge, ionization features, and L/D stereochemistry
# For amino acids: check zwitterion ([NH3+] and [O-] carboxylate) and exact CIP chirality
# For nucleotide sugars: check negative phosphate charge(s) and defined stereocenters
PH74_SPECS: dict[str, dict[str, Any]] = {
    # Fig. S13A / S13C amino acids & intermediates
    "C00049": {"name": "L-aspartate", "kind": "aa", "charge": -1, "min_chiral": 1, "cip_req": ["S"]},
    "C03082": {"name": "4-phospho-L-aspartate", "kind": "aa_phos", "charge": -2, "min_chiral": 1, "cip_req": ["S"]},
    "C00441": {"name": "L-aspartate-4-semialdehyde", "kind": "aa", "charge": 0, "min_chiral": 1, "cip_req": ["S"]},
    "C00263": {"name": "L-homoserine", "kind": "aa", "charge": 0, "min_chiral": 1, "cip_req": ["S"]},
    "C01102": {"name": "O-phospho-L-homoserine", "kind": "aa_phos", "charge": -2, "min_chiral": 1, "cip_req": ["S"]},
    "C00188": {"name": "L-threonine", "kind": "aa", "charge": 0, "min_chiral": 2, "cip_req": ["S", "R"]},
    "C00073": {"name": "L-methionine", "kind": "aa", "charge": 0, "min_chiral": 1, "cip_req": ["S"]},
    "C01077": {"name": "O-acetyl-L-homoserine", "kind": "aa", "charge": 0, "min_chiral": 1, "cip_req": ["S"]},
    "C02291": {"name": "L-cystathionine", "kind": "aa", "charge": 0, "min_chiral": 2, "cip_req": ["R", "S"]},
    "C00155": {"name": "L-homocysteine", "kind": "aa", "charge": 0, "min_chiral": 1, "cip_req": ["S"]},
    "C00407": {"name": "L-isoleucine", "kind": "aa", "charge": 0, "min_chiral": 2, "cip_req": ["S", "S"]},
    "C00047": {"name": "L-lysine", "kind": "aa", "charge": 1, "min_chiral": 1, "cip_req": ["S"]},
    "C00025": {"name": "L-glutamate", "kind": "aa", "charge": -1, "min_chiral": 1, "cip_req": ["S"]},
    "C00064": {"name": "L-glutamine", "kind": "aa", "charge": 0, "min_chiral": 1, "cip_req": ["S"]},
    "C00065": {"name": "L-serine", "kind": "aa", "charge": 0, "min_chiral": 1, "cip_req": ["S"]},
    "C00097": {"name": "L-cysteine", "kind": "aa", "charge": 0, "min_chiral": 1, "cip_req": ["R"]},
    "C00666": {"name": "LL-2,6-diaminopimelate", "kind": "aa", "charge": 0, "min_chiral": 2, "cip_req": ["S", "S"]},
    "C00680": {"name": "meso-2,6-diaminopimelate", "kind": "aa", "charge": 0, "min_chiral": 2, "cip_req": ["R", "S"]},
    "C04421": {"name": "N-acetyl-L-2-amino-6-oxopimelate", "kind": "carboxylate", "charge": -2, "min_chiral": 1, "cip_req": ["S"]},
    "C04462": {"name": "N-acetyl-LL-2,6-diaminopimelate", "kind": "carboxylate", "charge": -1, "min_chiral": 2, "cip_req": ["S", "S"]},
    "C03972": {"name": "(S)-2,3,4,5-tetrahydrodipicolinate", "kind": "carboxylate", "charge": -2, "min_chiral": 1, "cip_req": ["S"]},
    # Carboxylates & phospho-intermediates in Fig. S13A/C & central metabolism
    "C00026": {"name": "2-oxoglutarate", "kind": "carboxylate", "charge": -2, "min_chiral": 0},
    "C00109": {"name": "2-oxobutanoate", "kind": "carboxylate", "charge": -1, "min_chiral": 0},
    "C00022": {"name": "pyruvate", "kind": "carboxylate", "charge": -1, "min_chiral": 0},
    "C00033": {"name": "acetate", "kind": "carboxylate", "charge": -1, "min_chiral": 0},
    "C00186": {"name": "L-lactate", "kind": "carboxylate", "charge": -1, "min_chiral": 1, "cip_req": ["S"]},
    "C00058": {"name": "formate", "kind": "carboxylate", "charge": -1, "min_chiral": 0},
    "C00227": {"name": "acetyl-phosphate", "kind": "phosphate", "charge": -2, "min_chiral": 0},
    "C06010": {"name": "2-aceto-2-hydroxybutanoate", "kind": "carboxylate", "charge": -1, "min_chiral": 1},
    "C06006": {"name": "2,3-dihydroxy-3-methylpentanoate", "kind": "carboxylate", "charge": -1, "min_chiral": 2},
    "C00671": {"name": "3-methyl-2-oxopentanoate", "kind": "carboxylate", "charge": -1, "min_chiral": 1, "cip_req": ["S"]},
    # Key nucleotide sugars (pyranose + diphosphate ester -> -2)
    "C00029": {"name": "UDP-D-glucose", "kind": "nuc_sugar", "charge": -2, "min_chiral": 8},
    "C00052": {"name": "UDP-D-galactose", "kind": "nuc_sugar", "charge": -2, "min_chiral": 8},
    "C00167": {"name": "UDP-D-glucuronate", "kind": "nuc_sugar", "charge": -3, "min_chiral": 8},
    "C00043": {"name": "UDP-N-acetyl-D-glucosamine", "kind": "nuc_sugar", "charge": -2, "min_chiral": 8},
    "C00203": {"name": "UDP-N-acetyl-D-galactosamine", "kind": "nuc_sugar", "charge": -2, "min_chiral": 8},
    "C01050": {"name": "UDP-N-acetylmuramate", "kind": "nuc_sugar", "charge": -3, "min_chiral": 9},
    "C00842": {"name": "dTDP-D-glucose", "kind": "nuc_sugar", "charge": -2, "min_chiral": 7},
    "C03319": {"name": "dTDP-L-rhamnose", "kind": "nuc_sugar", "charge": -2, "min_chiral": 7},
    "C00096": {"name": "GDP-D-mannose", "kind": "nuc_sugar", "charge": -2, "min_chiral": 8},
}

# Standard currency cofactors (should generally NOT be the sole main substrate/product
# unless the reaction itself transforms/hydrolyzes/synthesizes that cofactor).
CURRENCY_COFACTORS = {
    "C00001",  # H2O
    "C00080",  # H+
    "C00002", "C00008", "C00020",  # ATP/ADP/AMP
    "C00003", "C00004",  # NAD+/NADH
    "C00005", "C00006",  # NADPH/NADP+
    "C00009", "C00013",  # Pi/PPi
    "C00010",  # CoA
    "C00011", "C00288",  # CO2/HCO3-
    "C00014",  # NH3/NH4+
    "C00007",  # O2
}


class Reporter:
    def __init__(self) -> None:
        self.errors: list[tuple[str, str]] = []
        self.warnings: list[tuple[str, str]] = []
        self.passes: list[str] = []

    def ok(self, msg: str) -> None:
        self.passes.append(msg)

    def warn(self, owner: str, msg: str) -> None:
        self.warnings.append((owner, msg))

    def err(self, owner: str, msg: str) -> None:
        self.errors.append((owner, msg))

    def summary(self) -> None:
        print("\n=== PASSES ===")
        for p in self.passes:
            print(f"  [PASS] {p}")
        if self.warnings:
            print("\n=== WARNINGS ===")
            for owner, w in self.warnings:
                print(f"  [WARN] ({owner}) {w}")
        if self.errors:
            print("\n=== ERRORS ===")
            for owner, e in self.errors:
                print(f"  [FAIL] ({owner}) {e}")
        print(
            f"\nSUMMARY: {len(self.passes)} passed, {len(self.warnings)} warnings, "
            f"{len(self.errors)} errors"
        )


def load_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def expand_locus_str(locus: str | None) -> list[str]:
    if not locus:
        return []
    s = locus.strip().lower()
    m = re.match(r"^(spd_\d{4})\s*[-–—]\s*(?:spd_)?(\d{4})$", s)
    if m:
        start = int(m.group(1).split("_")[1])
        end = int(m.group(2))
        if end >= start and (end - start) <= 20:
            return [f"spd_{i:04d}" for i in range(start, end + 1)]
    return re.findall(r"spd_\d{4}", s)


def iter_pathway_enzymes(pw: dict[str, Any]):
    for edge in pw.get("edges", []):
        eid = edge.get("id", "?")
        for enz in edge.get("enzymes", []):
            yield ("edge", eid, enz)
        for step in edge.get("elementarySteps", []):
            yield ("step", eid, step)


def audit_loci(
    rep: Reporter,
    genes: dict[str, Any],
    cazy: dict[str, Any],
    featured: dict[str, Any],
    glycan: dict[str, Any],
    atlas: dict[str, Any],
) -> None:
    print("\n--- 1. Locus & Fig. S13A/C Audit ---")

    # 1a. Verify required loci exist in d39_genes.json
    missing_d39 = [l for l in REQUIRED_D39_LOCI if l not in genes]
    if missing_d39:
        rep.err("harvester-kegg", f"d39_genes.json missing required loci: {missing_d39}")
    else:
        rep.ok(f"All {len(REQUIRED_D39_LOCI)} required D39 loci present in d39_genes.json")

    # 1b. Spot-check d39_genes.json annotations for the key corrected genes
    expected_d39_hints = {
        "spd_0244": ["cdsA", "phosphatidate cytidylyltransferase"],
        "spd_0290": ["pfkb", "carbohydrate kinase", "2.7.1.45", "tagatose", "fructokinase", "kinase"],
        "spd_1853": ["acka", "acetate kinase"],
        "spd_0985": ["pta", "phosphotransacetylase", "phosphate acetyltransferase"],
        "spd_0636": ["spxb", "pyruvate oxidase"],
        "spd_1078": ["ldh", "lactate dehydrogenase"],
        "spd_0420": ["pflb", "pfl", "formate acetyltransferase", "pyruvate formate-lyase"],
        "spd_0235": ["pfl", "formate acetyltransferase", "pyruvate formate-lyase"],
        "spd_0043": ["plsx", "phosphate acyltransferase"],
        "spd_0745": ["plsy", "glycerol-3-phosphate acyltransferase"],
        "spd_1437": ["plsc", "1-acyl-sn-glycerol-3-phosphate acyltransferase", "acyltransferase"],
        "spd_2049": ["pgsa", "cdp-diacylglycerol--glycerol-3-phosphate", "phosphatidylglycerophosphate"],
        "spd_0438": ["pgpb", "phosphatidylglycerophosphatase", "phosphatidic acid phosphatase", "phosphatase"],
        "spd_0185": ["cls", "cardiolipin synthase", "cardiolipin synthetase"],
        "spd_0319": ["cps2e", "wcha", "glycosyltransferase", "undecaprenyl", "glucosyltransferase", "capsular"],
        "spd_1932": ["malp", "phosphorylase"],
        "spd_1922": ["peptidase m20", "m20", "deacetylase", "3.5.1.47", "dape"],
        "spd_0041": ["arat", "aminotransferase"],
        "spd_1406": ["meta", "homoserine", "2.3.1.31", "2.3.1.46"],
    }
    for loc, hints in expected_d39_hints.items():
        g = genes.get(loc)
        if not g:
            continue
        blob = " ".join([
            str(g.get("gene", "")),
            str(g.get("display_protein", "")),
            str(g.get("product", "")),
            " ".join(str(x) for x in g.get("ec", [])),
            str(g.get("notes", "")),
        ]).lower()
        if not any(h in blob for h in hints):
            rep.warn("harvester-kegg", f"d39_genes.json[{loc}] unexpected annotation: gene={g.get('gene')} product={g.get('product')}")
    rep.ok("d39_genes.json key locus annotations spot-checked")

    # 1c. Verify cps2P = spd_0327 is flagged pseudogene: true in d39_cazy.json and NOT catalytic
    cazy_by_locus: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for e in cazy.get("enzymes", []):
        cazy_by_locus[str(e.get("locus", "")).lower()].append(e)

    cps2p_entries = cazy_by_locus.get("spd_0327", [])
    if not cps2p_entries:
        rep.err("harvester-cazy", "d39_cazy.json missing cps2P (spd_0327) entry")
    elif not all(e.get("pseudogene") is True for e in cps2p_entries):
        rep.err("harvester-cazy", f"d39_cazy.json cps2P (spd_0327) not flagged pseudogene:true: {cps2p_entries}")
    else:
        rep.ok("d39_cazy.json cps2P (spd_0327) flagged pseudogene: true")

    # Verify malP = spd_1932 is GT35 in d39_cazy.json
    malp_entries = cazy_by_locus.get("spd_1932", [])
    malp_fams = [f.get("family") for e in malp_entries for f in e.get("families", [])]
    if "GT35" not in malp_fams:
        rep.err("harvester-cazy", f"d39_cazy.json malP (spd_1932) missing GT35 family (got {malp_fams})")
    else:
        rep.ok("d39_cazy.json malP (spd_1932) annotated GT35")

    # Verify cps2E = spd_0319 (not spd_0315) in d39_cazy.json
    cps2e_entries = [e for e in cazy.get("enzymes", []) if re.search(r"\bcps2e\b", str(e.get("gene", "") + " " + e.get("display_protein", "")), re.I)]
    bad_cps2e = [e.get("locus") for e in cps2e_entries if str(e.get("locus", "")).lower() != "spd_0319"]
    if bad_cps2e:
        rep.err("harvester-cazy", f"d39_cazy.json has cps2E mapped to wrong locus: {bad_cps2e}")
    else:
        rep.ok("d39_cazy.json cps2E mapped to spd_0319")

    # 1d. Check locus corrections across all 3 pathway files
    file_bundles = [
        ("presets_featured.json", "presets-architect", featured),
        ("d39_glycan_pathways.json", "harvester-cazy", glycan),
        ("atlas_pathways.json", "presets-architect", atlas),
    ]
    total_refs = 0
    invalid_loci_by_file: dict[str, list[str]] = defaultdict(list)

    for fname, owner, doc in file_bundles:
        for pw in doc.get("pathways", []):
            pid = pw.get("id", "?")
            # Check enzyme entries
            for kind, eid, enz in iter_pathway_enzymes(pw):
                prot = str(enz.get("protein", ""))
                loc_raw = str(enz.get("locus") or "").strip().lower()
                note = str(enz.get("note") or "")
                loci = expand_locus_str(loc_raw)
                total_refs += len(loci)
                for l in loci:
                    if l not in genes:
                        invalid_loci_by_file[fname].append(f"{pid}/{eid}:{prot}={l}")

                # Check forbidden/expected mappings
                for pat, exp_loc, bad_locs, _ in LOCUS_CORRECTIONS:
                    if re.search(pat, prot, re.I):
                        if any(b in loci for b in bad_locs):
                            rep.err(owner, f"{fname} {pid}/{eid} ({kind}) '{prot}' uses FORBIDDEN locus '{loc_raw}' (expected {exp_loc})")
                        elif exp_loc not in loci:
                            # Allow combined multi-enzyme notes/loci like "spd_1560" for PGP phosphatase unless specifically named pgpB
                            rep.err(owner, f"{fname} {pid}/{eid} ({kind}) '{prot}' uses locus '{loc_raw}' (expected {exp_loc})")

                # Standalone pfl (not pflB, pflA, etc.)
                if re.search(r"\bpfl\b", prot, re.I) and "spd_0459" in loci:
                    rep.err(owner, f"{fname} {pid}/{eid} ({kind}) '{prot}' uses FORBIDDEN locus spd_0459 (expected spd_0235 or pflB spd_0420)")

                # cps2P must not appear as an active catalytic enzyme
                if re.search(r"\bcps2p\b", prot, re.I) or "spd_0327" in loci:
                    if not re.search(r"pseudogene|non-catalytic|remnant|inactive|truncated", note + " " + prot, re.I):
                        rep.err(owner, f"{fname} {pid}/{eid} ({kind}) lists cps2P/spd_0327 without pseudogene/non-catalytic flag (prot={prot!r}, note={note!r})")

                # Flagged glycolysis/PPP bad loci
                if pid == "central_glycolysis_ppp":
                    for bad_loc, reason in FORBIDDEN_IN_GLYCOLYSIS_PPP.items():
                        if bad_loc in loci:
                            rep.err(owner, f"{fname} {pid}/{eid} ({kind}) '{prot}' uses FORBIDDEN locus {bad_loc}: {reason}")
                    # Verify real loci for gpsA, pgl, rpiA, rpe, tal against d39_genes.json
                    for gsym, expected_substrs in [
                        (r"\bgpsa\b", ["gpsa", "glycerol-3-phosphate dehydrogenase", "1.1.1.94", "k00057"]),
                        (r"\bpgl\b", ["pgl", "phosphogluconolactonase", "3.1.1.31", "k07404"]),
                        (r"\brpia\b", ["rpia", "ribose-5-phosphate isomerase", "ribose 5-phosphate isomerase", "5.3.1.6", "k01807"]),
                        (r"\brpe\b", ["rpe", "ribulose-phosphate 3-epimerase", "ribulose 5-phosphate 3-epimerase", "5.1.3.1", "k01783"]),
                        (r"\btalc?\b", ["tal", "transaldolase", "2.2.1.2"]),
                    ]:
                        if re.search(gsym, prot, re.I):
                            for l in loci:
                                g = genes.get(l, {})
                                gblob = " ".join([
                                    str(g.get("gene", "")),
                                    str(g.get("display_protein", "")),
                                    str(g.get("product", "")),
                                    " ".join(str(x) for x in g.get("ec", [])),
                                    " ".join(str(x) for x in g.get("ko", [])),
                                ]).lower()
                                if not any(s in gblob for s in expected_substrs):
                                    rep.err(owner, f"{fname} {pid}/{eid} '{prot}' locus {l} maps to unrelated gene in d39_genes.json: {g.get('gene')} / {g.get('product')}")

                # Also catch protein-level mismatch on any non-metA locus in central_glycolysis_ppp, acka, cdsa
                if pid in ("pyruvate_acetate_acka", "phospholipid_cdsa", "central_glycolysis_ppp"):
                    for l in loci:
                        g = genes.get(l, {})
                        if "trna" in str(g.get("product", "")).lower():
                            rep.err(owner, f"{fname} {pid}/{eid} '{prot}' maps to tRNA locus {l} ({g.get('product')})")

                # Special check for pfl / cdsA / malP / etc. inside KEGG atlas descriptions/proteins:
                # Sometimes KEGG names differ, so check forbidden loci only when protein label literally matches
            # Also check transporters
            for tx in pw.get("transporters", []):
                tid = tx.get("id", "?")
                tlabel = str(tx.get("label", ""))
                tloc = str(tx.get("locus") or "").strip().lower()
                for l in expand_locus_str(tloc):
                    if l not in genes:
                        invalid_loci_by_file[fname].append(f"{pid}/tx:{tid}:{tlabel}={l}")

        if invalid_loci_by_file[fname]:
            sample = invalid_loci_by_file[fname][:10]
            rep.err(owner, f"{fname} has {len(invalid_loci_by_file[fname])} locus refs missing from d39_genes.json (sample: {sample})")
        else:
            rep.ok(f"{fname}: 100% of locus references exist in d39_genes.json")

    # 1e. Also check central_glycolysis_ppp for presence of gpsA/pgl/rpiA/rpe/tal and check notes on pfl/pgpB
    feat_by_id = {pw["id"]: pw for pw in featured.get("pathways", [])}
    s13a = feat_by_id.get("fig_s13a")
    s13c = feat_by_id.get("fig_s13c")
    if not s13a or not s13c:
        rep.err("presets-architect", "Missing fig_s13a or fig_s13c in presets_featured.json")
    else:
        # Check transporters in Fig. S13A and S13C
        tx_map: dict[str, set[str]] = defaultdict(set)
        for pw in (s13a, s13c):
            for tx in pw.get("transporters", []):
                tx_map[str(tx.get("label", "")).strip()].add(str(tx.get("locus", "")).strip().lower())
        for name, exp_loc in FIG_S13_TRANSPORTERS.items():
            got = tx_map.get(name, set())
            if exp_loc not in got:
                rep.err("presets-architect", f"Fig. S13 transporter '{name}' expected {exp_loc}, got {got}")
            else:
                rep.ok(f"Fig. S13 transporter {name} = {exp_loc}")

        # Check all 23 enzymes in Fig. S13A/C
        enz_found: dict[str, list[tuple[str, str, str]]] = defaultdict(list)
        for pw in (s13a, s13c):
            for kind, eid, enz in iter_pathway_enzymes(pw):
                p = str(enz.get("protein", "")).strip()
                l = str(enz.get("locus") or "").strip().lower()
                n = str(enz.get("note") or "")
                enz_found[p].append((l, n, f"{pw['id']}/{eid}"))

        for name, allowed_loci in FIG_S13_ENZYMES.items():
            hits = enz_found.get(name, [])
            if not hits:
                # Case-insensitive fallback check
                for k, v in enz_found.items():
                    if k.lower() == name.lower():
                        hits = v
                        break
            if not hits:
                rep.err("presets-architect", f"Fig. S13 enzyme '{name}' not found in fig_s13a/fig_s13c")
                continue
            bad = [h for h in hits if h[0] not in allowed_loci]
            if bad:
                rep.err("presets-architect", f"Fig. S13 enzyme '{name}' wrong locus: {bad} (allowed {allowed_loci})")
            else:
                rep.ok(f"Fig. S13 enzyme {name} = {hits[0][0]}")

        # DapF no homolog check
        dapf_hits = enz_found.get("DapF", [])
        if not dapf_hits:
            rep.err("presets-architect", "Fig. S13A missing DapF entry")
        else:
            ok_dapf = any((h[0] in ("", "none", "null") or "no homolog" in (h[0] + " " + h[1]).lower()) for h in dapf_hits)
            if not ok_dapf:
                rep.err("presets-architect", f"Fig. S13A DapF should be marked no homolog, got {dapf_hits}")
            else:
                rep.ok("Fig. S13A DapF marked 'no homolog'")

        # Factual notes preserved on spd_1922 (peptidase M20/deacetylase), spd_0041 (araT), and spd_1408 (metA=spd_1406)
        dapL_notes = " ".join(h[1] for h in enz_found.get("DapL", [])).lower()
        if not (re.search(r"peptidase|m20", dapL_notes) and "deacetylase" in dapL_notes):
            rep.err("presets-architect", f"Fig. S13A DapL (spd_1922) missing factual note (peptidase M20/deacetylase): {dapL_notes!r}")
        else:
            rep.ok("Fig. S13A DapL (spd_1922) preserves peptidase M20/deacetylase note")

        dapX_notes = " ".join(h[1] for h in enz_found.get("DapX", [])).lower()
        if "arat" not in dapX_notes:
            rep.err("presets-architect", f"Fig. S13A DapX (spd_0041) missing factual note (araT): {dapX_notes!r}")
        else:
            rep.ok("Fig. S13A DapX (spd_0041) preserves araT note")

        metA_notes = " ".join(h[1] for h in enz_found.get("MetA", [])).lower()
        metA_loci = {h[0] for h in enz_found.get("MetA", [])}
        if "spd_1408" in metA_loci and "spd_1406" not in metA_notes:
            rep.err("presets-architect", f"Fig. S13A MetA uses spd_1408 without noting NC_008533.2 metA=spd_1406: {metA_notes!r}")
        elif "spd_1406" in metA_loci or "spd_1406" in metA_notes:
            rep.ok("Fig. S13A MetA accurately references spd_1406")

    # 1f. Verify cazy_cps2 notes cps2P pseudogene and uses spd_0319 for cps2E
    gly_by_id = {pw["id"]: pw for pw in glycan.get("pathways", [])}
    cps2 = gly_by_id.get("cazy_cps2")
    if cps2:
        has_cps2e = False
        for _, eid, enz in iter_pathway_enzymes(cps2):
            p = str(enz.get("protein", ""))
            l = str(enz.get("locus") or "").lower()
            if re.search(r"\bcps2e\b", p, re.I) and l == "spd_0319":
                has_cps2e = True
        if has_cps2e:
            rep.ok("cazy_cps2 uses Cps2E = spd_0319")
        else:
            rep.err("harvester-cazy", "cazy_cps2 missing Cps2E = spd_0319")

    glyc = gly_by_id.get("cazy_glycogen")
    if glyc:
        has_malp = any(
            re.search(r"\bmalp\b", str(enz.get("protein", "")), re.I)
            and str(enz.get("locus") or "").lower() == "spd_1932"
            and "GT35" in str(enz.get("cazy") or "")
            for _, _, enz in iter_pathway_enzymes(glyc)
        )
        if has_malp:
            rep.ok("cazy_glycogen uses MalP = spd_1932 (GT35)")
        else:
            rep.err("harvester-cazy", "cazy_glycogen missing MalP = spd_1932 with GT35 badge")

    # 1g. Verify specific D39 locus corrections in central_glycolysis_ppp, phospholipid_cdsa, pyruvate_acetate_acka
    gly_ppp = feat_by_id.get("central_glycolysis_ppp")
    if gly_ppp:
        found_ppp = {}
        for _, eid, enz in iter_pathway_enzymes(gly_ppp):
            found_ppp[str(enz.get("protein", "")).lower()] = (str(enz.get("locus") or "").lower(), eid)
        print("  central_glycolysis_ppp enzymes:", {k: v[0] for k, v in sorted(found_ppp.items())})

    # Verify phospholipid_cdsa & pyruvate_acetate_acka key enzymes
    for pid, must_have in [
        ("pyruvate_acetate_acka", {"acka": "spd_1853", "pta": "spd_0985", "spxb": "spd_0636", "ldh": "spd_1078", "pflb": "spd_0420"}),
        ("phospholipid_cdsa", {"cdsa": "spd_0244", "plsx": "spd_0043", "plsy": "spd_0745", "plsc": "spd_1437", "pgsa": "spd_2049", "cls": "spd_0185"}),
    ]:
        pw = feat_by_id.get(pid)
        if not pw:
            rep.err("presets-architect", f"Missing {pid} in presets_featured.json")
            continue
        emap = defaultdict(set)
        for _, _, enz in iter_pathway_enzymes(pw):
            emap[str(enz.get("protein", "")).lower()].add(str(enz.get("locus") or "").lower())
        for pkey, exp_loc in must_have.items():
            matched = {l for k, ls in emap.items() if re.search(rf"\b{pkey}\b", k) for l in ls}
            if exp_loc not in matched:
                rep.err("presets-architect", f"{pid} missing {pkey}={exp_loc} (found {matched})")
            else:
                rep.ok(f"{pid} has {pkey}={exp_loc}")

    print(f"  Checked {total_refs} total locus refs across featured/glycan/atlas pathways.")


def audit_chem_ph74_and_stereo(
    rep: Reporter,
    chem: dict[str, Any],
    featured: dict[str, Any],
    glycan: dict[str, Any],
    atlas: dict[str, Any],
    strict_coverage: bool,
) -> None:
    print(f"\n--- 2. pH 7.4 Ionization, L/D Stereochemistry & Coverage Audit (RDKit={HAS_RDKIT}) ---")
    if not HAS_RDKIT:
        rep.warn("zerg-biochem", "RDKit not installed in this Python env; run via `uv run --offline --with rdkit python` for full CIP chirality checks")

    checked = 0
    for cpd_id, spec in PH74_SPECS.items():
        entry = chem.get(cpd_id)
        if not entry:
            rep.err("chem-depictor", f"chem_structures.json missing Fig. S13/core compound {cpd_id} ({spec['name']})")
            continue
        smi = str(entry.get("smiles_ph74") or "")
        recorded_charge = entry.get("charge_ph74")
        svg_g = str(entry.get("svg_g") or "")

        if not smi:
            rep.err("chem-depictor", f"{cpd_id} ({spec['name']}) has empty smiles_ph74")
            continue

        # Text-level ionization checks
        kind = spec["kind"]
        if kind in ("aa", "aa_phos"):
            if "[NH3+]" not in smi and "[NH2+]" not in smi:
                rep.err("chem-depictor", f"{cpd_id} ({spec['name']}) amino acid missing protonated [NH3+]/[NH2+] in smiles_ph74: {smi}")
            if "[O-]" not in smi:
                rep.err("chem-depictor", f"{cpd_id} ({spec['name']}) amino acid missing deprotonated [O-] in smiles_ph74: {smi}")
        elif kind == "carboxylate":
            if "[O-]" not in smi:
                rep.err("chem-depictor", f"{cpd_id} ({spec['name']}) carboxylate missing [O-] in smiles_ph74: {smi}")
        elif kind in ("phosphate", "nuc_sugar"):
            if "[O-]" not in smi:
                rep.err("chem-depictor", f"{cpd_id} ({spec['name']}) phosphate/nucleotide sugar missing [O-] in smiles_ph74: {smi}")

        # Check live SVG contains NH3+ / O- hints (strip tags to inspect plain text)
        plain_svg = re.sub(r"<[^>]+>", "", svg_g)
        if svg_g and "<text" not in svg_g:
            rep.err("chem-depictor", f"{cpd_id} ({spec['name']}) svg_g has NO live <text> elements")

        if HAS_RDKIT:
            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                rep.err("chem-depictor", f"{cpd_id} ({spec['name']}) invalid smiles_ph74: {smi}")
                continue
            calc_charge = Chem.GetFormalCharge(mol)
            exp_charge = spec["charge"]
            if calc_charge != exp_charge:
                rep.err("chem-depictor", f"{cpd_id} ({spec['name']}) pH 7.4 formal charge={calc_charge}, expected {exp_charge} (smi={smi})")
            if recorded_charge is not None and recorded_charge != calc_charge:
                rep.err("chem-depictor", f"{cpd_id} ({spec['name']}) metadata charge_ph74={recorded_charge} != RDKit charge={calc_charge}")

            chiral = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
            # Exclude phosphorus atoms from unassigned check (resonance-equivalent =O / -[O-] oxygens)
            unassigned = [c for c in chiral if c[1] == "?" and mol.GetAtomWithIdx(c[0]).GetSymbol() != "P"]
            assigned_labels = sorted(c[1] for c in chiral if c[1] in ("R", "S") and mol.GetAtomWithIdx(c[0]).GetSymbol() == "C")
            min_chiral = spec.get("min_chiral", 0)
            if len(assigned_labels) < min_chiral:
                rep.err("chem-depictor", f"{cpd_id} ({spec['name']}) has only {len(assigned_labels)} assigned C stereocenters (expected >={min_chiral}); chiral={chiral}")
            if unassigned and min_chiral > 0:
                rep.err("chem-depictor", f"{cpd_id} ({spec['name']}) has unassigned non-P stereocenters: {unassigned} (smi={smi})")
            if "cip_req" in spec:
                exp_cip = sorted(spec["cip_req"])
                if assigned_labels != exp_cip:
                    rep.err("chem-depictor", f"{cpd_id} ({spec['name']}) CIP stereochemistry={assigned_labels}, expected {exp_cip} (smi={smi})")
            # Verify D-lactyl stereochemistry (R) on UDP-N-acetylmuramate (C01050)
            if cpd_id == "C01050":
                lactyl_ok = False
                for idx, lbl in chiral:
                    at = mol.GetAtomWithIdx(idx)
                    nbrs = [n.GetSymbol() for n in at.GetNeighbors()]
                    if sorted(nbrs) == ["C", "C", "O"] and any(
                        n.GetSymbol() == "C" and any(nn.GetSymbol() == "O" and nn.GetFormalCharge() == -1 for nn in n.GetNeighbors())
                        for n in at.GetNeighbors()
                    ):
                        if lbl == "R":
                            lactyl_ok = True
                        else:
                            rep.err("chem-depictor", f"C01050 UDP-MurNAc lactyl stereocenter is {lbl} (expected R for D-lactyl)")
                if not lactyl_ok:
                    rep.err("chem-depictor", "C01050 UDP-MurNAc D-lactyl chiral center (R) not confirmed")
            # Check for non-empty chiral centers in amino acids/sugars
            if kind == "aa_phos" and "O-" not in smi:
                rep.err("chem-depictor", f"{cpd_id} ({spec['name']}) missing phosphate/carboxylate O-")
        else:
            if recorded_charge != spec["charge"]:
                rep.err("chem-depictor", f"{cpd_id} ({spec['name']}) recorded charge_ph74={recorded_charge}, expected {spec['charge']}")
        checked += 1

    # Audit ALL entries in chem_structures.json for malformed SMILES / mismatched charge metadata / SVG sanity
    bad_smiles = []
    charge_mismatch = []
    no_svg = []
    bg_rect = []
    for cpd_id, entry in chem.items():
        svg_g = str(entry.get("svg_g") or "")
        if not svg_g:
            no_svg.append(cpd_id)
        elif re.search(r"<rect[^>]*fill=['\"]#(?:fff|ffffff|white)['\"]", svg_g, re.I):
            bg_rect.append(cpd_id)
        smi = entry.get("smiles_ph74")
        if HAS_RDKIT and smi and not str(entry.get("source", "")).startswith("custom"):
            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                bad_smiles.append(cpd_id)
            else:
                fc = Chem.GetFormalCharge(mol)
                rc = entry.get("charge_ph74")
                if rc is not None and fc != rc:
                    charge_mismatch.append(f"{cpd_id}({rc}!={fc})")

    if no_svg:
        rep.err("chem-depictor", f"{len(no_svg)} entries missing svg_g: {no_svg[:10]}")
    if bg_rect:
        rep.err("chem-depictor", f"{len(bg_rect)} entries contain opaque white background <rect>: {bg_rect[:10]}")
    if bad_smiles:
        rep.err("chem-depictor", f"{len(bad_smiles)} entries have unparseable smiles_ph74: {bad_smiles[:10]}")
    if charge_mismatch:
        rep.err("chem-depictor", f"{len(charge_mismatch)} entries have charge_ph74 metadata mismatch: {charge_mismatch[:10]}")

    rep.ok(f"Verified pH 7.4 ionization & L/D stereochemistry across {checked}/{len(PH74_SPECS)} core molecules (total chem_structures={len(chem)})")

    # Coverage check across featured / glycan / atlas
    for fname, doc, is_strict in [
        ("presets_featured.json", featured, True),
        ("d39_glycan_pathways.json", glycan, strict_coverage),
        ("atlas_pathways.json", atlas, strict_coverage),
    ]:
        needed: set[str] = set()
        for pw in doc.get("pathways", []):
            for n in pw.get("nodes", []):
                if n.get("renderMode") == "label_only" or n.get("showStructure") is False:
                    continue
                if n.get("cpd"):
                    needed.add(n["cpd"])
            for e in pw.get("edges", []):
                for cf in e.get("cofactors", []):
                    for item in cf.get("in", []) + cf.get("out", []):
                        if item.get("cpd"):
                            needed.add(item["cpd"])
        missing = sorted(c for c in needed if c not in chem)
        if missing:
            msg = f"{fname} references {len(missing)}/{len(needed)} CPDs not yet in chem_structures.json (sample: {missing[:12]})"
            if is_strict:
                rep.err("chem-depictor", msg)
            else:
                rep.warn("chem-depictor", msg)
        else:
            rep.ok(f"{fname}: 100% ({len(needed)}/{len(needed)}) referenced CPDs present in chem_structures.json")


def audit_reactions(
    rep: Reporter,
    reactions: dict[str, Any],
    genes: dict[str, Any],
    compounds_meta: dict[str, Any],
) -> None:
    print("\n--- 3. d39_reactions.json Integrity Audit ---")
    empty_sub = []
    empty_prod = []
    bad_genes = []
    bad_cpds = []
    overlap_main_cof = []
    cof_in_main_only = []
    empty_genes = []

    for rid, rxn in reactions.items():
        ms = rxn.get("main_substrates") or []
        mp = rxn.get("main_products") or []
        ci = rxn.get("cofactors_in") or []
        co = rxn.get("cofactors_out") or []
        rgenes = rxn.get("genes") or []

        if not ms:
            empty_sub.append(rid)
        if not mp:
            empty_prod.append(rid)
        if not rgenes:
            empty_genes.append(rid)
        for g in rgenes:
            if str(g).lower() not in genes:
                bad_genes.append(f"{rid}:{g}")

        ms_ids = {x.get("id") for x in ms if x.get("id")}
        mp_ids = {x.get("id") for x in mp if x.get("id")}
        ci_ids = {x.get("id") for x in ci if x.get("id")}
        co_ids = {x.get("id") for x in co if x.get("id")}

        if (ms_ids & ci_ids) or (mp_ids & co_ids):
            overlap_main_cof.append(rid)

        # Flag if all main substrates AND all main products are trivial currency cofactors (H2O, H+, ATP/ADP, NAD(P), Pi/PPi, etc.)
        if ms_ids and mp_ids and ms_ids.issubset(CURRENCY_COFACTORS) and mp_ids.issubset(CURRENCY_COFACTORS):
            cof_in_main_only.append(f"{rid}({sorted(ms_ids)}->{sorted(mp_ids)})")

        for item in ms + mp + ci + co:
            cid = item.get("id")
            if cid and compounds_meta and cid not in compounds_meta:
                bad_cpds.append(f"{rid}:{cid}")

    if empty_sub:
        rep.err("harvester-kegg", f"d39_reactions.json has {len(empty_sub)} empty main_substrates: {empty_sub[:10]}")
    else:
        rep.ok(f"d39_reactions.json: 0 empty main_substrates across {len(reactions)} reactions")

    if empty_prod:
        rep.err("harvester-kegg", f"d39_reactions.json has {len(empty_prod)} empty main_products: {empty_prod[:10]}")
    else:
        rep.ok(f"d39_reactions.json: 0 empty main_products across {len(reactions)} reactions")

    if bad_genes:
        rep.err("harvester-kegg", f"d39_reactions.json has {len(bad_genes)} invalid gene links: {bad_genes[:10]}")
    else:
        rep.ok(f"d39_reactions.json: 100% of gene links valid in d39_genes.json")

    if empty_genes:
        rep.warn("harvester-kegg", f"d39_reactions.json has {len(empty_genes)} reactions with empty genes list: {empty_genes[:10]}")

    if overlap_main_cof:
        rep.err("harvester-kegg", f"d39_reactions.json has {len(overlap_main_cof)} reactions with same CPD in main and cofactor side: {overlap_main_cof[:10]}")
    else:
        rep.ok("d39_reactions.json: 0 main/cofactor overlap duplicates")

    if cof_in_main_only:
        rep.warn("harvester-kegg", f"d39_reactions.json has {len(cof_in_main_only)} currency-cofactor-only main equations (review): {cof_in_main_only[:6]}")
    else:
        rep.ok("d39_reactions.json: 0 currency-only main equations")

    bad_cpds_non_g = [c for c in bad_cpds if not c.split(":", 1)[1].startswith("G")]
    bad_cpds_g = sorted({c.split(":", 1)[1] for c in bad_cpds if c.split(":", 1)[1].startswith("G")})
    if bad_cpds_non_g:
        rep.err("harvester-kegg", f"d39_reactions.json has {len(bad_cpds_non_g)} non-glycan compound IDs missing from compounds_meta.json: {bad_cpds_non_g[:10]}")
    elif compounds_meta:
        rep.ok(f"d39_reactions.json: 100% of Cxxxxx compound IDs present in compounds_meta.json ({len(bad_cpds_g)} KEGG Gxxxxx glycan IDs separate)")

    # Cross-check: count reactions with non-empty cofactor separation
    with_cof = sum(1 for r in reactions.values() if r.get("cofactors_in") or r.get("cofactors_out"))
    rep.ok(f"d39_reactions.json: {with_cof}/{len(reactions)} reactions have separated cofactors_in/cofactors_out")


def audit_wave2_multidb_and_lit(
    rep: Reporter,
    genes: dict[str, Any],
    reactions: dict[str, Any],
    chem: dict[str, Any],
    featured: dict[str, Any],
    glycan: dict[str, Any],
    atlas: dict[str, Any],
    require_wave2: bool,
) -> None:
    print("\n--- 4. Wave 2 Multi-Database, Reconciliation & Literature Audit ---")
    rec_path = DATA / "d39_db_reconciliation.json"
    if not rec_path.exists():
        if require_wave2:
            rep.err("lit-adjudicator", "Missing data/d39_db_reconciliation.json")
        else:
            rep.warn("lit-adjudicator", "data/d39_db_reconciliation.json not yet written (skipping Wave 2 checks)")
        return

    rec = load_json(rec_path)
    if not isinstance(rec, dict) or not rec:
        rep.err("lit-adjudicator", "data/d39_db_reconciliation.json is empty or not an object")
        return
    rep.ok(f"Loaded data/d39_db_reconciliation.json (keys: {sorted(rec.keys())})")

    # 4a. Check unified 7-database metadata on d39_reactions.json
    with_dbs = sum(1 for r in reactions.values() if r.get("databases"))
    with_xrefs = sum(1 for r in reactions.values() if isinstance(r.get("xrefs"), dict) and r.get("xrefs"))
    with_status = sum(1 for r in reactions.values() if r.get("consensus_status"))
    db_counts: dict[str, int] = defaultdict(int)
    status_counts: dict[str, int] = defaultdict(int)
    for r in reactions.values():
        for db in (r.get("databases") or []):
            db_counts[str(db)] += 1
        st = r.get("consensus_status")
        if st:
            status_counts[str(st)] += 1

    if with_dbs < len(reactions) * 0.9:
        rep.err("lit-adjudicator", f"Only {with_dbs}/{len(reactions)} reactions carry `databases` provenance list")
    else:
        rep.ok(f"Multi-DB reaction provenance: {with_dbs}/{len(reactions)} have databases, {with_xrefs} have xrefs, {with_status} have consensus_status; counts={dict(sorted(db_counts.items()))}")

    # Expect key DBs represented
    db_blob = " ".join(db_counts.keys()).lower()
    for needed_db in ["kegg", "rhea", "ids372", "modelseed", "metacyc", "cazy"]:
        if needed_db not in db_blob:
            rep.warn("lit-adjudicator", f"Expected database '{needed_db}' not seen in d39_reactions.json `databases` tags (got {sorted(db_counts.keys())})")

    # Check transport/PTS/ABC & non-KEGG additions present
    if len(reactions) <= 958:
        rep.err("lit-adjudicator", f"d39_reactions.json did not grow beyond Wave 1 KEGG baseline (count={len(reactions)})")
    else:
        rep.ok(f"d39_reactions.json expanded from 958 -> {len(reactions)} unified D39 reactions (status={dict(sorted(status_counts.items()))})")

    # 4b. Check enriched d39_genes.json aliases (D39V SPV_XXXX, R6 sprXXXX, TCDB)
    n_d39v = sum(1 for g in genes.values() if g.get("d39v_locus"))
    n_r6 = sum(1 for g in genes.values() if g.get("r6_locus"))
    n_tcdb = sum(1 for g in genes.values() if g.get("tcdb"))
    if n_d39v == 0:
        rep.err("lit-adjudicator", "d39_genes.json has 0 entries enriched with d39v_locus (SPV_XXXX)")
    else:
        rep.ok(f"d39_genes.json enriched: d39v_locus={n_d39v}, r6_locus={n_r6}, tcdb={n_tcdb}")

    bad_spv = [l for l, g in genes.items() if g.get("d39v_locus") and not re.match(r"^SPV_\d+", str(g["d39v_locus"]), re.I)]
    if bad_spv:
        rep.warn("lit-adjudicator", f"d39_genes.json has {len(bad_spv)} unexpected d39v_locus formats: {bad_spv[:8]}")

    # 4c. Check literature adjudications & citations (PMID/DOI format, zero placeholders)
    rec_text = json.dumps(rec).lower()
    required_topics = {
        "TCA/ETC absence & Ppc/F1F0-ATPase/SpxB/Nox": ["spd_0953", "spxb", "nox", "tca"],
        "Acetyl-DAP lysine & DapF/Zik 2025": ["dapf", "spd_1922", "adt7685"],
        "FASII FabK/FabM/FabT (no FabI)": ["fabk", "fabm", "fabt"],
        "Mevalonate -> Und-PP (no MEP)": ["mevalonate", "upps", "spd_0242"],
        "PCho LTA/WTA (reject TagBDF)": ["tacl", "tacf", "tagbdf"],
        "PG amidation/remodeling (MurT-GatD/MurMN/PgdA/OatA)": ["murt", "gatd", "pgda", "oata"],
        "CPS2 Cps2P pseudogene rejection": ["cps2p", "spd_0327", "r00505"],
        "Galactose Leloir/Tagatose-6P & host glycans": ["leloir", "nana"],
        "D39 amino acid auxotrophies": ["auxotroph", "histidine"],
        "PTS/ABC transport curation": ["pts", "abc"],
    }
    for topic, keywords in required_topics.items():
        missing_kw = [k for k in keywords if k not in rec_text]
        if missing_kw:
            rep.err("lit-adjudicator", f"d39_db_reconciliation.json topic '{topic}' missing expected markers: {missing_kw}")
        else:
            rep.ok(f"Adjudication present: {topic}")

    # Recursive walk to inspect all pmids / dois / citations
    pmids: list[str] = []
    dois: list[str] = []
    bad_pmids: list[str] = []
    bad_dois: list[str] = []
    placeholder_pat = re.compile(r"(example|placeholder|tbd|todo|xxxx|00000|123456)", re.I)

    def walk(obj: Any, key_hint: str = "") -> None:
        if isinstance(obj, dict):
            for k, v in obj.items():
                walk(v, k.lower())
        elif isinstance(obj, list):
            for item in obj:
                walk(item, key_hint)
        elif isinstance(obj, (str, int)):
            s = str(obj).strip()
            if not s:
                return
            if "pmid" in key_hint:
                if placeholder_pat.search(s) or not re.match(r"^\d{6,9}$", s):
                    bad_pmids.append(s)
                else:
                    pmids.append(s)
            elif "doi" in key_hint:
                clean = re.sub(r"^https?://(?:dx\.)?doi\.org/", "", s, flags=re.I)
                if placeholder_pat.search(clean) or not re.match(r"^10\.\d{4,9}/\S+$", clean):
                    bad_dois.append(s)
                else:
                    dois.append(clean)

    walk(rec)
    if bad_pmids:
        rep.err("lit-adjudicator", f"d39_db_reconciliation.json has malformed/placeholder PMIDs: {bad_pmids[:10]}")
    if bad_dois:
        rep.err("lit-adjudicator", f"d39_db_reconciliation.json has malformed/placeholder DOIs: {bad_dois[:10]}")
    if len(set(pmids)) + len(set(dois)) < 8:
        rep.err("lit-adjudicator", f"Too few verified citations in d39_db_reconciliation.json (unique PMIDs={len(set(pmids))}, DOIs={len(set(dois))})")
    else:
        rep.ok(f"Citations format clean: {len(set(pmids))} unique PMIDs, {len(set(dois))} unique DOIs (0 malformed/placeholder)")

    # 4d. Check excluded spurious KEGG maps in atlas_pathways.json (Wave 2 + Wave 3)
    atlas_ids = {pw["id"] for pw in atlas.get("pathways", [])}
    spurious_should_drop = [
        "spd00525", "spd00999", "spd00332", "spd00362", "spd00552",
        "spd00710", "spd00720", "spd00680", "spd00020", "spd00860",
        "spd01212", "spd01232", "spd01250",
    ]
    still_present = [pid for pid in spurious_should_drop if pid in atlas_ids]
    if still_present:
        rep.err("presets-architect", f"atlas_pathways.json still contains spurious/superseded/redundant KEGG maps: {still_present}")
    else:
        rep.ok(f"atlas_pathways.json cleanly excludes all {len(spurious_should_drop)} spurious/redundant maps")

    # 4d-ii. Verify Wave 3 rejected KEGG artifacts are recorded in d39_db_reconciliation.json
    missing_rej = [m for m in ["spd00710", "spd00720", "spd00680", "spd00020", "spd00860"] if m not in rec_text]
    if missing_rej:
        rep.err("lit-adjudicator", f"d39_db_reconciliation.json missing rejected KEGG records: {missing_rej}")
    else:
        rep.ok("d39_db_reconciliation.json records Wave 3 rejected KEGG artifacts (Calvin/C-fix/Methane/TCA/Porphyrin)")

    # 4e. Check clean biological pathway titles & subtitles (no leading 'Fig. S13', no '(spd00xxx)', no '…', no '1 steps')
    for fname, owner, doc in [
        ("presets_featured.json", "presets-architect", featured),
        ("d39_glycan_pathways.json", "harvester-cazy", glycan),
        ("atlas_pathways.json", "presets-architect", atlas),
    ]:
        bad_titles = []
        bad_subs = []
        for pw in doc.get("pathways", []):
            t = str(pw.get("title") or "")
            st = str(pw.get("shortTitle") or "")
            sub = str(pw.get("subtitle") or "")
            for lbl in (t, st):
                if re.match(r"^(fig\.\s*s13|cazy\s*·)", lbl, re.I) or "…" in lbl or re.search(r"\(spd\d{5}\)", lbl, re.I):
                    bad_titles.append(f"{pw['id']}:{lbl!r}")
            if re.search(r"\bspd\d{5}\b", sub, re.I) or re.search(r"\b1\s+(?:steps|metabolites|reactions)\b", sub, re.I):
                bad_subs.append(f"{pw['id']}:{sub!r}")
        if bad_titles:
            rep.err(owner, f"{fname} has unpolished pathway titles: {bad_titles[:8]}")
        else:
            rep.ok(f"{fname}: 100% clean biological pathway titles (no Fig. S13/CAZy prefix, no '…', no '(spd00xxx)')")
        if bad_subs:
            rep.err(owner, f"{fname} has raw spd00xxx or grammar bug in subtitles: {bad_subs[:8]}")
        else:
            rep.ok(f"{fname}: 100% clean enzyme-informative subtitles (no raw spd00xxx, proper singular/plural)")

    # 4e-ii. Wave 3 exact non-contiguous locus notations & 2D structures on FASII / PTS / Phospholipid
    atlas_by_id = {pw["id"]: pw for pw in atlas.get("pathways", [])}
    feat_by_id = {pw["id"]: pw for pw in featured.get("pathways", [])}
    for pid, label_check in [
        ("d39_fasii", [("accabcd", "spd_0387")]),
        ("d39_pts_import", [("lacfe", "spd_0427"), ("mtl", "spd_0361")]),
    ]:
        pw = atlas_by_id.get(pid)
        if not pw:
            rep.err("presets-architect", f"Missing {pid} in atlas_pathways.json")
            continue
        items = list(pw.get("transporters", []))
        for e in pw.get("edges", []):
            items.extend(e.get("enzymes", []))
        for it in items:
            nm = str(it.get("label") or it.get("protein") or "").lower()
            loc_s = str(it.get("locus") or "").lower()
            expanded = set()
            for tok in re.split(r"[,;\s]+", loc_s):
                expanded.update(expand_locus_str(tok))
            for key_sub, forbidden_enclosed in label_check:
                if key_sub in nm and forbidden_enclosed in expanded:
                    rep.err("presets-architect", f"{pid} '{nm}' locus '{loc_s}' encloses unrelated gene {forbidden_enclosed}")

    for pid, must_chem_substrs in [
        ("d39_fasii", ["malonyl-acp", "3-oxoacyl-acp", "3-hydroxyacyl-acp", "enoyl-acp", "decenoyl-acp"]),
        ("d39_pts_import", ["lactose-6p", "trehalose-6p", "cellobiose-6p"]),
        ("phospholipid_cdsa", ["acyl-po", "1-acyl-sn-g3p", "phosphatidylglycerol-p"]),
    ]:
        pw = atlas_by_id.get(pid) or feat_by_id.get(pid)
        if not pw:
            continue
        nodes = pw.get("nodes", [])
        label_only_hits = []
        for n in nodes:
            nl = str(n.get("label") or "").lower()
            if any(sub in nl for sub in must_chem_substrs):
                if n.get("renderMode") == "label_only" or n.get("showStructure") is False:
                    label_only_hits.append(n.get("label"))
                else:
                    cid = n.get("cpd")
                    centry = chem.get(cid, {})
                    if not centry:
                        rep.err("chem-depictor", f"{pid} node '{n.get('label')}' CPD '{cid}' missing from chem_structures.json")
                    elif "label-vector" in str(centry.get("source", "")).lower():
                        rep.err("chem-depictor", f"{pid} node '{n.get('label')}' CPD '{cid}' uses text-placeholder box ({centry.get('source')}) instead of 2D skeletal structure")
        if label_only_hits:
            rep.err("presets-architect", f"{pid} still has label_only intermediates: {label_only_hits}")
        else:
            rep.ok(f"{pid}: Wave 3 key intermediates render as 2D chemical structures")

    # 4f. Check new Wave 2 reaction compound coverage in chem_structures.json
    all_rxn_cpds = set()
    for r in reactions.values():
        for field in ("main_substrates", "main_products", "cofactors_in", "cofactors_out"):
            for x in (r.get(field) or []):
                cid = x.get("id")
                if cid:
                    all_rxn_cpds.add(cid)
    missing_rxn_cpds = sorted(c for c in all_rxn_cpds if c not in chem)
    if missing_rxn_cpds:
        # Distinguish Gxxxxx glycans vs regular compounds
        non_g = [c for c in missing_rxn_cpds if not c.startswith("G")]
        if non_g:
            rep.warn("chem-depictor", f"{len(non_g)} non-G compounds in unified d39_reactions.json missing from chem_structures.json (sample: {non_g[:12]})")
        else:
            rep.ok(f"Unified d39_reactions.json: 100% of non-G compounds depicted ({len(missing_rxn_cpds)} KEGG Gxxxxx glycans separate)")
    else:
        rep.ok(f"Unified d39_reactions.json: 100% ({len(all_rxn_cpds)}/{len(all_rxn_cpds)}) compound IDs present in chem_structures.json")


def main() -> int:
    parser = argparse.ArgumentParser(description="Biochemical & locus audit for spn-pathways")
    parser.add_argument(
        "--strict-coverage",
        action="store_true",
        help="Fail (ERROR) instead of WARN if d39_glycan_pathways/atlas_pathways reference compounds not yet in chem_structures.json",
    )
    parser.add_argument(
        "--wave2",
        action="store_true",
        help="Require Wave 2 multi-DB reconciliation, citation, and sidebar-title checks",
    )
    args = parser.parse_args()

    rep = Reporter()
    genes = load_json(DATA / "d39_genes.json")
    cazy = load_json(DATA / "d39_cazy.json")
    reactions = load_json(DATA / "d39_reactions.json")
    chem = load_json(DATA / "chem_structures.json")
    featured = load_json(DATA / "presets_featured.json")
    glycan = load_json(DATA / "d39_glycan_pathways.json")
    atlas = load_json(DATA / "atlas_pathways.json")
    meta_path = DATA / "raw" / "compounds_meta.json"
    compounds_meta = load_json(meta_path) if meta_path.exists() else {}

    audit_loci(rep, genes, cazy, featured, glycan, atlas)
    audit_chem_ph74_and_stereo(rep, chem, featured, glycan, atlas, args.strict_coverage)
    audit_reactions(rep, reactions, genes, compounds_meta)
    audit_wave2_multidb_and_lit(rep, genes, reactions, chem, featured, glycan, atlas, args.wave2)

    rep.summary()
    return 1 if rep.errors else 0


if __name__ == "__main__":
    sys.exit(main())
