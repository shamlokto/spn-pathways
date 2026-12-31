#!/usr/bin/env python3
"""
Build featured publication-grade pathways (data/presets_featured.json)
and the complete literature-curated + topological D39 metabolic pathway atlas
(data/atlas_pathways.json) for Streptococcus pneumoniae D39 Pathway Studio (v2).

Usage:
  python3 scripts/build_pathway_atlas.py --featured-only   # Featured only
  python3 scripts/build_pathway_atlas.py                   # Full build + verify
"""

from __future__ import annotations

import argparse
import json
import math
import re
import sys
from collections import defaultdict, deque
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
FEATURED_OUT = DATA_DIR / "presets_featured.json"
ATLAS_OUT = DATA_DIR / "atlas_pathways.json"

LOCUS_RE = re.compile(r"\bspd_\d{4}\b", re.IGNORECASE)

# Standard Fig. S13.ai visual palette
COLOR_DENOVO = "#F3352F"
COLOR_SALVAGE = "#00BCF2"
COLOR_NEUTRAL = "#231F20"
COLOR_INHIBIT = "#BF1E2D"
COLOR_SAGE = "#E7F2EC"
COLOR_LAVENDER = "#E9E9FC"

AMI_SUBUNITS = [
    {"id": "A", "fill": "#00A65F", "textColor": "#000000"},
    {"id": "C", "fill": "#2AB9E7", "textColor": "#000000"},
    {"id": "D", "fill": "#B88E62", "textColor": "#000000"},
    {"id": "E", "fill": "#F6AA2B", "textColor": "#000000"},
    {"id": "F", "fill": "#EC3780", "textColor": "#000000"},
]

LYSXY_SUBUNITS = [
    {"id": "LysX", "fill": "#007CED", "textColor": "#000000"},
    {"id": "Y", "fill": "#00A65F", "textColor": "#000000"},
    {"id": "Y", "fill": "#00A65F", "textColor": "#000000"},
]

GLNPQ_SUBUNITS = [
    {"id": "GlnP", "fill": "#C89CEB", "textColor": "#000000"},
    {"id": "Q", "fill": "#2A8CE8", "textColor": "#000000"},
    {"id": "Q", "fill": "#2A8CE8", "textColor": "#000000"},
]

# Currency cofactors stripped from main graph nodes in auto-laid-out KEGG maps
CURRENCY_CPDS = {
    "C00001",  # H2O
    "C00002",  # ATP
    "C00003",  # NAD+
    "C00004",  # NADH
    "C00005",  # NADPH
    "C00006",  # NADP+
    "C00007",  # O2
    "C00008",  # ADP
    "C00009",  # Pi
    "C00010",  # CoA-SH
    "C00011",  # CO2
    "C00013",  # PPi
    "C00014",  # NH4+
    "C00015",  # UDP
    "C00016",  # FAD
    "C00018",  # PLP (keep out of backbone)
    "C00019",  # SAM
    "C00020",  # AMP
    "C00021",  # SAH
    "C00027",  # H2O2
    "C00035",  # GDP
    "C00044",  # GTP
    "C00055",  # CMP
    "C00063",  # CTP
    "C00075",  # UTP
    "C00080",  # H+
    "C00105",  # UMP
    "C00112",  # CDP
    "C00144",  # GMP
    "C00288",  # HCO3-
    "C00363",  # dTDP
    "C00459",  # dTTP
    "C01352",  # FADH2
}

# Maps excluded: global overviews, rxn=0 schematics, non-pneumococcal 1-hit artifacts,
# and generic TagBDF teichoic acid map (superseded by literature-verified cazy_ta).
SKIP_MAPS = {
    "spd01100", "spd01110", "spd01120", "spd01200", "spd01210", "spd01230", "spd01240",
    "spd00525",  # Acarbose and validamycin biosynthesis
    "spd00999",  # Biosynthesis of various plant secondary metabolites
    "spd00332",  # Carbapenem biosynthesis
    "spd00362",  # Benzoate degradation
    "spd00521",  # Streptomycin biosynthesis
    "spd00524",  # Neomycin, kanamycin and gentamicin biosynthesis
    "spd00404",  # Staurosporine biosynthesis
    "spd00940",  # Phenylpropanoid biosynthesis
    "spd00625",  # Chloroalkane and chloroalkene degradation
    "spd00626",  # Naphthalene degradation
    "spd00622",  # Xylene degradation
    "spd00946",  # Degradation of flavonoids
    "spd00966",  # Glucosinolate metabolism
    "spd00074",  # Mycolic acid biosynthesis
    "spd00071",  # Fatty acid degradation (2 generic hits)
    "spd00261",  # Monobactam biosynthesis
    "spd00430",  # Taurine and hypotaurine metabolism
    "spd00523",  # Polyketide sugar unit biosynthesis
    "spd00600",  # Sphingolipid metabolism
    "spd01220",  # Degradation of aromatic compounds
    "spd00460",  # Cyanoamino acid metabolism
    "spd00552",  # Generic TagBDF teichoic acid (replaced by cazy_ta PCho LTA/WTA)
    "spd00710",  # Carbon fixation by Calvin cycle (non-photosynthetic)
    "spd00720",  # Other carbon fixation pathways (non-autotrophic)
    "spd00680",  # Methane metabolism (generic C1/serine/glycolysis overlap)
    "spd00020",  # Citrate cycle (TCA cycle absent in D39)
    "spd00860",  # Porphyrin metabolism (D39 makes zero heme/cytochromes)
    "spd01212",  # Global overview duplicating d39_fasii / spd00061
    "spd01232",  # Global overview duplicating spd00230 / spd00240
    "spd01250",  # Global overview duplicating spd00520 / cazy_cps2
}

TITLE_OVERRIDES = {
    "spd00230": "Purine De Novo & Salvage Metabolism",
    "spd00240": "Pyrimidine De Novo & Salvage Metabolism",
    "spd00052": "Galactose Utilization (Leloir & Tagatose-6P)",
    "spd00670": "One-Carbon Pool by Folate",
    "spd00520": "Amino Sugar & Nucleotide Sugar Metabolism",
    "spd00541": "Nucleotide Sugar Interconversions",
    "spd00010": "Glycolysis & Gluconeogenesis",
    "spd00061": "Fatty Acid Biosynthesis (KEGG Reference)",
    "spd00900": "Terpenoid Backbone Biosynthesis (Mevalonate)",
    "spd00970": "Aminoacyl-tRNA Biosynthesis",
    "spd00250": "Alanine, Aspartate & Glutamate Metabolism",
    "spd00260": "Glycine, Serine & Threonine Metabolism",
    "spd00270": "Cysteine & Methionine Metabolism",
    "spd00280": "Valine, Leucine & Isoleucine Degradation",
    "spd00290": "Valine, Leucine & Isoleucine Biosynthesis",
    "spd00330": "Arginine & Proline Metabolism",
    "spd00400": "Phenylalanine, Tyrosine & Tryptophan Biosynthesis",
    "spd00770": "Pantothenate & CoA Biosynthesis",
    "spd00051": "Fructose & Mannose Metabolism",
    "spd00053": "Ascorbate & Aldarate Metabolism",
    "spd00040": "Pentose & Glucuronate Interconversions",
    "spd00500": "Starch & Sucrose Metabolism",
    "spd00630": "Glyoxylate & Dicarboxylate Metabolism",
    "spd00660": "C5-Branched Dibasic Acid Metabolism",
    "spd00760": "Nicotinate & Nicotinamide Metabolism",
    "spd00470": "D-Amino Acid Metabolism",
    "spd00450": "Selenocompound Metabolism",
    "spd00750": "Vitamin B6 Metabolism",
}

KEEP_UPPER = {"coa", "atp", "adp", "amp", "nad", "nadp", "fmn", "fad", "emp", "ppp", "dna", "rna", "trna", "abc", "pts", "fasii", "cps2", "lta", "wta", "cazy", "c5", "b6", "prpp"}
KEEP_LOWER = {"and", "of", "by", "in", "to", "for", "with"}


def _smart_title_case(title: str, pw_id: str) -> str:
    if pw_id in TITLE_OVERRIDES:
        return TITLE_OVERRIDES[pw_id]
    s = title.replace(" and ", " & ").strip()
    words = s.split()
    out: list[str] = []
    for i, w in enumerate(words):
        core = w.strip("(),:")
        low = core.lower()
        if low in KEEP_UPPER:
            out.append(w.upper() if low not in ("coa", "trna") else ("CoA" if low == "coa" else "tRNA"))
        elif i > 0 and low in KEEP_LOWER:
            out.append(w.lower())
        elif re.match(r"^[dloDLOnN]-[a-z]", w):
            out.append(w[0].upper() + "-" + w[2:].capitalize())
        elif w.startswith("(") and len(w) > 1:
            out.append("(" + w[1:].capitalize())
        elif w == "&":
            out.append("&")
        elif any(ch.isupper() for ch in w[1:]):
            out.append(w)
        else:
            out.append(w.capitalize())
    return " ".join(out)

CHAPTER_CORE = "Core & Salvage Pathways"
CHAPTER_CARB = "Carbohydrate & Central Carbon"
CHAPTER_ENVELOPE = "Cell Envelope & Glycobiology (CAZy)"
CHAPTER_AA = "Amino Acid Metabolism"
CHAPTER_LIPID = "Lipids, FASII & Isoprenoids"
CHAPTER_NUC = "Nucleotides, Cofactors & Redox"
CHAPTER_TX = "Membrane Transport (PTS & ABC)"


def _assign_chapter(pw_id: str, title: str) -> str:
    if pw_id in ("spd00520", "spd00541"):
        return CHAPTER_ENVELOPE
    t = title.lower()
    if any(k in t for k in ("peptidoglycan", "teichoic", "capsule", "glycan", "mucin", "glycogen")):
        return CHAPTER_ENVELOPE
    if any(k in t for k in ("fatty acid", "glycerolipid", "glycerophospholipid", "terpenoid", "mevalonate", "isoprenoid", "lipoic")):
        return CHAPTER_LIPID
    if any(k in t for k in ("pts ", "abc ", "transport", "phosphotransferase", "secretion")):
        return CHAPTER_TX
    if any(k in t for k in ("purine", "pyrimidine", "nucleotide", "folate", "one carbon", "riboflavin", "thiamine", "nicotinate", "pantothenate", "biotin", "vitamin b6", "porphyrin", "glutathione", "redox", "peroxide", "atpase", "sulfur", "nitrogen", "seleno", "oxidative")):
        return CHAPTER_NUC
    if any(k in t for k in ("amino acid", "alanine", "aspartate", "glutamate", "glycine", "serine", "threonine", "cysteine", "methionine", "valine", "leucine", "isoleucine", "lysine", "arginine", "proline", "phenylalanine", "tyrosine", "tryptophan", "aminoacyl", "histidine")):
        return CHAPTER_AA
    return CHAPTER_CARB


def _enz(
    protein: str,
    locus: str | None = None,
    reaction_id: str | None = None,
    cazy: str | None = None,
    note: str | None = None,
) -> dict[str, Any]:
    return {
        "protein": protein,
        "locus": locus,
        "reactionId": reaction_id,
        "cazy": cazy,
        "note": note,
    }


def _cf(
    cid: str,
    step_index: int,
    cf_in: list[tuple[str, str]],
    cf_out: list[tuple[str, str]],
    side: str = "left",
    t: float = 0.5,
    arc_span: float = 0.18,
    arc_depth: int = 34,
    dx: int = 0,
    dy: int = 0,
    override: str | None = None,
) -> dict[str, Any]:
    return {
        "id": cid,
        "stepIndex": step_index,
        "in": [{"cpd": c, "label": l} for c, l in cf_in],
        "out": [{"cpd": c, "label": l} for c, l in cf_out],
        "side": side,
        "t": t,
        "arcSpan": arc_span,
        "arcDepth": arc_depth,
        "offset": {"dx": dx, "dy": dy},
        "displayOverride": override,
    }


def _step(
    protein: str,
    locus: str | None,
    reaction_id: str | None,
    sub_cpd: str,
    prod_cpd: str,
    prod_label: str,
    cf_in: list[tuple[str, str]] | None = None,
    cf_out: list[tuple[str, str]] | None = None,
) -> dict[str, Any]:
    return {
        "protein": protein,
        "locus": locus,
        "reactionId": reaction_id,
        "substrateCpd": sub_cpd,
        "productCpd": prod_cpd,
        "productLabel": prod_label,
        "cofactorsIn": [{"cpd": c, "label": l} for c, l in (cf_in or [])],
        "cofactorsOut": [{"cpd": c, "label": l} for c, l in (cf_out or [])],
    }


def _node(
    nid: str,
    cpd: str,
    label: str,
    x: float,
    y: float,
    *,
    show_label: bool = True,
    label_pos: str = "top",
    label_dx: float = 0,
    label_dy: float = 0,
    highlight_box: str | None = None,
    box_pad_x: int = 16,
    box_pad_y: int = 10,
    scale: float = 1.0,
    show_structure: bool = True,
    render_mode: str = "chem",
) -> dict[str, Any]:
    return {
        "id": nid,
        "cpd": cpd,
        "label": label,
        "showLabel": show_label,
        "labelPos": label_pos,
        "labelOffset": {"dx": label_dx, "dy": label_dy},
        "highlightBox": highlight_box,
        "boxPad": {"x": box_pad_x, "y": box_pad_y},
        "x": round(x, 1),
        "y": round(y, 1),
        "scale": scale,
        "showStructure": show_structure,
        "renderMode": render_mode,
    }


def _edge(
    eid: str,
    src: str,
    dst: str,
    *,
    from_anchor: str = "auto",
    to_anchor: str = "auto",
    regime: str = "denovo",
    color: str | None = None,
    dashed: bool = False,
    inhibition: bool = False,
    routing: str = "straight",
    corner_radius: int = 14,
    waypoints: list[dict[str, float]] | None = None,
    curve_dx: float = 0,
    curve_dy: float = 0,
    mid_arrowheads: list[float] | None = None,
    enzymes: list[dict[str, Any]] | None = None,
    label_layout: str = "auto",
    label_dx: float = 0,
    label_dy: float = 0,
    cofactors: list[dict[str, Any]] | None = None,
    elementary_steps: list[dict[str, Any]] | None = None,
) -> dict[str, Any]:
    if color is None:
        color = {
            "denovo": COLOR_DENOVO,
            "salvage": COLOR_SALVAGE,
            "neutral": COLOR_NEUTRAL,
            "inhibition": COLOR_INHIBIT,
        }.get(regime, COLOR_NEUTRAL)
    return {
        "id": eid,
        "from": src,
        "to": dst,
        "fromAnchor": from_anchor,
        "toAnchor": to_anchor,
        "regime": regime,
        "color": color,
        "dashed": dashed,
        "inhibition": inhibition,
        "routing": routing,
        "cornerRadius": corner_radius,
        "waypoints": waypoints or [],
        "curveOffset": {"dx": curve_dx, "dy": curve_dy},
        "midArrowheads": mid_arrowheads or [],
        "enzymes": enzymes or [],
        "labelLayout": label_layout,
        "labelOffset": {"dx": label_dx, "dy": label_dy},
        "cofactors": cofactors or [],
        "elementarySteps": elementary_steps or [],
    }


def _annot(
    aid: str,
    text: str,
    x: float,
    y: float,
    *,
    color: str = "#000000",
    font_weight: str = "700",
    font_size: int = 15,
    align: str = "left",
) -> dict[str, Any]:
    return {
        "id": aid,
        "text": text,
        "x": round(x, 1),
        "y": round(y, 1),
        "color": color,
        "fontWeight": font_weight,
        "fontSize": font_size,
        "align": align,
    }


# ---------------------------------------------------------------------------
# 1. Featured Pathway (a): Aspartate-Family Amino Acids & Salvage (Fig. S13A)
# ---------------------------------------------------------------------------
def build_fig_s13a() -> dict[str, Any]:
    return {
        "id": "fig_s13a",
        "title": "Aspartate-Family Amino Acids (Lys, Met, Thr, Ile) & Salvage",
        "shortTitle": "Aspartate-Family Amino Acids (Lys, Met, Thr, Ile) & Salvage",
        "subtitle": "De novo acetyl-DAP + AmiACDEF & LysXY · Fig. S13A template",
        "chapter": CHAPTER_CORE,
        "category": "featured",
        "description": (
            "Pixel-faithful recreation of Fig. S13A from Streptococcus pneumoniae D39, "
            "depicting de novo biosynthesis of L-methionine, L-threonine, L-isoleucine, "
            "and L-lysine via the acetyl-DAP pathway alongside salvage import through "
            "AmiACDEF and LysXY. Toggle curved cofactors or expand lumped branches to "
            "inspect individual enzymatic steps."
        ),
        "canvas": {
            "width": 1320,
            "height": 820,
            "showMembrane": True,
            "membraneY": 162,
            "membraneHeight": 46,
            "extracellularLabel": "Extracellular",
            "cytoplasmLabel": "Cytoplasm",
        },
        "regions": [
            {
                "id": "reg_acdap",
                "type": "subpathway",
                "label": "acetyl-DAP pathway",
                "x": 328,
                "y": 612,
                "w": 602,
                "h": 168,
                "fill": COLOR_LAVENDER,
                "labelColor": "#000000",
            }
        ],
        "transporters": [
            {
                "id": "tx_ami",
                "archetype": "abc_5sub",
                "label": "AmiACDEF",
                "locus": "spd_1667-1671",
                "x": 790,
                "labelSide": "left",
                "subunits": AMI_SUBUNITS,
            },
            {
                "id": "tx_lys",
                "archetype": "abc_fused",
                "label": "LysXY",
                "locus": "spd_0411-0412",
                "x": 1148,
                "labelSide": "left",
                "subunits": LYSXY_SUBUNITS,
            },
        ],
        "nodes": [
            _node("n_oligo_ext", "POLY_OLIGOPEPTIDE", "Oligopeptides", 790, 72, label_pos="top", label_dy=-6, scale=0.92),
            _node("n_lys_ext", "C00047", "L-lysine", 1148, 74, label_pos="top", label_dy=-4, scale=0.96),
            _node("n_oligo_cyt", "POLY_OLIGOPEPTIDE", "Oligopeptides", 790, 278, show_label=False, scale=0.92),
            _node("n_aa", "POLY_AMINO_ACIDS", "Amino acids", 636, 340, show_structure=False, render_mode="label_only", label_pos="center"),
            _node("n_lys_cyt", "C00047", "L-lysine", 1148, 292, label_pos="top", label_dx=-10, label_dy=-2, highlight_box=COLOR_SAGE, box_pad_x=18, box_pad_y=12, scale=0.96),
            _node("n_glc", "C00031", "D-glucose", 168, 238, show_structure=False, render_mode="label_only", label_pos="center"),
            _node("n_asp", "C00049", "L-aspartate", 168, 352, label_pos="top", label_dy=-2, highlight_box=COLOR_SAGE, box_pad_x=16, box_pad_y=10, scale=0.95),
            _node("n_asa", "C00441", "L-aspartate-\n4-semialdehyde", 168, 498, label_pos="bottom", label_dx=-4, label_dy=4, scale=0.94),
            _node("n_met", "C00073", "L-methionine", 438, 266, label_pos="top", label_dx=22, label_dy=0, highlight_box=COLOR_SAGE, box_pad_x=22, box_pad_y=12, scale=0.96),
            _node("n_hse", "C00263", "L-homoserine", 438, 498, label_pos="bottom", label_dy=4, scale=0.94),
            _node("n_thr", "C00188", "L-threonine", 678, 498, label_pos="top", label_dy=-4, highlight_box=COLOR_SAGE, box_pad_x=16, box_pad_y=12, scale=0.95),
            _node("n_ile", "C00407", "L-isoleucine", 968, 362, label_pos="bottom", label_dy=4, highlight_box=COLOR_SAGE, box_pad_x=18, box_pad_y=12, scale=0.95),
            # Widened acetyl-DAP pathway row (+36..+98 px clearance between pimelate structures)
            _node("n_thdp", "C03972", "(S)-2,3,4,5-tetrahydrodipicolinate", 260, 720, show_label=False, label_pos="bottom", scale=0.88),
            _node("n_ac_aop", "C04421", "N-acetyl-L-2-amino-6-oxopimelate", 478, 720, show_label=False, label_pos="bottom", scale=0.86),
            _node("n_ac_dap", "C04462", "N-acetyl-LL-2,6-diaminopimelate", 724, 720, show_label=False, label_pos="bottom", scale=0.86),
            _node("n_ll_dap", "C00666", "LL-2,6-diaminopimelate", 1022, 720, show_label=False, label_pos="bottom", scale=0.86),
            _node("n_meso_dap", "C00680", "meso-2,6-diaminopimelate", 1148, 576, show_label=False, label_pos="left", scale=0.86),
        ],
        "edges": [
            _edge("e_glc_asp", "n_glc", "n_asp", from_anchor="bottom", to_anchor="top", regime="denovo", dashed=True),
            _edge(
                "e_ask_asd", "n_asp", "n_asa",
                from_anchor="bottom", to_anchor="top", regime="denovo", mid_arrowheads=[0.48],
                enzymes=[_enz("Aspartokinase 3", "spd_0377", "R00480"), _enz("Asd", "spd_0900", "R02291")],
                label_layout="tandem_right", label_dx=14,
                cofactors=[
                    _cf("cf_ask3", 0, [("C00002", "ATP")], [("C00008", "ADP")], side="left", t=0.26, arc_span=0.18, arc_depth=36),
                    _cf("cf_asd", 1, [("C00005", "NADPH + H⁺")], [("C00006", "NADP⁺"), ("C00009", "Pi")], side="left", t=0.74, arc_span=0.18, arc_depth=36),
                ],
                elementary_steps=[
                    _step("Aspartokinase 3", "spd_0377", "R00480", "C00049", "C03082", "4-phospho-L-aspartate", [("C00002", "ATP")], [("C00008", "ADP")]),
                    _step("Asd", "spd_0900", "R02291", "C03082", "C00441", "L-aspartate-4-semialdehyde", [("C00005", "NADPH + H⁺")], [("C00006", "NADP⁺"), ("C00009", "Pi")]),
                ],
            ),
            _edge(
                "e_dap_ab", "n_asa", "n_thdp",
                from_anchor="bottom", to_anchor="left", regime="denovo", routing="orthogonal", corner_radius=18, mid_arrowheads=[0.44],
                enzymes=[_enz("DapA", "spd_0901", "R04198"), _enz("DapB", "spd_1387", "R04199")],
                label_layout="tandem_left", label_dx=-14, label_dy=8,
                cofactors=[
                    _cf("cf_dapa", 0, [("C00022", "Pyruvate")], [("C00001", "H₂O")], side="right", t=0.22, arc_span=0.12, arc_depth=32, dy=-4),
                    _cf("cf_dapb", 1, [("C00005", "NAD(P)H + H⁺")], [("C00006", "NAD(P)⁺")], side="right", t=0.48, arc_span=0.12, arc_depth=32, dy=-16),
                ],
                elementary_steps=[
                    _step("DapA", "spd_0901", "R04198", "C00441", "C03972", "4-hydroxy-THDP", [("C00022", "Pyruvate")], [("C00001", "H₂O")]),
                    _step("DapB", "spd_1387", "R04199", "C03972", "C03972", "(S)-2,3,4,5-tetrahydrodipicolinate", [("C00005", "NAD(P)H + H⁺")], [("C00006", "NAD(P)⁺")]),
                ],
            ),
            _edge(
                "e_hom", "n_asa", "n_hse",
                from_anchor="right", to_anchor="left", regime="denovo",
                enzymes=[_enz("Hom", "spd_1195", "R01775")],
                label_layout="above", label_dy=-10,
                cofactors=[
                    _cf("cf_hom", 0, [("C00005", "NAD(P)H + H⁺")], [("C00006", "NAD(P)⁺")], side="bottom", t=0.52, arc_span=0.32, arc_depth=30),
                ],
            ),
            _edge(
                "e_met", "n_hse", "n_met",
                from_anchor="top", to_anchor="bottom", regime="denovo",
                enzymes=[
                    _enz("MetA", "spd_1408", "R01777", note="Fig. S13A displays spd_1408; NC_008533.2/KEGG D39 annotates homoserine O-succinyltransferase (metA, EC 2.3.1.31/2.3.1.46) as spd_1406 (spd_1408 is annotated hypothetical protein)."),
                    _enz("MetB", "spd_1353", "R01286"),
                    _enz("MetC", "spd_1352", "R01288"),
                    _enz("MetE", "spd_0510", "R04405"),
                ],
                label_layout="staggered_right", label_dx=16, label_dy=4,
                cofactors=[
                    _cf("cf_meta", 0, [("C00024", "Acetyl-CoA")], [("C00010", "CoA-SH")], side="left", t=0.14, arc_span=0.09, arc_depth=28, dx=10, dy=14),
                    _cf("cf_metb", 1, [("C00097", "L-Cys")], [("C00033", "Acetate")], side="left", t=0.39, arc_span=0.09, arc_depth=28, dy=10),
                    _cf("cf_metc", 2, [("C00001", "H₂O")], [("C00022", "Pyruvate"), ("C00014", "NH₄⁺")], side="left", t=0.65, arc_span=0.09, arc_depth=28, dy=2),
                    _cf("cf_mete", 3, [("C00440", "5-CH₃-THF")], [("C00101", "THF")], side="left", t=0.91, arc_span=0.09, arc_depth=28, dy=0),
                ],
                elementary_steps=[
                    _step("MetA", "spd_1408", "R01777", "C00263", "C01077", "O-acetyl-L-homoserine", [("C00024", "Acetyl-CoA")], [("C00010", "CoA-SH")]),
                    _step("MetB", "spd_1353", "R01286", "C01077", "C02291", "L-cystathionine", [("C00097", "L-Cys")], [("C00033", "Acetate")]),
                    _step("MetC", "spd_1352", "R01288", "C02291", "C00155", "L-homocysteine", [("C00001", "H₂O")], [("C00022", "Pyruvate"), ("C00014", "NH₄⁺")]),
                    _step("MetE", "spd_0510", "R04405", "C00155", "C00073", "L-methionine", [("C00440", "5-CH₃-THF")], [("C00101", "THF")]),
                ],
            ),
            # Alternating cofactor sides on e_thr (top vs bottom) eliminates H2O+ADP overlap forever!
            _edge(
                "e_thr", "n_hse", "n_thr",
                from_anchor="right", to_anchor="left", regime="denovo",
                enzymes=[_enz("ThrB", "spd_1194", "R01773"), _enz("ThrC", "spd_1877", "R01466")],
                label_layout="below", label_dx=-6, label_dy=10,
                cofactors=[
                    _cf("cf_thrb", 0, [("C00002", "ATP")], [("C00008", "ADP")], side="top", t=0.25, arc_span=0.18, arc_depth=28),
                    _cf("cf_thrc", 1, [("C00001", "H₂O")], [("C00009", "Pi")], side="top", t=0.77, arc_span=0.18, arc_depth=30),
                ],
                elementary_steps=[
                    _step("ThrB", "spd_1194", "R01773", "C00263", "C01102", "O-phospho-L-homoserine", [("C00002", "ATP")], [("C00008", "ADP")]),
                    _step("ThrC", "spd_1877", "R01466", "C01102", "C00188", "L-threonine", [("C00001", "H₂O")], [("C00009", "Pi")]),
                ],
            ),
            # Alternating sides along e_ilv elbow keeps all 5 cofactors collision-free
            _edge(
                "e_ilv", "n_thr", "n_ile",
                from_anchor="right", to_anchor="left", regime="denovo", routing="orthogonal", corner_radius=18,
                waypoints=[{"x": 768, "y": 498}, {"x": 768, "y": 362}],
                enzymes=[
                    _enz("IlvA", "spd_0409", "R00996"),
                    _enz("IlvI", "spd_0404", "R04426"),
                    _enz("IlvH", "spd_0405", "R04426"),
                    _enz("IlvC", "spd_0406", "R05069"),
                    _enz("IlvD", "spd_1956", "R05071"),
                    _enz("IlvE", "spd_0749", "R02199"),
                ],
                label_layout="staggered_right", label_dx=54, label_dy=56,
                cofactors=[
                    _cf("cf_ilva", 0, [], [("C00014", "NH₄⁺")], side="right", t=0.14, arc_span=0.07, arc_depth=24),
                    _cf("cf_ilvih", 1, [("C00022", "Pyruvate")], [("C00011", "CO₂")], side="left", t=0.40, arc_span=0.08, arc_depth=26),
                    _cf("cf_ilvc", 3, [("C00005", "NADPH + H⁺")], [("C00006", "NADP⁺")], side="top", t=0.62, arc_span=0.08, arc_depth=26),
                    _cf("cf_ilvd", 4, [], [("C00001", "H₂O")], side="bottom", t=0.76, arc_span=0.07, arc_depth=22),
                    _cf("cf_ilve", 5, [("C00025", "L-Glu")], [("C00026", "α-KG")], side="top", t=0.90, arc_span=0.08, arc_depth=26, dx=10),
                ],
                elementary_steps=[
                    _step("IlvA", "spd_0409", "R00996", "C00188", "C00109", "2-oxobutanoate", [], [("C00014", "NH₄⁺")]),
                    _step("IlvIH", "spd_0404-0405", "R04426", "C00109", "C06010", "2-aceto-2-hydroxybutanoate", [("C00022", "Pyruvate")], [("C00011", "CO₂")]),
                    _step("IlvC", "spd_0406", "R05069", "C06010", "C06006", "2,3-dihydroxy-3-methylpentanoate", [("C00005", "NADPH + H⁺")], [("C00006", "NADP⁺")]),
                    _step("IlvD", "spd_1956", "R05071", "C06006", "C00671", "3-methyl-2-oxopentanoate", [], [("C00001", "H₂O")]),
                    _step("IlvE", "spd_0749", "R02199", "C00671", "C00407", "L-isoleucine", [("C00025", "L-Glu")], [("C00026", "α-KG")]),
                ],
            ),
            _edge(
                "e_daph", "n_thdp", "n_ac_aop",
                from_anchor="right", to_anchor="left", regime="denovo",
                enzymes=[_enz("DapH", "spd_1923", "R04365")],
                label_layout="above", label_dx=14, label_dy=-14,
                cofactors=[_cf("cf_daph", 0, [("C00024", "Acetyl-CoA"), ("C00001", "H₂O")], [("C00010", "CoA-SH")], side="bottom", t=0.5, arc_span=0.34, arc_depth=34)],
            ),
            _edge(
                "e_dapx", "n_ac_aop", "n_ac_dap",
                from_anchor="right", to_anchor="left", regime="denovo",
                enzymes=[_enz("DapX", "spd_0041", "R04467", note="Fig. S13A label 'DapX' retained on canvas. KEGG/UniProt D39 annotates spd_0041 as aromatic amino acid aminotransferase (araT, EC 2.6.1.-).")],
                label_layout="above", label_dy=-14,
                cofactors=[_cf("cf_dapx", 0, [("C00025", "L-Glu")], [("C00026", "α-KG")], side="bottom", t=0.5, arc_span=0.34, arc_depth=34)],
            ),
            _edge(
                "e_dapl", "n_ac_dap", "n_ll_dap",
                from_anchor="right", to_anchor="left", regime="denovo",
                enzymes=[_enz("DapL", "spd_1922", "R02733", note="Fig. S13A label 'DapL' retained on canvas. KEGG/UniProt D39 annotation: gene=dapL, product='peptidase, M20/M25/M40 family protein', EC 3.5.1.47, N-acetyl-LL-2,6-diaminopimelate deacetylase (R02733, KO K05823).")],
                label_layout="above", label_dx=-22, label_dy=-14,
                cofactors=[_cf("cf_dapl", 0, [("C00001", "H₂O")], [("C00033", "Acetate")], side="bottom", t=0.42, arc_span=0.28, arc_depth=34)],
            ),
            _edge(
                "e_dapf", "n_ll_dap", "n_meso_dap",
                from_anchor="right", to_anchor="bottom", regime="denovo", routing="orthogonal", corner_radius=18,
                enzymes=[_enz("DapF", "no homolog", "R02734", note="No homolog identified in S. pneumoniae D39 genome (labeled 'no homolog' in Fig. S13A); functional de novo pathway confirmed by Zik et al. 2025 Science.")],
                label_layout="tandem_right", label_dx=14, label_dy=4,
            ),
            _edge(
                "e_lysa", "n_meso_dap", "n_lys_cyt",
                from_anchor="top", to_anchor="bottom", regime="denovo",
                enzymes=[_enz("LysA", "spd_1775", "R00451")],
                label_layout="tandem_right", label_dx=14,
                cofactors=[_cf("cf_lysa", 0, [("C00018", "PLP")], [("C00011", "CO₂")], side="left", t=0.5, arc_span=0.26, arc_depth=34)],
            ),
            _edge(
                "e_tx_ami_in", "n_oligo_ext", "n_oligo_cyt",
                from_anchor="bottom", to_anchor="top", regime="salvage",
                cofactors=[_cf("cf_ami_atp", 0, [("C00002", "ATP")], [("C00008", "ADP"), ("C00009", "Pi")], side="right", t=0.86, arc_span=0.12, arc_depth=32)],
            ),
            _edge(
                "e_pep", "n_oligo_cyt", "n_aa",
                from_anchor="left", to_anchor="top", regime="salvage", routing="bezier", curve_dx=-36, curve_dy=-22,
                enzymes=[_enz("Peptidases", None, None, note="Multiple cytoplasmic peptidases hydrolyze imported oligopeptides.")],
                label_layout="above", label_dx=-16, label_dy=4,
                cofactors=[_cf("cf_pep_h2o", 0, [("C00001", "H₂O")], [], side="right", t=0.5, arc_span=0.24, arc_depth=26)],
            ),
            _edge(
                "e_tx_lys_in", "n_lys_ext", "n_lys_cyt",
                from_anchor="bottom", to_anchor="top", regime="salvage",
                cofactors=[_cf("cf_lys_atp", 0, [("C00002", "ATP")], [("C00008", "ADP"), ("C00009", "Pi")], side="right", t=0.86, arc_span=0.12, arc_depth=32)],
            ),
        ],
        "annotations": [
            _annot("hdr_denovo", "De novo\nPathway", 262, 272, color=COLOR_DENOVO, font_weight="700", font_size=15, align="left"),
            _annot("hdr_salvage", "Salvage\nPathway", 996, 246, color=COLOR_SALVAGE, font_weight="700", font_size=15, align="center"),
        ],
    }


# ---------------------------------------------------------------------------
# 2. Featured Pathway (b): Glutamate, Glutamine & Oligopeptide Salvage (Fig. S13C)
# ---------------------------------------------------------------------------
def build_fig_s13c() -> dict[str, Any]:
    return {
        "id": "fig_s13c",
        "title": "Glutamate, Glutamine & Oligopeptide Salvage",
        "shortTitle": "Glutamate, Glutamine & Oligopeptide Salvage",
        "subtitle": "GdhA / GlnA + AmiACDEF & GlnPQ · Fig. S13C template",
        "chapter": CHAPTER_CORE,
        "category": "featured",
        "description": (
            "Recreation of Fig. S13C showing oligopeptide uptake (AmiACDEF), putative "
            "α-ketoglutarate import ('?'), glutamate/glutamine uptake (GlnPQ), "
            "reductive amination (GdhA, spd_1158), and glutamine synthesis (GlnA, spd_0448)."
        ),
        "canvas": {
            "width": 980,
            "height": 540,
            "showMembrane": True,
            "membraneY": 168,
            "membraneHeight": 46,
            "extracellularLabel": "Extracellular",
            "cytoplasmLabel": "Cytoplasm",
        },
        "regions": [],
        "transporters": [
            {"id": "tx_ami_c", "archetype": "abc_5sub", "label": "AmiACDEF", "locus": "spd_1667-1671", "x": 195, "labelSide": "right", "subunits": AMI_SUBUNITS},
            {"id": "tx_akg", "archetype": "unknown", "label": "?", "locus": None, "x": 470, "labelSide": "right", "subunits": []},
            {"id": "tx_glnpq", "archetype": "abc_fused", "label": "GlnPQ", "locus": "spd_1098-1099", "x": 768, "labelSide": "right", "subunits": GLNPQ_SUBUNITS},
        ],
        "nodes": [
            _node("n_oligo_ext_c", "POLY_OLIGOPEPTIDE", "Oligopeptides", 195, 74, label_pos="top", label_dy=-4, scale=0.92),
            _node("n_akg_ext_c", "C00026", "α-ketoglutarate\n(or precursor)", 470, 74, label_pos="top", label_dy=-4, scale=0.92),
            _node("n_glu_ext_c", "C00025", "L-glutamate", 630, 108, label_pos="top", label_dy=-4, scale=0.92),
            _node("n_gln_ext_c", "C00064", "L-glutamine", 768, 74, label_pos="top", label_dy=-4, scale=0.92),
            _node("n_oligo_cyt_c", "POLY_OLIGOPEPTIDE", "Oligopeptides", 195, 304, show_label=False, scale=0.92),
            _node("n_aa_c", "POLY_AMINO_ACIDS", "Amino acids", 335, 456, show_structure=False, render_mode="label_only", label_pos="center"),
            _node("n_akg_cyt_c", "C00026", "α-ketoglutarate", 470, 304, label_pos="top", label_dy=-4, scale=0.92),
            _node("n_glu_cyt_c", "C00025", "L-glutamate", 470, 444, label_pos="bottom", label_dy=4, highlight_box=COLOR_SAGE, box_pad_x=18, box_pad_y=12, scale=0.95),
            _node("n_gln_cyt_c", "C00064", "L-glutamine", 768, 444, label_pos="bottom", label_dy=4, highlight_box=COLOR_SAGE, box_pad_x=18, box_pad_y=12, scale=0.95),
        ],
        "edges": [
            _edge("e_ami_in_c", "n_oligo_ext_c", "n_oligo_cyt_c", from_anchor="bottom", to_anchor="top", regime="salvage",
                  cofactors=[_cf("cf_ami_c", 0, [("C00002", "ATP")], [("C00008", "ADP"), ("C00009", "Pi")], side="left", t=0.78, arc_span=0.14, arc_depth=34)]),
            _edge("e_pep_aa_c", "n_oligo_cyt_c", "n_aa_c", from_anchor="bottom", to_anchor="left", regime="salvage", routing="orthogonal", corner_radius=22,
                  enzymes=[_enz("Peptidases", None, None, note="Hydrolysis of imported oligopeptides releases free amino acids including L-glutamate.")],
                  label_layout="below", label_dx=22, label_dy=8),
            _edge("e_pep_glu_c", "n_aa_c", "n_glu_cyt_c", from_anchor="right", to_anchor="left", regime="salvage"),
            _edge("e_akg_in_c", "n_akg_ext_c", "n_akg_cyt_c", from_anchor="bottom", to_anchor="top", regime="salvage"),
            _edge("e_gdha", "n_akg_cyt_c", "n_glu_cyt_c", from_anchor="bottom", to_anchor="top", regime="salvage",
                  enzymes=[_enz("GdhA", "spd_1158", "R00248")], label_layout="tandem_left", label_dx=-14,
                  cofactors=[_cf("cf_gdha", 0, [("C00005", "NAD(P)H"), ("C00014", "NH₄⁺")], [("C00006", "NAD(P)⁺"), ("C00001", "H₂O")], side="right", t=0.5, arc_span=0.34, arc_depth=38)]),
            _edge("e_glu_ext_in", "n_glu_ext_c", "n_glu_cyt_c", from_anchor="right", to_anchor="right", regime="salvage", routing="bezier",
                  waypoints=[{"x": 745, "y": 145}, {"x": 745, "y": 318}, {"x": 605, "y": 392}], curve_dx=40, curve_dy=4),
            _edge("e_gln_in_c", "n_gln_ext_c", "n_gln_cyt_c", from_anchor="bottom", to_anchor="top", regime="salvage",
                  cofactors=[_cf("cf_glnpq", 0, [("C00002", "ATP")], [("C00008", "ADP"), ("C00009", "Pi")], side="right", t=0.72, arc_span=0.18, arc_depth=34)]),
            _edge("e_glna", "n_glu_cyt_c", "n_gln_cyt_c", from_anchor="right", to_anchor="left", regime="salvage",
                  enzymes=[_enz("GlnA", "spd_0448", "R00253")], label_layout="below", label_dy=12,
                  cofactors=[_cf("cf_glna", 0, [("C00002", "ATP"), ("C00014", "NH₄⁺")], [("C00008", "ADP"), ("C00009", "Pi")], side="top", t=0.5, arc_span=0.32, arc_depth=34)]),
        ],
        "annotations": [
            _annot("hdr_salvage_c", "Salvage\nPathway", 860, 290, color=COLOR_SALVAGE, font_weight="700", font_size=15, align="center"),
        ],
    }


# ---------------------------------------------------------------------------
# 3. Featured Pathway (c): Pyruvate Node, Fermentation & AckA
# ---------------------------------------------------------------------------
def build_pyruvate_acetate_acka() -> dict[str, Any]:
    return {
        "id": "pyruvate_acetate_acka",
        "title": "Pyruvate Node, Fermentation & Acetate Kinase (AckA)",
        "shortTitle": "Pyruvate Node, Fermentation & Acetate Kinase (AckA)",
        "subtitle": "SpxB, Ldh, PflB, Pdh, Pta–AckA ATP hub",
        "chapter": CHAPTER_CORE,
        "category": "featured",
        "description": (
            "Central fermentative and aerobic overflow hub of S. pneumoniae D39 centering "
            "on pyruvate, acetyl-phosphate, and acetate-kinase (AckA) substrate-level ATP "
            "generation. Includes SpxB hydrogen peroxide burst, Ldh lactate regeneration, "
            "PflB anaerobic cleavage, Pdh aerobic decarboxylation, and AdhE ethanol overflow."
        ),
        "canvas": {"width": 1320, "height": 640, "showMembrane": False, "membraneY": 120, "membraneHeight": 46, "extracellularLabel": "Extracellular", "cytoplasmLabel": "Cytoplasm"},
        "regions": [{"id": "reg_acka_node", "type": "subpathway", "label": "AckA–Pta ATP node", "x": 520, "y": 182, "w": 498, "h": 170, "fill": COLOR_LAVENDER, "labelColor": "#000000"}],
        "transporters": [],
        "nodes": [
            _node("n_pep_a", "C00074", "PEP", 140, 286, label_pos="top", scale=0.92),
            _node("n_pyr_a", "C00022", "Pyruvate", 345, 286, label_pos="top", highlight_box=COLOR_SAGE, box_pad_x=18, box_pad_y=12, scale=0.95),
            _node("n_acp_a", "C00227", "Acetyl-phosphate", 645, 286, label_pos="top", scale=0.95),
            _node("n_ace_a", "C00033", "Acetate", 910, 286, label_pos="top", highlight_box=COLOR_SAGE, box_pad_x=18, box_pad_y=12, scale=0.95),
            _node("n_h2o2_a", "C00027", "H₂O₂ + CO₂", 495, 104, label_pos="top", scale=0.92),
            _node("n_accoa_a", "C00024", "Acetyl-CoA", 645, 466, label_pos="bottom", highlight_box=COLOR_SAGE, box_pad_x=16, box_pad_y=10, scale=0.88),
            _node("n_for_a", "C00058", "Formate", 445, 550, label_pos="bottom", scale=0.90),
            _node("n_lac_a", "C00186", "L-lactate", 345, 466, label_pos="bottom", highlight_box=COLOR_SAGE, box_pad_x=16, box_pad_y=10, scale=0.94),
            _node("n_acald_a", "C00084", "Acetaldehyde", 960, 466, label_pos="bottom", scale=0.88),
            _node("n_etoh_a", "C00469", "Ethanol", 1160, 466, label_pos="bottom", highlight_box=COLOR_SAGE, box_pad_x=16, box_pad_y=10, scale=0.92),
            _node("n_oaa_a", "C00036", "Oxaloacetate", 140, 466, label_pos="bottom", scale=0.90),
        ],
        "edges": [
            _edge("e_pyk_a", "n_pep_a", "n_pyr_a", from_anchor="right", to_anchor="left", regime="denovo", enzymes=[_enz("Pyk", "spd_0790", "R00200")], label_layout="below", label_dy=10,
                  cofactors=[_cf("cf_pyk_a", 0, [("C00008", "ADP")], [("C00002", "ATP")], side="top", t=0.5, arc_span=0.36, arc_depth=32)]),
            _edge("e_spxb_a", "n_pyr_a", "n_acp_a", from_anchor="right", to_anchor="left", regime="denovo",
                  enzymes=[_enz("SpxB", "spd_0636", "R00207", note="Major aerobic source of H₂O₂ in S. pneumoniae (pyruvate oxidase, EC 1.2.3.3).")], label_layout="below", label_dy=12,
                  cofactors=[_cf("cf_spxb", 0, [("C00007", "O₂"), ("C00009", "Pi")], [("C00027", "H₂O₂"), ("C00011", "CO₂")], side="top", t=0.45, arc_span=0.32, arc_depth=42)]),
            _edge("e_spxb_h2o2", "n_pyr_a", "n_h2o2_a", from_anchor="top", to_anchor="left", regime="neutral", dashed=True, routing="bezier", curve_dx=-16, curve_dy=-26,
                  enzymes=[_enz("aerobic flux", None, None)], label_layout="above", label_dx=-24, label_dy=-4),
            _edge("e_acka_a", "n_acp_a", "n_ace_a", from_anchor="right", to_anchor="left", regime="denovo",
                  enzymes=[_enz("AckA", "spd_1853", "R00315", note="Generates 1 ATP per acetate excreted; crucial for pneumococcal fitness.")], label_layout="below", label_dy=12,
                  cofactors=[_cf("cf_acka", 0, [("C00008", "ADP")], [("C00002", "ATP")], side="top", t=0.5, arc_span=0.36, arc_depth=36)]),
            _edge("e_pta_a", "n_accoa_a", "n_acp_a", from_anchor="top", to_anchor="bottom", regime="neutral",
                  enzymes=[_enz("Pta", "spd_0985", "R00230")], label_layout="tandem_right", label_dx=14,
                  cofactors=[_cf("cf_pta", 0, [("C00009", "Pi")], [("C00010", "CoA-SH")], side="left", t=0.46, arc_span=0.26, arc_depth=28, dx=-6, dy=-12)]),
            _edge("e_ldh_a", "n_pyr_a", "n_lac_a", from_anchor="bottom", to_anchor="top", regime="denovo",
                  enzymes=[_enz("Ldh", "spd_1078", "R00703")], label_layout="tandem_left", label_dx=-14,
                  cofactors=[_cf("cf_ldh", 0, [("C00004", "NADH + H⁺")], [("C00003", "NAD⁺")], side="right", t=0.44, arc_span=0.28, arc_depth=32, dy=-16)]),
            _edge("e_pfl_a", "n_pyr_a", "n_accoa_a", from_anchor="right", to_anchor="left", regime="neutral", routing="orthogonal", corner_radius=20,
                  waypoints=[{"x": 442, "y": 330}, {"x": 442, "y": 466}],
                  enzymes=[_enz("PflB", "spd_0420", "R00212", note="Anaerobic pyruvate formate-lyase (+ formate); paralog pfl=spd_0235, activating enzyme pflA=spd_1774."),
                           _enz("PdhABCD", "spd_1025-1028", "R00209", note="Aerobic pyruvate dehydrogenase (+ NADH, CO₂)")],
                  label_layout="tandem_right", label_dx=12, label_dy=10,
                  cofactors=[_cf("cf_pfl", 0, [("C00010", "CoA-SH")], [("C00058", "Formate")], side="left", t=0.62, arc_span=0.20, arc_depth=32, dx=0, dy=0)]),
            _edge("e_pfl_for", "n_pyr_a", "n_for_a", from_anchor="bottom", to_anchor="left", regime="neutral", dashed=True, routing="orthogonal", corner_radius=18, waypoints=[{"x": 405, "y": 550}]),
            _edge("e_adhe1", "n_accoa_a", "n_acald_a", from_anchor="right", to_anchor="left", regime="neutral",
                  enzymes=[_enz("AdhE", "spd_1834", "R00228")], label_layout="above", label_dx=0, label_dy=-14,
                  cofactors=[_cf("cf_adhe1", 0, [("C00004", "NADH + H⁺")], [("C00003", "NAD⁺"), ("C00010", "CoA-SH")], side="bottom", t=0.50, arc_span=0.28, arc_depth=28, dx=0, dy=0)]),
            _edge("e_adhe2", "n_acald_a", "n_etoh_a", from_anchor="right", to_anchor="left", regime="neutral",
                  enzymes=[_enz("AdhE / Adh", "spd_1834", "R00754")], label_layout="above", label_dx=10, label_dy=-14,
                  cofactors=[_cf("cf_adhe2", 0, [("C00004", "NADH + H⁺")], [("C00003", "NAD⁺")], side="bottom", t=0.58, arc_span=0.24, arc_depth=30, dx=22, dy=20)]),
            _edge("e_pyc_a", "n_pep_a", "n_oaa_a", from_anchor="bottom", to_anchor="top", regime="neutral",
                  enzymes=[_enz("Ppc", "spd_0953", "R00345", note="Anaplerotic oxaloacetate replenishment for Asp family (D39 lacks a TCA cycle).")], label_layout="tandem_left", label_dx=-12,
                  cofactors=[_cf("cf_ppc", 0, [("C00288", "HCO₃⁻")], [("C00009", "Pi")], side="right", t=0.5, arc_span=0.32, arc_depth=32)]),
        ],
        "annotations": [
            _annot("hdr_acka_main", "Mixed-acid & aerobic overflow", 90, 56, color=COLOR_DENOVO, font_weight="700", font_size=15, align="left"),
            _annot("hdr_atp_badge", "Substrate-level\n+1 ATP", 910, 148, color="#00A256", font_weight="700", font_size=13, align="center"),
        ],
    }


# ---------------------------------------------------------------------------
# 4. Featured Pathway (d): Membrane Glycerophospholipids & Cardiolipin (CdsA)
# ---------------------------------------------------------------------------
def build_phospholipid_cdsa() -> dict[str, Any]:
    return {
        "id": "phospholipid_cdsa",
        "title": "Membrane Glycerophospholipids & Cardiolipin (CdsA)",
        "shortTitle": "Membrane Glycerophospholipids & Cardiolipin (CdsA)",
        "subtitle": "PlsXYC, CdsA, PgsA, PgpB & Cls",
        "chapter": CHAPTER_CORE,
        "category": "featured",
        "description": (
            "Phospholipid biogenesis in S. pneumoniae D39 from glycerol-3-phosphate and "
            "acyl-ACP through PlsX/PlsY/PlsC, CDP-DAG activation by CdsA (spd_0244), "
            "phosphatidylglycerol synthesis (PgsA, spd_1560/PgpB), and cardiolipin formation (Cls)."
        ),
        "canvas": {"width": 1340, "height": 660, "showMembrane": True, "membraneY": 132, "membraneHeight": 46, "extracellularLabel": "Extracellular", "cytoplasmLabel": "Cytoplasm"},
        "regions": [{"id": "reg_cdsa_hub", "type": "subpathway", "label": "CDP-DAG & anionic lipid branch", "x": 555, "y": 244, "w": 725, "h": 228, "fill": COLOR_LAVENDER, "labelColor": "#000000"}],
        "transporters": [],
        "nodes": [
            _node("n_dhap_p", "C00111", "DHAP", 118, 578, label_pos="bottom", scale=0.90),
            _node("n_g3p_p", "C00093", "sn-G3P", 118, 355, label_pos="left", label_dx=-6, scale=0.92),
            _node("n_acyl_acp_p", "ACYL_ACP", "Acyl-ACP", 310, 578, label_pos="bottom", scale=0.86),
            _node("n_acylp_p", "ACYL_PO4", "Acyl-PO₄", 310, 472, show_structure=True, render_mode="chem", label_pos="left", label_dx=-8, scale=0.82),
            _node("n_lpa_p", "C00681", "1-Acyl-G3P\n(LPA)", 310, 355, show_structure=True, render_mode="chem", label_pos="top", label_dy=-4, scale=0.80),
            _node("n_pa_p", "C00416", "Phosphatidic acid\n(PA)", 490, 355, label_pos="bottom", label_dy=4, highlight_box=COLOR_SAGE, box_pad_x=14, box_pad_y=10, scale=0.80),
            _node("n_cdpdag_p", "C00269", "CDP-DAG", 685, 355, label_pos="bottom", label_dy=4, highlight_box=COLOR_SAGE, box_pad_x=14, box_pad_y=10, scale=0.80),
            _node("n_pgp_p", "C03892", "PGP", 895, 355, show_structure=True, render_mode="chem", label_pos="bottom", label_dy=4, scale=0.74),
            _node("n_pg_p", "C00344", "Phosphatidylglycerol\n(PG)", 1110, 355, label_pos="bottom", label_dy=4, highlight_box=COLOR_SAGE, box_pad_x=14, box_pad_y=10, scale=0.80),
            _node("n_cl_p", "C05980", "Cardiolipin\n(CL)", 1140, 548, label_pos="bottom", label_dy=4, highlight_box=COLOR_SAGE, box_pad_x=14, box_pad_y=10, scale=0.78),
            _node("n_mem_pg", "C00344", "Membrane bilayer\n(PG / CL / glycolipids)", 1110, 92, show_structure=False, render_mode="label_only", label_pos="center"),
        ],
        "edges": [
            _edge("e_gpsa", "n_dhap_p", "n_g3p_p", from_anchor="top", to_anchor="bottom", regime="denovo", enzymes=[_enz("GpsA", "spd_1918", "R00842")], label_layout="tandem_left", label_dx=-12,
                  cofactors=[_cf("cf_gpsa", 0, [("C00005", "NAD(P)H")], [("C00006", "NAD(P)⁺")], side="right", t=0.5, arc_span=0.34, arc_depth=32)]),
            _edge("e_plsx", "n_acyl_acp_p", "n_acylp_p", from_anchor="top", to_anchor="bottom", regime="denovo", enzymes=[_enz("PlsX", "spd_0043", "R12240")], label_layout="tandem_right", label_dx=12,
                  cofactors=[_cf("cf_plsx", 0, [("C00009", "Pi")], [("ACP_SH", "ACP-SH")], side="left", t=0.5, arc_span=0.34, arc_depth=30)]),
            _edge("e_plsy_in", "n_acylp_p", "n_lpa_p", from_anchor="top", to_anchor="bottom", regime="denovo", dashed=True),
            _edge("e_plsy", "n_g3p_p", "n_lpa_p", from_anchor="right", to_anchor="left", regime="denovo", enzymes=[_enz("PlsY", "spd_0745", "R00851")], label_layout="above", label_dy=-10,
                  cofactors=[_cf("cf_plsy", 0, [], [("C00009", "Pi")], side="top", t=0.55, arc_span=0.28, arc_depth=32, dy=-12)]),
            _edge("e_plsc", "n_lpa_p", "n_pa_p", from_anchor="right", to_anchor="left", regime="denovo", enzymes=[_enz("PlsC", "spd_1437", "R02241")], label_layout="above", label_dy=-10,
                  cofactors=[_cf("cf_plsc", 0, [("ACYL_ACP", "Acyl-ACP")], [("ACP_SH", "ACP-SH")], side="bottom", t=0.5, arc_span=0.34, arc_depth=34)]),
            _edge("e_cdsa", "n_pa_p", "n_cdpdag_p", from_anchor="right", to_anchor="left", regime="denovo",
                  enzymes=[_enz("CdsA", "spd_0244", "R01799", note="Essential phosphatidate cytidylyltransferase (TM=7, EC 2.7.7.41).")], label_layout="above", label_dy=-12,
                  cofactors=[_cf("cf_cdsa", 0, [("C00063", "CTP")], [("C00013", "PPi")], side="bottom", t=0.5, arc_span=0.36, arc_depth=34)]),
            _edge("e_pgsa", "n_cdpdag_p", "n_pgp_p", from_anchor="right", to_anchor="left", regime="denovo",
                  enzymes=[_enz("PgsA", "spd_2049", "R01801")], label_layout="above", label_dy=-12,
                  cofactors=[_cf("cf_pgsa", 0, [("C00093", "sn-G3P")], [("C00055", "CMP")], side="bottom", t=0.44, arc_span=0.28, arc_depth=32, dx=-10)]),
            _edge("e_pgpb", "n_pgp_p", "n_pg_p", from_anchor="right", to_anchor="left", regime="denovo",
                  enzymes=[_enz("PGP ptase", "spd_1560", "R02029", note="HAD IIIA phosphatase (EC 3.1.3.27) catalyzing PGP → PG."), _enz("PgpB", "spd_0438", "R02029", note="PAP2 family phosphatase.")],
                  label_layout="above", label_dy=-30,
                  cofactors=[_cf("cf_pgpb", 0, [("C00001", "H₂O")], [("C00009", "Pi")], side="bottom", t=0.56, arc_span=0.28, arc_depth=32, dx=10)]),
            _edge("e_cls", "n_pg_p", "n_cl_p", from_anchor="bottom", to_anchor="top", regime="denovo",
                  enzymes=[_enz("Cls", "spd_0185", "R07390", note="Condenses two PG molecules into cardiolipin + glycerol.")], label_layout="tandem_left", label_dx=-14,
                  cofactors=[_cf("cf_cls", 0, [("C00344", "PG")], [("C00116", "Glycerol")], side="right", t=0.72, arc_span=0.24, arc_depth=28, dx=0, dy=0)]),
            _edge("e_pg_mem", "n_pg_p", "n_mem_pg", from_anchor="top", to_anchor="bottom", regime="salvage", dashed=True,
                  enzymes=[_enz("bilayer insertion", None, None)], label_layout="tandem_left", label_dx=-10, label_dy=12),
        ],
        "annotations": [_annot("hdr_pl_denovo", "De novo phospholipid\nbiosynthesis", 104, 240, color=COLOR_DENOVO, font_weight="700", font_size=15, align="left")],
    }


# ---------------------------------------------------------------------------
# 5. Featured Pathway (e): Glycolysis (EMP) & Pentose Phosphate Pathway
# ---------------------------------------------------------------------------
def build_central_glycolysis_ppp() -> dict[str, Any]:
    return {
        "id": "central_glycolysis_ppp",
        "title": "Glycolysis (EMP) & Pentose Phosphate Pathway",
        "shortTitle": "Glycolysis (EMP) & Pentose Phosphate Pathway",
        "subtitle": "Glucose to pyruvate, NADPH & PRPP",
        "chapter": CHAPTER_CORE,
        "category": "featured",
        "description": (
            "Embden–Meyerhof–Parnas glycolysis in S. pneumoniae D39 coupled to PTS glucose "
            "import and the oxidative/non-oxidative pentose phosphate pathway supplying "
            "ribose-5-phosphate and PRPP for nucleotide synthesis."
        ),
        "canvas": {"width": 1160, "height": 860, "showMembrane": True, "membraneY": 134, "membraneHeight": 46, "extracellularLabel": "Extracellular", "cytoplasmLabel": "Cytoplasm"},
        "regions": [{"id": "reg_ppp", "type": "subpathway", "label": "Pentose phosphate pathway", "x": 495, "y": 224, "w": 595, "h": 286, "fill": COLOR_LAVENDER, "labelColor": "#000000"}],
        "transporters": [{"id": "tx_pts_glc", "archetype": "pts", "label": "ManLMN (PTS)", "locus": "spd_0262-0264", "x": 215, "labelSide": "right",
                          "subunits": [{"id": "M", "fill": "#00A65F", "textColor": "#000000"}, {"id": "N", "fill": "#2AB9E7", "textColor": "#000000"}]}],
        "nodes": [
            _node("n_glc_ext_g", "C00031", "D-glucose", 215, 68, label_pos="top", highlight_box=COLOR_SAGE, box_pad_x=14, box_pad_y=8, scale=0.88),
            _node("n_g6p_g", "C00092", "D-glucose-6P", 215, 282, label_pos="left", label_dx=-10, highlight_box=COLOR_SAGE, box_pad_x=14, box_pad_y=8, scale=0.88),
            _node("n_f6p_g", "C00085", "Fructose-6P", 215, 408, label_pos="left", label_dx=-10, scale=0.86),
            _node("n_fbp_g", "C00354", "Fructose-1,6-BP", 215, 534, label_pos="left", label_dx=-10, scale=0.86),
            _node("n_gap_g", "C00118", "G3P (GAP)", 215, 660, label_pos="left", label_dx=-10, scale=0.86),
            _node("n_dhap_g", "C00111", "DHAP", 412, 660, label_pos="bottom", scale=0.86),
            _node("n_bpg_g", "C00236", "1,3-BPG", 412, 780, show_structure=False, render_mode="label_only", label_pos="center"),
            _node("n_3pg_g", "C00197", "3-PG", 572, 780, label_pos="bottom", scale=0.86),
            _node("n_2pg_g", "C00631", "2-PG", 726, 780, label_pos="bottom", scale=0.86),
            _node("n_pep_g", "C00074", "PEP", 880, 780, label_pos="bottom", highlight_box=COLOR_SAGE, box_pad_x=14, box_pad_y=8, scale=0.88),
            _node("n_pyr_g", "C00022", "Pyruvate", 1040, 780, label_pos="bottom", highlight_box=COLOR_SAGE, box_pad_x=16, box_pad_y=10, scale=0.92),
            _node("n_6pg_g", "C00345", "6-P-gluconate", 590, 282, label_pos="top", scale=0.86),
            _node("n_ru5p_g", "C00199", "Ribulose-5P", 778, 282, label_pos="top", scale=0.86),
            _node("n_r5p_g", "C00117", "Ribose-5P", 972, 282, label_pos="top", scale=0.86),
            _node("n_prpp_g", "C00119", "PRPP", 972, 444, label_pos="bottom", highlight_box=COLOR_SAGE, box_pad_x=16, box_pad_y=10, scale=0.88),
            _node("n_x5p_g", "C00231", "Xylulose-5P", 778, 444, label_pos="bottom", scale=0.86),
        ],
        "edges": [
            _edge("e_pts_glc", "n_glc_ext_g", "n_g6p_g", from_anchor="bottom", to_anchor="top", regime="salvage",
                  cofactors=[_cf("cf_pts", 0, [("C00074", "PEP")], [("C00022", "Pyruvate")], side="left", t=0.78, arc_span=0.14, arc_depth=34)]),
            _edge("e_pgi", "n_g6p_g", "n_f6p_g", from_anchor="bottom", to_anchor="top", regime="denovo", enzymes=[_enz("Pgi", "spd_1897", "R00771")], label_layout="tandem_right", label_dx=14),
            _edge("e_pfka", "n_f6p_g", "n_fbp_g", from_anchor="bottom", to_anchor="top", regime="denovo", enzymes=[_enz("PfkA", "spd_0789", "R00756")], label_layout="tandem_right", label_dx=14,
                  cofactors=[_cf("cf_pfk", 0, [("C00002", "ATP")], [("C00008", "ADP")], side="left", t=0.5, arc_span=0.34, arc_depth=30)]),
            _edge("e_fba", "n_fbp_g", "n_gap_g", from_anchor="bottom", to_anchor="top", regime="denovo", enzymes=[_enz("Fba", "spd_0526", "R01068")], label_layout="tandem_right", label_dx=14),
            _edge("e_tpia", "n_gap_g", "n_dhap_g", from_anchor="right", to_anchor="left", regime="neutral", enzymes=[_enz("TpiA", "spd_1404", "R01015")], label_layout="above", label_dy=-8),
            _edge("e_gapdh", "n_gap_g", "n_bpg_g", from_anchor="bottom", to_anchor="left", regime="denovo", routing="orthogonal", corner_radius=16,
                  enzymes=[_enz("Gap", "spd_1823", "R01061")], label_layout="below", label_dx=16, label_dy=10,
                  cofactors=[_cf("cf_gap", 0, [("C00003", "NAD⁺"), ("C00009", "Pi")], [("C00004", "NADH + H⁺")], side="top", t=0.55, arc_span=0.28, arc_depth=30)]),
            _edge("e_pgk", "n_bpg_g", "n_3pg_g", from_anchor="right", to_anchor="left", regime="denovo", enzymes=[_enz("Pgk", "spd_0445", "R01512")], label_layout="above", label_dy=-10,
                  cofactors=[_cf("cf_pgk", 0, [("C00008", "ADP")], [("C00002", "ATP")], side="bottom", t=0.5, arc_span=0.34, arc_depth=30)]),
            _edge("e_gpma", "n_3pg_g", "n_2pg_g", from_anchor="right", to_anchor="left", regime="denovo", enzymes=[_enz("GpmA", "spd_1468", "R01518")], label_layout="above", label_dy=-18),
            _edge("e_eno", "n_2pg_g", "n_pep_g", from_anchor="right", to_anchor="left", regime="denovo", enzymes=[_enz("Eno", "spd_1012", "R00658")], label_layout="above", label_dy=-10,
                  cofactors=[_cf("cf_eno", 0, [], [("C00001", "H₂O")], side="bottom", t=0.5, arc_span=0.30, arc_depth=26)]),
            _edge("e_pyk_g", "n_pep_g", "n_pyr_g", from_anchor="right", to_anchor="left", regime="denovo", enzymes=[_enz("Pyk", "spd_0790", "R00200")], label_layout="above", label_dy=-10,
                  cofactors=[_cf("cf_pyk_g", 0, [("C00008", "ADP")], [("C00002", "ATP")], side="bottom", t=0.5, arc_span=0.36, arc_depth=30)]),
            _edge("e_zwf_pgl", "n_g6p_g", "n_6pg_g", from_anchor="right", to_anchor="left", regime="denovo", mid_arrowheads=[0.5],
                  enzymes=[_enz("Zwf", "spd_1100", "R02736"), _enz("Pgl", "spd_1333", "R02035", note="6-phosphogluconolactonase (EC 3.1.1.31).")], label_layout="below", label_dy=10,
                  cofactors=[_cf("cf_zwf", 0, [("C00006", "NADP⁺")], [("C00005", "NADPH + H⁺")], side="top", t=0.45, arc_span=0.28, arc_depth=32)]),
            _edge("e_gnd", "n_6pg_g", "n_ru5p_g", from_anchor="right", to_anchor="left", regime="denovo", enzymes=[_enz("Gnd", "spd_0343", "R01528")], label_layout="below", label_dy=10,
                  cofactors=[_cf("cf_gnd", 0, [("C00006", "NADP⁺")], [("C00005", "NADPH"), ("C00011", "CO₂")], side="top", t=0.5, arc_span=0.34, arc_depth=32)]),
            _edge("e_rpia", "n_ru5p_g", "n_r5p_g", from_anchor="right", to_anchor="left", regime="denovo", enzymes=[_enz("RpiA", "spd_0723", "R01056")], label_layout="below", label_dy=10),
            _edge("e_prsa", "n_r5p_g", "n_prpp_g", from_anchor="bottom", to_anchor="top", regime="denovo", enzymes=[_enz("PrsA", "spd_0033", "R01049")], label_layout="tandem_right", label_dx=12,
                  cofactors=[_cf("cf_prsa", 0, [("C00002", "ATP")], [("C00020", "AMP")], side="left", t=0.5, arc_span=0.34, arc_depth=30)]),
            _edge("e_rpe", "n_ru5p_g", "n_x5p_g", from_anchor="bottom", to_anchor="top", regime="neutral", enzymes=[_enz("Rpe", "spd_1780", "R01529")], label_layout="tandem_left", label_dx=-12),
            _edge("e_tkt_tal", "n_x5p_g", "n_f6p_g", from_anchor="left", to_anchor="right", regime="neutral", dashed=True, routing="orthogonal", corner_radius=18,
                  waypoints=[{"x": 465, "y": 444}, {"x": 465, "y": 408}],
                  enzymes=[_enz("Tkt", "spd_1839", "R01067"), _enz("TalC", "spd_0236", "R01827", note="Putative transaldolase (EC 2.2.1.2).")], label_layout="below", label_dx=-10, label_dy=10),
        ],
        "annotations": [_annot("hdr_emp", "EMP glycolysis\n(net +2 ATP, +2 NADH)", 350, 212, color=COLOR_DENOVO, font_weight="700", font_size=14, align="left")],
    }


# ---------------------------------------------------------------------------
# Dedicated Wave 2 Curated D39 Systems Maps (stored in data/atlas_pathways.json)
# ---------------------------------------------------------------------------
def build_d39_fasii() -> dict[str, Any]:
    return {
        "id": "d39_fasii",
        "title": "Type II Fatty Acid Biosynthesis (FASII: FabT, FabM & FabK)",
        "shortTitle": "Type II Fatty Acid Biosynthesis (FASII: FabT, FabM & FabK)",
        "subtitle": "AccABCD, FabD/H/G/Z, FabM isomerase & FMN-FabK reductase",
        "chapter": CHAPTER_LIPID,
        "category": "kegg",
        "description": (
            "S. pneumoniae D39 lacks canonical FabI and FabA; instead it uses FMN-dependent "
            "FabK (spd_0382) for enoyl-ACP reduction and FabM (spd_0378) for unsaturated "
            "trans-2 → cis-3-decenoyl-ACP isomerization, repressed by MarR regulator FabT (spd_0379)."
        ),
        "canvas": {"width": 1360, "height": 740, "showMembrane": False, "membraneY": 120, "membraneHeight": 46, "extracellularLabel": "Extracellular", "cytoplasmLabel": "Cytoplasm"},
        "regions": [
            {"id": "reg_fas_elong", "type": "subpathway", "label": "FASII elongation cycle (FabF / FabG / FabZ / FabK)", "x": 500, "y": 165, "w": 790, "h": 345, "fill": COLOR_LAVENDER, "labelColor": "#000000"},
        ],
        "transporters": [],
        "nodes": [
            _node("f_accoa", "C00024", "Acetyl-CoA", 155, 220, label_pos="top", highlight_box=COLOR_SAGE, scale=0.84),
            _node("f_malcoa", "C00083", "Malonyl-CoA", 155, 440, label_pos="bottom", highlight_box=COLOR_SAGE, scale=0.84),
            _node("f_malacp", "MALONYL_ACP", "Malonyl-ACP", 400, 440, show_structure=True, render_mode="chem", label_pos="bottom", scale=0.88),
            _node("f_3oxo", "ACETOACETYL_ACP", "3-Oxoacyl-ACP", 650, 265, show_structure=True, render_mode="chem", label_pos="top", scale=0.90),
            _node("f_3oh", "HYDROXYACYL_ACP", "3-Hydroxyacyl-ACP", 1050, 265, show_structure=True, render_mode="chem", label_pos="top", scale=0.90),
            _node("f_enoyl", "ENOYL_ACP", "trans-2-Enoyl-ACP", 1050, 440, show_structure=True, render_mode="chem", label_pos="right", label_dx=8, scale=0.90),
            _node("f_sat", "ACYL_ACP", "Acyl-ACP (Cₙ₊₂)", 650, 440, show_structure=True, render_mode="chem", label_pos="bottom", highlight_box=COLOR_SAGE, scale=0.90),
            _node("f_unsat", "CIS3_DECENOYL_ACP", "cis-3-Decenoyl-ACP\n(unsaturated branch)", 1050, 625, show_structure=True, render_mode="chem", label_pos="bottom", scale=0.92),
            _node("f_fabt", "C00024", "FabT (spd_0379)\nMarR repressor", 330, 118, show_structure=False, render_mode="label_only", label_pos="center"),
        ],
        "edges": [
            _edge("e_acc", "f_accoa", "f_malcoa", from_anchor="bottom", to_anchor="top", regime="denovo",
                  enzymes=[_enz("AccABCD", "spd_0386, spd_0388-0390", "R00742", note="AccB=spd_0386, AccC=spd_0388, AccD=spd_0389, AccA=spd_0390 (spd_0387 is fabZ).")],
                  label_layout="tandem_right", label_dx=14,
                  cofactors=[_cf("cf_acc", 0, [("C00002", "ATP"), ("C00288", "HCO₃⁻")], [("C00008", "ADP"), ("C00009", "Pi")], side="left", t=0.5, arc_span=0.34, arc_depth=34)]),
            _edge("e_fabd", "f_malcoa", "f_malacp", from_anchor="right", to_anchor="left", regime="denovo",
                  enzymes=[_enz("FabD", "spd_0383", "R01626")], label_layout="below", label_dy=12,
                  cofactors=[_cf("cf_fabd", 0, [("ACP_SH", "ACP-SH")], [("C00010", "CoA-SH")], side="top", t=0.5, arc_span=0.32, arc_depth=30)]),
            _edge("e_fabh", "f_malacp", "f_3oxo", from_anchor="top", to_anchor="left", regime="denovo", routing="orthogonal", corner_radius=18,
                  enzymes=[_enz("FabH", "spd_0380", "R10707", note="Initiating 3-oxoacyl-ACP synthase III.")], label_layout="above", label_dy=-10),
            _edge("e_fabg", "f_3oxo", "f_3oh", from_anchor="right", to_anchor="left", regime="denovo",
                  enzymes=[_enz("FabG", "spd_0384", "R04533")], label_layout="above", label_dy=-12,
                  cofactors=[_cf("cf_fabg", 0, [("C00005", "NADPH + H⁺")], [("C00006", "NADP⁺")], side="bottom", t=0.5, arc_span=0.34, arc_depth=30)]),
            _edge("e_fabz", "f_3oh", "f_enoyl", from_anchor="bottom", to_anchor="top", regime="denovo",
                  enzymes=[_enz("FabZ", "spd_0387", "R04536")], label_layout="tandem_right", label_dx=14,
                  cofactors=[_cf("cf_fabz", 0, [], [("C00001", "H₂O")], side="left", t=0.5, arc_span=0.30, arc_depth=28)]),
            _edge("e_fabk", "f_enoyl", "f_sat", from_anchor="left", to_anchor="right", regime="denovo",
                  enzymes=[_enz("FabK", "spd_0382", "R04534", note="FMN-dependent enoyl-ACP reductase replacing canonical FabI (Marrakchi et al. 2002 JBC).")],
                  label_layout="below", label_dy=12,
                  cofactors=[_cf("cf_fabk", 0, [("C00004", "NADH + H⁺")], [("C00003", "NAD⁺")], side="top", t=0.5, arc_span=0.34, arc_depth=30)]),
            _edge("e_fabf", "f_sat", "f_3oxo", from_anchor="top", to_anchor="bottom", regime="neutral",
                  enzymes=[_enz("FabF", "spd_0385", "R04535", note="Elongates acyl-ACP by 2C per cycle.")], label_layout="tandem_left", label_dx=-14),
            _edge("e_fabm", "f_enoyl", "f_unsat", from_anchor="bottom", to_anchor="top", regime="salvage",
                  enzymes=[_enz("FabM", "spd_0378", "R07639", note="trans-2,cis-3-decenoyl-ACP isomerase replacing canonical FabA.")], label_layout="tandem_right", label_dx=14),
            _edge("e_fabt_reg", "f_fabt", "f_3oxo", from_anchor="right", to_anchor="top", regime="inhibition", inhibition=True, dashed=True,
                  enzymes=[_enz("negative feedback", None, None)], label_layout="above", label_dy=-8),
        ],
        "annotations": [
            _annot("hdr_fasii", "S. pneumoniae D39 FASII\n(No FabI / No FabA)", 92, 62, color=COLOR_DENOVO, font_weight="700", font_size=15, align="left"),
        ],
    }


def build_d39_mevalonate_undpp() -> dict[str, Any]:
    return {
        "id": "d39_mevalonate_undpp",
        "title": "Mevalonate Pathway & Undecaprenyl-PP Carrier Cycle",
        "shortTitle": "Mevalonate Pathway & Undecaprenyl-PP Carrier Cycle",
        "subtitle": "Exclusive MVA route (no MEP) → IPP/FPP → Und-PP / Und-P",
        "chapter": CHAPTER_LIPID,
        "category": "kegg",
        "description": (
            "S. pneumoniae D39 synthesizes isoprenoids exclusively via the mevalonate (MVA) "
            "pathway (Wilding et al. 2000 J Bacteriol; lacks MEP enzymes). Feeds FPP into "
            "UppS (spd_0243) for Und-PP/Und-P lipid carrier cycling used by CPS2, PG, and TA."
        ),
        "canvas": {"width": 1240, "height": 680, "showMembrane": True, "membraneY": 136, "membraneHeight": 46, "extracellularLabel": "Extracellular", "cytoplasmLabel": "Cytoplasm"},
        "regions": [
            {"id": "reg_mva", "type": "subpathway", "label": "Mevalonate pathway (exclusive; no MEP in D39)", "x": 85, "y": 235, "w": 775, "h": 350, "fill": COLOR_LAVENDER, "labelColor": "#000000"},
        ],
        "transporters": [
            {"id": "tx_upta", "archetype": "mfs", "label": "UptA", "locus": "spd_1530", "x": 1030, "labelSide": "left", "subunits": [{"id": "UptA", "fill": "#2AB9E7", "textColor": "#000000"}]},
        ],
        "nodes": [
            _node("m_accoa", "C00024", "Acetyl-CoA", 190, 320, label_pos="top", highlight_box=COLOR_SAGE, scale=0.82),
            _node("m_hmg", "C00356", "(S)-HMG-CoA", 460, 320, label_pos="top", scale=0.80),
            _node("m_mva", "C00418", "(R)-Mevalonate", 730, 320, label_pos="top", highlight_box=COLOR_SAGE, scale=0.84),
            _node("m_mvap", "C01107", "Mevalonate-5P", 730, 500, label_pos="bottom", scale=0.82),
            _node("m_mvapp", "C01143", "Mevalonate-5PP", 460, 500, label_pos="bottom", scale=0.82),
            _node("m_ipp", "C00129", "IPP / DMAPP", 190, 500, label_pos="bottom", highlight_box=COLOR_SAGE, scale=0.86),
            _node("m_fpp", "C00448", "Farnesyl-PP (FPP)", 980, 500, label_pos="bottom", scale=0.82),
            _node("m_undpp", "UND_PP", "Undecaprenyl-PP\n(Und-PP)", 1030, 320, label_pos="right", label_dx=10, highlight_box=COLOR_SAGE, scale=0.88),
            _node("m_undp", "UND_P", "Und-P (membrane\nPG/CPS2/TA carrier)", 1030, 82, label_pos="top", scale=0.86),
        ],
        "edges": [
            _edge("e_mvas", "m_accoa", "m_hmg", from_anchor="right", to_anchor="left", regime="denovo",
                  enzymes=[_enz("MvaS", "spd_1537", "R01978")], label_layout="below", label_dy=12,
                  cofactors=[_cf("cf_mvas", 0, [("C00024", "Acetyl-CoA")], [("C00010", "CoA-SH")], side="top", t=0.5, arc_span=0.32, arc_depth=28)]),
            _edge("e_mvaa", "m_hmg", "m_mva", from_anchor="right", to_anchor="left", regime="denovo",
                  enzymes=[_enz("MvaA", "spd_1536", "R02082")], label_layout="below", label_dy=12,
                  cofactors=[_cf("cf_mvaa", 0, [("C00005", "2 NADPH")], [("C00006", "2 NADP⁺")], side="top", t=0.5, arc_span=0.32, arc_depth=28)]),
            _edge("e_mvk", "m_mva", "m_mvap", from_anchor="bottom", to_anchor="top", regime="denovo",
                  enzymes=[_enz("MvaK1 (Mvk)", "spd_0346", "R02245")], label_layout="tandem_right", label_dx=12,
                  cofactors=[_cf("cf_mvk", 0, [("C00002", "ATP")], [("C00008", "ADP")], side="left", t=0.5, arc_span=0.34, arc_depth=30)]),
            _edge("e_mvak2", "m_mvap", "m_mvapp", from_anchor="left", to_anchor="right", regime="denovo",
                  enzymes=[_enz("MvaK2", "spd_0348", "R03245")], label_layout="above", label_dy=-12,
                  cofactors=[_cf("cf_mvak2", 0, [("C00002", "ATP")], [("C00008", "ADP")], side="bottom", t=0.5, arc_span=0.32, arc_depth=28)]),
            _edge("e_mvad", "m_mvapp", "m_ipp", from_anchor="left", to_anchor="right", regime="denovo",
                  enzymes=[_enz("MvaD", "spd_0347", "R01121"), _enz("Fni (Idi)", "spd_0349", "R01123", note="Type 2 IPP isomerase.")],
                  label_layout="above", label_dy=-14,
                  cofactors=[_cf("cf_mvad", 0, [("C00002", "ATP")], [("C00008", "ADP"), ("C00011", "CO₂")], side="bottom", t=0.5, arc_span=0.32, arc_depth=28)]),
            _edge("e_ispa", "m_ipp", "m_fpp", from_anchor="bottom", to_anchor="bottom", regime="denovo", routing="orthogonal", corner_radius=20,
                  waypoints=[{"x": 190, "y": 635}, {"x": 980, "y": 635}],
                  enzymes=[_enz("IspA", "spd_1065", "R02003", note="Farnesyl diphosphate synthase (2× IPP + DMAPP → FPP).")],
                  label_layout="above", label_dy=-10),
            _edge("e_upps", "m_fpp", "m_undpp", from_anchor="top", to_anchor="bottom", regime="denovo",
                  enzymes=[_enz("UppS", "spd_0243", "R06447", note="cis-prenyltransferase (8× IPP + FPP → Und-PP).")],
                  label_layout="tandem_right", label_dx=12,
                  cofactors=[_cf("cf_upps", 0, [("C00129", "8 IPP")], [("C00013", "8 PPi")], side="left", t=0.5, arc_span=0.30, arc_depth=28)]),
            _edge("e_bacA", "m_undpp", "m_undp", from_anchor="top", to_anchor="bottom", regime="salvage",
                  enzymes=[_enz("UppP (BacA)", "spd_0417", "R05627"), _enz("PgpB", "spd_0438", "R05627")],
                  label_layout="tandem_right", label_dx=12,
                  cofactors=[_cf("cf_baca", 0, [("C00001", "H₂O")], [("C00009", "Pi")], side="left", t=0.72, arc_span=0.14, arc_depth=30)]),
        ],
        "annotations": [
            _annot("hdr_mva", "Exclusive Mevalonate\n→ Und-PP cycle", 98, 66, color=COLOR_DENOVO, font_weight="700", font_size=15, align="left"),
        ],
    }


def build_d39_pts_import() -> dict[str, Any]:
    return {
        "id": "d39_pts_import",
        "title": "PTS Sugar Import & Phosphorylation Cascade",
        "shortTitle": "PTS Sugar Import & Phosphorylation Cascade",
        "subtitle": "EI (PtsI) / HPr (PtsH) relay → ManLMN, LacFE, TreP, CelC & MtlA/F",
        "chapter": CHAPTER_TX,
        "category": "kegg",
        "description": (
            "Phosphoenolpyruvate-dependent carbohydrate phosphotransferase (PTS) network in "
            "S. pneumoniae D39, coupling PEP → Pyruvate phosphorylation via PtsI (spd_1039) and "
            "HPr (spd_1040) to uptake of glucose/mannose, lactose, trehalose, cellobiose, and mannitol."
        ),
        "canvas": {"width": 1390, "height": 650, "showMembrane": True, "membraneY": 168, "membraneHeight": 46, "extracellularLabel": "Extracellular", "cytoplasmLabel": "Cytoplasm"},
        "regions": [{"id": "reg_pts_relay", "type": "subpathway", "label": "Shared EI / HPr phospho-relay (spd_1039-1040)", "x": 120, "y": 482, "w": 1150, "h": 126, "fill": COLOR_LAVENDER, "labelColor": "#000000"}],
        "transporters": [
            {"id": "tx_man", "archetype": "pts", "label": "ManLMN", "locus": "spd_0262-0264", "x": 195, "labelSide": "right", "subunits": [{"id": "M", "fill": "#00A65F", "textColor": "#000000"}, {"id": "N", "fill": "#2AB9E7", "textColor": "#000000"}]},
            {"id": "tx_lac", "archetype": "pts", "label": "LacFE", "locus": "spd_0426, spd_0428", "x": 430, "labelSide": "right", "subunits": [{"id": "F", "fill": "#F6AA2B", "textColor": "#000000"}, {"id": "E", "fill": "#EC3780", "textColor": "#000000"}]},
            {"id": "tx_tre", "archetype": "pts", "label": "TreP", "locus": "spd_1664", "x": 665, "labelSide": "right", "subunits": [{"id": "II", "fill": "#007CED", "textColor": "#000000"}]},
            {"id": "tx_cel", "archetype": "pts", "label": "CelC", "locus": "spd_0424", "x": 900, "labelSide": "right", "subunits": [{"id": "C", "fill": "#B88E62", "textColor": "#000000"}]},
            {"id": "tx_mtl", "archetype": "pts", "label": "MtlA/F", "locus": "spd_0360, spd_0362", "x": 1155, "labelSide": "right", "subunits": [{"id": "A", "fill": "#00A65F", "textColor": "#000000"}]},
        ],
        "nodes": [
            _node("p_glc_e", "C00031", "D-glucose /\nD-mannose", 195, 74, label_pos="top", scale=0.78),
            _node("p_lac_e", "C00243", "Lactose", 430, 74, label_pos="top", scale=0.76),
            _node("p_tre_e", "C01083", "Trehalose", 665, 74, label_pos="top", scale=0.76),
            _node("p_cel_e", "C00185", "Cellobiose", 900, 74, label_pos="top", scale=0.76),
            _node("p_mtl_e", "C00392", "Mannitol", 1155, 74, label_pos="top", scale=0.78),
            _node("p_g6p_c", "C00092", "Glucose-6P", 195, 348, show_structure=True, render_mode="chem", label_pos="bottom", highlight_box=COLOR_SAGE, scale=0.80),
            _node("p_lacp_c", "C05396", "Lactose-6'-P", 430, 348, show_structure=True, render_mode="chem", label_pos="bottom", highlight_box=COLOR_SAGE, scale=0.74),
            _node("p_trep_c", "C00689", "Trehalose-6P", 665, 348, show_structure=True, render_mode="chem", label_pos="bottom", highlight_box=COLOR_SAGE, scale=0.72),
            _node("p_celp_c", "C04534", "Cellobiose-6'-P", 900, 348, show_structure=True, render_mode="chem", label_pos="bottom", highlight_box=COLOR_SAGE, scale=0.74),
            _node("p_mtlp_c", "C00644", "Mannitol-1P", 1155, 348, show_structure=True, render_mode="chem", label_pos="bottom", highlight_box=COLOR_SAGE, scale=0.78),
            _node("p_pep", "C00074", "PEP", 300, 550, label_pos="bottom", highlight_box=COLOR_SAGE, scale=0.80),
            _node("p_pyr", "C00022", "Pyruvate", 1000, 550, label_pos="bottom", highlight_box=COLOR_SAGE, scale=0.80),
        ],
        "edges": [
            _edge("e_pts_man", "p_glc_e", "p_g6p_c", from_anchor="bottom", to_anchor="top", regime="salvage"),
            _edge("e_pts_lac", "p_lac_e", "p_lacp_c", from_anchor="bottom", to_anchor="top", regime="salvage"),
            _edge("e_pts_tre", "p_tre_e", "p_trep_c", from_anchor="bottom", to_anchor="top", regime="salvage"),
            _edge("e_pts_cel", "p_cel_e", "p_celp_c", from_anchor="bottom", to_anchor="top", regime="salvage"),
            _edge("e_pts_mtl", "p_mtl_e", "p_mtlp_c", from_anchor="bottom", to_anchor="top", regime="salvage"),
            _edge("e_pts_relay", "p_pep", "p_pyr", from_anchor="right", to_anchor="left", regime="denovo",
                  enzymes=[_enz("PtsI (EI)", "spd_1039", "R02630"), _enz("PtsH (HPr)", "spd_1040", "R02630")],
                  label_layout="above", label_dy=-10),
        ],
        "annotations": [],
    }


def build_d39_abc_import() -> dict[str, Any]:
    return {
        "id": "d39_abc_import",
        "title": "ABC Nutrient Importers (Amino Acids, Peptides, Sugars & Metals)",
        "shortTitle": "ABC Nutrient Importers (Amino Acids, Peptides, Sugars & Metals)",
        "subtitle": "AmiACDEF, AliAB, LysXY, GlnPQ, LivJHMGF, MalXCD, RafEFG & PsaBCA",
        "chapter": CHAPTER_TX,
        "category": "kegg",
        "description": (
            "Primary ATP-binding cassette (ABC) nutrient acquisition complexes in S. pneumoniae D39, "
            "each hydrolyzing ATP → ADP + Pi to import essential amino acids, oligopeptides, "
            "maltodextrins/raffinose, and Mn²⁺ across the phospholipid bilayer."
        ),
        "canvas": {"width": 1360, "height": 540, "showMembrane": True, "membraneY": 168, "membraneHeight": 46, "extracellularLabel": "Extracellular", "cytoplasmLabel": "Cytoplasm"},
        "regions": [],
        "transporters": [
            {"id": "tx_a_ami", "archetype": "abc_5sub", "label": "AmiACDEF", "locus": "spd_1667-1671", "x": 165, "labelSide": "right", "subunits": AMI_SUBUNITS},
            {"id": "tx_a_lys", "archetype": "abc_fused", "label": "LysXY", "locus": "spd_0411-0412", "x": 405, "labelSide": "right", "subunits": LYSXY_SUBUNITS},
            {"id": "tx_a_gln", "archetype": "abc_fused", "label": "GlnPQ", "locus": "spd_1098-1099", "x": 645, "labelSide": "right", "subunits": GLNPQ_SUBUNITS},
            {"id": "tx_a_liv", "archetype": "abc_5sub", "label": "LivJHMGF", "locus": "spd_0652-0656", "x": 885, "labelSide": "right", "subunits": AMI_SUBUNITS},
            {"id": "tx_a_mal", "archetype": "abc_5sub", "label": "MalXCD", "locus": "spd_1934-1936", "x": 1160, "labelSide": "right", "subunits": [
                {"id": "X", "fill": "#00A65F", "textColor": "#000000"}, {"id": "C", "fill": "#2AB9E7", "textColor": "#000000"}, {"id": "D", "fill": "#F6AA2B", "textColor": "#000000"},
            ]},
        ],
        "nodes": [
            _node("a_oligo_e", "POLY_OLIGOPEPTIDE", "Oligopeptides\n(AliA/AliB)", 165, 74, label_pos="top", scale=0.84),
            _node("a_lys_e", "C00047", "L-lysine", 405, 74, label_pos="top", scale=0.86),
            _node("a_gln_e", "C00064", "L-glutamine /\nL-glutamate", 645, 74, label_pos="top", scale=0.86),
            _node("a_leu_e", "C00123", "BCAAs\n(Leu, Ile, Val)", 885, 74, label_pos="top", scale=0.86),
            _node("a_mal_e", "C00208", "Maltose /\nmaltodextrins", 1160, 74, label_pos="top", scale=0.84),
            _node("a_oligo_c", "POLY_OLIGOPEPTIDE", "Oligopeptides", 165, 342, show_label=False, scale=0.84),
            _node("a_lys_c", "C00047", "L-lysine", 405, 342, label_pos="bottom", highlight_box=COLOR_SAGE, scale=0.86),
            _node("a_gln_c", "C00064", "L-Gln / L-Glu", 645, 342, label_pos="bottom", highlight_box=COLOR_SAGE, scale=0.86),
            _node("a_leu_c", "C00123", "Leu / Ile / Val", 885, 342, label_pos="bottom", highlight_box=COLOR_SAGE, scale=0.86),
            _node("a_mal_c", "C00208", "Maltose\n(→ Glc / G1P)", 1160, 342, label_pos="bottom", highlight_box=COLOR_SAGE, scale=0.84),
        ],
        "edges": [
            _edge("e_abc_ami", "a_oligo_e", "a_oligo_c", from_anchor="bottom", to_anchor="top", regime="salvage",
                  cofactors=[_cf("cf_ab1", 0, [("C00002", "ATP")], [("C00008", "ADP"), ("C00009", "Pi")], side="right", t=0.72, arc_span=0.18, arc_depth=28)]),
            _edge("e_abc_lys", "a_lys_e", "a_lys_c", from_anchor="bottom", to_anchor="top", regime="salvage",
                  cofactors=[_cf("cf_ab2", 0, [("C00002", "ATP")], [("C00008", "ADP"), ("C00009", "Pi")], side="right", t=0.72, arc_span=0.18, arc_depth=28)]),
            _edge("e_abc_gln", "a_gln_e", "a_gln_c", from_anchor="bottom", to_anchor="top", regime="salvage",
                  cofactors=[_cf("cf_ab3", 0, [("C00002", "ATP")], [("C00008", "ADP"), ("C00009", "Pi")], side="right", t=0.72, arc_span=0.18, arc_depth=28)]),
            _edge("e_abc_liv", "a_leu_e", "a_leu_c", from_anchor="bottom", to_anchor="top", regime="salvage",
                  cofactors=[_cf("cf_ab4", 0, [("C00002", "ATP")], [("C00008", "ADP"), ("C00009", "Pi")], side="right", t=0.72, arc_span=0.18, arc_depth=28)]),
            _edge("e_abc_mal", "a_mal_e", "a_mal_c", from_anchor="bottom", to_anchor="top", regime="salvage",
                  cofactors=[_cf("cf_ab5", 0, [("C00002", "ATP")], [("C00008", "ADP"), ("C00009", "Pi")], side="left", t=0.72, arc_span=0.18, arc_depth=28)]),
        ],
        "annotations": [
            _annot("hdr_abc_note", "Also in D39: RafEFG (spd_1675-1677, raffinose) · PsaBCA (spd_1461-1463, Mn²⁺) · PiuA (spd_1652, Fe/heme)", 650, 470, color="#4B5563", font_weight="600", font_size=13, align="center"),
        ],
    }


def build_d39_redox_atpase() -> dict[str, Any]:
    return {
        "id": "d39_redox_atpase",
        "title": "Redox Balance, Peroxide (SpxB, LctO, Nox) & Reverse F1F0-ATPase",
        "shortTitle": "Redox Balance, Peroxide (SpxB, LctO, Nox) & Reverse F1F0-ATPase",
        "subtitle": "No respiratory ETC; AtpCDGAHFBE pumps H⁺ using glycolytic ATP",
        "chapter": CHAPTER_NUC,
        "category": "kegg",
        "description": (
            "S. pneumoniae D39 lacks both a TCA cycle and a respiratory electron transport chain. "
            "Instead, it balances NADH via Ldh and H₂O-forming Nox (spd_1298), generates H₂O₂ via "
            "SpxB (spd_0636) and LctO (spd_0621), detoxifies ROS via SodA/TpxD, and runs "
            "F1F0-ATPase (spd_1334-1341) in reverse as an ATP-driven H⁺ efflux pump."
        ),
        "canvas": {"width": 1200, "height": 580, "showMembrane": True, "membraneY": 162, "membraneHeight": 46, "extracellularLabel": "Extracellular", "cytoplasmLabel": "Cytoplasm"},
        "regions": [{"id": "reg_ros", "type": "subpathway", "label": "O₂ / H₂O₂ & ROS detoxification", "x": 90, "y": 248, "w": 755, "h": 270, "fill": COLOR_LAVENDER, "labelColor": "#000000"}],
        "transporters": [
            {"id": "tx_atpase", "archetype": "mfs", "label": "F₁F₀-ATPase", "locus": "spd_1334-1341", "x": 1020, "labelSide": "left",
             "subunits": [{"id": "ATP", "fill": "#EC3780", "textColor": "#000000"}],
             "note": "TX_F1F0_ATPASE_H_EFFLUX: reverse ATP-driven H⁺ efflux pump maintaining intracellular pH."},
        ],
        "nodes": [
            _node("r_pyr", "C00022", "Pyruvate", 195, 326, label_pos="top", highlight_box=COLOR_SAGE, scale=0.86),
            _node("r_acp", "C00227", "Acetyl-PO₄", 475, 326, label_pos="top", scale=0.86),
            _node("r_lac", "C00186", "L-lactate", 195, 456, label_pos="bottom", highlight_box=COLOR_SAGE, scale=0.86),
            _node("r_h2o2", "C00027", "H₂O₂", 735, 326, label_pos="top", highlight_box=COLOR_SAGE, scale=0.86),
            _node("r_h2o", "C00001", "H₂O", 735, 456, label_pos="bottom", scale=0.88),
            _node("r_h_ext", "C00080", "H⁺ (efflux,\nmaintains pHᵢ)", 1020, 82, show_structure=False, render_mode="label_only", label_pos="center"),
            _node("r_h_cyt", "C00080", "H⁺ (cytoplasm)", 1020, 340, show_structure=False, render_mode="label_only", label_pos="center"),
        ],
        "edges": [
            _edge("e_r_spxb", "r_pyr", "r_acp", from_anchor="right", to_anchor="left", regime="denovo",
                  enzymes=[_enz("SpxB", "spd_0636", "R00207")], label_layout="below", label_dy=12,
                  cofactors=[_cf("cf_rspx", 0, [("C00007", "O₂"), ("C00009", "Pi")], [("C00027", "H₂O₂"), ("C00011", "CO₂")], side="top", t=0.5, arc_span=0.34, arc_depth=28)]),
            _edge("e_r_lcto", "r_lac", "r_pyr", from_anchor="top", to_anchor="bottom", regime="neutral",
                  enzymes=[_enz("LctO", "spd_0621", "R11996", note="Lactate oxidase producing H₂O₂ under aerobic growth.")], label_layout="tandem_left", label_dx=-12,
                  cofactors=[_cf("cf_rlcto", 0, [("C00007", "O₂")], [("C00027", "H₂O₂")], side="right", t=0.5, arc_span=0.32, arc_depth=26)]),
            _edge("e_r_h2o2", "r_acp", "r_h2o2", from_anchor="right", to_anchor="left", regime="neutral", dashed=True),
            _edge("e_r_tpxd", "r_h2o2", "r_h2o", from_anchor="bottom", to_anchor="top", regime="salvage",
                  enzymes=[_enz("TpxD (PsaD)", "spd_1464", "R12570", note="Thiol peroxidase; detoxifies H₂O₂ (SodA spd_0667 / R00275 handles O₂⁻).")],
                  label_layout="tandem_right", label_dx=12),
            _edge("e_r_nox", "r_lac", "r_h2o", from_anchor="right", to_anchor="left", regime="salvage",
                  enzymes=[_enz("Nox", "spd_1298", "R10517", note="H₂O-forming NADH oxidase regenerating NAD⁺ without H₂O₂.")],
                  label_layout="above", label_dy=-10,
                  cofactors=[_cf("cf_rnox", 0, [("C00004", "2 NADH"), ("C00007", "O₂")], [("C00003", "2 NAD⁺")], side="bottom", t=0.5, arc_span=0.30, arc_depth=28)]),
            _edge("e_r_atpase", "r_h_cyt", "r_h_ext", from_anchor="top", to_anchor="bottom", regime="denovo",
                  cofactors=[_cf("cf_ratp", 0, [("C00002", "ATP")], [("C00008", "ADP"), ("C00009", "Pi")], side="left", t=0.36, arc_span=0.18, arc_depth=30)]),
        ],
        "annotations": [
            _annot("hdr_redox_noetc", "No TCA cycle · No respiratory ETC\nSodA (spd_0667) · Gor (spd_0685)", 465, 550, color="#4B5563", font_weight="600", font_size=13, align="center"),
        ],
    }


def build_featured_pathways() -> list[dict[str, Any]]:
    return [
        build_fig_s13a(),
        build_fig_s13c(),
        build_pyruvate_acetate_acka(),
        build_phospholipid_cdsa(),
        build_central_glycolysis_ppp(),
    ]


def build_dedicated_systems_pathways() -> list[dict[str, Any]]:
    return [
        build_d39_fasii(),
        build_d39_mevalonate_undpp(),
        build_d39_pts_import(),
        build_d39_abc_import(),
        build_d39_redox_atpase(),
    ]


# ---------------------------------------------------------------------------
# Cross-verify loci against d39_genes.json & d39_reactions.json
# ---------------------------------------------------------------------------
def verify_featured_loci(
    pathways: list[dict[str, Any]],
    genes: dict[str, Any],
    reactions: dict[str, Any],
) -> tuple[int, list[str]]:
    if not genes:
        return 0, ["d39_genes.json missing — skipped locus verification"]

    by_gene: dict[str, list[str]] = defaultdict(list)
    by_rxn: dict[str, list[str]] = defaultdict(list)
    for locus, g in genes.items():
        loc = locus.lower()
        sym = (g.get("gene") or "").lower().strip()
        if sym:
            by_gene[sym].append(loc)
        for rxn in g.get("reactions") or []:
            by_rxn[rxn].append(loc)

    checked = 0
    notes: list[str] = []

    for pw in pathways:
        for tx in pw.get("transporters", []):
            raw_loc = tx.get("locus")
            if not raw_loc:
                continue
            for m in LOCUS_RE.findall(raw_loc):
                loc = m.lower()
                checked += 1
                if loc not in genes:
                    notes.append(f"[{pw['id']}] transporter {tx['label']} locus {loc} NOT in d39_genes.json")

        for ed in pw.get("edges", []):
            for enz in ed.get("enzymes", []):
                raw_loc = enz.get("locus")
                prot = (enz.get("protein") or "").strip()
                rxn_id = enz.get("reactionId")
                if not raw_loc or raw_loc.lower() == "no homolog":
                    continue
                if "-" in raw_loc:
                    m = re.match(r"(spd_\d{4})-(\d{4})", raw_loc, re.IGNORECASE)
                    if m:
                        start_loc = m.group(1).lower()
                        checked += 1
                        if start_loc not in genes:
                            notes.append(f"[{pw['id']}] {prot} range start {start_loc} NOT in d39_genes.json")
                    continue
                loc = raw_loc.lower()
                checked += 1
                ginfo = genes.get(loc)
                if not ginfo:
                    cand = by_gene.get(prot.lower()) or by_rxn.get(rxn_id or "")
                    if cand:
                        new_loc = sorted(cand)[0]
                        enz["locus"] = new_loc
                        enz["note"] = ((enz.get("note") or "") + f" Updated locus {loc} → {new_loc} from D39 KEGG/UniProt.").strip()
                        notes.append(f"[{pw['id']}] FIXED {prot}: {loc} → {new_loc}")
                    else:
                        notes.append(f"[{pw['id']}] {prot} locus {loc} NOT found in d39_genes.json")
                elif loc == "spd_1922" and prot.lower() == "dapl":
                    g_prod = (ginfo.get("product") or "").strip()
                    enz["note"] = (
                        f"Fig. S13A label 'DapL' retained on canvas. "
                        f"KEGG/UniProt D39 annotation: gene={ginfo.get('gene') or 'n/a'}, "
                        f"product='{g_prod}', EC 3.5.1.47, "
                        f"N-acetyl-LL-2,6-diaminopimelate deacetylase (R02733, KO K05823)."
                    )
                    notes.append(f"[info] spd_1922 verified: gene={ginfo.get('gene')}, product='{g_prod}'")

    return checked, notes


# ---------------------------------------------------------------------------
# Topological Layered Sugiyama Grid Layout for KEGG Atlas Maps (v2)
# ---------------------------------------------------------------------------
# Canonical biochemical short labels (1-2 lines, never truncated mid-word) for verbose KEGG IUPAC names
CANONICAL_CPD_LABELS: dict[str, str] = {
    # Riboflavin (spd00740)
    "C01268": "5-Amino-6-(5'-P-ribosyl-\namino)uracil",
    "C01304": "2,5-Diamino-6-(5-P-ribosyl-\namino)pyrimidin-4-one",
    "C04332": "6,7-Dimethyl-8-ribityl-\nlumazine (DMRL)",
    "C04454": "5-Amino-6-(5'-P-ribityl-\namino)uracil (5-A-RU-5P)",
    "C04732": "5-Amino-6-ribitylamino-\nuracil (5-A-RU)",
    "C15556": "L-3,4-Dihydroxy-2-butanone\n4-phosphate (DHBP)",
    # Peptidoglycan & Undecaprenyl (spd00550 / spd00900 / spd00520 / spd00541)
    "C00043": "UDP-GlcNAc",
    "C00357": "GlcNAc-6-P",
    "C00446": "α-D-Galactose 1-P",
    "C00688": "dTDP-4-dehydro-\nβ-L-rhamnose",
    "C00692": "UDP-MurNAc-L-Ala-\nD-Glu",
    "C01212": "UDP-MurNAc-L-Ala",
    "C04257": "ManNAc-6-P",
    "C04260": "O-D-Alanyl-poly-\n(ribitol-P)",
    "C04501": "GlcNAc-1-P",
    "C04574": "Undecaprenyl-PP\n(Und-PP)",
    "C04613": "UDP-2-acetamido-4-keto-\n2,6-dideoxy-Glc",
    "C04631": "UDP-GlcNAc-enolpyruvate\n(UDP-GlcNAc-EP)",
    "C04702": "UDP-MurNAc-pentapeptide\n(L-Lys)",
    "C04851": "Lipid I (L-Lys)\n(Und-PP-MurNAc-5P)",
    "C04877": "UDP-MurNAc-tripeptide\n(meso-DAP)",
    "C04882": "UDP-MurNAc-pentapeptide\n(meso-DAP)",
    "C05892": "UDP-MurNAc-tripeptide\n(L-Lys)",
    "C05893": "Lipid II (L-Lys)\n(Und-PP-MurNAc-GlcNAc)",
    "C05894": "Lipid II (D-iGln, L-Lys)",
    "C05897": "Lipid I (meso-DAP)",
    "C05898": "Lipid II (meso-DAP)",
    "C06156": "α-D-Glucosamine 1-P",
    "C06376": "GalNAc-6-P",
    "C17549": "Lipid II (L-Lys-\nL-Ala-L-Ala)",
    "C17550": "Lipid II (L-Lys-L-Ala)",
    "C17556": "Undecaprenyl-P\n(Und-P)",
    "C17558": "Undecaprenol",
    "C22575": "UDP-AATGal",
    # Purine & Pyrimidine (spd00230 / spd00240)
    "C00119": "PRPP",
    "C04051": "AICAR base\n(5-Amino-4-ICA)",
    "C04376": "5'-P-Ribosyl-N-formyl-\nglycinamide (FGAR)",
    "C04640": "5'-P-Ribosyl-N-formyl-\nglycinamidine (FGAM)",
    "C04677": "AICAR (ZMP)",
    "C04734": "FAICAR",
    "C04751": "CAIR",
    "C04823": "SAICAR",
    "C11038": "5-hm-dCDP",
    "C11039": "5-hm-dCTP",
    "C15667": "N5-CAIR",
    "C22395": "N6-Succino-2-amino-\ndAMP",
    # Folate, Thiamine, Lipoate, CoA, B6 (spd00670 / spd00730 / spd00750 / spd00770 / spd00785 / spd00790)
    "C00143": "5,10-CH2-THF",
    "C00445": "5,10-CH+-THF",
    "C01279": "HMP (4-Amino-5-hm-\n2-methylpyrimidine)",
    "C01300": "6-Hydroxymethyl-\n7,8-dihydropterin",
    "C04079": "N-(R)-Pantothenoyl-\nL-cysteine",
    "C04294": "HET (4-Methyl-5-\nhydroxyethylthiazole)",
    "C04327": "HET-P (Thiazole-P)",
    "C04352": "(R)-4'-Phosphopantothenoyl-\nL-cysteine",
    "C04556": "HMP-P",
    "C04752": "HMP-PP",
    "C04807": "6-Hydroxymethyl-7,8-\ndihydropterin-PP",
    "C04895": "7,8-Dihydroneopterin\n3'-triphosphate",
    "C05125": "2-(α-Hydroxyethyl)-TPP",
    "C05922": "Formamidopyrimidine\nNTP",
    "C05923": "2,5-Diaminopyrimidine\nNTP",
    "C06055": "O-Phospho-4-hydroxy-\nL-threonine",
    "C06148": "2,5-Diamino-6-(5'-PPP-\nribosylamino)-4-oxopyr.",
    "C15973": "E2-Dihydrolipoyl-Lys",
    "C16255": "E2-S-Acetyldihydro-\nlipoyl-Lys",
    "C20247": "cTHZ-P (Carboxy-\nthiazole-P)",
    "C20267": "4-Amino-5-aminomethyl-\n2-methylpyrimidine",
    "C22160": "E2-N6-Octanoyl-Lys",
    # Central, Amino Acid, Shikimate, Lipid, Sugar
    "C00204": "2-Keto-3-deoxy-\nD-gluconate (KDG)",
    "C00236": "1,3-Bisphospho-\nD-glycerate",
    "C00356": "HMG-CoA",
    "C00448": "Farnesyl-PP (FPP)",
    "C00671": "(S)-3-Methyl-2-\noxopentanoate",
    "C00680": "meso-2,6-DAP",
    "C00681": "1-Acyl-sn-glycerol\n3-phosphate",
    "C00689": "Trehalose 6-P",
    "C01233": "sn-Glycero-3-\nphosphoethanolamine",
    "C01235": "α-D-Gal-(1→3)-\nmyo-inositol",
    "C01236": "6-P-D-Glucono-\n1,5-lactone",
    "C01269": "EPSP",
    "C01302": "CdRP (1-(2-Carboxy-\nphenylamino)-1-deoxy-Ru5P)",
    "C03692": "1,2-Diacyl-3-β-D-\nGal-sn-glycerol",
    "C03912": "(S)-1-Pyrroline-\n5-carboxylate (P5C)",
    "C03972": "2,3,4,5-Tetrahydro-\ndipicolinate",
    "C04181": "3-Hydroxy-3-methyl-\n2-oxobutanoate",
    "C04236": "(2S)-2-Isopropyl-\n3-oxosuccinate",
    "C04272": "(R)-2,3-Dihydroxy-\n3-methylbutanoate",
    "C04281": "L-1-Pyrroline-3-OH-\n5-carboxylate",
    "C04302": "N-(5-P-D-Ribosyl)-\nanthranilate (PRA)",
    "C04390": "N6-Acetyl-LL-2,6-DAP",
    "C04421": "N-Succinyl-LL-2,6-DAP",
    "C04442": "KDPG (2-Keto-3-deoxy-\n6-P-gluconate)",
    "C04462": "N-Succinyl-2-L-amino-\n6-oxopimelate",
    "C04534": "Cellobiose 6'-P",
    "C04691": "DAHP (3-Deoxy-D-arabino-\nheptulosonate 7-P)",
    "C05401": "3-β-D-Galactosyl-\nsn-glycerol",
    "C05404": "Raffinose / Gal2-Glc",
    "C05539": "N-Acetyl-L-2-amino-\n6-oxopimelate",
    "C06006": "(S)-2-Aceto-2-\nhydroxybutanoate",
    "C06007": "(R)-2,3-Dihydroxy-\n3-methylpentanoate",
    "C06364": "1,2-Diacyl-3-α-D-\nGlc-sn-glycerol",
    "C14463": "(R)-3-Hydroxy-3-methyl-\n2-oxopentanoate",
    "C14899": "3-Dehydro-L-gulonate\n6-phosphate",
    "C20258": "(2S,4S)-4-Hydroxy-\n2,3,4,5-THDP (HTPA)",
    "C22886": "N1-[(S)-3-Amino-3-\ncarboxypropyl]agmatine",
}


def _wrap_chem_label(name: str, max_line: int = 24) -> str:
    """Losslessly wrap a chemical name onto 2-3 lines without ever truncating."""
    # Clean standard carrier-protein brackets first
    s = name.replace("[acyl-carrier protein]", "ACP").replace("[acp]", "ACP")
    s = s.replace("[sulfur-carrier protein]", "SCP")
    if len(s) <= max_line + 2:
        return s
    # Tokenize keeping hyphens attached to the preceding chunk
    tokens = re.findall(r"[^\s-]+-?|\s+", s)
    lines: list[str] = []
    cur = ""
    for tok in tokens:
        if tok.isspace():
            if cur and not cur.endswith(" "):
                cur += " "
            continue
        if not cur:
            cur = tok
        elif len(cur.rstrip()) + len(tok) <= max_line:
            cur += tok
        else:
            lines.append(cur.rstrip())
            cur = tok
    if cur.strip():
        lines.append(cur.rstrip())
    return "\n".join(lines)


def _clean_cpd_label(cid: str, raw_name: str, compounds_meta: dict[str, Any]) -> str:
    if cid in CANONICAL_CPD_LABELS:
        return CANONICAL_CPD_LABELS[cid]
    meta = compounds_meta.get(cid)
    if meta and meta.get("name"):
        name = str(meta["name"]).strip()
    else:
        name = re.sub(r"^(cpd|dr|gl):", "", raw_name).split(";")[0].strip()
    return _wrap_chem_label(name, max_line=24)


def _clean_kgml_gene_label(
    locus_list: list[str],
    genes: dict[str, Any],
    cazy_by_locus: dict[str, dict[str, Any]],
) -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []
    seen: set[str] = set()
    for raw in locus_list:
        loc = raw.lower().replace("spd:", "")
        if loc in seen:
            continue
        seen.add(loc)
        g = genes.get(loc, {})
        prot = g.get("display_protein") or g.get("gene") or loc
        if len(prot) > 18:
            prot = g.get("gene") or loc
        cazy_badge = None
        enz_note = None
        c_info = cazy_by_locus.get(loc)
        if c_info:
            if c_info.get("families"):
                fam = c_info["families"][0]
                mech = (fam.get("mechanism") or "")[:3]
                cazy_badge = f"{fam['family']}·{mech}" if mech else fam["family"]
            if c_info.get("pseudogene"):
                extra = c_info.get("notes") or ""
                enz_note = f"Pseudogene/non-catalytic remnant (NC_008533.2). {extra}".strip()
        out.append(_enz(prot, loc, None, cazy=cazy_badge, note=enz_note))
        if len(out) >= 2:
            break
    return out


def _topological_grid_layout(
    node_ids: list[str],
    adj_edges: list[tuple[str, str]],
    *,
    col_pitch: float = 290.0,
    row_pitch: float = 215.0,
    comp_gap: float = 220.0,
    margin_x: float = 160.0,
    margin_top: float = 160.0,
    margin_bot: float = 160.0,
    max_cols: int = 6,
) -> tuple[dict[str, tuple[float, float]], int, int]:
    """
    Decompose into connected components, assign BFS longest-path topological ranks,
    and place nodes on a wide spacious non-overlapping Sugiyama grid.
    """
    undir: dict[str, set[str]] = {n: set() for n in node_ids}
    out_adj: dict[str, list[str]] = {n: [] for n in node_ids}
    in_deg: dict[str, int] = {n: 0 for n in node_ids}
    for u, v in adj_edges:
        if u in undir and v in undir and u != v:
            undir[u].add(v)
            undir[v].add(u)
            if v not in out_adj[u]:
                out_adj[u].append(v)
                in_deg[v] += 1

    # Connected components (largest first for clean visual hierarchy)
    visited: set[str] = set()
    comps: list[list[str]] = []
    for n in sorted(node_ids):
        if n in visited:
            continue
        q = deque([n])
        visited.add(n)
        comp: list[str] = []
        while q:
            cur = q.popleft()
            comp.append(cur)
            for nb in sorted(undir[cur]):
                if nb not in visited:
                    visited.add(nb)
                    q.append(nb)
        comps.append(comp)
    comps.sort(key=lambda c: -len(c))

    coords: dict[str, tuple[float, float]] = {}
    cur_y = margin_top
    max_x_used = margin_x + col_pitch

    # First lay out each component relative to (0, 0) to measure its (w, h)
    def _measure_component(comp: list[str], cols_cap: int = max_cols) -> tuple[dict[str, tuple[float, float]], float, float]:
        comp_set = set(comp)
        local_in = {n: sum(1 for u in comp if n in out_adj[u]) for n in comp}
        sources = sorted([n for n in comp if local_in[n] == 0])
        if not sources:
            sources = [min(comp, key=lambda x: (local_in[x], x))]

        rank: dict[str, int] = {s: 0 for s in sources}
        q = deque(sources)
        relax_count: dict[str, int] = defaultdict(int)
        while q:
            u = q.popleft()
            ru = rank[u]
            for v in out_adj[u]:
                if v not in comp_set:
                    continue
                if v not in rank or (ru + 1 > rank[v] and relax_count[v] < 4):
                    rank[v] = ru + 1
                    relax_count[v] += 1
                    q.append(v)
        for n in comp:
            if n not in rank:
                rank[n] = 0

        by_rank: dict[int, list[str]] = defaultdict(list)
        for n, r in rank.items():
            by_rank[r].append(n)
        for r in by_rank:
            by_rank[r].sort()

        max_rank = max(by_rank.keys())
        num_bands = (max_rank // cols_cap) + 1
        band_rows = [1] * num_bands
        for r in range(max_rank + 1):
            b = r // cols_cap
            cnt = len(by_rank.get(r, []))
            if cnt > band_rows[b]:
                band_rows[b] = cnt
        band_y0: list[float] = []
        acc_rows = 0
        for br in band_rows:
            band_y0.append(acc_rows * row_pitch)
            acc_rows += br

        rel: dict[str, tuple[float, float]] = {}
        local_max_x = 0.0
        for r in range(max_rank + 1):
            nodes_in_r = by_rank.get(r, [])
            if not nodes_in_r:
                continue
            band = r // cols_cap
            col_in_band = r % cols_cap
            for idx_in_r, nid in enumerate(nodes_in_r):
                eff_col = col_in_band if (band % 2 == 0) else (cols_cap - 1 - col_in_band)
                x = eff_col * col_pitch
                y = band_y0[band] + idx_in_r * row_pitch
                rel[nid] = (x, y)
                if x > local_max_x:
                    local_max_x = x
        return rel, local_max_x + col_pitch * 0.72, acc_rows * row_pitch

    # Build relative boxes for all components and pack into widescreen landscape (AR ~1.15–1.75)
    blocks = [_measure_component(c, cols_cap=(8 if len(c) >= 18 else max_cols)) for c in comps]
    total_area = sum((w + 90.0) * (h + 50.0) for _, w, h in blocks)
    max_comp_w = max((w for _, w, _ in blocks), default=col_pitch)
    # Sort blocks tallest-first within small groups (keep largest primary component first)
    primary = blocks[:1]
    rest = sorted(blocks[1:], key=lambda b: (-b[2], -b[1]))
    ordered_blocks = primary + rest

    gap_x = 120.0
    gap_y = 68.0
    ar_mult = 1.95
    for _attempt in range(3):
        target_w = max(max_comp_w + 2 * margin_x, math.sqrt(max(total_area, 1.0) * ar_mult) + 2 * margin_x)
        usable_w = max(target_w - 2 * margin_x, max_comp_w)
        coords.clear()
        cur_x = margin_x
        cur_y = margin_top
        shelf_h = 0.0
        max_x_used = margin_x + col_pitch * 0.72

        for rel, bw, bh in ordered_blocks:
            if cur_x > margin_x and (cur_x + bw - margin_x) > usable_w:
                cur_x = margin_x
                cur_y += shelf_h + gap_y
                shelf_h = 0.0
            for nid, (rx, ry) in rel.items():
                x = cur_x + rx
                y = cur_y + ry
                coords[nid] = (x, y)
                if x > max_x_used:
                    max_x_used = x
            cur_x += bw + gap_x
            if bh > shelf_h:
                shelf_h = bh

        canvas_w = max(960, int(math.ceil(max_x_used + margin_x)))
        canvas_h = max(620, int(math.ceil(cur_y + shelf_h + margin_bot)))
        if canvas_w / canvas_h >= 0.88:
            break
        ar_mult *= 1.45

    return coords, canvas_w, canvas_h


def convert_kegg_atlas(
    kegg_pathways: dict[str, Any] | list[dict[str, Any]],
    genes: dict[str, Any],
    reactions: dict[str, Any],
    cazy_data: dict[str, Any],
    compounds_meta: dict[str, Any],
) -> list[dict[str, Any]]:
    """Convert filtered D39 KEGG pathways into spacious topological Fig. S13A-styled maps."""
    if isinstance(kegg_pathways, dict):
        if "pathways" in kegg_pathways and isinstance(kegg_pathways["pathways"], list):
            pw_items = kegg_pathways["pathways"]
        else:
            pw_items = list(kegg_pathways.values())
    else:
        pw_items = list(kegg_pathways)

    cazy_by_locus: dict[str, dict[str, Any]] = {}
    for e in (cazy_data.get("enzymes") or []) if isinstance(cazy_data, dict) else []:
        loc = (e.get("locus") or "").lower()
        if loc:
            cazy_by_locus[loc] = e

    atlas: list[dict[str, Any]] = []

    for kp in pw_items:
        if not isinstance(kp, dict):
            continue
        pw_id = str(kp.get("id") or kp.get("pathway_id") or "").strip().lower()
        if not pw_id or pw_id in SKIP_MAPS:
            continue
        title = str(kp.get("title") or kp.get("name") or pw_id).strip()
        title = re.sub(r"\s*-\s*Streptococcus pneumoniae.*$", "", title, flags=re.IGNORECASE).strip()

        rxn_list = kp.get("reactions") or []
        if not rxn_list:
            continue

        entries = kp.get("entries") or {}
        if isinstance(entries, list):
            entry_map = {str(e.get("id")): e for e in entries if isinstance(e, dict)}
        else:
            entry_map = {str(k): v for k, v in entries.items() if isinstance(v, dict)}

        # Build gene -> reactions map
        gene_by_rxn: dict[str, list[str]] = defaultdict(list)
        cpd_label_map: dict[str, str] = {}
        for eid, e in entry_map.items():
            etype = (e.get("type") or "").lower()
            ename = str(e.get("name") or "")
            gfx = e.get("graphics") or {}
            if etype == "compound":
                cpd_id = ename.split()[0].replace("cpd:", "").replace("gl:", "").replace("dr:", "")
                cpd_label_map[cpd_id] = gfx.get("name") or e.get("label") or ename
                cpd_label_map[eid] = cpd_id
            elif etype == "gene":
                loci = [str(g).lower().replace("spd:", "") for g in (e.get("genes") or [])]
                if not loci:
                    loci = [tok.lower().replace("spd:", "") for tok in ename.split() if tok.lower().startswith("spd:")]
                if not loci:
                    loci = [m.lower() for m in LOCUS_RE.findall(ename)]
                r_ids = [str(rid).replace("rn:", "") for rid in (e.get("reactions") or [])]
                if not r_ids:
                    r_ids = [tok.replace("rn:", "") for tok in str(e.get("reaction") or "").split() if tok]
                for rn_id in r_ids:
                    gene_by_rxn[rn_id].extend(loci)

        # Deduplicate reactions by main substrate -> main product (STRIpping currency cofactors!)
        cpd_nodes_needed: set[str] = set()
        raw_edges: list[dict[str, Any]] = []
        edge_pairs_seen: set[tuple[str, str]] = set()
        node_degree: dict[str, int] = defaultdict(int)

        for r_idx, r in enumerate(rxn_list):
            rn_ids = [str(rid).replace("rn:", "") for rid in (r.get("reaction_ids") or [])]
            if not rn_ids:
                r_name = str(r.get("name") or "")
                rn_ids = [tok.replace("rn:", "") for tok in r_name.split() if tok.startswith("rn:") or tok.startswith("R")]
            primary_rn = rn_ids[0] if rn_ids else None

            loci: list[str] = []
            for rn_id in rn_ids:
                loci.extend(gene_by_rxn.get(rn_id, []))
                if rn_id in reactions:
                    loci.extend(reactions[rn_id].get("genes") or [])
            enz_list = _clean_kgml_gene_label(loci, genes, cazy_by_locus)
            if primary_rn:
                for e_item in enz_list:
                    e_item["reactionId"] = primary_rn

            cf_list: list[dict[str, Any]] = []
            if primary_rn and primary_rn in reactions:
                rxn_obj = reactions[primary_rn]
                c_in = [(c["id"], c["label"]) for c in (rxn_obj.get("cofactors_in") or [])[:2]]
                c_out = [(c["id"], c["label"]) for c in (rxn_obj.get("cofactors_out") or [])[:2]]
                if c_in or c_out:
                    cf_list.append(_cf(f"cf_{pw_id}_{r_idx}", 0, c_in, c_out, side="top", t=0.5, arc_span=0.28, arc_depth=28))

            def _extract_cpd(item: Any) -> str:
                if isinstance(item, dict):
                    c = str(item.get("cpd") or item.get("name") or "").replace("cpd:", "").replace("gl:", "")
                    if not c and item.get("id"):
                        c = cpd_label_map.get(str(item["id"]), "")
                    return c
                return str(item).replace("cpd:", "").replace("gl:", "")

            subs = [c for c in (_extract_cpd(x) for x in (r.get("substrates") or [])) if c and c not in CURRENCY_CPDS and not c.startswith("G")]
            prods = [c for c in (_extract_cpd(x) for x in (r.get("products") or [])) if c and c not in CURRENCY_CPDS and not c.startswith("G")]

            # If a reaction only touches currency cofactors, skip drawing redundant noise edge
            if not subs or not prods:
                continue

            for s_cpd in subs[:2]:
                for p_cpd in prods[:2]:
                    if s_cpd == p_cpd:
                        continue
                    pair = (s_cpd, p_cpd)
                    rev = (p_cpd, s_cpd)
                    if pair in edge_pairs_seen or rev in edge_pairs_seen:
                        continue
                    edge_pairs_seen.add(pair)
                    cpd_nodes_needed.add(s_cpd)
                    cpd_nodes_needed.add(p_cpd)
                    node_degree[s_cpd] += 1
                    node_degree[p_cpd] += 1
                    raw_edges.append({
                        "src": s_cpd,
                        "dst": p_cpd,
                        "enz": enz_list,
                        "cf": cf_list if len(raw_edges) < 45 else [],
                    })

        if not raw_edges:
            continue

        # Assign wide spacious Sugiyama topological grid positions
        adj_pairs = [(re_["src"], re_["dst"]) for re_ in raw_edges]
        coords, canvas_w, canvas_h = _topological_grid_layout(
            sorted(cpd_nodes_needed),
            adj_pairs,
            col_pitch=290.0,
            row_pitch=215.0,
            comp_gap=220.0,
            margin_x=160.0,
            margin_top=150.0,
            margin_bot=160.0,
            max_cols=6,
        )

        # Highlight top-degree hub metabolites (up to 4)
        top_hubs = {c for c, _d in sorted(node_degree.items(), key=lambda kv: -kv[1])[:4] if _d >= 2}

        nodes: list[dict[str, Any]] = []
        cpd_to_nid: dict[str, str] = {}
        for cpd in sorted(cpd_nodes_needed):
            nid = f"n_{cpd}"
            cpd_to_nid[cpd] = nid
            x, y = coords[cpd]
            lbl = _clean_cpd_label(cpd, cpd_label_map.get(cpd, cpd), compounds_meta)
            nodes.append(
                _node(
                    nid,
                    cpd,
                    lbl,
                    x,
                    y,
                    label_pos="top" if (pw_id == "spd00670" and cpd == "C00143") else "bottom",
                    scale=0.68 if len(cpd_nodes_needed) > 20 else 0.76,
                    highlight_box=COLOR_SAGE if cpd in top_hubs else None,
                    box_pad_x=12,
                    box_pad_y=8,
                )
            )

        edges: list[dict[str, Any]] = []
        for idx, re_ in enumerate(raw_edges):
            sx, sy = coords[re_["src"]]
            dx, dy = coords[re_["dst"]]
            adx, ady = abs(dx - sx), abs(dy - sy)
            if adx >= ady:
                fa, ta = ("right", "left") if dx >= sx else ("left", "right")
                routing = "straight" if ady < 10 else "orthogonal"
                l_layout = "above"
            else:
                fa, ta = ("bottom", "top") if dy >= sy else ("top", "bottom")
                routing = "straight" if adx < 10 else "orthogonal"
                l_layout = "tandem_right"

            edges.append(
                _edge(
                    f"e_{pw_id}_{idx}",
                    cpd_to_nid[re_["src"]],
                    cpd_to_nid[re_["dst"]],
                    from_anchor=fa,
                    to_anchor=ta,
                    regime="denovo" if re_["enz"] else "neutral",
                    routing=routing,
                    corner_radius=16,
                    enzymes=re_["enz"],
                    label_layout=l_layout,
                    label_dx=10 if l_layout == "tandem_right" else 0,
                    label_dy=-10 if l_layout == "above" else 0,
                    cofactors=re_["cf"],
                )
            )

        title = _smart_title_case(title, pw_id)
        chapter = _assign_chapter(pw_id, title)
        # Build enzyme-rich subtitle with ZERO raw spd00xxx codes and singular/plural grammar
        top_enz: list[str] = []
        seen_enz: set[str] = set()
        for ed in edges:
            for e_item in ed.get("enzymes") or []:
                pn = str(e_item.get("protein") or "").strip()
                if pn and not re.match(r"^spd_\d{4}$", pn, re.IGNORECASE) and pn not in seen_enz:
                    seen_enz.add(pn)
                    top_enz.append(pn)
                if len(top_enz) >= 4:
                    break
            if len(top_enz) >= 4:
                break
        m_word = "metabolite" if len(nodes) == 1 else "metabolites"
        s_word = "step" if len(edges) == 1 else "steps"
        if top_enz:
            enz_str = ", ".join(top_enz[:-1]) + (" & " + top_enz[-1] if len(top_enz) > 1 else top_enz[0])
            subtitle = f"{enz_str} · {len(nodes)} {m_word} · {len(edges)} {s_word}"
        else:
            subtitle = f"{len(nodes)} {m_word} · {len(edges)} {s_word}"
        atlas.append({
            "id": pw_id,
            "title": title,
            "shortTitle": title,
            "subtitle": subtitle,
            "chapter": chapter,
            "category": "kegg",
            "description": f"Topological Sugiyama layout of {title} in Streptococcus pneumoniae D39 (currency cofactors moved to curved side-arcs).",
            "canvas": {
                "width": canvas_w,
                "height": canvas_h,
                "showMembrane": False,
                "membraneY": 112,
                "membraneHeight": 46,
                "extracellularLabel": "Extracellular",
                "cytoplasmLabel": "Cytoplasm",
            },
            "regions": [],
            "transporters": [],
            "nodes": nodes,
            "edges": edges,
            "annotations": [
                _annot(f"hdr_{pw_id}", title, 56, 48, color=COLOR_DENOVO, font_weight="700", font_size=16, align="left"),
            ],
        })

    atlas.sort(key=lambda p: (p["chapter"], 0 if p["id"].startswith("d39_") else 1, p["title"].lower()))
    return atlas


def load_json_if_exists(path: Path) -> Any:
    if not path.exists():
        return {}
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--featured-only", action="store_true", help="Write data/presets_featured.json only.")
    args = parser.parse_args()

    DATA_DIR.mkdir(parents=True, exist_ok=True)
    featured = build_featured_pathways()

    if args.featured_only:
        FEATURED_OUT.write_text(json.dumps({"pathways": featured}, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        print(f"[Featured] Wrote {len(featured)} featured pathways -> {FEATURED_OUT}")
        return 0

    genes = load_json_if_exists(DATA_DIR / "d39_genes.json")
    reactions = load_json_if_exists(DATA_DIR / "d39_reactions.json")
    kegg_pws = load_json_if_exists(DATA_DIR / "d39_pathways_kegg.json")
    cazy_data = load_json_if_exists(DATA_DIR / "d39_cazy.json")
    compounds_meta = load_json_if_exists(DATA_DIR / "raw" / "compounds_meta.json")

    dedicated = build_dedicated_systems_pathways()
    checked, verify_notes = verify_featured_loci(featured + dedicated, genes, reactions)
    FEATURED_OUT.write_text(json.dumps({"pathways": featured}, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"[Phase B] Verified {checked} locus tags across {len(featured)} featured + {len(dedicated)} systems maps -> {FEATURED_OUT}")
    for note in verify_notes:
        print("  ", note)

    if kegg_pws:
        kegg_atlas = convert_kegg_atlas(kegg_pws, genes, reactions, cazy_data, compounds_meta)
        atlas = dedicated + kegg_atlas
        atlas.sort(key=lambda p: (p["chapter"], 0 if p["id"].startswith("d39_") else 1, p["title"].lower()))
        ATLAS_OUT.write_text(json.dumps({"pathways": atlas}, separators=(",", ":"), ensure_ascii=False), encoding="utf-8")
        size_kb = ATLAS_OUT.stat().st_size / 1024
        print(f"[Phase B] Wrote {len(atlas)} atlas pathways ({len(dedicated)} dedicated D39 systems + {len(kegg_atlas)} topological KEGG; {size_kb:.1f} KB) -> {ATLAS_OUT}")
    else:
        print("[Phase B] data/d39_pathways_kegg.json not found — skipping atlas generation.", file=sys.stderr)
        return 1

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
