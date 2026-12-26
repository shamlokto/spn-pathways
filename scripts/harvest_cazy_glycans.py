#!/usr/bin/env python3
"""
Harvest and synthesize Streptococcus pneumoniae D39 (CP000410 / NC_008533.2 / UP000001452)
CAZyme catalog (data/d39_cazy.json) and 5 Fig. S13A-styled CAZy glycan pathways
(data/d39_glycan_pathways.json).

Offline/sandboxed parser: reads raw fetched snapshots from data/raw/cazy/, data/raw/kegg/,
and local verified datasets:
  - /Users/shamlokto/.gemini/antigravity/scratch/CPS-enzymes/data/spn.json
  - /Users/shamlokto/.gemini/antigravity/scratch/spn_cell_envelope/data/core.json

Provenance note:
  cazy.org/b433.html (Streptococcus pneumoniae D39) and its 46 family pages returned
  HTTP 200 with zero anti-bot/CAPTCHA gates on 2026-12-25. Cross-linked with UniProtKB
  UP000001452, Rhea REST API, KEGG spd, CPS-enzymes/spn.json, and spn_cell_envelope/core.json.
"""

from __future__ import annotations

import html as htmllib
import json
import os
import re
from collections import defaultdict
from datetime import date
from pathlib import Path
from typing import Any

ROOT = Path("/Users/shamlokto/.gemini/antigravity/scratch/spn-pathways")
RAW_CAZY = ROOT / "data" / "raw" / "cazy"
RAW_KEGG = ROOT / "data" / "raw" / "kegg"
OUT_CAZY = ROOT / "data" / "d39_cazy.json"
OUT_PATHWAYS = ROOT / "data" / "d39_glycan_pathways.json"

LOCAL_SPN_CPS = Path("/Users/shamlokto/.gemini/antigravity/scratch/CPS-enzymes/data/spn.json")
LOCAL_ENVELOPE = Path("/Users/shamlokto/.gemini/antigravity/scratch/spn_cell_envelope/data/core.json")

# Mechanism overrides for families where CAZy.org leaves the cell blank or "Unknown/Other"
FAMILY_MECH_OVERRIDES = {
    "CE4": "deacetylase",
    "CE7": "esterase",
    "CE9": "deacetylase",
    "GH23": "inverting",        # lysozyme-like/lytic transglycosylase (often retaining/anhydro or unknown in CAZy)
    "GH25": "retaining",
    "GH35": "retaining",
    "GH73": "inverting",        # inferred inverting N-acetylglucosaminidase
    "GH88": "hydration",        # syn-hydration of unsaturated uronyl linkage
    "GH185": "retaining",
    "GT119": "inverting",       # SEDS PG polymerases (FtsW/RodA), GT-C fold
    "GT121": "inverting",       # TacL LTA ligase
    "GTnc": "unknown",
}

FAMILY_FOLD_OVERRIDES = {
    "GT121": "membrane GT",
    "GH185": "unknown",
    "CBM34": "β-sandwich",
    "CBM41": "β-sandwich",
    "CBM48": "β-sandwich",
    "CBM50": "LysM fold",
    "CBM71": "β-sandwich",
    "GTnc": "unknown",
}

# Curated biochemical metadata for D39 CAZymes (verified against CAZy, UniProt, Rhea, KEGG, spn.json, literature)
CURATED_BIOCHEM: dict[str, dict[str, Any]] = {
    # --- Capsule serotype 2 (cps2) GTs ---
    "spd_0320": {
        "gene": "cps2T", "display_protein": "Cps2T (WchF)",
        "ec": ["2.4.1.-"], "reactions": ["CAZY_RXN_CPS2T_1GT"],
        "donor": "dTDP-L-rhamnose", "donor_cpd": "C03319",
        "acceptor": "Und-PP-β-D-Glcp", "acceptor_cpd": "UND_PP_GLC",
        "product": "Und-PP-β-D-Glcp-(β1-4)-L-Rhap", "product_cpd": "CPS2_RU_DISAC",
        "cofactor_out": "dTDP", "cofactor_out_cpd": "C00363",
        "substrate_class": "CPS / glycosyltransferase",
        "notes": "1GT rhamnosyltransferase; transfers L-Rhap (β1-4) to Und-PP-Glc (CR931633 SPC02_0009, WchF).",
    },
    "spd_0321": {
        "gene": "cps2F", "display_protein": "Cps2F (WchG)",
        "ec": ["2.4.1.-"], "reactions": ["CAZY_RXN_CPS2F_2GT3GT"],
        "donor": "dTDP-L-rhamnose", "donor_cpd": "C03319",
        "acceptor": "Und-PP-Glc-Rha", "acceptor_cpd": "CPS2_RU_DISAC",
        "product": "Und-PP-Glc-Rha-Rha-Rha", "product_cpd": "CPS2_RU_TETRASAC",
        "cofactor_out": "dTDP", "cofactor_out_cpd": "C00363",
        "substrate_class": "CPS / glycosyltransferase",
        "notes": "Bifunctional 2GT/3GT rhamnosyltransferase; forms two consecutive α1-3 L-Rhap linkages (WchG, SPC02_0010).",
    },
    "spd_0322": {
        "gene": "cps2G", "display_protein": "Cps2G (WchH)",
        "ec": ["2.4.1.-"], "reactions": ["CAZY_RXN_CPS2G_4GT"],
        "donor": "UDP-D-glucose", "donor_cpd": "C00029",
        "acceptor": "Und-PP-Glc-Rha3", "acceptor_cpd": "CPS2_RU_TETRASAC",
        "product": "Und-PP-Glc-Rha3-Glc (branched)", "product_cpd": "CPS2_RU_PENTASAC",
        "cofactor_out": "UDP", "cofactor_out_cpd": "C00015",
        "substrate_class": "CPS / glycosyltransferase",
        "notes": "4GT glucosyltransferase; adds side-chain α1-2 D-Glcp to terminal α-L-Rhap (WchH, SPC02_0011).",
    },
    "spd_0324": {
        "gene": "cps2I", "display_protein": "Cps2I (WchI)",
        "ec": ["2.4.1.-"], "reactions": ["CAZY_RXN_CPS2I_5GT"],
        "donor": "UDP-D-glucuronate", "donor_cpd": "C00167",
        "acceptor": "Und-PP-Glc-Rha3-Glc", "acceptor_cpd": "CPS2_RU_PENTASAC",
        "product": "Und-PP-cps2 repeat unit (6 sugars)", "product_cpd": "CPS2_RU_COMPLETE",
        "cofactor_out": "UDP", "cofactor_out_cpd": "C00015",
        "substrate_class": "CPS / glycosyltransferase",
        "notes": "5GT glucuronosyltransferase; adds terminal α1-6 D-GlcpA to complete hexasaccharide repeat unit (WchI, SPC02_0013).",
    },
    # --- Peptidoglycan synthesis & modification ---
    "spd_0599": {
        "gene": "murG", "display_protein": "MurG",
        "donor": "UDP-GlcNAc", "donor_cpd": "C00043",
        "acceptor": "Lipid I (Und-PP-MurNAc-pentapeptide)", "acceptor_cpd": "LIPID_I",
        "product": "Lipid II (Und-PP-MurNAc(pp)-GlcNAc)", "product_cpd": "PG_MURNAC",
        "cofactor_out": "UDP", "cofactor_out_cpd": "C00015",
        "substrate_class": "Peptidoglycan biosynthesis",
        "notes": "Catalyzes conversion of Lipid I to Lipid II at cytoplasmic face of plasma membrane.",
    },
    "spd_0952": {
        "gene": "ftsW", "display_protein": "FtsW",
        "donor": "Lipid II", "donor_cpd": "PG_MURNAC",
        "acceptor": "Nascent PG glycan strand", "acceptor_cpd": "PG_POLYMER",
        "product": "Elongated septal PG strand", "product_cpd": "PG_POLYMER",
        "cofactor_out": "Und-PP", "cofactor_out_cpd": "UND_PP",
        "substrate_class": "Peptidoglycan biosynthesis",
        "notes": "Essential divisome SEDS glycosyltransferase (partners with class B PBP2x, spd_0306). CAZy GT119 (GT-C fold).",
    },
    "spd_0706": {
        "gene": "rodA", "display_protein": "RodA",
        "donor": "Lipid II", "donor_cpd": "PG_MURNAC",
        "acceptor": "Nascent PG glycan strand", "acceptor_cpd": "PG_POLYMER",
        "product": "Elongated peripheral PG strand", "product_cpd": "PG_POLYMER",
        "cofactor_out": "Und-PP", "cofactor_out_cpd": "UND_PP",
        "substrate_class": "Peptidoglycan biosynthesis",
        "notes": "Essential elongasome SEDS glycosyltransferase (partners with class B PBP2b, spd_1486). CAZy GT119 (GT-C fold).",
    },
    "spd_0336": {
        "gene": "pbp1A", "display_protein": "PBP1A",
        "donor": "Lipid II", "donor_cpd": "PG_MURNAC",
        "acceptor": "PG glycan strand", "acceptor_cpd": "PG_POLYMER",
        "product": "Cross-linked PG", "product_cpd": "PG_CROSSLINKED",
        "cofactor_out": "Und-PP", "cofactor_out_cpd": "UND_PP",
        "substrate_class": "Peptidoglycan biosynthesis",
        "notes": "Class A bifunctional glycosyltransferase (GT51) + transpeptidase (TP).",
    },
    "spd_1821": {
        "gene": "pbp2A", "display_protein": "PBP2A",
        "donor": "Lipid II", "donor_cpd": "PG_MURNAC",
        "acceptor": "PG glycan strand", "acceptor_cpd": "PG_POLYMER",
        "product": "Cross-linked PG", "product_cpd": "PG_CROSSLINKED",
        "cofactor_out": "Und-PP", "cofactor_out_cpd": "UND_PP",
        "substrate_class": "Peptidoglycan biosynthesis",
        "notes": "Class A bifunctional GT51 + TP; synthetically lethal with PBP1A (spd_0336).",
    },
    "spd_1925": {
        "gene": "pbp1B", "display_protein": "PBP1B",
        "donor": "Lipid II", "donor_cpd": "PG_MURNAC",
        "acceptor": "PG glycan strand", "acceptor_cpd": "PG_POLYMER",
        "product": "Cross-linked PG", "product_cpd": "PG_CROSSLINKED",
        "cofactor_out": "Und-PP", "cofactor_out_cpd": "UND_PP",
        "substrate_class": "Peptidoglycan biosynthesis",
        "notes": "Class A bifunctional GT51 + TP.",
    },
    "spd_1309": {
        "gene": "pgdA", "display_protein": "PgdA",
        "donor": "H2O", "donor_cpd": "C00001",
        "acceptor": "PG GlcNAc residues", "acceptor_cpd": "PG_CROSSLINKED",
        "product": "N-deacetylated PG (GlcN)", "product_cpd": "PG_DEACETYL",
        "cofactor_out": "Acetate", "cofactor_out_cpd": "C00033",
        "substrate_class": "Peptidoglycan modification",
        "notes": "Peptidoglycan GlcNAc N-deacetylase (CE4, Zn2+-dependent); confers lysozyme resistance.",
    },
    "spd_0912": {
        "gene": "mpgB", "display_protein": "MpgB",
        "reactions": ["CAZY_RXN_MPGB_GH23"],
        "donor": "H2O", "donor_cpd": "C00001",
        "acceptor": "Cross-linked PG glycan chain", "acceptor_cpd": "PG_CROSSLINKED",
        "product": "Cleaved PG muropeptide", "product_cpd": "PG_MUROPEPTIDE",
        "cofactor_out": None, "cofactor_out_cpd": None,
        "substrate_class": "Peptidoglycan remodeling",
        "notes": "GH23 muramidase (formerly annotated pvaA); required for peripheral PG strand release.",
    },
    "spd_0853": {
        "gene": "lytB", "display_protein": "LytB",
        "donor": "H2O", "donor_cpd": "C00001",
        "acceptor": "Septal PG GlcNAc-β1,4-MurNAc", "acceptor_cpd": "PG_CROSSLINKED",
        "product": "Separated daughter cell PG", "product_cpd": "PG_MUROPEPTIDE",
        "cofactor_out": None, "cofactor_out_cpd": None,
        "substrate_class": "Peptidoglycan hydrolysis",
        "notes": "Choline-binding endo-β-N-acetylglucosaminidase (GH73); mediates daughter cell separation.",
    },
    "spd_1403": {
        "gene": "lytC", "display_protein": "LytC",
        "reactions": ["CAZY_RXN_LYTC_GH25"],
        "donor": "H2O", "donor_cpd": "C00001",
        "acceptor": "PG MurNAc-β1,4-GlcNAc", "acceptor_cpd": "PG_CROSSLINKED",
        "product": "Soluble PG muropeptides", "product_cpd": "PG_MUROPEPTIDE",
        "cofactor_out": None, "cofactor_out_cpd": None,
        "substrate_class": "Peptidoglycan hydrolysis",
        "notes": "Choline-binding lysozyme-like 1,4-β-N-acetylmuramidase (GH25); active at ~30 °C.",
    },
    "spd_0873": {
        "gene": "spd_0873", "display_protein": "GH25 muramidase",
        "substrate_class": "Peptidoglycan hydrolysis",
        "notes": "Putative GH25 family N-acetylmuramidase.",
    },
    "spd_0104": {
        "gene": "spd_0104", "display_protein": "LysM domain protein",
        "substrate_class": "Peptidoglycan binding (CBM)",
        "notes": "CBM50 (LysM) peptidoglycan-binding domain protein; non-catalytic module.",
    },
    # --- Teichoic acids (LTA & WTA) ---
    "spd_0961": {
        "gene": "lafA", "display_protein": "LafA",
        "ec": ["2.4.1.337"], "reactions": ["CAZY_RXN_LAFA_GT4"],
        "donor": "UDP-D-glucose", "donor_cpd": "C00029",
        "acceptor": "Diacylglycerol (DAG)", "acceptor_cpd": "DAG_LIPID",
        "product": "Glc-α1,3-DAG (MGlcDAG)", "product_cpd": "MGLCDAG",
        "cofactor_out": "UDP", "cofactor_out_cpd": "C00015",
        "substrate_class": "Teichoic acid / glycolipid",
        "notes": "Monoglucosyldiacylglycerol synthase (GT4); initiating LTA glycolipid anchor transferase.",
    },
    "spd_0960": {
        "gene": "cpoA", "display_protein": "CpoA (LafB)",
        "ec": ["2.4.1.-"], "reactions": ["CAZY_RXN_CPOA_GT4"],
        "donor": "UDP-D-galactose", "donor_cpd": "C00052",
        "acceptor": "Glc-α1,3-DAG (MGlcDAG)", "acceptor_cpd": "MGLCDAG",
        "product": "Gal-α1,2-Glc-α1,3-DAG (GalGlcDAG)", "product_cpd": "GALGLCDAG",
        "cofactor_out": "UDP", "cofactor_out_cpd": "C00015",
        "substrate_class": "Teichoic acid / glycolipid",
        "notes": "Diglycosyldiacylglycerol synthase (GT4); synthesizes lipid anchor for pneumococcal LTA (LafB/CpoA).",
    },
    "spd_1672": {
        "gene": "tacL", "display_protein": "TacL",
        "reactions": ["CAZY_RXN_TACL_GT121"],
        "donor": "Und-PP-TA repeat polymer", "donor_cpd": "UND_PP_TA",
        "acceptor": "Gal-α1,2-Glc-DAG", "acceptor_cpd": "GALGLCDAG",
        "product": "Lipoteichoic acid (LTA)", "product_cpd": "LTA_POLYMER",
        "cofactor_out": "Und-PP", "cofactor_out_cpd": "UND_PP",
        "substrate_class": "Teichoic acid biosynthesis",
        "notes": "Lipoteichoic acid ligase (GT121); transfers pneumococcal TA chains from Und-PP to glycolipid anchor.",
    },
    "spd_1199": {
        "gene": "spr1223", "display_protein": "Spr1223 (GT2 TA)",
        "reactions": ["CAZY_RXN_SPD1199_GT2"],
        "donor": "UDP-GalNAc / NDP-sugar", "donor_cpd": "C00203",
        "acceptor": "TA precursor chain", "acceptor_cpd": "UND_PP_TA_INT",
        "product": "Elongated TA repeat unit", "product_cpd": "UND_PP_TA",
        "cofactor_out": "UDP", "cofactor_out_cpd": "C00015",
        "substrate_class": "Teichoic acid biosynthesis",
        "notes": "GT2 glycosyltransferase in D39 TA operon (adjacent to tarP/tarQ/licD3/psr, spd_1197-1202).",
    },
    "spd_1200": {
        "gene": "spr1224", "display_protein": "Spr1224 (GT4 TA)",
        "reactions": ["CAZY_RXN_SPD1200_GT4"],
        "donor": "UDP-D-glucose", "donor_cpd": "C00029",
        "acceptor": "TA precursor chain", "acceptor_cpd": "UND_PP_TA_INT",
        "product": "Glucosylated TA repeat unit", "product_cpd": "UND_PP_TA",
        "cofactor_out": "UDP", "cofactor_out_cpd": "C00015",
        "substrate_class": "Teichoic acid biosynthesis",
        "notes": "GT4 glycosyltransferase in D39 TA operon (spd_1197-1202); putative AATGal/Glc TA repeat transferase.",
    },
    # --- Host mucin & N-glycan deglycosylation ---
    "spd_1504": {
        "gene": "nanA", "display_protein": "NanA",
        "donor": "H2O", "donor_cpd": "C00001",
        "acceptor": "α2-3/α2-6-sialylated host glycans", "acceptor_cpd": "MUCIN_GLYCAN",
        "product": "Desialylated glycan + Neu5Ac", "product_cpd": "C00270",
        "cofactor_out": None, "cofactor_out_cpd": None,
        "substrate_class": "Host glycan / mucin degradation",
        "notes": "LPXTG-anchored exo-α-sialidase (GH33 + CBM40 lectin domain); releases terminal Neu5Ac from mucin/N-glycans.",
    },
    "spd_1499": {
        "gene": "nanB", "display_protein": "NanB",
        "donor": "H2O", "donor_cpd": "C00001",
        "acceptor": "α2-3-sialylated host glycans", "acceptor_cpd": "MUCIN_GLYCAN",
        "product": "2,7-anhydro-Neu5Ac (intramolecular trans-sialidase)", "product_cpd": "ANHYDRO_NEU5AC",
        "cofactor_out": None, "cofactor_out_cpd": None,
        "substrate_class": "Host glycan / mucin degradation",
        "notes": "Secreted intramolecular trans-sialidase (GH33 + CBM40); cleaves α2-3 sialic acid to 2,7-anhydro-Neu5Ac.",
    },
    "spd_0562": {
        "gene": "bgaA", "display_protein": "BgaA",
        "donor": "H2O", "donor_cpd": "C00001",
        "acceptor": "Gal-β1,4-GlcNAc (host glycan)", "acceptor_cpd": "MUCIN_DESIAL",
        "product": "D-Galactose + GlcNAc-terminated glycan", "product_cpd": "C00124",
        "cofactor_out": None, "cofactor_out_cpd": None,
        "substrate_class": "Host glycan / mucin degradation",
        "notes": "LPXTG-anchored β1,4-galactosidase (GH2 + 2×CBM71); sequentially acts downstream of NanA.",
    },
    "spd_0063": {
        "gene": "strH", "display_protein": "StrH",
        "donor": "H2O", "donor_cpd": "C00001",
        "acceptor": "GlcNAc-β1,2-Man (N-glycan)", "acceptor_cpd": "MUCIN_DEGAL",
        "product": "GlcNAc + Man3GlcNAc2 core", "product_cpd": "C00140",
        "cofactor_out": None, "cofactor_out_cpd": None,
        "substrate_class": "Host glycan / mucin degradation",
        "notes": "LPXTG-anchored exo-β-N-acetylglucosaminidase (tandem GH20 domains); cleaves GlcNAc downstream of BgaA.",
    },
    "spd_0444": {
        "gene": "endoD", "display_protein": "EndoD",
        "reactions": ["CAZY_RXN_ENDOD_GH85"],
        "donor": "H2O", "donor_cpd": "C00001",
        "acceptor": "N-linked Man3GlcNAc2 glycoprotein", "acceptor_cpd": "MUCIN_DEGLCNAC",
        "product": "Free N-glycan + GlcNAc-Asn", "product_cpd": "NGLYCAN_CORE",
        "cofactor_out": None, "cofactor_out_cpd": None,
        "substrate_class": "Host glycan / mucin degradation",
        "notes": "LPXTG-anchored endo-β-N-acetylglucosaminidase (GH85 + CBM32); releases N-glycan core from IgG/host glycoproteins.",
    },
    "spd_0065": {
        "gene": "bgaC", "display_protein": "BgaC",
        "donor": "H2O", "donor_cpd": "C00001",
        "acceptor": "Gal-β1,3-GlcNAc (type-1 chain)", "acceptor_cpd": "MUCIN_DESIAL",
        "product": "D-Galactose + GlcNAc", "product_cpd": "C00124",
        "cofactor_out": None, "cofactor_out_cpd": None,
        "substrate_class": "Host glycan / mucin degradation",
        "notes": "Surface β1,3-galactosidase (GH35); cleaves type-1 Gal-β1,3-GlcNAc adjacent to StrH operon (spd_0063-0071).",
    },
    "spd_0335": {
        "gene": "eng", "display_protein": "Eng (O-glycanase)",
        "donor": "H2O", "donor_cpd": "C00001",
        "acceptor": "Core 1 O-glycan (Gal-β1,3-GalNAc-α-Ser/Thr)", "acceptor_cpd": "MUCIN_GLYCAN",
        "product": "Gal-β1,3-GalNAc disaccharide", "product_cpd": "CORE1_DISAC",
        "cofactor_out": None, "cofactor_out_cpd": None,
        "substrate_class": "Host glycan / mucin degradation",
        "notes": "Endo-α-N-acetylgalactosaminidase (GH101 + CBM32); releases O-linked core 1 mucin disaccharide.",
    },
    "spd_1971": {
        "gene": "spd_1971", "display_protein": "GH38 α-mannosidase",
        "substrate_class": "Host glycan / N-glycan degradation",
        "notes": "Intracellular α-mannosidase (GH38) in N-glycan processing cluster (spd_1969-1974).",
    },
    "spd_1972": {
        "gene": "spd_1972", "display_protein": "GH125 α-1,6-mannosidase",
        "substrate_class": "Host glycan / N-glycan degradation",
        "notes": "Exo-α-1,6-mannosidase (GH125) in N-glycan processing cluster (spd_1969-1974).",
    },
    "spd_1973": {
        "gene": "spd_1973", "display_protein": "GH92 α-1,2-mannosidase",
        "substrate_class": "Host glycan / N-glycan degradation",
        "notes": "Putative α-1,2-mannosidase (GH92) in N-glycan processing cluster (spd_1969-1974).",
    },
    "spd_1974": {
        "gene": "spd_1974", "display_protein": "GH29 α-L-fucosidase",
        "substrate_class": "Host glycan / mucin degradation",
        "notes": "α-L-fucosidase (GH29) in mucin/fucose utilization locus.",
    },
    "spd_1987": {
        "gene": "spd_1987", "display_protein": "GH98 blood-group endo-β-gal",
        "substrate_class": "Host glycan / mucin degradation",
        "notes": "Blood-group A/B antigen-cleaving endo-β-galactosidase (GH98 + 3×CBM47).",
    },
    "spd_1988": {
        "gene": "spd_1988", "display_protein": "GH95 α-1,2-L-fucosidase",
        "substrate_class": "Host glycan / mucin degradation",
        "notes": "Inverting α-L-fucosidase (GH95) in fucose operon.",
    },
    "spd_1467": {
        "gene": "spd_1467", "display_protein": "GH95 α-L-fucosidase",
        "substrate_class": "Host glycan / mucin degradation",
        "notes": "Putative inverting α-L-fucosidase (GH95).",
    },
    "spd_1866": {
        "gene": "nagA", "display_protein": "NagA",
        "donor": "H2O", "donor_cpd": "C00001",
        "acceptor": "GlcNAc-6P", "acceptor_cpd": "C00357",
        "product": "Glucosamine-6P", "product_cpd": "C00352",
        "cofactor_out": "Acetate", "cofactor_out_cpd": "C00033",
        "substrate_class": "Amino sugar / mucin catabolism",
        "notes": "GlcNAc-6P deacetylase (CE9); funnels imported mucin/PG GlcNAc-6P into glycolysis via NagB.",
    },
    "spd_0287": {
        "gene": "hysA", "display_protein": "HysA",
        "donor": "Hyaluronan", "donor_cpd": "HYALURONAN",
        "acceptor": None, "acceptor_cpd": None,
        "product": "Unsaturated Δ4,5-HA disaccharide", "product_cpd": "HA_DISAC",
        "cofactor_out": None, "cofactor_out_cpd": None,
        "substrate_class": "Host GAG degradation (virulence)",
        "notes": "Hyaluronate lyase (PL8 + CBM70); β-elimination cleavage of host hyaluronan ECM.",
    },
    "spd_0300": {
        "gene": "spd_0300", "display_protein": "Oligohyaluronate lyase",
        "substrate_class": "Host GAG degradation",
        "notes": "PL12 polysaccharide lyase (β-elimination). Note: CAZy b433 lists both ABJ55130.1 (possible fragment) and ABJ55130.2; deduplicated here.",
    },
    "spd_0294": {
        "gene": "ugh", "display_protein": "UGL (GH88)",
        "substrate_class": "Host GAG degradation",
        "notes": "Unsaturated glucuronyl hydrolase (GH88); cleaves Δ4,5-HA disaccharides produced by HysA.",
    },
    # --- Glycogen & maltodextrin storage/turnover ---
    "spd_1008": {
        "gene": "glgA", "display_protein": "GlgA",
        "donor": "ADP-D-glucose", "donor_cpd": "C00498",
        "acceptor": "α-1,4-glucan chain", "acceptor_cpd": "GLYCOGEN",
        "product": "Elongated α-1,4-glucan", "product_cpd": "GLYCOGEN",
        "cofactor_out": "ADP", "cofactor_out_cpd": "C00008",
        "substrate_class": "Glycogen / starch metabolism",
        "notes": "ADP-glucose-dependent glycogen synthase (GT5, retaining).",
    },
    "spd_1005": {
        "gene": "glgB", "display_protein": "GlgB",
        "donor": "Linear α-1,4-glucan", "donor_cpd": "GLYCOGEN",
        "acceptor": "α-1,4-glucan C6-OH", "acceptor_cpd": "GLYCOGEN",
        "product": "Branched α-1,6/α-1,4 glycogen", "product_cpd": "GLYCOGEN_BRANCH",
        "cofactor_out": None, "cofactor_out_cpd": None,
        "substrate_class": "Glycogen / starch metabolism",
        "notes": "1,4-α-glucan branching enzyme (GH13 + CBM48).",
    },
    "spd_1932": {
        "gene": "malP", "display_protein": "MalP (GlgP)",
        "donor": "Orthophosphate (Pi)", "donor_cpd": "C00009",
        "acceptor": "Glycogen / maltodextrin", "acceptor_cpd": "GLYCOGEN_BRANCH",
        "product": "α-D-Glucose 1-phosphate", "product_cpd": "C00103",
        "cofactor_out": None, "cofactor_out_cpd": None,
        "substrate_class": "Glycogen / maltodextrin turnover",
        "notes": "Sole D39 GT35 α-1,4-glucan/maltodextrin phosphorylase (named MalP in D39; serves GlgP/MalP phosphorolysis role).",
    },
    "spd_1933": {
        "gene": "malQ", "display_protein": "MalQ",
        "donor": "Maltodextrin", "donor_cpd": "MALTODEXTRIN",
        "acceptor": "Maltodextrin / glucose", "acceptor_cpd": "C00267",
        "product": "Disproportionated α-1,4-glucan + Glc", "product_cpd": "GLYCOGEN",
        "cofactor_out": None, "cofactor_out_cpd": None,
        "substrate_class": "Glycogen / maltodextrin turnover",
        "notes": "4-α-glucanotransferase / amylomaltase (GH77, retaining).",
    },
    "spd_0250": {
        "gene": "spuA", "display_protein": "SpuA",
        "ec": ["3.2.1.41"],
        "donor": "H2O", "donor_cpd": "C00001",
        "acceptor": "Host glycogen / pullulan (α-1,6 branches)", "acceptor_cpd": "GLYCOGEN_BRANCH",
        "product": "Linear maltodextrins", "product_cpd": "MALTODEXTRIN",
        "cofactor_out": None, "cofactor_out_cpd": None,
        "substrate_class": "Glycogen / host glucan degradation",
        "notes": "LPXTG-anchored extracellular pullulanase (GH13 + 2×CBM41 + CBM48); degrades host glycogen to maltodextrins for MalXCD.",
    },
    "spd_1002": {
        "gene": "pulA", "display_protein": "PulA",
        "substrate_class": "Glycogen / starch metabolism",
        "notes": "Type I pullulanase (GH13 + CBM41 + CBM48); cleaves α-1,6 linkages in branched glucans.",
    },
    "spd_0927": {
        "gene": "nplT", "display_protein": "NplT",
        "substrate_class": "Glycogen / starch metabolism",
        "notes": "Neopullulanase (GH13 + CBM34).",
    },
    "spd_1215": {
        "gene": "amy", "display_protein": "Amy",
        "substrate_class": "Glycogen / starch metabolism",
        "notes": "α-amylase (GH13).",
    },
    "spd_0311": {
        "gene": "dexB", "display_protein": "DexB",
        "substrate_class": "Glycogen / starch metabolism",
        "notes": "Glucan 1,6-α-glucosidase (GH13); flanks the cps2 locus immediately upstream of cps2A.",
    },
    "spd_1673": {
        "gene": "gtfA", "display_protein": "GtfA (ScrP)",
        "donor": "Orthophosphate (Pi)", "donor_cpd": "C00009",
        "acceptor": "Sucrose", "acceptor_cpd": "C00089",
        "product": "Glc-1P + D-Fructose", "product_cpd": "C00103",
        "cofactor_out": None, "cofactor_out_cpd": None,
        "substrate_class": "Sucrose / glucan metabolism",
        "notes": "Sucrose phosphorylase (GH13, retaining).",
    },
    "spd_1663": {
        "gene": "treC", "display_protein": "TreC",
        "substrate_class": "Disaccharide catabolism",
        "notes": "α,α-phosphotrehalase (GH13).",
    },
}

# Explicit pseudogene entry requested in SCHEMA.md / brief
PSEUDOGENE_ENTRIES = [
    {
        "locus": "spd_0327",
        "gene": "cps2P",
        "display_protein": "Cps2P (Glf remnant — pseudogene)",
        "uniprot": "Q9ZIH7",
        "families": [],
        "ec": ["5.4.99.9"],
        "reactions": [],
        "rhea_equations": [],
        "donor": None,
        "donor_cpd": None,
        "acceptor": None,
        "acceptor_cpd": None,
        "product": None,
        "product_cpd": None,
        "cofactor_out": None,
        "cofactor_out_cpd": None,
        "substrate_class": "CPS (non-functional pseudogene)",
        "pseudogene": True,
        "notes": "Truncated UDP-galactopyranose mutase (glf) remnant in serotype 2 cps2 locus (CR931633 SPC02_0016, pseudo=True in CPS-enzymes/data/spn.json). Not catalytic in D39; serotype 2 CPS contains no D-Galf.",
    }
]


def load_json(path: Path) -> Any:
    with open(path) as f:
        return json.load(f)


def normalize_mechanism(fam: str, raw_mech: str) -> str:
    if fam.startswith("CBM"):
        return "CBM"
    if fam in FAMILY_MECH_OVERRIDES:
        return FAMILY_MECH_OVERRIDES[fam]
    m = (raw_mech or "").lower()
    if "retain" in m:
        return "retaining"
    if "invert" in m:
        return "inverting"
    if "elimination" in m or fam.startswith("PL"):
        return "lyase"
    if fam.startswith("CE"):
        return "deacetylase"
    return "unknown"


def normalize_fold(fam: str, raw_fold: str) -> str:
    if raw_fold and raw_fold.strip():
        return re.sub(r"\s+", " ", raw_fold).strip()
    return FAMILY_FOLD_OVERRIDES.get(fam, "unknown")


def build_d39_cazy() -> dict[str, Any]:
    raw_html = (RAW_CAZY / "cazy_b433_d39.html").read_text(encoding="utf-8")
    fam_meta = load_json(RAW_CAZY / "cazy_family_meta.json")
    uniprot_list = load_json(RAW_CAZY / "uniprot_up000001452_full.json")
    rhea_map = load_json(RAW_CAZY / "rhea_reactions.json")

    # Index UniProt by lowercase spd_XXXX
    up_by_spd: dict[str, dict] = {}
    for entry in uniprot_list:
        for g in entry.get("genes", []):
            for o in g.get("orderedLocusNames", []):
                v = o.get("value", "").lower()
                if v.startswith("spd_"):
                    up_by_spd[v] = entry

    # Optional KEGG cross-links
    kegg_ec: dict[str, list[str]] = defaultdict(list)
    kegg_rn_ko: dict[str, list[str]] = defaultdict(list)
    kegg_ko_spd: dict[str, list[str]] = defaultdict(list)
    if (RAW_KEGG / "link_ec_spd.tsv").exists():
        for line in (RAW_KEGG / "link_ec_spd.tsv").read_text().splitlines():
            parts = line.split("\t")
            if len(parts) >= 2:
                kegg_ec[parts[0].replace("spd:", "").lower()].append(parts[1].replace("ec:", ""))
    if (RAW_KEGG / "link_ko_spd.tsv").exists():
        for line in (RAW_KEGG / "link_ko_spd.tsv").read_text().splitlines():
            parts = line.split("\t")
            if len(parts) >= 2:
                kegg_ko_spd[parts[0].replace("spd:", "").lower()].append(parts[1].replace("ko:", ""))
    if (RAW_KEGG / "link_rn_ko.tsv").exists():
        for line in (RAW_KEGG / "link_rn_ko.tsv").read_text().splitlines():
            parts = line.split("\t")
            if len(parts) >= 2:
                kegg_rn_ko[parts[0].replace("ko:", "")].append(parts[1].replace("rn:", ""))

    # Local envelope core.json for cross-referencing gene symbols
    env_genes = load_json(LOCAL_ENVELOPE).get("genes", {}) if LOCAL_ENVELOPE.exists() else {}

    # Parse CAZy b433.html protein rows
    rows = re.findall(r"<tr[^>]*>(.*?)</tr>", raw_html, re.S)
    parsed_by_locus: dict[str, dict[str, Any]] = {}
    for r in rows:
        tds = re.findall(r'<td[^>]*class="tdlistprot[^"]*"[^>]*>(.*?)</td>', r, re.S)
        if len(tds) < 2:
            continue
        name = re.sub(r"\s+", " ", htmllib.unescape(re.sub(r"<[^>]+>", "", tds[0]))).strip()
        fams_str = re.sub(r"\s+", " ", htmllib.unescape(re.sub(r"<[^>]+>", "", tds[1]))).strip()
        gb_list = re.findall(r"val=([A-Z]{3}\d+\.\d+)", r)
        m = re.search(r"SPD_?(\d{4})", name, re.I)
        if not m:
            continue
        locus = f"spd_{m.group(1)}"
        is_frag = "fragment" in name.lower()
        fam_tokens = [x.strip() for x in fams_str.split(",") if x.strip()]
        # Deduplicate while preserving order for families list, keep domain count in note
        if locus in parsed_by_locus:
            # Keep the non-fragment / newer accession (e.g., SPD_0300 ABJ55130.2 over .1)
            prev = parsed_by_locus[locus]
            if prev["is_fragment"] and not is_frag:
                parsed_by_locus[locus] = {
                    "locus": locus, "cazy_label": name, "fam_tokens": fam_tokens,
                    "genbank": gb_list, "is_fragment": is_frag,
                }
            continue
        parsed_by_locus[locus] = {
            "locus": locus, "cazy_label": name, "fam_tokens": fam_tokens,
            "genbank": gb_list, "is_fragment": is_frag,
        }

    enzymes: list[dict[str, Any]] = []
    class_loci: dict[str, set[str]] = {c: set() for c in ("GH", "GT", "PL", "CE", "AA", "CBM")}
    family_breakdown: dict[str, dict[str, Any]] = {}

    for locus in sorted(parsed_by_locus.keys()):
        rec = parsed_by_locus[locus]
        up = up_by_spd.get(locus, {})
        acc = up.get("primaryAccession") or ""
        gn = ""
        if up.get("genes"):
            gn = up["genes"][0].get("geneName", {}).get("value", "") or ""
        if not gn and locus.upper() in env_genes:
            gn = env_genes[locus.upper()].get("gene", "") or ""

        pname = ""
        if up:
            pd = up.get("proteinDescription", {})
            if pd.get("recommendedName"):
                pname = pd["recommendedName"].get("fullName", {}).get("value", "")
            elif pd.get("submissionNames"):
                pname = pd["submissionNames"][0].get("fullName", {}).get("value", "")

        # EC numbers: merge UniProt + KEGG + curated
        ec_set: list[str] = []
        for x in up.get("proteinDescription", {}).get("recommendedName", {}).get("ecNumbers", []):
            if x.get("value") and x["value"] not in ec_set:
                ec_set.append(x["value"])
        for x in kegg_ec.get(locus, []):
            if x not in ec_set:
                ec_set.append(x)

        # Rhea reactions from UniProt
        rxn_ids: list[str] = []
        rhea_eqs: list[str] = []
        for c in up.get("comments", []):
            if c.get("commentType") == "CATALYTIC ACTIVITY":
                for xr in c.get("reaction", {}).get("reactionCrossReferences", []):
                    if xr.get("database") == "Rhea":
                        rid = xr.get("id", "")
                        if rid.startswith("RHEA:") and rid not in rxn_ids:
                            rxn_ids.append(rid)
                            eq = rhea_map.get(rid, {}).get("equation", "")
                            if eq:
                                rhea_eqs.append(eq)

        # KEGG reaction IDs via KO join
        for ko in kegg_ko_spd.get(locus, []):
            for rn in kegg_rn_ko.get(ko, []):
                if rn not in rxn_ids:
                    rxn_ids.append(rn)

        # Build families array
        unique_fams = []
        fam_counts: dict[str, int] = defaultdict(int)
        for ft in rec["fam_tokens"]:
            fam_counts[ft] += 1
            if ft not in unique_fams:
                unique_fams.append(ft)

        families_out = []
        for fam in unique_fams:
            if fam.startswith("CBM"):
                cls = "CBM"
            elif fam.startswith("GH"):
                cls = "GH"
            elif fam.startswith("GT"):
                cls = "GT"
            elif fam.startswith("PL"):
                cls = "PL"
            elif fam.startswith("CE"):
                cls = "CE"
            elif fam.startswith("AA"):
                cls = "AA"
            else:
                cls = "GT"
            fm = fam_meta.get(fam, {})
            mech = normalize_mechanism(fam, fm.get("mechanism", ""))
            fold = normalize_fold(fam, fm.get("fold", ""))
            fam_obj = {"family": fam, "class": cls, "mechanism": mech, "fold": fold}
            if fam_counts[fam] > 1:
                fam_obj["copies"] = fam_counts[fam]
            families_out.append(fam_obj)

            if cls in class_loci:
                class_loci[cls].add(locus)
            if fam not in family_breakdown:
                family_breakdown[fam] = {
                    "class": cls, "count": 0, "mechanism": mech, "fold": fold, "loci": []
                }
            family_breakdown[fam]["count"] += 1
            family_breakdown[fam]["loci"].append(locus)

        cur = CURATED_BIOCHEM.get(locus, {})
        for x in cur.get("ec", []):
            if x not in ec_set:
                ec_set.append(x)
        for x in cur.get("reactions", []):
            if x not in rxn_ids:
                rxn_ids.append(x)

        gene_sym = cur.get("gene") or gn or locus
        display_prot = cur.get("display_protein") or (pname if pname else rec["cazy_label"])
        notes = cur.get("notes") or f"CAZy b433 D39 entry ({', '.join(rec['genbank'])}): {rec['cazy_label']}"
        if rec["is_fragment"] and "fragment" not in notes.lower():
            notes += " (annotated as fragment in CAZy b433)."

        # Infer substrate class if not curated
        sub_cls = cur.get("substrate_class")
        if not sub_cls:
            primary_cls = families_out[0]["class"] if families_out else "CAZy"
            sub_cls = {
                "GH": "Glycoside hydrolase",
                "GT": "Glycosyltransferase",
                "PL": "Polysaccharide lyase",
                "CE": "Carbohydrate esterase",
                "CBM": "Carbohydrate-binding module",
            }.get(primary_cls, "CAZy")

        item: dict[str, Any] = {
            "locus": locus,
            "gene": gene_sym,
            "display_protein": display_prot,
            "uniprot": acc,
            "genbank": rec["genbank"],
            "families": families_out,
            "ec": ec_set,
            "reactions": rxn_ids,
            "rhea_equations": rhea_eqs,
            "donor": cur.get("donor"),
            "donor_cpd": cur.get("donor_cpd"),
            "acceptor": cur.get("acceptor"),
            "acceptor_cpd": cur.get("acceptor_cpd"),
            "product": cur.get("product"),
            "product_cpd": cur.get("product_cpd"),
            "cofactor_out": cur.get("cofactor_out"),
            "cofactor_out_cpd": cur.get("cofactor_out_cpd"),
            "substrate_class": sub_cls,
            "notes": notes,
        }
        if rec["is_fragment"]:
            item["fragment"] = True
        enzymes.append(item)

    # Append clearly flagged pseudogenes
    for pg in PSEUDOGENE_ENTRIES:
        enzymes.append(dict(pg))

    family_summary = {cls: len(loci) for cls, loci in class_loci.items()}
    # Sort family_breakdown nicely by class then family number
    def _fam_key(k: str):
        m = re.match(r"([A-Z]+)(\d*)", k)
        return (m.group(1), int(m.group(2)) if m and m.group(2) else 9999)
    family_breakdown = {k: family_breakdown[k] for k in sorted(family_breakdown.keys(), key=_fam_key)}

    return {
        "meta": {
            "organism": "Streptococcus pneumoniae D39",
            "strain_accessions": ["CP000410", "NC_008533.2", "UP000001452"],
            "sources": [
                "CAZy.org genome b433 (https://www.cazy.org/b433.html) + 46 family pages",
                "UniProtKB REST proteome:UP000001452 (1,910 entries; 6 with UniProt CAZy xrefs)",
                "Rhea REST API (https://www.rhea-db.org/rhea; 38 reactions)",
                "KEGG spd (link_ec_spd, link_ko_spd, link_rn_ko)",
                "Local verified CPS-enzymes/data/spn.json (serotype 2 CR931633)",
                "Local verified spn_cell_envelope/data/core.json",
            ],
            "generated_at": str(date.today()),
            "cazy_web_status": "OK (HTTP 200 on https://www.cazy.org/b433.html and all 46 family pages; zero anti-bot/CAPTCHA gates encountered)",
            "unique_cazy_loci": len(parsed_by_locus),
            "pseudogene_count": len(PSEUDOGENE_ENTRIES),
            "fragment_count": sum(1 for v in parsed_by_locus.values() if v["is_fragment"]),
            "note": "family_summary counts unique D39 loci possessing at least one module of each CAZy class (multidomain enzymes like NanA GH33+CBM40 appear in both GH and CBM). AA family count is 0 in D39. SPD_0300 (PL12) appeared twice in CAZy b433 (ABJ55130.1/.2) and is deduplicated. cps2P (spd_0327, glf remnant) is listed with pseudogene: true and excluded from catalytic counts.",
        },
        "enzymes": enzymes,
        "family_summary": family_summary,
        "family_breakdown": family_breakdown,
    }


# ---------------------------------------------------------------------------
# Pathway builder helpers (exact SCHEMA.md §6 contract)
# ---------------------------------------------------------------------------

def _node(
    nid: str, cpd: str, label: str, x: int, y: int, *,
    label_pos: str = "top", highlight: str | None = None, scale: float = 0.85,
    show_struct: bool = True, render_mode: str = "chem", box_pad: tuple[int, int] = (12, 8),
    label_dx: int = 0, label_dy: int = 0,
) -> dict[str, Any]:
    return {
        "id": nid, "cpd": cpd, "label": label, "showLabel": True,
        "labelPos": label_pos, "labelOffset": {"dx": label_dx, "dy": label_dy},
        "highlightBox": highlight, "boxPad": {"x": box_pad[0], "y": box_pad[1]},
        "x": x, "y": y, "scale": scale,
        "showStructure": show_struct, "renderMode": render_mode,
    }


def _enz(protein: str, locus: str, rxn: str | None = None, cazy: str | None = None, note: str | None = None) -> dict[str, Any]:
    return {"protein": protein, "locus": locus, "reactionId": rxn, "cazy": cazy, "note": note}


def _cf(
    cid: str, cf_in: list[tuple[str, str]], cf_out: list[tuple[str, str]], *,
    side: str = "left", t: float = 0.5, span: float = 0.18, depth: int = 34,
    step_idx: int = 0, dx: int = 0, dy: int = 0,
) -> dict[str, Any]:
    return {
        "id": cid, "stepIndex": step_idx,
        "in": [{"cpd": c, "label": l} for c, l in cf_in],
        "out": [{"cpd": c, "label": l} for c, l in cf_out],
        "side": side, "t": t, "arcSpan": span, "arcDepth": depth,
        "offset": {"dx": dx, "dy": dy}, "displayOverride": None,
    }


def _edge(
    eid: str, frm: str, to: str, enzymes: list[dict], *,
    fa: str = "right", ta: str = "left", regime: str = "denovo", color: str | None = None,
    dashed: bool = False, routing: str = "straight", corner: int = 12,
    waypoints: list[dict] | None = None, label_layout: str = "above",
    lx: int = 0, ly: int = 0, cofactors: list[dict] | None = None,
    mid_arrows: list[float] | None = None, hide_label: bool = False,
) -> dict[str, Any]:
    palette = {"denovo": "#F3352F", "salvage": "#00BCF2", "neutral": "#231F20", "inhibition": "#BF1E2D"}
    obj = {
        "id": eid, "from": frm, "to": to, "fromAnchor": fa, "toAnchor": ta,
        "regime": regime, "color": color or palette.get(regime, "#231F20"),
        "dashed": dashed, "inhibition": regime == "inhibition",
        "routing": routing, "cornerRadius": corner, "waypoints": waypoints or [],
        "curveOffset": {"dx": 0, "dy": 0},
        "midArrowheads": mid_arrows or [],
        "enzymes": enzymes, "labelLayout": label_layout,
        "labelOffset": {"dx": lx, "dy": ly},
        "cofactors": cofactors or [], "elementarySteps": [],
    }
    if hide_label:
        obj["hideLabel"] = True
    return obj


def _annot(aid: str, text: str, x: int, y: int, *, color: str = "#000000", fw: str = "700", fs: int = 13, align: str = "left") -> dict[str, Any]:
    return {"id": aid, "text": text, "x": x, "y": y, "color": color, "fontWeight": fw, "fontSize": fs, "align": align}


def _region(rid: str, label: str, x: int, y: int, w: int, h: int, fill: str = "#E9E9FC", lcol: str = "#000000") -> dict[str, Any]:
    return {"id": rid, "type": "subpathway", "label": label, "x": x, "y": y, "w": w, "h": h, "fill": fill, "labelColor": lcol}


def build_glycan_pathways() -> dict[str, Any]:
    pathways = [
        _build_cazy_cps2(),
        _build_cazy_pg(),
        _build_cazy_ta(),
        _build_cazy_mucin(),
        _build_cazy_glycogen(),
    ]
    return {"pathways": pathways}


def _build_cazy_cps2() -> dict[str, Any]:
    return {
        "id": "cazy_cps2",
        "title": "Serotype 2 Capsule (CPS2) Biosynthesis",
        "shortTitle": "Serotype 2 Capsule (CPS2) Biosynthesis",
        "subtitle": "Nucleotide-sugar precursors, Cps2E/T/F/G/I repeat unit & Wzx/Wzy/LCP",
        "chapter": "Cell Envelope & Glycobiology (CAZy)",
        "category": "cazy",
        "description": "Complete S. pneumoniae D39 serotype 2 capsular polysaccharide (CR931633) pathway: nucleotide-sugar precursors (Glc-6P → Glc-1P → UDP-Glc / UDP-GlcA / dTDP-L-Rha), sequential assembly of the 6-sugar Und-PP repeat unit (Cps2E/T/F/G/I), Wzx flipping (Cps2J), Wzy polymerization (Cps2H, β1-3), LCP attachment (Cps2A), Und-P recycling (UppP), and Cps2B/C/D tyrosine phosphoregulation hub. Note: cps2P (spd_0327, glf) is a non-functional pseudogene.",
        "canvas": {
            "width": 1300, "height": 840, "showMembrane": True, "membraneY": 190, "membraneHeight": 46,
            "extracellularLabel": "Extracellular", "cytoplasmLabel": "Cytoplasm",
        },
        "regions": [
            _region("reg_cps_nuc", "Nucleotide-sugar precursor synthesis", 40, 282, 560, 265, "#E9E9FC"),
            _region("reg_cps_ru", "cps2 hexasaccharide repeat-unit assembly (Und-PP)", 40, 575, 1215, 225, "#E9E9FC"),
            _region("reg_cps_reg", "Cps2B/C/D phosphoregulatory hub", 940, 282, 330, 148, "#F6EFE2"),
        ],
        "transporters": [
            {
                "id": "tx_cps2j", "archetype": "mfs", "label": "Cps2J (Wzx flippase)", "locus": "spd_0325",
                "x": 900, "labelSide": "right",
                "subunits": [{"id": "J", "fill": "#2AB9E7", "textColor": "#000000"}],
            },
            {
                "id": "tx_cps2h", "archetype": "mfs", "label": "Cps2H (Wzy polymerase)", "locus": "spd_0323",
                "x": 640, "labelSide": "left",
                "subunits": [{"id": "H", "fill": "#F6AA2B", "textColor": "#000000"}],
            },
            {
                "id": "tx_cps2a", "archetype": "unknown", "label": "Cps2A (LCP ligase)", "locus": "spd_0315",
                "x": 360, "labelSide": "left",
                "subunits": [{"id": "A", "fill": "#00A65F", "textColor": "#000000"}],
            },
        ],
        "nodes": [
            _node("n_g6p", "C00092", "D-Glucose 6-P", 110, 345, label_pos="top", scale=0.72),
            _node("n_g1p", "C00103", "α-D-Glucose 1-P", 300, 345, label_pos="top", scale=0.72),
            _node("n_udpglc", "C00029", "UDP-D-glucose", 505, 345, label_pos="top", highlight="#E7F2EC", scale=0.68),
            _node("n_udpglca", "C00167", "UDP-D-glucuronate", 735, 345, label_pos="top", highlight="#E7F2EC", scale=0.68),
            _node("n_tdpglc", "C00842", "dTDP-D-glucose", 300, 480, label_pos="bottom", scale=0.68),
            _node("n_tdprha", "C03319", "dTDP-L-rhamnose", 530, 480, label_pos="bottom", highlight="#E7F2EC", scale=0.68),
            # Repeat-unit assembly line
            _node("n_undp", "UND_P", "Und-P", 115, 685, label_pos="bottom", scale=0.72),
            _node("n_undppglc", "UND_PP_GLC", "Und-PP-β-D-Glcp", 315, 685, label_pos="bottom", scale=0.70),
            _node("n_ru2", "CPS2_RU_DISAC", "Und-PP-Glc-Rha\n(β1-4)", 525, 685, label_pos="bottom", show_struct=False, render_mode="label_only", highlight="#FFFFFF"),
            _node("n_ru4", "CPS2_RU_TETRASAC", "Und-PP-Glc-Rha₃\n(α1-3, α1-3)", 740, 685, label_pos="bottom", show_struct=False, render_mode="label_only", highlight="#FFFFFF"),
            _node("n_ru5", "CPS2_RU_PENTASAC", "Und-PP-Glc-Rha₃-Glc\n(α1-2 branch)", 960, 685, label_pos="bottom", show_struct=False, render_mode="label_only", highlight="#FFFFFF"),
            _node("n_ru6", "CPS2_RU_COMPLETE", "Und-PP-cps2 RU\n(6 sugars, α1-6 GlcA)", 1140, 685, label_pos="bottom", show_struct=False, render_mode="label_only", highlight="#E7F2EC"),
            # Extracellular export & mature CPS
            _node("n_ext_ru", "CPS2_RU_COMPLETE", "Flipped cps2 RU\n(Und-PP)", 900, 105, label_pos="top", show_struct=False, render_mode="label_only"),
            _node("n_ext_poly", "CPS2_POLYMER", "Serotype 2 CPS\n(β1-3 linked)", 640, 105, label_pos="top", show_struct=False, render_mode="label_only", highlight="#E7F2EC"),
            _node("n_ext_pg", "PG_CROSSLINKED", "PG-anchored\nCapsule (cps2)", 360, 105, label_pos="top", show_struct=False, render_mode="label_only", highlight="#E7F2EC"),
        ],
        "edges": [
            _edge("e_pgca", "n_g6p", "n_g1p", [_enz("PgcA", "spd_1326", "RHEA:23536")], label_layout="above"),
            _edge("e_galu", "n_g1p", "n_udpglc", [_enz("GalU", "spd_1919", "RHEA:19889")], label_layout="above",
                  cofactors=[_cf("cf_galu", [("C00075", "UTP")], [("C00013", "PPi")], side="bottom", t=0.5, depth=30)]),
            _edge("e_cps2k", "n_udpglc", "n_udpglca", [_enz("Cps2K (Ugd)", "spd_0326", "RHEA:23596")], label_layout="above", ly=-42,
                  cofactors=[_cf("cf_cps2k", [("C00003", "2 NAD+")], [("C00004", "2 NADH")], side="bottom", t=0.5, depth=30)]),
            _edge("e_cps2l", "n_g1p", "n_tdpglc", [_enz("Cps2L (RmlA)", "spd_0328", "RHEA:15225")], fa="bottom", ta="top", label_layout="tandem_left", lx=-8,
                  cofactors=[_cf("cf_cps2l", [("C00459", "dTTP")], [("C00013", "PPi")], side="right", t=0.5, depth=30)]),
            _edge("e_cps2nmo", "n_tdpglc", "n_tdprha", [
                _enz("Cps2N (RmlB)", "spd_0330", "RHEA:17221"),
                _enz("Cps2M (RmlC)", "spd_0329", "R02774"),
                _enz("Cps2O (RmlD)", "spd_0331", "R02777"),
            ], label_layout="tandem_above", ly=-34, mid_arrows=[0.33, 0.66],
               cofactors=[_cf("cf_rmld", [("C00005", "NADPH")], [("C00006", "NADP+")], side="bottom", t=0.72, depth=26)]),
            # Repeat-unit GTs
            _edge("e_cps2e", "n_undp", "n_undppglc", [_enz("Cps2E (WchA, iGT)", "spd_0319", "CAZY_RXN_CPS2E_IGT", None, "Non-CAZy PGT (WbaP-like)")], label_layout="above",
                  cofactors=[_cf("cf_2e", [("C00029", "UDP-Glc")], [("C00105", "UMP")], side="bottom", t=0.5, depth=28)]),
            _edge("e_cps2t", "n_undppglc", "n_ru2", [_enz("Cps2T (WchF, 1GT)", "spd_0320", "CAZY_RXN_CPS2T_1GT", "GT4 · ret")], label_layout="above",
                  cofactors=[_cf("cf_2t", [("C03319", "dTDP-Rha")], [("C00363", "dTDP")], side="bottom", t=0.5, depth=28)]),
            _edge("e_cps2f", "n_ru2", "n_ru4", [_enz("Cps2F (WchG, 2/3GT)", "spd_0321", "CAZY_RXN_CPS2F_2GT3GT", "GT2 · inv", "Bifunctional: adds two α1-3 L-Rhap")], label_layout="above",
                  cofactors=[_cf("cf_2f", [("C03319", "2 dTDP-Rha")], [("C00363", "2 dTDP")], side="bottom", t=0.5, depth=28)]),
            _edge("e_cps2g", "n_ru4", "n_ru5", [_enz("Cps2G (WchH, 4GT)", "spd_0322", "CAZY_RXN_CPS2G_4GT", "GT4 · ret")], label_layout="above",
                  cofactors=[_cf("cf_2g", [("C00029", "UDP-Glc")], [("C00015", "UDP")], side="bottom", t=0.5, depth=28)]),
            _edge("e_cps2i", "n_ru5", "n_ru6", [_enz("Cps2I (WchI, 5GT)", "spd_0324", "CAZY_RXN_CPS2I_5GT", "GT4 · ret")], label_layout="above",
                  cofactors=[_cf("cf_2i", [("C00167", "UDP-GlcA")], [("C00015", "UDP")], side="bottom", t=0.5, depth=28)]),
            # Flipping, polymerization, attachment, Und-P cycle
            _edge("e_flip", "n_ru6", "n_ext_ru", [_enz("Cps2J (Wzx flippase)", "spd_0325")], fa="top", ta="bottom", routing="orthogonal",
                  waypoints=[{"x": 1140, "y": 540}, {"x": 900, "y": 540}], regime="neutral", label_layout="tandem_right", hide_label=True),
            _edge("e_wzy", "n_ext_ru", "n_ext_poly", [_enz("Cps2H (Wzy)", "spd_0323", None, None, "β1-3 repeat-unit polymerase")], fa="left", ta="right", label_layout="above",
                  cofactors=[_cf("cf_wzy", [], [("UND_PP", "Und-PP")], side="bottom", t=0.5, depth=22)]),
            _edge("e_lcp", "n_ext_poly", "n_ext_pg", [_enz("Cps2A (LCP)", "spd_0315", None, None, "Transfers CPS to PG; also LytR/Psr")], fa="left", ta="right", label_layout="above"),
            _edge("e_undp_cyc", "n_ext_pg", "n_undp", [_enz("UppP (BacA)", "spd_0417", "RHEA:28094", None, "Recycles Und-PP → Und-P")], fa="left", ta="left", routing="orthogonal",
                  waypoints=[{"x": 12, "y": 105}, {"x": 12, "y": 685}], regime="salvage", dashed=True, label_layout="tandem_right", ly=195,
                  cofactors=[_cf("cf_uppp", [("C00001", "H2O")], [("C00009", "Pi")], side="bottom", t=0.08, depth=26)]),
        ],
        "annotations": [
            _annot("a_cps_title", "De novo CPS2 Synthesis", 1035, 108, color="#F3352F", fs=14),
            _annot("a_cps_reg", "Cps2B (spd_0316, Tyr phosphatase · RHEA:10684)\nCps2C (spd_0317, PCP-2a chain-length regulator)\nCps2D (spd_0318, Tyr kinase · RHEA:10596)", 955, 326, color="#3A3122", fw="400", fs=10.5),
            _annot("a_cps_pseudo", "Note: cps2P (spd_0327, glf) is a PSEUDOGENE\n(non-functional remnant; no D-Galf in cps2).", 955, 392, color="#BF1E2D", fw="700", fs=10.5),
            _annot("a_cps_cyc", "Und-P Recycling\n(UppP, spd_0417)", 48, 148, color="#00BCF2", fw="700", fs=11),
        ],
    }


def _build_cazy_pg() -> dict[str, Any]:
    return {
        "id": "cazy_pg",
        "title": "Peptidoglycan Precursors, Polymerization & Remodeling",
        "shortTitle": "Peptidoglycan Precursors, Polymerization & Remodeling",
        "subtitle": "MurA–G, MurT/GatD, MurM/N, SEDS/PBPs, PgdA (CE4) & LytABC",
        "chapter": "Cell Envelope & Glycobiology (CAZy)",
        "category": "cazy",
        "description": "Complete S. pneumoniae D39 peptidoglycan pathway from F6P through UDP-GlcNAc (GlmS/GlmM/GlmU), UDP-MurNAc-pentapeptide (MurA1/A2–MurF, MurI), Lipid I/II (MraY, MurG GT28), branching & amidation (MurM/N, MurT/GatD), flipping (MurJ), SEDS/PBP polymerization (FtsW/RodA GT119, PBP1A/1B/2A GT51, PBP2X/2B TP), and CAZy modification/remodeling (PgdA CE4, OatA, MpgA/MpgB GH23, LytA, LytB GH73, LytC GH25).",
        "canvas": {
            "width": 1310, "height": 850, "showMembrane": True, "membraneY": 230, "membraneHeight": 46,
            "extracellularLabel": "Extracellular", "cytoplasmLabel": "Cytoplasm",
        },
        "regions": [
            _region("reg_pg_nuc", "Hexosamine & MurNAc-pentapeptide synthesis", 35, 330, 760, 255, "#E9E9FC"),
            _region("reg_pg_lip", "Lipid I/II assembly", 35, 615, 920, 195, "#E9E9FC"),
            _region("reg_pg_mod", "PG Modification & Hydrolases", 965, 330, 320, 175, "#F6EFE2"),
        ],
        "transporters": [
            {
                "id": "tx_murj", "archetype": "mfs", "label": "MurJ (Lipid II flippase)", "locus": "spd_1358",
                "x": 920, "labelSide": "right",
                "subunits": [{"id": "J", "fill": "#2AB9E7", "textColor": "#000000"}],
            },
            {
                "id": "tx_seds", "archetype": "mfs", "label": "FtsW / RodA (GT119)", "locus": "spd_0952 / 0706",
                "x": 650, "labelSide": "left",
                "subunits": [{"id": "S", "fill": "#F6AA2B", "textColor": "#000000"}],
            },
        ],
        "nodes": [
            _node("n_f6p", "C00085", "Fructose 6-P", 110, 395, label_pos="top", scale=0.70),
            _node("n_glcnac1p", "C04256", "GlcNAc 1-P", 320, 395, label_pos="top", scale=0.68),
            _node("n_udpglcnac", "C00043", "UDP-GlcNAc", 545, 395, label_pos="top", highlight="#E7F2EC", scale=0.66),
            _node("n_udpmurnac", "C01050", "UDP-MurNAc", 545, 520, label_pos="left", scale=0.66),
            _node("n_udppp", "UDP_MURNAC_PP", "UDP-MurNAc-\npentapeptide", 230, 520, label_pos="top", show_struct=False, render_mode="label_only", highlight="#FFFFFF"),
            _node("n_lipid1", "LIPID_I", "Lipid I\n(Und-PP-MurNAc-pp)", 230, 700, label_pos="bottom", show_struct=False, render_mode="label_only", highlight="#FFFFFF"),
            _node("n_lipid2", "PG_MURNAC", "Lipid II\n(GlcNAc-MurNAc-pp)", 555, 700, label_pos="bottom", scale=0.68),
            _node("n_lipid2_mod", "LIPID_II_AMID", "Amidated / Branched\nLipid II (isoGln, Ser/Ala)", 920, 700, label_pos="bottom", show_struct=False, render_mode="label_only", highlight="#E7F2EC"),
            # Extracytoplasmic PG
            _node("n_ext_lip2", "PG_MURNAC", "Flipped Lipid II", 920, 140, label_pos="top", scale=0.62),
            _node("n_pg_nascent", "PG_POLYMER", "Glycan Strands\n(un-crosslinked)", 650, 140, label_pos="top", show_struct=False, render_mode="label_only", highlight="#FFFFFF"),
            _node("n_pg_xl", "PG_CROSSLINKED", "Cross-linked PG\nSacculus", 370, 140, label_pos="top", show_struct=False, render_mode="label_only", highlight="#E7F2EC"),
            _node("n_pg_mod", "PG_DEACETYL", "Modified PG\n(de-Ac GlcN / O-Ac MurNAc)", 120, 140, label_pos="top", show_struct=False, render_mode="label_only", highlight="#E7F2EC"),
            _node("n_pg_frag", "PG_MUROPEPTIDE", "Remodeled PG &\nMuropeptides", 1125, 140, label_pos="top", show_struct=False, render_mode="label_only"),
        ],
        "edges": [
            _edge("e_glm", "n_f6p", "n_glcnac1p", [
                _enz("GlmS", "spd_0248", "RHEA:13237"),
                _enz("GlmM", "spd_1390", "RHEA:23424"),
            ], label_layout="tandem_above", mid_arrows=[0.5],
               cofactors=[_cf("cf_glms", [("C00064", "L-Gln")], [("C00025", "L-Glu")], side="bottom", t=0.35, depth=26)]),
            _edge("e_glmu", "n_glcnac1p", "n_udpglcnac", [_enz("GlmU", "spd_0874", "RHEA:13509")], label_layout="above",
                  cofactors=[_cf("cf_glmu", [("C00024", "Ac-CoA"), ("C00075", "UTP")], [("C00010", "CoA"), ("C00013", "PPi")], side="top", t=0.5, depth=28)]),
            _edge("e_murab", "n_udpglcnac", "n_udpmurnac", [
                _enz("MurA1/A2", "spd_0967 / 1764", "RHEA:18681"),
                _enz("MurB", "spd_1222", "RHEA:12248"),
            ], fa="bottom", ta="top", label_layout="tandem_right", mid_arrows=[0.5],
               cofactors=[_cf("cf_mura", [("C00074", "PEP"), ("C00005", "NADPH")], [("C00009", "Pi"), ("C00006", "NADP+")], side="left", t=0.5, depth=28)]),
            _edge("e_murcf", "n_udpmurnac", "n_udppp", [
                _enz("MurC", "spd_1349", "RHEA:23372"),
                _enz("MurD", "spd_0598", "RHEA:16429"),
                _enz("MurE", "spd_1359", "RHEA:17969"),
                _enz("MurF", "spd_1483", "RHEA:16085"),
            ], fa="left", ta="right", label_layout="tandem_above", mid_arrows=[0.25, 0.5, 0.75],
               cofactors=[_cf("cf_murcf", [("C00002", "4 ATP")], [("C00008", "4 ADP+Pi")], side="bottom", t=0.5, depth=26)]),
            _edge("e_mray", "n_udppp", "n_lipid1", [_enz("MraY", "spd_0307", "RHEA:21920")], fa="bottom", ta="top", label_layout="tandem_right",
                  cofactors=[_cf("cf_mray", [("UND_P", "Und-P")], [("C00105", "UMP")], side="left", t=0.5, depth=28)]),
            _edge("e_murg", "n_lipid1", "n_lipid2", [_enz("MurG", "spd_0599", "RHEA:23192", "GT28 · inv")], label_layout="above",
                  cofactors=[_cf("cf_murg", [("C00043", "UDP-GlcNAc")], [("C00015", "UDP")], side="bottom", t=0.5, depth=28)]),
            _edge("e_murt_murn", "n_lipid2", "n_lipid2_mod", [
                _enz("MurT/GatD", "spd_1416-1417", "RHEA:57928"),
                _enz("MurM/MurN", "spd_0535-0536", None, None, "Adds Ala/Ser-Ala interpeptide bridge"),
            ], label_layout="tandem_above", mid_arrows=[0.5],
               cofactors=[_cf("cf_murt", [("C00064", "L-Gln"), ("C00002", "ATP")], [("C00025", "L-Glu"), ("C00008", "ADP")], side="bottom", t=0.45, depth=28)]),
            _edge("e_murj", "n_lipid2_mod", "n_ext_lip2", [_enz("MurJ (flippase)", "spd_1358")], fa="top", ta="bottom", regime="neutral", label_layout="tandem_left", lx=-6),
            _edge("e_pg_gt", "n_ext_lip2", "n_pg_nascent", [
                _enz("FtsW / RodA", "spd_0952 / 0706", "RHEA:23708", "GT119 · inv"),
                _enz("PBP1A/1B/2A", "spd_0336/1925/1821", "RHEA:23708", "GT51 · inv"),
            ], fa="left", ta="right", label_layout="above",
               cofactors=[_cf("cf_seds", [], [("UND_PP", "Und-PP")], side="bottom", t=0.5, depth=22)]),
            _edge("e_pg_tp", "n_pg_nascent", "n_pg_xl", [
                _enz("PBP2X / PBP2B", "spd_0306 / 1486", None, None, "Class B transpeptidases (bPBPs)"),
                _enz("PBP1A/1B/2A TP", "spd_0336/1925/1821"),
            ], fa="left", ta="right", label_layout="above"),
            _edge("e_pg_mod", "n_pg_xl", "n_pg_mod", [
                _enz("PgdA (GlcNAc de-Ac)", "spd_1309", None, "CE4 · deAc"),
                _enz("OatA (MurNAc O-Ac)", "spd_1867"),
            ], fa="left", ta="right", regime="salvage", label_layout="above"),
            _edge("e_pg_hyd", "n_pg_xl", "n_pg_frag", [
                _enz("MpgA / MpgB", "spd_1346 / 0912", None, "GH23 · inv"),
                _enz("LytA / LytB / LytC", "spd_1737/0853/1403", None, "GH73/GH25"),
            ], fa="top", ta="top", routing="orthogonal", waypoints=[{"x": 370, "y": 54}, {"x": 1125, "y": 54}],
               regime="salvage", dashed=True, label_layout="above", ly=-2),
        ],
        "annotations": [
            _annot("a_pg_muri", "D-Glu via MurI (spd_1661, RHEA:12813);\nUnd-PP → Und-P via UppP (spd_0417).", 982, 368, color="#3A3122", fw="400", fs=11),
            _annot("a_pg_hyd_list", "Key CAZy PG Hydrolases & Modifiers:\n• PgdA (spd_1309, CE4) — lysozyme resist.\n• MpgB (spd_0912, GH23) — muramidase\n• LytB (spd_0853, GH73) — GlcNAcase\n• LytC (spd_1403, GH25) — muramidase", 982, 412, color="#3A3122", fw="400", fs=10.5),
        ],
    }


def _build_cazy_ta() -> dict[str, Any]:
    return {
        "id": "cazy_ta",
        "title": "Teichoic Acids (LTA & WTA) & Phosphocholine",
        "shortTitle": "Teichoic Acids (LTA & WTA) & Phosphocholine",
        "subtitle": "TarIJ, LicABC/D1–3, LafA/CpoA, TacL (GT121) & LytR/Psr/Cps2A",
        "chapter": "Cell Envelope & Glycobiology (CAZy)",
        "category": "cazy",
        "description": "S. pneumoniae D39 lipoteichoic acid (LTA) and wall teichoic acid (WTA) pathway: CDP-ribitol (TarJ/TarI), CDP-choline (LicA/LicC) activation and phosphocholine decoration (LicD1/LicD2/LicD3), repeat-unit GTs (Spr1223 GT2, Spr1224 GT4, TarP/TarQ), TacF flipping (spd_1128), LTA glycolipid anchor (LafA GT4, CpoA GT4), LTA ligase (TacL GT121), WTA LCP attachment (LytR/Psr/Cps2A), and D-alanylation (DltXABCD).",
        "canvas": {
            "width": 1300, "height": 810, "showMembrane": True, "membraneY": 210, "membraneHeight": 46,
            "extracellularLabel": "Extracellular", "cytoplasmLabel": "Cytoplasm",
        },
        "regions": [
            _region("reg_ta_prec", "Precursors", 40, 310, 560, 215, "#E9E9FC"),
            _region("reg_ta_lta", "LTA glycolipid anchor & chain assembly", 655, 310, 565, 215, "#F6EFE2"),
            _region("reg_ta_ru", "Pneumococcal TA repeat-unit assembly (Und-PP)", 40, 555, 820, 195, "#E9E9FC"),
        ],
        "transporters": [
            {
                "id": "tx_licb", "archetype": "mfs", "label": "LicB (choline uptake)", "locus": "spd_1124",
                "x": 210, "labelSide": "right",
                "subunits": [{"id": "B", "fill": "#00BCF2", "textColor": "#000000"}],
            },
            {
                "id": "tx_tacf", "archetype": "mfs", "label": "TacF (TA flippase)", "locus": "spd_1128",
                "x": 615, "labelSide": "left",
                "subunits": [{"id": "F", "fill": "#2AB9E7", "textColor": "#000000"}],
            },
            {
                "id": "tx_tacl", "archetype": "unknown", "label": "TacL (GT121 LTA ligase)", "locus": "spd_1672",
                "x": 960, "labelSide": "right",
                "subunits": [{"id": "L", "fill": "#F6AA2B", "textColor": "#000000"}],
            },
        ],
        "nodes": [
            _node("n_cho_ext", "C00114", "Choline (host)", 210, 110, label_pos="top", scale=0.72),
            _node("n_cho", "C00114", "Choline", 210, 365, label_pos="left", scale=0.68),
            _node("n_pcho", "C00588", "Phosphocholine", 365, 365, label_pos="top", scale=0.66),
            _node("n_cdpcho", "C00307", "CDP-choline", 515, 365, label_pos="top", highlight="#E7F2EC", scale=0.66),
            _node("n_ru5p", "C00199", "D-Ribulose 5-P", 160, 465, label_pos="left", scale=0.64),
            _node("n_cdprbo", "C00789", "CDP-ribitol", 505, 465, label_pos="bottom", highlight="#E7F2EC", scale=0.66),
            # TA repeat-unit line
            _node("n_undpp_ta0", "UND_P", "Und-P", 115, 655, label_pos="bottom", scale=0.72),
            _node("n_ta_int", "UND_PP_TA_INT", "Und-PP-AATGal-\nGlc-RboP", 390, 655, label_pos="bottom", show_struct=False, render_mode="label_only", highlight="#FFFFFF"),
            _node("n_ta_full", "UND_PP_TA", "Und-PP-TA Repeat\n(2× GalNAc-PCho)", 710, 655, label_pos="bottom", show_struct=False, render_mode="label_only", highlight="#E7F2EC"),
            # LTA glycolipid branch
            _node("n_dag", "DAG_LIPID", "DAG", 735, 415, label_pos="bottom", show_struct=False, render_mode="label_only", highlight="#FFFFFF"),
            _node("n_mglcdag", "MGLCDAG", "Glc-α1,3-DAG", 925, 415, label_pos="bottom", show_struct=False, render_mode="label_only", highlight="#FFFFFF"),
            _node("n_galglcdag", "GALGLCDAG", "Gal-α1,2-Glc-\nα1,3-DAG", 1120, 415, label_pos="bottom", show_struct=False, render_mode="label_only", highlight="#E7F2EC"),
            # Extracellular LTA & WTA
            _node("n_ext_ta", "UND_PP_TA", "Flipped Und-PP-TA\n(polymerized)", 615, 110, label_pos="top", show_struct=False, render_mode="label_only"),
            _node("n_ext_wta", "WTA_POLYMER", "PG-linked WTA\n(CBP scaffold)", 365, 110, label_pos="top", show_struct=False, render_mode="label_only", highlight="#E7F2EC"),
            _node("n_ext_lta", "LTA_POLYMER", "Mature LTA\n(membrane-anchored)", 960, 110, label_pos="top", show_struct=False, render_mode="label_only", highlight="#E7F2EC"),
        ],
        "edges": [
            _edge("e_licb", "n_cho_ext", "n_cho", [_enz("LicB", "spd_1124")], fa="bottom", ta="top", regime="salvage", label_layout="tandem_right", lx=26),
            _edge("e_lica", "n_cho", "n_pcho", [_enz("LicA (Pck)", "spd_1125")], label_layout="above",
                  cofactors=[_cf("cf_lica", [("C00002", "ATP")], [("C00008", "ADP")], side="bottom", t=0.5, depth=24)]),
            _edge("e_licc", "n_pcho", "n_cdpcho", [_enz("LicC", "spd_1123")], label_layout="above", lx=0, ly=-12,
                  cofactors=[_cf("cf_licc", [("C00063", "CTP")], [("C00013", "PPi")], side="bottom", t=0.5, depth=24)]),
            _edge("e_tarij", "n_ru5p", "n_cdprbo", [
                _enz("TarJ", "spd_1126", "RHEA:19921"),
                _enz("TarI", "spd_1127", "RHEA:12456"),
            ], label_layout="tandem_above", mid_arrows=[0.5],
               cofactors=[_cf("cf_tar", [("C00005", "NADPH"), ("C00063", "CTP")], [("C00006", "NADP+"), ("C00013", "PPi")], side="bottom", t=0.5, depth=26)]),
            # TA assembly
            _edge("e_ta_gt", "n_undpp_ta0", "n_ta_int", [
                _enz("Spr1223 / Spr1224", "spd_1199 / 1200", None, "GT2 / GT4"),
                _enz("TarP / TarQ", "spd_1198 / 1197"),
            ], label_layout="tandem_above", mid_arrows=[0.5]),
            _edge("e_licd", "n_ta_int", "n_ta_full", [
                _enz("LicD1 / LicD2", "spd_1129 / 1130"),
                _enz("LicD3", "spd_1201", None, None, "PCho transfer to TA GalNAc residues"),
            ], label_layout="tandem_above", mid_arrows=[0.5],
               cofactors=[_cf("cf_licd", [("C00307", "2 CDP-Cho")], [("C00055", "2 CMP")], side="bottom", t=0.5, depth=24)]),
            _edge("e_tacf", "n_ta_full", "n_ext_ta", [_enz("TacF (flippase)", "spd_1128")], fa="top", ta="bottom", routing="orthogonal",
                  waypoints=[{"x": 710, "y": 530}, {"x": 615, "y": 530}], regime="neutral", label_layout="tandem_right", lx=8, ly=-16),
            # LTA anchor & TacL
            _edge("e_lafa", "n_dag", "n_mglcdag", [_enz("LafA", "spd_0961", "CAZY_RXN_LAFA_GT4", "GT4 · ret")], label_layout="above",
                  cofactors=[_cf("cf_lafa", [("C00029", "UDP-Glc")], [("C00015", "UDP")], side="bottom", t=0.5, depth=26)]),
            _edge("e_cpoa", "n_mglcdag", "n_galglcdag", [_enz("CpoA (LafB)", "spd_0960", "CAZY_RXN_CPOA_GT4", "GT4 · ret")], label_layout="above", lx=-30,
                  cofactors=[_cf("cf_cpoa", [("C00052", "UDP-Gal")], [("C00015", "UDP")], side="bottom", t=0.5, depth=26)]),
            _edge("e_tacl", "n_galglcdag", "n_ext_lta", [_enz("TacL (LTA ligase)", "spd_1672", "CAZY_RXN_TACL_GT121", "GT121 · inv")], fa="top", ta="bottom", routing="orthogonal",
                  waypoints=[{"x": 1120, "y": 270}, {"x": 960, "y": 270}], label_layout="tandem_right"),
            _edge("e_ta_to_lta", "n_ext_ta", "n_ext_lta", [_enz("TacL transfer", "spd_1672", None, "GT121")], fa="right", ta="left", regime="denovo", label_layout="above",
                  cofactors=[_cf("cf_tacl_u", [], [("UND_PP", "Und-PP")], side="bottom", t=0.5, depth=22)]),
            _edge("e_ta_to_wta", "n_ext_ta", "n_ext_wta", [_enz("LytR / Psr / Cps2A", "spd_1741/1202/0315", None, None, "LCP phosphotransferases attach WTA to PG")], fa="left", ta="right", label_layout="above"),
        ],
        "annotations": [
            _annot("a_ta_dlt", "D-Alanylation of TA (spd_2002–2006):\nDltX (spd_2006), DltA (spd_2005), DltB (spd_2004),\nDltC (spd_2003), DltD (spd_2002) → surface charge tuning.", 895, 590, color="#3A3122", fw="400", fs=11),
            _annot("a_ta_licd", "Note: PCho residues on LTA/WTA\nserve as scaffold for LytA/B/C, CbpA/D/E/F, PcpA.", 895, 655, color="#00A256", fw="700", fs=10.5),
        ],
    }


def _build_cazy_mucin() -> dict[str, Any]:
    return {
        "id": "cazy_mucin",
        "title": "Host Mucin & N-Glycan Foraging Cascade",
        "shortTitle": "Host Mucin & N-Glycan Foraging Cascade",
        "subtitle": "NanA/B (GH33), BgaA/C, StrH (GH20), EndoD (GH85) & sugar import",
        "chapter": "Cell Envelope & Glycobiology (CAZy)",
        "category": "cazy",
        "description": "Sequential surface deglycosylation of host airway mucins and N-linked glycoproteins by S. pneumoniae D39 LPXTG/secreted CAZymes: NanA/NanB (GH33 + CBM40) → BgaA (GH2 + 2×CBM71) / BgaC (GH35) → StrH (2×GH20) → EndoD (GH85 + CBM32), plus O-glycanase Eng (GH101 + CBM32) and cognate sugar import (SatABC, PTS spd_0066–0069, spd_1496) feeding NanE-1/NagA (CE9) catabolism.",
        "canvas": {
            "width": 1280, "height": 740, "showMembrane": True, "membraneY": 325, "membraneHeight": 46,
            "extracellularLabel": "Extracellular", "cytoplasmLabel": "Cytoplasm",
        },
        "regions": [
            _region("reg_muc_ext", "Sequential extracellular N-glycan / mucin trimming cascade", 40, 50, 1190, 215, "#F6EFE2"),
            _region("reg_muc_cat", "Catabolism (→ Glycolysis)", 40, 445, 1190, 225, "#E9E9FC"),
        ],
        "transporters": [
            {
                "id": "tx_sat", "archetype": "abc_fused", "label": "SatABC (Neu5Ac ABC)", "locus": "spd_1500-1502",
                "x": 288, "labelSide": "left",
                "subunits": [
                    {"id": "S", "fill": "#00A65F", "textColor": "#000000"},
                    {"id": "B", "fill": "#2AB9E7", "textColor": "#000000"},
                    {"id": "C", "fill": "#2AB9E7", "textColor": "#000000"},
                ],
            },
            {
                "id": "tx_gal_pts", "archetype": "pts", "label": "Gal/GlcNAc PTS", "locus": "spd_0066-0069",
                "x": 640, "labelSide": "left",
                "subunits": [
                    {"id": "A", "fill": "#F6AA2B", "textColor": "#000000"},
                    {"id": "B", "fill": "#EC3780", "textColor": "#000000"},
                    {"id": "C", "fill": "#2AB9E7", "textColor": "#000000"},
                ],
            },
            {
                "id": "tx_man_abc", "archetype": "abc_fused", "label": "N-glycan ABC / PTS", "locus": "spd_1493-1496",
                "x": 1005, "labelSide": "right",
                "subunits": [
                    {"id": "S", "fill": "#C89CEB", "textColor": "#000000"},
                    {"id": "P", "fill": "#2A8CE8", "textColor": "#000000"},
                ],
            },
        ],
        "nodes": [
            _node("n_muc_intact", "MUCIN_GLYCAN", "Intact Host Glycan\n(Neu5Ac-Gal-GlcNAc-Man₃)", 135, 165, label_pos="top", show_struct=False, render_mode="label_only", highlight="#FFFFFF"),
            _node("n_muc_desial", "MUCIN_DESIAL", "Desialylated Glycan\n(Gal-GlcNAc-Man₃)", 420, 165, label_pos="top", show_struct=False, render_mode="label_only", highlight="#FFFFFF"),
            _node("n_muc_degal", "MUCIN_DEGAL", "Gal-trimmed Glycan\n(GlcNAc-Man₃)", 705, 165, label_pos="top", show_struct=False, render_mode="label_only", highlight="#FFFFFF"),
            _node("n_muc_deglcnac", "MUCIN_DEGLCNAC", "Man₃GlcNAc₂\nGlycoprotein", 965, 165, label_pos="top", show_struct=False, render_mode="label_only", highlight="#FFFFFF"),
            _node("n_ngly_core", "NGLYCAN_CORE", "Released N-Glycan\nCore (Man₃GlcNAc)", 1150, 165, label_pos="top", show_struct=False, render_mode="label_only", highlight="#E7F2EC"),
            # Released cytoplasmic sugars
            _node("n_neu5ac", "C00270", "Neu5Ac", 288, 520, label_pos="top", scale=0.68),
            _node("n_glcnac6p", "C00357", "GlcNAc 6-P", 640, 520, label_pos="top", scale=0.68),
            _node("n_glcn6p", "C00352", "Glucosamine 6-P", 640, 625, label_pos="right", show_struct=False, render_mode="label_only", highlight="#E7F2EC"),
            _node("n_f6p_m", "C00085", "Fructose 6-P\n(Glycolysis)", 288, 625, label_pos="left", highlight="#E7F2EC", scale=0.62),
            _node("n_man_pool", "C00159", "D-Mannose /\nMan-oligosac", 1005, 520, label_pos="top", scale=0.66),
            _node("n_gal_pool", "C00124", "D-Galactose\n(Leloir → Glc-1P)", 1005, 625, label_pos="right", highlight="#E7F2EC", scale=0.62),
        ],
        "edges": [
            _edge("e_nana", "n_muc_intact", "n_muc_desial", [
                _enz("NanA", "spd_1504", None, "GH33+CBM40 · ret"),
                _enz("NanB", "spd_1499", None, "GH33+CBM40 · ret"),
            ], regime="salvage", label_layout="above",
               cofactors=[_cf("cf_nana", [("C00001", "H2O")], [("C00270", "Neu5Ac")], side="bottom", t=0.5, depth=26)]),
            _edge("e_bga", "n_muc_desial", "n_muc_degal", [
                _enz("BgaA (β1,4)", "spd_0562", None, "GH2+2×CBM71 · ret"),
                _enz("BgaC (β1,3)", "spd_0065", None, "GH35 · ret"),
            ], regime="salvage", label_layout="above",
               cofactors=[_cf("cf_bga", [("C00001", "H2O")], [("C00124", "D-Gal")], side="bottom", t=0.5, depth=26)]),
            _edge("e_strh", "n_muc_degal", "n_muc_deglcnac", [
                _enz("StrH", "spd_0063", None, "2×GH20 · ret"),
            ], regime="salvage", label_layout="above",
               cofactors=[_cf("cf_strh", [("C00001", "H2O")], [("C00140", "GlcNAc")], side="bottom", t=0.5, depth=26)]),
            _edge("e_endod", "n_muc_deglcnac", "n_ngly_core", [
                _enz("EndoD", "spd_0444", "CAZY_RXN_ENDOD_GH85", "GH85+CBM32 · ret"),
            ], regime="salvage", label_layout="above"),
            # Import into cytoplasm
            _edge("e_imp_neu", "n_muc_desial", "n_neu5ac", [_enz("SatABC", "spd_1500-1502")], fa="bottom", ta="top", routing="orthogonal",
                  waypoints=[{"x": 420, "y": 290}, {"x": 288, "y": 290}], regime="salvage", dashed=True, label_layout="tandem_left", ly=122),
            _edge("e_imp_nag", "n_muc_deglcnac", "n_glcnac6p", [_enz("PTS", "spd_0066-0069")], fa="bottom", ta="top", routing="orthogonal",
                  waypoints=[{"x": 965, "y": 290}, {"x": 640, "y": 290}], regime="salvage", dashed=True, label_layout="tandem_left", ly=122),
            _edge("e_imp_man", "n_ngly_core", "n_man_pool", [_enz("ABC / PTS", "spd_1493-1496")], fa="bottom", ta="top", routing="orthogonal",
                  waypoints=[{"x": 1150, "y": 290}, {"x": 1005, "y": 290}], regime="salvage", dashed=True, label_layout="tandem_right", ly=122),
            # Intracellular catabolism
            _edge("e_nane", "n_neu5ac", "n_glcnac6p", [
                _enz("NanA-lyase / NanK", "spd_1489 / 1488"),
                _enz("NanE-1", "spd_1497", "RHEA:25257"),
            ], regime="neutral", label_layout="above",
               cofactors=[_cf("cf_nank", [("C00002", "ATP")], [("C00008", "ADP"), ("C00022", "Pyr")], side="bottom", t=0.5, depth=26)]),
            _edge("e_naga", "n_glcnac6p", "n_glcn6p", [_enz("NagA", "spd_1866", "RHEA:22936", "CE9 · deAc")], fa="bottom", ta="top", label_layout="tandem_right",
                  cofactors=[_cf("cf_naga", [("C00001", "H2O")], [("C00033", "Acetate")], side="left", t=0.5, depth=24)]),
            _edge("e_nagb", "n_glcn6p", "n_f6p_m", [_enz("NagB (GlmD)", "spd_1246")], fa="left", ta="right", label_layout="above",
                  cofactors=[_cf("cf_nagb", [("C00001", "H2O")], [("C00014", "NH4+")], side="bottom", t=0.5, depth=22)]),
            _edge("e_man_gh", "n_man_pool", "n_gal_pool", [
                _enz("GH38/GH125/GH92", "spd_1971-1973", None, "GH38/125/92"),
                _enz("GalK / GalT-2", "spd_1634 / 1633"),
            ], fa="bottom", ta="top", dashed=True, regime="neutral", label_layout="tandem_left"),
        ],
        "annotations": [
            _annot("a_muc_extra", "Accessory host-glycan CAZymes: Eng (spd_0335, GH101+CBM32, core 1 O-glycanase) · HysA (spd_0287, PL8+CBM70) · UGL (spd_0294, GH88) · GH29/GH95/GH98 fucosidases (spd_1974/1988/1987)", 45, 706, color="#3A3122", fw="400", fs=10.5),
            _annot("a_muc_hdr", "Sequential Exoglycosidase Trimming", 55, 76, color="#00BCF2", fs=13),
        ],
    }


def _build_cazy_glycogen() -> dict[str, Any]:
    return {
        "id": "cazy_glycogen",
        "title": "Glycogen & Maltodextrin Biosynthesis and Turnover",
        "shortTitle": "Glycogen & Maltodextrin Biosynthesis and Turnover",
        "subtitle": "SpuA (GH13), MalXCD, GlgC/A/B, MalP (GT35) & MalQ (GH77)",
        "chapter": "Cell Envelope & Glycobiology (CAZy)",
        "category": "cazy",
        "description": "S. pneumoniae D39 host glycogen scavenging (SpuA GH13+2×CBM41+CBM48, PulA GH13, Amy GH13), maltodextrin uptake (MalXCD ABC transporter, spd_1934–1936), intracellular phosphorolysis/disproportionation (MalP GT35 [GlgP role], MalQ GH77, MalA), and de novo glycogen storage (GlgC/GlgD, GlgA GT5, GlgB GH13+CBM48).",
        "canvas": {
            "width": 1290, "height": 700, "showMembrane": True, "membraneY": 220, "membraneHeight": 46,
            "extracellularLabel": "Extracellular", "cytoplasmLabel": "Cytoplasm",
        },
        "regions": [
            _region("reg_glg_syn", "Glycogen synthesis (storage)", 40, 325, 560, 310, "#E9E9FC"),
            _region("reg_glg_deg", "Turnover & mobilization", 620, 325, 600, 310, "#F6EFE2"),
        ],
        "transporters": [
            {
                "id": "tx_malxcd", "archetype": "abc_fused", "label": "MalXCD (maltodextrin ABC)", "locus": "spd_1934-1936",
                "x": 875, "labelSide": "right",
                "subunits": [
                    {"id": "X", "fill": "#00A65F", "textColor": "#000000"},
                    {"id": "C", "fill": "#2AB9E7", "textColor": "#000000"},
                    {"id": "D", "fill": "#B88E62", "textColor": "#000000"},
                ],
            },
        ],
        "nodes": [
            _node("n_host_glg", "GLYCOGEN_BRANCH", "Host Glycogen /\nPullulan (α1,4 / α1,6)", 440, 115, label_pos="top", show_struct=False, render_mode="label_only", highlight="#FFFFFF"),
            _node("n_ext_md", "MALTODEXTRIN", "Linear Maltodextrins\n(Glc₃–Glc₇)", 875, 115, label_pos="top", show_struct=False, render_mode="label_only", highlight="#E7F2EC"),
            # Cytoplasmic synthesis
            _node("n_g6p_g", "C00092", "D-Glucose 6-P", 120, 415, label_pos="top", scale=0.70),
            _node("n_g1p_g", "C00103", "α-D-Glucose 1-P", 300, 415, label_pos="top", scale=0.70),
            _node("n_adpglc", "C00498", "ADP-D-glucose", 515, 415, label_pos="top", highlight="#E7F2EC", scale=0.66),
            _node("n_lin_glg", "GLYCOGEN", "Linear α-1,4-Glucan\n(elongating)", 515, 565, label_pos="bottom", show_struct=False, render_mode="label_only", highlight="#FFFFFF"),
            _node("n_br_glg", "GLYCOGEN_BRANCH", "Branched Glycogen\n(α-1,4 / α-1,6)", 715, 565, label_pos="bottom", show_struct=False, render_mode="label_only", highlight="#E7F2EC"),
            # Cytoplasmic turnover
            _node("n_cyt_md", "MALTODEXTRIN", "Maltodextrins\n(intracellular)", 875, 415, label_pos="top", show_struct=False, render_mode="label_only", highlight="#FFFFFF"),
            _node("n_glc_out", "C00267", "α-D-Glucose", 1045, 565, label_pos="bottom", scale=0.70),
        ],
        "edges": [
            _edge("e_spua", "n_host_glg", "n_ext_md", [
                _enz("SpuA (pullulanase)", "spd_0250", None, "GH13+CBM41/48 · ret"),
                _enz("PulA / Amy", "spd_1002 / 1215", None, "GH13 · ret"),
            ], regime="salvage", label_layout="above",
               cofactors=[_cf("cf_spua", [("C00001", "H2O")], [], side="bottom", t=0.5, depth=22)]),
            _edge("e_malxcd", "n_ext_md", "n_cyt_md", [_enz("MalXCD", "spd_1934-1936")], fa="bottom", ta="top", regime="salvage", label_layout="tandem_right", lx=28),
            _edge("e_pgca_g", "n_g6p_g", "n_g1p_g", [_enz("PgcA", "spd_1326", "RHEA:23536")], label_layout="above"),
            _edge("e_glgc", "n_g1p_g", "n_adpglc", [_enz("GlgC / GlgD", "spd_1006-1007", "RHEA:12120")], label_layout="above", ly=-34,
                  cofactors=[_cf("cf_glgc", [("C00002", "ATP")], [("C00013", "PPi")], side="bottom", t=0.5, depth=24)]),
            _edge("e_glga", "n_adpglc", "n_lin_glg", [_enz("GlgA", "spd_1008", "RHEA:18189", "GT5 · ret")], fa="bottom", ta="top", label_layout="tandem_left",
                  cofactors=[_cf("cf_glga", [], [("C00008", "ADP")], side="right", t=0.5, depth=24)]),
            _edge("e_glgb", "n_lin_glg", "n_br_glg", [_enz("GlgB", "spd_1005", None, "GH13+CBM48 · ret")], label_layout="above", lx=-45),
            # Turnover
            _edge("e_malp", "n_br_glg", "n_g1p_g", [_enz("MalP (GlgP role)", "spd_1932", "RHEA:41732", "GT35 · ret", "Sole D39 GT35 α-1,4-glucan phosphorylase")], fa="top", ta="bottom", routing="orthogonal",
                  waypoints=[{"x": 715, "y": 495}, {"x": 300, "y": 495}], regime="salvage", label_layout="above", lx=90,
                  cofactors=[_cf("cf_malp", [("C00009", "Pi")], [], side="bottom", t=0.5, depth=22)]),
            _edge("e_malq", "n_cyt_md", "n_glc_out", [
                _enz("MalQ (amylomaltase)", "spd_1933", None, "GH77 · ret"),
                _enz("MalA", "spd_1937"),
            ], fa="right", ta="top", routing="orthogonal", waypoints=[{"x": 1045, "y": 415}], regime="salvage", label_layout="tandem_right", lx=96, ly=20),
            _edge("e_malq_br", "n_cyt_md", "n_br_glg", [_enz("MalP / NplT / DexB", "spd_1932/0927/0311", None, "GT35 / GH13")], fa="bottom", ta="right", routing="orthogonal",
                  waypoints=[{"x": 875, "y": 565}], regime="neutral", dashed=True, label_layout="below", lx=6, ly=8),
        ],
        "annotations": [
            _annot("a_glg_syn", "De novo Storage", 55, 355, color="#F3352F", fs=13),
            _annot("a_glg_deg", "Host Glycogen Scavenging & Turnover", 620, 355, color="#00BCF2", fs=13),
            _annot("a_glg_note", "Accessory D39 GH13: GtfA sucrose phosphorylase (spd_1673, RHEA:24048) · TreC (spd_1663) · NplT (spd_0927, GH13+CBM34) · DexB (spd_0311)", 55, 655, color="#3A3122", fw="400", fs=10.5),
        ],
    }


def main() -> None:
    cazy = build_d39_cazy()
    OUT_CAZY.write_text(json.dumps(cazy, indent=2, ensure_ascii=False))
    print(f"Wrote {OUT_CAZY} ({len(cazy['enzymes'])} entries incl. {cazy['meta']['pseudogene_count']} pseudogene)")
    print("  family_summary:", cazy["family_summary"])
    print("  unique_cazy_loci:", cazy["meta"]["unique_cazy_loci"])
    print("  fragments:", cazy["meta"]["fragment_count"])
    print("  unique families:", len(cazy["family_breakdown"]))

    glycan_pws = build_glycan_pathways()
    OUT_PATHWAYS.write_text(json.dumps(glycan_pws, indent=2, ensure_ascii=False))
    print(f"Wrote {OUT_PATHWAYS} ({len(glycan_pws['pathways'])} pathways)")
    for pw in glycan_pws["pathways"]:
        print(f"  {pw['id']:16s} | nodes={len(pw['nodes']):2d} | edges={len(pw['edges']):2d} | transporters={len(pw['transporters']):2d}")


if __name__ == "__main__":
    main()
