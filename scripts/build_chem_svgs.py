#!/usr/bin/env python3
"""Build crisp monochrome ACS-1996 pH 7.4 SVG structures for S. pneumoniae D39 Pathway Studio.

Invariants enforced on every RDKit-generated structure:
  - rdMolDraw2D.MolDraw2DSVG(-1, -1, -1, -1, True)  (noFreetype=True -> live <text>)
  - opts.useBWAtomPalette() + rdMolDraw2D.SetACS1996Mode(opts, meanBondLength)
  - opts.clearBackground = False (no opaque white background <rect>)
  - Monochrome #000000 strokes/fills, font-family="Myriad Pro, Arial, Helvetica, sans-serif"
  - Tight cropped viewBox [0, 0, w, h] with coordinates shifted inside <g class="chem-mol" data-cpd="...">
  - ZERO FreeType glyph-outline <path> elements for atom labels.

Modes:
  python scripts/build_chem_svgs.py               # Phase A + Phase B (auto-sweeps compounds_meta.json & d39_cazy.json if present)
  python scripts/build_chem_svgs.py --phase-a     # Phase A curated catalog only
  python scripts/build_chem_svgs.py --single-smiles "<SMILES>" [--id ID] [--name NAME]
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdDepictor, rdMolDescriptors
from rdkit.Chem.Draw import rdMolDraw2D
from rdkit.Geometry import Point3D

RDLogger.DisableLog("rdApp.*")
rdDepictor.SetPreferCoordGen(True)

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
RAW_COMPOUNDS_PATH = DATA_DIR / "raw" / "compounds_meta.json"
CAZY_PATH = DATA_DIR / "d39_cazy.json"
OUT_PATH = DATA_DIR / "chem_structures.json"

FONT_FAMILY = "Myriad Pro, Arial, Helvetica, sans-serif"

# =============================================================================
# SNFG metadata for glycans & nucleotide-sugars
# =============================================================================
SNFG_MAP: Dict[str, Dict[str, str]] = {
    "C00031": {"shape": "circle", "fill": "#0090BC", "stroke": "#000000", "label": "Glc"},
    "C00267": {"shape": "circle", "fill": "#0090BC", "stroke": "#000000", "label": "Glc"},
    "C00221": {"shape": "circle", "fill": "#0090BC", "stroke": "#000000", "label": "Glc"},
    "C00029": {"shape": "circle", "fill": "#0090BC", "stroke": "#000000", "label": "Glc"},
    "C00103": {"shape": "circle", "fill": "#0090BC", "stroke": "#000000", "label": "Glc"},
    "C00092": {"shape": "circle", "fill": "#0090BC", "stroke": "#000000", "label": "Glc"},
    "C00842": {"shape": "circle", "fill": "#0090BC", "stroke": "#000000", "label": "Glc"},
    "C00498": {"shape": "circle", "fill": "#0090BC", "stroke": "#000000", "label": "Glc"},
    "UND_PP_GLC": {"shape": "circle", "fill": "#0090BC", "stroke": "#000000", "label": "Glc"},
    "C00124": {"shape": "circle", "fill": "#FFD400", "stroke": "#000000", "label": "Gal"},
    "C00052": {"shape": "circle", "fill": "#FFD400", "stroke": "#000000", "label": "Gal"},
    "C00159": {"shape": "circle", "fill": "#00A651", "stroke": "#000000", "label": "Man"},
    "C00096": {"shape": "circle", "fill": "#00A651", "stroke": "#000000", "label": "Man"},
    "C00140": {"shape": "square", "fill": "#0090BC", "stroke": "#000000", "label": "GlcNAc"},
    "C00043": {"shape": "square", "fill": "#0090BC", "stroke": "#000000", "label": "GlcNAc"},
    "C00357": {"shape": "square", "fill": "#0090BC", "stroke": "#000000", "label": "GlcNAc"},
    "C04256": {"shape": "square", "fill": "#0090BC", "stroke": "#000000", "label": "GlcNAc"},
    "C00203": {"shape": "square", "fill": "#FFD400", "stroke": "#000000", "label": "GalNAc"},
    "C01050": {"shape": "hexagon_flat", "fill": "#A54399", "stroke": "#000000", "label": "MurNAc"},
    "PG_MURNAC": {"shape": "hexagon_flat", "fill": "#A54399", "stroke": "#000000", "label": "MurNAc"},
    "C00167": {"shape": "divided_diamond", "fill": "#0090BC", "stroke": "#000000", "label": "GlcA"},
    "C00191": {"shape": "divided_diamond", "fill": "#0090BC", "stroke": "#000000", "label": "GlcA"},
    "C00507": {"shape": "triangle", "fill": "#00A651", "stroke": "#000000", "label": "Rha"},
    "C03319": {"shape": "triangle", "fill": "#00A651", "stroke": "#000000", "label": "Rha"},
    "C00270": {"shape": "diamond", "fill": "#A54399", "stroke": "#000000", "label": "Neu5Ac"},
    "C00789": {"shape": "pentagon", "fill": "#EE1C25", "stroke": "#000000", "label": "Rbo5P"},
}


# =============================================================================
# Phase A curated pH 7.4 physiological ionization catalog
# Format: id -> (name, short_label, smiles_ph74, is_cofactor, compact_label_spec)
# =============================================================================
PHASE_A_CURATED: Dict[str, Tuple[str, str, str, bool, Optional[str]]] = {
    # --- Fig. S13A & S13C Amino acids & Aspartate family ---
    "C00031": ("D-glucose", "D-Glc", "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O", False, None),
    "C00267": ("alpha-D-glucose", "alpha-D-Glc", "OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@@H]1O", False, None),
    "C00221": ("beta-D-glucose", "beta-D-Glc", "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O", False, None),
    "C00049": ("L-aspartate", "L-Asp", "[NH3+][C@@H](CC(=O)[O-])C(=O)[O-]", False, None),
    "C03082": ("4-phospho-L-aspartate", "L-Asp-4P", "[NH3+][C@@H](CC(=O)OP(=O)([O-])[O-])C(=O)[O-]", False, None),
    "C00441": ("L-aspartate-4-semialdehyde", "L-ASA", "[NH3+][C@@H](CC=O)C(=O)[O-]", False, None),
    "C00263": ("L-homoserine", "L-Hse", "[NH3+][C@@H](CCO)C(=O)[O-]", False, None),
    "C01102": ("O-phospho-L-homoserine", "O-P-L-Hse", "[NH3+][C@@H](CCOP(=O)([O-])[O-])C(=O)[O-]", False, None),
    "C00188": ("L-threonine", "L-Thr", "C[C@@H](O)[C@H]([NH3+])C(=O)[O-]", False, None),
    "C00073": ("L-methionine", "L-Met", "CSCC[C@H]([NH3+])C(=O)[O-]", False, None),
    "C01077": ("O-acetyl-L-homoserine", "O-Ac-L-Hse", "CC(=O)OCC[C@H]([NH3+])C(=O)[O-]", False, None),
    "C01118": ("O-succinyl-L-homoserine", "O-Suc-L-Hse", "[O-]C(=O)CCC(=O)OCC[C@H]([NH3+])C(=O)[O-]", False, None),
    "C02291": ("L-cystathionine", "L-Cth", "[NH3+][C@@H](CCSC[C@H]([NH3+])C(=O)[O-])C(=O)[O-]", False, None),
    "C00155": ("L-homocysteine", "L-Hcy", "[NH3+][C@@H](CCS)C(=O)[O-]", False, None),
    "C00407": ("L-isoleucine", "L-Ile", "CC[C@H](C)[C@H]([NH3+])C(=O)[O-]", False, None),
    "C00109": ("2-oxobutanoate", "2-OB", "CCC(=O)C(=O)[O-]", False, None),
    "C06010": ("(S)-2-aceto-2-hydroxybutanoate", "2-AHB", "CC[C@](O)(C(C)=O)C(=O)[O-]", False, None),
    "C06006": ("(2R,3R)-2,3-dihydroxy-3-methylpentanoate", "DHMP", "CC[C@@](C)(O)[C@@H](O)C(=O)[O-]", False, None),
    "C00671": ("(S)-3-methyl-2-oxopentanoate", "3-M-2-OP", "CC[C@H](C)C(=O)C(=O)[O-]", False, None),
    "C03340": ("L-2,3-dihydrodipicolinate", "DHDP", "[O-]C(=O)C1=CC=C[C@H](C(=O)[O-])N1", False, None),
    "C20258": ("(2S,4S)-4-hydroxy-2,3,4,5-tetrahydrodipicolinate", "HTPA", "[O-]C(=O)[C@@H]1C[C@H](O)CC(C(=O)[O-])=N1", False, None),
    "C03972": ("(S)-2,3,4,5-tetrahydrodipicolinate", "THDP", "[O-]C(=O)[C@@H]1CCCC(=N1)C(=O)[O-]", False, None),
    "C04421": ("N-acetyl-L-2-amino-6-oxopimelate", "Ac-2-A6OP", "CC(=O)N[C@@H](CCCC(=O)C(=O)[O-])C(=O)[O-]", False, None),
    "C04390": ("N-succinyl-2-amino-6-oxopimelate", "Suc-2-A6OP", "[O-]C(=O)CCC(=O)N[C@@H](CCCC(=O)C(=O)[O-])C(=O)[O-]", False, None),
    "C04462": ("N-acetyl-LL-2,6-diaminopimelate", "Ac-LL-DAP", "CC(=O)N[C@@H](CCC[C@H]([NH3+])C(=O)[O-])C(=O)[O-]", False, None),
    "C00666": ("LL-2,6-diaminopimelate", "LL-DAP", "[NH3+][C@@H](CCC[C@H]([NH3+])C(=O)[O-])C(=O)[O-]", False, None),
    "C00680": ("meso-2,6-diaminopimelate", "meso-DAP", "[NH3+][C@@H](CCC[C@@H]([NH3+])C(=O)[O-])C(=O)[O-]", False, None),
    "C00047": ("L-lysine", "L-Lys", "[NH3+]CCCC[C@H]([NH3+])C(=O)[O-]", False, None),
    "C00026": ("2-oxoglutarate", "alpha-KG", "[O-]C(=O)CCC(=O)C(=O)[O-]", False, None),
    "C00025": ("L-glutamate", "L-Glu", "[NH3+][C@@H](CCC(=O)[O-])C(=O)[O-]", False, None),
    "C00064": ("L-glutamine", "L-Gln", "NC(=O)CC[C@H]([NH3+])C(=O)[O-]", False, None),
    "C00097": ("L-cysteine", "L-Cys", "[NH3+][C@@H](CS)C(=O)[O-]", True, None),
    "C00065": ("L-serine", "L-Ser", "[NH3+][C@@H](CO)C(=O)[O-]", True, None),
    "C00041": ("L-alanine", "L-Ala", "C[C@H]([NH3+])C(=O)[O-]", False, None),
    "C00133": ("D-alanine", "D-Ala", "C[C@@H]([NH3+])C(=O)[O-]", False, None),
    "C00037": ("glycine", "Gly", "[NH3+]CC(=O)[O-]", False, None),

    # --- AckA / Pyruvate / Acetate node ---
    "C00022": ("pyruvate", "Pyr", "CC(=O)C(=O)[O-]", False, None),
    "C00227": ("acetyl phosphate", "Ac-P", "CC(=O)OP(=O)([O-])[O-]", False, None),
    "C00033": ("acetate", "Ac", "CC(=O)[O-]", False, None),
    "C00186": ("(S)-lactate", "L-Lac", "C[C@H](O)C(=O)[O-]", False, None),
    "C00058": ("formate", "For", "O=C[O-]", False, None),
    "C00469": ("ethanol", "EtOH", "CCO", False, None),
    "C00084": ("acetaldehyde", "AcH", "CC=O", False, None),
    "C00036": ("oxaloacetate", "OAA", "[O-]C(=O)CC(=O)C(=O)[O-]", False, None),

    # --- CdsA / Phospholipid precursors (macromolecules handled in CUSTOM_SVGS below) ---
    "C00093": ("sn-glycerol 3-phosphate", "G3P", "OC[C@@H](O)COP(=O)([O-])[O-]", False, None),
    "C00111": ("glycerone phosphate", "DHAP", "OCC(=O)COP(=O)([O-])[O-]", False, None),
    "C00116": ("glycerol", "Gro", "OCC(O)CO", False, None),
    "C00249": ("palmitate", "C16:0", "CCCCCCCCCCCCCCCC(=O)[O-]", False, None),

    # --- Central Glycolysis / PPP / Nucleotide-sugars ---
    "C00092": ("D-glucose 6-phosphate", "G6P", "O=P([O-])([O-])OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O", False, None),
    "C00103": ("D-glucose 1-phosphate", "Glc-1P", "OC[C@H]1O[C@H](OP(=O)([O-])[O-])[C@H](O)[C@@H](O)[C@@H]1O", False, None),
    "C00085": ("D-fructose 6-phosphate", "F6P", "OCC1OC(O)(COP(=O)([O-])[O-])[C@@H](O)[C@@H]1O", False, None),
    "C00354": ("D-fructose 1,6-bisphosphate", "FBP", "O=P([O-])([O-])OC[C@H]1OC(O)(COP(=O)([O-])[O-])[C@@H](O)[C@@H]1O", False, None),
    "C05378": ("beta-D-fructose 1,6-bisphosphate", "beta-FBP", "O=P([O-])([O-])OC[C@H]1O[C@](O)(COP(=O)([O-])[O-])[C@@H](O)[C@@H]1O", False, None),
    "C00118": ("D-glyceraldehyde 3-phosphate", "GAP", "O=C[C@H](O)COP(=O)([O-])[O-]", False, None),
    "C00236": ("3-phospho-D-glyceroyl phosphate", "1,3-BPG", "O=P([O-])([O-])OC[C@H](O)C(=O)OP(=O)([O-])[O-]", False, None),
    "C00197": ("3-phospho-D-glycerate", "3PG", "O=P([O-])([O-])OC[C@H](O)C(=O)[O-]", False, None),
    "C00631": ("2-phospho-D-glycerate", "2PG", "OC[C@H](OP(=O)([O-])[O-])C(=O)[O-]", False, None),
    "C00074": ("phosphoenolpyruvate", "PEP", "C=C(OP(=O)([O-])[O-])C(=O)[O-]", False, None),
    "C00117": ("D-ribose 5-phosphate", "R5P", "O=P([O-])([O-])OC[C@H]1OC(O)[C@H](O)[C@@H]1O", False, None),
    "C00119": ("5-phospho-alpha-D-ribose 1-diphosphate", "PRPP", "O=P([O-])([O-])OC[C@H]1O[C@H](OP(=O)([O-])OP(=O)([O-])[O-])[C@H](O)[C@@H]1O", False, None),
    "C00199": ("D-ribulose 5-phosphate", "Ru5P", "O=P([O-])([O-])OC[C@@H](O)[C@@H](O)C(=O)CO", False, None),
    "C00231": ("D-xylulose 5-phosphate", "Xu5P", "O=P([O-])([O-])OC[C@@H](O)[C@H](O)C(=O)CO", False, None),
    "C01236": ("D-glucono-1,5-lactone 6-phosphate", "6PGL", "O=P([O-])([O-])OC[C@H]1OC(=O)[C@H](O)[C@@H](O)[C@@H]1O", False, None),
    "C00345": ("6-phospho-D-gluconate", "6PG", "O=P([O-])([O-])OC[C@H](O)[C@H](O)[C@@H](O)[C@H](O)C(=O)[O-]", False, None),
    "C00279": ("D-erythrose 4-phosphate", "E4P", "O=C[C@H](O)[C@H](O)COP(=O)([O-])[O-]", False, None),
    "C05382": ("D-sedoheptulose 7-phosphate", "S7P", "O=P([O-])([O-])OC[C@@H](O)[C@@H](O)[C@@H](O)[C@H](O)C(=O)CO", False, None),
    "C00124": ("D-galactose", "Gal", "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@H]1O", False, None),
    "C00159": ("D-mannose", "Man", "OC[C@H]1OC(O)[C@@H](O)[C@@H](O)[C@@H]1O", False, None),
    "C00507": ("L-rhamnose", "Rha", "C[C@@H]1OC(O)[C@H](O)[C@H](O)[C@H]1O", False, None),
    "C00140": ("N-acetyl-D-glucosamine", "GlcNAc", "CC(=O)N[C@@H]1C(O)O[C@H](CO)[C@@H](O)[C@@H]1O", False, None),
    "C00357": ("N-acetyl-D-glucosamine 6-phosphate", "GlcNAc-6P", "CC(=O)N[C@@H]1C(O)O[C@H](COP(=O)([O-])[O-])[C@@H](O)[C@@H]1O", False, None),
    "C04256": ("N-acetyl-D-glucosamine 1-phosphate", "GlcNAc-1P", "CC(=O)N[C@@H]1[C@H](OP(=O)([O-])[O-])O[C@H](CO)[C@@H](O)[C@@H]1O", False, None),
    "C00270": ("N-acetylneuraminate", "Neu5Ac", "CC(=O)N[C@@H]1[C@H](O)C[C@](O)(C(=O)[O-])O[C@H]1[C@H](O)[C@H](O)CO", False, None),
    "C00191": ("D-glucuronate", "GlcA", "O=C([O-])[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O", False, None),
    "C00588": ("phosphocholine", "PCho", "C[N+](C)(C)CCOP(=O)([O-])[O-]", False, None),
    "C00114": ("choline", "Cho", "C[N+](C)(C)CCO", False, None),

    # --- Nucleotide-sugars (also include compact_svg_g for readability in tight lanes) ---
    "C00029": ("UDP-D-glucose", "UDP-Glc", "OC[C@H]1O[C@H](OP(=O)([O-])OP(=O)([O-])OC[C@H]2O[C@@H](n3ccc(=O)[nH]c3=O)[C@H](O)[C@@H]2O)[C@H](O)[C@@H](O)[C@@H]1O", False, "UDP—Glc"),
    "C00167": ("UDP-D-glucuronate", "UDP-GlcA", "O=C([O-])[C@H]1O[C@H](OP(=O)([O-])OP(=O)([O-])OC[C@H]2O[C@@H](n3ccc(=O)[nH]c3=O)[C@H](O)[C@@H]2O)[C@H](O)[C@@H](O)[C@@H]1O", False, "UDP—GlcA"),
    "C00052": ("UDP-D-galactose", "UDP-Gal", "OC[C@H]1O[C@H](OP(=O)([O-])OP(=O)([O-])OC[C@H]2O[C@@H](n3ccc(=O)[nH]c3=O)[C@H](O)[C@@H]2O)[C@H](O)[C@@H](O)[C@H]1O", False, "UDP—Gal"),
    "C00043": ("UDP-N-acetyl-D-glucosamine", "UDP-GlcNAc", "OC[C@H]1O[C@H](OP(=O)([O-])OP(=O)([O-])OC[C@H]2O[C@@H](n3ccc(=O)[nH]c3=O)[C@H](O)[C@@H]2O)[C@H](NC(C)=O)[C@@H](O)[C@@H]1O", False, "UDP—GlcNAc"),
    "C00203": ("UDP-N-acetyl-D-galactosamine", "UDP-GalNAc", "OC[C@H]1O[C@H](OP(=O)([O-])OP(=O)([O-])OC[C@H]2O[C@@H](n3ccc(=O)[nH]c3=O)[C@H](O)[C@@H]2O)[C@H](NC(C)=O)[C@@H](O)[C@H]1O", False, "UDP—GalNAc"),
    "C01050": ("UDP-N-acetylmuramate", "UDP-MurNAc", "OC[C@H]1O[C@H](OP(=O)([O-])OP(=O)([O-])OC[C@H]2O[C@@H](n3ccc(=O)[nH]c3=O)[C@H](O)[C@@H]2O)[C@H](NC(C)=O)[C@@H](O[C@H](C)C(=O)[O-])[C@@H]1O", False, "UDP—MurNAc"),
    "C00842": ("dTDP-D-glucose", "dTDP-Glc", "OC[C@H]1O[C@H](OP(=O)([O-])OP(=O)([O-])OC[C@H]2O[C@@H](n3cc(C)c(=O)[nH]c3=O)C[C@@H]2O)[C@H](O)[C@@H](O)[C@@H]1O", False, "dTDP—Glc"),
    "C03319": ("dTDP-L-rhamnose", "dTDP-Rha", "C[C@@H]1O[C@@H](OP(=O)([O-])OP(=O)([O-])OC[C@H]2O[C@@H](n3cc(C)c(=O)[nH]c3=O)C[C@@H]2O)[C@H](O)[C@H](O)[C@H]1O", False, "dTDP—Rha"),
    "C00096": ("GDP-D-mannose", "GDP-Man", "Nc1nc2c(ncn2[C@@H]2O[C@H](COP(=O)([O-])OP(=O)([O-])O[C@H]3O[C@H](CO)[C@@H](O)[C@H](O)[C@@H]3O)[C@@H](O)[C@H]2O)c(=O)[nH]1", False, "GDP—Man"),
    "C00307": ("CDP-choline", "CDP-Cho", "C[N+](C)(C)CCOP(=O)([O-])OP(=O)([O-])OC[C@H]1O[C@@H](n2ccc(N)nc2=O)[C@H](O)[C@@H]1O", False, "CDP—Cho"),
    "C00789": ("CDP-ribitol", "CDP-Rbo", "Nc1ccn([C@@H]2O[C@H](COP(=O)([O-])OP(=O)([O-])OC[C@H](O)[C@H](O)[C@H](O)CO)[C@@H](O)[C@H]2O)c(=O)n1", False, "CDP—Ribitol"),
    "C00498": ("ADP-D-glucose", "ADP-Glc", "OC[C@H]1O[C@H](OP(=O)([O-])OP(=O)([O-])OC[C@H]2O[C@@H](n3cnc4c(N)ncnc43)[C@H](O)[C@@H]2O)[C@H](O)[C@@H](O)[C@@H]1O", False, "ADP—Glc"),
    "C00089": ("sucrose", "Suc", "OC[C@H]1O[C@H](O[C@]2(CO)O[C@H](CO)[C@@H](O)[C@@H]2O)[C@H](O)[C@@H](O)[C@@H]1O", False, None),
    "C00352": ("D-glucosamine 6-phosphate", "GlcN-6P", "O=P([O-])([O-])OC[C@H]1OC(O)[C@H]([NH3+])[C@@H](O)[C@@H]1O", False, None),

    # --- Universal cofactors (bulky ones carry compact schematic spec) ---
    "C00002": ("ATP", "ATP", "Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)([O-])OP(=O)([O-])OP(=O)([O-])[O-])[C@@H](O)[C@H]1O", True, "A—P—P—P"),
    "C00008": ("ADP", "ADP", "Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)([O-])OP(=O)([O-])[O-])[C@@H](O)[C@H]1O", True, "A—P—P"),
    "C00020": ("AMP", "AMP", "Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)([O-])[O-])[C@@H](O)[C@H]1O", True, "A—P"),
    "C00063": ("CTP", "CTP", "Nc1ccn([C@@H]2O[C@H](COP(=O)([O-])OP(=O)([O-])OP(=O)([O-])[O-])[C@@H](O)[C@H]2O)c(=O)n1", True, "C—P—P—P"),
    "C00112": ("CDP", "CDP", "Nc1ccn([C@@H]2O[C@H](COP(=O)([O-])OP(=O)([O-])[O-])[C@@H](O)[C@H]2O)c(=O)n1", True, "C—P—P"),
    "C00055": ("CMP", "CMP", "Nc1ccn([C@@H]2O[C@H](COP(=O)([O-])[O-])[C@@H](O)[C@H]2O)c(=O)n1", True, "C—P"),
    "C00075": ("UTP", "UTP", "O=c1ccn([C@@H]2O[C@H](COP(=O)([O-])OP(=O)([O-])OP(=O)([O-])[O-])[C@@H](O)[C@H]2O)c(=O)[nH]1", True, "U—P—P—P"),
    "C00015": ("UDP", "UDP", "O=c1ccn([C@@H]2O[C@H](COP(=O)([O-])OP(=O)([O-])[O-])[C@@H](O)[C@H]2O)c(=O)[nH]1", True, "U—P—P"),
    "C00105": ("UMP", "UMP", "O=c1ccn([C@@H]2O[C@H](COP(=O)([O-])[O-])[C@@H](O)[C@H]2O)c(=O)[nH]1", True, "U—P"),
    "C00044": ("GTP", "GTP", "Nc1nc2c(ncn2[C@@H]2O[C@H](COP(=O)([O-])OP(=O)([O-])OP(=O)([O-])[O-])[C@@H](O)[C@H]2O)c(=O)[nH]1", True, "G—P—P—P"),
    "C00035": ("GDP", "GDP", "Nc1nc2c(ncn2[C@@H]2O[C@H](COP(=O)([O-])OP(=O)([O-])[O-])[C@@H](O)[C@H]2O)c(=O)[nH]1", True, "G—P—P"),
    "C00144": ("GMP", "GMP", "Nc1nc2c(ncn2[C@@H]2O[C@H](COP(=O)([O-])[O-])[C@@H](O)[C@H]2O)c(=O)[nH]1", True, "G—P"),
    "C00459": ("dTTP", "dTTP", "Cc1cn([C@H]2C[C@H](O)[C@@H](COP(=O)([O-])OP(=O)([O-])OP(=O)([O-])[O-])O2)c(=O)[nH]c1=O", True, "dT—P—P—P"),
    "C00363": ("dTDP", "dTDP", "Cc1cn([C@H]2C[C@H](O)[C@@H](COP(=O)([O-])OP(=O)([O-])[O-])O2)c(=O)[nH]c1=O", True, "dT—P—P"),
    "C00003": ("NAD+", "NAD+", "NC(=O)c1ccc[n+]([C@@H]2O[C@H](COP(=O)([O-])OP(=O)([O-])OC[C@H]3O[C@@H](n4cnc5c(N)ncnc54)[C@H](O)[C@@H]3O)[C@@H](O)[C@H]2O)c1", True, "A—PP—Nic+"),
    "C00004": ("NADH", "NADH", "NC(=O)C1=CN([C@@H]2O[C@H](COP(=O)([O-])OP(=O)([O-])OC[C@H]3O[C@@H](n4cnc5c(N)ncnc54)[C@H](O)[C@@H]3O)[C@@H](O)[C@H]2O)C=CC1", True, "A—PP—NicH"),
    "C00006": ("NADP+", "NADP+", "NC(=O)c1ccc[n+]([C@@H]2O[C@H](COP(=O)([O-])OP(=O)([O-])OC[C@H]3O[C@@H](n4cnc5c(N)ncnc54)[C@H](OP(=O)([O-])[O-])[C@@H]3O)[C@@H](O)[C@H]2O)c1", True, "A(P)—PP—Nic+"),
    "C00005": ("NADPH", "NADPH", "NC(=O)C1=CN([C@@H]2O[C@H](COP(=O)([O-])OP(=O)([O-])OC[C@H]3O[C@@H](n4cnc5c(N)ncnc54)[C@H](OP(=O)([O-])[O-])[C@@H]3O)[C@@H](O)[C@H]2O)C=CC1", True, "A(P)—PP—NicH"),
    "C00016": ("FAD", "FAD", "Cc1cc2nc3c(=O)[nH]c(=O)nc-3n(C[C@H](O)[C@H](O)[C@H](O)COP(=O)([O-])OP(=O)([O-])OC[C@H]3O[C@@H](n4cnc5c(N)ncnc54)[C@H](O)[C@@H]3O)c2cc1C", True, "A—PP—Flavin"),
    "C01352": ("FADH2", "FADH2", "Cc1cc2c(cc1C)N(C[C@H](O)[C@H](O)[C@H](O)COP(=O)([O-])OP(=O)([O-])OC[C@H]1O[C@@H](n3cnc4c(N)ncnc43)[C@H](O)[C@@H]1O)C1=C(N2)C(=O)NC(=O)N1", True, "A—PP—FlavinH2"),
    "C00024": ("acetyl-CoA", "Ac-CoA", "CC(=O)SCCNC(=O)CCNC(=O)[C@H](O)C(C)(C)COP(=O)([O-])OP(=O)([O-])OC[C@H]1O[C@@H](n2cnc3c(N)ncnc32)[C@H](O)[C@@H]1OP(=O)([O-])[O-]", True, "CoA—S—COCH3"),
    "C00091": ("succinyl-CoA", "Suc-CoA", "[O-]C(=O)CCC(=O)SCCNC(=O)CCNC(=O)[C@H](O)C(C)(C)COP(=O)([O-])OP(=O)([O-])OC[C@H]1O[C@@H](n2cnc3c(N)ncnc32)[C@H](O)[C@@H]1OP(=O)([O-])[O-]", True, "CoA—S—Suc"),
    "C00083": ("malonyl-CoA", "Mal-CoA", "[O-]C(=O)CC(=O)SCCNC(=O)CCNC(=O)[C@H](O)C(C)(C)COP(=O)([O-])OP(=O)([O-])OC[C@H]1O[C@@H](n2cnc3c(N)ncnc32)[C@H](O)[C@@H]1OP(=O)([O-])[O-]", True, "CoA—S—Mal"),
    "C00010": ("CoA", "CoA-SH", "CC(C)(COP(=O)([O-])OP(=O)([O-])OC[C@H]1O[C@@H](n2cnc3c(N)ncnc32)[C@H](O)[C@@H]1OP(=O)([O-])[O-])[C@@H](O)C(=O)NCCC(=O)NCCS", True, "CoA—SH"),
    "C00019": ("S-adenosyl-L-methionine", "SAM", "C[S+](CC[C@H]([NH3+])C(=O)[O-])C[C@H]1O[C@@H](n2cnc3c(N)ncnc32)[C@H](O)[C@@H]1O", True, "Ado—S+(Me)—Met"),
    "C00021": ("S-adenosyl-L-homocysteine", "SAH", "Nc1ncnc2c1ncn2[C@@H]1O[C@H](CSCC[C@H]([NH3+])C(=O)[O-])[C@@H](O)[C@H]1O", True, "Ado—S—Hcy"),
    "C00101": ("tetrahydrofolate", "THF", "Nc1nc(=O)c2c([nH]1)NCC(CNc1ccc(C(=O)N[C@@H](CCC(=O)[O-])C(=O)[O-])cc1)N2", True, "Pterin—PABA—Glu"),
    "C00415": ("dihydrofolate", "DHF", "Nc1nc(=O)c2c([nH]1)NCC(=CNc1ccc(C(=O)N[C@@H](CCC(=O)[O-])C(=O)[O-])cc1)N2", True, "DHF—Glu"),
    "C00143": ("5,10-methylenetetrahydrofolate", "5,10-CH2-THF", "Nc1nc(=O)c2c([nH]1)N1CN(c3ccc(C(=O)N[C@@H](CCC(=O)[O-])C(=O)[O-])cc3)CC1CN2", True, "CH2—THF"),
    "C00440": ("5-methyltetrahydrofolate", "5-CH3-THF", "CN1C(CNc2ccc(C(=O)N[C@@H](CCC(=O)[O-])C(=O)[O-])cc2)CNc2nc(N)[nH]c(=O)c21", True, "CH3—THF"),
    "C00018": ("pyridoxal 5'-phosphate", "PLP", "Cc1ncc(COP(=O)([O-])[O-])c(C=O)c1[O-]", True, "PLP—CHO"),
    "C00009": ("orthophosphate", "Pi", "O=P(O)([O-])[O-]", True, None),
    "C00013": ("diphosphate", "PPi", "O=P([O-])([O-])OP(=O)(O)[O-]", True, None),
    "C00011": ("CO2", "CO2", "O=C=O", True, None),
    "C00288": ("HCO3-", "HCO3-", "O=C(O)[O-]", True, None),
    "C00001": ("H2O", "H2O", "O", True, None),
    "C00014": ("NH4+", "NH4+", "[NH4+]", True, None),
    "C00007": ("O2", "O2", "O=O", True, None),
    "C00080": ("H+", "H+", "[H+]", True, None),
    "C00027": ("H2O2", "H2O2", "OO", True, None),
}


# =============================================================================
# Simple pH 7.4 physiological ionization heuristic for Phase B molecules
# =============================================================================
_IONIZATION_SMARTS = [
    # Carboxylic acid -> carboxylate (skip already-ionized or ester/amide carbonyls)
    (Chem.MolFromSmarts("[CX3](=O)[OX2H1]"), lambda m, a: _set_deprot(m, a[2])),
    # Phosphate OH -> O-
    (Chem.MolFromSmarts("[PX4](=O)[OX2H1]"), lambda m, a: _set_deprot(m, a[2])),
    # Sulfate / sulfonate OH -> O-
    (Chem.MolFromSmarts("[SX4](=O)(=O)[OX2H1]"), lambda m, a: _set_deprot(m, a[3])),
    # Primary / secondary aliphatic amine (not amide, aniline, amidine, imine, pyrrole) -> protonated
    (
        Chem.MolFromSmarts("[NX3;H2,H1;!$(NC=O);!$(NC=S);!$(NC=N);!$(Nc);!$(N#*);!$(N~O);!$(NS=O);!$(NP=O);!$(N[F,Cl,Br,I])]"),
        lambda m, a: _set_prot(m, a[0]),
    ),
]


def _set_deprot(rw: Chem.RWMol, idx: int) -> None:
    atom = rw.GetAtomWithIdx(idx)
    if atom.GetFormalCharge() == 0 and atom.GetTotalNumHs() >= 1:
        atom.SetFormalCharge(-1)
        atom.SetNumExplicitHs(max(0, atom.GetTotalNumHs() - 1))
        atom.SetNoImplicit(True)


def _set_prot(rw: Chem.RWMol, idx: int) -> None:
    atom = rw.GetAtomWithIdx(idx)
    if atom.GetFormalCharge() == 0 and atom.GetDegree() <= 3:
        atom.SetFormalCharge(1)
        atom.SetNumExplicitHs(atom.GetTotalNumHs() + 1)
        atom.SetNoImplicit(True)


def ionize_ph74(mol: Chem.Mol) -> Chem.Mol:
    """Apply conservative pH 7.4 microstate rules (carboxylates, phosphates, aliphatic amines)."""
    try:
        rw = Chem.RWMol(mol)
        for pat, fn in _IONIZATION_SMARTS:
            if pat is None:
                continue
            for match in rw.GetSubstructMatches(pat):
                fn(rw, match)
        out = rw.GetMol()
        Chem.SanitizeMol(out)
        return out
    except Exception:
        return mol


def format_formula_charge(mol: Chem.Mol) -> Tuple[str, int]:
    formula = rdMolDescriptors.CalcMolFormula(mol)
    charge = Chem.GetFormalCharge(mol)
    return formula, charge


# =============================================================================
# 2D orientation normalization (preserves chirality via pure SO(2) rotation!)
# =============================================================================
def orient_horizontal(mol: Chem.Mol) -> None:
    """Rotate 2D coords in XY plane (det=+1, preserves stereochemistry) so major axis is horizontal."""
    conf = mol.GetConformer()
    n = mol.GetNumAtoms()
    if n < 3:
        return
    xs = [conf.GetAtomPosition(i).x for i in range(n)]
    ys = [conf.GetAtomPosition(i).y for i in range(n)]
    cx = sum(xs) / n
    cy = sum(ys) / n
    sxx = sum((x - cx) ** 2 for x in xs)
    syy = sum((y - cy) ** 2 for y in ys)
    sxy = sum((x - cx) * (y - cy) for x, y in zip(xs, ys))
    if sxx + syy < 1e-6:
        return
    theta = 0.5 * math.atan2(2.0 * sxy, sxx - syy)
    # Snap gently to multiples of pi/6 (30 deg) only if already close, otherwise exact PCA angle
    # so long zigzag chains lie cleanly horizontal like Fig. S13A.
    cos_t = math.cos(-theta)
    sin_t = math.sin(-theta)
    for i in range(n):
        p = conf.GetAtomPosition(i)
        dx, dy = p.x - cx, p.y - cy
        conf.SetAtomPosition(i, Point3D(dx * cos_t - dy * sin_t, dx * sin_t + dy * cos_t, 0.0))


# =============================================================================
# SVG post-processing: tight crop, live <text>, zero background rect, zero outlines
# =============================================================================
_NUM_RE = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")
_PATH_TOKEN_RE = re.compile(r"[MmLlHhVvCcSsQqTtZz]|[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")


def _shift_and_measure_path(d: str, tx: float = 0.0, ty: float = 0.0) -> Tuple[str, Optional[Tuple[float, float, float, float]]]:
    """Shift absolute/relative SVG path coordinates by (tx, ty) and return (new_d, bbox)."""
    tokens = _PATH_TOKEN_RE.findall(d)
    if not tokens:
        return d, None
    out: List[str] = []
    cmd = ""
    i = 0
    cx = cy = sx = sy = 0.0
    xs: List[float] = []
    ys: List[float] = []

    def rec(x: float, y: float) -> None:
        xs.append(x)
        ys.append(y)

    while i < len(tokens):
        tok = tokens[i]
        if tok.isalpha():
            cmd = tok
            out.append(cmd)
            i += 1
            if cmd in ("Z", "z"):
                cx, cy = sx, sy
            continue

        if cmd in ("M", "L", "T"):
            x, y = float(tokens[i]), float(tokens[i + 1])
            i += 2
            cx, cy = x, y
            if cmd == "M":
                sx, sy = x, y
                cmd = "L"
            rec(x + tx, y + ty)
            out.append(f"{x + tx:.2f},{y + ty:.2f}")
        elif cmd in ("m", "l", "t"):
            dx, dy = float(tokens[i]), float(tokens[i + 1])
            i += 2
            if cmd == "m":
                # First m is relative to (0,0) if at start, else current point
                nx, ny = cx + dx, cy + dy
                sx, sy = nx, ny
                cx, cy = nx, ny
                rec(nx + tx, ny + ty)
                out.append(f"{dx:.2f},{dy:.2f}")
                cmd = "l"
            else:
                cx += dx
                cy += dy
                rec(cx + tx, cy + ty)
                out.append(f"{dx:.2f},{dy:.2f}")
        elif cmd == "H":
            x = float(tokens[i])
            i += 1
            cx = x
            rec(x + tx, cy + ty)
            out.append(f"{x + tx:.2f}")
        elif cmd == "h":
            dx = float(tokens[i])
            i += 1
            cx += dx
            rec(cx + tx, cy + ty)
            out.append(f"{dx:.2f}")
        elif cmd == "V":
            y = float(tokens[i])
            i += 1
            cy = y
            rec(cx + tx, y + ty)
            out.append(f"{y + ty:.2f}")
        elif cmd == "v":
            dy = float(tokens[i])
            i += 1
            cy += dy
            rec(cx + tx, cy + ty)
            out.append(f"{dy:.2f}")
        elif cmd == "C":
            vals = [float(tokens[i + k]) for k in range(6)]
            i += 6
            for k in range(0, 6, 2):
                rec(vals[k] + tx, vals[k + 1] + ty)
            cx, cy = vals[4], vals[5]
            out.append(" ".join(f"{vals[k] + (tx if k % 2 == 0 else ty):.2f}" for k in range(6)))
        elif cmd in ("S", "Q"):
            vals = [float(tokens[i + k]) for k in range(4)]
            i += 4
            for k in range(0, 4, 2):
                rec(vals[k] + tx, vals[k + 1] + ty)
            cx, cy = vals[2], vals[3]
            out.append(" ".join(f"{vals[k] + (tx if k % 2 == 0 else ty):.2f}" for k in range(4)))
        else:
            # Fallback copy
            out.append(tok)
            i += 1

    bbox = (min(xs), min(ys), max(xs), max(ys)) if xs else None
    return " ".join(out), bbox


def _parse_style(style: str) -> Dict[str, str]:
    res: Dict[str, str] = {}
    for part in style.split(";"):
        if ":" in part:
            k, v = part.split(":", 1)
            res[k.strip()] = v.strip()
    return res


def _format_style(d: Dict[str, str]) -> str:
    return ";".join(f"{k}:{v}" for k, v in d.items())


def _is_white_rect(elem: ET.Element) -> bool:
    style = elem.attrib.get("style", "")
    fill = elem.attrib.get("fill", "")
    combined = (style + ";" + fill).lower().replace(" ", "")
    return any(
        tok in combined
        for tok in ("fill:#ffffff", "fill:#fff", "fill:white", "fill:rgb(255,255,255)")
    )


def _local_tag(tag: str) -> str:
    return tag.split("}", 1)[-1] if "}" in tag else tag


def _estimate_text_bbox(x: float, y: float, text: str, font_size: float, anchor: str) -> Tuple[float, float, float, float]:
    width = max(font_size * 0.52 * len(text), font_size * 0.45)
    if anchor == "middle":
        x0, x1 = x - width / 2.0, x + width / 2.0
    elif anchor == "end":
        x0, x1 = x - width, x
    else:
        x0, x1 = x, x + width
    y0 = y - font_size * 0.86
    y1 = y + font_size * 0.24
    return (x0, y0, x1, y1)


def _xml_escape(s: str) -> str:
    return (
        s.replace("&", "&amp;")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
        .replace('"', "&quot;")
    )


def render_mol_to_svg_g(
    mol: Chem.Mol,
    cpd_id: str,
    bond_line_width: float = 0.65,
    font_size_override: Optional[int] = None,
    orient: bool = True,
    pad: float = 3.0,
) -> Tuple[str, float, float, int]:
    """Render an RDKit Mol to a tight-cropped monochrome ACS-1996 live-<text> <g> fragment.

    Returns (svg_g, width, height, text_count).
    """
    if mol.GetNumConformers() == 0:
        rdDepictor.Compute2DCoords(mol)
    if orient and mol.GetNumAtoms() >= 3:
        orient_horizontal(mol)

    mbl = max(0.5, float(rdMolDraw2D.MeanBondLength(mol)))
    # CRITICAL: 5th positional argument MUST be True (noFreetype=True -> live <text>!)
    drawer = rdMolDraw2D.MolDraw2DSVG(-1, -1, -1, -1, True)
    opts = drawer.drawOptions()
    rdMolDraw2D.SetACS1996Mode(opts, mbl)
    opts.useBWAtomPalette()
    opts.clearBackground = False
    opts.bondLineWidth = bond_line_width
    opts.padding = 0.08
    if font_size_override is not None:
        opts.fixedFontSize = font_size_override

    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    raw_svg = drawer.GetDrawingText()

    # Handle ultra-small molecules (H+, H2O, O2, NH4+, CO2) that may have weird flexiCanvas bounds
    root = ET.fromstring(raw_svg)
    shapes: List[Tuple[str, Dict[str, Any]]] = []
    min_x = min_y = float("inf")
    max_x = max_y = float("-inf")
    outline_violations = 0

    for child in list(root):
        tag = _local_tag(child.tag)
        if tag == "rect":
            if _is_white_rect(child):
                continue
            continue
        if tag == "path":
            cls = child.attrib.get("class", "")
            # RDKit FreeType glyph outlines have class='atom-N' WITHOUT 'bond-'
            if re.search(r"\batom-\d+\b", cls) and not re.search(r"\bbond-\d+\b", cls):
                outline_violations += 1
            d = child.attrib.get("d", "")
            if not d:
                continue
            _, bbox = _shift_and_measure_path(d, 0.0, 0.0)
            if bbox is None:
                continue
            min_x = min(min_x, bbox[0])
            min_y = min(min_y, bbox[1])
            max_x = max(max_x, bbox[2])
            max_y = max(max_y, bbox[3])
            st = _parse_style(child.attrib.get("style", ""))
            # Force crisp monochrome #000000
            if st.get("stroke", "none") != "none":
                st["stroke"] = "#000000"
            if st.get("fill", "none") != "none":
                st["fill"] = "#000000"
            shapes.append(("path", {"class": cls, "d": d, "style": st}))
        elif tag == "text":
            txt = "".join(child.itertext())
            if not txt:
                continue
            x = float(child.attrib.get("x", "0"))
            y = float(child.attrib.get("y", "0"))
            cls = child.attrib.get("class", "")
            st = _parse_style(child.attrib.get("style", ""))
            fs_str = st.get("font-size", "10px").replace("px", "").replace("pt", "")
            try:
                fs = float(fs_str)
            except ValueError:
                fs = 10.0
            anchor = st.get("text-anchor", child.attrib.get("text-anchor", "start"))
            bbox = _estimate_text_bbox(x, y, txt, fs, anchor)
            min_x = min(min_x, bbox[0])
            min_y = min(min_y, bbox[1])
            max_x = max(max_x, bbox[2])
            max_y = max(max_y, bbox[3])
            st["font-family"] = FONT_FAMILY
            st["fill"] = "#000000"
            st["stroke"] = "none"
            shapes.append(("text", {"class": cls, "x": x, "y": y, "fs": fs, "anchor": anchor, "style": st, "text": txt}))
        elif tag in ("ellipse", "circle"):
            cx = float(child.attrib.get("cx", "0"))
            cy = float(child.attrib.get("cy", "0"))
            rx = float(child.attrib.get("rx", child.attrib.get("r", "1")))
            ry = float(child.attrib.get("ry", child.attrib.get("r", "1")))
            min_x = min(min_x, cx - rx)
            min_y = min(min_y, cy - ry)
            max_x = max(max_x, cx + rx)
            max_y = max(max_y, cy + ry)
            st = _parse_style(child.attrib.get("style", ""))
            st["stroke"] = "#000000"
            shapes.append(("ellipse", {"cx": cx, "cy": cy, "rx": rx, "ry": ry, "style": st}))

    if outline_violations > 0:
        raise RuntimeError(f"{cpd_id}: detected {outline_violations} FreeType glyph-outline <path> elements!")

    if not shapes or not math.isfinite(min_x):
        # Fallback pure text label (should not happen for valid molecules)
        return make_formula_text_svg(cpd_id, cpd_id)

    tx = pad - min_x
    ty = pad - min_y
    width = round((max_x - min_x) + 2.0 * pad, 1)
    height = round((max_y - min_y) + 2.0 * pad, 1)

    lines = [f'<g class="chem-mol" data-cpd="{_xml_escape(cpd_id)}">']
    text_count = 0
    for kind, info in shapes:
        if kind == "path":
            new_d, _ = _shift_and_measure_path(info["d"], tx, ty)
            cls_attr = f' class="{_xml_escape(info["class"])}"' if info["class"] else ""
            # Keep compact stroke attributes readable by Adobe Illustrator
            st = info["style"]
            fill = st.get("fill", "none")
            stroke = st.get("stroke", "none")
            sw = st.get("stroke-width", "0.65px").replace("px", "")
            cap = st.get("stroke-linecap", "round")
            join = st.get("stroke-linejoin", "round")
            if stroke != "none":
                lines.append(
                    f'<path{cls_attr} d="{new_d}" fill="{fill}" stroke="{stroke}" '
                    f'stroke-width="{sw}" stroke-linecap="{cap}" stroke-linejoin="{join}"/>'
                )
            else:
                lines.append(f'<path{cls_attr} d="{new_d}" fill="{fill}" stroke="none"/>')
        elif kind == "text":
            text_count += 1
            cls_attr = f' class="{_xml_escape(info["class"])}"' if info["class"] else ""
            nx = info["x"] + tx
            ny = info["y"] + ty
            fs = info["fs"]
            anchor = info["anchor"]
            lines.append(
                f'<text{cls_attr} x="{nx:.2f}" y="{ny:.2f}" font-family="{FONT_FAMILY}" '
                f'font-size="{fs:g}" fill="#000000" text-anchor="{anchor}">{_xml_escape(info["text"])}</text>'
            )
        elif kind == "ellipse":
            st = info["style"]
            fill = st.get("fill", "none")
            stroke = st.get("stroke", "#000000")
            sw = st.get("stroke-width", "0.65px").replace("px", "")
            lines.append(
                f'<ellipse cx="{info["cx"] + tx:.2f}" cy="{info["cy"] + ty:.2f}" '
                f'rx="{info["rx"]:.2f}" ry="{info["ry"]:.2f}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>'
            )
    lines.append("</g>")
    return "\n".join(lines), width, height, text_count


def make_formula_text_svg(cpd_id: str, label: str, font_size: float = 9.5) -> Tuple[str, float, float, int]:
    """Emit a crisp live-<text> vector badge for tiny inorganic ions/gases (e.g. H+, H2O, O2, NH4+, CO2)."""
    # Convert trailing +/- and digits into crisp Unicode or tspan sub/superscripts
    pieces = _tokenize_formula_label(label)
    est_w = 6.0
    tspans: List[str] = []
    for txt, kind in pieces:
        if kind == "sub":
            tspans.append(f'<tspan font-size="{font_size * 0.72:.1f}" dy="2.2">{_xml_escape(txt)}</tspan><tspan dy="-2.2"></tspan>')
            est_w += font_size * 0.39 * len(txt)
        elif kind == "sup":
            tspans.append(f'<tspan font-size="{font_size * 0.72:.1f}" dy="-3.2">{_xml_escape(txt)}</tspan><tspan dy="3.2"></tspan>')
            est_w += font_size * 0.39 * len(txt)
        else:
            tspans.append(_xml_escape(txt))
            est_w += font_size * 0.58 * len(txt)
    w = round(max(16.0, est_w + 4.0), 1)
    h = round(font_size + 7.0, 1)
    svg_g = (
        f'<g class="chem-mol" data-cpd="{_xml_escape(cpd_id)}">\n'
        f'<text x="{w / 2:.1f}" y="{font_size + 2.0:.1f}" font-family="{FONT_FAMILY}" '
        f'font-size="{font_size:g}" fill="#000000" text-anchor="middle">{"".join(tspans)}</text>\n'
        f'</g>'
    )
    return svg_g, w, h, 1


def _tokenize_formula_label(label: str) -> List[Tuple[str, str]]:
    """Split a formula/compact label like 'NH4+' or 'CoA—S—COCH3' into normal/sub/sup runs."""
    out: List[Tuple[str, str]] = []
    i = 0
    while i < len(label):
        ch = label[i]
        if ch in "+-" and (i == len(label) - 1 or label[i + 1] in "— "):
            out.append((ch, "sup"))
            i += 1
        elif ch.isdigit():
            j = i
            while j < len(label) and label[j].isdigit():
                j += 1
            if j < len(label) and label[j] in "+-" and (j == len(label) - 1 or label[j + 1] in "— "):
                out.append((label[i : j + 1], "sup"))
                i = j + 1
            else:
                out.append((label[i:j], "sub"))
                i = j
        else:
            j = i
            while j < len(label) and not label[j].isdigit() and not (label[j] in "+-" and (j == len(label) - 1 or label[j + 1] in "— ")):
                j += 1
            out.append((label[i:j], "normal"))
            i = j
    return out


# =============================================================================
# Custom pure-SVG ACS-1996 compact schematics & macromolecular R-groups
# =============================================================================
def build_compact_cofactor_svg(cpd_id: str, spec: str) -> Tuple[str, float, float]:
    """Build a crisp compact monochrome schematic SVG (e.g., A—P—P—P, CoA—S—COCH3) with live <text>."""
    parts = spec.split("—")
    font_size = 8.5
    gap = 12.0  # bond line length
    cur_x = 3.0
    elems: List[str] = []
    mid_y = 9.0

    for idx, part in enumerate(parts):
        # Measure part
        pieces = _tokenize_formula_label(part)
        pw = 0.0
        tspans: List[str] = []
        for txt, kind in pieces:
            if kind == "sub":
                tspans.append(f'<tspan font-size="{font_size * 0.72:.1f}" dy="2.0">{_xml_escape(txt)}</tspan><tspan dy="-2.0"></tspan>')
                pw += font_size * 0.40 * len(txt)
            elif kind == "sup":
                tspans.append(f'<tspan font-size="{font_size * 0.72:.1f}" dy="-2.8">{_xml_escape(txt)}</tspan><tspan dy="2.8"></tspan>')
                pw += font_size * 0.40 * len(txt)
            else:
                tspans.append(_xml_escape(txt))
                pw += font_size * 0.56 * len(txt)
        # Render subtle pill/box only around phosphate P letters? Actually Fig. S13A style is pure clean text+bonds
        elems.append(
            f'<text x="{cur_x + pw / 2:.1f}" y="{mid_y + 3.0:.1f}" font-family="{FONT_FAMILY}" '
            f'font-size="{font_size:g}" fill="#000000" text-anchor="middle">{"".join(tspans)}</text>'
        )
        cur_x += pw
        if idx < len(parts) - 1:
            x0 = cur_x + 2.0
            x1 = x0 + gap - 4.0
            elems.append(
                f'<line x1="{x0:.1f}" y1="{mid_y:.1f}" x2="{x1:.1f}" y2="{mid_y:.1f}" '
                f'stroke="#000000" stroke-width="0.7" stroke-linecap="round"/>'
            )
            cur_x += gap

    w = round(cur_x + 3.0, 1)
    h = 18.0
    svg_g = f'<g class="chem-mol chem-compact" data-cpd="{_xml_escape(cpd_id)}">\n' + "\n".join(elems) + "\n</g>"
    return svg_g, w, h


def build_custom_macromolecules() -> Dict[str, Dict[str, Any]]:
    """Pure-SVG ACS-1996 monochrome vector <g> drawings with live <text> for polymers, lipids & R-groups."""
    items: Dict[str, Dict[str, Any]] = {}

    # 1. POLY_OLIGOPEPTIDE — exact match to Fig. S13A bracketed repeat [ -NH-CH(R)-CO-NH-CH(R)-CO- ]
    poly_svg = f"""<g class="chem-mol" data-cpd="POLY_OLIGOPEPTIDE">
<path d="M 10,7 L 5,7 L 5,45 L 10,45" fill="none" stroke="#000000" stroke-width="0.7"/>
<path d="M 86,7 L 91,7 L 91,45 L 86,45" fill="none" stroke="#000000" stroke-width="0.7"/>
<path d="M 2,29 L 13,22 L 26,30 L 39,22 L 52,30 L 65,22 L 78,30 L 94,21" fill="none" stroke="#000000" stroke-width="0.7" stroke-linejoin="round" stroke-linecap="round"/>
<line x1="11.6" y1="22.8" x2="11.6" y2="12" stroke="#000000" stroke-width="0.65"/>
<line x1="14.4" y1="22.8" x2="14.4" y2="12" stroke="#000000" stroke-width="0.65"/>
<line x1="26" y1="30" x2="26" y2="39" stroke="#000000" stroke-width="0.65"/>
<line x1="39" y1="22" x2="39" y2="13" stroke="#000000" stroke-width="0.65"/>
<line x1="50.6" y1="29.2" x2="50.6" y2="39.5" stroke="#000000" stroke-width="0.65"/>
<line x1="53.4" y1="29.2" x2="53.4" y2="39.5" stroke="#000000" stroke-width="0.65"/>
<line x1="65" y1="22" x2="65" y2="13" stroke="#000000" stroke-width="0.65"/>
<line x1="78" y1="30" x2="78" y2="39" stroke="#000000" stroke-width="0.65"/>
<text x="13" y="10.2" font-family="{FONT_FAMILY}" font-size="8" fill="#000000" text-anchor="middle">O</text>
<text x="26" y="46.5" font-family="{FONT_FAMILY}" font-size="8" fill="#000000" text-anchor="middle">NH</text>
<text x="39" y="11" font-family="{FONT_FAMILY}" font-size="8" fill="#000000" text-anchor="middle">R</text>
<text x="52" y="47" font-family="{FONT_FAMILY}" font-size="8" fill="#000000" text-anchor="middle">O</text>
<text x="65" y="11" font-family="{FONT_FAMILY}" font-size="8" fill="#000000" text-anchor="middle">NH</text>
<text x="78" y="46.5" font-family="{FONT_FAMILY}" font-size="8" fill="#000000" text-anchor="middle">R</text>
<text x="94" y="47" font-family="{FONT_FAMILY}" font-size="6.5" fill="#000000" text-anchor="start">n</text>
</g>"""
    items["POLY_OLIGOPEPTIDE"] = {
        "id": "POLY_OLIGOPEPTIDE",
        "name": "Oligopeptides",
        "short_label": "Oligopeptides",
        "formula": "[NH-CH(R)-CO]n",
        "charge_ph74": 0,
        "smiles_ph74": None,
        "svg_g": poly_svg,
        "viewBox": [0, 0, 100, 52],
        "width": 100,
        "height": 52,
        "is_cofactor": False,
        "compact_svg_g": None,
        "compact_width": None,
        "compact_height": None,
        "snfg": None,
        "source": "Custom-ACS1996-Vector",
    }

    # 2. POLY_AMINO_ACIDS — free amino acid zwitterion H3N+-CH(R)-COO-
    aa_svg = f"""<g class="chem-mol" data-cpd="POLY_AMINO_ACIDS">
<path d="M 22,22 L 34,15 L 47,22 L 57,16" fill="none" stroke="#000000" stroke-width="0.7" stroke-linecap="round" stroke-linejoin="round"/>
<line x1="34" y1="15" x2="34" y2="9" stroke="#000000" stroke-width="0.65"/>
<line x1="45.6" y1="21.4" x2="45.6" y2="31" stroke="#000000" stroke-width="0.65"/>
<line x1="48.4" y1="21.4" x2="48.4" y2="31" stroke="#000000" stroke-width="0.65"/>
<text x="20" y="25.5" font-family="{FONT_FAMILY}" font-size="8.5" fill="#000000" text-anchor="end">H<tspan font-size="6" dy="2">3</tspan><tspan font-size="6" dy="-4.5">+</tspan><tspan dy="2.5">N</tspan></text>
<text x="34" y="7.5" font-family="{FONT_FAMILY}" font-size="8.5" fill="#000000" text-anchor="middle">R</text>
<text x="47" y="39" font-family="{FONT_FAMILY}" font-size="8.5" fill="#000000" text-anchor="middle">O</text>
<text x="58.5" y="18" font-family="{FONT_FAMILY}" font-size="8.5" fill="#000000" text-anchor="start">O<tspan font-size="6" dy="-3">-</tspan></text>
</g>"""
    items["POLY_AMINO_ACIDS"] = {
        "id": "POLY_AMINO_ACIDS",
        "name": "Amino acids",
        "short_label": "Amino acids",
        "formula": "H3N+-CH(R)-COO-",
        "charge_ph74": 0,
        "smiles_ph74": None,
        "svg_g": aa_svg,
        "viewBox": [0, 0, 72, 42],
        "width": 72,
        "height": 42,
        "is_cofactor": False,
        "compact_svg_g": None,
        "compact_width": None,
        "compact_height": None,
        "snfg": None,
        "source": "Custom-ACS1996-Vector",
    }

    # 3. UND_P — Undecaprenyl phosphate (C55 isoprenoid-O-PO3(2-))
    und_p_svg = f"""<g class="chem-mol" data-cpd="UND_P">
<path d="M 4,22 L 12,17 L 20,22 L 28,17 L 36,22 L 44,17 L 52,22 L 60,17 L 68,22" fill="none" stroke="#000000" stroke-width="0.7" stroke-linejoin="round"/>
<line x1="12" y1="17" x2="12" y2="10" stroke="#000000" stroke-width="0.65"/>
<line x1="13.5" y1="20.2" x2="19.5" y2="23.8" stroke="#000000" stroke-width="0.6"/>
<line x1="36" y1="22" x2="36" y2="15" stroke="#000000" stroke-width="0.65"/>
<line x1="29.5" y1="18.2" x2="35.5" y2="21.8" stroke="#000000" stroke-width="0.6"/>
<line x1="53.5" y1="20.2" x2="59.5" y2="23.8" stroke="#000000" stroke-width="0.6"/>
<path d="M 27,8 L 23,8 L 23,29 L 27,29" fill="none" stroke="#000000" stroke-width="0.65"/>
<path d="M 44,8 L 48,8 L 48,29 L 44,29" fill="none" stroke="#000000" stroke-width="0.65"/>
<text x="50" y="31" font-family="{FONT_FAMILY}" font-size="6.5" fill="#000000">9</text>
<line x1="68" y1="22" x2="77" y2="22" stroke="#000000" stroke-width="0.7"/>
<text x="79" y="25" font-family="{FONT_FAMILY}" font-size="8.5" fill="#000000">O—PO<tspan font-size="6" dy="2">3</tspan><tspan font-size="6" dy="-4.5">2-</tspan></text>
</g>"""
    items["UND_P"] = {
        "id": "UND_P",
        "name": "Undecaprenyl phosphate",
        "short_label": "Und-P",
        "formula": "C55H89O4P2-",
        "charge_ph74": -2,
        "smiles_ph74": None,
        "svg_g": und_p_svg,
        "viewBox": [0, 0, 120, 35],
        "width": 120,
        "height": 35,
        "is_cofactor": False,
        "compact_svg_g": build_compact_cofactor_svg("UND_P", "C55—O—P")[0],
        "compact_width": build_compact_cofactor_svg("UND_P", "C55—O—P")[1],
        "compact_height": 18.0,
        "snfg": None,
        "source": "Custom-ACS1996-Vector",
    }

    # 4. UND_PP — Undecaprenyl diphosphate
    und_pp_svg = f"""<g class="chem-mol" data-cpd="UND_PP">
<path d="M 4,22 L 12,17 L 20,22 L 28,17 L 36,22 L 44,17 L 52,22 L 60,17 L 68,22" fill="none" stroke="#000000" stroke-width="0.7" stroke-linejoin="round"/>
<line x1="12" y1="17" x2="12" y2="10" stroke="#000000" stroke-width="0.65"/>
<line x1="36" y1="22" x2="36" y2="15" stroke="#000000" stroke-width="0.65"/>
<path d="M 27,8 L 23,8 L 23,29 L 27,29" fill="none" stroke="#000000" stroke-width="0.65"/>
<path d="M 44,8 L 48,8 L 48,29 L 44,29" fill="none" stroke="#000000" stroke-width="0.65"/>
<text x="50" y="31" font-family="{FONT_FAMILY}" font-size="6.5" fill="#000000">9</text>
<line x1="68" y1="22" x2="77" y2="22" stroke="#000000" stroke-width="0.7"/>
<text x="79" y="25" font-family="{FONT_FAMILY}" font-size="8.5" fill="#000000">O—P<tspan font-size="6" dy="2">2</tspan><tspan dy="-2">O</tspan><tspan font-size="6" dy="2">6</tspan><tspan font-size="6" dy="-4.5">3-</tspan></text>
</g>"""
    items["UND_PP"] = {
        "id": "UND_PP",
        "name": "Undecaprenyl diphosphate",
        "short_label": "Und-PP",
        "formula": "C55H89O7P2(3-)",
        "charge_ph74": -3,
        "smiles_ph74": None,
        "svg_g": und_pp_svg,
        "viewBox": [0, 0, 124, 35],
        "width": 124,
        "height": 35,
        "is_cofactor": False,
        "compact_svg_g": build_compact_cofactor_svg("UND_PP", "C55—O—PP")[0],
        "compact_width": build_compact_cofactor_svg("UND_PP", "C55—O—PP")[1],
        "compact_height": 18.0,
        "snfg": None,
        "source": "Custom-ACS1996-Vector",
    }

    # 5. UND_PP_GLC — Und-PP-Glc
    und_glc_svg = f"""<g class="chem-mol" data-cpd="UND_PP_GLC">
<path d="M 4,22 L 12,17 L 20,22 L 28,17 L 36,22 L 44,17" fill="none" stroke="#000000" stroke-width="0.7" stroke-linejoin="round"/>
<path d="M 22,8 L 18,8 L 18,28 L 22,28" fill="none" stroke="#000000" stroke-width="0.65"/>
<path d="M 35,8 L 39,8 L 39,28 L 35,28" fill="none" stroke="#000000" stroke-width="0.65"/>
<text x="41" y="30" font-family="{FONT_FAMILY}" font-size="6.5" fill="#000000">9</text>
<line x1="44" y1="17" x2="54" y2="17" stroke="#000000" stroke-width="0.7"/>
<text x="56" y="20" font-family="{FONT_FAMILY}" font-size="8.5" fill="#000000">PP</text>
<line x1="70" y1="17" x2="80" y2="17" stroke="#000000" stroke-width="0.7"/>
<polygon points="82,17 88,9 99,9 105,17 99,25 88,25" fill="none" stroke="#000000" stroke-width="0.7"/>
<text x="93.5" y="20" font-family="{FONT_FAMILY}" font-size="7.5" fill="#000000" text-anchor="middle">Glc</text>
</g>"""
    items["UND_PP_GLC"] = {
        "id": "UND_PP_GLC",
        "name": "Undecaprenyl-diphospho-D-glucose",
        "short_label": "Und-PP-Glc",
        "formula": "C61H99O12P2(2-)",
        "charge_ph74": -2,
        "smiles_ph74": None,
        "svg_g": und_glc_svg,
        "viewBox": [0, 0, 110, 34],
        "width": 110,
        "height": 34,
        "is_cofactor": False,
        "compact_svg_g": None,
        "compact_width": None,
        "compact_height": None,
        "snfg": SNFG_MAP["UND_PP_GLC"],
        "source": "Custom-ACS1996-Vector",
    }

    # 6. ACYL_ACP & ACP_SH
    acyl_acp_svg = f"""<g class="chem-mol" data-cpd="ACYL_ACP">
<rect x="3" y="13" width="28" height="16" rx="6" ry="6" fill="none" stroke="#000000" stroke-width="0.7"/>
<text x="17" y="24" font-family="{FONT_FAMILY}" font-size="8" fill="#000000" text-anchor="middle">ACP</text>
<path d="M 31,21 L 41,21 M 50,21 L 60,15 L 72,22" fill="none" stroke="#000000" stroke-width="0.7" stroke-linecap="round"/>
<line x1="58.6" y1="15.5" x2="58.6" y2="7" stroke="#000000" stroke-width="0.65"/>
<line x1="61.4" y1="15.5" x2="61.4" y2="7" stroke="#000000" stroke-width="0.65"/>
<text x="45.5" y="24" font-family="{FONT_FAMILY}" font-size="8.5" fill="#000000" text-anchor="middle">S</text>
<text x="60" y="6" font-family="{FONT_FAMILY}" font-size="8" fill="#000000" text-anchor="middle">O</text>
<text x="74" y="25" font-family="{FONT_FAMILY}" font-size="8.5" fill="#000000">R</text>
</g>"""
    items["ACYL_ACP"] = {
        "id": "ACYL_ACP",
        "name": "Acyl-[acyl-carrier protein]",
        "short_label": "Acyl-ACP",
        "formula": "R-CO-S-ACP",
        "charge_ph74": 0,
        "smiles_ph74": None,
        "svg_g": acyl_acp_svg,
        "viewBox": [0, 0, 86, 33],
        "width": 86,
        "height": 33,
        "is_cofactor": True,
        "compact_svg_g": build_compact_cofactor_svg("ACYL_ACP", "ACP—S—COR")[0],
        "compact_width": build_compact_cofactor_svg("ACYL_ACP", "ACP—S—COR")[1],
        "compact_height": 18.0,
        "snfg": None,
        "source": "Custom-ACS1996-Vector",
    }

    acp_sh_svg = f"""<g class="chem-mol" data-cpd="ACP_SH">
<rect x="3" y="4" width="28" height="16" rx="6" ry="6" fill="none" stroke="#000000" stroke-width="0.7"/>
<text x="17" y="15" font-family="{FONT_FAMILY}" font-size="8" fill="#000000" text-anchor="middle">ACP</text>
<line x1="31" y1="12" x2="41" y2="12" stroke="#000000" stroke-width="0.7"/>
<text x="43" y="15" font-family="{FONT_FAMILY}" font-size="8.5" fill="#000000">SH</text>
</g>"""
    items["ACP_SH"] = {
        "id": "ACP_SH",
        "name": "Holo-[acyl-carrier protein]",
        "short_label": "ACP-SH",
        "formula": "ACP-SH",
        "charge_ph74": 0,
        "smiles_ph74": None,
        "svg_g": acp_sh_svg,
        "viewBox": [0, 0, 58, 24],
        "width": 58,
        "height": 24,
        "is_cofactor": True,
        "compact_svg_g": build_compact_cofactor_svg("ACP_SH", "ACP—SH")[0],
        "compact_width": build_compact_cofactor_svg("ACP_SH", "ACP—SH")[1],
        "compact_height": 18.0,
        "snfg": None,
        "source": "Custom-ACS1996-Vector",
    }

    # 7. ACYL_P — Acyl-phosphate (PlsX product)
    acyl_p_svg = f"""<g class="chem-mol" data-cpd="ACYL_P">
<path d="M 14,22 L 26,15 L 38,22 L 48,16" fill="none" stroke="#000000" stroke-width="0.7" stroke-linecap="round"/>
<line x1="24.6" y1="15.5" x2="24.6" y2="7" stroke="#000000" stroke-width="0.65"/>
<line x1="27.4" y1="15.5" x2="27.4" y2="7" stroke="#000000" stroke-width="0.65"/>
<text x="12" y="25" font-family="{FONT_FAMILY}" font-size="8.5" fill="#000000" text-anchor="end">R</text>
<text x="26" y="6" font-family="{FONT_FAMILY}" font-size="8" fill="#000000" text-anchor="middle">O</text>
<text x="38" y="30" font-family="{FONT_FAMILY}" font-size="8" fill="#000000" text-anchor="middle">O</text>
<text x="50" y="19" font-family="{FONT_FAMILY}" font-size="8.5" fill="#000000">PO<tspan font-size="6" dy="2">3</tspan><tspan font-size="6" dy="-4.5">2-</tspan></text>
</g>"""
    items["ACYL_P"] = {
        "id": "ACYL_P",
        "name": "Acyl phosphate",
        "short_label": "Acyl-P",
        "formula": "R-CO-OPO3(2-)",
        "charge_ph74": -2,
        "smiles_ph74": None,
        "svg_g": acyl_p_svg,
        "viewBox": [0, 0, 80, 34],
        "width": 80,
        "height": 34,
        "is_cofactor": False,
        "compact_svg_g": None,
        "compact_width": None,
        "compact_height": None,
        "snfg": None,
        "source": "Custom-ACS1996-Vector",
    }
    items["ACYL_PO4"] = {
        **items["ACYL_P"],
        "id": "ACYL_PO4",
        "svg_g": acyl_p_svg.replace('data-cpd="ACYL_P"', 'data-cpd="ACYL_PO4"'),
    }

    # 7b. FASII ACP intermediates (crisp ACS-1996 monochrome [ACP]-S-C(=O)-... vectors)
    mal_acp_svg = f"""<g class="chem-mol" data-cpd="MALONYL_ACP">
<rect x="2" y="16" width="26" height="14" rx="5" ry="5" fill="none" stroke="#000000" stroke-width="0.7"/>
<text x="15" y="25.5" font-family="{FONT_FAMILY}" font-size="7.5" fill="#000000" text-anchor="middle">ACP</text>
<line x1="28" y1="23" x2="36" y2="23" stroke="#000000" stroke-width="0.7"/>
<text x="40" y="25.8" font-family="{FONT_FAMILY}" font-size="8" fill="#000000" text-anchor="middle">S</text>
<path d="M 44,22 L 54,16 L 67,24 L 80,16 L 91,22" fill="none" stroke="#000000" stroke-width="0.7" stroke-linecap="round" stroke-linejoin="round"/>
<line x1="52.6" y1="16.5" x2="52.6" y2="8.5" stroke="#000000" stroke-width="0.65"/>
<line x1="55.4" y1="16.5" x2="55.4" y2="8.5" stroke="#000000" stroke-width="0.65"/>
<line x1="78.6" y1="16.5" x2="78.6" y2="8.5" stroke="#000000" stroke-width="0.65"/>
<line x1="81.4" y1="16.5" x2="81.4" y2="8.5" stroke="#000000" stroke-width="0.65"/>
<text x="54" y="7.2" font-family="{FONT_FAMILY}" font-size="7.5" fill="#000000" text-anchor="middle">O</text>
<text x="80" y="7.2" font-family="{FONT_FAMILY}" font-size="7.5" fill="#000000" text-anchor="middle">O</text>
<text x="93" y="26" font-family="{FONT_FAMILY}" font-size="8" fill="#000000">O<tspan font-size="5.5" dy="-3">-</tspan></text>
</g>"""
    for cid in ("MALONYL_ACP", "C01209"):
        items[cid] = {
            "id": cid,
            "name": "Malonyl-[acyl-carrier protein]",
            "short_label": "Malonyl-ACP",
            "formula": "C3H2O3S(ACP)-",
            "charge_ph74": -1,
            "smiles_ph74": None,
            "svg_g": mal_acp_svg.replace("MALONYL_ACP", cid),
            "viewBox": [0, 0, 108, 32],
            "width": 108,
            "height": 32,
            "is_cofactor": False,
            "compact_svg_g": None,
            "compact_width": None,
            "compact_height": None,
            "snfg": None,
            "source": "Custom-ACS1996-Vector",
        }

    oxo_acp_svg = f"""<g class="chem-mol" data-cpd="ACETOACETYL_ACP">
<rect x="2" y="16" width="26" height="14" rx="5" ry="5" fill="none" stroke="#000000" stroke-width="0.7"/>
<text x="15" y="25.5" font-family="{FONT_FAMILY}" font-size="7.5" fill="#000000" text-anchor="middle">ACP</text>
<line x1="28" y1="23" x2="36" y2="23" stroke="#000000" stroke-width="0.7"/>
<text x="40" y="25.8" font-family="{FONT_FAMILY}" font-size="8" fill="#000000" text-anchor="middle">S</text>
<path d="M 44,22 L 54,16 L 67,24 L 80,16 L 91,23" fill="none" stroke="#000000" stroke-width="0.7" stroke-linecap="round" stroke-linejoin="round"/>
<line x1="52.6" y1="16.5" x2="52.6" y2="8.5" stroke="#000000" stroke-width="0.65"/>
<line x1="55.4" y1="16.5" x2="55.4" y2="8.5" stroke="#000000" stroke-width="0.65"/>
<line x1="78.6" y1="16.5" x2="78.6" y2="8.5" stroke="#000000" stroke-width="0.65"/>
<line x1="81.4" y1="16.5" x2="81.4" y2="8.5" stroke="#000000" stroke-width="0.65"/>
<text x="54" y="7.2" font-family="{FONT_FAMILY}" font-size="7.5" fill="#000000" text-anchor="middle">O</text>
<text x="80" y="7.2" font-family="{FONT_FAMILY}" font-size="7.5" fill="#000000" text-anchor="middle">O</text>
<text x="93" y="26" font-family="{FONT_FAMILY}" font-size="8" fill="#000000">R</text>
</g>"""
    for cid in ("ACETOACETYL_ACP", "C05744"):
        items[cid] = {
            "id": cid,
            "name": "3-Oxoacyl-[acyl-carrier protein]",
            "short_label": "3-Oxoacyl-ACP",
            "formula": "R-CO-CH2-CO-S-ACP",
            "charge_ph74": 0,
            "smiles_ph74": None,
            "svg_g": oxo_acp_svg.replace("ACETOACETYL_ACP", cid),
            "viewBox": [0, 0, 106, 32],
            "width": 106,
            "height": 32,
            "is_cofactor": False,
            "compact_svg_g": None,
            "compact_width": None,
            "compact_height": None,
            "snfg": None,
            "source": "Custom-ACS1996-Vector",
        }

    oh_acp_svg = f"""<g class="chem-mol" data-cpd="HYDROXYACYL_ACP">
<rect x="2" y="18" width="26" height="14" rx="5" ry="5" fill="none" stroke="#000000" stroke-width="0.7"/>
<text x="15" y="27.5" font-family="{FONT_FAMILY}" font-size="7.5" fill="#000000" text-anchor="middle">ACP</text>
<line x1="28" y1="25" x2="36" y2="25" stroke="#000000" stroke-width="0.7"/>
<text x="40" y="27.8" font-family="{FONT_FAMILY}" font-size="8" fill="#000000" text-anchor="middle">S</text>
<path d="M 44,24 L 54,18 L 67,26 L 80,18 L 91,25" fill="none" stroke="#000000" stroke-width="0.7" stroke-linecap="round" stroke-linejoin="round"/>
<line x1="52.6" y1="18.5" x2="52.6" y2="10.5" stroke="#000000" stroke-width="0.65"/>
<line x1="55.4" y1="18.5" x2="55.4" y2="10.5" stroke="#000000" stroke-width="0.65"/>
<polygon points="80,18 78.3,10 81.7,10" fill="#000000"/>
<text x="54" y="9" font-family="{FONT_FAMILY}" font-size="7.5" fill="#000000" text-anchor="middle">O</text>
<text x="80" y="8.6" font-family="{FONT_FAMILY}" font-size="7.5" fill="#000000" text-anchor="middle">OH</text>
<text x="93" y="28" font-family="{FONT_FAMILY}" font-size="8" fill="#000000">R</text>
</g>"""
    items["HYDROXYACYL_ACP"] = {
        "id": "HYDROXYACYL_ACP",
        "name": "(3R)-3-Hydroxyacyl-[acyl-carrier protein]",
        "short_label": "3-OH-acyl-ACP",
        "formula": "R-CH(OH)-CH2-CO-S-ACP",
        "charge_ph74": 0,
        "smiles_ph74": None,
        "svg_g": oh_acp_svg,
        "viewBox": [0, 0, 106, 34],
        "width": 106,
        "height": 34,
        "is_cofactor": False,
        "compact_svg_g": None,
        "compact_width": None,
        "compact_height": None,
        "snfg": None,
        "source": "Custom-ACS1996-Vector",
    }

    enoyl_acp_svg = f"""<g class="chem-mol" data-cpd="ENOYL_ACP">
<rect x="2" y="16" width="26" height="14" rx="5" ry="5" fill="none" stroke="#000000" stroke-width="0.7"/>
<text x="15" y="25.5" font-family="{FONT_FAMILY}" font-size="7.5" fill="#000000" text-anchor="middle">ACP</text>
<line x1="28" y1="23" x2="36" y2="23" stroke="#000000" stroke-width="0.7"/>
<text x="40" y="25.8" font-family="{FONT_FAMILY}" font-size="8" fill="#000000" text-anchor="middle">S</text>
<path d="M 44,22 L 54,16 L 67,24 L 80,16 L 91,23" fill="none" stroke="#000000" stroke-width="0.7" stroke-linecap="round" stroke-linejoin="round"/>
<line x1="52.6" y1="16.5" x2="52.6" y2="8.5" stroke="#000000" stroke-width="0.65"/>
<line x1="55.4" y1="16.5" x2="55.4" y2="8.5" stroke="#000000" stroke-width="0.65"/>
<line x1="68.3" y1="20.4" x2="78.3" y2="14.2" stroke="#000000" stroke-width="0.65"/>
<text x="54" y="7.2" font-family="{FONT_FAMILY}" font-size="7.5" fill="#000000" text-anchor="middle">O</text>
<text x="93" y="26" font-family="{FONT_FAMILY}" font-size="8" fill="#000000">R</text>
</g>"""
    items["ENOYL_ACP"] = {
        "id": "ENOYL_ACP",
        "name": "trans-2-Enoyl-[acyl-carrier protein]",
        "short_label": "trans-2-Enoyl-ACP",
        "formula": "R-CH=CH-CO-S-ACP",
        "charge_ph74": 0,
        "smiles_ph74": None,
        "svg_g": enoyl_acp_svg,
        "viewBox": [0, 0, 106, 32],
        "width": 106,
        "height": 32,
        "is_cofactor": False,
        "compact_svg_g": None,
        "compact_width": None,
        "compact_height": None,
        "snfg": None,
        "source": "Custom-ACS1996-Vector",
    }

    cis3_svg = f"""<g class="chem-mol" data-cpd="CIS3_DECENOYL_ACP">
<rect x="2" y="18" width="26" height="14" rx="5" ry="5" fill="none" stroke="#000000" stroke-width="0.7"/>
<text x="15" y="27.5" font-family="{FONT_FAMILY}" font-size="7.5" fill="#000000" text-anchor="middle">ACP</text>
<line x1="28" y1="25" x2="36" y2="25" stroke="#000000" stroke-width="0.7"/>
<text x="40" y="27.8" font-family="{FONT_FAMILY}" font-size="8" fill="#000000" text-anchor="middle">S</text>
<path d="M 44,24 L 54,18 L 66,25 L 77,18 L 91,18 L 101,25" fill="none" stroke="#000000" stroke-width="0.7" stroke-linecap="round" stroke-linejoin="round"/>
<line x1="52.6" y1="18.5" x2="52.6" y2="10.5" stroke="#000000" stroke-width="0.65"/>
<line x1="55.4" y1="18.5" x2="55.4" y2="10.5" stroke="#000000" stroke-width="0.65"/>
<line x1="78.2" y1="20.6" x2="89.8" y2="20.6" stroke="#000000" stroke-width="0.65"/>
<text x="54" y="9" font-family="{FONT_FAMILY}" font-size="7.5" fill="#000000" text-anchor="middle">O</text>
<text x="103" y="28.5" font-family="{FONT_FAMILY}" font-size="7.5" fill="#000000">C<tspan font-size="5.5" dy="1.8">6</tspan><tspan dy="-1.8">H</tspan><tspan font-size="5.5" dy="1.8">13</tspan></text>
</g>"""
    items["CIS3_DECENOYL_ACP"] = {
        "id": "CIS3_DECENOYL_ACP",
        "name": "cis-3-Decenoyl-[acyl-carrier protein]",
        "short_label": "cis-3-Decenoyl-ACP",
        "formula": "C10H17OS(ACP)",
        "charge_ph74": 0,
        "smiles_ph74": None,
        "svg_g": cis3_svg,
        "viewBox": [0, 0, 128, 36],
        "width": 128,
        "height": 36,
        "is_cofactor": False,
        "compact_svg_g": None,
        "compact_width": None,
        "compact_height": None,
        "snfg": None,
        "source": "Custom-ACS1996-Vector",
    }

    # 8. PHOSPHATIDATE_DAG & C00416 (phosphatidic acid)
    pa_svg = f"""<g class="chem-mol" data-cpd="PHOSPHATIDATE_DAG">
<path d="M 46,10 L 46,44 L 62,44" fill="none" stroke="#000000" stroke-width="0.7" stroke-linejoin="round"/>
<line x1="46" y1="10" x2="34" y2="10" stroke="#000000" stroke-width="0.7"/>
<line x1="46" y1="27" x2="34" y2="27" stroke="#000000" stroke-width="0.7"/>
<text x="32" y="13" font-family="{FONT_FAMILY}" font-size="8" fill="#000000" text-anchor="end">R<tspan font-size="5.5" dy="2">1</tspan><tspan dy="-2">COO</tspan></text>
<text x="32" y="30" font-family="{FONT_FAMILY}" font-size="8" fill="#000000" text-anchor="end">R<tspan font-size="5.5" dy="2">2</tspan><tspan dy="-2">COO</tspan></text>
<text x="64" y="47" font-family="{FONT_FAMILY}" font-size="8" fill="#000000">O—PO<tspan font-size="5.5" dy="2">3</tspan><tspan font-size="5.5" dy="-4.5">2-</tspan></text>
<text x="50" y="13" font-family="{FONT_FAMILY}" font-size="6.8" fill="#000000">sn1</text>
<text x="50" y="30" font-family="{FONT_FAMILY}" font-size="6.8" fill="#000000">sn2</text>
<text x="50" y="41" font-family="{FONT_FAMILY}" font-size="6.8" fill="#000000">sn3</text>
</g>"""
    for cid in ("PHOSPHATIDATE_DAG", "C00416"):
        items[cid] = {
            "id": cid,
            "name": "Phosphatidic acid",
            "short_label": "PA",
            "formula": "C3H5O7P(R1)(R2)2-",
            "charge_ph74": -2,
            "smiles_ph74": None,
            "svg_g": pa_svg.replace("PHOSPHATIDATE_DAG", cid),
            "viewBox": [0, 0, 102, 54],
            "width": 102,
            "height": 54,
            "is_cofactor": False,
            "compact_svg_g": None,
            "compact_width": None,
            "compact_height": None,
            "snfg": None,
            "source": "Custom-ACS1996-Vector",
        }

    # 9. C00681 — 1-acyl-sn-glycerol 3-phosphate (LPA)
    lpa_svg = f"""<g class="chem-mol" data-cpd="C00681">
<path d="M 46,10 L 46,44 L 62,44" fill="none" stroke="#000000" stroke-width="0.7" stroke-linejoin="round"/>
<line x1="46" y1="10" x2="34" y2="10" stroke="#000000" stroke-width="0.7"/>
<line x1="46" y1="27" x2="34" y2="27" stroke="#000000" stroke-width="0.7"/>
<text x="32" y="13" font-family="{FONT_FAMILY}" font-size="8" fill="#000000" text-anchor="end">R<tspan font-size="5.5" dy="2">1</tspan><tspan dy="-2">COO</tspan></text>
<text x="32" y="30" font-family="{FONT_FAMILY}" font-size="8" fill="#000000" text-anchor="end">HO</text>
<text x="64" y="47" font-family="{FONT_FAMILY}" font-size="8" fill="#000000">O—PO<tspan font-size="5.5" dy="2">3</tspan><tspan font-size="5.5" dy="-4.5">2-</tspan></text>
</g>"""
    items["C00681"] = {
        "id": "C00681",
        "name": "1-Acyl-sn-glycerol 3-phosphate (LPA)",
        "short_label": "LPA",
        "formula": "C3H6O6P(R1)2-",
        "charge_ph74": -2,
        "smiles_ph74": None,
        "svg_g": lpa_svg,
        "viewBox": [0, 0, 102, 54],
        "width": 102,
        "height": 54,
        "is_cofactor": False,
        "compact_svg_g": None,
        "compact_width": None,
        "compact_height": None,
        "snfg": None,
        "source": "Custom-ACS1996-Vector",
    }

    # 10. CDP_DAG & C00269
    cdpdag_svg = f"""<g class="chem-mol" data-cpd="CDP_DAG">
<path d="M 46,10 L 46,44 L 60,44" fill="none" stroke="#000000" stroke-width="0.7" stroke-linejoin="round"/>
<line x1="46" y1="10" x2="34" y2="10" stroke="#000000" stroke-width="0.7"/>
<line x1="46" y1="27" x2="34" y2="27" stroke="#000000" stroke-width="0.7"/>
<text x="32" y="13" font-family="{FONT_FAMILY}" font-size="8" fill="#000000" text-anchor="end">R<tspan font-size="5.5" dy="2">1</tspan><tspan dy="-2">COO</tspan></text>
<text x="32" y="30" font-family="{FONT_FAMILY}" font-size="8" fill="#000000" text-anchor="end">R<tspan font-size="5.5" dy="2">2</tspan><tspan dy="-2">COO</tspan></text>
<rect x="61" y="36" width="38" height="15" rx="3" ry="3" fill="none" stroke="#000000" stroke-width="0.7"/>
<text x="80" y="46.5" font-family="{FONT_FAMILY}" font-size="7.5" fill="#000000" text-anchor="middle">PP—Cyd</text>
</g>"""
    for cid in ("CDP_DAG", "C00269"):
        items[cid] = {
            "id": cid,
            "name": "CDP-diacylglycerol",
            "short_label": "CDP-DAG",
            "formula": "CDP-DAG(R1)(R2)2-",
            "charge_ph74": -2,
            "smiles_ph74": None,
            "svg_g": cdpdag_svg.replace("CDP_DAG", cid),
            "viewBox": [0, 0, 104, 56],
            "width": 104,
            "height": 56,
            "is_cofactor": False,
            "compact_svg_g": None,
            "compact_width": None,
            "compact_height": None,
            "snfg": None,
            "source": "Custom-ACS1996-Vector",
        }

    # 11. C03892 / PGP_LIPID — Phosphatidylglycerol phosphate
    pgp_svg = f"""<g class="chem-mol" data-cpd="C03892">
<path d="M 46,10 L 46,44 L 59,44" fill="none" stroke="#000000" stroke-width="0.7" stroke-linejoin="round"/>
<line x1="46" y1="10" x2="34" y2="10" stroke="#000000" stroke-width="0.7"/>
<line x1="46" y1="27" x2="34" y2="27" stroke="#000000" stroke-width="0.7"/>
<text x="32" y="13" font-family="{FONT_FAMILY}" font-size="8" fill="#000000" text-anchor="end">R<tspan font-size="5.5" dy="2">1</tspan><tspan dy="-2">COO</tspan></text>
<text x="32" y="30" font-family="{FONT_FAMILY}" font-size="8" fill="#000000" text-anchor="end">R<tspan font-size="5.5" dy="2">2</tspan><tspan dy="-2">COO</tspan></text>
<text x="61" y="47" font-family="{FONT_FAMILY}" font-size="7.8" fill="#000000">O—PO<tspan font-size="5.2" dy="1.8">2</tspan><tspan font-size="5.2" dy="-4.2">-</tspan><tspan dy="2.4">—Gro—PO</tspan><tspan font-size="5.2" dy="1.8">3</tspan><tspan font-size="5.2" dy="-4.2">2-</tspan></text>
</g>"""
    for cid in ("C03892", "PGP_LIPID"):
        items[cid] = {
            "id": cid,
            "name": "Phosphatidylglycerophosphate",
            "short_label": "PGP",
            "formula": "PGP(R1)(R2)3-",
            "charge_ph74": -3,
            "smiles_ph74": None,
            "svg_g": pgp_svg.replace("C03892", cid),
            "viewBox": [0, 0, 140, 54],
            "width": 140,
            "height": 54,
            "is_cofactor": False,
            "compact_svg_g": None,
            "compact_width": None,
            "compact_height": None,
            "snfg": None,
            "source": "Custom-ACS1996-Vector",
        }

    # 12. C00344 / PG_LIPID — Phosphatidylglycerol
    pg_svg = f"""<g class="chem-mol" data-cpd="C00344">
<path d="M 46,10 L 46,44 L 60,44" fill="none" stroke="#000000" stroke-width="0.7" stroke-linejoin="round"/>
<line x1="46" y1="10" x2="34" y2="10" stroke="#000000" stroke-width="0.7"/>
<line x1="46" y1="27" x2="34" y2="27" stroke="#000000" stroke-width="0.7"/>
<text x="32" y="13" font-family="{FONT_FAMILY}" font-size="8" fill="#000000" text-anchor="end">R<tspan font-size="5.5" dy="2">1</tspan><tspan dy="-2">COO</tspan></text>
<text x="32" y="30" font-family="{FONT_FAMILY}" font-size="8" fill="#000000" text-anchor="end">R<tspan font-size="5.5" dy="2">2</tspan><tspan dy="-2">COO</tspan></text>
<text x="62" y="47" font-family="{FONT_FAMILY}" font-size="8" fill="#000000">O—PO<tspan font-size="5.5" dy="2">2</tspan><tspan font-size="5.5" dy="-4.5">-</tspan><tspan dy="2.5">—Gro</tspan></text>
</g>"""
    for cid in ("C00344", "PG_LIPID"):
        items[cid] = {
            "id": cid,
            "name": "Phosphatidylglycerol",
            "short_label": "PG",
            "formula": "PG(R1)(R2)-",
            "charge_ph74": -1,
            "smiles_ph74": None,
            "svg_g": pg_svg.replace("C00344", cid),
            "viewBox": [0, 0, 114, 54],
            "width": 114,
            "height": 54,
            "is_cofactor": False,
            "compact_svg_g": None,
            "compact_width": None,
            "compact_height": None,
            "snfg": None,
            "source": "Custom-ACS1996-Vector",
        }

    # 13. C05980 / CL_LIPID — Cardiolipin
    cl_svg = f"""<g class="chem-mol" data-cpd="C05980">
<path d="M 32,12 L 32,38 L 44,38" fill="none" stroke="#000000" stroke-width="0.7" stroke-linejoin="round"/>
<line x1="32" y1="12" x2="22" y2="12" stroke="#000000" stroke-width="0.7"/>
<line x1="32" y1="25" x2="22" y2="25" stroke="#000000" stroke-width="0.7"/>
<path d="M 94,12 L 94,38 L 82,38" fill="none" stroke="#000000" stroke-width="0.7" stroke-linejoin="round"/>
<line x1="94" y1="12" x2="104" y2="12" stroke="#000000" stroke-width="0.7"/>
<line x1="94" y1="25" x2="104" y2="25" stroke="#000000" stroke-width="0.7"/>
<text x="20" y="15" font-family="{FONT_FAMILY}" font-size="7.5" fill="#000000" text-anchor="end">R<tspan font-size="5" dy="1.8">1</tspan><tspan dy="-1.8">O</tspan></text>
<text x="20" y="28" font-family="{FONT_FAMILY}" font-size="7.5" fill="#000000" text-anchor="end">R<tspan font-size="5" dy="1.8">2</tspan><tspan dy="-1.8">O</tspan></text>
<text x="106" y="15" font-family="{FONT_FAMILY}" font-size="7.5" fill="#000000">OR<tspan font-size="5" dy="1.8">3</tspan></text>
<text x="106" y="28" font-family="{FONT_FAMILY}" font-size="7.5" fill="#000000">OR<tspan font-size="5" dy="1.8">4</tspan></text>
<text x="63" y="41" font-family="{FONT_FAMILY}" font-size="7.5" fill="#000000" text-anchor="middle">P—Gro—P</text>
</g>"""
    for cid in ("C05980", "CL_LIPID"):
        items[cid] = {
            "id": cid,
            "name": "Cardiolipin",
            "short_label": "CL",
            "formula": "CL(R1-R4)2-",
            "charge_ph74": -2,
            "smiles_ph74": None,
            "svg_g": cl_svg.replace("C05980", cid),
            "viewBox": [0, 0, 126, 48],
            "width": 126,
            "height": 48,
            "is_cofactor": False,
            "compact_svg_g": None,
            "compact_width": None,
            "compact_height": None,
            "snfg": None,
            "source": "Custom-ACS1996-Vector",
        }

    # 14. PG_MURNAC — Peptidoglycan GlcNAc-MurNAc disaccharide + stem peptide
    pg_murnac_svg = f"""<g class="chem-mol" data-cpd="PG_MURNAC">
<polygon points="8,16 14,7 26,7 32,16 26,25 14,25" fill="none" stroke="#000000" stroke-width="0.7"/>
<text x="20" y="18.5" font-family="{FONT_FAMILY}" font-size="6.8" fill="#000000" text-anchor="middle">GlcNAc</text>
<line x1="32" y1="16" x2="44" y2="16" stroke="#000000" stroke-width="0.7"/>
<polygon points="44,16 50,7 64,7 70,16 64,25 50,25" fill="none" stroke="#000000" stroke-width="0.7"/>
<text x="57" y="18.5" font-family="{FONT_FAMILY}" font-size="6.5" fill="#000000" text-anchor="middle">MurNAc</text>
<line x1="57" y1="25" x2="57" y2="33" stroke="#000000" stroke-width="0.7"/>
<text x="57" y="41" font-family="{FONT_FAMILY}" font-size="6.8" fill="#000000" text-anchor="middle">L-Ala—D-iGln—L-Lys—D-Ala—D-Ala</text>
</g>"""
    items["PG_MURNAC"] = {
        "id": "PG_MURNAC",
        "name": "Peptidoglycan GlcNAc-MurNAc-pentapeptide",
        "short_label": "PG subunit",
        "formula": "GlcNAc-MurNAc-5AA",
        "charge_ph74": -1,
        "smiles_ph74": None,
        "svg_g": pg_murnac_svg,
        "viewBox": [0, 0, 114, 48],
        "width": 114,
        "height": 48,
        "is_cofactor": False,
        "compact_svg_g": None,
        "compact_width": None,
        "compact_height": None,
        "snfg": SNFG_MAP["PG_MURNAC"],
        "source": "Custom-ACS1996-Vector",
    }

    return items


# =============================================================================
# Builder pipeline
# =============================================================================
_TINY_LABELS = {
    "C00001": "H2O",
    "C00007": "O2",
    "C00011": "CO2",
    "C00014": "NH4+",
    "C00027": "H2O2",
    "C00080": "H+",
    "C00288": "HCO3-",
    "C00009": "HPO42-",
    "C00013": "P2O74-",
}


def build_entry_from_smiles(
    cpd_id: str,
    name: str,
    short_label: str,
    smiles_ph74: str,
    is_cofactor: bool = False,
    compact_spec: Optional[str] = None,
    source: str = "RDKit-ACS1996-pH7.4",
    apply_ionization: bool = False,
) -> Optional[Dict[str, Any]]:
    mol = Chem.MolFromSmiles(smiles_ph74)
    if mol is None:
        return None
    if apply_ionization:
        mol = ionize_ph74(mol)
    canonical_smi = Chem.MolToSmiles(mol, isomericSmiles=True)
    formula, charge = format_formula_charge(mol)

    if cpd_id in _TINY_LABELS:
        svg_g, w, h, _ = make_formula_text_svg(cpd_id, _TINY_LABELS[cpd_id])
    elif mol.GetNumHeavyAtoms() <= 2:
        svg_g, w, h, _ = make_formula_text_svg(cpd_id, short_label or formula)
    else:
        # Use slightly tighter font for very large molecules (>40 heavy atoms) so cofactors fit cleanly
        heavy = mol.GetNumHeavyAtoms()
        fs = 9 if heavy > 38 else None
        svg_g, w, h, _ = render_mol_to_svg_g(mol, cpd_id, bond_line_width=0.65, font_size_override=fs, orient=True)

    compact_svg_g = None
    compact_w = None
    compact_h = None
    if compact_spec:
        compact_svg_g, compact_w, compact_h = build_compact_cofactor_svg(cpd_id, compact_spec)

    return {
        "id": cpd_id,
        "name": name,
        "short_label": short_label,
        "formula": formula,
        "charge_ph74": charge,
        "smiles_ph74": canonical_smi,
        "svg_g": svg_g,
        "viewBox": [0, 0, w, h],
        "width": w,
        "height": h,
        "is_cofactor": is_cofactor,
        "compact_svg_g": compact_svg_g,
        "compact_width": compact_w,
        "compact_height": compact_h,
        "snfg": SNFG_MAP.get(cpd_id),
        "source": source,
    }


def build_entry_from_mol_file(cpd_id: str, meta: Dict[str, Any], extra_mol_dirs: Optional[List[Path]] = None) -> Tuple[Optional[Dict[str, Any]], Optional[str]]:
    name = meta.get("name") or (meta.get("names") or [cpd_id])[0]
    short_label = name if len(name) <= 18 else (cpd_id if len(cpd_id) <= 12 else name[:16] + "…")
    is_cofactor = bool(meta.get("is_cofactor", False))

    mol = None
    source = "RDKit-ACS1996-pH7.4"
    candidate_paths: List[Path] = []
    mol_path = meta.get("mol_path")
    if mol_path:
        p = Path(mol_path)
        if not p.is_absolute():
            p = ROOT / mol_path
        candidate_paths.append(p)
    candidate_paths.append(DATA_DIR / "raw" / "kegg" / "mol" / f"{cpd_id}.mol")
    for d in (extra_mol_dirs or []):
        candidate_paths.append(d / f"{cpd_id}.mol")

    for p in candidate_paths:
        if p.exists():
            try:
                mol = Chem.MolFromMolFile(str(p), sanitize=True, removeHs=True)
                if mol is not None:
                    source = "KEGG-MOL-RDKit-ACS1996-pH7.4"
                    break
            except Exception:
                mol = None

    if mol is None and meta.get("smiles"):
        mol = Chem.MolFromSmiles(meta["smiles"])
        if mol is not None:
            source = "SMILES-RDKit-ACS1996-pH7.4"

    if mol is None:
        return None, "no_parseable_mol_or_smiles"

    # Reject empty mols
    if mol.GetNumAtoms() == 0:
        return None, "empty_mol"

    # Check if molecule has >160 heavy atoms (polymer/macromolecule) -> skip spaghetti RDKit dump
    if mol.GetNumHeavyAtoms() > 160:
        return None, "too_large_macromolecule"

    mol = ionize_ph74(mol)
    try:
        rdDepictor.Compute2DCoords(mol)
    except Exception:
        return None, "coord_gen_failed"

    canonical_smi = Chem.MolToSmiles(mol, isomericSmiles=True)
    formula, charge = format_formula_charge(mol)

    try:
        if mol.GetNumHeavyAtoms() <= 2:
            svg_g, w, h, _ = make_formula_text_svg(cpd_id, short_label if len(short_label) <= 10 else formula)
        else:
            fs = 9 if mol.GetNumHeavyAtoms() > 38 else None
            svg_g, w, h, _ = render_mol_to_svg_g(mol, cpd_id, bond_line_width=0.65, font_size_override=fs, orient=True)
    except Exception as e:
        return None, f"render_failed:{e}"

    return {
        "id": cpd_id,
        "name": name,
        "short_label": short_label,
        "formula": formula,
        "charge_ph74": charge,
        "smiles_ph74": canonical_smi,
        "svg_g": svg_g,
        "viewBox": [0, 0, w, h],
        "width": w,
        "height": h,
        "is_cofactor": is_cofactor,
        "compact_svg_g": None,
        "compact_width": None,
        "compact_height": None,
        "snfg": SNFG_MAP.get(cpd_id),
        "source": source,
    }, None


def verify_catalog(catalog: Dict[str, Dict[str, Any]]) -> Dict[str, int]:
    """Assert zero FreeType glyph-outline <path>s and count live <text> elements."""
    total = len(catalog)
    total_text = 0
    outline_errors = 0
    white_rects = 0
    compact_count = 0

    for cpd_id, entry in catalog.items():
        svg = entry.get("svg_g", "")
        if not svg.startswith('<g class="chem-mol"'):
            raise AssertionError(f"{cpd_id}: missing <g class=\"chem-mol\"> wrapper")
        if re.search(r"<rect[^>]*fill=[\"']#(?:fff|ffffff)", svg, re.I):
            white_rects += 1
        # Check for FreeType atom outlines (class contains atom-N without bond-N)
        for m in re.finditer(r"<path\b[^>]*class=[\"']([^\"']*)[\"']", svg):
            cls = m.group(1)
            if re.search(r"\batom-\d+\b", cls) and not re.search(r"\bbond-\d+\b", cls):
                outline_errors += 1
        total_text += len(re.findall(r"<text\b", svg))
        if entry.get("compact_svg_g"):
            compact_count += 1

    if outline_errors:
        raise AssertionError(f"Found {outline_errors} FreeType glyph-outline <path> elements!")
    if white_rects:
        raise AssertionError(f"Found {white_rects} opaque white background <rect> elements!")

    return {
        "total_depicted": total,
        "total_live_text_elements": total_text,
        "compact_cofactor_svgs": compact_count,
        "outline_violations": outline_errors,
        "white_bg_rects": white_rects,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Build ACS-1996 monochrome SVG chemical structures.")
    parser.add_argument("--phase-a", action="store_true", help="Build curated Phase A catalog only.")
    parser.add_argument("--single-smiles", type=str, default=None, help="Render a single SMILES to JSON on stdout.")
    parser.add_argument("--id", type=str, default="CUSTOM", help="Compound ID for --single-smiles.")
    parser.add_argument("--name", type=str, default=None, help="Display name for --single-smiles.")
    parser.add_argument("--mol-dir", type=str, action="append", default=[], help="Extra directory containing <Cxxxxx>.mol files.")
    args = parser.parse_args()

    if args.single_smiles is not None:
        entry = build_entry_from_smiles(
            cpd_id=args.id,
            name=args.name or args.id,
            short_label=args.name or args.id,
            smiles_ph74=args.single_smiles,
            source="RDKit-ACS1996-pH7.4-on-demand",
            apply_ionization=True,
        )
        if entry is None:
            print(json.dumps({"error": "Invalid SMILES string"}), file=sys.stderr)
            return 2
        print(json.dumps(entry, ensure_ascii=False))
        return 0

    catalog: Dict[str, Dict[str, Any]] = {}

    # 1. Phase A curated pH 7.4 molecules
    failed_phase_a: List[str] = []
    for cpd_id, (name, short_label, smi, is_cof, compact_spec) in PHASE_A_CURATED.items():
        entry = build_entry_from_smiles(cpd_id, name, short_label, smi, is_cof, compact_spec)
        if entry is None:
            failed_phase_a.append(cpd_id)
        else:
            catalog[cpd_id] = entry
    if failed_phase_a:
        print(f"ERROR: Phase A SMILES failed: {failed_phase_a}", file=sys.stderr)
        return 1

    # 2. Custom pure-SVG macromolecules & R-groups
    for cpd_id, entry in build_custom_macromolecules().items():
        catalog[cpd_id] = entry

    phase_a_count = len(catalog)

    # 3. Phase B sweep across compounds_meta.json and d39_cazy.json (unless --phase-a)
    skipped_generic: List[Dict[str, str]] = []
    added_phase_b = 0
    extra_mol_dirs = [Path(p) for p in args.mol_dir]
    if not args.phase_a:
        shard_overlay: Dict[str, Dict[str, Any]] = {}
        kegg_dir = DATA_DIR / "raw" / "kegg"
        for shard_path in sorted(kegg_dir.glob("zerg_structures_shard_*.json")):
            try:
                shard_data = json.loads(shard_path.read_text(encoding="utf-8"))
                for cid, sinfo in shard_data.items():
                    if isinstance(sinfo, dict) and (sinfo.get("smiles") or sinfo.get("mol_path")):
                        shard_overlay[cid] = sinfo
            except Exception as e:
                print(f"WARN: failed reading {shard_path}: {e}", file=sys.stderr)
        if RAW_COMPOUNDS_PATH.exists():
            raw_meta = json.loads(RAW_COMPOUNDS_PATH.read_text(encoding="utf-8"))
            for cpd_id, meta in raw_meta.items():
                if cpd_id in catalog:
                    continue
                merged_meta = dict(meta)
                if cpd_id in shard_overlay:
                    ov = shard_overlay[cpd_id]
                    if not merged_meta.get("smiles") and ov.get("smiles"):
                        merged_meta["smiles"] = ov["smiles"]
                    if not merged_meta.get("mol_path") and ov.get("mol_path"):
                        merged_meta["mol_path"] = ov["mol_path"]
                entry, err = build_entry_from_mol_file(cpd_id, merged_meta, extra_mol_dirs=extra_mol_dirs)
                if entry is not None:
                    catalog[cpd_id] = entry
                    added_phase_b += 1
                else:
                    skipped_generic.append({"id": cpd_id, "name": str(meta.get("name", cpd_id)), "reason": err or "unknown"})

        if CAZY_PATH.exists():
            cazy_data = json.loads(CAZY_PATH.read_text(encoding="utf-8"))
            seen_extra_cpds: Dict[str, str] = {}
            for enz in cazy_data.get("enzymes", []):
                for c_key, n_key in (
                    ("donor_cpd", "donor"),
                    ("acceptor_cpd", "acceptor"),
                    ("product_cpd", "product"),
                    ("cofactor_out_cpd", "cofactor_out"),
                ):
                    cid = enz.get(c_key)
                    cname = enz.get(n_key) or cid
                    if cid and cid not in catalog and cid not in seen_extra_cpds:
                        seen_extra_cpds[cid] = cname
            for pw_file in ("presets_featured.json", "d39_glycan_pathways.json", "atlas_pathways.json"):
                pw_path = DATA_DIR / pw_file
                if not pw_path.exists():
                    continue
                pw_data = json.loads(pw_path.read_text(encoding="utf-8"))
                for pw in pw_data.get("pathways", []):
                    for n in pw.get("nodes", []):
                        cid = n.get("cpd")
                        cname = (n.get("label") or cid or "").replace("\n", " ")
                        if cid and cid not in catalog and cid not in seen_extra_cpds:
                            seen_extra_cpds[cid] = cname
                    for e in pw.get("edges", []):
                        for cf in e.get("cofactors", []):
                            for lst in (cf.get("in", []), cf.get("out", [])):
                                for x in lst:
                                    cid = x.get("cpd")
                                    cname = x.get("label") or cid
                                    if cid and cid not in catalog and cid not in seen_extra_cpds:
                                        seen_extra_cpds[cid] = cname
            rxn_path = DATA_DIR / "d39_reactions.json"
            if rxn_path.exists():
                rxn_data = json.loads(rxn_path.read_text(encoding="utf-8"))
                for rxn in rxn_data.values():
                    for key in ("main_substrates", "main_products", "cofactors_in", "cofactors_out"):
                        for item in rxn.get(key, []) or []:
                            cid = item.get("id")
                            cname = item.get("name") or item.get("label") or cid
                            if cid and cid not in catalog and cid not in seen_extra_cpds:
                                seen_extra_cpds[cid] = cname
            if RAW_COMPOUNDS_PATH.exists():
                for sk in skipped_generic:
                    cid = sk["id"]
                    cname = sk["name"] or cid
                    if cid and cid not in catalog and cid not in seen_extra_cpds:
                        seen_extra_cpds[cid] = cname
            for cid, cname in seen_extra_cpds.items():
                # Emit clean vector label badge for unrepresented CAZy/pathway/reaction generic substrates or polymers
                short_txt = cname if len(cname) <= 24 else cid
                svg_g, w, h, _ = make_formula_text_svg(cid, short_txt, font_size=8.5)
                catalog[cid] = {
                    "id": cid,
                    "name": cname,
                    "short_label": cname if len(cname) <= 18 else cid,
                    "formula": "",
                    "charge_ph74": 0,
                    "smiles_ph74": None,
                    "svg_g": svg_g,
                    "viewBox": [0, 0, w, h],
                    "width": w,
                    "height": h,
                    "is_cofactor": False,
                    "compact_svg_g": None,
                    "compact_width": None,
                    "compact_height": None,
                    "snfg": SNFG_MAP.get(cid),
                    "source": "Generic-Label-Vector" if cid.startswith(("C", "CHEBI:")) else "CAZy-Label-Vector",
                }
                added_phase_b += 1

    stats = verify_catalog(catalog)
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(catalog, ensure_ascii=False, separators=(",", ":")), encoding="utf-8")

    print(json.dumps({
        "phase_a_count": phase_a_count,
        "phase_b_added": added_phase_b,
        "skipped_generic_count": len(skipped_generic),
        "skipped_generic_sample": skipped_generic[:15],
        "output_path": str(OUT_PATH),
        "size_bytes": OUT_PATH.stat().st_size,
        **stats,
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
