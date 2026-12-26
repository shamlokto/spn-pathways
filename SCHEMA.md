# Shared Data & Schema Contracts — *Streptococcus pneumoniae* D39 Pathway Studio

All workers MUST conform strictly to these JSON schemas so modules integrate cleanly without guessing field names.

---

## 1. `data/d39_genes.json`
Map keyed by lowercase D39 ordered locus tag (`"spd_0001"` .. `"spd_2069"`):
```json
{
  "spd_0377": {
    "locus": "spd_0377",
    "locus_upper": "SPD_0377",
    "gene": "lysC",
    "display_protein": "Aspartokinase 3",
    "product": "Aspartokinase",
    "uniprot": "A0A0H2Z...",
    "ec": ["2.7.2.4"],
    "ko": ["K00928"],
    "cazy": [],
    "reactions": ["R00480"],
    "pathways": ["spd00260", "spd00270", "spd00300"],
    "compartment": "cytoplasm",
    "tm_helices": 0,
    "signal_peptide": false,
    "transporter_type": null,
    "sources": ["KEGG", "UniProt"]
  }
}
```
- `compartment`: `"cytoplasm"` | `"membrane"` | `"extracellular"` | `"lipoprotein"` | `"cell_wall"` | `"unknown"`.
- `cazy`: array of objects `{ "family": "GT2", "class": "GT", "mechanism": "inverting", "fold": "GT-A" }` (empty array if not a CAZyme).

---

## 2. `data/d39_cazy.json`
```json
{
  "meta": {
    "organism": "Streptococcus pneumoniae D39",
    "strain_accessions": ["CP000410", "NC_008533.2", "UP000001452"],
    "sources": ["..."],
    "generated_at": "2026-12-25",
    "cazy_web_status": "..."
  },
  "enzymes": [
    {
      "locus": "spd_0315",
      "gene": "cps2E",
      "display_protein": "Cps2E",
      "uniprot": "A0A0H2Z...",
      "families": [
        { "family": "GT2", "class": "GT", "mechanism": "inverting", "fold": "GT-A" }
      ],
      "ec": ["2.7.8.-"],
      "reactions": ["RHEA:...", "CAZY_RXN_..."],
      "rhea_equations": ["..."],
      "donor": "UDP-D-glucose",
      "donor_cpd": "C00029",
      "acceptor": "Und-P",
      "acceptor_cpd": "UND_P",
      "product": "Und-PP-Glc",
      "product_cpd": "UND_PP_GLC",
      "cofactor_out": "UMP",
      "cofactor_out_cpd": "C00105",
      "substrate_class": "CPS / glycosyltransferase",
      "notes": "Initiating polyprenyl-phosphate glucosyltransferase"
    }
  ],
  "family_summary": {
    "GH": 0,
    "GT": 0,
    "PL": 0,
    "CE": 0,
    "AA": 0,
    "CBM": 0
  },
  "family_breakdown": {
    "GT2": { "class": "GT", "count": 0, "mechanism": "inverting", "fold": "GT-A", "loci": [] }
  }
}
```
- Note: `d39_cazy.json` also covers pseudogenes/remnants clearly flagged with `"pseudogene": true` where applicable (e.g., *cps2P* noted separately rather than claimed catalytic).

---

## 3. `data/d39_reactions.json`
Map keyed by reaction ID (`"R00480"` for KEGG, `"CAZY_..."` / `"RHEA:..."` for CAZy/Rhea-only):
```json
{
  "R00480": {
    "id": "R00480",
    "name": "ATP:L-aspartate 4-phosphotransferase",
    "ec": ["2.7.2.4"],
    "genes": ["spd_0377"],
    "cazy_family": null,
    "cazy_mechanism": null,
    "reversible": false,
    "main_substrates": [
      { "id": "C00049", "name": "L-aspartate", "stoich": 1 }
    ],
    "main_products": [
      { "id": "C03082", "name": "4-phospho-L-aspartate", "stoich": 1 }
    ],
    "cofactors_in": [
      { "id": "C00002", "label": "ATP", "stoich": 1 }
    ],
    "cofactors_out": [
      { "id": "C00008", "label": "ADP", "stoich": 1 }
    ],
    "pathways": ["spd00260", "spd00270", "spd00300"],
    "equation_text": "ATP + L-aspartate <=> ADP + 4-phospho-L-aspartate",
    "source": "KEGG"
  }
}
```

---

## 4. `data/raw/compounds_meta.json` (produced by `harvester-kegg`, augmented by `harvester-cazy`)
Map keyed by compound ID (`"C00049"`, `"CHEBI:..."`, or custom key):
```json
{
  "C00049": {
    "id": "C00049",
    "name": "L-aspartate",
    "names": ["L-Aspartate", "L-Aspartic acid"],
    "formula": "C4H7NO4",
    "mol_path": "data/raw/kegg/mol/C00049.mol",
    "smiles": "N[C@@H](CC(=O)O)C(=O)O",
    "chebi": "CHEBI:29991",
    "is_cofactor": false,
    "source": "KEGG"
  }
}
```

---

## 5. `data/chem_structures.json` (produced by `chem-depictor`)
Map keyed by compound ID (`"C00049"`, `"POLY_OLIGOPEPTIDE"`, `"UND_P"`, etc.):
```json
{
  "C00049": {
    "id": "C00049",
    "name": "L-aspartate",
    "short_label": "L-Asp",
    "formula": "C4H6NO4-",
    "charge_ph74": -1,
    "smiles_ph74": "[NH3+][C@@H](CC(=O)[O-])C(=O)[O-]",
    "svg_g": "<g class=\"chem-mol\" data-cpd=\"C00049\">...</g>",
    "viewBox": [0, 0, 110, 74],
    "width": 110,
    "height": 74,
    "is_cofactor": false,
    "compact_svg_g": null,
    "compact_width": null,
    "compact_height": null,
    "snfg": null,
    "source": "RDKit-ACS1996-pH7.4"
  }
}
```
### Mandatory SVG invariants inside `svg_g`:
- Produced by `rdMolDraw2D.MolDraw2DSVG(w, h, -1, -1, True)` (`noFreetype=True` mandatory!) — ZERO FreeType `<path>` glyph outlines for atom labels; 100% live SVG `<text>` / `<tspan>`.
- Monochrome `#000000` bonds and atom text (`useBWAtomPalette()`, `SetACS1996Mode()`).
- Transparent background (NO opaque white background `<rect>`).
- `font-family="Myriad Pro, Arial, Helvetica, sans-serif"`.
- Clean `<g class="chem-mol" data-cpd="...">` wrapper with `width`/`height` reflecting tight cropped `viewBox` (`[minX, minY, w, h]`).
- For bulky cofactors (`ATP`, `ADP`, `AMP`, `UTP`, `UDP`, `UMP`, `CTP`, `CDP`, `GTP`, `GDP`, `dTDP`, `NAD+`, `NADH`, `NADP+`, `NADPH`, `FAD`, `FADH2`, `Acetyl-CoA`, `Succinyl-CoA`, `Malonyl-CoA`, `CoA-SH`, `SAM`, `SAH`, `THF`, `DHF`, `5,10-CH2-THF`, `5-CH3-THF`, `PLP`), include `"is_cofactor": true` and optionally a simplified `"compact_svg_g"` (e.g., `Adenosine-PPP`) so the user can toggle compact vs full-atom cofactor structures!

---

## 6. Unified Canvas Pathway Document (`data/presets_featured.json`, `data/d39_glycan_pathways.json`, `data/atlas_pathways.json`, and user `.json` saves)
Each file stores a JSON object `{ "pathways": [ ... ] }` (or array) where every pathway conforms to:
```json
{
  "id": "fig_s13a",
  "title": "Aspartate-Family De Novo Biosynthesis & Salvage (Fig. S13A)",
  "shortTitle": "Fig. S13A · Aspartate family",
  "category": "featured",
  "description": "...",
  "canvas": {
    "width": 1100,
    "height": 760,
    "showMembrane": true,
    "membraneY": 165,
    "membraneHeight": 46,
    "extracellularLabel": "Extracellular",
    "cytoplasmLabel": "Cytoplasm"
  },
  "regions": [
    {
      "id": "reg_acdap",
      "type": "subpathway",
      "label": "acetyl-DAP pathway",
      "x": 330,
      "y": 555,
      "w": 430,
      "h": 145,
      "fill": "#E9E9FC",
      "labelColor": "#000000"
    }
  ],
  "transporters": [
    {
      "id": "tx_ami",
      "archetype": "abc_5sub",
      "label": "AmiACDEF",
      "locus": "spd_1667-1671",
      "x": 610,
      "labelSide": "left",
      "subunits": [
        { "id": "A", "fill": "#00A65F", "textColor": "#000000" },
        { "id": "C", "fill": "#2AB9E7", "textColor": "#000000" },
        { "id": "D", "fill": "#B88E62", "textColor": "#000000" },
        { "id": "E", "fill": "#F6AA2B", "textColor": "#000000" },
        { "id": "F", "fill": "#EC3780", "textColor": "#000000" }
      ]
    }
  ],
  "nodes": [
    {
      "id": "n_asp",
      "cpd": "C00049",
      "label": "L-aspartate",
      "showLabel": true,
      "labelPos": "top",
      "labelOffset": { "dx": 0, "dy": 0 },
      "highlightBox": "#E7F2EC",
      "boxPad": { "x": 14, "y": 10 },
      "x": 185,
      "y": 320,
      "scale": 1.0,
      "showStructure": true,
      "renderMode": "chem"
    }
  ],
  "edges": [
    {
      "id": "e_ask_asd",
      "from": "n_asp",
      "to": "n_asa",
      "fromAnchor": "bottom",
      "toAnchor": "top",
      "regime": "denovo",
      "color": "#F3352F",
      "dashed": false,
      "inhibition": false,
      "routing": "orthogonal",
      "cornerRadius": 14,
      "waypoints": [],
      "curveOffset": { "dx": 0, "dy": 0 },
      "midArrowheads": [0.48],
      "enzymes": [
        { "protein": "Aspartokinase 3", "locus": "spd_0377", "reactionId": "R00480", "cazy": null, "note": null },
        { "protein": "Asd", "locus": "spd_0900", "reactionId": "R02291", "cazy": null, "note": null }
      ],
      "labelLayout": "tandem_right",
      "labelOffset": { "dx": 10, "dy": 0 },
      "cofactors": [
        {
          "id": "cf_1",
          "stepIndex": 0,
          "in": [{ "cpd": "C00002", "label": "ATP" }],
          "out": [{ "cpd": "C00008", "label": "ADP" }],
          "side": "left",
          "t": 0.28,
          "arcSpan": 0.16,
          "arcDepth": 36,
          "offset": { "dx": 0, "dy": 0 },
          "displayOverride": null
        }
      ],
      "elementarySteps": [
        {
          "protein": "Aspartokinase 3",
          "locus": "spd_0377",
          "reactionId": "R00480",
          "substrateCpd": "C00049",
          "productCpd": "C03082",
          "productLabel": "4-phospho-L-aspartate",
          "cofactorsIn": [{ "cpd": "C00002", "label": "ATP" }],
          "cofactorsOut": [{ "cpd": "C00008", "label": "ADP" }]
        }
      ]
    }
  ],
  "annotations": [
    {
      "id": "hdr_denovo",
      "text": "De novo\nPathway",
      "x": 255,
      "y": 250,
      "color": "#F3352F",
      "fontWeight": "700",
      "fontSize": 15,
      "align": "left"
    }
  ]
}
```
- `category`: `"featured"` | `"cazy"` | `"kegg"` | `"custom"`.
- `transporter.archetype`: `"abc_5sub"` | `"abc_fused"` | `"unknown"` | `"pts"` | `"mfs"`.
- `edge.regime`: `"denovo"` (`#F3352F`) | `"salvage"` (`#00BCF2`) | `"neutral"` (`#231F20`) | `"inhibition"` (`#BF1E2D`).
- `edge.routing`: `"straight"` | `"orthogonal"` | `"bezier"`.
- `edge.labelLayout`: `"auto"` | `"inline"` | `"stacked"` | `"tandem_right"` | `"tandem_left"` | `"tandem_above"` | `"tandem_below"` | `"staggered_right"` | `"above"` | `"below"`.
- `node.renderMode`: `"chem"` | `"snfg"` | `"label_only"`.

---

## 7. Exact `Figure_S13.ai` Visual Constants
- Font stack: `'Myriad Pro', 'MyriadPro-Regular', Arial, Helvetica, sans-serif`
- Extracellular wash: vertical linear gradient `#EEF6F3` → `#FFFFFF`
- Cytoplasm wash: vertical linear gradient `#E8F3FC` → `#FAFCFE`
- Phospholipid bilayer: head fill `#D8DCD5`, head stroke `#7D8278` (`0.6 pt`), tail stroke `#8C9087` (`0.65 pt`), overall band height `46 px`
- Milestone / end-product sage card: `#E7F2EC` (no stroke)
- Sub-pathway region box: `#E9E9FC` (no stroke)
- De novo arrow & header: `#F3352F`
- Salvage arrow & header: `#00BCF2`
- Metabolite label green: `#00A256`
- Enzyme protein text: `#000000` upright; locus tag: `#000000` `<tspan font-style="italic">(spd_XXXX)</tspan>`
- Structure ink: `#000000` (`0.6–0.75 pt` bonds, transparent fill, live `<text>` atoms)
- `AmiACDEF` subunits: `A` `#00A65F`, `C` `#2AB9E7`, `D` `#B88E62`, `E` `#F6AA2B`, `F` `#EC3780`
- `LysXY` subunits: `LysX` `#007CED`, `Y`/`Y` `#00A65F`
- `GlnPQ` subunits: `GlnP` `#C89CEB`, `Q`/`Q` `#2A8CE8`
- Unknown transporter `?`: `#B88E62` dashed outline
