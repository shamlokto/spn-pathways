# *Streptococcus pneumoniae* D39 Pathway Studio

Interactive, publication-grade metabolic pathway viewer, editor, and Adobe Illustrator SVG 1.1 exporter for *Streptococcus pneumoniae* D39 (CP000410 / NC_008533.2 / UP000001452). Designed directly around the visual language of **Fig. S13A** and **Fig. S13C** with editable vector typography, repeating phospholipid bilayers, multi-subunit transporter cartoons, CAZy glycobiology annotations, and artistic curved cofactor side-arcs.

## Quick start

Run locally with the zero-dependency Python server (enables vector PDF export and on-demand SMILES depiction):

```bash
python3 serve.py
```

Open `http://127.0.0.1:8795/` in your browser. Pass `--port 9000` to use another port.

The app also runs as a purely static site (for example, on GitHub Pages) with zero backend required. When served statically:
- **Export PDF** falls back cleanly to the browser print stylesheet (`window.print()`).
- **Custom SMILES** displays a message indicating that `serve.py` is required for local RDKit depiction.

## Key features

- **Publication SVG 1.1 rendering**: Semantic `<g id="...">` layers (`background_compartments`, `membrane_bilayer`, `regions`, `transporters`, `reaction_arrows`, `cofactor_arcs`, `chem_structures`, `cofactor_structures`, `labels_and_annotations`). Exports strip `editor_overlays`, preserve live `<text>` and `<tspan font-style="italic">` for all *spd_XXXX* locus tags, *no homolog* labels, and species names, and contain zero rasterized elements.
- **Artistic curved cofactor side-arcs**: Switch between **Minimal** (**Fig. S13A** style), **Curved** (tangent-continuous cubic-Bezier arcs with typographic labels such as ATP ↷ ADP), **Structures** (compact or full-atom pH 7.4 2D cofactor depictions positioned along the outward normal), or per-arrow overrides in the right inspector.
- **Interactive canvas editor**: Pan/zoom, snap-to-grid, undo/redo (`Cmd+Z` / `Cmd+Shift+Z`), direct dragging of metabolite nodes, label offsets, region boxes (with corner resize), transporters along the bilayer, annotation headers, orthogonal/Bezier curve handles, and cofactor arc offsets (double-click a diamond handle to flip side).
- **Multi-step expansion**: Expand lumped reaction arrows (such as `Aspartokinase 3` / `Asd` or `MetA`–`MetE` in **Fig. S13A**) inline into elementary steps with intermediates and individual cofactors, or collapse them back with one click.
- **7-database literature reconciliation**: Unifies **1,485** *S. pneumoniae* D39 reactions across KEGG (`1,349`), Rhea/UniProt (`689`), *iDS372* (`424`), ModelSEED/BV-BRC (`1,255`), MetaCyc/BioCyc (`881`), PneumoBrowse D39V (`SPV_XXXX`, `2,053` mapped loci), and CAZy (`73` entries, `188` reactions), with 11 citation-backed adjudications (42 live-verified PMIDs/DOIs), 17 rejected spurious/redundant KEGG map artifacts, and 348 TCDB-classified transporters in the **Databases** tab.
- **61 pathways across 7 biological chapters**: Core & salvage (**Fig. S13A**, **Fig. S13C**, *AckA* pyruvate–acetate, *CdsA* phospholipid synthesis, glycolysis/PPP), 5 CAZy glycobiology pathways, 5 bespoke D39 systems (*FASII*, mevalonate/*Und-PP*, PTS import, ABC import, redox/reverse F₁F₀-ATPase), and 46 filtered KEGG D39 maps — laid out in widescreen landscape columns with multi-port distribution, A\* obstacle-avoiding orthogonal routing, and live occupancy-solved label/cofactor placement (**1,415** live-text 2D chemical structures, **0** geometric overlaps).
- **Custom builder & tracer**: Search any *S. pneumoniae* D39 gene (*spd_0001*–*spd_2069*, *SPV_XXXX*, *sprXXXX*, *ackA*/*spd_1853*, *cdsA*/*spd_0244*, *cps2E*/*spd_0319*, *nanA*), EC number, CAZy family, BiGG/MetaCyc/Rhea ID, or metabolite to drop reactions onto the canvas, or trace the shortest metabolic path between two metabolites via BFS (filtering currency cofactors).

## Export formats

- **SVG** (Adobe Illustrator-editable SVG 1.1)
- **PDF** (vector via headless Google Chrome on `POST /api/export-pdf`, or browser Print fallback)
- **PNG** (600 DPI offscreen canvas rasterization)
- **JSON** (lossless save/load of editable pathway documents)

## Local API endpoints (`serve.py`)

- `GET /api/health` — reports local PDF and RDKit availability.
- `POST /api/export-pdf` — converts clean SVG 1.1 XML into exact-dimension vector PDF via headless Chrome (`shell=False`).
- `POST /api/depict-smiles` — invokes RDKit via `scripts/build_chem_svgs.py --single-smiles` to depict custom molecules at physiological pH 7.4 (`shell=False`).

## Data provenance & nomenclature notes

- *S. pneumoniae* D39 gene annotations, reactions, and pathway mappings combine KEGG (`spd`), UniProt (`UP000001452`), Rhea, and CAZy records. See `data/d39_cazy.json` and `.licenses/ATTRIBUTION_AND_LICENSES.txt` for source details and licensing.
- Chemical 2D depictions are generated with RDKit in monochrome ACS 1996 mode (`noFreetype=True`, live SVG `<text>` atoms, pH 7.4 protonation states).
- Pseudogenes and non-catalytic remnants (such as *cps2P*) are flagged explicitly rather than presented as active enzymes.
- In **Fig. S13A**, the published label `DapL` (*spd_1922*) is preserved with factual provenance noting its genome annotation in the right inspector.
- Keyboard shortcuts: `Delete`/`Backspace` removes the selected element, `Escape` deselects, `Cmd+Z` / `Cmd+Shift+Z` undo/redo, `Cmd+0` fits the canvas to the viewport.
