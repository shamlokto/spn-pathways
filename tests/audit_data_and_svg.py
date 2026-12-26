#!/usr/bin/env python3
"""Gate 1: Scientific, Data & Illustrator-SVG Audit for S. pneumoniae D39 Pathway Studio.

Usage:
    python3 tests/audit_data_and_svg.py [--svg-dir tests/output/exports] [--require-svgs]
"""
from __future__ import annotations

import argparse
import json
import os
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"

SVG_NS = "http://www.w3.org/2000/svg"
XLINK_NS = "http://www.w3.org/1999/xlink"

RESULTS: list[tuple[str, bool, str]] = []


def record(name: str, ok: bool, detail: str = "") -> None:
    RESULTS.append((name, ok, detail))
    status = "PASS" if ok else "FAIL"
    msg = f"[{status}] {name}"
    if detail:
        msg += f" — {detail}"
    print(msg)


def load_json(path: Path) -> Any:
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def strip_ns(tag: str) -> str:
    return tag.split("}", 1)[-1] if "}" in tag else tag


def extract_pathways(doc: Any) -> list[dict[str, Any]]:
    if isinstance(doc, dict) and isinstance(doc.get("pathways"), list):
        return doc["pathways"]
    if isinstance(doc, list):
        return doc
    return []


def check_genes() -> dict[str, Any]:
    path = DATA / "d39_genes.json"
    if not path.exists():
        record("d39_genes.json exists", False, f"Missing {path}")
        return {}
    genes = load_json(path)
    if not isinstance(genes, dict):
        record("d39_genes.json schema", False, "Expected dict keyed by spd_XXXX")
        return {}

    locus_pat = re.compile(r"^spd_\d{4}$")
    valid_loci = [k for k in genes if locus_pat.match(k)]
    record(
        "d39_genes.json locus count >= 1900",
        len(valid_loci) >= 1900,
        f"{len(valid_loci)} valid spd_XXXX loci (total keys: {len(genes)})",
    )

    required_fields = {
        "locus",
        "locus_upper",
        "gene",
        "display_protein",
        "product",
        "uniprot",
        "ec",
        "ko",
        "cazy",
        "reactions",
        "pathways",
        "compartment",
        "tm_helices",
        "signal_peptide",
        "transporter_type",
        "sources",
    }
    valid_compartments = {
        "cytoplasm",
        "membrane",
        "extracellular",
        "lipoprotein",
        "cell_wall",
        "unknown",
    }
    missing_field_loci = []
    bad_comp = []
    for k, v in genes.items():
        if not isinstance(v, dict):
            missing_field_loci.append(k)
            continue
        if not required_fields.issubset(v.keys()):
            missing_field_loci.append(k)
        if v.get("compartment") not in valid_compartments:
            bad_comp.append((k, v.get("compartment")))

    record(
        "d39_genes.json required fields & compartments",
        len(missing_field_loci) == 0 and len(bad_comp) == 0,
        f"missing_fields={len(missing_field_loci)}, bad_compartment={len(bad_comp)}",
    )

    # Confirm AckA, CdsA (verified spd_0244 in NC_008533.2), and all Fig. S13A/C loci
    expected_loci = {
        "spd_1853": ("ack", "acetate kinase"),
        "spd_0244": ("cds", "phosphatidate"),
        "spd_0290": ("pfkb", "carbohydrate kinase"),
        "spd_0377": ("lysC", "aspartokinase"),
        "spd_0900": ("asd", "aspartate"),
        "spd_1195": ("hom", "homoserine"),
        "spd_1406": ("metA", "homoserine"),
        "spd_1408": ("metA", "hypothetical"),
        "spd_1353": ("met", "cystathionine"),
        "spd_1352": ("met", "cystathionine"),
        "spd_0510": ("metE", "methionine"),
        "spd_1194": ("thrB", "homoserine"),
        "spd_1877": ("thrC", "threonine"),
        "spd_0409": ("ilvA", "threonine"),
        "spd_0404": ("ilv", "acetolactate"),
        "spd_0405": ("ilv", "acetolactate"),
        "spd_0406": ("ilvC", "ketol-acid"),
        "spd_1956": ("ilvD", "dihydroxy"),
        "spd_0749": ("ilvE", "branched-chain"),
        "spd_0901": ("dapA", "dihydrodipicolinate"),
        "spd_1387": ("dapB", "dihydrodipicolinate"),
        "spd_1923": ("dap", "tetrahydrodipicolinate"),
        "spd_0041": ("dap", "aminotransferase"),
        "spd_1922": ("dap", "deacetylase"),
        "spd_1775": ("lysA", "diaminopimelate"),
        "spd_1667": ("ami", "oligopeptide"),
        "spd_1668": ("ami", "oligopeptide"),
        "spd_1669": ("ami", "oligopeptide"),
        "spd_1670": ("ami", "oligopeptide"),
        "spd_1671": ("ami", "oligopeptide"),
        "spd_0411": ("lys", "lysine"),
        "spd_0412": ("lys", "lysine"),
        "spd_1098": ("gln", "glutamine"),
        "spd_1099": ("gln", "glutamine"),
        "spd_1158": ("gdhA", "glutamate"),
        "spd_0448": ("glnA", "glutamine"),
    }
    missing = [l for l in expected_loci if l not in genes]
    name_warnings = []
    for l, (gk, pk) in expected_loci.items():
        if l not in genes:
            continue
        g = genes[l]
        blob = " ".join(
            str(g.get(f, "") or "")
            for f in ("gene", "display_protein", "product")
        ).lower()
        if gk.lower() not in blob and pk.lower() not in blob:
            name_warnings.append(f"{l}({g.get('gene')}/{g.get('product')})")

    record(
        "d39_genes.json AckA, CdsA & Fig. S13A/C loci present",
        len(missing) == 0,
        f"missing={missing}" if missing else f"all {len(expected_loci)} present; name_notes={name_warnings[:6]}",
    )

    # Check AckA (spd_1853) and CdsA (spd_0244 verified; spd_0290 noted)
    acka = genes.get("spd_1853", {})
    cdsa = genes.get("spd_0244", {})
    acka_ok = "ack" in (acka.get("gene", "") + acka.get("display_protein", "") + acka.get("product", "")).lower() or "acetate kinase" in acka.get("product", "").lower()
    cdsa_ok = "cds" in (cdsa.get("gene", "") + cdsa.get("display_protein", "") + cdsa.get("product", "")).lower() or "phosphatidate" in cdsa.get("product", "").lower()
    record(
        "d39_genes.json AckA (spd_1853) & CdsA (spd_0244) naming",
        acka_ok and cdsa_ok,
        f"spd_1853={acka.get('gene')}/{acka.get('display_protein')}; spd_0244={cdsa.get('gene')}/{cdsa.get('display_protein')} (TM={cdsa.get('tm_helices')}); spd_0290={genes.get('spd_0290', {}).get('product')}",
    )

    tm_count = sum(1 for v in genes.values() if isinstance(v, dict) and (v.get("tm_helices") or 0) > 0)
    sp_count = sum(1 for v in genes.values() if isinstance(v, dict) and v.get("signal_peptide"))
    tx_count = sum(1 for v in genes.values() if isinstance(v, dict) and v.get("transporter_type"))
    record(
        "d39_genes.json UniProt TM/signal/transporter enrichment",
        tm_count >= 100 and sp_count >= 20 and tx_count >= 20,
        f"TM>0: {tm_count}, signal_peptide: {sp_count}, transporter_type: {tx_count}",
    )
    return genes


def check_cazy() -> dict[str, Any]:
    path = DATA / "d39_cazy.json"
    if not path.exists():
        record("d39_cazy.json exists", False, f"Missing {path}")
        return {}
    cazy = load_json(path)
    meta = cazy.get("meta", {})
    enzymes = cazy.get("enzymes", [])
    summary = cazy.get("family_summary", {})
    breakdown = cazy.get("family_breakdown", {})

    record(
        "d39_cazy.json structure & provenance meta",
        bool(meta.get("organism")) and bool(meta.get("cazy_web_status")) and len(enzymes) >= 40,
        f"{len(enzymes)} entries, web_status={meta.get('cazy_web_status')!r}",
    )

    # Catalytic vs pseudogene split
    catalytic = [e for e in enzymes if not e.get("pseudogene")]
    pseudogenes = [e for e in enzymes if e.get("pseudogene")]
    cps2p_entries = [
        e for e in enzymes
        if "cps2p" in str(e.get("gene", "")).lower()
        or "cps2p" in str(e.get("display_protein", "")).lower()
        or "cps2p" in str(e.get("notes", "")).lower()
    ]
    cps2p_pseudo = any(e.get("pseudogene") is True for e in cps2p_entries)
    cps2p_not_cat = not any(
        "cps2p" in str(e.get("gene", "")).lower() and not e.get("pseudogene")
        for e in enzymes
    )
    record(
        "d39_cazy.json cps2P flagged pseudogene: true (not catalytic)",
        cps2p_pseudo and cps2p_not_cat,
        f"cps2p_entries={len(cps2p_entries)}, total_pseudogenes={len(pseudogenes)}",
    )

    # Classes covered: GH, GT, PL, CE, CBM
    classes_present = set()
    mechanisms_present = set()
    for e in catalytic:
        for fam in e.get("families", []):
            if fam.get("class"):
                classes_present.add(fam["class"].upper())
            if fam.get("mechanism"):
                mechanisms_present.add(fam["mechanism"].lower())

    needed_classes = {"GH", "GT", "PL", "CE", "CBM"}
    missing_classes = needed_classes - classes_present
    record(
        "d39_cazy.json covers GH, GT, PL, CE, CBM",
        len(missing_classes) == 0,
        f"summary={summary}, present={sorted(classes_present)}, missing={sorted(missing_classes)}",
    )

    mech_blob = " | ".join(sorted(mechanisms_present))
    needed_mechs = ["retaining", "inverting", "lyase", "deacetylase"]
    missing_mechs = [m for m in needed_mechs if m not in mech_blob]
    record(
        "d39_cazy.json mechanism annotations (retaining/inverting/lyase/deacetylase)",
        len(missing_mechs) == 0,
        f"missing={missing_mechs}, sample_mechs={sorted(mechanisms_present)[:12]}",
    )

    rxn_count = sum(1 for e in catalytic if e.get("reactions"))
    record(
        "d39_cazy.json reactions populated",
        rxn_count >= len(catalytic) * 0.5 and rxn_count >= 25,
        f"{rxn_count}/{len(catalytic)} catalytic CAZymes have reactions; {len(breakdown)} families in breakdown",
    )
    return cazy


def check_reactions() -> dict[str, Any]:
    path = DATA / "d39_reactions.json"
    if not path.exists():
        record("d39_reactions.json exists", False, f"Missing {path}")
        return {}
    rxns = load_json(path)
    if not isinstance(rxns, dict):
        record("d39_reactions.json schema", False, "Expected dict keyed by reaction ID")
        return {}

    total = len(rxns)
    with_cof = sum(1 for r in rxns.values() if r.get("cofactors_in") or r.get("cofactors_out"))
    with_main = sum(1 for r in rxns.values() if r.get("main_substrates") and r.get("main_products"))
    sources: dict[str, int] = {}
    for r in rxns.values():
        s = str(r.get("source", "unknown"))
        sources[s] = sources.get(s, 0) + 1

    # Check currency cofactors aren't dominating main_substrates when alternatives exist
    currency = {"C00001", "C00002", "C00003", "C00004", "C00005", "C00006", "C00008", "C00009", "C00013", "C00080"}
    leaked = []
    for rid, r in rxns.items():
        ms = [m.get("id") for m in r.get("main_substrates", [])]
        mp = [m.get("id") for m in r.get("main_products", [])]
        # Only flag if ATP/ADP or NAD/NADH leaked into main AND there are also non-currency species
        if any(x in {"C00002", "C00008", "C00003", "C00004", "C00005", "C00006"} for x in ms + mp):
            if len(ms) > 1 or len(mp) > 1:
                leaked.append(rid)

    record(
        "d39_reactions.json count & sources",
        total >= 400,
        f"total={total}, with_main_pair={with_main}, with_cofactors={with_cof}, sources={sources}",
    )
    record(
        "d39_reactions.json main vs cofactor separation",
        len(leaked) <= max(10, int(total * 0.03)),
        f"potential_currency_leaks={len(leaked)} ({leaked[:5]})",
    )
    return rxns


def collect_pathway_refs(pathways: list[dict[str, Any]]) -> tuple[set[str], set[str]]:
    cpds: set[str] = set()
    loci: set[str] = set()
    locus_pat = re.compile(r"spd_\d{4}", re.I)

    for pw in pathways:
        for n in pw.get("nodes", []):
            if n.get("cpd"):
                cpds.add(n["cpd"])
        for tx in pw.get("transporters", []):
            if tx.get("locus"):
                for m in locus_pat.findall(str(tx["locus"])):
                    loci.add(m.lower())
        for e in pw.get("edges", []):
            for enz in e.get("enzymes", []):
                loc = enz.get("locus")
                if loc:
                    for m in locus_pat.findall(str(loc)):
                        loci.add(m.lower())
            for cf in e.get("cofactors", []):
                for side in ("in", "out"):
                    for item in cf.get(side, []):
                        if item.get("cpd"):
                            cpds.add(item["cpd"])
            for st in e.get("elementarySteps", []):
                for f in ("substrateCpd", "productCpd"):
                    if st.get(f):
                        cpds.add(st[f])
                for side in ("cofactorsIn", "cofactorsOut"):
                    for item in st.get(side, []):
                        if item.get("cpd"):
                            cpds.add(item["cpd"])
    return cpds, loci


def check_pathways(genes: dict[str, Any]) -> set[str]:
    all_cpds: set[str] = set()

    expected_featured = {
        "fig_s13a",
        "fig_s13c",
        "pyruvate_acetate_acka",
        "phospholipid_cdsa",
        "central_glycolysis_ppp",
    }
    expected_cazy = {
        "cazy_cps2",
        "cazy_pg",
        "cazy_ta",
        "cazy_mucin",
        "cazy_glycogen",
    }

    for fname, min_count, required_ids in (
        ("presets_featured.json", 5, expected_featured),
        ("d39_glycan_pathways.json", 5, expected_cazy),
        ("atlas_pathways.json", 10, set()),
    ):
        path = DATA / fname
        if not path.exists():
            record(f"{fname} exists", False, f"Missing {path}")
            continue
        doc = load_json(path)
        pws = extract_pathways(doc)
        ids = {p.get("id") for p in pws}
        missing_ids = sorted(required_ids - ids)
        cpds, loci = collect_pathway_refs(pws)
        all_cpds |= cpds
        unknown_loci = sorted(l for l in loci if genes and l not in genes)
        record(
            f"{fname} pathways & locus verification",
            len(pws) >= min_count and len(missing_ids) == 0 and len(unknown_loci) == 0,
            f"pathways={len(pws)}, cpd_refs={len(cpds)}, loci_refs={len(loci)}, missing_ids={missing_ids}, unknown_loci={unknown_loci[:8]}",
        )

        # Extra check for Fig. S13A cofactors & elementarySteps
        if fname == "presets_featured.json":
            s13a = next((p for p in pws if p.get("id") == "fig_s13a"), None)
            if s13a:
                cof_edges = sum(1 for e in s13a.get("edges", []) if e.get("cofactors"))
                exp_edges = sum(1 for e in s13a.get("edges", []) if e.get("elementarySteps"))
                record(
                    "fig_s13a has cofactors & expandable elementarySteps",
                    cof_edges >= 5 and exp_edges >= 4,
                    f"cofactor_edges={cof_edges}, expandable_edges={exp_edges}",
                )
    return all_cpds


def is_monochrome_color(val: str | None) -> bool:
    if not val:
        return True
    v = val.strip().lower()
    if v in {"none", "transparent", "#000", "#000000", "black", "rgb(0,0,0)", "rgb(0, 0, 0)", "currentcolor", "#fff", "#ffffff", "white", "rgb(255,255,255)", "rgb(255, 255, 255)"}:
        return True
    return False


def check_chem_structures(referenced_cpds: set[str]) -> None:
    path = DATA / "chem_structures.json"
    if not path.exists():
        record("chem_structures.json exists", False, f"Missing {path}")
        return
    chems = load_json(path)
    if not isinstance(chems, dict):
        record("chem_structures.json schema", False, "Expected dict keyed by compound ID")
        return

    missing = sorted(c for c in referenced_cpds if c not in chems)
    record(
        "chem_structures.json covers 100% of referenced compound IDs",
        len(missing) == 0,
        f"covered={len(referenced_cpds) - len(missing)}/{len(referenced_cpds)}, total_entries={len(chems)}, missing={missing[:25]}",
    )

    xml_errors = []
    white_bg_rects = []
    non_mono = []
    freetype_glyphs = []
    bad_font = []
    missing_text_hetero = []
    compact_errors = []

    hetero_re = re.compile(r"[NOPSF]|Cl|Br")

    def inspect_svg_g(cid: str, frag: str, smiles: str | None, is_compact: bool = False) -> None:
        wrapped = f'<svg xmlns="{SVG_NS}">{frag}</svg>'
        try:
            root = ET.fromstring(wrapped)
        except ET.ParseError as exc:
            (compact_errors if is_compact else xml_errors).append(f"{cid}: {exc}")
            return
        if is_compact:
            return

        has_text = False
        has_atom_path = False
        for el in root.iter():
            tag = strip_ns(el.tag)
            style = el.attrib.get("style", "")
            style_map = {}
            for part in style.split(";"):
                if ":" in part:
                    k, v = part.split(":", 1)
                    style_map[k.strip().lower()] = v.strip()

            cls = el.attrib.get("class", "")
            if tag == "rect":
                fill = el.attrib.get("fill") or style_map.get("fill", "")
                if fill.lower() in {"#fff", "#ffffff", "white", "rgb(255,255,255)", "rgb(255, 255, 255)"}:
                    white_bg_rects.append(cid)

            if tag == "path" and re.search(r"\batom-\d+\b", cls) and not re.search(r"\bbond-\d+\b", cls):
                d = el.attrib.get("d", "")
                fill = (el.attrib.get("fill") or style_map.get("fill", "")).lower()
                # FreeType atom glyphs are filled black paths with class="atom-N" (excluding bond-M stereochemical wedges)
                if fill in {"#000", "#000000", "black"} and len(d) > 15:
                    has_atom_path = True

            if tag == "text":
                has_text = True
                ff = el.attrib.get("font-family") or style_map.get("font-family", "")
                if ff and "myriad" not in ff.lower() and "arial" not in ff.lower():
                    bad_font.append((cid, ff))

            # Color check (stroke / fill)
            for attr in ("stroke", "fill"):
                cval = el.attrib.get(attr) or style_map.get(attr)
                if cval and not is_monochrome_color(cval):
                    # Allow only rare subtle gray if any? Flag non-monochrome
                    non_mono.append((cid, attr, cval))

        if has_atom_path:
            freetype_glyphs.append(cid)
        if smiles and hetero_re.search(smiles) and not has_text:
            missing_text_hetero.append(cid)

    for cid, entry in chems.items():
        frag = entry.get("svg_g")
        if not frag:
            xml_errors.append(f"{cid}: missing svg_g")
            continue
        inspect_svg_g(cid, frag, entry.get("smiles_ph74"))
        if entry.get("compact_svg_g"):
            inspect_svg_g(cid, entry["compact_svg_g"], None, is_compact=True)

    record(
        "chem_structures.json valid XML svg_g & compact_svg_g",
        len(xml_errors) == 0 and len(compact_errors) == 0,
        f"xml_errors={len(xml_errors)} {xml_errors[:5]}, compact_errors={len(compact_errors)}",
    )
    record(
        "chem_structures.json transparent (no white bg <rect>) & monochrome #000000",
        len(white_bg_rects) == 0 and len(non_mono) == 0,
        f"white_bg={len(white_bg_rects)} {white_bg_rects[:5]}, non_mono={len(non_mono)} {non_mono[:5]}",
    )
    record(
        "chem_structures.json ZERO FreeType glyph-outline <path>s",
        len(freetype_glyphs) == 0 and len(missing_text_hetero) == 0,
        f"freetype_glyph_paths={len(freetype_glyphs)} {freetype_glyphs[:8]}, hetero_no_text={len(missing_text_hetero)} {missing_text_hetero[:8]}",
    )
    record(
        "chem_structures.json live <text> font-family",
        len(bad_font) == 0,
        f"bad_font={len(bad_font)} {bad_font[:5]}",
    )

    # pH 7.4 physiological ionization check on key amino acids
    aa_ids = ["C00049", "C00047", "C00188", "C00073", "C00407", "C00263", "C00025", "C00064", "C00666", "C00680"]
    bad_aa = []
    checked_aa = 0
    for aid in aa_ids:
        if aid not in chems:
            bad_aa.append(f"{aid}:missing")
            continue
        checked_aa += 1
        sm = chems[aid].get("smiles_ph74") or ""
        svg = chems[aid].get("svg_g") or ""
        has_nh3p = "[NH3+]" in sm
        has_om = "[O-]" in sm
        # Check rendered live text shows N and O with charge indicator
        text_content = "".join(ET.fromstring(f'<svg xmlns="{SVG_NS}">{svg}</svg>').itertext())
        if not (has_nh3p and has_om and ("+" in text_content or "NH" in text_content) and ("-" in text_content or "−" in text_content)):
            bad_aa.append(f"{aid}(sm={sm}, txt={text_content!r})")

    record(
        "chem_structures.json amino acids pH 7.4 charges (NH3+ / O-)",
        len(bad_aa) == 0 and checked_aa == len(aa_ids),
        f"checked={checked_aa}/{len(aa_ids)}, issues={bad_aa[:6]}",
    )


def has_italic_ancestor(parent_map: dict[ET.Element, ET.Element], el: ET.Element) -> bool:
    cur: ET.Element | None = el
    while cur is not None:
        fs = (cur.attrib.get("font-style") or "").lower()
        style = (cur.attrib.get("style") or "").lower()
        if fs == "italic" or "font-style:italic" in style or "font-style: italic" in style:
            return True
        cur = parent_map.get(cur)
    return False


def audit_single_svg(svg_path: Path) -> None:
    raw = svg_path.read_text(encoding="utf-8")
    try:
        root = ET.fromstring(raw)
    except ET.ParseError as exc:
        record(f"SVG {svg_path.name} valid XML", False, str(exc))
        return

    parent_map = {child: parent for parent in root.iter() for child in parent}
    g_ids = {el.attrib["id"] for el in root.iter() if strip_ns(el.tag) == "g" and "id" in el.attrib}

    required_layers = {
        "background_compartments",
        "membrane_bilayer",
        "regions",
        "transporters",
        "reaction_arrows",
        "cofactor_arcs",
        "chem_structures",
        "cofactor_structures",
        "labels_and_annotations",
    }
    missing_layers = sorted(required_layers - g_ids)
    has_overlays = "editor_overlays" in g_ids
    has_raster = any(strip_ns(el.tag) == "image" for el in root.iter())

    # Check every spd_XXXX text node is italic
    spd_pat = re.compile(r"spd_\d{4}", re.I)
    non_italic_spd = []
    total_spd = 0
    for el in root.iter():
        tag = strip_ns(el.tag)
        if tag in {"text", "tspan"} and el.text and spd_pat.search(el.text):
            total_spd += len(spd_pat.findall(el.text))
            if not has_italic_ancestor(parent_map, el):
                non_italic_spd.append(el.text.strip())

    # Simple exact/near-duplicate collision check on top-level <text> elements in labels_and_annotations
    collisions = []
    label_layer = next((el for el in root.iter() if strip_ns(el.tag) == "g" and el.attrib.get("id") == "labels_and_annotations"), None)
    if label_layer is not None:
        boxes: list[tuple[str, float, float, float, float]] = []
        for el in label_layer.iter():
            if strip_ns(el.tag) == "text":
                txt = "".join(el.itertext()).strip()
                if not txt:
                    continue
                try:
                    x = float(el.attrib.get("x", "nan"))
                    y = float(el.attrib.get("y", "nan"))
                    fs = float(str(el.attrib.get("font-size", "11")).replace("px", "").replace("pt", ""))
                except ValueError:
                    continue
                if not (x == x and y == y):
                    continue
                w = max(14.0, len(txt) * fs * 0.48)
                h = fs * 0.95
                anchor = el.attrib.get("text-anchor", "start")
                x0 = x - w / 2 if anchor == "middle" else (x - w if anchor == "end" else x)
                boxes.append((txt, x0, y - h, x0 + w, y))
        for i in range(len(boxes)):
            t1, a1, b1, c1, d1 = boxes[i]
            for j in range(i + 1, len(boxes)):
                t2, a2, b2, c2, d2 = boxes[j]
                ix = max(0.0, min(c1, c2) - max(a1, a2))
                iy = max(0.0, min(d1, d2) - max(b1, b2))
                if ix > 6 and iy > 4:
                    collisions.append((t1[:20], t2[:20], round(ix, 1), round(iy, 1)))

    ok = (
        len(missing_layers) == 0
        and not has_overlays
        and not has_raster
        and len(non_italic_spd) == 0
    )
    record(
        f"SVG {svg_path.name} Illustrator layers, italics & no overlays",
        ok,
        f"missing_layers={missing_layers}, has_overlays={has_overlays}, raster_images={has_raster}, spd_tags={total_spd}, non_italic_spd={non_italic_spd[:5]}, approx_label_overlaps={len(collisions)} {collisions[:4]}",
    )


def check_db_reconciliation() -> None:
    path = DATA / "d39_db_reconciliation.json"
    if not path.exists():
        record("d39_db_reconciliation.json exists", False, f"Missing {path}")
        return
    rec = load_json(path)
    adjudications = rec.get("literature_adjudications") or rec.get("adjudications") or []
    summary = rec.get("database_counts") or rec.get("summary") or {}
    record(
        "d39_db_reconciliation.json present with literature adjudications",
        len(adjudications) >= 8 and bool(summary),
        f"adjudications={len(adjudications)}, summary_keys={list(summary.keys())[:8]}",
    )


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--svg-dir", default=str(ROOT / "tests" / "output" / "exports"))
    parser.add_argument("--require-svgs", action="store_true")
    args = parser.parse_args()

    print("=== Gate 1: Scientific, Data & Illustrator-SVG Audit ===")
    genes = check_genes()
    check_cazy()
    check_reactions()
    ref_cpds = check_pathways(genes)
    check_chem_structures(ref_cpds)
    check_db_reconciliation()

    svg_dir = Path(args.svg_dir)
    svgs = sorted(svg_dir.glob("*.svg")) if svg_dir.exists() else []
    if svgs:
        for s in svgs:
            audit_single_svg(s)
    elif args.require_svgs:
        record("Exported SVGs present", False, f"No *.svg found in {svg_dir}")
    else:
        print(f"[INFO] No exported SVGs found yet in {svg_dir}; pass --require-svgs after E2E run.")

    passed = sum(1 for _, ok, _ in RESULTS if ok)
    failed = sum(1 for _, ok, _ in RESULTS if not ok)
    print(f"\n=== SUMMARY: {passed} PASS, {failed} FAIL ===")
    if failed == 0:
        print("AUDIT PASS")
        return 0
    print("AUDIT FAIL")
    return 1


if __name__ == "__main__":
    sys.exit(main())
