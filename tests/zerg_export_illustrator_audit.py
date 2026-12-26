#!/usr/bin/env python3
"""Zerg Export & Illustrator SVG/PDF/PNG/JSON/SMILES Audit for S. pneumoniae D39 Pathway Studio.

Usage:
    /Users/shamlokto/.local/bin/uv run --offline --with playwright python tests/zerg_export_illustrator_audit.py
"""
from __future__ import annotations

import json
import re
import socket
import struct
import subprocess
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

from playwright.sync_api import Page, sync_playwright

ROOT = Path(__file__).resolve().parent.parent
EXPORT_DIR = ROOT / "tests" / "output" / "zerg_exports"
CHROME_PATH = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"

SVG_NS = "http://www.w3.org/2000/svg"
REQUIRED_GROUPS = [
    "background_compartments",
    "membrane_bilayer",
    "regions",
    "transporters",
    "reaction_arrows",
    "cofactor_arcs",
    "chem_structures",
    "cofactor_structures",
    "labels_and_annotations",
]
REQUIRED_FONT_TOKENS = ["Myriad Pro", "Arial", "Helvetica", "sans-serif"]

ITALIC_TARGET_RE = re.compile(
    r"(\b[Ss][Pp][Dd]_\d{4}(?:-\d{4})?\b|\bno homolog\b|\bStreptococcus pneumoniae\b|\bS\. pneumoniae\b|\bEscherichia coli\b|\bE\. coli\b)"
)
CURVE_CMD_RE = re.compile(r"[CcQqSsTtAa]")
MONO_COLORS = {"#000", "#000000", "black", "rgb(0,0,0)", "rgb(0, 0, 0)", "none", "transparent", ""}
WHITE_COLORS = {"#fff", "#ffffff", "white", "rgb(255,255,255)", "rgb(255, 255, 255)"}


def find_free_port() -> int:
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
        s.bind(("127.0.0.1", 0))
        return int(s.getsockname()[1])


LOCAL_OPENER = urllib.request.build_opener(urllib.request.ProxyHandler({}))


def wait_for_server(url: str, timeout: float = 15.0) -> dict[str, Any]:
    deadline = time.time() + timeout
    last_err: Exception | None = None
    while time.time() < deadline:
        try:
            with LOCAL_OPENER.open(url, timeout=2.0) as resp:
                if resp.status == 200:
                    return json.loads(resp.read().decode("utf-8"))
        except Exception as exc:
            last_err = exc
            time.sleep(0.25)
    raise RuntimeError(f"Server did not become ready at {url}: {last_err}")


def strip_ns(tag: str) -> str:
    return tag.split("}", 1)[-1] if "}" in tag else tag


def parse_style(style_str: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for part in (style_str or "").split(";"):
        if ":" in part:
            k, v = part.split(":", 1)
            out[k.strip().lower()] = v.strip()
    return out


def effective_attr(elem: ET.Element, ancestors: list[ET.Element], name: str) -> str:
    for node in [elem, *reversed(ancestors)]:
        st = parse_style(node.attrib.get("style", ""))
        if name.lower() in st:
            return st[name.lower()]
        val = node.attrib.get(name)
        if val is not None:
            return val.strip()
    return ""


def parse_color_norm(val: str) -> str:
    return re.sub(r"\s+", " ", (val or "").strip().lower())


def is_opaque_white_rect(elem: ET.Element) -> bool:
    if strip_ns(elem.tag) != "rect":
        return False
    st = parse_style(elem.attrib.get("style", ""))
    fill = parse_color_norm(st.get("fill", elem.attrib.get("fill", "")))
    opacity_raw = st.get("fill-opacity", elem.attrib.get("fill-opacity", st.get("opacity", elem.attrib.get("opacity", "1"))))
    try:
        opacity = float(opacity_raw)
    except ValueError:
        opacity = 1.0
    return fill in WHITE_COLORS and opacity > 0.05


def is_freetype_glyph_path(elem: ET.Element, ancestors: list[ET.Element]) -> bool:
    if strip_ns(elem.tag) != "path":
        return False
    d = elem.attrib.get("d", "")
    cls = (elem.attrib.get("class") or "").lower()
    st = parse_style(elem.attrib.get("style", ""))
    fill = parse_color_norm(st.get("fill", elem.attrib.get("fill", "")))
    # Bond paths usually have fill:none; RDKit FreeType glyph outlines are filled Bézier paths
    if fill in ("none", "transparent", ""):
        return False
    has_curve = bool(CURVE_CMD_RE.search(d))
    # Explicit atom/glyph class from RDKit FreeType or filled curved path
    if ("atom" in cls or "glyph" in cls or "letter" in cls or "text" in cls) and has_curve:
        return True
    # Filled path with Bezier curves inside chem-mol (wedges are straight M..L..L..Z triangles)
    if has_curve:
        # Exclude tiny closed circular dots (e.g. rarely used stereo dots) only if <= 2 curves and very small?
        # Even better: check command count — real glyphs have curves, wedges have only M/L/Z.
        return True
    # Fallback: very complex filled polyline with >= 8 L segments (polygonalized glyph outline)
    l_count = len(re.findall(r"[Ll]", d))
    if l_count >= 12:
        return True
    return False


def walk_italic_audit(
    node: ET.Element,
    ancestors: list[ET.Element],
    non_italic: list[dict[str, str]],
) -> None:
    tag = strip_ns(node.tag)
    if tag in ("text", "tspan"):
        # Inspect direct text and children's tail text in the context of `node`
        chunks: list[str] = []
        if node.text:
            chunks.append(node.text)
        for child in node:
            walk_italic_audit(child, [*ancestors, node], non_italic)
            if child.tail:
                chunks.append(child.tail)
        own_text = "".join(chunks)
        if own_text:
            for m in ITALIC_TARGET_RE.finditer(own_text):
                style_val = effective_attr(node, ancestors, "font-style").lower()
                if style_val != "italic":
                    non_italic.append(
                        {
                            "token": m.group(0),
                            "tag": tag,
                            "font_style": style_val or "(none)",
                            "context": own_text.strip()[:80],
                        }
                    )
        return

    for child in node:
        walk_italic_audit(child, [*ancestors, node], non_italic)


def audit_chem_mol_group(mol_elem: ET.Element) -> dict[str, Any]:
    cpd_id = mol_elem.attrib.get("data-cpd", "?")
    text_count = 0
    glyph_paths: list[str] = []
    white_rects = 0
    non_mono_colors: set[str] = set()
    font_families: set[str] = set()
    path_count = 0

    def walk(node: ET.Element, ancestors: list[ET.Element]) -> None:
        nonlocal text_count, white_rects, path_count
        tag = strip_ns(node.tag)
        if tag in ("text", "tspan"):
            if tag == "text":
                text_count += 1
            ff = effective_attr(node, ancestors, "font-family")
            if ff:
                font_families.add(ff)
        if tag == "path":
            path_count += 1
            if is_freetype_glyph_path(node, ancestors):
                glyph_paths.append(node.attrib.get("d", "")[:60])
        if is_opaque_white_rect(node):
            white_rects += 1
        st = parse_style(node.attrib.get("style", ""))
        for prop in ("stroke", "fill"):
            raw = st.get(prop, node.attrib.get(prop))
            if raw is not None:
                c = parse_color_norm(raw)
                if c not in MONO_COLORS and not c.startswith("url("):
                    non_mono_colors.add(f"{prop}:{c}")
        for child in node:
            walk(child, [*ancestors, node])

    walk(mol_elem, [])
    return {
        "cpd": cpd_id,
        "text_count": text_count,
        "path_count": path_count,
        "glyph_path_count": len(glyph_paths),
        "glyph_samples": glyph_paths[:3],
        "white_rects": white_rects,
        "non_mono_colors": sorted(non_mono_colors),
        "font_families": sorted(font_families),
    }


def audit_svg_export(label: str, svg_path: Path) -> dict[str, Any]:
    raw = svg_path.read_text(encoding="utf-8")
    errors: list[str] = []
    warnings: list[str] = []

    if not raw.lstrip().startswith("<?xml version=\"1.0\""):
        errors.append("Missing <?xml version=\"1.0\" ...?> declaration")

    # Standalone xmlns check in raw header
    if f'xmlns="{SVG_NS}"' not in raw[:600]:
        errors.append(f"Missing standalone xmlns=\"{SVG_NS}\" on root <svg>")

    try:
        root = ET.fromstring(raw)
    except ET.ParseError as exc:
        return {"label": label, "ok": False, "errors": [f"XML parse error: {exc}"], "warnings": []}

    if root.tag != f"{{{SVG_NS}}}svg":
        errors.append(f"Root tag is {root.tag!r}, expected '{{{SVG_NS}}}svg'")

    version = root.attrib.get("version")
    if version != "1.1":
        errors.append(f"SVG version={version!r}, expected '1.1'")

    width_s = root.attrib.get("width", "")
    height_s = root.attrib.get("height", "")
    viewbox_s = root.attrib.get("viewBox", "")
    try:
        width = float(re.sub(r"px$", "", width_s))
        height = float(re.sub(r"px$", "", height_s))
        if width <= 0 or height <= 0:
            raise ValueError("non-positive")
    except ValueError:
        errors.append(f"Invalid width/height: width={width_s!r}, height={height_s!r}")
        width = height = 0.0

    vb_parts = viewbox_s.split()
    if len(vb_parts) != 4:
        errors.append(f"Invalid viewBox={viewbox_s!r}")

    # Group checks
    found_groups = {elem.attrib.get("id") for elem in root.iter() if strip_ns(elem.tag) == "g" and elem.attrib.get("id")}
    missing_groups = [g for g in REQUIRED_GROUPS if g not in found_groups]
    if missing_groups:
        errors.append(f"Missing required Illustrator <g id> groups: {missing_groups}")

    if "editor_overlays" in found_groups or any(elem.attrib.get("id") == "editor_overlays" for elem in root.iter()):
        errors.append("Found forbidden editor_overlays element in exported SVG")

    # Raster <image> check
    image_elems = [elem for elem in root.iter() if strip_ns(elem.tag) == "image"]
    if image_elems:
        errors.append(f"Found {len(image_elems)} rasterized <image> element(s)")
    if "data:image/" in raw.lower():
        errors.append("Found embedded data:image/ URI in SVG")

    # Font family check across all elements with font-family
    font_families: set[str] = set()
    for elem in root.iter():
        st = parse_style(elem.attrib.get("style", ""))
        ff = st.get("font-family", elem.attrib.get("font-family"))
        if ff:
            font_families.add(ff)

    bad_fonts: list[str] = []
    if not font_families:
        errors.append("No font-family declarations found in SVG")
    for ff in sorted(font_families):
        missing_toks = [tok for tok in REQUIRED_FONT_TOKENS if tok.lower() not in ff.lower()]
        if missing_toks:
            bad_fonts.append(f"{ff!r} (missing {missing_toks})")
    if bad_fonts:
        errors.append(f"Font-family mismatch: {bad_fonts}")

    # Italic check
    non_italic: list[dict[str, str]] = []
    walk_italic_audit(root, [], non_italic)
    if non_italic:
        errors.append(f"Found {len(non_italic)} non-italic spd_XXXX / 'no homolog' / species token(s): {non_italic[:8]}")

    # Inspect all chem-mol groups
    chem_mols = [elem for elem in root.iter() if "chem-mol" in (elem.attrib.get("class") or "").split()]
    total_glyph_paths = 0
    total_chem_texts = 0
    total_chem_white_rects = 0
    glyph_cids: list[str] = []
    white_rect_cids: list[str] = []
    for m in chem_mols:
        res = audit_chem_mol_group(m)
        total_chem_texts += res["text_count"]
        total_glyph_paths += res["glyph_path_count"]
        total_chem_white_rects += res["white_rects"]
        if res["glyph_path_count"] > 0:
            glyph_cids.append(f"{res['cpd']}({res['glyph_path_count']})")
        if res["white_rects"] > 0:
            white_rect_cids.append(res["cpd"])

    if total_glyph_paths > 0:
        errors.append(f"Found {total_glyph_paths} FreeType glyph-outline <path>(s) inside chem-mol: {glyph_cids[:10]}")
    if total_chem_white_rects > 0:
        warnings.append(f"Found {total_chem_white_rects} opaque white <rect>(s) inside chem-mol: {white_rect_cids[:10]}")

    # Layer counts for reporting
    layer_counts: dict[str, int] = {}
    for g_id in REQUIRED_GROUPS:
        g_el = next((el for el in root.iter() if strip_ns(el.tag) == "g" and el.attrib.get("id") == g_id), None)
        layer_counts[g_id] = len(list(g_el)) if g_el is not None else -1

    # Also count total italic tokens verified
    all_italic_tokens = 0
    for elem in root.iter():
        if strip_ns(elem.tag) in ("text", "tspan"):
            own = elem.text or ""
            for ch in elem:
                own += ch.tail or ""
            all_italic_tokens += len(ITALIC_TARGET_RE.findall(own))

    return {
        "label": label,
        "path": str(svg_path),
        "bytes": len(raw.encode("utf-8")),
        "width": width,
        "height": height,
        "viewBox": viewbox_s,
        "ok": len(errors) == 0,
        "errors": errors,
        "warnings": warnings,
        "font_families": sorted(font_families),
        "chem_mol_count": len(chem_mols),
        "chem_mol_text_count": total_chem_texts,
        "freetype_glyph_paths": total_glyph_paths,
        "image_tags": len(image_elems),
        "italic_tokens_checked": all_italic_tokens,
        "non_italic_count": len(non_italic),
        "layer_counts": layer_counts,
    }


def http_post_json(url: str, body: Any, headers: dict[str, str] | None = None, raw_bytes: bytes | None = None, timeout: float = 45.0) -> tuple[int, dict[str, str], bytes]:
    data = raw_bytes if raw_bytes is not None else json.dumps(body).encode("utf-8")
    req_headers = {"Content-Type": "application/json"}
    if headers:
        req_headers.update(headers)
    req = urllib.request.Request(url, data=data, headers=req_headers, method="POST")
    try:
        with LOCAL_OPENER.open(req, timeout=timeout) as resp:
            return resp.status, {k.lower(): v for k, v in resp.headers.items()}, resp.read()
    except urllib.error.HTTPError as exc:
        return exc.code, {k.lower(): v for k, v in exc.headers.items()}, exc.read()


def wait_for_pathway_loaded(page: Page, timeout: int = 25000) -> None:
    page.wait_for_selector("#pathway-svg", timeout=timeout)
    page.wait_for_function(
        """() => {
            const s = document.querySelector('#status-summary');
            const svg = document.querySelector('#pathway-svg');
            return svg && svg.querySelectorAll('#labels_and_annotations text').length > 0
                && s && !/loading/i.test(s.textContent || '');
        }""",
        timeout=timeout,
    )
    page.wait_for_timeout(400)


def download_via_menu(page: Page, export_type: str, dest: Path, timeout: int = 20000) -> Path:
    page.locator("#btn-export-menu").click()
    page.locator("#export-dropdown").wait_for(state="visible", timeout=5000)
    with page.expect_download(timeout=timeout) as dl_info:
        page.locator(f"button[data-export='{export_type}']").click()
    dl = dl_info.value
    dl.save_as(str(dest))
    return dest


def audit_png(png_path: Path, expected_svg_w: float, expected_svg_h: float) -> dict[str, Any]:
    data = png_path.read_bytes()
    errors: list[str] = []
    if data[:8] != b"\x89PNG\r\n\x1a\n":
        errors.append(f"Bad PNG magic bytes: {data[:8]!r}")
    width = height = 0
    if len(data) >= 24 and data[12:16] == b"IHDR":
        width, height = struct.unpack(">II", data[16:24])
    else:
        errors.append("Missing or truncated PNG IHDR chunk")
    expected_scale = min(600 / 96, 12000 / max(expected_svg_w, expected_svg_h, 1))
    min_w = int(expected_svg_w * expected_scale * 0.98)
    min_h = int(expected_svg_h * expected_scale * 0.98)
    if width < min_w or height < min_h:
        errors.append(f"PNG dimensions {width}x{height} below expected high-res {min_w}x{min_h}")
    if len(data) < 20000:
        errors.append(f"PNG file unexpectedly small: {len(data)} bytes")
    return {
        "ok": len(errors) == 0,
        "bytes": len(data),
        "width": width,
        "height": height,
        "effective_dpi": round(width / (expected_svg_w / 96.0)) if expected_svg_w > 0 else 0,
        "errors": errors,
    }


def audit_export_pdf_api(base_url: str, svg_path: Path, svg_w: float, svg_h: float) -> dict[str, Any]:
    url = f"{base_url}api/export-pdf"
    svg_str = svg_path.read_text(encoding="utf-8")
    errors: list[str] = []
    details: dict[str, Any] = {}

    status, headers, body = http_post_json(
        url,
        {"svg": svg_str, "width": svg_w, "height": svg_h, "title": "zerg_s13a_test"},
        timeout=50.0,
    )
    details["status"] = status
    details["content_type"] = headers.get("content-type", "")
    details["bytes"] = len(body)
    if status != 200:
        errors.append(f"POST /api/export-pdf returned {status}: {body[:200]!r}")
    if not body.startswith(b"%PDF-1."):
        errors.append(f"PDF does not start with %PDF-1.: head={body[:16]!r}")
    if len(body) < 4096:
        errors.append(f"PDF too small ({len(body)} bytes, expected multi-KB vector PDF)")
    if b"%%EOF" not in body[-1024:]:
        errors.append("PDF missing %%EOF trailer")
    if b"/Subtype /Image" in body or b"/Subtype/Image" in body:
        errors.append("PDF contains rasterized /Subtype /Image object(s)")
    details["has_image_obj"] = (b"/Subtype /Image" in body or b"/Subtype/Image" in body)
    if status == 200 and body.startswith(b"%PDF"):
        out_pdf = EXPORT_DIR / "api_fig_s13a.pdf"
        out_pdf.write_bytes(body)
        details["saved"] = str(out_pdf)

    # Negative tests (must return 4xx, never 500 or Traceback)
    neg_cases = [
        ("missing_svg", {"width": 1100, "height": 760}),
        ("non_svg", {"svg": "<html><body>nope</body></html>", "width": 1100, "height": 760}),
        ("bad_dims", {"svg": "<svg xmlns='http://www.w3.org/2000/svg'></svg>", "width": 50, "height": 50}),
    ]
    neg_results: dict[str, Any] = {}
    for cname, payload in neg_cases:
        st, _, b = http_post_json(url, payload, timeout=15.0)
        txt = b.decode("utf-8", errors="replace")
        neg_results[cname] = {"status": st, "has_traceback": "Traceback" in txt}
        if not (400 <= st < 500):
            errors.append(f"export-pdf negative case '{cname}' returned {st} (expected 4xx): {txt[:160]}")
        if "Traceback" in txt:
            errors.append(f"export-pdf negative case '{cname}' leaked Traceback")
    details["negative_cases"] = neg_results
    details["ok"] = len(errors) == 0
    details["errors"] = errors
    return details


def audit_depict_smiles_api(base_url: str) -> dict[str, Any]:
    url = f"{base_url}api/depict-smiles"
    errors: list[str] = []
    valid_results: dict[str, Any] = {}

    valid_cases = [
        ("pyruvate", "CC(=O)C(=O)O", "TEST_PYR", "Pyruvate", -1, "[O-]"),
        ("l_alanine", "C[C@H](N)C(=O)O", "TEST_ALA", "L-alanine", 0, "[NH3+]"),
    ]
    for label, smi, cid, name, expected_charge, expected_ion in valid_cases:
        st, hdrs, body = http_post_json(url, {"smiles": smi, "id": cid, "name": name}, timeout=40.0)
        txt = body.decode("utf-8", errors="replace")
        case_res: dict[str, Any] = {"status": st, "bytes": len(body)}
        if st != 200:
            errors.append(f"depict-smiles '{label}' returned {st}: {txt[:200]}")
            valid_results[label] = case_res
            continue
        try:
            obj = json.loads(txt)
        except json.JSONDecodeError as exc:
            errors.append(f"depict-smiles '{label}' invalid JSON: {exc}")
            valid_results[label] = case_res
            continue
        svg_g = obj.get("svg_g", "")
        case_res["smiles_ph74"] = obj.get("smiles_ph74")
        case_res["charge_ph74"] = obj.get("charge_ph74")
        case_res["width"] = obj.get("width")
        case_res["height"] = obj.get("height")
        if obj.get("charge_ph74") != expected_charge:
            errors.append(f"depict-smiles '{label}' charge_ph74={obj.get('charge_ph74')}, expected {expected_charge}")
        if expected_ion not in str(obj.get("smiles_ph74") or ""):
            errors.append(f"depict-smiles '{label}' smiles_ph74={obj.get('smiles_ph74')!r} missing pH 7.4 ion {expected_ion!r}")
        if not svg_g:
            errors.append(f"depict-smiles '{label}' missing svg_g")
            valid_results[label] = case_res
            continue
        wrapped = f'<svg xmlns="{SVG_NS}">{svg_g}</svg>'
        try:
            wroot = ET.fromstring(wrapped)
        except ET.ParseError as exc:
            errors.append(f"depict-smiles '{label}' svg_g XML invalid: {exc}")
            valid_results[label] = case_res
            continue
        mols = [e for e in wroot.iter() if "chem-mol" in (e.attrib.get("class") or "").split()]
        if len(mols) != 1:
            errors.append(f"depict-smiles '{label}' expected 1 <g class='chem-mol'>, got {len(mols)}")
        else:
            mres = audit_chem_mol_group(mols[0])
            case_res.update(mres)
            if mres["glyph_path_count"] > 0:
                errors.append(f"depict-smiles '{label}' has {mres['glyph_path_count']} FreeType glyph path(s)")
            if mres["text_count"] == 0:
                errors.append(f"depict-smiles '{label}' has 0 live <text> elements (expected heteroatom labels)")
            if mres["white_rects"] > 0:
                errors.append(f"depict-smiles '{label}' has {mres['white_rects']} opaque white background <rect>(s)")
            if mres["non_mono_colors"]:
                errors.append(f"depict-smiles '{label}' has non-monochrome colors: {mres['non_mono_colors']}")
            if mres["font_families"]:
                for ff in mres["font_families"]:
                    miss = [t for t in REQUIRED_FONT_TOKENS if t.lower() not in ff.lower()]
                    if miss:
                        errors.append(f"depict-smiles '{label}' font-family {ff!r} missing {miss}")
            else:
                errors.append(f"depict-smiles '{label}' missing font-family on live text")
        valid_results[label] = case_res

    # Negative / malformed / oversized cases — MUST return 4xx cleanly, never 500 or Traceback
    neg_results: dict[str, Any] = {}
    neg_cases: list[tuple[str, Any, bytes | None]] = [
        ("malformed_garbage", {"smiles": "NOT_A_SMILES!!!"}, None),
        ("unclosed_paren", {"smiles": "C(C(C"}, None),
        ("empty_smiles", {"smiles": ""}, None),
        ("whitespace_smiles", {"smiles": "   "}, None),
        ("oversized_smiles_501", {"smiles": "C" * 501}, None),
        ("non_string_smiles", {"smiles": 12345}, None),
        ("missing_smiles", {"id": "X"}, None),
        ("invalid_json", None, b"{bad json"),
        ("json_array", None, b"[1,2,3]"),
        ("oversized_body_17mb", None, b'{"smiles":"' + b"C" * (16 * 1024 * 1024 + 1024) + b'"}'),
    ]
    for label, payload, raw in neg_cases:
        if label == "oversized_body_17mb":
            # Send HTTP/1.1 request headers with >16MB Content-Length and read immediate 4xx
            # without letting urllib throw BrokenPipeError while stuffing 17MB into a closed socket.
            parsed_url = urllib.parse.urlparse(url)
            try:
                oversized_len = 16 * 1024 * 1024 + 1024
                sock = socket.create_connection((parsed_url.hostname or "127.0.0.1", parsed_url.port or 80), timeout=10.0)
                req_head = (
                    f"POST {parsed_url.path} HTTP/1.1\r\n"
                    f"Host: {parsed_url.netloc}\r\n"
                    f"Content-Type: application/json\r\n"
                    f"Content-Length: {oversized_len}\r\n"
                    f"Connection: close\r\n\r\n"
                ).encode("ascii")
                sock.sendall(req_head)
                chunks: list[bytes] = []
                while True:
                    chunk = sock.recv(4096)
                    if not chunk:
                        break
                    chunks.append(chunk)
                sock.close()
                raw_resp = b"".join(chunks).decode("utf-8", errors="replace")
                status_line = raw_resp.splitlines()[0] if raw_resp else ""
                m_st = re.search(r"HTTP/\d\.\d\s+(\d{3})", status_line)
                st = int(m_st.group(1)) if m_st else 0
                txt = raw_resp.split("\r\n\r\n", 1)[-1]
                # Confirm server still healthy immediately after rejecting oversized payload
                health_after = wait_for_server(f"{parsed_url.scheme}://{parsed_url.netloc}/api/health", timeout=5.0)
                if not health_after.get("ok"):
                    errors.append("serve.py unhealthy after oversized_body_17mb")
            except Exception as exc:
                neg_results[label] = {"error": str(exc)}
                errors.append(f"depict-smiles negative '{label}' raised exception: {exc}")
                continue
        else:
            try:
                st, _, body = http_post_json(url, payload, raw_bytes=raw, timeout=35.0)
                txt = body.decode("utf-8", errors="replace")
            except Exception as exc:
                neg_results[label] = {"error": str(exc)}
                errors.append(f"depict-smiles negative '{label}' raised exception: {exc}")
                continue
        has_tb = "Traceback" in txt or "File \"/" in txt
        neg_results[label] = {"status": st, "has_traceback": has_tb, "body_head": txt[:160]}
        if not (400 <= st < 500):
            errors.append(f"depict-smiles negative '{label}' returned HTTP {st} (expected 4xx): {txt[:160]}")
        if has_tb:
            errors.append(f"depict-smiles negative '{label}' leaked traceback/path: {txt[:200]}")

    return {
        "ok": len(errors) == 0,
        "valid": valid_results,
        "negative": neg_results,
        "errors": errors,
    }


def main() -> int:
    EXPORT_DIR.mkdir(parents=True, exist_ok=True)
    port = find_free_port()
    base_url = f"http://127.0.0.1:{port}/"
    proc = subprocess.Popen(
        [sys.executable, str(ROOT / "serve.py"), "--port", str(port)],
        cwd=str(ROOT),
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )

    svg_reports: list[dict[str, Any]] = []
    console_errors: list[str] = []
    page_errors: list[str] = []
    failures: list[str] = []
    png_report: dict[str, Any] = {}
    roundtrip_report: dict[str, Any] = {}
    pdf_report: dict[str, Any] = {}
    smiles_report: dict[str, Any] = {}

    try:
        health = wait_for_server(f"{base_url}api/health")
        print(f"[INFO] serve.py listening at {base_url} health={health}")

        with sync_playwright() as p:
            launch_kwargs: dict[str, Any] = {"headless": True, "args": ["--no-proxy-server"]}
            if Path(CHROME_PATH).exists():
                launch_kwargs["executable_path"] = CHROME_PATH
            browser = p.chromium.launch(**launch_kwargs)
            context = browser.new_context(viewport={"width": 1440, "height": 900}, accept_downloads=True)
            page = context.new_page()
            page.on("console", lambda m: console_errors.append(m.text) if m.type == "error" else None)
            page.on("pageerror", lambda e: page_errors.append(str(e)))

            page.goto(base_url, wait_until="networkidle")
            wait_for_pathway_loaded(page)

            # 1a. fig_s13a — Minimal
            p_s13a_min = download_via_menu(page, "svg", EXPORT_DIR / "fig_s13a_minimal.svg")
            rep_min = audit_svg_export("fig_s13a_minimal", p_s13a_min)
            if rep_min["layer_counts"].get("membrane_bilayer", 0) <= 0:
                rep_min["ok"] = False
                rep_min["errors"].append("Expected non-empty membrane_bilayer on fig_s13a minimal")
            svg_reports.append(rep_min)

            # 1b. fig_s13a — Curved cofactors
            page.locator("#cofactor-mode-group button[data-cofactor-mode='curved']").click()
            page.wait_for_timeout(400)
            p_s13a_curv = download_via_menu(page, "svg", EXPORT_DIR / "fig_s13a_curved.svg")
            rep_curv = audit_svg_export("fig_s13a_curved", p_s13a_curv)
            if rep_curv["layer_counts"].get("cofactor_arcs", 0) <= 0:
                rep_curv["ok"] = False
                rep_curv["errors"].append("Expected non-empty cofactor_arcs on fig_s13a curved")
            svg_reports.append(rep_curv)

            # 1c. fig_s13a — Cofactor structures (compact + also check full-atom)
            page.locator("#cofactor-mode-group button[data-cofactor-mode='structures']").click()
            page.wait_for_timeout(450)
            p_s13a_str = download_via_menu(page, "svg", EXPORT_DIR / "fig_s13a_cofactor_structures.svg")
            rep_str = audit_svg_export("fig_s13a_cofactor_structures", p_s13a_str)
            if rep_str["layer_counts"].get("cofactor_structures", 0) <= 0:
                rep_str["ok"] = False
                rep_str["errors"].append("Expected non-empty cofactor_structures on fig_s13a structures")
            svg_reports.append(rep_str)

            # Toggle full-atom structures and verify too
            if page.locator("#btn-cofactor-detail").is_visible():
                page.locator("#btn-cofactor-detail").click()
                page.wait_for_timeout(450)
                p_s13a_full = download_via_menu(page, "svg", EXPORT_DIR / "fig_s13a_cofactor_structures_full.svg")
                rep_full = audit_svg_export("fig_s13a_cofactor_structures_full", p_s13a_full)
                if rep_full["layer_counts"].get("cofactor_structures", 0) <= 0:
                    rep_full["ok"] = False
                    rep_full["errors"].append("Expected non-empty cofactor_structures on fig_s13a full-atom")
                svg_reports.append(rep_full)
                page.locator("#btn-cofactor-detail").click()
                page.wait_for_timeout(200)

            # 1d. fig_s13a — Expanded
            page.locator("#cofactor-mode-group button[data-cofactor-mode='curved']").click()
            page.wait_for_timeout(200)
            page.locator("#btn-toggle-expand").click()
            page.wait_for_timeout(450)
            p_s13a_exp = download_via_menu(page, "svg", EXPORT_DIR / "fig_s13a_expanded.svg")
            rep_exp = audit_svg_export("fig_s13a_expanded", p_s13a_exp)
            if rep_exp["layer_counts"].get("reaction_arrows", 0) <= rep_min["layer_counts"].get("reaction_arrows", 0):
                rep_exp["warnings"].append(
                    f"Expanded reaction_arrows ({rep_exp['layer_counts'].get('reaction_arrows')}) <= minimal ({rep_min['layer_counts'].get('reaction_arrows')})"
                )
            svg_reports.append(rep_exp)

            # Save JSON & export PNG on fig_s13a Minimal (before switching)
            page.locator("#btn-toggle-expand").click()
            page.wait_for_timeout(200)
            page.locator("#cofactor-mode-group button[data-cofactor-mode='minimal']").click()
            page.wait_for_timeout(300)

            p_png = download_via_menu(page, "png", EXPORT_DIR / "fig_s13a_minimal.png", timeout=30000)
            png_report = audit_png(p_png, rep_min["width"], rep_min["height"])

            p_json = download_via_menu(page, "json", EXPORT_DIR / "fig_s13a_saved.json")
            saved_json = json.loads(p_json.read_text(encoding="utf-8"))

            # 1e. fig_s13c
            page.locator("#list-featured button[data-pw-id='fig_s13c']").click()
            page.wait_for_timeout(450)
            p_s13c = download_via_menu(page, "svg", EXPORT_DIR / "fig_s13c.svg")
            svg_reports.append(audit_svg_export("fig_s13c", p_s13c))

            # Verify JSON Load round-trip back onto fig_s13a
            rt_errors: list[str] = []
            for req_key in ("id", "title", "canvas", "regions", "transporters", "nodes", "edges", "annotations"):
                if req_key not in saved_json:
                    rt_errors.append(f"Saved JSON missing key {req_key!r}")
            page.locator("#input-load-json").set_input_files(str(p_json))
            page.wait_for_timeout(500)
            rt_title = page.locator("#active-pathway-name").text_content() or ""
            rt_status = page.locator("#status-summary").text_content() or ""
            p_json_rt = download_via_menu(page, "json", EXPORT_DIR / "fig_s13a_roundtrip.json")
            rt_json = json.loads(p_json_rt.read_text(encoding="utf-8"))
            for field in ("id", "title", "canvas", "regions", "transporters", "nodes", "edges", "annotations"):
                if saved_json.get(field) != rt_json.get(field):
                    rt_errors.append(f"Round-trip mismatch in field {field!r}")
            p_svg_rt = download_via_menu(page, "svg", EXPORT_DIR / "fig_s13a_roundtrip.svg")
            rep_rt_svg = audit_svg_export("fig_s13a_roundtrip", p_svg_rt)
            if not rep_rt_svg["ok"]:
                rt_errors.extend([f"roundtrip SVG: {e}" for e in rep_rt_svg["errors"]])
            roundtrip_report = {
                "ok": len(rt_errors) == 0,
                "active_title": rt_title.strip(),
                "status_summary": rt_status.strip(),
                "nodes": len(rt_json.get("nodes", [])),
                "edges": len(rt_json.get("edges", [])),
                "regions": len(rt_json.get("regions", [])),
                "transporters": len(rt_json.get("transporters", [])),
                "annotations": len(rt_json.get("annotations", [])),
                "errors": rt_errors,
            }

            # 1f. cazy_cps2 (with CAZy badges ON)
            cazy_btn = page.locator("#btn-toggle-cazy")
            if cazy_btn.get_attribute("aria-pressed") != "true":
                cazy_btn.click()
                page.wait_for_timeout(200)
            page.locator("#list-cazy button[data-pw-id='cazy_cps2']").click()
            page.wait_for_timeout(450)
            p_cps2 = download_via_menu(page, "svg", EXPORT_DIR / "cazy_cps2.svg")
            svg_reports.append(audit_svg_export("cazy_cps2", p_cps2))

            # 1g. A rich KEGG pathway (prefer spd00010 Glycolysis, else first item in #list-kegg)
            kegg_items = page.locator("#list-kegg .pathway-item, #list-kegg button")
            if kegg_items.count() == 0:
                failures.append("No KEGG pathways listed in #list-kegg")
            else:
                kegg_pref = page.locator("#list-kegg button[data-pw-id='spd00010']")
                kegg_target = kegg_pref if kegg_pref.count() > 0 else kegg_items.first
                kegg_label = (kegg_target.text_content() or "kegg").strip()
                kegg_target.click()
                page.wait_for_timeout(600)
                kegg_active = (page.locator("#active-pathway-name").text_content() or "").strip()
                p_kegg = download_via_menu(page, "svg", EXPORT_DIR / "kegg_sample.svg")
                rep_kegg = audit_svg_export(f"kegg ({kegg_active})", p_kegg)
                rep_kegg["clicked_label"] = kegg_label
                svg_reports.append(rep_kegg)

            browser.close()

        # 2. POST /api/export-pdf
        pdf_report = audit_export_pdf_api(base_url, p_s13a_min, rep_min["width"], rep_min["height"])

        # 3. POST /api/depict-smiles
        smiles_report = audit_depict_smiles_api(base_url)

    finally:
        proc.terminate()
        try:
            proc.wait(timeout=5)
        except subprocess.TimeoutExpired:
            proc.kill()
        if proc.stdout:
            proc.stdout.close()
        if proc.stderr:
            proc.stderr.close()

    # Summarize results
    print("\n=== 1. SVG EXPORT AUDIT ===")
    for r in svg_reports:
        tag = "PASS" if r["ok"] else "FAIL"
        print(
            f"[{tag}] {r['label']}: {r['bytes']}B, {r['width']}x{r['height']}, "
            f"chem_mol={r['chem_mol_count']} (text={r['chem_mol_text_count']}, glyph_paths={r['freetype_glyph_paths']}), "
            f"images={r['image_tags']}, italic_tokens={r['italic_tokens_checked']} (non_italic={r['non_italic_count']}), "
            f"layers={r['layer_counts']}"
        )
        for w in r.get("warnings", []):
            print(f"  WARN: {w}")
        for e in r.get("errors", []):
            print(f"  ERR:  {e}")
            failures.append(f"SVG {r['label']}: {e}")

    print("\n=== 2. POST /api/export-pdf ===")
    print(f"[{'PASS' if pdf_report.get('ok') else 'FAIL'}] status={pdf_report.get('status')} bytes={pdf_report.get('bytes')} ct={pdf_report.get('content_type')} has_image_obj={pdf_report.get('has_image_obj')} neg={pdf_report.get('negative_cases')}")
    for e in pdf_report.get("errors", []):
        print(f"  ERR:  {e}")
        failures.append(f"PDF API: {e}")

    print("\n=== 3. POST /api/depict-smiles ===")
    print(f"[{'PASS' if smiles_report.get('ok') else 'FAIL'}] valid={json.dumps(smiles_report.get('valid', {}))}")
    print(f"  negative={json.dumps(smiles_report.get('negative', {}))}")
    for e in smiles_report.get("errors", []):
        print(f"  ERR:  {e}")
        failures.append(f"SMILES API: {e}")

    print("\n=== 4. PNG EXPORT & JSON ROUND-TRIP ===")
    print(f"[{'PASS' if png_report.get('ok') else 'FAIL'}] PNG: {png_report}")
    for e in png_report.get("errors", []):
        failures.append(f"PNG: {e}")
    print(f"[{'PASS' if roundtrip_report.get('ok') else 'FAIL'}] JSON round-trip: {roundtrip_report}")
    for e in roundtrip_report.get("errors", []):
        failures.append(f"JSON round-trip: {e}")

    if console_errors:
        print(f"[WARN] Console errors ({len(console_errors)}): {console_errors[:5]}")
        failures.append(f"Console errors: {console_errors[:5]}")
    if page_errors:
        print(f"[FAIL] Page errors ({len(page_errors)}): {page_errors[:5]}")
        failures.append(f"Page errors: {page_errors[:5]}")

    summary_path = EXPORT_DIR / "audit_report.json"
    summary_path.write_text(
        json.dumps(
            {
                "ok": len(failures) == 0,
                "svg_reports": svg_reports,
                "pdf_report": pdf_report,
                "smiles_report": smiles_report,
                "png_report": png_report,
                "roundtrip_report": roundtrip_report,
                "console_errors": console_errors,
                "page_errors": page_errors,
                "failures": failures,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nReport written to {summary_path}")

    if failures:
        print(f"\n=== ZERG EXPORT AUDIT FAIL ({len(failures)} issues) ===")
        for f in failures:
            print(" -", f)
        return 1

    print("\n=== ZERG EXPORT AUDIT PASS ===")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
