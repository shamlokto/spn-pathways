#!/usr/bin/env python3
"""Gate 2 (Wave 2): Live Browser Visual & Interactive E2E Audit for S. pneumoniae D39 Pathway Studio.

Captures 12 diverse views including Fig. S13A (4 modes), Fig. S13C, FASII/Mevalonate,
PTS/ABC Transport, CAZy CPS2, a multi-branch KEGG map, Databases reconciliation tab,
Custom Builder (AckA + CdsA + SVG/PNG/PDF exports), and Mobile 390x844.

Usage:
    /Users/shamlokto/.local/bin/uv run --offline --with playwright python tests/verify_browser_e2e.py
"""
from __future__ import annotations

import socket
import subprocess
import sys
import time
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

from playwright.sync_api import sync_playwright, Page

ROOT = Path(__file__).resolve().parent.parent
ARTIFACT_DIR = Path("/Users/shamlokto/.gemini/antigravity/brain/2c8310ff-e010-473b-88a8-2a9cdc23e31e")
EXPORT_DIR = ROOT / "tests" / "output" / "exports"
CHROME_PATH = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"


def find_free_port() -> int:
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
        s.bind(("127.0.0.1", 0))
        return int(s.getsockname()[1])


def wait_for_server(url: str, timeout: float = 15.0) -> None:
    opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
    deadline = time.time() + timeout
    last_err = None
    while time.time() < deadline:
        try:
            with opener.open(url, timeout=2.0) as resp:
                if resp.status < 500:
                    return
        except Exception as exc:
            last_err = exc
            time.sleep(0.25)
    raise RuntimeError(f"Server did not become ready at {url}: {last_err}")


def wait_for_pathway_loaded(page: Page, timeout: int = 25000) -> None:
    page.wait_for_selector("#pathway-svg", timeout=timeout)
    page.wait_for_function(
        """() => {
            const s = document.querySelector('#status-summary');
            const svg = document.querySelector('#pathway-svg');
            return svg && svg.querySelectorAll('#labels_and_annotations text').length > 2
                && s && !/loading/i.test(s.textContent || '');
        }""",
        timeout=timeout,
    )
    page.wait_for_timeout(450)


def check_svg_metrics(page: Page) -> dict:
    return page.evaluate(
        """() => {
            const svg = document.querySelector('#pathway-svg');
            if (!svg) return { error: 'no svg' };
            const labelsLayer = svg.querySelector('#labels_and_annotations');
            const chemLayer = svg.querySelector('#chem_structures');
            const cofArcLayer = svg.querySelector('#cofactor_arcs');
            const cofStructLayer = svg.querySelector('#cofactor_structures');
            const getBoxes = (root, sel) => {
                if (!root) return [];
                const out = [];
                root.querySelectorAll(sel).forEach(el => {
                    const txt = (el.textContent || '').trim();
                    if (!txt) return;
                    const r = el.getBoundingClientRect();
                    if (r.width < 2 || r.height < 2) return;
                    out.push({ txt: txt.slice(0, 40), x0: r.left, y0: r.top, x1: r.right, y1: r.bottom });
                });
                return out;
            };
            const textBoxes = getBoxes(labelsLayer, 'text');
            const overlaps = [];
            for (let i = 0; i < textBoxes.length; i++) {
                for (let j = i + 1; j < textBoxes.length; j++) {
                    const a = textBoxes[i], b = textBoxes[j];
                    const ix = Math.max(0, Math.min(a.x1, b.x1) - Math.max(a.x0, b.x0));
                    const iy = Math.max(0, Math.min(a.y1, b.y1) - Math.max(a.y0, b.y0));
                    if (ix > 4 && iy > 3) {
                        overlaps.push([a.txt, b.txt, Math.round(ix), Math.round(iy)]);
                    }
                }
            }
            const molBoxes = [];
            if (chemLayer) {
                chemLayer.querySelectorAll('.chem-mol').forEach(el => {
                    const r = el.getBoundingClientRect();
                    if (r.width < 2 || r.height < 2) return;
                    molBoxes.push({ id: el.getAttribute('data-cpd') || '', x0: r.left, y0: r.top, x1: r.right, y1: r.bottom });
                });
            }
            const textMolOverlaps = [];
            for (const t of textBoxes) {
                for (const m of molBoxes) {
                    const ix = Math.max(0, Math.min(t.x1, m.x1) - Math.max(t.x0, m.x0));
                    const iy = Math.max(0, Math.min(t.y1, m.y1) - Math.max(t.y0, m.y0));
                    if (ix > 6 && iy > 5) {
                        textMolOverlaps.push([t.txt, m.id, Math.round(ix), Math.round(iy)]);
                    }
                }
            }
            const spdNonItalic = [];
            svg.querySelectorAll('text, tspan').forEach(el => {
                const ownText = Array.from(el.childNodes)
                    .filter(n => n.nodeType === 3)
                    .map(n => n.textContent || '')
                    .join('');
                if (!/spd_\\d{4}/i.test(ownText)) return;
                const cs = window.getComputedStyle(el);
                if (cs.fontStyle !== 'italic') {
                    spdNonItalic.push(ownText.trim());
                }
            });
            return {
                textCount: textBoxes.length,
                molCount: molBoxes.length,
                cofactorArcs: cofArcLayer ? cofArcLayer.children.length : 0,
                cofactorStructs: cofStructLayer ? cofStructLayer.querySelectorAll('.chem-mol').length : 0,
                hasBilayer: !!(svg.querySelector('#membrane_bilayer') && svg.querySelector('#membrane_bilayer').children.length > 0),
                textOverlapCount: overlaps.length,
                textOverlaps: overlaps.slice(0, 8),
                textMolOverlapCount: textMolOverlaps.length,
                textMolOverlaps: textMolOverlaps.slice(0, 8),
                spdNonItalic,
            };
        }"""
    )


def fit_canvas(page: Page) -> None:
    try:
        page.locator("#btn-zoom-fit").click(timeout=2000)
        page.wait_for_timeout(300)
    except Exception:
        pass


def select_pathway_matching(page: Page, keywords: list[str]) -> str | None:
    chosen = page.evaluate(
        """(kws) => {
            if (!window.__spnApp || !window.__spnApp.getAllPathwayIds) return null;
            const ids = window.__spnApp.getAllPathwayIds();
            for (const kw of kws) {
                const re = new RegExp(kw, 'i');
                const hit = ids.find(id => re.test(id));
                if (hit) {
                    window.__spnApp.selectPathway(hit);
                    return hit;
                }
            }
            return null;
        }""",
        keywords,
    )
    if chosen:
        page.wait_for_timeout(500)
        fit_canvas(page)
    return chosen


def main() -> int:
    ARTIFACT_DIR.mkdir(parents=True, exist_ok=True)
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

    console_errors: list[str] = []
    page_errors: list[str] = []
    failed_requests: list[str] = []
    failures: list[str] = []

    try:
        wait_for_server(base_url)
        print(f"[INFO] serve.py listening at {base_url}")

        with sync_playwright() as p:
            launch_kwargs = {"headless": True}
            if Path(CHROME_PATH).exists():
                launch_kwargs["executable_path"] = CHROME_PATH
            browser = p.chromium.launch(**launch_kwargs)
            context = browser.new_context(viewport={"width": 1440, "height": 900}, accept_downloads=True)
            page = context.new_page()

            page.on("console", lambda m: console_errors.append(m.text) if m.type == "error" else None)
            page.on("pageerror", lambda e: page_errors.append(str(e)))
            page.on("requestfailed", lambda r: failed_requests.append(f"{r.url}: {r.failure}"))

            # 1. Default Fig. S13A Minimal view (1440x900)
            page.goto(base_url, wait_until="networkidle")
            wait_for_pathway_loaded(page)
            fit_canvas(page)
            metrics_min = check_svg_metrics(page)
            print("[CHECK 1] Fig. S13A Minimal:", metrics_min)
            page.screenshot(path=str(ARTIFACT_DIR / "s13a_minimal.png"))
            if metrics_min.get("spdNonItalic"):
                failures.append(f"s13a_minimal non-italic spd: {metrics_min['spdNonItalic']}")
            if not metrics_min.get("hasBilayer"):
                failures.append("s13a_minimal missing membrane bilayer")

            # Export minimal SVG
            page.locator("#btn-export-menu").click()
            with page.expect_download(timeout=10000) as dl_svg_min:
                page.locator("button[data-export='svg']").click()
            dl_svg_min.value.save_as(str(EXPORT_DIR / "s13a_minimal.svg"))

            # 2. Fig. S13A Curved Cofactors
            page.locator("#cofactor-mode-group button[data-cofactor-mode='curved']").click()
            page.wait_for_timeout(450)
            metrics_curved = check_svg_metrics(page)
            print("[CHECK 2] Fig. S13A Curved Cofactors:", metrics_curved)
            page.screenshot(path=str(ARTIFACT_DIR / "s13a_curved_cofactors.png"))
            if metrics_curved.get("cofactorArcs", 0) == 0:
                failures.append("s13a_curved_cofactors rendered 0 cofactor arcs")

            page.locator("#btn-export-menu").click()
            with page.expect_download(timeout=10000) as dl_svg_curv:
                page.locator("button[data-export='svg']").click()
            dl_svg_curv.value.save_as(str(EXPORT_DIR / "s13a_curved.svg"))

            # 3. Fig. S13A Cofactor Structures (compact)
            page.locator("#cofactor-mode-group button[data-cofactor-mode='structures']").click()
            page.wait_for_timeout(500)
            metrics_struct = check_svg_metrics(page)
            print("[CHECK 3] Fig. S13A Cofactor Structures (compact):", metrics_struct)
            page.screenshot(path=str(ARTIFACT_DIR / "s13a_cofactor_structures.png"))

            # 4. Fig. S13A Expanded Lumped Steps
            page.locator("#cofactor-mode-group button[data-cofactor-mode='curved']").click()
            page.wait_for_timeout(250)
            page.locator("#btn-toggle-expand").click()
            page.wait_for_timeout(500)
            fit_canvas(page)
            metrics_exp = check_svg_metrics(page)
            print("[CHECK 4] Fig. S13A Expanded Lumped Steps:", metrics_exp)
            page.screenshot(path=str(ARTIFACT_DIR / "s13a_expanded.png"))
            page.locator("#btn-toggle-expand").click()
            page.wait_for_timeout(200)
            page.locator("#cofactor-mode-group button[data-cofactor-mode='minimal']").click()
            page.wait_for_timeout(200)

            # 5. Fig. S13C template
            pid_s13c = select_pathway_matching(page, ["^fig_s13c$"])
            print(f"[CHECK 5] Fig. S13C ({pid_s13c}):", check_svg_metrics(page))
            page.screenshot(path=str(ARTIFACT_DIR / "s13c.png"))

            # 6. FASII or Mevalonate pathway
            pid_fas = select_pathway_matching(page, ["fasii", "mevalonate", "und", "spd00061", "spd00900"])
            print(f"[CHECK 6] FASII/Mevalonate ({pid_fas}):", check_svg_metrics(page))
            page.screenshot(path=str(ARTIFACT_DIR / "fasii_or_mevalonate.png"))

            # 7. PTS / ABC Transport pathway
            pid_tx = select_pathway_matching(page, ["pts", "abc_transport", "transport", "redox"])
            print(f"[CHECK 7] PTS/ABC Transport ({pid_tx}):", check_svg_metrics(page))
            page.screenshot(path=str(ARTIFACT_DIR / "pts_abc_transport.png"))

            # 8. CAZy cps2 pathway with CAZy badges ON
            cazy_btn = page.locator("#btn-toggle-cazy")
            if cazy_btn.get_attribute("aria-pressed") != "true":
                cazy_btn.click()
                page.wait_for_timeout(250)
            pid_cps2 = select_pathway_matching(page, ["^cazy_cps2$"])
            print(f"[CHECK 8] CAZy cps2 ({pid_cps2}):", check_svg_metrics(page))
            page.screenshot(path=str(ARTIFACT_DIR / "cazy_cps2.png"))

            page.locator("#btn-export-menu").click()
            with page.expect_download(timeout=10000) as dl_svg_cps2:
                page.locator("button[data-export='svg']").click()
            dl_svg_cps2.value.save_as(str(EXPORT_DIR / "cazy_cps2.svg"))

            # 9. Multi-branch KEGG map (Purine or Ala/Asp/Glu)
            pid_kegg = select_pathway_matching(page, ["^spd00230$", "^spd00250$", "^spd00240$"])
            print(f"[CHECK 9] KEGG multi-branch ({pid_kegg}):", check_svg_metrics(page))
            page.screenshot(path=str(ARTIFACT_DIR / "kegg_multibranch.png"))

            # 10. New Databases Literature Reconciliation tab
            db_tab = page.locator("#tab-databases, button[data-tab='databases'], button:has-text('Databases')").first
            if db_tab.count() > 0:
                db_tab.click()
                page.wait_for_timeout(500)
                print("[CHECK 10] Databases tab opened")
            else:
                print("[WARN 10] Databases tab selector not found")
            page.screenshot(path=str(ARTIFACT_DIR / "databases_tab.png"))

            # 11. Custom Builder: Blank canvas -> AckA (spd_1853) + CdsA (spd_0244) -> drag -> export SVG/PNG/PDF
            page.locator("#tab-build").click()
            page.wait_for_timeout(250)
            page.locator("button[data-add='new-canvas']").click()
            page.wait_for_timeout(300)

            search = page.locator("#build-search")
            search.fill("spd_1853")
            page.wait_for_timeout(400)
            acka_add = page.locator("#build-search-results button").first
            if acka_add.count() > 0:
                acka_add.click()
                page.wait_for_timeout(350)
            else:
                failures.append("Build search spd_1853 returned no add button")

            search.fill("spd_0244")
            page.wait_for_timeout(400)
            cdsa_add = page.locator("#build-search-results button").first
            if cdsa_add.count() > 0:
                cdsa_add.click()
                page.wait_for_timeout(350)
            else:
                failures.append("Build search spd_0244 returned no add button")

            fit_canvas(page)
            first_node = page.locator("#pathway-svg [data-node-id], #pathway-svg .chem-mol").first
            if first_node.count() > 0:
                box = first_node.bounding_box()
                if box:
                    cx, cy = box["x"] + box["width"] / 2, box["y"] + box["height"] / 2
                    page.mouse.move(cx, cy)
                    page.mouse.down()
                    page.mouse.move(cx + 55, cy + 30, steps=6)
                    page.mouse.up()
                    page.wait_for_timeout(300)

            print("[CHECK 11] Custom Builder (AckA + CdsA):", check_svg_metrics(page))
            page.screenshot(path=str(ARTIFACT_DIR / "custom_builder.png"))

            # SVG export
            page.locator("#btn-export-menu").click()
            with page.expect_download(timeout=10000) as dl_svg:
                page.locator("button[data-export='svg']").click()
            custom_svg = EXPORT_DIR / "custom_builder.svg"
            dl_svg.value.save_as(str(custom_svg))
            try:
                ET.fromstring(custom_svg.read_text(encoding="utf-8"))
                print(f"[EXPORT OK] SVG: {custom_svg.stat().st_size} bytes")
            except Exception as exc:
                failures.append(f"Custom SVG XML invalid: {exc}")

            # PNG export (600 DPI)
            page.locator("#btn-export-menu").click()
            with page.expect_download(timeout=20000) as dl_png:
                page.locator("button[data-export='png']").click()
            custom_png = EXPORT_DIR / "custom_builder.png"
            dl_png.value.save_as(str(custom_png))
            png_bytes = custom_png.read_bytes()
            if png_bytes[:8] != b"\x89PNG\r\n\x1a\n" or len(png_bytes) < 5000:
                failures.append(f"PNG export invalid: {len(png_bytes)} bytes")
            else:
                print(f"[EXPORT OK] PNG: {len(png_bytes)} bytes")

            # PDF export (vector)
            page.locator("#btn-export-menu").click()
            with page.expect_download(timeout=25000) as dl_pdf:
                page.locator("button[data-export='pdf']").click()
            custom_pdf = EXPORT_DIR / "custom_builder.pdf"
            dl_pdf.value.save_as(str(custom_pdf))
            pdf_bytes = custom_pdf.read_bytes()
            if not pdf_bytes.startswith(b"%PDF") or len(pdf_bytes) < 2000:
                failures.append(f"PDF export invalid: {len(pdf_bytes)} bytes")
            else:
                print(f"[EXPORT OK] PDF: {len(pdf_bytes)} bytes")

            # 12. Mobile 390x844 responsive check
            select_pathway_matching(page, ["^fig_s13a$"])
            page.set_viewport_size({"width": 390, "height": 844})
            page.wait_for_timeout(500)
            overflow = page.evaluate("() => ({ sw: document.documentElement.scrollWidth, iw: window.innerWidth })")
            print("[CHECK 12] Mobile 390x844:", overflow)
            page.screenshot(path=str(ARTIFACT_DIR / "mobile_390x844.png"))
            if overflow["sw"] > overflow["iw"] + 2:
                failures.append(f"Mobile horizontal overflow: scrollWidth={overflow['sw']} > innerWidth={overflow['iw']}")

            browser.close()
    finally:
        proc.terminate()
        try:
            proc.wait(timeout=5)
        except subprocess.TimeoutExpired:
            proc.kill()

    if console_errors:
        failures.append(f"Console errors ({len(console_errors)}): {console_errors[:5]}")
    if page_errors:
        failures.append(f"Page errors ({len(page_errors)}): {page_errors[:5]}")
    if failed_requests:
        failures.append(f"Failed requests ({len(failed_requests)}): {failed_requests[:5]}")

    if failures:
        print("\n=== E2E FAIL ===")
        for f in failures:
            print(" -", f)
        return 1
    print("\n=== E2E PASS ===")
    return 0


if __name__ == "__main__":
    sys.exit(main())
