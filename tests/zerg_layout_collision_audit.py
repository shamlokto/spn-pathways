#!/usr/bin/env python3
"""SVG getBBox() Geometry, Collision, Overflow & Membrane-Gap Audit.

Measures actual rendered SVG bounding boxes (in canvas user coordinates via CTM)
inside headless Google Chrome across:
  - fig_s13a in all 4 modes: minimal, curved, structures (compact), expanded
  - fig_s13c
  - pyruvate_acetate_acka
  - phospholipid_cdsa
  - central_glycolysis_ppp
  - all 5 CAZy pathways (cazy_cps2, cazy_pg, cazy_ta, cazy_mucin, cazy_glycogen)
  - 10 representative KEGG pathways from atlas_pathways.json

Usage:
    /Users/shamlokto/.local/bin/uv run --offline --with playwright python tests/zerg_layout_collision_audit.py
"""
from __future__ import annotations

import json
import socket
import subprocess
import sys
import time
import urllib.request
from pathlib import Path
from typing import Any

from playwright.sync_api import Page, sync_playwright

ROOT = Path(__file__).resolve().parent.parent
CHROME_PATH = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"
OUT_JSON = ROOT / "tests" / "output" / "zerg_layout_audit.json"

KEGG_SAMPLE = [
    "spd00010",  # Glycolysis / Gluconeogenesis
    "spd00030",  # Pentose phosphate pathway
    "spd00061",  # Fatty acid biosynthesis
    "spd00230",  # Purine metabolism
    "spd00250",  # Alanine, aspartate and glutamate metabolism
    "spd00260",  # Glycine, serine and threonine metabolism
    "spd00270",  # Cysteine and methionine metabolism
    "spd00300",  # Lysine biosynthesis
    "spd00550",  # Peptidoglycan biosynthesis
    "spd00564",  # Glycerophospholipid metabolism
]

FEATURED_SINGLE = [
    "fig_s13c",
    "pyruvate_acetate_acka",
    "phospholipid_cdsa",
    "central_glycolysis_ppp",
]

CAZY_PATHWAYS = [
    "cazy_cps2",
    "cazy_pg",
    "cazy_ta",
    "cazy_mucin",
    "cazy_glycogen",
]

# Overlap thresholds in SVG canvas px (ignore hairline / subpixel touches)
MIN_OX = 2.0
MIN_OY = 2.0
CLEAR_PAD = 6.0


def find_free_port() -> int:
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
        s.bind(("127.0.0.1", 0))
        return int(s.getsockname()[1])


def wait_for_server(url: str, timeout: float = 15.0) -> None:
    deadline = time.time() + timeout
    last_err = None
    while time.time() < deadline:
        try:
            with urllib.request.urlopen(url, timeout=2.0) as resp:
                if resp.status < 500:
                    return
        except Exception as exc:
            last_err = exc
            time.sleep(0.2)
    raise RuntimeError(f"Server did not start at {url}: {last_err}")


def wait_for_app_ready(page: Page, timeout: int = 30000) -> None:
    page.wait_for_selector("#pathway-svg", timeout=timeout)
    page.wait_for_function(
        """() => {
            return Boolean(
                globalThis.SpnApp &&
                globalThis.SpnApp.getState &&
                globalThis.SpnApp.getState().featuredPathways.length > 0 &&
                globalThis.SpnApp.getState().cazyPathways.length > 0 &&
                globalThis.SpnApp.getState().keggPathways.length > 0 &&
                document.querySelectorAll('#pathway-svg #labels_and_annotations text').length > 0
            );
        }""",
        timeout=timeout,
    )
    page.wait_for_timeout(300)


AUDIT_JS = r"""
({ minOx, minOy, clearPad }) => {
    const svg = document.querySelector('#pathway-svg');
    if (!svg) return { error: 'missing #pathway-svg' };

    const st = globalThis.SpnApp ? globalThis.SpnApp.getState() : null;
    const pw = st ? st.pathway : null;
    const vb = (svg.getAttribute('viewBox') || '0 0 1100 760').split(/[\s,]+/).map(Number);
    const canvasW = vb[2] || (pw && pw.canvas ? pw.canvas.width : 1100);
    const canvasH = vb[3] || (pw && pw.canvas ? pw.canvas.height : 760);

    const svgCTM = svg.getCTM();
    const invSvg = svgCTM ? svgCTM.inverse() : null;

    function boxOf(el) {
        if (!el) return null;
        let b;
        try { b = el.getBBox(); } catch (e) { return null; }
        if (!b || !Number.isFinite(b.x) || !Number.isFinite(b.y) || (b.width <= 0.1 && b.height <= 0.1)) {
            return null;
        }
        if (!invSvg) {
            return { x: b.x, y: b.y, w: b.width, h: b.height, x2: b.x + b.width, y2: b.y + b.height };
        }
        const elCTM = el.getCTM();
        if (!elCTM) {
            return { x: b.x, y: b.y, w: b.width, h: b.height, x2: b.x + b.width, y2: b.y + b.height };
        }
        const m = invSvg.multiply(elCTM);
        const corners = [
            [b.x, b.y],
            [b.x + b.width, b.y],
            [b.x, b.y + b.height],
            [b.x + b.width, b.y + b.height],
        ];
        let x0 = Infinity, y0 = Infinity, x1 = -Infinity, y1 = -Infinity;
        for (const [cx, cy] of corners) {
            const pt = svg.createSVGPoint();
            pt.x = cx; pt.y = cy;
            const p = pt.matrixTransform(m);
            if (p.x < x0) x0 = p.x;
            if (p.y < y0) y0 = p.y;
            if (p.x > x1) x1 = p.x;
            if (p.y > y1) y1 = p.y;
        }
        return { x: x0, y: y0, w: x1 - x0, h: y1 - y0, x2: x1, y2: y1 };
    }

    function shortText(el) {
        return (el.textContent || '').replace(/\s+/g, ' ').trim().slice(0, 48);
    }

    function overlap(a, b) {
        const ox = Math.min(a.x2, b.x2) - Math.max(a.x, b.x);
        const oy = Math.min(a.y2, b.y2) - Math.max(a.y, b.y);
        if (ox >= minOx && oy >= minOy) return { ox, oy };
        return null;
    }

    function suggestFix(mover, blocker) {
        // Compute minimum push vector (dx, dy) to separate mover from blocker with clearPad
        const pushLeft = blocker.x - mover.x2 - clearPad;
        const pushRight = blocker.x2 - mover.x + clearPad;
        const pushUp = blocker.y - mover.y2 - clearPad;
        const pushDown = blocker.y2 - mover.y + clearPad;
        const cands = [
            { dx: pushLeft, dy: 0, dist: Math.abs(pushLeft) },
            { dx: pushRight, dy: 0, dist: Math.abs(pushRight) },
            { dx: 0, dy: pushUp, dist: Math.abs(pushUp) },
            { dx: 0, dy: pushDown, dist: Math.abs(pushDown) },
        ];
        cands.sort((p, q) => p.dist - q.dist);
        const best = cands[0];
        return { dx: Math.round(best.dx), dy: Math.round(best.dy) };
    }

    function r1(v) { return Math.round(v * 10) / 10; }
    function fmtBox(b) { return { x: r1(b.x), y: r1(b.y), w: r1(b.w), h: r1(b.h) }; }
    function center(b) { return { x: b.x + b.w / 2, y: b.y + b.h / 2 }; }

    // Collect items
    const structures = [];
    const nodeLabels = [];
    const enzymeLabels = [];
    const regionHeaders = [];
    const txLabels = [];
    const txBodies = [];
    const annotations = [];
    const cofactorArcs = [];
    const cofactorLabels = [];
    const cofactorStructs = [];

    const chemLayer = svg.querySelector('#chem_structures');
    if (chemLayer) {
        chemLayer.querySelectorAll(':scope > g[data-kind="node-struct"]').forEach(g => {
            const b = boxOf(g);
            if (!b) return;
            const cpdEl = g.querySelector('[data-node-cpd], .chem-mol');
            structures.push({
                kind: 'node-struct',
                id: g.getAttribute('data-id') || '',
                cpd: (cpdEl && (cpdEl.getAttribute('data-node-cpd') || cpdEl.getAttribute('data-cpd'))) || '',
                text: '',
                box: b,
            });
        });
    }

    const labLayer = svg.querySelector('#labels_and_annotations');
    if (labLayer) {
        labLayer.querySelectorAll(':scope > g').forEach(g => {
            const kind = g.getAttribute('data-kind') || '';
            const id = g.getAttribute('data-id') || '';
            const b = boxOf(g);
            if (!b) return;
            const item = { kind, id, text: shortText(g), box: b };
            if (kind === 'node-label') nodeLabels.push(item);
            else if (kind === 'edge-label') enzymeLabels.push(item);
            else if (kind === 'region-label') regionHeaders.push(item);
            else if (kind === 'transporter-label') txLabels.push(item);
            else if (kind === 'annotation') annotations.push(item);
        });
    }

    const txLayer = svg.querySelector('#transporters');
    if (txLayer) {
        txLayer.querySelectorAll(':scope > g[data-kind="transporter"]').forEach(g => {
            const b = boxOf(g);
            if (!b) return;
            txBodies.push({
                kind: 'transporter',
                id: g.getAttribute('data-id') || '',
                text: '',
                box: b,
            });
        });
    }

    const cofArcLayer = svg.querySelector('#cofactor_arcs');
    if (cofArcLayer) {
        cofArcLayer.querySelectorAll(':scope > g.cofactor-arc-group').forEach(g => {
            const b = boxOf(g);
            if (!b) return;
            cofactorArcs.push({
                kind: 'cofactor-arc',
                edgeId: g.getAttribute('data-edge-id') || '',
                cofactorId: g.getAttribute('data-cofactor-id') || '',
                box: b,
                c: center(b),
            });
        });
    }

    function nearestCofactor(b) {
        if (!cofactorArcs.length) return { edgeId: '?', cofactorId: '?' };
        const c = center(b);
        let best = cofactorArcs[0];
        let bestD = Infinity;
        for (const a of cofactorArcs) {
            const d = Math.hypot(c.x - a.c.x, c.y - a.c.y);
            if (d < bestD) { bestD = d; best = a; }
        }
        return { edgeId: best.edgeId, cofactorId: best.cofactorId };
    }

    const cofStructLayer = svg.querySelector('#cofactor_structures');
    if (cofStructLayer) {
        Array.from(cofStructLayer.children).forEach((el, idx) => {
            const b = boxOf(el);
            if (!b) return;
            const ref = nearestCofactor(b);
            if (el.tagName.toLowerCase() === 'text') {
                cofactorLabels.push({
                    kind: 'cofactor-label',
                    id: `${ref.edgeId}/${ref.cofactorId}#t${idx}`,
                    edgeId: ref.edgeId,
                    cofactorId: ref.cofactorId,
                    text: shortText(el),
                    box: b,
                });
            } else {
                const cpd = el.getAttribute('data-cofactor-cpd') || el.getAttribute('data-cpd') || '';
                cofactorStructs.push({
                    kind: 'cofactor-struct',
                    id: `${ref.edgeId}/${ref.cofactorId}#s${idx}`,
                    edgeId: ref.edgeId,
                    cofactorId: ref.cofactorId,
                    cpd,
                    text: cpd,
                    box: b,
                });
            }
        });
    }

    const allLabels = [...nodeLabels, ...enzymeLabels, ...regionHeaders, ...txLabels, ...annotations];
    const allCofItems = [...cofactorLabels, ...cofactorStructs];

    // 1. Label-over-structure collisions
    const labelOverStruct = [];
    for (const lbl of allLabels) {
        for (const stItem of structures) {
            const ov = overlap(lbl.box, stItem.box);
            if (!ov) continue;
            labelOverStruct.push({
                labelKind: lbl.kind,
                labelId: lbl.id,
                labelText: lbl.text,
                structId: stItem.id,
                structCpd: stItem.cpd,
                ox: r1(ov.ox),
                oy: r1(ov.oy),
                area: Math.round(ov.ox * ov.oy),
                suggestMoveLabel: suggestFix(lbl.box, stItem.box),
            });
        }
        // Also check labels overlapping transporter bodies (except own label?)
        for (const tx of txBodies) {
            const ov = overlap(lbl.box, tx.box);
            if (!ov) continue;
            labelOverStruct.push({
                labelKind: lbl.kind,
                labelId: lbl.id,
                labelText: lbl.text,
                structId: `tx:${tx.id}`,
                structCpd: 'transporter',
                ox: r1(ov.ox),
                oy: r1(ov.oy),
                area: Math.round(ov.ox * ov.oy),
                suggestMoveLabel: suggestFix(lbl.box, tx.box),
            });
        }
    }

    // 2. Label-over-label collisions
    const labelOverLabel = [];
    for (let i = 0; i < allLabels.length; i++) {
        for (let j = i + 1; j < allLabels.length; j++) {
            const a = allLabels[i], b = allLabels[j];
            const ov = overlap(a.box, b.box);
            if (!ov) continue;
            labelOverLabel.push({
                aKind: a.kind, aId: a.id, aText: a.text,
                bKind: b.kind, bId: b.id, bText: b.text,
                ox: r1(ov.ox), oy: r1(ov.oy),
                area: Math.round(ov.ox * ov.oy),
                suggestMoveB: suggestFix(b.box, a.box),
            });
        }
    }

    // 3. Cofactor label/structure over enzyme labels, metabolite labels, metabolite structures, and other cofactors
    const cofactorCollisions = [];
    for (const cf of allCofItems) {
        // Check over enzyme labels (highest priority)
        for (const el of enzymeLabels) {
            const ov = overlap(cf.box, el.box);
            if (!ov) continue;
            cofactorCollisions.push({
                type: 'cofactor-over-enzyme',
                cofKind: cf.kind,
                cofId: cf.id,
                cofText: cf.text,
                edgeId: cf.edgeId,
                cofactorId: cf.cofactorId,
                otherKind: el.kind,
                otherId: el.id,
                otherText: el.text,
                ox: r1(ov.ox), oy: r1(ov.oy),
                area: Math.round(ov.ox * ov.oy),
                suggestMoveCof: suggestFix(cf.box, el.box),
            });
        }
        // Check over metabolite labels & annotations
        for (const nl of [...nodeLabels, ...regionHeaders, ...txLabels, ...annotations]) {
            const ov = overlap(cf.box, nl.box);
            if (!ov) continue;
            cofactorCollisions.push({
                type: 'cofactor-over-label',
                cofKind: cf.kind,
                cofId: cf.id,
                cofText: cf.text,
                edgeId: cf.edgeId,
                cofactorId: cf.cofactorId,
                otherKind: nl.kind,
                otherId: nl.id,
                otherText: nl.text,
                ox: r1(ov.ox), oy: r1(ov.oy),
                area: Math.round(ov.ox * ov.oy),
                suggestMoveCof: suggestFix(cf.box, nl.box),
            });
        }
        // Check over metabolite structures
        for (const stItem of structures) {
            const ov = overlap(cf.box, stItem.box);
            if (!ov) continue;
            cofactorCollisions.push({
                type: 'cofactor-over-struct',
                cofKind: cf.kind,
                cofId: cf.id,
                cofText: cf.text,
                edgeId: cf.edgeId,
                cofactorId: cf.cofactorId,
                otherKind: 'node-struct',
                otherId: stItem.id,
                otherText: stItem.cpd,
                ox: r1(ov.ox), oy: r1(ov.oy),
                area: Math.round(ov.ox * ov.oy),
                suggestMoveCof: suggestFix(cf.box, stItem.box),
            });
        }
    }
    // Also cofactor-vs-cofactor (skip text label immediately attached to its own cofactor struct)
    for (let i = 0; i < allCofItems.length; i++) {
        for (let j = i + 1; j < allCofItems.length; j++) {
            const a = allCofItems[i], b = allCofItems[j];
            if (a.edgeId === b.edgeId && a.cofactorId === b.cofactorId && a.kind !== b.kind) continue;
            const ov = overlap(a.box, b.box);
            if (!ov) continue;
            cofactorCollisions.push({
                type: 'cofactor-over-cofactor',
                cofKind: a.kind,
                cofId: a.id,
                cofText: a.text,
                edgeId: a.edgeId,
                cofactorId: a.cofactorId,
                otherKind: b.kind,
                otherId: b.id,
                otherText: b.text,
                ox: r1(ov.ox), oy: r1(ov.oy),
                area: Math.round(ov.ox * ov.oy),
                suggestMoveCof: suggestFix(b.box, a.box),
            });
        }
    }

    // 4. Out-of-bounds / clipped canvas overflows
    const overflows = [];
    const checkOob = (item) => {
        const b = item.box;
        const left = b.x < -0.5 ? -b.x : 0;
        const top = b.y < -0.5 ? -b.y : 0;
        const right = b.x2 > canvasW + 0.5 ? b.x2 - canvasW : 0;
        const bottom = b.y2 > canvasH + 0.5 ? b.y2 - canvasH : 0;
        if (left > 0 || top > 0 || right > 0 || bottom > 0) {
            let dx = 0, dy = 0;
            if (left > 0) dx = Math.ceil(left + 6);
            else if (right > 0) dx = -Math.ceil(right + 6);
            if (top > 0) dy = Math.ceil(top + 6);
            else if (bottom > 0) dy = -Math.ceil(bottom + 6);
            overflows.push({
                kind: item.kind,
                id: item.id,
                text: item.text || '',
                box: fmtBox(b),
                canvas: [canvasW, canvasH],
                clip: { left: r1(left), top: r1(top), right: r1(right), bottom: r1(bottom) },
                suggestShift: { dx, dy },
            });
        }
    };
    [...structures, ...allLabels, ...txBodies, ...allCofItems].forEach(checkOob);

    // 5. Membrane bilayer gap check around transporters
    const membraneIssues = [];
    const showMem = Boolean(pw && pw.canvas && pw.canvas.showMembrane);
    const memLayer = svg.querySelector('#membrane_bilayer');
    if (showMem) {
        const memY = (pw && pw.canvas && pw.canvas.membraneY) || 165;
        const memH = (pw && pw.canvas && pw.canvas.membraneHeight) || 46;
        const circles = memLayer ? Array.from(memLayer.querySelectorAll('circle')) : [];
        if (circles.length === 0) {
            membraneIssues.push({ type: 'missing-bilayer', detail: 'showMembrane=true but 0 lipid headgroups rendered' });
        } else {
            const topHeads = [];
            for (const c of circles) {
                const cx = parseFloat(c.getAttribute('cx') || '0');
                const cy = parseFloat(c.getAttribute('cy') || '0');
                const r = parseFloat(c.getAttribute('r') || '4.5');
                if (cy < memY + memH / 2) topHeads.push(cx);
                for (const tx of txBodies) {
                    const tb = tx.box;
                    // Check lipid headgroup intruding inside transporter's membrane-spanning rect
                    // (use generous vertical overlap within membrane band)
                    if (cy + r > memY && cy - r < memY + memH &&
                        cx + r > tb.x + 2 && cx - r < tb.x2 - 2) {
                        // Only flag if there is an opaque/solid transporter element directly at this x
                        // Check if it lies inside the central transmembrane span
                        const txData = (pw.transporters || []).find(t => t.id === tx.id);
                        const halfExpected = txData ? (
                            txData.archetype === 'abc_5sub' ? 28 :
                            txData.archetype === 'abc_fused' ? 20 :
                            txData.archetype === 'pts' ? 22 :
                            txData.archetype === 'mfs' ? 18 : 18
                        ) : 18;
                        if (txData && cx > txData.x - halfExpected + 2 && cx < txData.x + halfExpected - 2) {
                            membraneIssues.push({
                                type: 'lipid-inside-transporter',
                                txId: tx.id,
                                lipidX: r1(cx),
                                lipidY: r1(cy),
                                txCenterX: txData.x,
                                expectedHalfGap: halfExpected,
                            });
                        }
                    }
                }
            }
            topHeads.sort((a, b) => a - b);
            // Check every gap between consecutive top-leaflet lipids
            const txList = (pw && pw.transporters) || [];
            for (let i = 1; i < topHeads.length; i++) {
                const a = topHeads[i - 1], b = topHeads[i];
                const gap = b - a;
                if (gap > 16.0) {
                    // Check which transporter(s) fall in [a, b]
                    const covering = txList.filter(t => t.x > a - 10 && t.x < b + 10);
                    if (covering.length === 0) {
                        membraneIssues.push({
                            type: 'unexpected-bilayer-gap',
                            x0: r1(a), x1: r1(b), gap: r1(gap),
                            detail: 'Gap >16px with no transporter inside',
                        });
                    } else if (gap > 140 && covering.length === 1) {
                        membraneIssues.push({
                            type: 'oversized-transporter-gap',
                            txId: covering[0].id,
                            x0: r1(a), x1: r1(b), gap: r1(gap),
                        });
                    }
                }
            }
            // Also verify every transporter actually creates a bilayer gap around tx.x
            for (const t of txList) {
                const inside = topHeads.filter(x => Math.abs(x - t.x) < 10);
                if (inside.length > 0) {
                    membraneIssues.push({
                        type: 'no-bilayer-gap-for-transporter',
                        txId: t.id,
                        txX: t.x,
                        lipidsAtCenter: inside.map(r1),
                    });
                }
            }
        }
    }

    return {
        pathwayId: pw ? pw.id : '?',
        canvas: [canvasW, canvasH],
        counts: {
            structures: structures.length,
            nodeLabels: nodeLabels.length,
            enzymeLabels: enzymeLabels.length,
            regionHeaders: regionHeaders.length,
            txBodies: txBodies.length,
            txLabels: txLabels.length,
            annotations: annotations.length,
            cofactorArcs: cofactorArcs.length,
            cofactorLabels: cofactorLabels.length,
            cofactorStructs: cofactorStructs.length,
        },
        labelOverStruct,
        labelOverLabel,
        cofactorCollisions,
        overflows,
        membraneIssues,
    };
}
"""


def set_mode(page: Page, mode: str, expand: bool = False) -> None:
    """Switch cofactor mode and expand toggle cleanly via UI buttons."""
    btn = page.locator(f"#cofactor-mode-group button[data-cofactor-mode='{mode}']")
    btn.click()
    page.wait_for_timeout(120)

    exp_btn = page.locator("#btn-toggle-expand")
    pressed = exp_btn.get_attribute("aria-pressed") == "true"
    if pressed != expand:
        exp_btn.click()
        page.wait_for_timeout(180)
    page.wait_for_timeout(200)


def load_pathway(page: Page, pw_id: str) -> bool:
    ok = page.evaluate(f"() => Boolean(globalThis.SpnApp.loadPathwayById({json.dumps(pw_id)}))")
    if ok:
        page.wait_for_timeout(250)
    return bool(ok)


def run_audit(page: Page, label: str) -> dict[str, Any]:
    res = page.evaluate(AUDIT_JS, {"minOx": MIN_OX, "minOy": MIN_OY, "clearPad": CLEAR_PAD})
    res["viewLabel"] = label
    return res


def summarize_view(res: dict[str, Any]) -> str:
    if "error" in res:
        return f"ERROR: {res['error']}"
    c = res["counts"]
    n_ls = len(res["labelOverStruct"])
    n_ll = len(res["labelOverLabel"])
    n_cf_enz = sum(1 for x in res["cofactorCollisions"] if x["type"] == "cofactor-over-enzyme")
    n_cf_other = len(res["cofactorCollisions"]) - n_cf_enz
    n_oob = len(res["overflows"])
    n_mem = len(res["membraneIssues"])
    status = "PASS" if (n_ls + n_ll + n_cf_enz + n_cf_other + n_oob + n_mem) == 0 else "ISSUES"
    return (
        f"[{status}] {res['viewLabel']:32s} "
        f"canvas={res['canvas'][0]}x{res['canvas'][1]} "
        f"n={c['structures']:2d} lab={c['nodeLabels']+c['enzymeLabels']:2d} cf={c['cofactorArcs']:2d} | "
        f"L/S={n_ls} L/L={n_ll} CF/E={n_cf_enz} CF/O={n_cf_other} OOB={n_oob} MEM={n_mem}"
    )


def print_issues(res: dict[str, Any], max_per_cat: int = 8) -> None:
    if res["labelOverStruct"]:
        print("  Label-over-Structure:")
        for x in res["labelOverStruct"][:max_per_cat]:
            print(f"    - {x['labelKind']}:{x['labelId']} ({x['labelText']!r}) OVER {x['structId']} ({x['structCpd']}) "
                  f"ox={x['ox']} oy={x['oy']} area={x['area']}px² | move label ({x['suggestMoveLabel']['dx']:+d}, {x['suggestMoveLabel']['dy']:+d})")
        if len(res["labelOverStruct"]) > max_per_cat:
            print(f"    ... (+{len(res['labelOverStruct']) - max_per_cat} more)")
    if res["labelOverLabel"]:
        print("  Label-over-Label:")
        for x in res["labelOverLabel"][:max_per_cat]:
            print(f"    - {x['aKind']}:{x['aId']} ({x['aText']!r}) OVER {x['bKind']}:{x['bId']} ({x['bText']!r}) "
                  f"ox={x['ox']} oy={x['oy']} area={x['area']}px² | move {x['bId']} ({x['suggestMoveB']['dx']:+d}, {x['suggestMoveB']['dy']:+d})")
        if len(res["labelOverLabel"]) > max_per_cat:
            print(f"    ... (+{len(res['labelOverLabel']) - max_per_cat} more)")
    if res["cofactorCollisions"]:
        print("  Cofactor collisions:")
        for x in sorted(res["cofactorCollisions"], key=lambda d: (0 if d["type"] == "cofactor-over-enzyme" else 1, -d["area"]))[:max_per_cat]:
            print(f"    - [{x['type']}] {x['cofId']} ({x['cofText']!r}) OVER {x['otherKind']}:{x['otherId']} ({x['otherText']!r}) "
                  f"ox={x['ox']} oy={x['oy']} area={x['area']}px² | move cof ({x['suggestMoveCof']['dx']:+d}, {x['suggestMoveCof']['dy']:+d})")
        if len(res["cofactorCollisions"]) > max_per_cat:
            print(f"    ... (+{len(res['cofactorCollisions']) - max_per_cat} more)")
    if res["overflows"]:
        print("  Out-of-Bounds / Clipped:")
        for x in res["overflows"][:max_per_cat]:
            print(f"    - {x['kind']}:{x['id']} ({x['text']!r}) box={x['box']} canvas={x['canvas']} clip={x['clip']} "
                  f"| shift ({x['suggestShift']['dx']:+d}, {x['suggestShift']['dy']:+d})")
        if len(res["overflows"]) > max_per_cat:
            print(f"    ... (+{len(res['overflows']) - max_per_cat} more)")
    if res["membraneIssues"]:
        print("  Membrane bilayer issues:")
        for x in res["membraneIssues"][:max_per_cat]:
            print(f"    - {x}")
        if len(res["membraneIssues"]) > max_per_cat:
            print(f"    ... (+{len(res['membraneIssues']) - max_per_cat} more)")


def main() -> int:
    only_filter = None
    if len(sys.argv) >= 3 and sys.argv[1] == "--only":
        only_filter = sys.argv[2].lower()

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    port = find_free_port()
    base_url = f"http://127.0.0.1:{port}/"
    proc = subprocess.Popen(
        [sys.executable, str(ROOT / "serve.py"), "--port", str(port)],
        cwd=str(ROOT),
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )

    all_results: list[dict[str, Any]] = []
    try:
        wait_for_server(base_url)
        with sync_playwright() as p:
            browser = p.chromium.launch(headless=True, executable_path=CHROME_PATH)
            context = browser.new_context(viewport={"width": 1440, "height": 900})
            page = context.new_page()
            page.goto(base_url, wait_until="networkidle")
            wait_for_app_ready(page)

            def wanted(label: str) -> bool:
                return only_filter is None or only_filter in label.lower()

            # 1. fig_s13a in ALL 4 modes
            if any(wanted(m) for m in ("fig_s13a [minimal]", "fig_s13a [curved]", "fig_s13a [structures]", "fig_s13a [expanded]")):
                load_pathway(page, "fig_s13a")
                for mode_label, mode, expand in [
                    ("fig_s13a [minimal]", "minimal", False),
                    ("fig_s13a [curved]", "curved", False),
                    ("fig_s13a [structures]", "structures", False),
                    ("fig_s13a [expanded]", "curved", True),
                ]:
                    if not wanted(mode_label):
                        continue
                    set_mode(page, mode, expand=expand)
                    res = run_audit(page, mode_label)
                    all_results.append(res)
                    print(summarize_view(res))
                    print_issues(res)

            # Reset to minimal & collapsed for clean baseline checks across other pathways
            set_mode(page, "minimal", expand=False)

            # 2. Other featured pathways (minimal + curved check)
            for pw_id in FEATURED_SINGLE:
                if not (wanted(f"{pw_id} [minimal]") or wanted(f"{pw_id} [curved]")):
                    continue
                if not load_pathway(page, pw_id):
                    print(f"[MISSING] {pw_id}")
                    continue
                if wanted(f"{pw_id} [minimal]"):
                    set_mode(page, "minimal", expand=False)
                    res = run_audit(page, f"{pw_id} [minimal]")
                    all_results.append(res)
                    print(summarize_view(res))
                    print_issues(res)

                if wanted(f"{pw_id} [curved]"):
                    set_mode(page, "curved", expand=False)
                    res_c = run_audit(page, f"{pw_id} [curved]")
                    all_results.append(res_c)
                    print(summarize_view(res_c))
                    print_issues(res_c)

            # 3. All 5 CAZy pathways (minimal)
            for pw_id in CAZY_PATHWAYS:
                if not wanted(f"{pw_id} [minimal]"):
                    continue
                if not load_pathway(page, pw_id):
                    print(f"[MISSING] {pw_id}")
                    continue
                set_mode(page, "minimal", expand=False)
                res = run_audit(page, f"{pw_id} [minimal]")
                all_results.append(res)
                print(summarize_view(res))
                print_issues(res)

            # 4. Sample of 10 KEGG pathways from atlas_pathways.json (minimal)
            for pw_id in KEGG_SAMPLE:
                if not wanted(f"{pw_id} [minimal]"):
                    continue
                if not load_pathway(page, pw_id):
                    print(f"[MISSING] {pw_id}")
                    continue
                set_mode(page, "minimal", expand=False)
                res = run_audit(page, f"{pw_id} [minimal]")
                all_results.append(res)
                print(summarize_view(res))
                print_issues(res)

            browser.close()
    finally:
        proc.terminate()
        try:
            proc.wait(timeout=5)
        except subprocess.TimeoutExpired:
            proc.kill()
            proc.wait(timeout=3)

    OUT_JSON.write_text(json.dumps(all_results, indent=2), encoding="utf-8")

    # Totals
    totals = {
        "views": len(all_results),
        "labelOverStruct": sum(len(r.get("labelOverStruct", [])) for r in all_results),
        "labelOverLabel": sum(len(r.get("labelOverLabel", [])) for r in all_results),
        "cofactorOverEnzyme": sum(
            1 for r in all_results for x in r.get("cofactorCollisions", []) if x["type"] == "cofactor-over-enzyme"
        ),
        "cofactorOther": sum(
            1 for r in all_results for x in r.get("cofactorCollisions", []) if x["type"] != "cofactor-over-enzyme"
        ),
        "overflows": sum(len(r.get("overflows", [])) for r in all_results),
        "membraneIssues": sum(len(r.get("membraneIssues", [])) for r in all_results),
    }
    print("\n=== TOTALS ===")
    print(json.dumps(totals, indent=2))
    print(f"Report saved to: {OUT_JSON}")
    total_issues = (
        totals["labelOverStruct"]
        + totals["labelOverLabel"]
        + totals["cofactorOverEnzyme"]
        + totals["cofactorOther"]
        + totals["overflows"]
        + totals["membraneIssues"]
    )
    return 0 if total_issues == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
