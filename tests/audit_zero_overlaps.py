#!/usr/bin/env python3
"""Ruthless Full-Catalog Zero-Overlap Geometric & Sidebar Polish Auditor.

Sweeps 100% of pathways in the D39 Pathway Studio sidebar (every Featured,
every CAZy, and EVERY Atlas pathway — zero sampling) in a single headless
Chrome session (<12s) and enforces ZERO violations across:

Geometric Checks (live DOM SVG CTM + getPointAtLength every 3 px):
  1. line_over_structure      (target: 0)
  2. line_over_text           (target: 0)
  3. collinear_line_overlap   (target: 0)
  4. structure_over_structure (target: 0)
  5. text_over_structure      (target: 0, > 4 px^2)
  6. text_over_text           (target: 0, > 2 px^2)
  7. out_of_bounds            (target: 0, outside [2, W-2] x [2, H-2])

Sidebar & Taxonomy Polish Checks:
  8. sidebar_ellipsis         (target: 0, no "..." / "…" or CSS ellipsis clipping)
  9. sidebar_fig_s13_prefix   (target: 0, no primary title starting with "Fig. S13")
 10. sidebar_raw_spd_code     (target: 0, no raw spd00xxx code in titles OR subtitles)
 11. spurious_kegg_maps       (target: 0, no non-pneumococcal plant/xenobiotic/autotrophic/
                               TCA/porphyrin/012xx overview KEGG maps)
 12. atlas_aspect_ratio       (target: 0, width / height >= 0.80 — no tall skyscrapers)

Usage:
    /Users/shamlokto/.local/bin/uv run --offline --with playwright python tests/audit_zero_overlaps.py
"""
from __future__ import annotations

import argparse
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
DEFAULT_OUT_JSON = ROOT / "tests" / "output" / "audit_zero_overlaps.json"

GEOM_KEYS = [
    "line_over_structure",
    "line_over_text",
    "collinear_line_overlap",
    "structure_over_structure",
    "text_over_structure",
    "text_over_text",
    "out_of_bounds",
]

SIDEBAR_KEYS = [
    "sidebar_ellipsis",
    "sidebar_fig_s13_prefix",
    "sidebar_raw_spd_code",
    "spurious_kegg_maps",
    "atlas_aspect_ratio",
]


def find_free_port() -> int:
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
        s.bind(("127.0.0.1", 0))
        return int(s.getsockname()[1])


def wait_for_server(url: str, timeout: float = 15.0) -> None:
    opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
    health_url = url.rstrip("/") + "/api/health"
    deadline = time.time() + timeout
    last_err = None
    while time.time() < deadline:
        try:
            with opener.open(health_url, timeout=1.0) as resp:
                if resp.status < 500:
                    return
        except Exception as exc:
            last_err = exc
            time.sleep(0.03)
    raise RuntimeError(f"Server did not start at {url}: {last_err}")


def wait_for_app_ready(page: Page, timeout: int = 30000) -> None:
    page.wait_for_selector("#pathway-svg", timeout=timeout)
    page.wait_for_function(
        """() => {
            const st = globalThis.SpnApp && globalThis.SpnApp.getState ? globalThis.SpnApp.getState() : null;
            const api = globalThis.__spnApp || null;
            const hasStateLists = st && (
                (st.featuredPathways && st.featuredPathways.length > 0) ||
                (st.cazyPathways && st.cazyPathways.length > 0) ||
                (st.keggPathways && st.keggPathways.length > 0)
            );
            const hasApiIds = api && api.getAllPathwayIds && api.getAllPathwayIds().length > 0;
            const hasDomItems = document.querySelectorAll('[data-pw-id]').length > 0;
            const hasSvg = document.querySelectorAll('#pathway-svg #labels_and_annotations text, #pathway-svg #chem_structures g').length > 0;
            return Boolean((hasStateLists || hasApiIds || hasDomItems) && hasSvg);
        }""",
        timeout=timeout,
    )


FULL_SWEEP_JS = r"""
(opts) => {
    const onlyFilter = opts && opts.only ? String(opts.only).toLowerCase() : null;
    const t0 = performance.now();

    // -------------------------------------------------------------------------
    // 1. SIDEBAR & TAXONOMY POLISH AUDIT
    // -------------------------------------------------------------------------
    // Ensure drawer is open and Pathways/Atlas tab is active so sidebar titles are rendered & visible
    const drawerEl = document.getElementById('drawer-left');
    if (drawerEl && drawerEl.classList.contains('is-collapsed')) {
        const toggleBtn = document.getElementById('btn-toggle-drawer');
        if (toggleBtn) toggleBtn.click();
        else drawerEl.classList.remove('is-collapsed');
    }
    const pwTab = document.querySelector('.drawer-tab[data-tab="pathways"], .drawer-tab[data-tab="atlas"]');
    if (pwTab && !pwTab.classList.contains('is-active')) {
        pwTab.click();
    }
    // Clear any search filter if present
    const searchInput = document.getElementById('atlas-search') || document.getElementById('pathway-search');
    if (searchInput && searchInput.value) {
        searchInput.value = '';
        searchInput.dispatchEvent(new Event('input', { bubbles: true }));
    }
    // Expand any collapsed <details> or collapsible chapter headers in sidebar so all items are visible
    document.querySelectorAll('#drawer-left details:not([open])').forEach(d => { d.open = true; });
    document.querySelectorAll('#drawer-left [aria-expanded="false"]').forEach(btn => {
        if (btn.id !== 'btn-toggle-drawer') {
            try { btn.click(); } catch (_) {}
        }
    });

    const st = globalThis.SpnApp && globalThis.SpnApp.getState ? globalThis.SpnApp.getState() : null;
    const api = globalThis.__spnApp || null;

    // Collect full catalog from state + DOM sidebar
    const catalogMap = new Map(); // id -> { id, group, pwObj, domTitle, domSub, domClipped }

    const registerPw = (pw, group) => {
        if (!pw || !pw.id) return;
        const existing = catalogMap.get(pw.id);
        if (!existing) {
            catalogMap.set(pw.id, {
                id: pw.id,
                group,
                pwObj: pw,
                dataTitle: pw.title || '',
                dataShortTitle: pw.shortTitle || '',
                dataSubtitle: pw.subtitle || '',
                domTitle: null,
                domSub: null,
                domClipped: false,
                domClipDetail: null,
            });
        } else if (!existing.pwObj) {
            existing.pwObj = pw;
        }
    };

    if (st) {
        (st.featuredPathways || []).forEach(p => registerPw(p, 'featured'));
        (st.cazyPathways || []).forEach(p => registerPw(p, 'cazy'));
        (st.keggPathways || []).forEach(p => registerPw(p, 'atlas'));
        (st.atlasPathways || []).forEach(p => registerPw(p, 'atlas'));
        (st.allPathways || []).forEach(p => {
            const cat = String(p.category || '').toLowerCase();
            const grp = cat === 'featured' ? 'featured' : (cat === 'cazy' || p.id.startsWith('cazy_') ? 'cazy' : 'atlas');
            registerPw(p, grp);
        });
    }

    // Inspect every sidebar pathway item in the DOM
    const sidebarItems = Array.from(document.querySelectorAll('#drawer-left .pathway-item, #drawer-left [data-pw-id]'));
    for (const item of sidebarItems) {
        const id = item.getAttribute('data-pw-id') || '';
        if (!id) continue;
        const titleEl = item.querySelector('.pathway-item-title, .pw-title') || item;
        const subEl = item.querySelector('.pathway-item-sub, .pw-subtitle, .pw-sub');
        const domTitle = (titleEl.textContent || '').replace(/\s+/g, ' ').trim();
        const domSub = subEl ? (subEl.textContent || '').replace(/\s+/g, ' ').trim() : '';

        // Check visual CSS truncation (ellipsis / hidden overflow clipping)
        const cs = window.getComputedStyle(titleEl);
        const horizClip = (cs.overflowX === 'hidden' || cs.overflow === 'hidden') &&
            (titleEl.clientWidth > 0) && (titleEl.scrollWidth > titleEl.clientWidth + 1.5);
        const vertClip = (cs.overflowY === 'hidden' || cs.overflow === 'hidden') &&
            (titleEl.clientHeight > 0) && (titleEl.scrollHeight > titleEl.clientHeight + 2.5);

        let group = 'atlas';
        if (item.closest('#list-featured, #sec-featured') || id.startsWith('fig_s13')) group = 'featured';
        else if (item.closest('#list-cazy, #sec-cazy') || id.startsWith('cazy_')) group = 'cazy';

        if (!catalogMap.has(id)) {
            catalogMap.set(id, {
                id,
                group,
                pwObj: null,
                dataTitle: domTitle,
                dataShortTitle: domTitle,
                dataSubtitle: domSub,
                domTitle,
                domSub,
                domClipped: horizClip || vertClip,
                domClipDetail: horizClip
                    ? `scrollWidth(${Math.round(titleEl.scrollWidth)}) > clientWidth(${Math.round(titleEl.clientWidth)})`
                    : (vertClip ? `scrollHeight(${Math.round(titleEl.scrollHeight)}) > clientHeight(${Math.round(titleEl.clientHeight)})` : null),
            });
        } else {
            const entry = catalogMap.get(id);
            entry.domTitle = domTitle;
            entry.domSub = domSub;
            entry.domClipped = horizClip || vertClip;
            entry.domClipDetail = horizClip
                ? `scrollWidth(${Math.round(titleEl.scrollWidth)}) > clientWidth(${Math.round(titleEl.clientWidth)})`
                : (vertClip ? `scrollHeight(${Math.round(titleEl.scrollHeight)}) > clientHeight(${Math.round(titleEl.clientHeight)})` : null);
        }
    }

    if (api && typeof api.getAllPathwayIds === 'function') {
        for (const id of api.getAllPathwayIds()) {
            if (!catalogMap.has(id)) {
                const grp = id.startsWith('cazy_') ? 'cazy' : 'atlas';
                catalogMap.set(id, {
                    id, group: grp, pwObj: null,
                    dataTitle: '', dataShortTitle: '', dataSubtitle: '',
                    domTitle: null, domSub: null, domClipped: false, domClipDetail: null,
                });
            }
        }
    }

    const sidebarViolations = {
        sidebar_ellipsis: [],
        sidebar_fig_s13_prefix: [],
        sidebar_raw_spd_code: [],
        spurious_kegg_maps: [],
        atlas_aspect_ratio: [],
    };

    const BANNED_SPURIOUS_TERMS = [
        'validamycin',
        'plant secondary',
        'carbapenem',
        'staurosporine',
        'neomycin',
        'calvin cycle',
        'other carbon fixation',
        'methane metabolism',
        'citrate cycle',
        'porphyrin metabolism',
    ];

    const BANNED_SPURIOUS_IDS = new Set([
        'spd00525', 'spd00999', 'spd00332', 'spd00362', 'spd00521',
        'spd00524', 'spd00404', 'spd00940', 'spd00552',
        'spd00710', 'spd00720', 'spd00680', 'spd00020', 'spd00860',
        'spd01212', 'spd01232', 'spd01250',
    ]);

    for (const entry of catalogMap.values()) {
        if (onlyFilter && !entry.id.toLowerCase().includes(onlyFilter)) {
            continue;
        }
        const primaryTitle = entry.domTitle !== null ? entry.domTitle : (entry.dataShortTitle || entry.dataTitle || '');
        const primarySub = entry.domSub !== null ? entry.domSub : (entry.dataSubtitle || '');
        const titlesToCheck = [primaryTitle, entry.dataTitle, entry.dataShortTitle].filter(Boolean);

        // 8a. Literal ellipsis ("…" or "...") or CSS overflow ellipsis clipping in visible sidebar title
        const hasLiteralEllipsis = primaryTitle.includes('\u2026') || primaryTitle.includes('...')
            || (entry.dataShortTitle && (entry.dataShortTitle.includes('\u2026') || entry.dataShortTitle.includes('...')))
            || (entry.dataTitle && (entry.dataTitle.includes('\u2026') || entry.dataTitle.includes('...')));
        if (hasLiteralEllipsis || entry.domClipped) {
            sidebarViolations.sidebar_ellipsis.push({
                pathwayId: entry.id,
                domTitle: entry.domTitle,
                dataTitle: entry.dataTitle,
                dataShortTitle: entry.dataShortTitle,
                reason: hasLiteralEllipsis ? 'literal_ellipsis_in_title' : `css_truncated (${entry.domClipDetail})`,
            });
        }

        // 8b. Primary pathway title starting with "Fig. S13"
        if (/^\s*fig\.?\s*s13/i.test(primaryTitle) || /^\s*fig\.?\s*s13/i.test(entry.dataTitle || '') || /^\s*fig\.?\s*s13/i.test(entry.dataShortTitle || '')) {
            sidebarViolations.sidebar_fig_s13_prefix.push({
                pathwayId: entry.id,
                domTitle: entry.domTitle,
                dataTitle: entry.dataTitle,
                dataShortTitle: entry.dataShortTitle,
            });
        }

        // 8c. Primary pathway title OR subtitle containing raw spd00xxx / spd01xxx code
        if (
            /\(?\bspd\d{5}\b\)?/i.test(primaryTitle) ||
            /\(?\bspd\d{5}\b\)?/i.test(entry.dataTitle || '') ||
            /\(?\bspd\d{5}\b\)?/i.test(entry.dataShortTitle || '') ||
            /\(?\bspd\d{5}\b\)?/i.test(primarySub) ||
            /\(?\bspd\d{5}\b\)?/i.test(entry.dataSubtitle || '')
        ) {
            sidebarViolations.sidebar_raw_spd_code.push({
                pathwayId: entry.id,
                domTitle: entry.domTitle,
                domSub: entry.domSub,
                dataTitle: entry.dataTitle,
                dataSubtitle: entry.dataSubtitle,
            });
        }

        // 8d. Spurious non-pneumococcal plant/xenobiotic/autotrophic/TCA/porphyrin/012xx overview KEGG maps
        const idLower = entry.id.toLowerCase();
        if (BANNED_SPURIOUS_IDS.has(idLower)) {
            sidebarViolations.spurious_kegg_maps.push({
                pathwayId: entry.id,
                matchedTerm: `banned_id:${idLower}`,
                title: primaryTitle || entry.dataTitle,
            });
        } else {
            const combinedHay = `${entry.id} ${titlesToCheck.join(' ')}`.toLowerCase();
            for (const term of BANNED_SPURIOUS_TERMS) {
                if (combinedHay.includes(term)) {
                    sidebarViolations.spurious_kegg_maps.push({
                        pathwayId: entry.id,
                        matchedTerm: term,
                        title: primaryTitle || entry.dataTitle,
                    });
                    break;
                }
            }
        }
    }

    // -------------------------------------------------------------------------
    // 2. MODE & PATHWAY SWITCHING HELPERS
    // -------------------------------------------------------------------------
    function selectPathwaySync(id) {
        if (api && typeof api.selectPathway === 'function') {
            const r = api.selectPathway(id);
            if (r !== false) return true;
        }
        if (typeof globalThis.__spnSelectPathway === 'function') {
            const r = globalThis.__spnSelectPathway(id);
            if (r !== false) return true;
        }
        if (globalThis.SpnApp && typeof globalThis.SpnApp.loadPathwayById === 'function') {
            if (globalThis.SpnApp.loadPathwayById(id)) return true;
        }
        const btn = document.querySelector(`[data-pw-id="${CSS.escape(id)}"]`);
        if (btn) {
            btn.click();
            return true;
        }
        return false;
    }

    function setViewConfigSync(cofactorMode, fullCofactors, cazyBadges, expanded) {
        const curSt = globalThis.SpnApp && globalThis.SpnApp.getState ? globalThis.SpnApp.getState() : null;

        // 1. Cofactor mode (only call when changed!)
        const activeCf = curSt ? curSt.cofactorMode : null;
        if (activeCf !== cofactorMode) {
            if (api && typeof api.setCofactorMode === 'function') {
                api.setCofactorMode(cofactorMode);
            } else {
                const modeBtn = document.querySelector(`#cofactor-mode-group [data-cofactor-mode="${cofactorMode}"], [data-cofactor-mode="${cofactorMode}"]`);
                if (modeBtn && !modeBtn.classList.contains('is-active')) {
                    modeBtn.click();
                }
            }
        }

        // 2. Compact vs full cofactor structures (only call when changed!)
        if (cofactorMode === 'structures') {
            const activeFull = curSt ? Boolean(curSt.fullCofactorStructures) : null;
            if (activeFull !== Boolean(fullCofactors)) {
                if (api && typeof api.setFullCofactors === 'function') {
                    api.setFullCofactors(Boolean(fullCofactors));
                } else {
                    const detBtn = document.getElementById('btn-cofactor-detail');
                    if (detBtn) {
                        const isFull = detBtn.getAttribute('aria-pressed') === 'true';
                        if (isFull !== Boolean(fullCofactors)) detBtn.click();
                    }
                }
            }
        }

        // 3. CAZy badges (only call when changed!)
        const activeCazy = curSt ? Boolean(curSt.showCazyBadges) : null;
        if (activeCazy !== Boolean(cazyBadges)) {
            if (api && typeof api.setCazyBadges === 'function') {
                api.setCazyBadges(Boolean(cazyBadges));
            } else {
                const cazyBtn = document.getElementById('btn-toggle-cazy');
                if (cazyBtn) {
                    const isOn = cazyBtn.getAttribute('aria-pressed') === 'true';
                    if (isOn !== Boolean(cazyBadges)) cazyBtn.click();
                }
            }
        }

        // 4. Expanded (Steps — only call when changed!)
        const curPw = curSt && curSt.pathway ? curSt.pathway : null;
        const activeExp = curPw ? Boolean(curPw._expandedBranches && Object.keys(curPw._expandedBranches).length > 0) : null;
        if (activeExp !== Boolean(expanded)) {
            const canExpand = !expanded || !curPw || (curPw.edges || []).some(
                e => Array.isArray(e.elementarySteps) && e.elementarySteps.length >= 2
            );
            if (activeExp || canExpand) {
                if (api && typeof api.setExpanded === 'function') {
                    api.setExpanded(Boolean(expanded));
                } else {
                    const expBtn = document.getElementById('btn-toggle-expand');
                    if (expBtn) {
                        const isExp = expBtn.getAttribute('aria-pressed') === 'true';
                        if (isExp !== Boolean(expanded)) expBtn.click();
                    }
                }
            }
        }
    }

    // -------------------------------------------------------------------------
    // 3. LIVE DOM SVG GEOMETRIC AUDITOR
    // -------------------------------------------------------------------------
    function r1(v) { return Math.round(v * 10) / 10; }

    function auditCurrentSvg(pathwayId, modeName) {
        const svg = document.getElementById('pathway-svg');
        if (!svg) return { pathwayId, mode: modeName, error: 'missing #pathway-svg' };

        const curState = globalThis.SpnApp && globalThis.SpnApp.getState ? globalThis.SpnApp.getState() : null;
        const pw = curState && curState.pathway ? curState.pathway : null;

        const vbRaw = (svg.getAttribute('viewBox') || '0 0 1100 760').trim().split(/[\s,]+/).map(Number);
        const canvasW = vbRaw[2] || (pw && pw.canvas ? pw.canvas.width : 1100);
        const canvasH = vbRaw[3] || (pw && pw.canvas ? pw.canvas.height : 760);

        const svgCTM = svg.getCTM();
        const invSvg = svgCTM ? svgCTM.inverse() : null;

        function hasLocalTransform(el) {
            let cur = el;
            while (cur && cur !== svg) {
                if (cur.hasAttribute && cur.hasAttribute('transform')) return true;
                cur = cur.parentNode;
            }
            return false;
        }

        function getRelMatrix(el) {
            if (!invSvg || !hasLocalTransform(el)) return null;
            const ctm = el.getCTM();
            if (!ctm) return null;
            const m = invSvg.multiply(ctm);
            const isIdentity = (
                Math.abs(m.a - 1) < 1e-4 &&
                Math.abs(m.d - 1) < 1e-4 &&
                Math.abs(m.b) < 1e-4 &&
                Math.abs(m.c) < 1e-4 &&
                Math.abs(m.e) < 1e-2 &&
                Math.abs(m.f) < 1e-2
            );
            return isIdentity ? null : m;
        }

        function boxOf(el) {
            if (!el) return null;
            let b;
            try { b = el.getBBox(); } catch (_) { return null; }
            if (!b || !Number.isFinite(b.x) || !Number.isFinite(b.y) || (b.width <= 0.05 && b.height <= 0.05)) {
                return null;
            }
            const m = getRelMatrix(el);
            if (!m) {
                return { x: b.x, y: b.y, w: b.width, h: b.height, x2: b.x + b.width, y2: b.y + b.height };
            }
            const x0 = b.x, y0 = b.y, x1 = b.x + b.width, y1 = b.y + b.height;
            const p0x = m.a * x0 + m.c * y0 + m.e, p0y = m.b * x0 + m.d * y0 + m.f;
            const p1x = m.a * x1 + m.c * y0 + m.e, p1y = m.b * x1 + m.d * y0 + m.f;
            const p2x = m.a * x0 + m.c * y1 + m.e, p2y = m.b * x0 + m.d * y1 + m.f;
            const p3x = m.a * x1 + m.c * y1 + m.e, p3y = m.b * x1 + m.d * y1 + m.f;
            const minX = Math.min(p0x, p1x, p2x, p3x);
            const maxX = Math.max(p0x, p1x, p2x, p3x);
            const minY = Math.min(p0y, p1y, p2y, p3y);
            const maxY = Math.max(p0y, p1y, p2y, p3y);
            return { x: minX, y: minY, w: maxX - minX, h: maxY - minY, x2: maxX, y2: maxY };
        }

        function samplePathEvery3px(pathEl) {
            let totalLen = 0;
            try { totalLen = pathEl.getTotalLength(); } catch (_) { return { totalLen: 0, coords: null, count: 0 }; }
            if (!Number.isFinite(totalLen) || totalLen <= 0.1) return { totalLen: 0, coords: null, count: 0 };

            const m = getRelMatrix(pathEl);
            const steps = Math.floor(totalLen / 3.0) + 1;
            const hasExtraEnd = (steps - 1) * 3.0 < totalLen - 1e-4;
            const count = steps + (hasExtraEnd ? 1 : 0);
            const coords = new Float32Array(count * 3);
            let k = 0;
            for (let i = 0; i < steps; i++) {
                const s = i * 3.0;
                const p = pathEl.getPointAtLength(s);
                if (!m) {
                    coords[k] = p.x; coords[k + 1] = p.y; coords[k + 2] = s;
                } else {
                    coords[k] = m.a * p.x + m.c * p.y + m.e;
                    coords[k + 1] = m.b * p.x + m.d * p.y + m.f;
                    coords[k + 2] = s;
                }
                k += 3;
            }
            if (hasExtraEnd) {
                const pEnd = pathEl.getPointAtLength(totalLen);
                if (!m) {
                    coords[k] = pEnd.x; coords[k + 1] = pEnd.y; coords[k + 2] = totalLen;
                } else {
                    coords[k] = m.a * pEnd.x + m.c * pEnd.y + m.e;
                    coords[k + 1] = m.b * pEnd.x + m.d * pEnd.y + m.f;
                    coords[k + 2] = totalLen;
                }
            }
            return { totalLen, coords, count };
        }

        function cleanStr(el) {
            return (el.textContent || '').replace(/\s+/g, ' ').trim().slice(0, 56);
        }

        // Map edge metadata from state if available
        const edgeMetaMap = {};
        const nodeMetaMap = {};
        const txMetaMap = {};
        if (pw) {
            for (const n of pw.nodes || []) nodeMetaMap[n.id] = n;
            for (const e of pw.edges || []) edgeMetaMap[e.id] = e;
            for (const t of pw.transporters || []) txMetaMap[t.id] = t;
        }
        const memY = (pw && pw.canvas && pw.canvas.membraneY) || 165;
        const memH = (pw && pw.canvas && pw.canvas.membraneHeight) || 46;
        const showMem = Boolean(pw && pw.canvas && pw.canvas.showMembrane);

        // --- A. Collect structure bboxes ---
        // 1. Node structures (#chem_structures: .chem-mol-wrap, .snfg-node, .snfg-symbol, or node-struct fallback)
        const nodeStructs = [];
        const chemLayer = svg.querySelector('#chem_structures');
        if (chemLayer) {
            chemLayer.querySelectorAll(':scope > g').forEach((g, idx) => {
                const nodeId = g.getAttribute('data-id') || `node_struct_${idx}`;
                const inner = g.querySelector('.chem-mol-wrap, .snfg-node, .snfg-symbol') || g;
                const b = boxOf(inner);
                if (!b) return;
                const cpd = inner.getAttribute('data-node-cpd') || inner.getAttribute('data-cpd')
                    || (nodeMetaMap[nodeId] && nodeMetaMap[nodeId].cpd) || '';
                nodeStructs.push({
                    id: nodeId,
                    nodeId,
                    kind: 'node-struct',
                    cpd,
                    box: b,
                });
            });
        }

        // 2. Transporter cartoons (#transporters > g)
        const txBoxes = [];
        const txLayer = svg.querySelector('#transporters');
        if (txLayer) {
            txLayer.querySelectorAll(':scope > g').forEach((g, idx) => {
                const txId = g.getAttribute('data-id') || `tx_${idx}`;
                const b = boxOf(g);
                if (!b) return;
                const txObj = txMetaMap[txId] || null;
                txBoxes.push({
                    id: `tx:${txId}`,
                    txId,
                    txX: txObj ? txObj.x : (b.x + b.x2) / 2,
                    kind: 'transporter',
                    box: b,
                });
            });
        }

        // 3. Cofactor arcs (#cofactor_arcs)
        const cofactorPaths = [];
        const cofArcLayer = svg.querySelector('#cofactor_arcs');
        if (cofArcLayer) {
            cofArcLayer.querySelectorAll(':scope > g').forEach((g, gIdx) => {
                const edgeId = g.getAttribute('data-edge-id') || '';
                const cofactorId = g.getAttribute('data-cofactor-id') || `cf_${gIdx}`;
                g.querySelectorAll('path').forEach((pEl, pIdx) => {
                    const fill = (pEl.getAttribute('fill') || '').toLowerCase();
                    const isShaft = !fill || fill === 'none' || fill === 'transparent';
                    const sampled = samplePathEvery3px(pEl);
                    if (sampled.count === 0) return;
                    const c = sampled.coords;
                    const last = (sampled.count - 1) * 3;
                    cofactorPaths.push({
                        id: `${edgeId}/${cofactorId}${isShaft ? '' : '#tip' + pIdx}`,
                        edgeId,
                        cofactorId,
                        isShaft,
                        totalLen: sampled.totalLen,
                        coords: c,
                        count: sampled.count,
                        startPt: { x: c[0], y: c[1] },
                        endPt: { x: c[last], y: c[last + 1] },
                    });
                });
            });
        }
        const cofArcShafts = cofactorPaths.filter(c => c.isShaft);

        function matchNearestCofArc(box) {
            const cx = (box.x + box.x2) / 2;
            const cy = (box.y + box.y2) / 2;
            let best = null;
            let bestD = Infinity;
            for (const arc of cofArcShafts) {
                const dStart = Math.hypot(cx - arc.startPt.x, cy - arc.startPt.y);
                const dEnd = Math.hypot(cx - arc.endPt.x, cy - arc.endPt.y);
                const d = Math.min(dStart, dEnd);
                if (d < bestD) { bestD = d; best = arc; }
            }
            return best ? { edgeId: best.edgeId, cofactorId: best.cofactorId } : { edgeId: '', cofactorId: '' };
        }

        // 4. Cofactor 2D structures (#cofactor_structures .chem-mol-wrap, .snfg-node, .snfg-symbol)
        const cofStructs = [];
        const cofStructLayer = svg.querySelector('#cofactor_structures');
        if (cofStructLayer) {
            cofStructLayer.querySelectorAll('.chem-mol-wrap, .snfg-node, .snfg-symbol').forEach((el, idx) => {
                const b = boxOf(el);
                if (!b) return;
                const explicitEdge = el.getAttribute('data-edge-id') || '';
                const explicitCf = el.getAttribute('data-cofactor-id') || '';
                const ref = (explicitEdge || explicitCf)
                    ? { edgeId: explicitEdge, cofactorId: explicitCf }
                    : matchNearestCofArc(b);
                const cpd = el.getAttribute('data-cofactor-cpd') || el.getAttribute('data-cpd') || '';
                cofStructs.push({
                    id: `cfStruct:${ref.edgeId}/${ref.cofactorId}#${idx}(${cpd})`,
                    edgeId: ref.edgeId,
                    cofactorId: ref.cofactorId,
                    cpd,
                    kind: 'cofactor-struct',
                    box: b,
                });
            });
        }

        // --- B. Collect ALL <text> bboxes (excluding atom symbols inside .chem-mol-wrap) ---
        const textBoxes = [];
        // 1. #labels_and_annotations text
        const labLayer = svg.querySelector('#labels_and_annotations');
        if (labLayer) {
            labLayer.querySelectorAll('text').forEach((tEl, idx) => {
                if (tEl.closest('.chem-mol-wrap')) return;
                const txt = cleanStr(tEl);
                if (!txt) return;
                const b = boxOf(tEl);
                if (!b) return;
                const owner = tEl.closest('[data-kind]') || tEl;
                const kind = owner.getAttribute('data-kind') || 'label';
                const dataId = owner.getAttribute('data-id') || `txt_${idx}`;
                textBoxes.push({
                    id: `${kind}:${dataId}`,
                    rawId: dataId,
                    kind,
                    text: txt,
                    txOwnerId: null,
                    box: b,
                });
            });
        }
        // 2. #cofactor_structures text (excluding atom symbols inside .chem-mol-wrap)
        if (cofStructLayer) {
            cofStructLayer.querySelectorAll('text').forEach((tEl, idx) => {
                if (tEl.closest('.chem-mol-wrap')) return;
                const txt = cleanStr(tEl);
                if (!txt) return;
                const b = boxOf(tEl);
                if (!b) return;
                const explicitEdge = tEl.getAttribute('data-edge-id') || '';
                const explicitCf = tEl.getAttribute('data-cofactor-id') || '';
                const ref = (explicitEdge || explicitCf)
                    ? { edgeId: explicitEdge, cofactorId: explicitCf }
                    : matchNearestCofArc(b);
                textBoxes.push({
                    id: `cofactor-text:${ref.edgeId}/${ref.cofactorId}#${idx}`,
                    rawId: `${ref.edgeId}/${ref.cofactorId}`,
                    edgeId: ref.edgeId,
                    cofactorId: ref.cofactorId,
                    kind: 'cofactor-text',
                    text: txt,
                    txOwnerId: null,
                    box: b,
                });
            });
        }
        // 3. #transporters text (subunit badges)
        if (txLayer) {
            txLayer.querySelectorAll('text').forEach((tEl, idx) => {
                const txt = cleanStr(tEl);
                if (!txt) return;
                const b = boxOf(tEl);
                if (!b) return;
                const gOwner = tEl.closest('g[data-id]');
                const txId = gOwner ? gOwner.getAttribute('data-id') : `tx_${idx}`;
                textBoxes.push({
                    id: `tx-sub:${txId}(${txt})`,
                    rawId: txId,
                    kind: 'transporter-subunit-text',
                    text: txt,
                    txOwnerId: txId,
                    box: b,
                });
            });
        }
        // 4. #background_compartments text (Extracellular / Cytoplasm)
        const bgLayer = svg.querySelector('#background_compartments');
        if (bgLayer) {
            bgLayer.querySelectorAll('text').forEach((tEl, idx) => {
                const txt = cleanStr(tEl);
                if (!txt) return;
                const b = boxOf(tEl);
                if (!b) return;
                textBoxes.push({
                    id: `compartment:${txt}`,
                    rawId: `comp_${idx}`,
                    kind: 'compartment-text',
                    text: txt,
                    txOwnerId: null,
                    box: b,
                });
            });
        }

        // --- C. Collect ALL reaction arrow paths (#reaction_arrows path) ---
        const arrowPaths = [];
        const arrowLayer = svg.querySelector('#reaction_arrows');
        if (arrowLayer) {
            arrowLayer.querySelectorAll('path').forEach((pEl, idx) => {
                const gOwner = pEl.closest('g[data-id]');
                const edgeId = (gOwner && gOwner.getAttribute('data-id')) || pEl.getAttribute('data-id') || `arrow_${idx}`;
                const fill = (pEl.getAttribute('fill') || '').toLowerCase();
                const stroke = (pEl.getAttribute('stroke') || '').toLowerCase();
                const isShaft = (!fill || fill === 'none' || fill === 'transparent') && stroke !== 'none';
                const sampled = samplePathEvery3px(pEl);
                if (sampled.count === 0) return;
                const c = sampled.coords;
                const nPts = sampled.count;

                const eMeta = edgeMetaMap[edgeId] || null;
                const fromId = (gOwner && gOwner.getAttribute('data-from')) || (eMeta && eMeta.from) || '';
                const toId = (gOwner && gOwner.getAttribute('data-to')) || (eMeta && eMeta.to) || '';

                // Bounding box of sampled points
                let minX = Infinity, minY = Infinity, maxX = -Infinity, maxY = -Infinity;
                for (let k = 0; k < nPts * 3; k += 3) {
                    const px = c[k], py = c[k + 1];
                    if (px < minX) minX = px;
                    if (py < minY) minY = py;
                    if (px > maxX) maxX = px;
                    if (py > maxY) maxY = py;
                }

                // Detect if this edge is a transmembrane transport arrow passing behind a transporter
                let passThroughTxIds = null;
                if (showMem && txBoxes.length > 0) {
                    const pStartY = c[1];
                    const pEndY = c[(nPts - 1) * 3 + 1];
                    const crossesMem = (pStartY < memY + 6 && pEndY > memY + memH - 6) ||
                                       (pEndY < memY + 6 && pStartY > memY + memH - 6);
                    if (crossesMem) {
                        for (const tx of txBoxes) {
                            if (minX <= tx.box.x2 + 2 && maxX >= tx.box.x - 2) {
                                if (!passThroughTxIds) passThroughTxIds = new Set();
                                passThroughTxIds.add(tx.txId);
                            }
                        }
                    }
                }

                arrowPaths.push({
                    id: isShaft ? edgeId : `${edgeId}#head${idx}`,
                    edgeId,
                    fromId,
                    toId,
                    isShaft,
                    totalLen: sampled.totalLen,
                    coords: c,
                    count: nPts,
                    bbox: { x: minX, y: minY, x2: maxX, y2: maxY },
                    passThroughTxIds,
                });
            });
        }
        const arrowShafts = arrowPaths.filter(a => a.isShaft);

        // ---------------------------------------------------------------------
        // CHECK 1: line_over_structure
        // Any reaction arrow shaft or cofactor arc point falling inside any
        // NON-ENDPOINT node's chemical structure bounding box (shrunk by 2px
        // tolerance, excluding the first/last 10px at source/target anchor ports).
        // ---------------------------------------------------------------------
        const line_over_structure = [];

        for (const arr of arrowShafts) {
            const L = arr.totalLen;
            const c = arr.coords, n3 = arr.count * 3;
            for (const stBox of nodeStructs) {
                if (stBox.nodeId === arr.fromId || stBox.nodeId === arr.toId) continue;
                const sx0 = stBox.box.x + 2.0, sy0 = stBox.box.y + 2.0;
                const sx1 = stBox.box.x2 - 2.0, sy1 = stBox.box.y2 - 2.0;
                if (sx1 <= sx0 || sy1 <= sy0) continue;
                if (arr.bbox.x2 < sx0 || arr.bbox.x > sx1 || arr.bbox.y2 < sy0 || arr.bbox.y > sy1) continue;

                for (let k = 0; k < n3; k += 3) {
                    const ps = c[k + 2];
                    if (L > 20 && (ps < 10.0 || ps > L - 10.0)) continue;
                    const px = c[k], py = c[k + 1];
                    if (px >= sx0 && px <= sx1 && py >= sy0 && py <= sy1) {
                        line_over_structure.push({
                            lineKind: 'reaction-arrow',
                            lineId: arr.edgeId,
                            from: arr.fromId,
                            to: arr.toId,
                            structKind: stBox.kind,
                            structId: stBox.id,
                            cpd: stBox.cpd,
                            at: [r1(px), r1(py)],
                            structBox: [r1(stBox.box.x), r1(stBox.box.y), r1(stBox.box.x2), r1(stBox.box.y2)],
                        });
                        break;
                    }
                }
            }
            // Also check reaction arrow shaft over cofactor 2D structures
            for (const cfBox of cofStructs) {
                const sx0 = cfBox.box.x + 2.0, sy0 = cfBox.box.y + 2.0;
                const sx1 = cfBox.box.x2 - 2.0, sy1 = cfBox.box.y2 - 2.0;
                if (sx1 <= sx0 || sy1 <= sy0) continue;
                if (arr.bbox.x2 < sx0 || arr.bbox.x > sx1 || arr.bbox.y2 < sy0 || arr.bbox.y > sy1) continue;
                for (let k = 0; k < n3; k += 3) {
                    const ps = c[k + 2];
                    if (L > 20 && (ps < 10.0 || ps > L - 10.0)) continue;
                    const px = c[k], py = c[k + 1];
                    if (px >= sx0 && px <= sx1 && py >= sy0 && py <= sy1) {
                        line_over_structure.push({
                            lineKind: 'reaction-arrow',
                            lineId: arr.edgeId,
                            structKind: 'cofactor-struct',
                            structId: cfBox.id,
                            cpd: cfBox.cpd,
                            at: [r1(px), r1(py)],
                            structBox: [r1(cfBox.box.x), r1(cfBox.box.y), r1(cfBox.box.x2), r1(cfBox.box.y2)],
                        });
                        break;
                    }
                }
            }
        }

        // Cofactor arcs over ANY metabolite node structure (and non-owning cofactor 2D structures)
        for (const arc of cofArcShafts) {
            const L = arc.totalLen;
            const c = arc.coords, n3 = arc.count * 3;
            for (const stBox of nodeStructs) {
                const sx0 = stBox.box.x + 2.0, sy0 = stBox.box.y + 2.0;
                const sx1 = stBox.box.x2 - 2.0, sy1 = stBox.box.y2 - 2.0;
                if (sx1 <= sx0 || sy1 <= sy0) continue;
                for (let k = 0; k < n3; k += 3) {
                    const px = c[k], py = c[k + 1];
                    if (px >= sx0 && px <= sx1 && py >= sy0 && py <= sy1) {
                        line_over_structure.push({
                            lineKind: 'cofactor-arc',
                            lineId: arc.id,
                            edgeId: arc.edgeId,
                            cofactorId: arc.cofactorId,
                            structKind: stBox.kind,
                            structId: stBox.id,
                            cpd: stBox.cpd,
                            at: [r1(px), r1(py)],
                            structBox: [r1(stBox.box.x), r1(stBox.box.y), r1(stBox.box.x2), r1(stBox.box.y2)],
                        });
                        break;
                    }
                }
            }
            for (const cfBox of cofStructs) {
                const sameOwner = (cfBox.edgeId === arc.edgeId && cfBox.cofactorId === arc.cofactorId);
                const sx0 = cfBox.box.x + 2.0, sy0 = cfBox.box.y + 2.0;
                const sx1 = cfBox.box.x2 - 2.0, sy1 = cfBox.box.y2 - 2.0;
                if (sx1 <= sx0 || sy1 <= sy0) continue;
                for (let k = 0; k < n3; k += 3) {
                    const ps = c[k + 2];
                    if (sameOwner && L > 16 && (ps < 10.0 || ps > L - 10.0)) continue;
                    const px = c[k], py = c[k + 1];
                    if (px >= sx0 && px <= sx1 && py >= sy0 && py <= sy1) {
                        line_over_structure.push({
                            lineKind: 'cofactor-arc',
                            lineId: arc.id,
                            edgeId: arc.edgeId,
                            cofactorId: arc.cofactorId,
                            structKind: 'cofactor-struct',
                            structId: cfBox.id,
                            cpd: cfBox.cpd,
                            at: [r1(px), r1(py)],
                            structBox: [r1(cfBox.box.x), r1(cfBox.box.y), r1(cfBox.box.x2), r1(cfBox.box.y2)],
                        });
                        break;
                    }
                }
            }
        }

        // ---------------------------------------------------------------------
        // CHECK 2: line_over_text
        // Any reaction arrow shaft slicing through any <text> bounding box
        // (#labels_and_annotations text, transporter text, cofactor text).
        // ---------------------------------------------------------------------
        const line_over_text = [];
        for (const arr of arrowShafts) {
            const c = arr.coords, n3 = arr.count * 3;
            for (const tb of textBoxes) {
                if (tb.txOwnerId && arr.passThroughTxIds && arr.passThroughTxIds.has(tb.txOwnerId)) {
                    continue;
                }
                const bx0 = tb.box.x + 0.5, by0 = tb.box.y + 0.5;
                const bx1 = tb.box.x2 - 0.5, by1 = tb.box.y2 - 0.5;
                if (bx1 <= bx0 || by1 <= by0) continue;
                if (arr.bbox.x2 < bx0 || arr.bbox.x > bx1 || arr.bbox.y2 < by0 || arr.bbox.y > by1) continue;

                for (let k = 0; k < n3; k += 3) {
                    const px = c[k], py = c[k + 1];
                    if (px >= bx0 && px <= bx1 && py >= by0 && py <= by1) {
                        line_over_text.push({
                            edgeId: arr.edgeId,
                            from: arr.fromId,
                            to: arr.toId,
                            textId: tb.id,
                            textKind: tb.kind,
                            text: tb.text,
                            at: [r1(px), r1(py)],
                            textBox: [r1(tb.box.x), r1(tb.box.y), r1(tb.box.x2), r1(tb.box.y2)],
                        });
                        break;
                    }
                }
            }
        }

        // ---------------------------------------------------------------------
        // CHECK 3: collinear_line_overlap
        // Two distinct reaction arrow segments running parallel within < 5 px
        // perpendicular distance and overlapping along their shared axis by > 16 px.
        // ---------------------------------------------------------------------
        function extractStraightSegments(coords, count) {
            const segs = [];
            if (count < 2) return segs;
            let startIdx = 0;
            let refUx = 0, refUy = 0, hasRef = false;

            const flushSeg = (endIdx) => {
                const x0 = coords[startIdx * 3], y0 = coords[startIdx * 3 + 1];
                const x1 = coords[endIdx * 3], y1 = coords[endIdx * 3 + 1];
                const dx = x1 - x0, dy = y1 - y0;
                const len = Math.hypot(dx, dy);
                if (len >= 6.0) {
                    segs.push({ p0: { x: x0, y: y0 }, p1: { x: x1, y: y1 }, ux: dx / len, uy: dy / len, len });
                }
            };

            for (let i = 1; i < count; i++) {
                const dx = coords[i * 3] - coords[(i - 1) * 3];
                const dy = coords[i * 3 + 1] - coords[(i - 1) * 3 + 1];
                const stepLen = Math.hypot(dx, dy);
                if (stepLen < 0.2) continue;
                const ux = dx / stepLen, uy = dy / stepLen;
                if (!hasRef) {
                    refUx = ux; refUy = uy; hasRef = true;
                } else if (ux * refUx + uy * refUy < 0.994) {
                    flushSeg(i - 1);
                    startIdx = i - 1;
                    refUx = ux; refUy = uy;
                }
            }
            flushSeg(count - 1);
            return segs;
        }

        const shaftSegs = arrowShafts.map(a => ({
            arrow: a,
            segs: extractStraightSegments(a.coords, a.count),
        }));

        const collinear_line_overlap = [];
        for (let i = 0; i < shaftSegs.length; i++) {
            const A = shaftSegs[i];
            const bbA = A.arrow.bbox;
            for (let j = i + 1; j < shaftSegs.length; j++) {
                const B = shaftSegs[j];
                if (A.arrow.edgeId === B.arrow.edgeId) continue;
                const bbB = B.arrow.bbox;
                if (bbA.x2 + 5 < bbB.x || bbB.x2 + 5 < bbA.x || bbA.y2 + 5 < bbB.y || bbB.y2 + 5 < bbA.y) {
                    continue;
                }

                let pairFlagged = false;
                for (const sA of A.segs) {
                    if (pairFlagged) break;
                    const nx = -sA.uy, ny = sA.ux;
                    const aProj0 = sA.p0.x * sA.ux + sA.p0.y * sA.uy;
                    const aProj1 = sA.p1.x * sA.ux + sA.p1.y * sA.uy;
                    const aMin = Math.min(aProj0, aProj1), aMax = Math.max(aProj0, aProj1);

                    for (const sB of B.segs) {
                        const dot = Math.abs(sA.ux * sB.ux + sA.uy * sB.uy);
                        if (dot < 0.985) continue;
                        const bProj0 = sB.p0.x * sA.ux + sB.p0.y * sA.uy;
                        const bProj1 = sB.p1.x * sA.ux + sB.p1.y * sA.uy;
                        const bMin = Math.min(bProj0, bProj1), bMax = Math.max(bProj0, bProj1);

                        const ovStart = Math.max(aMin, bMin);
                        const ovEnd = Math.min(aMax, bMax);
                        const ovLen = ovEnd - ovStart;
                        if (ovLen <= 16.0) continue;

                        // Perpendicular distance at midpoint of overlapping interval
                        const midProj = 0.5 * (ovStart + ovEnd);
                        const tA = (aProj1 - aProj0) !== 0 ? (midProj - aProj0) / (aProj1 - aProj0) : 0.5;
                        const tB = (bProj1 - bProj0) !== 0 ? (midProj - bProj0) / (bProj1 - bProj0) : 0.5;
                        const mxA = sA.p0.x + (sA.p1.x - sA.p0.x) * tA;
                        const myA = sA.p0.y + (sA.p1.y - sA.p0.y) * tA;
                        const mxB = sB.p0.x + (sB.p1.x - sB.p0.x) * tB;
                        const myB = sB.p0.y + (sB.p1.y - sB.p0.y) * tB;
                        const perpDist = Math.abs((mxB - mxA) * nx + (myB - myA) * ny);

                        if (perpDist < 5.0) {
                            collinear_line_overlap.push({
                                edgeA: A.arrow.edgeId,
                                edgeB: B.arrow.edgeId,
                                perpDist: r1(perpDist),
                                overlapLen: r1(ovLen),
                                midAt: [r1(0.5 * (mxA + mxB)), r1(0.5 * (myA + myB))],
                            });
                            pairFlagged = true;
                            break;
                        }
                    }
                }

                // Fallback for curved Bezier shafts running parallel within <5px over >16px
                if (!pairFlagged) {
                    const cA = A.arrow.coords, cntA = A.arrow.count;
                    const cB = B.arrow.coords, cntB = B.arrow.count;
                    let runLen = 0;
                    let bestRun = 0;
                    let minPerp = 999;
                    let bestMid = [0, 0];

                    for (let ka = 0; ka < cntA - 1; ka++) {
                        const ia = ka * 3;
                        const pa0x = cA[ia], pa0y = cA[ia + 1];
                        const pa1x = cA[ia + 3], pa1y = cA[ia + 4];
                        const dxa = pa1x - pa0x, dya = pa1y - pa0y;
                        const la = Math.hypot(dxa, dya);
                        if (la < 0.2) continue;
                        const uax = dxa / la, uay = dya / la;
                        const mx = 0.5 * (pa0x + pa1x), my = 0.5 * (pa0y + pa1y);

                        let matched = false;
                        for (let kb = 0; kb < cntB - 1; kb++) {
                            const ib = kb * 3;
                            const pb0x = cB[ib], pb0y = cB[ib + 1];
                            const pb1x = cB[ib + 3], pb1y = cB[ib + 4];
                            const d = Math.hypot(mx - 0.5 * (pb0x + pb1x), my - 0.5 * (pb0y + pb1y));
                            if (d >= 6.5) continue;
                            const dxb = pb1x - pb0x, dyb = pb1y - pb0y;
                            const lb = Math.hypot(dxb, dyb);
                            if (lb < 0.2) continue;
                            const dot = Math.abs(uax * (dxb / lb) + uay * (dyb / lb));
                            if (dot >= 0.95 && d < 5.0) {
                                matched = true;
                                if (d < minPerp) minPerp = d;
                                bestMid = [r1(mx), r1(my)];
                                break;
                            }
                        }
                        if (matched) {
                            runLen += la;
                            if (runLen > bestRun) bestRun = runLen;
                        } else {
                            runLen = 0;
                        }
                    }
                    if (bestRun > 16.0) {
                        collinear_line_overlap.push({
                            edgeA: A.arrow.edgeId,
                            edgeB: B.arrow.edgeId,
                            perpDist: r1(minPerp),
                            overlapLen: r1(bestRun),
                            midAt: bestMid,
                        });
                    }
                }
            }
        }

        // ---------------------------------------------------------------------
        // CHECK 4: structure_over_structure
        // Two distinct node/cofactor/transporter structure bboxes overlapping.
        // ---------------------------------------------------------------------
        const allStructs = [...nodeStructs, ...cofStructs, ...txBoxes];
        const structure_over_structure = [];
        for (let i = 0; i < allStructs.length; i++) {
            const a = allStructs[i];
            for (let j = i + 1; j < allStructs.length; j++) {
                const b = allStructs[j];
                const ox = Math.min(a.box.x2, b.box.x2) - Math.max(a.box.x, b.box.x);
                const oy = Math.min(a.box.y2, b.box.y2) - Math.max(a.box.y, b.box.y);
                if (ox > 0.5 && oy > 0.5) {
                    structure_over_structure.push({
                        structA: a.id,
                        kindA: a.kind,
                        structB: b.id,
                        kindB: b.kind,
                        ox: r1(ox),
                        oy: r1(oy),
                        area: r1(ox * oy),
                    });
                }
            }
        }

        // ---------------------------------------------------------------------
        // CHECK 5: text_over_structure
        // Any text bbox overlapping a structure bbox by > 4 px^2.
        // ---------------------------------------------------------------------
        const text_over_structure = [];
        for (const tb of textBoxes) {
            for (const stBox of allStructs) {
                if (tb.txOwnerId && stBox.kind === 'transporter' && tb.txOwnerId === stBox.txId) {
                    continue;
                }
                const ox = Math.min(tb.box.x2, stBox.box.x2) - Math.max(tb.box.x, stBox.box.x);
                const oy = Math.min(tb.box.y2, stBox.box.y2) - Math.max(tb.box.y, stBox.box.y);
                if (ox > 0 && oy > 0 && (ox * oy) > 4.0) {
                    text_over_structure.push({
                        textId: tb.id,
                        textKind: tb.kind,
                        text: tb.text,
                        structId: stBox.id,
                        structKind: stBox.kind,
                        ox: r1(ox),
                        oy: r1(oy),
                        area: r1(ox * oy),
                    });
                }
            }
        }

        // ---------------------------------------------------------------------
        // CHECK 6: text_over_text
        // Any two distinct <text> bboxes overlapping by > 2 px^2.
        // ---------------------------------------------------------------------
        const text_over_text = [];
        for (let i = 0; i < textBoxes.length; i++) {
            const a = textBoxes[i];
            for (let j = i + 1; j < textBoxes.length; j++) {
                const b = textBoxes[j];
                const ox = Math.min(a.box.x2, b.box.x2) - Math.max(a.box.x, b.box.x);
                const oy = Math.min(a.box.y2, b.box.y2) - Math.max(a.box.y, b.box.y);
                if (ox > 0 && oy > 0 && (ox * oy) > 2.0) {
                    text_over_text.push({
                        textAId: a.id,
                        textAKind: a.kind,
                        textA: a.text,
                        textBId: b.id,
                        textBKind: b.kind,
                        textB: b.text,
                        ox: r1(ox),
                        oy: r1(oy),
                        area: r1(ox * oy),
                    });
                }
            }
        }

        // ---------------------------------------------------------------------
        // CHECK 7: out_of_bounds
        // Any structure, text, or arrow point outside [2, W-2] x [2, H-2].
        // ---------------------------------------------------------------------
        const minBound = 2.0;
        const maxBoundX = canvasW - 2.0;
        const maxBoundY = canvasH - 2.0;
        const out_of_bounds = [];

        const checkBoxOob = (kind, id, label, b) => {
            if (b.x < minBound || b.y < minBound || b.x2 > maxBoundX || b.y2 > maxBoundY) {
                out_of_bounds.push({
                    kind,
                    id,
                    label: label || '',
                    box: [r1(b.x), r1(b.y), r1(b.x2), r1(b.y2)],
                    canvas: [canvasW, canvasH],
                });
            }
        };

        for (const s of allStructs) checkBoxOob(s.kind, s.id, s.cpd || '', s.box);
        for (const t of textBoxes) checkBoxOob(t.kind, t.id, t.text, t.box);

        const checkPathOob = (kind, id, coords, count) => {
            const n3 = count * 3;
            for (let k = 0; k < n3; k += 3) {
                const px = coords[k], py = coords[k + 1];
                if (px < minBound || py < minBound || px > maxBoundX || py > maxBoundY) {
                    out_of_bounds.push({
                        kind,
                        id,
                        at: [r1(px), r1(py)],
                        canvas: [canvasW, canvasH],
                    });
                    break;
                }
            }
        };
        for (const a of arrowPaths) checkPathOob('reaction-arrow-path', a.id, a.coords, a.count);
        for (const c of cofactorPaths) checkPathOob('cofactor-arc-path', c.id, c.coords, c.count);

        const totalViolations = (
            line_over_structure.length +
            line_over_text.length +
            collinear_line_overlap.length +
            structure_over_structure.length +
            text_over_structure.length +
            text_over_text.length +
            out_of_bounds.length
        );

        return {
            pathwayId,
            mode: modeName,
            canvas: [canvasW, canvasH],
            counts: {
                nodeStructs: nodeStructs.length,
                cofStructs: cofStructs.length,
                transporters: txBoxes.length,
                texts: textBoxes.length,
                arrowShafts: arrowShafts.length,
                cofArcShafts: cofArcShafts.length,
            },
            totalViolations,
            line_over_structure,
            line_over_text,
            collinear_line_overlap,
            structure_over_structure,
            text_over_structure,
            text_over_text,
            out_of_bounds,
        };
    }

    // -------------------------------------------------------------------------
    // 4. SWEEP 100% OF PATHWAYS & MODES IN MEMORY
    // -------------------------------------------------------------------------
    const views = [];
    const missingPathways = [];

    let curCfMode = 'minimal';
    let curCazy = false;

    for (const entry of catalogMap.values()) {
        if (onlyFilter && !entry.id.toLowerCase().includes(onlyFilter)) {
            continue;
        }

        if (entry.group === 'featured') {
            // Pre-set minimal before loading so initial loadPathway render IS the minimal view
            if (curCfMode !== 'minimal' || curCazy) {
                setViewConfigSync('minimal', false, false, false);
                curCfMode = 'minimal';
                curCazy = false;
            }
            if (!selectPathwaySync(entry.id)) {
                missingPathways.push(entry.id);
                continue;
            }
            // Featured pathways: test ALL 4 modes: minimal, curved, structures (compact), expanded (Steps)
            const modes = [
                { name: 'minimal',    cf: 'minimal',    full: false, cazy: false, exp: false },
                { name: 'curved',     cf: 'curved',     full: false, cazy: false, exp: false },
                { name: 'structures', cf: 'structures', full: false, cazy: false, exp: false },
                { name: 'expanded',   cf: 'curved',     full: false, cazy: false, exp: true  },
            ];
            for (const m of modes) {
                setViewConfigSync(m.cf, m.full, m.cazy, m.exp);
                curCfMode = m.cf;
                curCazy = m.cazy;
                views.push(auditCurrentSvg(entry.id, m.name));
            }
            // Reset expanded after featured sweep
            setViewConfigSync('minimal', false, false, false);
            curCfMode = 'minimal';
            curCazy = false;
        } else if (entry.group === 'cazy') {
            // Alternate minimal+cazy <-> curved+cazy across consecutive pathways to avoid throwaway renders
            const firstCf = curCfMode === 'curved' ? 'curved' : 'minimal';
            const secondCf = firstCf === 'minimal' ? 'curved' : 'minimal';
            if (!curCazy || curCfMode !== firstCf) {
                setViewConfigSync(firstCf, false, true, false);
                curCfMode = firstCf;
                curCazy = true;
            }
            if (!selectPathwaySync(entry.id)) {
                missingPathways.push(entry.id);
                continue;
            }
            views.push(auditCurrentSvg(entry.id, `${firstCf}+cazy`));
            setViewConfigSync(secondCf, false, true, false);
            curCfMode = secondCf;
            views.push(auditCurrentSvg(entry.id, `${secondCf}+cazy`));
        } else {
            // Atlas / KEGG pathways: test BOTH minimal AND curved, alternating start mode to avoid extra render
            const firstCf = curCfMode === 'curved' ? 'curved' : 'minimal';
            const secondCf = firstCf === 'minimal' ? 'curved' : 'minimal';
            if (curCazy || curCfMode !== firstCf) {
                setViewConfigSync(firstCf, false, false, false);
                curCfMode = firstCf;
                curCazy = false;
            }
            if (!selectPathwaySync(entry.id)) {
                missingPathways.push(entry.id);
                continue;
            }
            views.push(auditCurrentSvg(entry.id, firstCf));
            setViewConfigSync(secondCf, false, false, false);
            curCfMode = secondCf;
            views.push(auditCurrentSvg(entry.id, secondCf));
        }
    }

    // 8e. Check canvas aspect ratio (width / height >= 0.80, no tall skyscrapers) once per audited pathway
    const aspectChecked = new Set();
    for (const v of views) {
        if (!v || !v.pathwayId || aspectChecked.has(v.pathwayId) || !Array.isArray(v.canvas)) continue;
        aspectChecked.add(v.pathwayId);
        const [cw, ch] = v.canvas;
        if (cw > 0 && ch > 0) {
            const ratio = cw / ch;
            if (ratio < 0.80) {
                sidebarViolations.atlas_aspect_ratio.push({
                    pathwayId: v.pathwayId,
                    canvas: [cw, ch],
                    aspectRatio: Math.round(ratio * 1000) / 1000,
                    minRequired: 0.80,
                });
            }
        }
    }

    const elapsedMs = Math.round(performance.now() - t0);
    const groupCounts = { featured: 0, cazy: 0, atlas: 0 };
    for (const entry of catalogMap.values()) {
        groupCounts[entry.group] = (groupCounts[entry.group] || 0) + 1;
    }

    return {
        elapsedBrowserMs: elapsedMs,
        totalCatalogPathways: catalogMap.size,
        sidebarDomItemCount: sidebarItems.length,
        groupCounts,
        missingPathways,
        sidebarViolations,
        views,
    };
}
"""


def main() -> int:
    parser = argparse.ArgumentParser(description="Zero-overlap geometric & sidebar polish auditor")
    parser.add_argument("--only", default=None, help="Filter pathway IDs by substring")
    parser.add_argument("--json", default=str(DEFAULT_OUT_JSON), help="Output JSON report path")
    parser.add_argument("--max-examples", type=int, default=5, help="Max examples printed per violation type")
    args = parser.parse_args()

    out_path = Path(args.json)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    t_wall_start = time.perf_counter()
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

    try:
        with sync_playwright() as p:
            launch_kwargs: dict[str, Any] = {
                "headless": True,
                "args": [
                    "--disable-gpu",
                    "--disable-extensions",
                    "--no-first-run",
                    "--disable-background-networking",
                ],
            }
            if Path(CHROME_PATH).exists():
                launch_kwargs["executable_path"] = CHROME_PATH
            browser = p.chromium.launch(**launch_kwargs)
            context = browser.new_context(viewport={"width": 1440, "height": 900})
            page = context.new_page()
            page.on("console", lambda m: console_errors.append(m.text) if m.type == "error" else None)
            page.on("pageerror", lambda e: page_errors.append(str(e)))

            wait_for_server(base_url)
            page.goto(base_url, wait_until="domcontentloaded")
            wait_for_app_ready(page)

            report = page.evaluate(FULL_SWEEP_JS, {"only": args.only})
            browser.close()
    finally:
        proc.terminate()
        try:
            proc.wait(timeout=5)
        except subprocess.TimeoutExpired:
            proc.kill()
            proc.wait(timeout=3)

    wall_sec = round(time.perf_counter() - t_wall_start, 2)
    report["wallClockSeconds"] = wall_sec
    report["consoleErrors"] = console_errors
    report["pageErrors"] = page_errors

    views: list[dict[str, Any]] = report.get("views", [])
    sb: dict[str, list[Any]] = report.get("sidebarViolations", {})

    geom_totals = {k: sum(len(v.get(k, [])) for v in views) for k in GEOM_KEYS}
    sidebar_totals = {k: len(sb.get(k, [])) for k in SIDEBAR_KEYS}
    report["geomTotals"] = geom_totals
    report["sidebarTotals"] = sidebar_totals

    out_path.write_text(json.dumps(report, indent=2), encoding="utf-8")

    # Print crisp surgical summary
    n_pw = report.get("totalCatalogPathways", 0)
    n_dom = report.get("sidebarDomItemCount", 0)
    g_counts = report.get("groupCounts", {})
    failing_views = [v for v in views if v.get("totalViolations", 0) > 0 or v.get("error")]

    print(
        f"=== ZERO-OVERLAP & SIDEBAR AUDIT ===\n"
        f"Wall time: {wall_sec:.2f}s (browser sweep: {report.get('elapsedBrowserMs', 0)} ms)\n"
        f"Catalog pathways: {n_pw} (featured={g_counts.get('featured', 0)}, "
        f"cazy={g_counts.get('cazy', 0)}, atlas={g_counts.get('atlas', 0)}) | "
        f"Sidebar DOM items: {n_dom} | Views audited: {len(views)} | "
        f"Clean views: {len(views) - len(failing_views)}/{len(views)}"
    )

    print("\n--- SIDEBAR & TAXONOMY CHECKS ---")
    for k in SIDEBAR_KEYS:
        cnt = sidebar_totals[k]
        status = "PASS" if cnt == 0 else "FAIL"
        print(f"  [{status}] {k:26s}: {cnt}")
        for ex in sb.get(k, [])[: args.max_examples]:
            print(f"         -> {ex}")
        if cnt > args.max_examples:
            print(f"         ... (+{cnt - args.max_examples} more)")

    print("\n--- GEOMETRIC CHECK TOTALS ---")
    for k in GEOM_KEYS:
        cnt = geom_totals[k]
        status = "PASS" if cnt == 0 else "FAIL"
        print(f"  [{status}] {k:26s}: {cnt}")

    if failing_views:
        print(f"\n--- TOP FAILING PATHWAY VIEWS ({len(failing_views)}/{len(views)} views have violations) ---")
        ranked = sorted(failing_views, key=lambda v: -v.get("totalViolations", 0))
        for v in ranked[:35]:
            pid = v["pathwayId"]
            mode = v["mode"]
            if "error" in v:
                print(f"  [ERROR] {pid} [{mode}]: {v['error']}")
                continue
            parts = [f"{k}={len(v[k])}" for k in GEOM_KEYS if len(v[k]) > 0]
            print(f"  [FAIL] {pid:26s} [{mode:12s}] total={v['totalViolations']:3d} | " + ", ".join(parts))
            for k in GEOM_KEYS:
                items = v.get(k, [])
                for ex in items[:2]:
                    print(f"         * {k}: {ex}")
                if len(items) > 2:
                    print(f"         * {k}: ... (+{len(items) - 2} more)")

    if report.get("missingPathways"):
        print(f"\n[FAIL] Missing pathways unable to load: {report['missingPathways']}")
    if page_errors:
        print(f"\n[FAIL] Uncaught page errors: {page_errors}")

    grand_total = (
        sum(geom_totals.values())
        + sum(sidebar_totals.values())
        + len(report.get("missingPathways", []))
        + len(page_errors)
    )
    if args.only is None and n_dom < n_pw:
        print(f"\n[WARN] Sidebar DOM items ({n_dom}) < total catalog pathways ({n_pw}) — ensure all pathways are reachable in sidebar!")

    print(f"\nFull JSON report written to: {out_path}")
    print(f"OVERALL GATE: {'100% PASS' if grand_total == 0 else f'FAIL ({grand_total} total violations)'}")
    return 0 if grand_total == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
