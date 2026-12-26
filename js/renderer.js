/**
 * renderer.js — Publication-grade SVG 1.1 Illustrator-editable renderer (v2)
 * for Streptococcus pneumoniae D39 Pathway Studio.
 *
 * Features:
 *  - Semantic Illustrator <g id="..."> layers (editor_overlays excluded on export)
 *  - Repeating phospholipid bilayer cleanly interrupted around transporters
 *  - Multi-port distribution on shared node faces (16 px spacing outside outer obstacle box)
 *  - Deterministic 14-px grid A* orthogonal obstacle-free router (preserves crisp 1-corner L-turns)
 *  - Live placedRects occupancy solver for enzyme labels AND curved cofactor arcs/labels/2D structures
 *  - Automatic italic <tspan font-style="italic"> for spd_XXXX, SPV_XXXX, sprXXXX, "no homolog", species
 *  - Giant structure auto-cap on KEGG auto-generated maps + SNFG glycan symbols
 */
(function (global) {
  'use strict';

  const SVG_NS = 'http://www.w3.org/2000/svg';
  const FONT_STACK = "'Myriad Pro', 'MyriadPro-Regular', Arial, Helvetica, sans-serif";

  const PALETTE = {
    extraTop: '#EEF6F3',
    extraBottom: '#FFFFFF',
    cytoTop: '#E8F3FC',
    cytoBottom: '#FAFCFE',
    lipidHeadFill: '#D8DCD5',
    lipidHeadStroke: '#7D8278',
    lipidTailStroke: '#8C9087',
    sageBox: '#E7F2EC',
    lavenderBox: '#E9E9FC',
    denovo: '#F3352F',
    salvage: '#00BCF2',
    neutral: '#231F20',
    inhibition: '#BF1E2D',
    metabolite: '#00A256',
    ink: '#000000',
    cofactorDenovo: '#9B423F',
    cofactorSalvage: '#157593',
    cofactorNeutral: '#4B5563',
    cazyBg: '#F1F5F9',
    cazyBorder: '#CBD5E1',
    cazyInk: '#334155',
    selection: '#2563EB',
  };

  const SNFG_MAP = {
    glc: { shape: 'circle', fill: '#0072BC', stroke: '#000000' },
    gal: { shape: 'circle', fill: '#FFD400', stroke: '#000000' },
    man: { shape: 'circle', fill: '#00A651', stroke: '#000000' },
    glcnac: { shape: 'square', fill: '#0072BC', stroke: '#000000' },
    galnac: { shape: 'square', fill: '#FFD400', stroke: '#000000' },
    glca: { shape: 'divided_diamond', fill: '#0072BC', stroke: '#000000' },
    rha: { shape: 'triangle', fill: '#00A651', stroke: '#000000' },
    murnac: { shape: 'flat_hex', fill: '#A54399', stroke: '#000000' },
    fuc: { shape: 'triangle', fill: '#ED1C24', stroke: '#000000' },
    neu5ac: { shape: 'diamond', fill: '#A54399', stroke: '#000000' },
    xyl: { shape: 'star', fill: '#F47920', stroke: '#000000' },
    rib: { shape: 'circle', fill: '#F29CC3', stroke: '#000000' },
  };

  const C_ID_TO_SNFG = {
    C00031: 'glc', C00267: 'glc', C00029: 'glc',
    C00124: 'gal', C00984: 'gal', C00052: 'gal',
    C00140: 'glcnac', C00043: 'glcnac',
    C01074: 'galnac', C00203: 'galnac',
    C00191: 'glca', C00167: 'glca',
    C00507: 'rha', C03319: 'rha',
    C02713: 'murnac', C00069: 'murnac',
    C00270: 'neu5ac', C00159: 'man', C01019: 'fuc',
    C00181: 'xyl', C00121: 'rib', C00117: 'rib',
    UND_PP_GLC: 'glc', UND_PP_GLCNAC: 'glcnac', UND_PP_MURNAC: 'murnac',
  };

  let currentMaxStructDim = null;

  function el(tag, attrs, parent) {
    const node = document.createElementNS(SVG_NS, tag);
    if (attrs) {
      for (const [k, v] of Object.entries(attrs)) {
        if (v !== null && v !== undefined) node.setAttribute(k, String(v));
      }
    }
    if (parent) parent.appendChild(node);
    return node;
  }

  function clearEl(node) {
    while (node.firstChild) node.removeChild(node.firstChild);
  }

  function fmt(n) {
    return (Math.round(n * 100) / 100).toString();
  }

  function rectsOverlap(a, b, pad = 0) {
    return (
      a.minX - pad < b.maxX &&
      a.maxX + pad > b.minX &&
      a.minY - pad < b.maxY &&
      a.maxY + pad > b.minY
    );
  }

  function overlapArea(a, b) {
    const ox = Math.min(a.maxX, b.maxX) - Math.max(a.minX, b.minX);
    const oy = Math.min(a.maxY, b.maxY) - Math.max(a.minY, b.minY);
    if (ox <= 0 || oy <= 0) return 0;
    return ox * oy;
  }

  function totalOverlap(rect, placed, pad = 0) {
    let sum = 0;
    for (let i = 0; i < placed.length; i++) {
      const p = placed[i];
      const ox = Math.min(rect.maxX + pad, p.maxX) - Math.max(rect.minX - pad, p.minX);
      const oy = Math.min(rect.maxY + pad, p.maxY) - Math.max(rect.minY - pad, p.minY);
      if (ox > 0 && oy > 0) sum += ox * oy;
    }
    return sum;
  }

  function clampRectToCanvas(rect, w, h, margin = 6) {
    let dx = 0;
    let dy = 0;
    if (rect.minX < margin) dx = margin - rect.minX;
    else if (rect.maxX > w - margin) dx = (w - margin) - rect.maxX;
    if (rect.minY < margin) dy = margin - rect.minY;
    else if (rect.maxY > h - margin) dy = (h - margin) - rect.maxY;
    return { dx, dy };
  }

  const ITALIC_RE = /(\b[Ss][Pp][Dd]_\d{4}(?:-\d{4})?\b|\bSPV_\d{4}(?:-\d{4})?\b|\bspr\d{4}(?:-\d{4})?\b|\bno homolog\b|\bStreptococcus pneumoniae\b|\bS\. pneumoniae\b|\bStreptococcus oralis\b|\bS\. oralis\b|\bStreptococcus pyogenes\b|\bS\. pyogenes\b|\bStreptococcus agalactiae\b|\bS\. agalactiae\b|\bEscherichia coli\b|\bE\. coli\b|\bBacillus subtilis\b|\bB\. subtilis\b|\*[^*]+\*)/g;

  function appendRichText(textNode, str, baseAttrs) {
    if (str === null || str === undefined) return;
    const text = String(str);
    let lastIndex = 0;
    ITALIC_RE.lastIndex = 0;
    let m;
    let matched = false;
    while ((m = ITALIC_RE.exec(text)) !== null) {
      matched = true;
      if (m.index > lastIndex) {
        const span = el('tspan', baseAttrs || null, textNode);
        span.textContent = text.slice(lastIndex, m.index);
      }
      const raw = m[0];
      const content = raw.startsWith('*') && raw.endsWith('*') ? raw.slice(1, -1) : raw;
      const span = el('tspan', Object.assign({}, baseAttrs || {}, { 'font-style': 'italic' }), textNode);
      span.textContent = content;
      lastIndex = m.index + raw.length;
    }
    if (!matched) {
      if (baseAttrs) {
        const span = el('tspan', baseAttrs, textNode);
        span.textContent = text;
      } else {
        textNode.textContent = text;
      }
    } else if (lastIndex < text.length) {
      const span = el('tspan', baseAttrs || null, textNode);
      span.textContent = text.slice(lastIndex);
    }
  }

  function estimateTextWidth(str, fontSize) {
    const s = String(str || '');
    let w = 0;
    for (let i = 0; i < s.length; i++) {
      const ch = s[i];
      if ('ijlI.,:;\'|!()'.includes(ch)) w += fontSize * 0.31;
      else if ('mwMW@'.includes(ch)) w += fontSize * 0.80;
      else if (ch === ch.toUpperCase() && ch !== ch.toLowerCase()) w += fontSize * 0.64;
      else if ('₀₁₂₃₄₅₆₇₈₉⁺⁻'.includes(ch)) w += fontSize * 0.42;
      else w += fontSize * 0.52;
    }
    return w * 1.16;
  }

  function getTransporterGap(tx) {
    switch (tx.archetype) {
      case 'abc_5sub': return 38;
      case 'abc_fused': return 34;
      case 'pts': return 32;
      case 'mfs': return 28;
      case 'unknown': return 26;
      default: return 32;
    }
  }

  function lookupChem(cpdId, chemMap) {
    if (!cpdId || !chemMap) return null;
    if (chemMap[cpdId]) return chemMap[cpdId];
    const upper = String(cpdId).toUpperCase();
    return chemMap[upper] || null;
  }

  function getNodeVisualBox(node, chemMap) {
    let scale = Number.isFinite(node.scale) ? node.scale : 1.0;
    const mode = node.renderMode || (node.showStructure === false ? 'label_only' : 'chem');
    if (mode === 'label_only' || node.showStructure === false) {
      return { w: 0, h: 0, scale, mode: 'label_only', entry: null };
    }
    if (mode === 'snfg') {
      const s = Math.round(30 * scale);
      return { w: s, h: s, scale, mode: 'snfg', entry: lookupChem(node.cpd, chemMap) };
    }
    const entry = lookupChem(node.cpd, chemMap);
    if (entry && entry.svg_g) {
      const vb = Array.isArray(entry.viewBox) && entry.viewBox.length === 4
        ? entry.viewBox
        : [0, 0, entry.width || 90, entry.height || 60];
      const baseW = Number(entry.width) || vb[2] || 90;
      const baseH = Number(entry.height) || vb[3] || 60;
      if (currentMaxStructDim && Math.max(baseW * scale, baseH * scale) > currentMaxStructDim) {
        scale = currentMaxStructDim / Math.max(baseW, baseH, 1);
      }
      return { w: baseW * scale, h: baseH * scale, scale, mode: 'chem', entry, viewBox: vb };
    }
    return { w: 48 * scale, h: 26 * scale, scale, mode: 'placeholder', entry: null };
  }

  function getSnfgSpec(node) {
    const cpd = node.cpd || '';
    if (C_ID_TO_SNFG[cpd]) return SNFG_MAP[C_ID_TO_SNFG[cpd]];
    if (C_ID_TO_SNFG[cpd.toUpperCase()]) return SNFG_MAP[C_ID_TO_SNFG[cpd.toUpperCase()]];
    const lbl = String(node.label || '').toLowerCase();
    if (lbl.includes('murnac') || lbl.includes('muramic')) return SNFG_MAP.murnac;
    if (lbl.includes('glcnac') || lbl.includes('n-acetylglucos')) return SNFG_MAP.glcnac;
    if (lbl.includes('galnac') || lbl.includes('n-acetylgalactos')) return SNFG_MAP.galnac;
    if (lbl.includes('glucuron') || lbl === 'glca') return SNFG_MAP.glca;
    if (lbl.includes('rhamn')) return SNFG_MAP.rha;
    if (lbl.includes('galact')) return SNFG_MAP.gal;
    if (lbl.includes('glucos') || lbl.startsWith('glc')) return SNFG_MAP.glc;
    if (lbl.includes('mannos') || lbl === 'man') return SNFG_MAP.man;
    if (lbl.includes('fucos') || lbl === 'fuc') return SNFG_MAP.fuc;
    if (lbl.includes('sial') || lbl.includes('neu5ac')) return SNFG_MAP.neu5ac;
    if (lbl.includes('ribos')) return SNFG_MAP.rib;
    if (lbl.includes('xylos')) return SNFG_MAP.xyl;
    return { shape: 'circle', fill: '#94A3B8', stroke: '#000000' };
  }

  function getNodeLabelMetrics(node) {
    if (node.showLabel === false || !node.label) {
      return { lines: [], w: 0, h: 0, lineH: 13.5, fontSize: node.fontSize || 11.5 };
    }
    const fontSize = node.fontSize || 11.5;
    const lineH = fontSize * 1.18;
    const lines = String(node.label).split('\n');
    let maxW = 0;
    for (const ln of lines) maxW = Math.max(maxW, estimateTextWidth(ln, fontSize) * 1.06);
    return { lines, w: maxW, h: lines.length * lineH, lineH, fontSize };
  }

  function getNodeLabelRect(node, chemMap) {
    const vbox = getNodeVisualBox(node, chemMap);
    const lmet = getNodeLabelMetrics(node);
    if (!lmet.lines.length) return null;
    const pos = node.labelPos || (vbox.mode === 'label_only' ? 'center' : 'top');
    const off = node.labelOffset || { dx: 0, dy: 0 };
    const gap = 6.5;
    let x = node.x + (off.dx || 0);
    let y = node.y + (off.dy || 0);
    if (pos === 'top') {
      y = node.y - vbox.h / 2 - gap + (off.dy || 0);
      return { minX: x - lmet.w / 2, maxX: x + lmet.w / 2, minY: y - lmet.h - 2, maxY: y + 2 };
    }
    if (pos === 'bottom') {
      y = node.y + vbox.h / 2 + gap + (off.dy || 0);
      return { minX: x - lmet.w / 2, maxX: x + lmet.w / 2, minY: y - 1, maxY: y + lmet.h + 2 };
    }
    if (pos === 'left') {
      x = node.x - vbox.w / 2 - gap - 2 + (off.dx || 0);
      return { minX: x - lmet.w - 2, maxX: x + 1, minY: y - lmet.h / 2 - 1, maxY: y + lmet.h / 2 + 1 };
    }
    if (pos === 'right') {
      x = node.x + vbox.w / 2 + gap + 2 + (off.dx || 0);
      return { minX: x - 1, maxX: x + lmet.w + 2, minY: y - lmet.h / 2 - 1, maxY: y + lmet.h / 2 + 1 };
    }
    return { minX: x - lmet.w / 2, maxX: x + lmet.w / 2, minY: y - lmet.h / 2 - 1, maxY: y + lmet.h / 2 + 1 };
  }

  function getNodeOuterBounds(node, chemMap) {
    const vbox = getNodeVisualBox(node, chemMap);
    const lRect = getNodeLabelRect(node, chemMap);
    let minX = node.x - vbox.w / 2;
    let maxX = node.x + vbox.w / 2;
    let minY = node.y - vbox.h / 2;
    let maxY = node.y + vbox.h / 2;
    if (lRect) {
      if (vbox.mode === 'label_only') {
        minX = lRect.minX; maxX = lRect.maxX; minY = lRect.minY; maxY = lRect.maxY;
      } else {
        minX = Math.min(minX, lRect.minX);
        maxX = Math.max(maxX, lRect.maxX);
        minY = Math.min(minY, lRect.minY);
        maxY = Math.max(maxY, lRect.maxY);
      }
    }
    return {
      minX, maxX, minY, maxY,
      w: maxX - minX, h: maxY - minY,
      cx: (minX + maxX) / 2, cy: (minY + maxY) / 2,
      structW: vbox.w, structH: vbox.h,
    };
  }

  function getNodeCardBounds(node, chemMap) {
    const b = getNodeOuterBounds(node, chemMap);
    const px = node.highlightBox ? (node.boxPad && Number.isFinite(node.boxPad.x) ? node.boxPad.x : 11) : 0;
    const py = node.highlightBox ? (node.boxPad && Number.isFinite(node.boxPad.y) ? node.boxPad.y : 8) : 0;
    return {
      minX: b.minX - px, maxX: b.maxX + px,
      minY: b.minY - py, maxY: b.maxY + py,
    };
  }

  function getAnchorPoint(node, anchor, chemMap, padOverride, faceOffset = 0) {
    if (!node) return { x: 0, y: 0 };
    const cb = getNodeCardBounds(node, chemMap);
    const pad = padOverride !== undefined ? padOverride : 10;
    switch (anchor) {
      case 'top': return { x: node.x + faceOffset, y: cb.minY - pad };
      case 'bottom': return { x: node.x + faceOffset, y: cb.maxY + pad };
      case 'left': return { x: cb.minX - pad, y: node.y + faceOffset };
      case 'right': return { x: cb.maxX + pad, y: node.y + faceOffset };
      case 'center': return { x: node.x, y: node.y };
      default: return { x: node.x, y: node.y };
    }
  }

  function inferAnchors(fromNode, toNode, edge) {
    const fa = edge.fromAnchor;
    const ta = edge.toAnchor;
    if (fa && ta && fa !== 'auto' && ta !== 'auto') {
      return { fromAnchor: fa, toAnchor: ta };
    }
    const dx = toNode.x - fromNode.x;
    const dy = toNode.y - fromNode.y;
    if (Math.abs(dx) >= Math.abs(dy)) {
      return {
        fromAnchor: fa && fa !== 'auto' ? fa : (dx >= 0 ? 'right' : 'left'),
        toAnchor: ta && ta !== 'auto' ? ta : (dx >= 0 ? 'left' : 'right'),
      };
    }
    return {
      fromAnchor: fa && fa !== 'auto' ? fa : (dy >= 0 ? 'bottom' : 'top'),
      toAnchor: ta && ta !== 'auto' ? ta : (dy >= 0 ? 'top' : 'bottom'),
    };
  }

  function resolveEdgeColor(edge) {
    if (edge.color) return edge.color;
    if (edge.inhibition || edge.regime === 'inhibition') return PALETTE.inhibition;
    if (edge.regime === 'denovo') return PALETTE.denovo;
    if (edge.regime === 'salvage') return PALETTE.salvage;
    return PALETTE.neutral;
  }

  function resolveCofactorStroke(edge) {
    if (edge.regime === 'denovo') return PALETTE.cofactorDenovo;
    if (edge.regime === 'salvage') return PALETTE.cofactorSalvage;
    return PALETTE.cofactorNeutral;
  }

  function anchorDirection(anchor) {
    switch (anchor) {
      case 'top': return { x: 0, y: -1 };
      case 'bottom': return { x: 0, y: 1 };
      case 'left': return { x: -1, y: 0 };
      case 'right': return { x: 1, y: 0 };
      default: return { x: 0, y: 0 };
    }
  }

  /* ================= Multi-Port Distribution ================= */
  function distributeNodePorts(edges, nodeMap, chemMap) {
    const groups = new Map(); // "nodeId|side" -> [{ edge, isFrom, otherCoord }]
    const resolved = {}; // edgeId -> { fromAnchor, toAnchor, fromOffset, toOffset }

    for (const edge of edges || []) {
      const fn = nodeMap[edge.from];
      const tn = nodeMap[edge.to];
      if (!fn || !tn) continue;
      const { fromAnchor, toAnchor } = inferAnchors(fn, tn, edge);
      resolved[edge.id] = { fromAnchor, toAnchor, fromOffset: 0, toOffset: 0 };

      const pushPort = (nodeId, side, isFrom, otherNode) => {
        if (!['top', 'bottom', 'left', 'right'].includes(side)) return;
        const key = `${nodeId}|${side}`;
        if (!groups.has(key)) groups.set(key, []);
        const otherCoord = (side === 'top' || side === 'bottom') ? otherNode.x : otherNode.y;
        groups.get(key).push({ edgeId: edge.id, isFrom, otherCoord });
      };
      pushPort(edge.from, fromAnchor, true, tn);
      pushPort(edge.to, toAnchor, false, fn);
    }

    for (const [key, list] of groups.entries()) {
      if (list.length < 2) continue;
      const [nodeId, side] = key.split('|');
      const node = nodeMap[nodeId];
      if (!node) continue;
      const cb = getNodeCardBounds(node, chemMap);
      const faceSpan = (side === 'top' || side === 'bottom') ? (cb.maxX - cb.minX) : (cb.maxY - cb.minY);
      const spacing = Math.max(12, Math.min(18, (faceSpan - 8) / Math.max(1, list.length - 1)));
      list.sort((a, b) => a.otherCoord - b.otherCoord);
      const total = spacing * (list.length - 1);
      list.forEach((item, idx) => {
        const off = -total / 2 + idx * spacing;
        const stub = 8 + idx * 14;
        if (item.isFrom) {
          resolved[item.edgeId].fromOffset = off;
          resolved[item.edgeId].fromStub = stub;
        } else {
          resolved[item.edgeId].toOffset = off;
          resolved[item.edgeId].toStub = stub;
        }
      });
    }

    return resolved;
  }

  /* ================= Obstacle-Avoiding Orthogonal A* Router ================= */
  class MinHeap {
    constructor() { this.a = []; }
    get size() { return this.a.length; }
    push(item) {
      this.a.push(item);
      let i = this.a.length - 1;
      while (i > 0) {
        const p = (i - 1) >> 1;
        if (this.a[p].f <= this.a[i].f) break;
        const t = this.a[p]; this.a[p] = this.a[i]; this.a[i] = t;
        i = p;
      }
    }
    pop() {
      const top = this.a[0];
      const last = this.a.pop();
      if (this.a.length) {
        this.a[0] = last;
        let i = 0;
        const n = this.a.length;
        while (true) {
          let l = (i << 1) + 1;
          let r = l + 1;
          let s = i;
          if (l < n && this.a[l].f < this.a[s].f) s = l;
          if (r < n && this.a[r].f < this.a[s].f) s = r;
          if (s === i) break;
          const t = this.a[i]; this.a[i] = this.a[s]; this.a[s] = t;
          i = s;
        }
      }
      return top;
    }
  }

  function segIntersectsRect(a, b, r) {
    const minX = Math.min(a.x, b.x);
    const maxX = Math.max(a.x, b.x);
    const minY = Math.min(a.y, b.y);
    const maxY = Math.max(a.y, b.y);
    if (maxX <= r.minX || minX >= r.maxX || maxY <= r.minY || minY >= r.maxY) return false;
    // Axis-aligned check covers orthogonal segments; for general diagonal check midpoint/samples
    if (Math.abs(a.x - b.x) < 0.5 || Math.abs(a.y - b.y) < 0.5) return true;
    const steps = 10;
    for (let i = 1; i < steps; i++) {
      const u = i / steps;
      const x = a.x + (b.x - a.x) * u;
      const y = a.y + (b.y - a.y) * u;
      if (x > r.minX && x < r.maxX && y > r.minY && y < r.maxY) return true;
    }
    return false;
  }

  function segCollinearOverlap(a, b, c, d, perpTol = 9, minOverlap = 12) {
    const aH = Math.abs(a.y - b.y) < 1;
    const cH = Math.abs(c.y - d.y) < 1;
    if (aH && cH && Math.abs(a.y - c.y) < perpTol) {
      const ov = Math.min(Math.max(a.x, b.x), Math.max(c.x, d.x)) - Math.max(Math.min(a.x, b.x), Math.min(c.x, d.x));
      return ov > minOverlap;
    }
    const aV = Math.abs(a.x - b.x) < 1;
    const cV = Math.abs(c.x - d.x) < 1;
    if (aV && cV && Math.abs(a.x - c.x) < perpTol) {
      const ov = Math.min(Math.max(a.y, b.y), Math.max(c.y, d.y)) - Math.max(Math.min(a.y, b.y), Math.min(c.y, d.y));
      return ov > minOverlap;
    }
    // Catch shallow straight diagonal arrows passing parallel right alongside an orthogonal horizontal/vertical run
    if ((aH && Math.abs(c.y - d.y) < 28) || (cH && Math.abs(a.y - b.y) < 28)) {
      const aMidY = (a.y + b.y) / 2, cMidY = (c.y + d.y) / 2;
      if (Math.abs(aMidY - cMidY) < perpTol + 6) {
        const ov = Math.min(Math.max(a.x, b.x), Math.max(c.x, d.x)) - Math.max(Math.min(a.x, b.x), Math.min(c.x, d.x));
        if (ov > minOverlap) return true;
      }
    }
    return false;
  }

  function polylineIsClear(pts, obstacles, routedSegs) {
    for (let i = 0; i < pts.length - 1; i++) {
      const a = pts[i];
      const b = pts[i + 1];
      for (let j = 0; j < obstacles.length; j++) {
        if (segIntersectsRect(a, b, obstacles[j])) return false;
      }
      for (let j = 0; j < routedSegs.length; j++) {
        if (segCollinearOverlap(a, b, routedSegs[j].a, routedSegs[j].b, 11, 10)) return false;
      }
    }
    return true;
  }

  function buildNaiveOrthogonal(p0, p1, fa, ta, coff) {
    const dx = coff && coff.dx ? coff.dx : 0;
    const dy = coff && coff.dy ? coff.dy : 0;
    const horizA = fa === 'left' || fa === 'right';
    const horizB = ta === 'left' || ta === 'right';
    const vertA = fa === 'top' || fa === 'bottom';
    const vertB = ta === 'top' || ta === 'bottom';

    if (Math.abs(p0.x - p1.x) < 2 && vertA && vertB && !dx) return [p0, p1];
    if (Math.abs(p0.y - p1.y) < 2 && horizA && horizB && !dy) return [p0, p1];

    if (vertA && horizB) {
      const cy = p1.y + dy;
      if (Math.abs(dy) < 1) return [p0, { x: p0.x, y: cy }, p1];
      return [p0, { x: p0.x, y: cy }, { x: p1.x, y: cy }, p1];
    }
    if (horizA && vertB) {
      const cx = p1.x + dx;
      if (Math.abs(dx) < 1) return [p0, { x: cx, y: p0.y }, p1];
      return [p0, { x: cx, y: p0.y }, { x: cx, y: p1.y }, p1];
    }
    if (vertA && vertB) {
      const midY = (p0.y + p1.y) / 2 + dy;
      return [p0, { x: p0.x, y: midY }, { x: p1.x, y: midY }, p1];
    }
    if (horizA && horizB) {
      const midX = (p0.x + p1.x) / 2 + dx;
      return [p0, { x: midX, y: p0.y }, { x: midX, y: p1.y }, p1];
    }
    return [p0, { x: p0.x + dx, y: p1.y + dy }, p1];
  }

  function routeAStar(p0, p1, fa, ta, obstacles, routedSegs, canvasW, canvasH, fromStub = 8, toStub = 8) {
    // Adaptive grid step keeps massive KEGG maps (e.g. 1770x3755) lightning fast while staying crisp
    const area = canvasW * canvasH;
    const STEP = area > 3500000 ? 22 : (area > 2000000 ? 18 : 14);
    const cols = Math.max(4, Math.floor((canvasW - 16) / STEP));
    const rows = Math.max(4, Math.floor((canvasH - 16) / STEP));
    const clampC = (c) => Math.max(1, Math.min(cols - 1, c));
    const clampR = (r) => Math.max(1, Math.min(rows - 1, r));
    const toGridX = (x) => clampC(Math.round(x / STEP));
    const toGridY = (y) => clampR(Math.round(y / STEP));

    // Step outward by staggered stub distances so shared-face exits never stack onto the same column
    const d0 = anchorDirection(fa);
    const d1 = anchorDirection(ta);
    const sPt = { x: p0.x + d0.x * fromStub, y: p0.y + d0.y * fromStub };
    const gPt = { x: p1.x + d1.x * toStub, y: p1.y + d1.y * toStub };

    let sc = toGridX(sPt.x), sr = toGridY(sPt.y);
    let gc = toGridX(gPt.x), gr = toGridY(gPt.y);

    // Precompute blocked obstacle mask & parallel corridor penalty
    const stride = cols + 1;
    const obsPenalty = new Float32Array((cols + 1) * (rows + 1));
    for (let j = 0; j < obstacles.length; j++) {
      const ob = obstacles[j];
      const c0 = Math.max(0, Math.floor(ob.minX / STEP));
      const c1 = Math.min(cols, Math.ceil(ob.maxX / STEP));
      const r0 = Math.max(0, Math.floor(ob.minY / STEP));
      const r1 = Math.min(rows, Math.ceil(ob.maxY / STEP));
      for (let r = r0; r <= r1; r++) {
        for (let c = c0; c <= c1; c++) {
          obsPenalty[r * stride + c] = 25000;
        }
      }
    }
    // Always keep start and goal cells passable
    obsPenalty[sr * stride + sc] = 0;
    obsPenalty[gr * stride + gc] = 0;

    // Parallel corridor / crossing cost lookup from routedSegs (mark ALL rows/cols within <11 px!)
    const segMaskH = new Uint8Array((cols + 1) * (rows + 1));
    const segMaskV = new Uint8Array((cols + 1) * (rows + 1));
    for (let j = 0; j < routedSegs.length; j++) {
      const s = routedSegs[j];
      const isH = Math.abs(s.a.y - s.b.y) < 1;
      const isV = Math.abs(s.a.x - s.b.x) < 1;
      if (isH) {
        const rMin = clampR(Math.floor((s.a.y - 16) / STEP));
        const rMax = clampR(Math.ceil((s.a.y + 16) / STEP));
        const c0 = Math.max(0, Math.floor(Math.min(s.a.x, s.b.x) / STEP));
        const c1 = Math.min(cols, Math.ceil(Math.max(s.a.x, s.b.x) / STEP));
        for (let r = rMin; r <= rMax; r++) {
          if (Math.abs(r * STEP - s.a.y) < 16) {
            for (let c = c0; c <= c1; c++) segMaskH[r * stride + c] = 1;
          }
        }
      } else if (isV) {
        const cMin = clampC(Math.floor((s.a.x - 16) / STEP));
        const cMax = clampC(Math.ceil((s.a.x + 16) / STEP));
        const r0 = Math.max(0, Math.floor(Math.min(s.a.y, s.b.y) / STEP));
        const r1 = Math.min(rows, Math.ceil(Math.max(s.a.y, s.b.y) / STEP));
        for (let c = cMin; c <= cMax; c++) {
          if (Math.abs(c * STEP - s.a.x) < 16) {
            for (let r = r0; r <= r1; r++) segMaskV[r * stride + c] = 1;
          }
        }
      }
    }

    // Step snapped start/goal cells off parallel corridors so wide-grid bridge stubs never overlap
    const shiftOffMask = (c, r, horiz, mask) => {
      for (const delta of [1, -1, 2, -2]) {
        const nc = horiz ? c : clampC(c + delta);
        const nr = horiz ? clampR(r + delta) : r;
        if (!mask[nr * stride + nc] && obsPenalty[nr * stride + nc] === 0) return [nc, nr];
      }
      return [c, r];
    };
    if ((fa === 'left' || fa === 'right') && segMaskH[sr * stride + sc]) [sc, sr] = shiftOffMask(sc, sr, true, segMaskH);
    else if ((fa === 'top' || fa === 'bottom') && segMaskV[sr * stride + sc]) [sc, sr] = shiftOffMask(sc, sr, false, segMaskV);
    if ((ta === 'left' || ta === 'right') && segMaskH[gr * stride + gc]) [gc, gr] = shiftOffMask(gc, gr, true, segMaskH);
    else if ((ta === 'top' || ta === 'bottom') && segMaskV[gr * stride + gc]) [gc, gr] = shiftOffMask(gc, gr, false, segMaskV);

    // Dirs: 0=right, 1=down, 2=left, 3=up
    const DX = [1, 0, -1, 0];
    const DY = [0, 1, 0, -1];
    const nStates = (cols + 1) * (rows + 1) * 4;
    const gScore = new Float32Array(nStates);
    gScore.fill(1e12);
    const parent = new Int32Array(nStates);
    parent.fill(-1);

    const heap = new MinHeap();
    const stateIdx = (c, r, d) => ((r * stride + c) << 2) + d;
    for (let d = 0; d < 4; d++) {
      const si = stateIdx(sc, sr, d);
      gScore[si] = 0;
      heap.push({ f: (Math.abs(gc - sc) + Math.abs(gr - sr)) * STEP * 1.15, g: 0, c: sc, r: sr, d });
    }

    let bestGoal = -1;
    let expanded = 0;
    const MAX_EXPAND = 220000;

    while (heap.size > 0 && expanded < MAX_EXPAND) {
      const cur = heap.pop();
      const si = stateIdx(cur.c, cur.r, cur.d);
      if (cur.g > gScore[si] + 1e-6) continue;
      if (cur.c === gc && cur.r === gr) {
        bestGoal = si;
        break;
      }
      expanded++;

      for (let nd = 0; nd < 4; nd++) {
        if ((nd + 2) % 4 === cur.d && !(cur.c === sc && cur.r === sr)) continue;
        const nc = cur.c + DX[nd];
        const nr = cur.r + DY[nd];
        if (nc < 1 || nc >= cols || nr < 1 || nr >= rows) continue;
        const bend = nd === cur.d ? 0 : 45;
        const cellIdx = nr * stride + nc;
        const obCost = obsPenalty[cellIdx];
        const isStepH = nd === 0 || nd === 2;
        const parCost = isStepH ? (segMaskH[cellIdx] ? 8000 : 0) : (segMaskV[cellIdx] ? 8000 : 0);
        const crossCost = isStepH ? (segMaskV[cellIdx] ? 65 : 0) : (segMaskH[cellIdx] ? 65 : 0);
        const ng = cur.g + STEP + bend + obCost + parCost + crossCost;
        const nsi = stateIdx(nc, nr, nd);
        if (ng < gScore[nsi]) {
          gScore[nsi] = ng;
          parent[nsi] = si;
          const h = (Math.abs(gc - nc) + Math.abs(gr - nr)) * STEP * 1.15;
          heap.push({ f: ng + h, g: ng, c: nc, r: nr, d: nd });
        }
      }
    }

    if (bestGoal < 0) return null;
    const raw = [];
    let curSi = bestGoal;
    while (curSi >= 0) {
      const cell = curSi >> 2;
      const r = Math.floor(cell / stride);
      const c = cell % stride;
      raw.push({ x: c * STEP, y: r * STEP });
      curSi = parent[curSi];
    }
    raw.reverse();
    // Connect p0 and p1 strictly orthogonally to the snapped grid endpoints (zero diagonal stubs)
    const first = raw[0];
    const last = raw[raw.length - 1];
    const bridgeStart = (fa === 'left' || fa === 'right')
      ? [{ x: first.x, y: p0.y }]
      : [{ x: p0.x, y: first.y }];
    const bridgeEnd = (ta === 'left' || ta === 'right')
      ? [{ x: last.x, y: p1.y }]
      : [{ x: p1.x, y: last.y }];
    return simplifyOrthogonal([p0, ...bridgeStart, ...raw, ...bridgeEnd, p1]);
  }

  function simplifyOrthogonal(pts) {
    if (pts.length <= 2) return pts;
    const out = [pts[0]];
    for (let i = 1; i < pts.length - 1; i++) {
      const a = out[out.length - 1];
      const b = pts[i];
      const c = pts[i + 1];
      const sameX = Math.abs(a.x - b.x) < 1 && Math.abs(b.x - c.x) < 1;
      const sameY = Math.abs(a.y - b.y) < 1 && Math.abs(b.y - c.y) < 1;
      if (!sameX && !sameY) out.push(b);
    }
    out.push(pts[pts.length - 1]);
    return out;
  }

  function deoverlapSegments(pts, routedSegs, obstacles, canvasW, canvasH) {
    if (!pts || pts.length < 3 || !routedSegs.length) return pts;
    const out = pts.map((p) => ({ x: p.x, y: p.y }));
    const hasOverlap = (a, b) => routedSegs.some((s) => segCollinearOverlap(a, b, s.a, s.b, 7.5, 10));
    const hitsObs = (a, b) => obstacles.some((o) => segIntersectsRect(a, b, o));

    for (let pass = 0; pass < 2; pass++) {
      let changed = false;
      for (let i = 1; i < out.length - 2; i++) {
        const a = out[i], b = out[i + 1];
        if (!hasOverlap(a, b)) continue;
        const isH = Math.abs(a.y - b.y) < 1;
        const isV = Math.abs(a.x - b.x) < 1;
        if (!isH && !isV) continue;
        for (const delta of [10, -10, 16, -16, 22, -22, 30, -30, 40, -40]) {
          const na = isH ? { x: a.x, y: a.y + delta } : { x: a.x + delta, y: a.y };
          const nb = isH ? { x: b.x, y: b.y + delta } : { x: b.x + delta, y: b.y };
          if (na.x < 10 || na.x > canvasW - 10 || na.y < 10 || na.y > canvasH - 10) continue;
          if (nb.x < 10 || nb.x > canvasW - 10 || nb.y < 10 || nb.y > canvasH - 10) continue;
          if (!hasOverlap(na, nb) && !hitsObs(na, nb) && !hitsObs(out[i - 1], na) && !hitsObs(nb, out[i + 2])) {
            out[i] = na;
            out[i + 1] = nb;
            changed = true;
            break;
          }
        }
      }
      if (!changed) break;
    }
    return simplifyOrthogonal(out);
  }

  function buildEdgeGeometry(edge, nodeMap, chemMap, portInfo, allObstacles, txObstacles, routedSegs, canvas) {
    const fromNode = nodeMap[edge.from];
    const toNode = nodeMap[edge.to];
    if (!fromNode || !toNode) return null;

    const pInfo = portInfo[edge.id] || Object.assign(inferAnchors(fromNode, toNode, edge), { fromOffset: 0, toOffset: 0, fromStub: 8, toStub: 8 });
    const { fromAnchor, toAnchor, fromOffset, toOffset } = pInfo;
    const fStub = pInfo.fromStub || 8;
    const tStub = pInfo.toStub || 8;
    const p0 = getAnchorPoint(fromNode, fromAnchor, chemMap, 9, fromOffset);
    const p1 = getAnchorPoint(toNode, toAnchor, chemMap, 9, toOffset);
    const routing = edge.routing || 'orthogonal';
    const coff = edge.curveOffset || { dx: 0, dy: 0 };

    if (routing === 'straight') {
      const straightPts = [p0, p1];
      const obs = allObstacles.map((o) => {
        if (o.id === edge.from || o.id === edge.to) {
          // Keep own endpoint card/label rect tight (minus 1px) so arrows NEVER cut back across their own label!
          return { id: o.id, minX: o.minX + 12, minY: o.minY + 12, maxX: o.maxX - 12, maxY: o.maxY - 12 };
        }
        return o;
      });
      const txObs = txObstacles.filter((t) => {
        const spansMem = (p0.y < t.maxY && p1.y > t.minY) || (p1.y < t.maxY && p0.y > t.minY);
        return !(spansMem && Math.abs(p0.x - t.cx) < t.hg + 6 && Math.abs(p1.x - t.cx) < t.hg + 6);
      });
      const combinedObs = obs.concat(txObs);
      if (polylineIsClear(straightPts, combinedObs, routedSegs)) {
        return {
          d: `M ${fmt(p0.x)} ${fmt(p0.y)} L ${fmt(p1.x)} ${fmt(p1.y)}`,
          samples: straightPts,
          midHandle: { x: (p0.x + p1.x) / 2, y: (p0.y + p1.y) / 2 },
          fromPt: p0, toPt: p1, rawPts: straightPts,
        };
      }
      // Straight line hits an obstacle or runs collinearly on another line -> route via A*!
      const routed = routeAStar(p0, p1, fromAnchor, toAnchor, combinedObs, routedSegs, canvas.width || 1100, canvas.height || 760, fStub, tStub);
      const tightObs = combinedObs.map((o) => o.id && !o.id.startsWith('__')
        ? { id: o.id, minX: o.minX + 8, minY: o.minY + 8, maxX: o.maxX - 8, maxY: o.maxY - 8 }
        : o);
      const pts = deoverlapSegments(routed || buildNaiveOrthogonal(p0, p1, fromAnchor, toAnchor, coff), routedSegs, tightObs, canvas.width || 1100, canvas.height || 760);
      const radius = Number.isFinite(edge.cornerRadius) ? Math.max(0, edge.cornerRadius) : 14;
      const { d, samples } = roundedPolylinePath(pts, radius);
      const midPt = samplePolylineAt(samples, 0.5);
      return { d, samples, midHandle: { x: midPt.x, y: midPt.y }, fromPt: p0, toPt: p1, rawPts: pts };
    }

    if (routing === 'bezier') {
      const d0 = anchorDirection(fromAnchor);
      const d1 = anchorDirection(toAnchor);
      const dist = Math.hypot(p1.x - p0.x, p1.y - p0.y);
      const hl = Math.max(24, Math.min(110, dist * 0.42));
      const c1 = { x: p0.x + d0.x * hl + (coff.dx || 0), y: p0.y + d0.y * hl + (coff.dy || 0) };
      const c2 = { x: p1.x + d1.x * hl + (coff.dx || 0), y: p1.y + d1.y * hl + (coff.dy || 0) };
      const samples = sampleCubicBezier(p0, c1, c2, p1, 32);
      return {
        d: `M ${fmt(p0.x)} ${fmt(p0.y)} C ${fmt(c1.x)} ${fmt(c1.y)}, ${fmt(c2.x)} ${fmt(c2.y)}, ${fmt(p1.x)} ${fmt(p1.y)}`,
        samples,
        midHandle: evalCubicBezier(p0, c1, c2, p1, 0.5),
        fromPt: p0, toPt: p1,
      };
    }

    // Orthogonal routing with explicit waypoints preserved OR automatic A* obstacle avoidance
    let pts;
    const hasCustomWaypoints = Array.isArray(edge.waypoints) && edge.waypoints.length > 0;
    const hasCustomOffset = coff && (Math.abs(coff.dx || 0) > 0.5 || Math.abs(coff.dy || 0) > 0.5);
    const isTransportEdge = Math.abs(p0.x - p1.x) < 12 && txObstacles.some((t) => Math.abs(p0.x - t.cx) < t.hg + 6);

    if (hasCustomWaypoints) {
      pts = [p0, ...edge.waypoints.map((w) => ({ x: w.x, y: w.y })), p1];
    } else if (hasCustomOffset || isTransportEdge) {
      pts = buildNaiveOrthogonal(p0, p1, fromAnchor, toAnchor, coff);
    } else {
      const obs = allObstacles.map((o) => {
        if (o.id === edge.from || o.id === edge.to) {
          // Keep own endpoint card/label rect tight (minus 1px) so arrows NEVER cut back across their own label!
          return { id: o.id, minX: o.minX + 12, minY: o.minY + 12, maxX: o.maxX - 12, maxY: o.maxY - 12 };
        }
        return o;
      });
      const txObs = txObstacles.filter((t) => {
        // Exempt transporter if edge passes straight through it vertically
        const spansMem = (p0.y < t.maxY && p1.y > t.minY) || (p1.y < t.maxY && p0.y > t.minY);
        return !(spansMem && Math.abs(p0.x - t.cx) < t.hg + 6 && Math.abs(p1.x - t.cx) < t.hg + 6);
      });
      const combinedObs = obs.concat(txObs);
      const naive = buildNaiveOrthogonal(p0, p1, fromAnchor, toAnchor, coff);
      if (polylineIsClear(naive, combinedObs, routedSegs)) {
        pts = naive;
      } else {
        // Try A* orthogonal obstacle-free routing; fall back to naive if unreachable
        const routed = routeAStar(p0, p1, fromAnchor, toAnchor, combinedObs, routedSegs, canvas.width || 1100, canvas.height || 760, fStub, tStub);
        const tightObs = combinedObs.map((o) => o.id && !o.id.startsWith('__')
          ? { id: o.id, minX: o.minX + 8, minY: o.minY + 8, maxX: o.maxX - 8, maxY: o.maxY - 8 }
          : o);
        pts = deoverlapSegments(routed || naive, routedSegs, tightObs, canvas.width || 1100, canvas.height || 760);
      }
    }

    const radius = Number.isFinite(edge.cornerRadius) ? Math.max(0, edge.cornerRadius) : 14;
    const { d, samples } = roundedPolylinePath(pts, radius);
    const midPt = samplePolylineAt(samples, 0.5);
    return { d, samples, midHandle: { x: midPt.x, y: midPt.y }, fromPt: p0, toPt: p1, rawPts: pts };
  }

  function roundedPolylinePath(pts, radius) {
    const clean = [];
    for (const p of pts) {
      if (!clean.length || Math.hypot(p.x - clean[clean.length - 1].x, p.y - clean[clean.length - 1].y) > 0.5) {
        clean.push(p);
      }
    }
    if (clean.length < 2) return { d: '', samples: clean };
    if (clean.length === 2 || radius <= 0.1) {
      return {
        d: clean.map((p, i) => `${i === 0 ? 'M' : 'L'} ${fmt(p.x)} ${fmt(p.y)}`).join(' '),
        samples: clean,
      };
    }
    const parts = [`M ${fmt(clean[0].x)} ${fmt(clean[0].y)}`];
    const samples = [clean[0]];
    for (let i = 1; i < clean.length - 1; i++) {
      const prev = clean[i - 1];
      const curr = clean[i];
      const next = clean[i + 1];
      const v1x = curr.x - prev.x, v1y = curr.y - prev.y;
      const v2x = next.x - curr.x, v2y = next.y - curr.y;
      const l1 = Math.hypot(v1x, v1y), l2 = Math.hypot(v2x, v2y);
      if (l1 < 1 || l2 < 1) {
        parts.push(`L ${fmt(curr.x)} ${fmt(curr.y)}`);
        samples.push(curr);
        continue;
      }
      const r = Math.min(radius, l1 * 0.45, l2 * 0.45);
      const s = { x: curr.x - (v1x / l1) * r, y: curr.y - (v1y / l1) * r };
      const e = { x: curr.x + (v2x / l2) * r, y: curr.y + (v2y / l2) * r };
      parts.push(`L ${fmt(s.x)} ${fmt(s.y)}`);
      parts.push(`Q ${fmt(curr.x)} ${fmt(curr.y)} ${fmt(e.x)} ${fmt(e.y)}`);
      samples.push(s);
      for (let k = 1; k <= 6; k++) {
        const u = k / 6, inv = 1 - u;
        samples.push({
          x: inv * inv * s.x + 2 * inv * u * curr.x + u * u * e.x,
          y: inv * inv * s.y + 2 * inv * u * curr.y + u * u * e.y,
        });
      }
    }
    const last = clean[clean.length - 1];
    parts.push(`L ${fmt(last.x)} ${fmt(last.y)}`);
    samples.push(last);
    return { d: parts.join(' '), samples };
  }

  function evalCubicBezier(p0, p1, p2, p3, t) {
    const u = 1 - t;
    return {
      x: u * u * u * p0.x + 3 * u * u * t * p1.x + 3 * u * t * t * p2.x + t * t * t * p3.x,
      y: u * u * u * p0.y + 3 * u * u * t * p1.y + 3 * u * t * t * p2.y + t * t * t * p3.y,
    };
  }

  function sampleCubicBezier(p0, p1, p2, p3, n) {
    const out = [];
    for (let i = 0; i <= n; i++) out.push(evalCubicBezier(p0, p1, p2, p3, i / n));
    return out;
  }

  function polylineLength(samples) {
    let total = 0;
    for (let i = 1; i < samples.length; i++) total += Math.hypot(samples[i].x - samples[i - 1].x, samples[i].y - samples[i - 1].y);
    return total;
  }

  function samplePolylineAt(samples, t) {
    if (!samples || !samples.length) return { x: 0, y: 0, tx: 1, ty: 0, length: 0 };
    if (samples.length === 1) return { x: samples[0].x, y: samples[0].y, tx: 1, ty: 0, length: 0 };
    const total = polylineLength(samples);
    if (total < 1e-6) return { x: samples[0].x, y: samples[0].y, tx: 1, ty: 0, length: 0 };
    const target = Math.max(0, Math.min(1, t)) * total;
    let acc = 0;
    for (let i = 1; i < samples.length; i++) {
      const a = samples[i - 1], b = samples[i];
      const seg = Math.hypot(b.x - a.x, b.y - a.y);
      if (acc + seg >= target || i === samples.length - 1) {
        const u = seg > 1e-6 ? (target - acc) / seg : 0;
        const tx = seg > 1e-6 ? (b.x - a.x) / seg : 1;
        const ty = seg > 1e-6 ? (b.y - a.y) / seg : 0;
        return { x: a.x + (b.x - a.x) * u, y: a.y + (b.y - a.y) * u, tx, ty, length: total };
      }
      acc += seg;
    }
    const last = samples[samples.length - 1], prev = samples[samples.length - 2];
    const len = Math.hypot(last.x - prev.x, last.y - prev.y) || 1;
    return { x: last.x, y: last.y, tx: (last.x - prev.x) / len, ty: (last.y - prev.y) / len, length: total };
  }

  function stealthArrowPolygon(tipX, tipY, tx, ty, length, halfWidth) {
    const nx = -ty, ny = tx;
    const bx = tipX - tx * length, by = tipY - ty * length;
    const ix = tipX - tx * (length * 0.68), iy = tipY - ty * (length * 0.68);
    return `M ${fmt(tipX)} ${fmt(tipY)} L ${fmt(bx + nx * halfWidth)} ${fmt(by + ny * halfWidth)} L ${fmt(ix)} ${fmt(iy)} L ${fmt(bx - nx * halfWidth)} ${fmt(by - ny * halfWidth)} Z`;
  }

  function mountChemFragment(parent, svgGStr, targetX, targetY, viewBox, scale, extraAttrs) {
    if (!svgGStr) return null;
    const wrapper = el('g', Object.assign({ class: 'chem-mol-wrap' }, extraAttrs || {}), parent);
    const parser = new DOMParser();
    const doc = parser.parseFromString(`<svg xmlns="${SVG_NS}">${svgGStr}</svg>`, 'image/svg+xml');
    if (doc.querySelector('parsererror') || !doc.documentElement.firstElementChild) return null;
    const vb = Array.isArray(viewBox) && viewBox.length === 4 ? viewBox : [0, 0, 90, 60];
    const [vx, vy, vw, vh] = vb;
    const imported = document.importNode(doc.documentElement.firstElementChild, true);
    imported.querySelectorAll('rect').forEach((r) => {
      const fill = (r.getAttribute('fill') || '').toLowerCase();
      const style = (r.getAttribute('style') || '').toLowerCase();
      if (fill === '#ffffff' || fill === 'white' || fill === '#fff' || style.includes('fill:#ffffff') || style.includes('fill:white')) r.remove();
    });
    imported.querySelectorAll('text').forEach((t) => t.setAttribute('font-family', FONT_STACK));
    wrapper.setAttribute(
      'transform',
      `translate(${fmt(targetX)}, ${fmt(targetY)}) scale(${fmt(scale)}) translate(${fmt(-(vx + vw / 2))}, ${fmt(-(vy + vh / 2))})`
    );
    wrapper.appendChild(imported);
    return wrapper;
  }

  /* ================= Layers ================= */
  function renderDefs(defs) {
    clearEl(defs);
    const gEx = el('linearGradient', { id: 'grad_extracellular', x1: '0%', y1: '0%', x2: '0%', y2: '100%' }, defs);
    el('stop', { offset: '0%', 'stop-color': PALETTE.extraTop }, gEx);
    el('stop', { offset: '100%', 'stop-color': PALETTE.extraBottom }, gEx);
    const gCy = el('linearGradient', { id: 'grad_cytoplasm', x1: '0%', y1: '0%', x2: '0%', y2: '100%' }, defs);
    el('stop', { offset: '0%', 'stop-color': PALETTE.cytoTop }, gCy);
    el('stop', { offset: '100%', 'stop-color': PALETTE.cytoBottom }, gCy);
  }

  function renderBackground(layer, canvas) {
    clearEl(layer);
    const w = canvas.width, h = canvas.height;
    el('rect', { x: 0, y: 0, width: w, height: h, fill: '#FFFFFF' }, layer);
    if (canvas.showMembrane) {
      const memY = canvas.membraneY || 165, memH = canvas.membraneHeight || 46;
      const extraTop = Math.max(0, memY - 125);
      el('rect', { x: 0, y: extraTop, width: w, height: memY - extraTop, fill: 'url(#grad_extracellular)' }, layer);
      el('rect', { x: 0, y: memY + memH, width: w, height: h - (memY + memH), fill: 'url(#grad_cytoplasm)' }, layer);
      if (canvas.extracellularLabel !== '') {
        const t = el('text', { x: 24, y: memY - 10, fill: '#231F20', 'font-family': FONT_STACK, 'font-size': '14', 'font-weight': '400' }, layer);
        t.textContent = canvas.extracellularLabel || 'Extracellular';
      }
      if (canvas.cytoplasmLabel !== '') {
        const t = el('text', { x: 24, y: memY + memH + 22, fill: '#231F20', 'font-family': FONT_STACK, 'font-size': '14', 'font-weight': '400' }, layer);
        t.textContent = canvas.cytoplasmLabel || 'Cytoplasm';
      }
    } else {
      el('rect', { x: 0, y: 0, width: w, height: h, fill: 'url(#grad_cytoplasm)', opacity: '0.45' }, layer);
    }
  }

  function renderMembrane(layer, canvas, transporters) {
    clearEl(layer);
    if (!canvas.showMembrane) return;
    const w = canvas.width, memY = canvas.membraneY || 165, memH = canvas.membraneHeight || 46, midY = memY + memH / 2;
    const pitch = 10.6, rHead = 4.55, marginX = 24;
    const gaps = (transporters || []).map((tx) => {
      const hg = getTransporterGap(tx);
      return [tx.x - hg, tx.x + hg];
    });
    const isBlocked = (x) => gaps.some(([a, b]) => x > a - 3 && x < b + 3);
    let idx = 0;
    for (let x = marginX + rHead; x <= w - marginX - rHead; x += pitch, idx++) {
      if (isBlocked(x)) continue;
      const jitter = ((idx % 3) - 1) * 0.18;
      const topCy = memY + rHead + 0.6 + jitter, botCy = memY + memH - rHead - 0.6 - jitter;
      const tTopS = topCy + rHead - 0.6, tTopE = midY - 1.2;
      const tBotS = botCy - rHead + 0.6, tBotE = midY + 1.2;
      el('path', { d: `M ${fmt(x - 1.7)} ${fmt(tTopS)} C ${fmt(x - 3.3)} ${fmt(tTopS + 4)}, ${fmt(x - 0.2)} ${fmt(tTopE - 4)}, ${fmt(x - 1.8)} ${fmt(tTopE)}`, fill: 'none', stroke: PALETTE.lipidTailStroke, 'stroke-width': '0.68', 'stroke-linecap': 'round' }, layer);
      el('path', { d: `M ${fmt(x + 1.7)} ${fmt(tTopS)} C ${fmt(x + 0.1)} ${fmt(tTopS + 4)}, ${fmt(x + 3.2)} ${fmt(tTopE - 4)}, ${fmt(x + 1.6)} ${fmt(tTopE)}`, fill: 'none', stroke: PALETTE.lipidTailStroke, 'stroke-width': '0.68', 'stroke-linecap': 'round' }, layer);
      el('path', { d: `M ${fmt(x - 1.7)} ${fmt(tBotS)} C ${fmt(x - 0.1)} ${fmt(tBotS - 4)}, ${fmt(x - 3.2)} ${fmt(tBotE + 4)}, ${fmt(x - 1.6)} ${fmt(tBotE)}`, fill: 'none', stroke: PALETTE.lipidTailStroke, 'stroke-width': '0.68', 'stroke-linecap': 'round' }, layer);
      el('path', { d: `M ${fmt(x + 1.7)} ${fmt(tBotS)} C ${fmt(x + 3.3)} ${fmt(tBotS - 4)}, ${fmt(x + 0.2)} ${fmt(tBotE + 4)}, ${fmt(x + 1.8)} ${fmt(tBotE)}`, fill: 'none', stroke: PALETTE.lipidTailStroke, 'stroke-width': '0.68', 'stroke-linecap': 'round' }, layer);
      el('circle', { cx: fmt(x), cy: fmt(topCy), r: fmt(rHead), fill: PALETTE.lipidHeadFill, stroke: PALETTE.lipidHeadStroke, 'stroke-width': '0.62' }, layer);
      el('circle', { cx: fmt(x), cy: fmt(botCy), r: fmt(rHead), fill: PALETTE.lipidHeadFill, stroke: PALETTE.lipidHeadStroke, 'stroke-width': '0.62' }, layer);
    }
  }

  function renderRegions(layer, pathway, chemMap) {
    clearEl(layer);
    for (const reg of pathway.regions || []) {
      el('rect', {
        x: fmt(reg.x), y: fmt(reg.y), width: fmt(reg.w), height: fmt(reg.h),
        rx: reg.rx !== undefined ? fmt(reg.rx) : '0',
        fill: reg.fill || (reg.type === 'milestone' ? PALETTE.sageBox : PALETTE.lavenderBox),
        stroke: reg.stroke || 'none', 'stroke-width': reg.stroke ? '0.8' : null,
        'data-id': reg.id, 'data-kind': 'region',
      }, layer);
    }
    for (const node of pathway.nodes || []) {
      if (!node.highlightBox) continue;
      const cb = getNodeCardBounds(node, chemMap);
      el('rect', {
        x: fmt(cb.minX), y: fmt(cb.minY), width: fmt(cb.maxX - cb.minX), height: fmt(cb.maxY - cb.minY),
        fill: node.highlightBox, stroke: 'none', 'data-node-box': node.id,
      }, layer);
    }
  }

  function drawSubLabel(parent, x, y, text, color, fontSize) {
    const t = el('text', {
      x: fmt(x), y: fmt(y), fill: color, 'text-anchor': 'middle',
      'font-family': FONT_STACK, 'font-size': fmt(fontSize), 'font-weight': '600',
    }, parent);
    t.textContent = text;
  }

  function renderTransporters(layer, canvas, transporters) {
    clearEl(layer);
    if (!canvas.showMembrane) return;
    const midY = (canvas.membraneY || 165) + (canvas.membraneHeight || 46) / 2;
    for (const tx of transporters || []) {
      const g = el('g', { 'data-id': tx.id, 'data-kind': 'transporter', transform: `translate(${fmt(tx.x)}, ${fmt(midY)})` }, layer);
      const subs = Array.isArray(tx.subunits) ? tx.subunits : [];
      if (tx.archetype === 'abc_5sub') {
        const [sA, sC, sD, sE, sF] = [
          subs[0] || { id: 'A', fill: '#00A65F', textColor: '#000000' },
          subs[1] || { id: 'C', fill: '#2AB9E7', textColor: '#000000' },
          subs[2] || { id: 'D', fill: '#B88E62', textColor: '#000000' },
          subs[3] || { id: 'E', fill: '#F6AA2B', textColor: '#000000' },
          subs[4] || { id: 'F', fill: '#EC3780', textColor: '#000000' },
        ];
        el('rect', { x: -35, y: -25, width: 7, height: 50, rx: 3, fill: sA.fill, stroke: '#111827', 'stroke-width': '0.9' }, g);
        el('path', { d: 'M -31 -22 C -31 -40, -18 -46, -12 -46', fill: 'none', stroke: '#111827', 'stroke-width': '1.0' }, g);
        el('ellipse', { cx: 0, cy: -42, rx: 19, ry: 18, fill: sA.fill, stroke: '#111827', 'stroke-width': '0.95' }, g);
        el('path', { d: 'M -2 -27 L -18 -27 C -25 -27, -27 -10, -26 6 C -25 18, -16 25, -2 25 Z', fill: sC.fill, stroke: '#111827', 'stroke-width': '0.95' }, g);
        el('path', { d: 'M 2 -27 L 18 -27 C 25 -27, 27 -10, 26 6 C 25 18, 16 25, 2 25 Z', fill: sD.fill, stroke: '#111827', 'stroke-width': '0.95' }, g);
        el('ellipse', { cx: -14, cy: 33, rx: 16, ry: 14, fill: sE.fill, stroke: '#111827', 'stroke-width': '0.95' }, g);
        el('ellipse', { cx: 14, cy: 33, rx: 16, ry: 14, fill: sF.fill, stroke: '#111827', 'stroke-width': '0.95' }, g);
        drawSubLabel(g, 0, -37.5, sA.id, sA.textColor || '#000000', 13);
        drawSubLabel(g, -13, 3, sC.id, sC.textColor || '#000000', 13);
        drawSubLabel(g, 13, 3, sD.id, sD.textColor || '#000000', 13);
        drawSubLabel(g, -14, 37.5, sE.id, sE.textColor || '#000000', 13);
        drawSubLabel(g, 14, 37.5, sF.id, sF.textColor || '#000000', 13);
      } else if (tx.archetype === 'abc_fused') {
        const sMain = subs[0] || { id: 'LysX', fill: '#007CED', textColor: '#000000' };
        const sY1 = subs[1] || { id: 'Y', fill: '#00A65F', textColor: '#000000' };
        const sY2 = subs[2] || { id: 'Y', fill: sY1.fill, textColor: sY1.textColor || '#000000' };
        el('path', { d: 'M -18 -27 C -24 -36, -22 -52, 0 -52 C 22 -52, 24 -36, 18 -27 L 26 -24 L 26 24 L -26 24 L -26 -24 Z', fill: sMain.fill, stroke: '#111827', 'stroke-width': '0.95' }, g);
        el('line', { x1: -20, y1: -27, x2: 20, y2: -27, stroke: '#111827', 'stroke-width': '0.9', 'stroke-dasharray': '2.5 2' }, g);
        el('ellipse', { cx: -14, cy: 33, rx: 16, ry: 14, fill: sY1.fill, stroke: '#111827', 'stroke-width': '0.95' }, g);
        el('ellipse', { cx: 14, cy: 33, rx: 16, ry: 14, fill: sY2.fill, stroke: '#111827', 'stroke-width': '0.95' }, g);
        drawSubLabel(g, 0, 2, sMain.id, sMain.textColor || '#000000', sMain.id.length > 3 ? 11.5 : 13);
        drawSubLabel(g, -14, 37.5, sY1.id, sY1.textColor || '#000000', 13);
        drawSubLabel(g, 14, 37.5, sY2.id, sY2.textColor || '#000000', 13);
      } else if (tx.archetype === 'pts') {
        const sC = subs[0] || { id: 'EIIC', fill: '#3B82F6', textColor: '#FFFFFF' };
        const sB = subs[1] || { id: 'B', fill: '#F59E0B', textColor: '#000000' };
        const sA = subs[2] || { id: 'A', fill: '#10B981', textColor: '#000000' };
        el('rect', { x: -25, y: -25, width: 24, height: 50, rx: 8, fill: sC.fill, stroke: '#111827', 'stroke-width': '0.95' }, g);
        el('rect', { x: 1, y: -25, width: 24, height: 50, rx: 8, fill: sC.fill, stroke: '#111827', 'stroke-width': '0.95' }, g);
        el('ellipse', { cx: -12, cy: 34, rx: 14, ry: 11, fill: sB.fill, stroke: '#111827', 'stroke-width': '0.9' }, g);
        el('ellipse', { cx: 13, cy: 34, rx: 14, ry: 11, fill: sA.fill, stroke: '#111827', 'stroke-width': '0.9' }, g);
        drawSubLabel(g, 0, 3, sC.id, sC.textColor || '#000000', 10.5);
        drawSubLabel(g, -12, 38, sB.id, sB.textColor || '#000000', 11);
        drawSubLabel(g, 13, 38, sA.id, sA.textColor || '#000000', 11);
      } else if (tx.archetype === 'mfs') {
        const sM = subs[0] || { id: 'MFS', fill: '#64748B', textColor: '#FFFFFF' };
        el('path', { d: 'M -22 -25 L -4 -25 L -2 25 L -22 25 C -26 8, -26 -8, -22 -25 Z', fill: sM.fill, stroke: '#111827', 'stroke-width': '0.95' }, g);
        el('path', { d: 'M 4 -25 L 22 -25 C 26 -8, 26 8, 22 25 L 2 25 Z', fill: sM.fill, stroke: '#111827', 'stroke-width': '0.95' }, g);
        drawSubLabel(g, 0, 4, sM.id, sM.textColor || '#FFFFFF', 9.5);
      } else {
        el('rect', { x: -21, y: -25, width: 42, height: 50, rx: 10, fill: '#FBF5EE', stroke: '#B88E62', 'stroke-width': '1.6', 'stroke-dasharray': '4 3' }, g);
        drawSubLabel(g, 0, 6, '?', '#8B6239', 18);
      }
    }
  }

  function collectStaticTextObstacles(pathway) {
    const obs = [];
    const canvas = pathway.canvas || { width: 1100, height: 760 };
    const memY = canvas.membraneY || 165;
    const memH = canvas.membraneHeight || 46;
    if (canvas.showMembrane) {
      if (canvas.extracellularLabel !== '') {
        const lbl = canvas.extracellularLabel || 'Extracellular';
        obs.push({ id: '__extra', minX: 20, minY: memY - 26, maxX: 28 + estimateTextWidth(lbl, 14), maxY: memY - 4 });
      }
      if (canvas.cytoplasmLabel !== '') {
        const lbl = canvas.cytoplasmLabel || 'Cytoplasm';
        obs.push({ id: '__cyto', minX: 20, minY: memY + memH + 6, maxX: 28 + estimateTextWidth(lbl, 14), maxY: memY + memH + 28 });
      }
    }
    for (const reg of pathway.regions || []) {
      if (!reg.label) continue;
      obs.push({ id: `__reg_${reg.id}`, minX: reg.x - 2, minY: reg.y - 22, maxX: reg.x + estimateTextWidth(reg.label, 12.5) + 6, maxY: reg.y - 2 });
    }
    for (const ann of pathway.annotations || []) {
      if (!ann.text) continue;
      const lines = String(ann.text).split('\n'), fs = ann.fontSize || 14, lh = fs * 1.16;
      const maxW = Math.max(...lines.map((l) => estimateTextWidth(l, fs)));
      const minX = ann.align === 'center' ? ann.x - maxW / 2 : (ann.align === 'right' ? ann.x - maxW : ann.x);
      obs.push({ id: `__ann_${ann.id}`, minX: minX - 4, minY: ann.y - fs - 2, maxX: minX + maxW + 4, maxY: ann.y + (lines.length - 1) * lh + 6 });
    }
    return obs;
  }

  function computeRouteCacheKey(pathway) {
    const c = pathway.canvas || {};
    const ns = (pathway.nodes || []).map((n) => `${n.id}:${Math.round(n.x)},${Math.round(n.y)},${n.scale || 1},${n.labelPos || ''},${n.highlightBox ? 1 : 0}`).join('|');
    const es = (pathway.edges || []).map((e) => `${e.id}:${e.from}>${e.to}:${e.fromAnchor || ''}:${e.toAnchor || ''}:${e.routing || ''}:${e.cornerRadius ?? ''}:${JSON.stringify(e.curveOffset || {})}:${(e.waypoints || []).length}`).join('|');
    const ts = (pathway.transporters || []).map((t) => `${t.id}:${Math.round(t.x)}`).join('|');
    const rs = (pathway.regions || []).map((r) => `${r.id}:${Math.round(r.x)},${Math.round(r.y)}`).join('|');
    const as = (pathway.annotations || []).map((a) => `${a.id}:${Math.round(a.x)},${Math.round(a.y)}`).join('|');
    return `${pathway.id}|${c.width}x${c.height}|${c.showMembrane ? 1 : 0}|${ns}|${es}|${ts}|${rs}|${as}`;
  }

  function renderArrows(layer, pathway, nodeMap, chemMap) {
    clearEl(layer);
    const canvas = pathway.canvas || { width: 1100, height: 760 };
    const cacheKey = computeRouteCacheKey(pathway);
    let geomMap = (pathway._routeCache && pathway._routeCache.key === cacheKey) ? pathway._routeCache.geomMap : null;

    if (!geomMap) {
      const portInfo = distributeNodePorts(pathway.edges || [], nodeMap, chemMap);
      const nodeObstacles = (pathway.nodes || []).map((n) => {
        const cb = getNodeCardBounds(n, chemMap);
        return { id: n.id, minX: cb.minX - 10, minY: cb.minY - 10, maxX: cb.maxX + 10, maxY: cb.maxY + 10 };
      }).concat(collectStaticTextObstacles(pathway));
      const txObstacles = canvas.showMembrane
        ? (pathway.transporters || []).map((tx) => {
            const hg = getTransporterGap(tx);
            const midY = (canvas.membraneY || 165) + (canvas.membraneHeight || 46) / 2;
            return { id: tx.id, cx: tx.x, hg, minX: tx.x - hg - 6, minY: midY - 56, maxX: tx.x + hg + 6, maxY: midY + 48 };
          })
        : [];
      const routedSegs = [];
      geomMap = {};
      for (const edge of pathway.edges || []) {
        const geom = buildEdgeGeometry(edge, nodeMap, chemMap, portInfo, nodeObstacles, txObstacles, routedSegs, canvas);
        if (!geom || !geom.d) continue;
        geomMap[edge.id] = geom;
        if (geom.rawPts) {
          for (let i = 0; i < geom.rawPts.length - 1; i++) {
            routedSegs.push({ a: geom.rawPts[i], b: geom.rawPts[i + 1], edgeId: edge.id });
          }
        }
      }
      pathway._routeCache = { key: cacheKey, geomMap };
    }

    for (const edge of pathway.edges || []) {
      const geom = geomMap[edge.id];
      if (!geom || !geom.d) continue;

      const color = resolveEdgeColor(edge);
      const sw = edge.strokeWidth || 2.15;
      const g = el('g', { 'data-id': edge.id, 'data-kind': 'edge' }, layer);
      const pathAttrs = {
        d: geom.d, fill: 'none', stroke: color, 'stroke-width': fmt(sw),
        'stroke-linecap': 'butt', 'stroke-linejoin': 'round',
      };
      if (edge.dashed) pathAttrs['stroke-dasharray'] = edge.dashArray || '6 4';
      el('path', pathAttrs, g);

      const endSample = samplePolylineAt(geom.samples, 1.0);
      if (edge.inhibition || edge.regime === 'inhibition') {
        const nx = -endSample.ty, ny = endSample.tx, hw = 6.5;
        el('line', {
          x1: fmt(endSample.x + nx * hw), y1: fmt(endSample.y + ny * hw),
          x2: fmt(endSample.x - nx * hw), y2: fmt(endSample.y - ny * hw),
          stroke: color, 'stroke-width': fmt(sw * 1.15), 'stroke-linecap': 'round',
        }, g);
      } else {
        el('path', { d: stealthArrowPolygon(endSample.x, endSample.y, endSample.tx, endSample.ty, 10.2, 4.9), fill: color, stroke: 'none' }, g);
      }

      for (const mt of edge.midArrowheads || []) {
        const s = samplePolylineAt(geom.samples, mt);
        el('path', { d: stealthArrowPolygon(s.x, s.y, s.tx, s.ty, 9.6, 4.7), fill: color, stroke: 'none' }, g);
      }
    }

    return geomMap;
  }

  function formatCazyBadgeText(cazy) {
    if (!cazy) return '';
    if (typeof cazy === 'string') return cazy;
    const fam = cazy.family || '';
    const mech = cazy.mechanism || '';
    const shortMech = mech === 'inverting' ? 'inv'
      : mech === 'retaining' ? 'ret'
      : mech === 'lyase' ? 'lyase'
      : mech === 'deacetylase' ? 'deac'
      : mech.slice(0, 4);
    return shortMech ? `${fam} · ${shortMech}` : fam;
  }

  function renderCazyBadge(parent, x, cy, cazy, align) {
    const label = formatCazyBadgeText(cazy);
    if (!label) return;
    const padX = 4.5, w = label.length * 5.0 + padX * 2, h = 12.5;
    let rx = x;
    if (align === 'end') rx = x - w;
    else if (align === 'middle') rx = x - w / 2;
    el('rect', { x: fmt(rx), y: fmt(cy - h / 2), width: fmt(w), height: fmt(h), rx: '3', fill: PALETTE.cazyBg, stroke: PALETTE.cazyBorder, 'stroke-width': '0.65' }, parent);
    const t = el('text', { x: fmt(rx + w / 2), y: fmt(cy + 2.9), fill: PALETTE.cazyInk, 'text-anchor': 'middle', 'font-family': FONT_STACK, 'font-size': '8.0', 'font-weight': '600' }, parent);
    t.textContent = label;
  }

  function formatEnzPair(enz) {
    const prot = String(enz.protein || '').trim();
    const rawLoc = String(enz.locus || '').trim().replace(/^\(|\)$/g, '');
    if (!rawLoc) return { prot, locStr: '' };
    if (prot.toLowerCase() === rawLoc.toLowerCase() || prot.toLowerCase().includes(rawLoc.toLowerCase())) {
      return { prot: prot || rawLoc, locStr: '' };
    }
    return { prot, locStr: `(${rawLoc})` };
  }

  function seedOccupancyRects(pathway, chemMap, geomMap) {
    const rects = [];
    const canvas = pathway.canvas || { width: 1100, height: 760 };
    if (canvas.showMembrane) {
      const memY = canvas.membraneY || 165, memH = canvas.membraneHeight || 46;
      const midY = memY + memH / 2;
      if (canvas.extracellularLabel !== '') {
        const lbl = canvas.extracellularLabel || 'Extracellular';
        rects.push({ minX: 22, minY: memY - 24, maxX: 26 + estimateTextWidth(lbl, 14), maxY: memY - 6, tag: 'comp:extra' });
      }
      if (canvas.cytoplasmLabel !== '') {
        const lbl = canvas.cytoplasmLabel || 'Cytoplasm';
        rects.push({ minX: 22, minY: memY + memH + 8, maxX: 26 + estimateTextWidth(lbl, 14), maxY: memY + memH + 26, tag: 'comp:cyto' });
      }
      for (const tx of pathway.transporters || []) {
        const hg = getTransporterGap(tx);
        rects.push({ minX: tx.x - hg - 2, minY: midY - 56, maxX: tx.x + hg + 2, maxY: midY + 48, tag: `tx:${tx.id}` });
      }
    }
    for (const n of pathway.nodes || []) {
      const cb = getNodeCardBounds(n, chemMap);
      const widePad = (cb.maxX - cb.minX) > 160 ? 15 : 8;
      // Pad horizontally to cover overhanging RDKit terminal atom <text> (e.g. Acetyl-CoA)
      rects.push({ minX: cb.minX - widePad, minY: cb.minY - 4, maxX: cb.maxX + widePad, maxY: cb.maxY + 4, tag: `node:${n.id}` });
    }
    // Sample every 5 px (no cap!) with ±7.5 px clearance so labels & cofactors stay well off arrow shafts
    for (const [edgeId, geom] of Object.entries(geomMap)) {
      const len = polylineLength(geom.samples);
      const count = Math.max(5, Math.ceil(len / 5));
      for (let i = 0; i <= count; i++) {
        const s = samplePolylineAt(geom.samples, i / count);
        rects.push({ minX: s.x - 7, minY: s.y - 7.5, maxX: s.x + 7, maxY: s.y + 7.5, tag: `edge:${edgeId}` });
      }
    }
    return rects;
  }

  function renderLabelsAndAnnotations(layer, pathway, nodeMap, chemMap, geomMap, options, placedRects) {
    clearEl(layer);
    const showCazy = Boolean(options && options.showCazyBadges);
    const canvas = pathway.canvas || { width: 1100, height: 760, membraneY: 165, membraneHeight: 46 };
    const memY = canvas.membraneY || 165;
    const cw = canvas.width || 1100, ch = canvas.height || 760;

    // 1. Region box titles
    for (const reg of pathway.regions || []) {
      if (!reg.label) continue;
      const t = el('text', {
        x: fmt(reg.x + 2), y: fmt(reg.y - 7), fill: reg.labelColor || '#000000',
        'font-family': FONT_STACK, 'font-size': '12.5', 'font-weight': '600',
        'data-id': reg.id, 'data-kind': 'region-label',
      }, layer);
      appendRichText(t, reg.label);
      const w = estimateTextWidth(reg.label, 12.5);
      placedRects.push({ minX: reg.x, minY: reg.y - 20, maxX: reg.x + w + 4, maxY: reg.y - 3, tag: `reg:${reg.id}` });
    }

    // 2. Transporter labels
    if (canvas.showMembrane) {
      for (const tx of pathway.transporters || []) {
        if (!tx.label && !tx.locus) continue;
        const side = tx.labelSide || 'left';
        const hg = getTransporterGap(tx);
        let lx = tx.x - hg - 6, anchor = 'end', ly = memY - 22;
        if (side === 'right') { lx = tx.x + hg + 6; anchor = 'start'; }
        else if (side === 'top') { lx = tx.x; anchor = 'middle'; ly = memY - 56; }
        const g = el('g', { 'data-id': tx.id, 'data-kind': 'transporter-label' }, layer);
        let maxW = 0;
        if (tx.label) {
          const t1 = el('text', { x: fmt(lx), y: fmt(ly), fill: '#000000', 'text-anchor': anchor, 'font-family': FONT_STACK, 'font-size': '12', 'font-weight': '600' }, g);
          t1.textContent = tx.label;
          maxW = Math.max(maxW, estimateTextWidth(tx.label, 12));
        }
        if (tx.locus) {
          const loc = tx.locus.startsWith('(') ? tx.locus : `(${tx.locus})`;
          const t2 = el('text', { x: fmt(lx), y: fmt(ly + 16), fill: '#000000', 'text-anchor': anchor, 'font-family': FONT_STACK, 'font-size': '10.8', 'font-style': 'italic' }, g);
          t2.textContent = loc;
          maxW = Math.max(maxW, estimateTextWidth(loc, 10.8));
        }
        const rMinX = anchor === 'end' ? lx - maxW : (anchor === 'middle' ? lx - maxW / 2 : lx);
        placedRects.push({ minX: rMinX - 2, minY: ly - 12, maxX: rMinX + maxW + 2, maxY: ly + (tx.locus ? 20 : 4), tag: `txlbl:${tx.id}` });
      }
    }

    // 3. Free annotations / headers
    for (const ann of pathway.annotations || []) {
      if (!ann.text) continue;
      const lines = String(ann.text).split('\n');
      const fs = ann.fontSize || 14, lh = fs * 1.16;
      const anchor = ann.align === 'center' ? 'middle' : (ann.align === 'right' ? 'end' : 'start');
      const t = el('text', {
        x: fmt(ann.x), y: fmt(ann.y), fill: ann.color || '#000000', 'text-anchor': anchor,
        'font-family': FONT_STACK, 'font-size': fmt(fs), 'font-weight': ann.fontWeight || '700',
        'data-id': ann.id, 'data-kind': 'annotation',
      }, layer);
      let maxW = 0;
      lines.forEach((ln, i) => {
        maxW = Math.max(maxW, estimateTextWidth(ln, fs));
        const sp = el('tspan', { x: fmt(ann.x), dy: i === 0 ? '0' : fmt(lh) }, t);
        appendRichText(sp, ln);
      });
      const minX = anchor === 'middle' ? ann.x - maxW / 2 : (anchor === 'end' ? ann.x - maxW : ann.x);
      placedRects.push({ minX: minX - 2, minY: ann.y - fs, maxX: minX + maxW + 2, maxY: ann.y + (lines.length - 1) * lh + 4, tag: `ann:${ann.id}` });
    }

    // 4. Metabolite green labels
    for (const node of pathway.nodes || []) {
      if (node.showLabel === false || !node.label) continue;
      const vbox = getNodeVisualBox(node, chemMap);
      const lmet = getNodeLabelMetrics(node);
      const pos = node.labelPos || (vbox.mode === 'label_only' ? 'center' : 'top');
      const off = node.labelOffset || { dx: 0, dy: 0 };
      const gap = 6.5;
      let x = node.x + (off.dx || 0), y = node.y + (off.dy || 0), anchor = 'middle';
      if (pos === 'top') y = node.y - vbox.h / 2 - gap - (lmet.lines.length - 1) * lmet.lineH + (off.dy || 0);
      else if (pos === 'bottom') y = node.y + vbox.h / 2 + gap + lmet.fontSize * 0.85 + (off.dy || 0);
      else if (pos === 'left') { x = node.x - vbox.w / 2 - gap - 2 + (off.dx || 0); y = node.y - ((lmet.lines.length - 1) * lmet.lineH) / 2 + lmet.fontSize * 0.35 + (off.dy || 0); anchor = 'end'; }
      else if (pos === 'right') { x = node.x + vbox.w / 2 + gap + 2 + (off.dx || 0); y = node.y - ((lmet.lines.length - 1) * lmet.lineH) / 2 + lmet.fontSize * 0.35 + (off.dy || 0); anchor = 'start'; }
      else y = node.y - ((lmet.lines.length - 1) * lmet.lineH) / 2 + lmet.fontSize * 0.35 + (off.dy || 0);

      const t = el('text', {
        x: fmt(x), y: fmt(y), fill: node.labelColor || PALETTE.metabolite, 'text-anchor': anchor,
        'font-family': FONT_STACK, 'font-size': fmt(lmet.fontSize), 'font-weight': '500',
        'data-id': node.id, 'data-kind': 'node-label',
      }, layer);
      lmet.lines.forEach((line, i) => {
        const sp = el('tspan', { x: fmt(x), dy: i === 0 ? '0' : fmt(lmet.lineH) }, t);
        appendRichText(sp, line);
      });
    }

    // 5. Enzyme labels with live occupancy-avoidance nudging (generous radius for crowded maps)
    const ENZ_NUDGES = [
      [0, 0], [0, -16], [0, 16], [0, -28], [0, 28],
      [18, 0], [-18, 0], [32, -16], [-32, -16], [32, 16], [-32, 16],
      [0, -42], [0, 42], [44, 0], [-44, 0],
      [38, -28], [-38, -28], [38, 28], [-38, 28],
      [0, -58], [0, 58], [60, -16], [-60, -16], [60, 16], [-60, 16],
      [24, -48], [-24, -48], [24, 48], [-24, 48],
      [78, 0], [-78, 0], [78, -32], [-78, -32], [78, 32], [-78, 32],
      [0, -76], [0, 76], [96, 0], [-96, 0], [96, -24], [-96, -24], [96, 24], [-96, 24],
    ];

    for (const edge of pathway.edges || []) {
      if (edge.hideLabel) continue;
      const enzymes = Array.isArray(edge.enzymes) ? edge.enzymes.filter((e) => e && (e.protein || e.locus)) : [];
      if (!enzymes.length) continue;
      const geom = geomMap[edge.id];
      if (!geom) continue;

      const layout = edge.labelLayout || 'auto';
      const off = edge.labelOffset || { dx: 0, dy: 0 };
      const hasUserOffset = Math.abs(off.dx || 0) > 0.5 || Math.abs(off.dy || 0) > 0.5;
      const lineH = 14.2, fontSize = 11.4;
      const mid = samplePolylineAt(geom.samples, 0.5);
      const isHoriz = Math.abs(mid.tx) >= Math.abs(mid.ty);
      const effLayout = layout === 'auto' ? (isHoriz ? 'above' : 'tandem_right') : layout;

      let baseX = mid.x + (off.dx || 0);
      let baseY = mid.y + (off.dy || 0);
      let anchor = 'start';
      if (effLayout === 'tandem_right' || effLayout === 'staggered_right') {
        baseX = mid.x + 12 + (off.dx || 0); baseY = mid.y + (off.dy || 0) - ((enzymes.length - 1) * lineH) / 2 + 4; anchor = 'start';
      } else if (effLayout === 'tandem_left') {
        baseX = mid.x - 12 + (off.dx || 0); baseY = mid.y + (off.dy || 0) - ((enzymes.length - 1) * lineH) / 2 + 4; anchor = 'end';
      } else if (effLayout === 'above' || effLayout === 'tandem_above') {
        baseX = mid.x + (off.dx || 0); baseY = mid.y - 11 - (enzymes.length - 1) * lineH + (off.dy || 0); anchor = 'middle';
      } else if (effLayout === 'below' || effLayout === 'tandem_below') {
        baseX = mid.x + (off.dx || 0); baseY = mid.y + 19 + (off.dy || 0); anchor = 'middle';
      } else if (effLayout === 'inline') {
        baseX = mid.x + (off.dx || 0); baseY = mid.y - 10 + (off.dy || 0); anchor = 'middle';
      } else {
        baseX = mid.x + 10 + (off.dx || 0); baseY = mid.y - ((enzymes.length - 1) * lineH) / 2 + 4 + (off.dy || 0); anchor = 'start';
      }

      // Compute tight label bbox (including optional CAZy badge width!) for collision-free placement
      const lineStrs = effLayout === 'inline'
        ? [enzymes.map((e) => { const p = formatEnzPair(e); return `${p.prot}${p.locStr ? ' ' + p.locStr : ''}`; }).join(' / ')]
        : enzymes.map((e) => { const p = formatEnzPair(e); return `${p.prot}${p.locStr ? ' ' + p.locStr : ''}`.trim(); });
      const extraBadgeW = showCazy
        ? Math.max(0, ...enzymes.map((e) => e.cazy ? (formatCazyBadgeText(e.cazy).length * 5.0 + 18) : 0))
        : 0;
      const blockW = Math.max(...lineStrs.map((s) => estimateTextWidth(s, fontSize))) + extraBadgeW;
      const makeRect = (bx, by) => {
        const minX = anchor === 'end' ? bx - blockW : (anchor === 'middle' ? bx - (blockW - extraBadgeW) / 2 : bx);
        return { minX: minX - 4, maxX: minX + blockW + 4, minY: by - fontSize - 2, maxY: by + (lineStrs.length - 1) * lineH + 7, tag: `enz:${edge.id}` };
      };

      // Pre-clamp preferred position BEFORE scoring so right/left-edge clamps never push labels back onto shafts!
      const cl0 = clampRectToCanvas(makeRect(baseX, baseY), cw, ch, 8);
      let chosenX = baseX + cl0.dx, chosenY = baseY + cl0.dy;
      let chosenRect = makeRect(chosenX, chosenY);
      let bestScore = totalOverlap(chosenRect, placedRects, 2);
      const isExpandedEdge = Boolean(edge._expandedFrom);

      if (bestScore > 0) {
        // For expanded micro-steps, stay tightly tethered (<= 28 px) before trying farther nudges
        const nudges = isExpandedEdge
          ? ENZ_NUDGES.filter(([nx, ny]) => Math.hypot(nx, ny) <= 28)
          : ENZ_NUDGES;
        const tList = isExpandedEdge ? [0.50, 0.40, 0.60] : [0.50, 0.35, 0.65, 0.22, 0.78];
        for (let ti = 0; ti < tList.length && bestScore > 0; ti++) {
          const anchorPt = ti === 0 ? mid : samplePolylineAt(geom.samples, tList[ti]);
          const ancX = (ti === 0 ? baseX : anchorPt.x + (effLayout === 'tandem_right' || effLayout === 'staggered_right' ? 12 : effLayout === 'tandem_left' ? -12 : 0));
          const ancY = (ti === 0 ? baseY : anchorPt.y + (effLayout === 'above' || effLayout === 'tandem_above' ? -11 - (enzymes.length - 1) * lineH : effLayout === 'below' || effLayout === 'tandem_below' ? 19 : 4));
          for (const [nx, ny] of nudges) {
            const tr = makeRect(ancX + nx, ancY + ny);
            const cl = clampRectToCanvas(tr, cw, ch, 8);
            if (Math.abs(cl.dx) > 0 || Math.abs(cl.dy) > 0) continue;
            const sc = totalOverlap(tr, placedRects, 2);
            if (sc < bestScore) {
              bestScore = sc;
              chosenX = ancX + nx;
              chosenY = ancY + ny;
              chosenRect = tr;
              if (sc === 0) break;
            }
          }
        }
        if (isExpandedEdge && bestScore > 0) {
          for (const [nx, ny] of ENZ_NUDGES) {
            if (Math.hypot(nx, ny) <= 28) continue;
            const tr = makeRect(baseX + nx, baseY + ny);
            const cl = clampRectToCanvas(tr, cw, ch, 8);
            if (Math.abs(cl.dx) > 0 || Math.abs(cl.dy) > 0) continue;
            const sc = totalOverlap(tr, placedRects, 2);
            if (sc < bestScore) {
              bestScore = sc;
              chosenX = baseX + nx;
              chosenY = baseY + ny;
              chosenRect = tr;
              if (sc === 0) break;
            }
          }
        }
      }

      placedRects.push(chosenRect);

      const g = el('g', { 'data-id': edge.id, 'data-kind': 'edge-label' }, layer);
      if (effLayout === 'inline') {
        const t = el('text', { x: fmt(chosenX), y: fmt(chosenY), fill: '#000000', 'text-anchor': anchor, 'font-family': FONT_STACK, 'font-size': fmt(fontSize) }, g);
        enzymes.forEach((enz, idx) => {
          if (idx > 0) { const sep = el('tspan', null, t); sep.textContent = ' / '; }
          const { prot, locStr } = formatEnzPair(enz);
          if (prot) appendRichText(t, prot + (locStr ? ' ' : ''), { 'font-weight': '400' });
          if (locStr) { const sp = el('tspan', { 'font-style': 'italic' }, t); sp.textContent = locStr; }
        });
        if (showCazy) {
          const fc = enzymes.find((e) => e.cazy);
          if (fc) renderCazyBadge(g, chosenX + estimateTextWidth(t.textContent, fontSize) / 2 + 6, chosenY - 4, fc.cazy, 'start');
        }
      } else {
        enzymes.forEach((enz, idx) => {
          const ex = effLayout === 'staggered_right' ? chosenX + idx * 8 : chosenX;
          const ey = chosenY + idx * lineH;
          const t = el('text', { x: fmt(ex), y: fmt(ey), fill: '#000000', 'text-anchor': anchor, 'font-family': FONT_STACK, 'font-size': fmt(fontSize) }, g);
          const { prot, locStr } = formatEnzPair(enz);
          if (prot) appendRichText(t, prot + (locStr ? ' ' : ''), { 'font-weight': '400' });
          if (locStr) { const sp = el('tspan', { 'font-style': 'italic' }, t); sp.textContent = locStr; }

          if (showCazy && enz.cazy) {
            const fullText = `${prot} ${locStr}`.trim();
            const tw = estimateTextWidth(fullText, fontSize);
            // Place badge cleanly inline to the right of each line so multi-line stacks never collide
            const bx = anchor === 'end' ? (ex - tw - 6) : (anchor === 'middle' ? ex + tw / 2 + 6 : ex + tw + 6);
            renderCazyBadge(g, bx, ey - 3.5, enz.cazy, anchor === 'end' ? 'end' : 'start');
          }
        });
      }
    }
  }

  /* ================= Artistic Curved Cofactor Side-Arcs with Occupancy Solver ================= */
  function resolveCofactorMode(cf, edge, options) {
    if (cf && cf.displayOverride) return cf.displayOverride;
    if (edge && edge.cofactorOverride) return edge.cofactorOverride;
    const gm = (options && options.cofactorMode) || 'minimal';
    if (gm === 'minimal') return 'hidden';
    if (gm === 'structures') return options && options.fullCofactorStructures ? 'full_structures' : 'structures';
    return 'curved';
  }

  function formatCofactorList(items) {
    if (!Array.isArray(items) || !items.length) return '';
    return items.map((x) => x.label || x.cpd || '').filter(Boolean).join(' + ');
  }

  function computeNormalForSide(tx, ty, side) {
    const n1x = -ty, n1y = tx, n2x = ty, n2y = -tx;
    const s = String(side || 'left').toLowerCase();
    if (s === 'left') return n2x < n1x ? { nx: n2x, ny: n2y } : { nx: n1x, ny: n1y };
    if (s === 'right') return n2x > n1x ? { nx: n2x, ny: n2y } : { nx: n1x, ny: n1y };
    if (s === 'top' || s === 'above') return n2y < n1y ? { nx: n2x, ny: n2y } : { nx: n1x, ny: n1y };
    if (s === 'bottom' || s === 'below') return n2y > n1y ? { nx: n2x, ny: n2y } : { nx: n1x, ny: n1y };
    return { nx: n1x, ny: n1y };
  }

  function flipSideName(side) {
    const map = { left: 'right', right: 'left', top: 'bottom', bottom: 'top', above: 'below', below: 'above' };
    return map[String(side || 'left').toLowerCase()] || 'right';
  }

  function measureCofactorEndpoint(pt, nx, ny, outTx, outTy, items, chemMap, mode, isIn, isDense) {
    if (!Array.isArray(items) || !items.length) return null;
    if (mode === 'curved') {
      const text = formatCofactorList(items);
      if (!text) return null;
      const fs = isDense ? 8.0 : 9.0;
      const isHorizArrow = Math.abs(outTx) > Math.abs(outTy);
      const dx = isHorizArrow ? outTx * (isDense ? 5 : 6.5) + nx * 2 : nx * (isDense ? 4.5 : 5.5) + outTx * 2.5;
      const dy = isHorizArrow ? ny * (isDense ? 3.5 : 5) + 2.8 : ny * (isDense ? 4.5 : 5.5) + outTy * 2.5 + 2.8;
      const lx = pt.x + dx, ly = pt.y + dy;
      let anchor = 'middle';
      if (isHorizArrow) anchor = outTx < -0.25 ? 'end' : (outTx > 0.25 ? 'start' : 'middle');
      else if (nx > 0.35) anchor = 'start';
      else if (nx < -0.35) anchor = 'end';
      const tw = estimateTextWidth(text, fs);
      const minX = anchor === 'end' ? lx - tw : (anchor === 'middle' ? lx - tw / 2 : lx);
      return { kind: 'label', lx, ly, anchor, fs, text, isIn, rect: { minX: minX - 3, maxX: minX + tw + 3, minY: ly - fs - 3, maxY: ly + 5 } };
    }

    const useFull = mode === 'full_structures';
    const primary = items[0];
    const entry = lookupChem(primary.cpd, chemMap);
    const hasCompact = entry && !useFull && entry.compact_svg_g;
    const hasFull = entry && entry.svg_g;
    if (!hasCompact && !hasFull) {
      return measureCofactorEndpoint(pt, nx, ny, outTx, outTy, items, chemMap, 'curved', isIn, isDense);
    }
    const svgStr = hasCompact ? entry.compact_svg_g : entry.svg_g;
    const rawW = hasCompact ? (entry.compact_width || 62) : (entry.width || 90);
    const rawH = hasCompact ? (entry.compact_height || 26) : (entry.height || 60);
    const vb = hasCompact ? [0, 0, rawW, rawH] : (Array.isArray(entry.viewBox) ? entry.viewBox : [0, 0, rawW, rawH]);
    const maxDim = isDense ? (useFull ? 32 : 26) : (useFull ? 50 : 40);
    const autoScale = Math.min(useFull ? 0.48 : (isDense ? 0.56 : 0.68), maxDim / Math.max(rawW, rawH, 1));
    const sw = rawW * autoScale, sh = rawH * autoScale;
    const cx = pt.x + nx * (sw * 0.64 + 10) + outTx * (isDense ? 4 : 6);
    const cy = pt.y + ny * (sh * 0.64 + 9) + outTy * (isDense ? 3 : 5);
    const labelStr = formatCofactorList(items);
    const lFs = isDense ? 7.2 : 7.8;
    const lW = estimateTextWidth(labelStr, lFs);
    // On vertical arcs, put the upper endpoint's companion label ABOVE its 2D structure so it never hits the sibling below!
    const labelAbove = Math.abs(outTy) > 0.3 && outTy < -0.3;
    return {
      kind: 'struct', cx, cy, sw, sh, vb, autoScale, svgStr, cpd: primary.cpd || '',
      labelStr, lFs, labelAbove,
      rect: {
        minX: Math.min(cx - sw / 2, cx - lW / 2) - 2,
        maxX: Math.max(cx + sw / 2, cx + lW / 2) + 2,
        minY: cy - sh / 2 - (labelStr && labelAbove ? 12 : 2),
        maxY: cy + sh / 2 + (labelStr && !labelAbove ? 11 : 2),
      },
    };
  }

  function renderCofactors(arcLayer, structLayer, pathway, geomMap, chemMap, options, placedRects) {
    clearEl(arcLayer);
    clearEl(structLayer);
    const cw = (pathway.canvas && pathway.canvas.width) || 1100;
    const ch = (pathway.canvas && pathway.canvas.height) || 760;
    const handles = [];

    for (const edge of pathway.edges || []) {
      const geom = geomMap[edge.id];
      if (!geom || !Array.isArray(edge.cofactors) || !edge.cofactors.length) continue;
      const strokeColor = resolveCofactorStroke(edge);
      const count = edge.cofactors.length;
      const isDense = count >= 3;

      edge.cofactors.forEach((cf, idx) => {
        const mode = resolveCofactorMode(cf, edge, options);
        if (mode === 'hidden') return;

        const baseT = Number.isFinite(cf.t) ? cf.t : (count === 1 ? 0.5 : 0.18 + (idx * 0.64) / Math.max(1, count - 1));
        const baseSide = cf.side || 'left';
        const altSide = flipSideName(baseSide);
        const depthBase = Number.isFinite(cf.arcDepth) ? cf.arcDepth : 32;
        const offX = cf.offset && Number.isFinite(cf.offset.dx) ? cf.offset.dx : 0;
        const offY = cf.offset && Number.isFinite(cf.offset.dy) ? cf.offset.dy : 0;
        const hasUserOffset = Math.abs(offX) > 0.5 || Math.abs(offY) > 0.5;
        const isStructMode = mode === 'structures' || mode === 'full_structures';

        const evalCandidate = (side, t, depthMult, useOff = true) => {
          const sample = samplePolylineAt(geom.samples, Math.max(0.10, Math.min(0.90, t)));
          const totalLen = sample.length || 80;
          const tx = sample.tx, ty = sample.ty;
          const { nx, ny } = computeNormalForSide(tx, ty, side);
          const ox = useOff ? offX : 0;
          const oy = useOff ? offY : 0;
          const kx = sample.x + nx * 4.2 + ox;
          const ky = sample.y + ny * 4.2 + oy;
          const baseSpan = Number.isFinite(cf.arcSpan) ? cf.arcSpan * totalLen : 36;
          const span = (isStructMode && isDense)
            ? Math.max(24, Math.min(34, baseSpan * 0.48))
            : Math.max(isDense ? 13 : 20, Math.min(isDense ? 21 : (isStructMode ? 44 : 38), baseSpan * (isDense ? 0.36 : 0.52)));
          const depth = Math.max(18, Math.min(78, depthBase * (isStructMode ? 0.98 : (isDense ? 0.78 : 0.88)) * depthMult));
          const p0 = { x: kx - tx * span + nx * depth, y: ky - ty * span + ny * depth };
          const p1 = { x: kx - tx * (span * 0.86) + nx * (depth * 0.22), y: ky - ty * (span * 0.86) + ny * (depth * 0.22) };
          const p2 = { x: kx - tx * (span * 0.44), y: ky - ty * (span * 0.44) };
          const q1 = { x: kx + tx * (span * 0.44), y: ky + ty * (span * 0.44) };
          const q2 = { x: kx + tx * (span * 0.86) + nx * (depth * 0.22), y: ky + ty * (span * 0.86) + ny * (depth * 0.22) };
          const q3 = { x: kx + tx * span + nx * depth, y: ky + ty * span + ny * depth };
          const epIn = measureCofactorEndpoint(p0, nx, ny, -tx, -ty, cf.in || [], chemMap, mode, true, isDense);
          const epOut = measureCofactorEndpoint(q3, nx, ny, tx, ty, cf.out || [], chemMap, mode, false, isDense);
          let penalty = 0;
          // Sample full Bezier arc densely (13 pts) against canvas bounds, nodes, transporters, and sibling cofactors
          const arcPts = [
            p0,
            evalCubicBezier(p0, p1, p2, { x: kx, y: ky }, 0.25),
            evalCubicBezier(p0, p1, p2, { x: kx, y: ky }, 0.5),
            evalCubicBezier(p0, p1, p2, { x: kx, y: ky }, 0.75),
            { x: kx, y: ky },
            evalCubicBezier({ x: kx, y: ky }, q1, q2, q3, 0.25),
            evalCubicBezier({ x: kx, y: ky }, q1, q2, q3, 0.5),
            evalCubicBezier({ x: kx, y: ky }, q1, q2, q3, 0.75),
            q3,
          ];
          for (let k = 0; k < arcPts.length; k++) {
            const pt = arcPts[k];
            if (pt.x < 10 || pt.x > cw - 10 || pt.y < 10 || pt.y > ch - 10) penalty += 60000;
          }
          if (epIn && epOut) {
            const padSelf = isStructMode ? 5 : 3;
            const rA = { minX: epIn.rect.minX - padSelf, maxX: epIn.rect.maxX + padSelf, minY: epIn.rect.minY - padSelf, maxY: epIn.rect.maxY + padSelf };
            const rB = { minX: epOut.rect.minX - padSelf, maxX: epOut.rect.maxX + padSelf, minY: epOut.rect.minY - padSelf, maxY: epOut.rect.maxY + padSelf };
            const selfOv = overlapArea(rA, rB);
            if (selfOv > 0) penalty += selfOv + 1000;
          }
          for (let i = 0; i < placedRects.length; i++) {
            const p = placedRects[i];
            if (p.tag && (p.tag.startsWith('node:') || p.tag.startsWith('tx:') || p.tag.startsWith('cf:'))) {
              const padArc = p.tag.startsWith('cf:') ? 9 : 5;
              for (let k = 0; k < arcPts.length; k++) {
                const pt = arcPts[k];
                if (pt.x > p.minX - padArc && pt.x < p.maxX + padArc && pt.y > p.minY - padArc && pt.y < p.maxY + padArc) {
                  penalty += 1500;
                  break;
                }
              }
            }
          }
          const checkEp = (ep) => {
            if (!ep) return;
            const pad = isStructMode ? 9 : 6;
            const r = { minX: ep.rect.minX - pad, maxX: ep.rect.maxX + pad, minY: ep.rect.minY - pad, maxY: ep.rect.maxY + pad };
            if (r.minX < 8 || r.maxX > cw - 8 || r.minY < 8 || r.maxY > ch - 8) penalty += 60000;
            for (let i = 0; i < placedRects.length; i++) {
              const p = placedRects[i];
              const area = overlapArea(r, p);
              if (area > 0) {
                const isTextOrStruct = p.tag && (p.tag.startsWith('enz:') || p.tag.startsWith('reg:') || p.tag.startsWith('node:') || p.tag.startsWith('cf:') || p.tag.startsWith('ann:') || p.tag.startsWith('tx:'));
                penalty += isTextOrStruct ? (5000 + area * 10) : (1200 + area * 2);
              }
            }
          };
          checkEp(epIn);
          checkEp(epOut);
          return { p0, p1, p2, p3: { x: kx, y: ky }, q1, q2, q3, nx, ny, kx, ky, depth, epIn, epOut, penalty };
        };

        let best = evalCandidate(baseSide, baseT, (isStructMode && count >= 2) ? (idx % 2 === 0 ? 0.88 : 1.28) : 1.0, true);
        if (best.penalty > 0) {
          const candidates = [
            [baseSide, baseT, 0.90, false], [baseSide, baseT, 1.32, false], [baseSide, baseT, 1.72, false], [baseSide, baseT, 2.15, false],
            [altSide, baseT, 0.85, false], [altSide, baseT, 1.05, false], [altSide, baseT, 1.40, false], [altSide, baseT, 1.82, false], [altSide, baseT, 2.25, false],
            [baseSide, baseT - 0.14, 1.05, false], [baseSide, baseT + 0.14, 1.05, false],
            [altSide, baseT - 0.14, 1.05, false], [altSide, baseT + 0.14, 1.05, false],
            [baseSide, baseT - 0.24, 1.40, false], [baseSide, baseT + 0.24, 1.40, false],
            [altSide, baseT - 0.24, 1.40, false], [altSide, baseT + 0.24, 1.40, false],
            [baseSide, 0.25, 1.0, false], [baseSide, 0.50, 1.0, false], [baseSide, 0.75, 1.0, false],
            [altSide, 0.20, 0.95, false], [altSide, 0.35, 1.0, false], [altSide, 0.50, 1.0, false], [altSide, 0.65, 1.0, false], [altSide, 0.80, 0.95, false],
            [altSide, 0.30, 1.55, false], [altSide, 0.50, 1.55, false], [altSide, 0.70, 1.55, false],
            [baseSide, 0.20, 1.85, false], [baseSide, 0.80, 1.85, false],
            ['right', 0.50, 1.0, false], ['right', 0.30, 1.0, false], ['right', 0.70, 1.0, false],
            ['left', 0.50, 1.0, false], ['left', 0.30, 1.0, false], ['left', 0.70, 1.0, false],
            ['top', 0.50, 1.0, false], ['bottom', 0.50, 1.0, false],
          ];
          for (const [s, t, dm, uo] of candidates) {
            const c = evalCandidate(s, t, dm, uo);
            if (c.penalty < best.penalty) {
              best = c;
              if (best.penalty === 0) break;
            }
          }
        }

        const arcD = [
          `M ${fmt(best.p0.x)} ${fmt(best.p0.y)}`,
          `C ${fmt(best.p1.x)} ${fmt(best.p1.y)}, ${fmt(best.p2.x)} ${fmt(best.p2.y)}, ${fmt(best.p3.x)} ${fmt(best.p3.y)}`,
          `C ${fmt(best.q1.x)} ${fmt(best.q1.y)}, ${fmt(best.q2.x)} ${fmt(best.q2.y)}, ${fmt(best.q3.x)} ${fmt(best.q3.y)}`,
        ].join(' ');

        const gArc = el('g', { 'data-edge-id': edge.id, 'data-cofactor-id': cf.id || `cf_${idx}`, class: 'cofactor-arc-group' }, arcLayer);
        el('path', { d: arcD, fill: 'none', stroke: strokeColor, 'stroke-width': isDense ? '0.9' : '1.0', 'stroke-linecap': 'round', opacity: '0.88' }, gArc);
        const atx = best.q3.x - best.q2.x, aty = best.q3.y - best.q2.y, alen = Math.hypot(atx, aty) || 1;
        el('path', { d: stealthArrowPolygon(best.q3.x, best.q3.y, atx / alen, aty / alen, isDense ? 5.2 : 6.0, isDense ? 2.4 : 2.8), fill: strokeColor, opacity: '0.92' }, gArc);
        el('circle', { cx: fmt(best.kx), cy: fmt(best.ky), r: '1.25', fill: strokeColor, opacity: '0.7' }, gArc);

        const selfArcPts = [
          best.p0,
          evalCubicBezier(best.p0, best.p1, best.p2, best.p3, 0.08),
          evalCubicBezier(best.p0, best.p1, best.p2, best.p3, 0.25),
          evalCubicBezier(best.p0, best.p1, best.p2, best.p3, 0.5),
          evalCubicBezier(best.p0, best.p1, best.p2, best.p3, 0.75),
          best.p3,
          evalCubicBezier(best.p3, best.q1, best.q2, best.q3, 0.25),
          evalCubicBezier(best.p3, best.q1, best.q2, best.q3, 0.5),
          evalCubicBezier(best.p3, best.q1, best.q2, best.q3, 0.75),
          evalCubicBezier(best.p3, best.q1, best.q2, best.q3, 0.92),
          best.q3,
        ];
        const paintEp = (ep) => {
          if (!ep) return;
          // Final micro-nudge against placed rects AND own curved arc shaft
          const epOverlap = (r) => {
            if (r.minX < 6 || r.maxX > cw - 6 || r.minY < 6 || r.maxY > ch - 6) return 1e9;
            let sc = 0;
            for (let i = 0; i < placedRects.length; i++) {
              const p = placedRects[i];
              const a = overlapArea(r, p);
              if (a > 0) sc += a + (p.tag && p.tag.startsWith('edge:') ? 5000 : 1200);
            }
            if (ep.kind === 'struct') {
              for (let k = 0; k < selfArcPts.length; k++) {
                const pt = selfArcPts[k];
                if (pt.x > r.minX - 9 && pt.x < r.maxX + 9 && pt.y > r.minY - 9 && pt.y < r.maxY + 9) sc += 4000;
              }
            }
            return sc;
          };
          let baseSc = epOverlap(ep.rect);
          const shifts = [];
          for (const rad of [10, 20, 32, 44, 58, 74, 92, 114]) {
            shifts.push([0, -rad], [0, rad], [rad, 0], [-rad, 0]);
            const d = Math.round(rad * 0.72);
            shifts.push([d, -d], [-d, -d], [d, d], [-d, d]);
          }
          if (baseSc > 0) {
            let bdx = 0, bdy = 0;
            for (const [dx, dy] of shifts) {
              const tr = { minX: ep.rect.minX + dx, maxX: ep.rect.maxX + dx, minY: ep.rect.minY + dy, maxY: ep.rect.maxY + dy };
              const sc = epOverlap(tr);
              if (sc < baseSc) { baseSc = sc; bdx = dx; bdy = dy; if (sc === 0) break; }
            }
            if (bdx || bdy) {
              ep.rect = { minX: ep.rect.minX + bdx, maxX: ep.rect.maxX + bdx, minY: ep.rect.minY + bdy, maxY: ep.rect.maxY + bdy };
              if (ep.kind === 'label') { ep.lx += bdx; ep.ly += bdy; }
              else { ep.cx += bdx; ep.cy += bdy; }
            }
          }
          if (ep.kind === 'label') {
            const t = el('text', {
              x: fmt(ep.lx), y: fmt(ep.ly), fill: strokeColor, 'text-anchor': ep.anchor,
              'font-family': FONT_STACK, 'font-size': fmt(ep.fs), 'font-weight': ep.isIn ? '600' : '500',
            }, structLayer);
            t.textContent = ep.text;
          } else {
            mountChemFragment(structLayer, ep.svgStr, ep.cx, ep.cy, ep.vb, ep.autoScale, { 'data-cofactor-cpd': ep.cpd });
            if (ep.labelStr) {
              const ly = ep.labelAbove ? (ep.cy - ep.sh / 2 - 4) : (ep.cy + ep.sh / 2 + 8.5);
              const t = el('text', {
                x: fmt(ep.cx), y: fmt(ly), fill: strokeColor, 'text-anchor': 'middle',
                'font-family': FONT_STACK, 'font-size': fmt(ep.lFs), 'font-weight': '600',
              }, structLayer);
              t.textContent = ep.labelStr;
            }
          }
          placedRects.push(Object.assign({}, ep.rect, { tag: `cf:${edge.id}:${idx}` }));
        };
        paintEp(best.epIn);
        paintEp(best.epOut);

        handles.push({ edgeId: edge.id, cofactorId: cf.id || `cf_${idx}`, x: best.kx + best.nx * (best.depth * 0.45), y: best.ky + best.ny * (best.depth * 0.45) });
      });
    }
    return handles;
  }

  function renderSnfgSymbol(parent, cx, cy, r, spec) {
    const g = el('g', { class: 'snfg-symbol' }, parent);
    const stroke = spec.stroke || '#000000', sw = '1.2';
    if (spec.shape === 'square') {
      el('rect', { x: fmt(cx - r), y: fmt(cy - r), width: fmt(r * 2), height: fmt(r * 2), fill: spec.fill, stroke, 'stroke-width': sw }, g);
    } else if (spec.shape === 'triangle') {
      el('polygon', { points: `${fmt(cx)},${fmt(cy - r * 1.15)} ${fmt(cx + r * 1.18)},${fmt(cy + r * 0.92)} ${fmt(cx - r * 1.18)},${fmt(cy + r * 0.92)}`, fill: spec.fill, stroke, 'stroke-width': sw }, g);
    } else if (spec.shape === 'diamond') {
      el('polygon', { points: `${fmt(cx)},${fmt(cy - r * 1.15)} ${fmt(cx + r * 1.15)},${fmt(cy)} ${fmt(cx)},${fmt(cy + r * 1.15)} ${fmt(cx - r * 1.15)},${fmt(cy)}`, fill: spec.fill, stroke, 'stroke-width': sw }, g);
    } else if (spec.shape === 'divided_diamond') {
      el('polygon', { points: `${fmt(cx)},${fmt(cy - r * 1.15)} ${fmt(cx + r * 1.15)},${fmt(cy)} ${fmt(cx)},${fmt(cy + r * 1.15)} ${fmt(cx - r * 1.15)},${fmt(cy)}`, fill: '#FFFFFF', stroke, 'stroke-width': sw }, g);
      el('polygon', { points: `${fmt(cx)},${fmt(cy - r * 1.15)} ${fmt(cx + r * 1.15)},${fmt(cy)} ${fmt(cx - r * 1.15)},${fmt(cy)}`, fill: spec.fill, stroke, 'stroke-width': sw }, g);
    } else if (spec.shape === 'flat_hex') {
      const w = r * 1.25, h = r * 0.85;
      el('polygon', { points: `${fmt(cx - w * 0.55)},${fmt(cy - h)} ${fmt(cx + w * 0.55)},${fmt(cy - h)} ${fmt(cx + w)},${fmt(cy)} ${fmt(cx + w * 0.55)},${fmt(cy + h)} ${fmt(cx - w * 0.55)},${fmt(cy + h)} ${fmt(cx - w)},${fmt(cy)}`, fill: spec.fill, stroke, 'stroke-width': sw }, g);
    } else if (spec.shape === 'star') {
      const pts = [];
      for (let i = 0; i < 10; i++) {
        const ang = -Math.PI / 2 + (i * Math.PI) / 5, rad = i % 2 === 0 ? r * 1.18 : r * 0.52;
        pts.push(`${fmt(cx + Math.cos(ang) * rad)},${fmt(cy + Math.sin(ang) * rad)}`);
      }
      el('polygon', { points: pts.join(' '), fill: spec.fill, stroke, 'stroke-width': sw }, g);
    } else {
      el('circle', { cx: fmt(cx), cy: fmt(cy), r: fmt(r), fill: spec.fill, stroke, 'stroke-width': sw }, g);
    }
  }

  function renderChemStructures(layer, pathway, chemMap) {
    clearEl(layer);
    for (const node of pathway.nodes || []) {
      const vbox = getNodeVisualBox(node, chemMap);
      if (vbox.mode === 'label_only') continue;
      const g = el('g', { 'data-id': node.id, 'data-kind': 'node-struct' }, layer);
      const scale = Number.isFinite(vbox.scale) ? vbox.scale : (Number.isFinite(node.scale) ? node.scale : 1.0);
      if (vbox.mode === 'snfg') { renderSnfgSymbol(g, node.x, node.y, 13.5 * scale, getSnfgSpec(node)); continue; }
      if (vbox.mode === 'chem' && vbox.entry && vbox.entry.svg_g) {
        mountChemFragment(g, vbox.entry.svg_g, node.x, node.y, vbox.viewBox, scale, { 'data-node-cpd': node.cpd || '' });
        continue;
      }
      el('rect', { x: fmt(node.x - vbox.w / 2), y: fmt(node.y - vbox.h / 2), width: fmt(vbox.w), height: fmt(vbox.h), rx: '4', fill: '#F8FAFC', stroke: '#94A3B8', 'stroke-width': '0.9', 'stroke-dasharray': '3 2' }, g);
      const t = el('text', { x: fmt(node.x), y: fmt(node.y + 3.5), fill: '#64748B', 'text-anchor': 'middle', 'font-family': FONT_STACK, 'font-size': '8.5' }, g);
      t.textContent = node.cpd || 'cpd';
    }
  }

  function renderOverlays(layer, pathway, chemMap, geomMap, cofactorHandles, options) {
    clearEl(layer);
    if (options && options.isExport) return;
    if (options && options.snapToGrid) {
      const w = pathway.canvas.width, h = pathway.canvas.height;
      const gridG = el('g', { opacity: '0.32', 'pointer-events': 'none' }, layer);
      for (let gx = 20; gx < w; gx += 20) el('line', { x1: gx, y1: 0, x2: gx, y2: h, stroke: '#94A3B8', 'stroke-width': '0.4' }, gridG);
      for (let gy = 20; gy < h; gy += 20) el('line', { x1: 0, y1: gy, x2: w, y2: gy, stroke: '#94A3B8', 'stroke-width': '0.4' }, gridG);
    }
    const sel = options && options.selection;
    for (const reg of pathway.regions || []) {
      const isSel = sel && sel.kind === 'region' && sel.id === reg.id;
      el('rect', { x: fmt(reg.x), y: fmt(reg.y), width: fmt(reg.w), height: fmt(reg.h), fill: 'transparent', stroke: isSel ? PALETTE.selection : 'none', 'stroke-width': isSel ? '1.4' : '0', 'stroke-dasharray': isSel ? '4 2.5' : null, class: 'hit-region', 'data-hit-kind': 'region', 'data-hit-id': reg.id }, layer);
      if (isSel) el('rect', { x: fmt(reg.x + reg.w - 5), y: fmt(reg.y + reg.h - 5), width: 10, height: 10, rx: '2', fill: '#FFFFFF', stroke: PALETTE.selection, 'stroke-width': '1.6', class: 'hit-resize-se', 'data-hit-kind': 'region-resize', 'data-hit-id': reg.id }, layer);
    }
    if (pathway.canvas.showMembrane) {
      const midY = (pathway.canvas.membraneY || 165) + (pathway.canvas.membraneHeight || 46) / 2;
      for (const tx of pathway.transporters || []) {
        const hg = getTransporterGap(tx), isSel = sel && sel.kind === 'transporter' && sel.id === tx.id;
        el('rect', { x: fmt(tx.x - hg - 2), y: fmt(midY - 56), width: fmt(hg * 2 + 4), height: '108', rx: '6', fill: 'transparent', stroke: isSel ? PALETTE.selection : 'none', 'stroke-width': isSel ? '1.5' : '0', 'stroke-dasharray': isSel ? '4 2.5' : null, class: 'hit-transporter', 'data-hit-kind': 'transporter', 'data-hit-id': tx.id }, layer);
      }
    }
    for (const edge of pathway.edges || []) {
      const geom = geomMap[edge.id];
      if (!geom || !geom.d) continue;
      const isSel = sel && sel.kind === 'edge' && sel.id === edge.id;
      if (isSel) el('path', { d: geom.d, fill: 'none', stroke: PALETTE.selection, 'stroke-width': '6', opacity: '0.18', 'pointer-events': 'none' }, layer);
      el('path', { d: geom.d, fill: 'none', stroke: 'transparent', 'stroke-width': '14', class: 'hit-edge', 'data-hit-kind': 'edge', 'data-hit-id': edge.id }, layer);
      if (isSel && geom.midHandle) el('circle', { cx: fmt(geom.midHandle.x), cy: fmt(geom.midHandle.y), r: '5.5', fill: '#FFFFFF', stroke: PALETTE.selection, 'stroke-width': '1.6', class: 'hit-edge-handle', 'data-hit-kind': 'edge-handle', 'data-hit-id': edge.id }, layer);
      const enzymes = edge.hideLabel ? [] : (Array.isArray(edge.enzymes) ? edge.enzymes.filter((e) => e && (e.protein || e.locus)) : []);
      if (enzymes.length) {
        const mid = samplePolylineAt(geom.samples, 0.5), off = edge.labelOffset || { dx: 0, dy: 0 };
        el('circle', { cx: fmt(mid.x + (off.dx || 0) + (Math.abs(mid.tx) >= Math.abs(mid.ty) ? 0 : 28)), cy: fmt(mid.y + (off.dy || 0) + (Math.abs(mid.tx) >= Math.abs(mid.ty) ? -14 : 0)), r: '12', fill: 'transparent', class: 'hit-label-drag', 'data-hit-kind': 'edge-label', 'data-hit-id': edge.id }, layer);
      }
    }
    for (const h of cofactorHandles || []) {
      const isEdgeSel = sel && sel.kind === 'edge' && sel.id === h.edgeId;
      el('polygon', { points: `${fmt(h.x)},${fmt(h.y - 4.5)} ${fmt(h.x + 4.5)},${fmt(h.y)} ${fmt(h.x)},${fmt(h.y + 4.5)} ${fmt(h.x - 4.5)},${fmt(h.y)}`, fill: isEdgeSel ? '#FFFFFF' : 'transparent', stroke: isEdgeSel ? PALETTE.selection : 'transparent', 'stroke-width': '1.3', class: 'hit-cofactor-handle', 'data-hit-kind': 'cofactor', 'data-hit-id': h.edgeId, 'data-cofactor-id': h.cofactorId }, layer);
    }
    for (const node of pathway.nodes || []) {
      const b = getNodeOuterBounds(node, chemMap), isSel = sel && sel.kind === 'node' && sel.id === node.id;
      el('rect', { x: fmt(b.minX - 6), y: fmt(b.minY - 6), width: fmt(Math.max(30, b.w + 12)), height: fmt(Math.max(24, b.h + 12)), rx: '4', fill: 'transparent', stroke: isSel ? PALETTE.selection : 'none', 'stroke-width': isSel ? '1.5' : '0', 'stroke-dasharray': isSel ? '4 2.5' : null, class: 'hit-node', 'data-hit-kind': 'node', 'data-hit-id': node.id }, layer);
    }
    for (const ann of pathway.annotations || []) {
      const lines = String(ann.text || '').split('\n'), fs = ann.fontSize || 14;
      const maxW = Math.max(40, ...lines.map((l) => estimateTextWidth(l, fs) + 8));
      const h = lines.length * fs * 1.18 + 6;
      const rx = ann.align === 'center' ? ann.x - maxW / 2 : (ann.align === 'right' ? ann.x - maxW + 4 : ann.x - 4);
      const isSel = sel && sel.kind === 'annotation' && sel.id === ann.id;
      el('rect', { x: fmt(rx), y: fmt(ann.y - fs + 1), width: fmt(maxW), height: fmt(h), rx: '3', fill: 'transparent', stroke: isSel ? PALETTE.selection : 'none', 'stroke-width': isSel ? '1.3' : '0', 'stroke-dasharray': isSel ? '3 2' : null, class: 'hit-annotation', 'data-hit-kind': 'annotation', 'data-hit-id': ann.id }, layer);
    }
  }

  function renderPathway(svgEl, pathway, chemMap, options) {
    if (!svgEl || !pathway) return;
    const opts = options || {};
    const canvas = pathway.canvas || { width: 1100, height: 760, showMembrane: false };
    const w = canvas.width || 1100, h = canvas.height || 760;

    svgEl.setAttribute('xmlns', SVG_NS);
    svgEl.setAttribute('version', '1.1');
    svgEl.setAttribute('viewBox', `0 0 ${w} ${h}`);
    svgEl.setAttribute('width', String(w));
    svgEl.setAttribute('height', String(h));
    svgEl.setAttribute('font-family', FONT_STACK);

    const ensureLayer = (id, tag) => {
      let g = svgEl.querySelector(`#${id}`);
      if (!g) g = el(tag || 'g', { id }, svgEl);
      return g;
    };

    const defs = ensureLayer('svg-defs', 'defs');
    const lBg = ensureLayer('background_compartments');
    const lMem = ensureLayer('membrane_bilayer');
    const lReg = ensureLayer('regions');
    const lArrows = ensureLayer('reaction_arrows');
    const lTx = ensureLayer('transporters');
    const lCfArcs = ensureLayer('cofactor_arcs');
    const lChem = ensureLayer('chem_structures');
    const lCfChem = ensureLayer('cofactor_structures');
    const lLabels = ensureLayer('labels_and_annotations');
    const lOv = ensureLayer('editor_overlays');

    const nodeMap = {};
    for (const n of pathway.nodes || []) nodeMap[n.id] = n;
    currentMaxStructDim = pathway.category === 'kegg' ? 120 : null;

    renderDefs(defs);
    renderBackground(lBg, canvas);
    renderMembrane(lMem, canvas, pathway.transporters || []);
    renderRegions(lReg, pathway, chemMap || {});
    const geomMap = renderArrows(lArrows, pathway, nodeMap, chemMap || {});
    renderTransporters(lTx, canvas, pathway.transporters || []);

    const placedRects = seedOccupancyRects(pathway, chemMap || {}, geomMap);
    renderChemStructures(lChem, pathway, chemMap || {});
    // Render labels FIRST so placedRects includes every enzyme label before placing cofactors!
    renderLabelsAndAnnotations(lLabels, pathway, nodeMap, chemMap || {}, geomMap, opts, placedRects);
    const cfHandles = renderCofactors(lCfArcs, lCfChem, pathway, geomMap, chemMap || {}, opts, placedRects);
    renderOverlays(lOv, pathway, chemMap || {}, geomMap, cfHandles, opts);

    return { geomMap, nodeMap, cfHandles };
  }

  global.SpnRenderer = {
    renderPathway,
    getNodeOuterBounds,
    getAnchorPoint,
    PALETTE,
    FONT_STACK,
    appendRichText,
    formatCazyBadgeText,
  };
})(window);
