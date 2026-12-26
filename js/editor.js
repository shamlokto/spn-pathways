/**
 * editor.js — Interactive canvas manipulation, undo/redo history,
 * multi-step branch expansion/collapse, and right contextual inspector.
 */
(function (global) {
  'use strict';

  const MAX_HISTORY = 60;

  function clone(obj) {
    return JSON.parse(JSON.stringify(obj));
  }

  function escapeHtml(str) {
    return String(str ?? '')
      .replace(/&/g, '&amp;')
      .replace(/</g, '&lt;')
      .replace(/>/g, '&gt;')
      .replace(/"/g, '&quot;');
  }

  const BIO_SPECIES_LOCUS_RE = /(\b(?:Streptococcus|Bacillus|Escherichia)\s+(?:pneumoniae|oralis|pyogenes|agalactiae|subtilis|coli)\b|\b[SBE]\.\s+(?:pneumoniae|oralis|pyogenes|agalactiae|subtilis|coli)\b|\b[Ss][Pp][Dd]_\d{4}(?:-\d{4})?\b|\bSPV_\d{4}(?:-\d{4})?\b|\bspr\d{4}(?:-\d{4})?\b|\bno homolog\b)/g;
  const BIO_GENE_RE = /\b(ackA|cdsA|cps2[A-P]|fab[A-Z]|acpP|pls[XYC]|pgsA|pgpB|uptA|upp[SP]|cls|mur[A-Z]|gatD|pgdA|oatA|nan[AB]|strH|bgaA|spxB|ldh|pflB|pdh[A-D]|pta|lctO|nox|tpxD|sodA|atp[CABFHAGD]{1,8}|met[A-Z]|thr[A-Z]|ilv[A-Z]{1,2}|dap[A-Z]|lys[A-Z]{1,2}|asd|hom|gdhA|gln[APQ]{1,3}|ami[ACDEF]{1,6}|pts[HI]|man[LMN]|lac[EFG](?:-1)?|cel[BCD]|mtl[AFR]|mal[PQX]|scr[ABK]|tre[PR]|glp[DFK]|pbgA|lyt[A-C]|pbp[12][abxABX]|com[A-Z]|pknB|stkP|glf|ply|psp[AC]|gal[EKMTU]|nag[AB]|araT|pfkB|gua[AB]|pur[A-H]|pyr[A-H]|hpt|apt|tkt|tal|zwf|gnd|prs|eno|fba|gapA|pgk|gpmA|pyk|pck|ppc)\b/g;

  function formatBioHtml(str, linkify) {
    if (str === null || str === undefined) return '';
    const esc = escapeHtml(str);
    // Split out PMID/DOI tokens first so italics regex never alters URLs or identifiers
    const parts = linkify
      ? esc.split(/(PMID:\s*\d{5,9}|10\.\d{4,9}\/[^\s,;)\]]+)/gi)
      : [esc];
    return parts.map((seg, i) => {
      if (linkify && i % 2 === 1) {
        if (/^PMID:/i.test(seg)) {
          const num = seg.replace(/^PMID:\s*/i, '');
          return `<a href="https://pubmed.ncbi.nlm.nih.gov/${num}/" target="_blank" rel="noopener">PMID:${num}</a>`;
        }
        return `<a href="https://doi.org/${seg}" target="_blank" rel="noopener">doi:${seg}</a>`;
      }
      const withSpecies = seg.replace(BIO_SPECIES_LOCUS_RE, '<em>$1</em>');
      // Avoid double-wrapping inside existing <em>...</em>
      return withSpecies.split(/(<em>.*?<\/em>)/g).map((chunk) => {
        if (chunk.startsWith('<em>')) return chunk;
        return chunk.replace(BIO_GENE_RE, '<em>$1</em>');
      }).join('');
    }).join('');
  }

  function createEditor(deps) {
    // deps: { svgEl, viewportEl, sheetEl, inspectorEl, inspectorTitleEl, inspectorBodyEl,
    //         getState, render, onToast, onHistoryChange, onSelectionChange, depictSmiles }

    const undoStack = [];
    const redoStack = [];
    let dragState = null;
    let panState = null;
    let spaceDown = false;
    let activeSelection = null; // { kind: 'node'|'edge'|'transporter'|'region'|'annotation', id }

    let view = { x: 0, y: 0, scale: 1 };

    function getPathway() {
      return deps.getState().pathway;
    }

    function pushUndo(snapshotOverride) {
      const pw = snapshotOverride || getPathway();
      if (!pw) return;
      undoStack.push(clone(pw));
      if (undoStack.length > MAX_HISTORY) undoStack.shift();
      redoStack.length = 0;
      deps.onHistoryChange(undoStack.length > 0, redoStack.length > 0);
    }

    function clearHistory() {
      undoStack.length = 0;
      redoStack.length = 0;
      deps.onHistoryChange(false, false);
    }

    function undo() {
      if (!undoStack.length) return;
      const pw = getPathway();
      if (pw) redoStack.push(clone(pw));
      const prev = undoStack.pop();
      deps.getState().pathway = prev;
      clearSelectionIfMissing();
      deps.render();
      renderInspector();
      deps.onHistoryChange(undoStack.length > 0, redoStack.length > 0);
      deps.onToast('Undid last change');
    }

    function redo() {
      if (!redoStack.length) return;
      const pw = getPathway();
      if (pw) undoStack.push(clone(pw));
      const next = redoStack.pop();
      deps.getState().pathway = next;
      clearSelectionIfMissing();
      deps.render();
      renderInspector();
      deps.onHistoryChange(undoStack.length > 0, redoStack.length > 0);
      deps.onToast('Redid change');
    }

    function clearSelectionIfMissing() {
      if (!activeSelection) return;
      const pw = getPathway();
      if (!pw) { activeSelection = null; return; }
      const { kind, id } = activeSelection;
      const found = findEntity(pw, kind, id);
      if (!found) activeSelection = null;
    }

    function findEntity(pw, kind, id) {
      if (!pw) return null;
      if (kind === 'node') return (pw.nodes || []).find((x) => x.id === id) || null;
      if (kind === 'edge') return (pw.edges || []).find((x) => x.id === id) || null;
      if (kind === 'transporter') return (pw.transporters || []).find((x) => x.id === id) || null;
      if (kind === 'region') return (pw.regions || []).find((x) => x.id === id) || null;
      if (kind === 'annotation') return (pw.annotations || []).find((x) => x.id === id) || null;
      return null;
    }

    function getSelection() {
      return activeSelection;
    }

    function setSelection(sel) {
      activeSelection = sel;
      if (deps.onSelectionChange) deps.onSelectionChange(sel);
      renderInspector();
      deps.render();
    }

    function applyTransform() {
      deps.sheetEl.style.transform = `translate(${view.x}px, ${view.y}px) scale(${view.scale})`;
      const ro = document.getElementById('zoom-readout');
      if (ro) ro.textContent = `${Math.round(view.scale * 100)}%`;
    }

    function fitToViewport(pad) {
      const pw = getPathway();
      if (!pw) return;
      const cw = pw.canvas.width || 1100;
      const ch = pw.canvas.height || 760;
      const vr = deps.viewportEl.getBoundingClientRect();
      if (vr.width < 20 || vr.height < 20) return;
      const margin = pad !== undefined ? pad : 28;
      const s = Math.min((vr.width - margin * 2) / cw, (vr.height - margin * 2) / ch, 1.5);
      view.scale = Math.max(0.2, Math.min(2.5, s));
      view.x = Math.round((vr.width - cw * view.scale) / 2);
      view.y = Math.round((vr.height - ch * view.scale) / 2);
      applyTransform();
    }

    function zoomAt(factor, clientX, clientY) {
      const vr = deps.viewportEl.getBoundingClientRect();
      const px = clientX !== undefined ? clientX - vr.left : vr.width / 2;
      const py = clientY !== undefined ? clientY - vr.top : vr.height / 2;
      const oldScale = view.scale;
      const newScale = Math.max(0.2, Math.min(4.0, oldScale * factor));
      const worldX = (px - view.x) / oldScale;
      const worldY = (py - view.y) / oldScale;
      view.scale = newScale;
      view.x = px - worldX * newScale;
      view.y = py - worldY * newScale;
      applyTransform();
    }

    function clientToSvg(clientX, clientY) {
      const sr = deps.sheetEl.getBoundingClientRect();
      return {
        x: (clientX - sr.left) / view.scale,
        y: (clientY - sr.top) / view.scale,
      };
    }

    function snap(val) {
      return deps.getState().snapToGrid ? Math.round(val / 10) * 10 : Math.round(val * 10) / 10;
    }

    function deleteSelected() {
      if (!activeSelection) return false;
      const pw = getPathway();
      if (!pw) return false;
      pushUndo();
      const { kind, id } = activeSelection;
      if (kind === 'node') {
        pw.nodes = (pw.nodes || []).filter((n) => n.id !== id);
        pw.edges = (pw.edges || []).filter((e) => e.from !== id && e.to !== id);
      } else if (kind === 'edge') {
        pw.edges = (pw.edges || []).filter((e) => e.id !== id);
      } else if (kind === 'transporter') {
        pw.transporters = (pw.transporters || []).filter((t) => t.id !== id);
      } else if (kind === 'region') {
        pw.regions = (pw.regions || []).filter((r) => r.id !== id);
      } else if (kind === 'annotation') {
        pw.annotations = (pw.annotations || []).filter((a) => a.id !== id);
      }
      setSelection(null);
      deps.onToast(`Removed ${kind}`);
      return true;
    }

    /* ---------- Pointer Events (Pan / Zoom / Drag) ---------- */
    function bindViewportEvents() {
      let gestureBaseScale = null;

      deps.viewportEl.addEventListener('wheel', (e) => {
        e.preventDefault();
        const modeScale = e.deltaMode === 1 ? 16 : (e.deltaMode === 2 ? 320 : 1);
        const dx = e.deltaX * modeScale;
        const dy = e.deltaY * modeScale;

        if (e.ctrlKey || e.metaKey) {
          // Trackpad pinch-to-zoom (Chrome/Firefox/Safari) or Cmd/Ctrl + wheel:
          // smooth exponential cursor-centered zoom (skip if Safari GestureEvent is active)
          if (gestureBaseScale !== null) return;
          const clampedDy = Math.max(-60, Math.min(60, dy));
          const factor = Math.exp(-clampedDy * 0.01);
          zoomAt(factor, e.clientX, e.clientY);
        } else {
          // Native MacBook trackpad two-finger swipe = smooth 2D panning
          view.x -= dx;
          view.y -= dy;
          applyTransform();
        }
      }, { passive: false });

      // Native macOS Safari trackpad pinch-to-zoom (prevents full-page browser zoom)
      deps.viewportEl.addEventListener('gesturestart', (e) => {
        e.preventDefault();
        gestureBaseScale = view.scale;
      }, { passive: false });

      deps.viewportEl.addEventListener('gesturechange', (e) => {
        e.preventDefault();
        if (gestureBaseScale === null) gestureBaseScale = view.scale;
        const targetScale = Math.max(0.2, Math.min(4.0, gestureBaseScale * (e.scale || 1)));
        const factor = targetScale / view.scale;
        if (Number.isFinite(factor) && factor > 0) {
          zoomAt(factor, e.clientX, e.clientY);
        }
      }, { passive: false });

      deps.viewportEl.addEventListener('gestureend', (e) => {
        e.preventDefault();
        gestureBaseScale = null;
      }, { passive: false });

      deps.viewportEl.addEventListener('pointerdown', (e) => {
        const target = e.target;
        const hitKind = target && target.getAttribute ? target.getAttribute('data-hit-kind') : null;
        const hitId = target && target.getAttribute ? target.getAttribute('data-hit-id') : null;
        const pw = getPathway();

        // Pan on middle button, Space+drag, or empty stage backdrop
        if (e.button === 1 || spaceDown || !hitKind) {
          if (!hitKind && e.button === 0 && activeSelection) {
            setSelection(null);
          }
          panState = {
            startX: e.clientX,
            startY: e.clientY,
            origX: view.x,
            origY: view.y,
          };
          deps.viewportEl.classList.add('is-panning');
          deps.viewportEl.setPointerCapture(e.pointerId);
          return;
        }

        if (e.button !== 0 || !pw) return;
        const pt = clientToSvg(e.clientX, e.clientY);
        const selKind = hitKind === 'node-label' ? 'node'
          : hitKind === 'region-resize' ? 'region'
          : (hitKind === 'edge-label' || hitKind === 'edge-handle' || hitKind === 'cofactor') ? 'edge'
          : hitKind;

        const entity = findEntity(pw, selKind, hitId);
        if (!entity) return;

        activeSelection = { kind: selKind, id: hitId };
        if (deps.onSelectionChange) deps.onSelectionChange(activeSelection);
        renderInspector();
        deps.render();

        const snapshot = clone(pw);
        const extra = {
          cofactorId: target.getAttribute('data-cofactor-id') || null,
        };
        dragState = {
          hitKind,
          id: hitId,
          startPt: pt,
          moved: false,
          snapshot,
          orig: clone(entity),
          extra,
        };
        deps.viewportEl.setPointerCapture(e.pointerId);
        e.stopPropagation();
      });

      deps.viewportEl.addEventListener('pointermove', (e) => {
        if (panState) {
          view.x = panState.origX + (e.clientX - panState.startX);
          view.y = panState.origY + (e.clientY - panState.startY);
          applyTransform();
          return;
        }
        if (!dragState) return;
        const pw = getPathway();
        if (!pw) return;
        const pt = clientToSvg(e.clientX, e.clientY);
        const dx = pt.x - dragState.startPt.x;
        const dy = pt.y - dragState.startPt.y;
        if (Math.hypot(dx, dy) > 2) dragState.moved = true;
        if (!dragState.moved) return;

        const { hitKind, id, orig, extra } = dragState;

        if (hitKind === 'node') {
          const n = findEntity(pw, 'node', id);
          if (n) {
            n.x = snap(orig.x + dx);
            n.y = snap(orig.y + dy);
          }
        } else if (hitKind === 'node-label') {
          const n = findEntity(pw, 'node', id);
          if (n) {
            const o = orig.labelOffset || { dx: 0, dy: 0 };
            n.labelOffset = { dx: Math.round(o.dx + dx), dy: Math.round(o.dy + dy) };
          }
        } else if (hitKind === 'edge-label') {
          const edge = findEntity(pw, 'edge', id);
          if (edge) {
            const o = orig.labelOffset || { dx: 0, dy: 0 };
            edge.labelOffset = { dx: Math.round(o.dx + dx), dy: Math.round(o.dy + dy) };
          }
        } else if (hitKind === 'edge-handle') {
          const edge = findEntity(pw, 'edge', id);
          if (edge) {
            const o = orig.curveOffset || { dx: 0, dy: 0 };
            edge.curveOffset = { dx: Math.round(o.dx + dx), dy: Math.round(o.dy + dy) };
          }
        } else if (hitKind === 'cofactor') {
          const edge = findEntity(pw, 'edge', id);
          if (edge && Array.isArray(edge.cofactors)) {
            const cf = edge.cofactors.find((c) => (c.id || '') === extra.cofactorId) || edge.cofactors[0];
            const oCf = (orig.cofactors || []).find((c) => (c.id || '') === extra.cofactorId) || (orig.cofactors || [])[0];
            if (cf && oCf) {
              const o = oCf.offset || { dx: 0, dy: 0 };
              cf.offset = { dx: Math.round(o.dx + dx), dy: Math.round(o.dy + dy) };
            }
          }
        } else if (hitKind === 'region') {
          const r = findEntity(pw, 'region', id);
          if (r) {
            r.x = snap(orig.x + dx);
            r.y = snap(orig.y + dy);
          }
        } else if (hitKind === 'region-resize') {
          const r = findEntity(pw, 'region', id);
          if (r) {
            r.w = Math.max(60, snap(orig.w + dx));
            r.h = Math.max(40, snap(orig.h + dy));
          }
        } else if (hitKind === 'transporter') {
          const tx = findEntity(pw, 'transporter', id);
          if (tx) {
            const maxX = (pw.canvas.width || 1100) - 55;
            tx.x = Math.max(55, Math.min(maxX, snap(orig.x + dx)));
          }
        } else if (hitKind === 'annotation') {
          const a = findEntity(pw, 'annotation', id);
          if (a) {
            a.x = snap(orig.x + dx);
            a.y = snap(orig.y + dy);
          }
        }

        deps.render();
      });

      const endPointer = () => {
        if (panState) {
          panState = null;
          deps.viewportEl.classList.remove('is-panning');
        }
        if (dragState) {
          if (dragState.moved) {
            pushUndo(dragState.snapshot);
            renderInspector();
          }
          dragState = null;
        }
      };
      deps.viewportEl.addEventListener('pointerup', endPointer);
      deps.viewportEl.addEventListener('pointercancel', endPointer);

      // Double-click cofactor diamond handle flips side left <-> right or top <-> bottom
      deps.viewportEl.addEventListener('dblclick', (e) => {
        const hitKind = e.target && e.target.getAttribute ? e.target.getAttribute('data-hit-kind') : null;
        if (hitKind === 'cofactor') {
          const edgeId = e.target.getAttribute('data-hit-id');
          const cfId = e.target.getAttribute('data-cofactor-id');
          const edge = findEntity(getPathway(), 'edge', edgeId);
          if (edge && Array.isArray(edge.cofactors)) {
            const cf = edge.cofactors.find((c) => c.id === cfId) || edge.cofactors[0];
            if (cf) {
              pushUndo();
              const flipMap = { left: 'right', right: 'left', top: 'bottom', bottom: 'top', above: 'below', below: 'above' };
              cf.side = flipMap[cf.side] || 'right';
              deps.render();
              renderInspector();
              deps.onToast(`Flipped cofactor arc to ${cf.side}`);
            }
          }
        }
      });

      window.addEventListener('keydown', (e) => {
        if (e.code === 'Space' && !isTypingTarget(e.target)) {
          spaceDown = true;
        }
      });
      window.addEventListener('keyup', (e) => {
        if (e.code === 'Space') spaceDown = false;
      });
    }

    function isTypingTarget(el) {
      if (!el) return false;
      const tag = el.tagName;
      return tag === 'INPUT' || tag === 'TEXTAREA' || tag === 'SELECT' || el.isContentEditable;
    }

    /* ---------- Expand / Collapse Multi-Step Lumped Branches ---------- */
    function expandEdgeBranch(edgeId) {
      const pw = getPathway();
      if (!pw) return false;
      const edge = (pw.edges || []).find((e) => e.id === edgeId);
      const steps = edge && Array.isArray(edge.elementarySteps) ? edge.elementarySteps : [];
      if (steps.length < 2) {
        deps.onToast('Edge has fewer than 2 elementary steps to expand');
        return false;
      }
      pushUndo();
      const ok = expandSingleNoUndo(pw, edgeId);
      if (!ok) return false;
      const firstId = pw._expandedBranches[edgeId]._createdEdgeIds[0];
      setSelection({ kind: 'edge', id: firstId });
      deps.onToast(`Expanded ${steps.length} elementary steps`);
      return true;
    }

    function collapseEdgeBranch(branchId) {
      const pw = getPathway();
      if (!pw || !pw._expandedBranches || !pw._expandedBranches[branchId]) return false;
      pushUndo();
      const orig = pw._expandedBranches[branchId];
      const remNodes = new Set(orig._createdNodeIds || []);
      const remEdges = new Set(orig._createdEdgeIds || []);
      delete orig._createdNodeIds;
      delete orig._createdEdgeIds;

      pw.nodes = (pw.nodes || []).filter((n) => !remNodes.has(n.id) && n._expandedFrom !== branchId);
      pw.edges = (pw.edges || []).filter((e) => !remEdges.has(e.id) && e._expandedFrom !== branchId);
      pw.edges.push(orig);
      delete pw._expandedBranches[branchId];

      setSelection({ kind: 'edge', id: orig.id });
      deps.onToast('Collapsed back to lumped arrow');
      return true;
    }

    function toggleExpandAll() {
      const pw = getPathway();
      if (!pw) return false;
      const expandedKeys = Object.keys(pw._expandedBranches || {});
      if (expandedKeys.length > 0) {
        pushUndo();
        for (const key of expandedKeys) {
          const orig = pw._expandedBranches[key];
          const remNodes = new Set(orig._createdNodeIds || []);
          const remEdges = new Set(orig._createdEdgeIds || []);
          delete orig._createdNodeIds;
          delete orig._createdEdgeIds;
          pw.nodes = (pw.nodes || []).filter((n) => !remNodes.has(n.id) && n._expandedFrom !== key);
          pw.edges = (pw.edges || []).filter((e) => !remEdges.has(e.id) && e._expandedFrom !== key);
          pw.edges.push(orig);
        }
        pw._expandedBranches = {};
        setSelection(null);
        deps.onToast('Collapsed multi-step branches');
        return false;
      }

      const candidates = (pw.edges || []).filter((e) => Array.isArray(e.elementarySteps) && e.elementarySteps.length >= 2);
      if (!candidates.length) {
        deps.onToast('No lumped multi-step arrows in this pathway');
        return false;
      }
      // Expand all candidates (without pushing separate undo per edge)
      pushUndo();
      let count = 0;
      for (const cand of candidates) {
        // Inline expansion reusing logic directly
        const ok = expandSingleNoUndo(pw, cand.id);
        if (ok) count++;
      }
      deps.render();
      renderInspector();
      deps.onToast(`Expanded ${count} multi-step branch${count === 1 ? '' : 'es'}`);
      return true;
    }

    function expandSingleNoUndo(pw, edgeId) {
      const edgeIdx = (pw.edges || []).findIndex((e) => e.id === edgeId);
      if (edgeIdx < 0) return false;
      const edge = pw.edges[edgeIdx];
      const steps = Array.isArray(edge.elementarySteps) ? edge.elementarySteps : [];
      if (steps.length < 2) return false;
      const fromNode = findEntity(pw, 'node', edge.from);
      const toNode = findEntity(pw, 'node', edge.to);
      if (!fromNode || !toNode) return false;

      pw._expandedBranches = pw._expandedBranches || {};
      pw._expandedBranches[edge.id] = clone(edge);
      pw.edges.splice(edgeIdx, 1);

      const dx = toNode.x - fromNode.x;
      const dy = toNode.y - fromNode.y;
      const isHoriz = Math.abs(dx) >= Math.abs(dy);
      const isLTurn = Math.abs(dx) > 90 && Math.abs(dy) > 90;
      const goingDown = dy >= 0;
      const goingRight = dx >= 0;
      const createdNodeIds = [];
      const createdEdgeIds = [];

      // Choose clean anchor pair along primary direction so short chains never zigzag
      const fa = isHoriz ? (goingRight ? 'right' : 'left') : (goingDown ? 'bottom' : 'top');
      const ta = isHoriz ? (goingRight ? 'left' : 'right') : (goingDown ? 'top' : 'bottom');

      // Omit inline cofactor arcs on crowded expanded micro-steps (still toggleable per-edge in Inspector)
      const isDense = steps.length >= 4;
      const spanDist = Math.hypot(dx, dy);
      const suppressCofactors = isDense || (spanDist / steps.length < 165);
      const useCompactLabels = isDense || (spanDist / steps.length < 135);

      const wrapStepLabel = (str) => {
        const s = String(str || '');
        if (s.length <= 18) return s;
        // Split cleanly near midpoint at a hyphen or space
        const mid = Math.floor(s.length / 2);
        let best = -1;
        for (let idx = Math.max(5, mid - 6); idx <= Math.min(s.length - 5, mid + 6); idx++) {
          if (s[idx] === '-' || s[idx] === ' ') {
            if (best < 0 || Math.abs(idx - mid) < Math.abs(best - mid)) best = idx;
          }
        }
        if (best > 0) return s[best] === '-' ? `${s.slice(0, best + 1)}\n${s.slice(best + 1)}` : `${s.slice(0, best)}\n${s.slice(best + 1)}`;
        return s;
      };

      // Use actual visual card bounds on straight vertical/horizontal chains so arrows never invert!
      const chemMap = deps.getState().chemMap || {};
      const fromB = global.SpnRenderer ? global.SpnRenderer.getNodeOuterBounds(fromNode, chemMap) : { minX: fromNode.x - 36, maxX: fromNode.x + 36, minY: fromNode.y - 36, maxY: fromNode.y + 36 };
      const toB = global.SpnRenderer ? global.SpnRenderer.getNodeOuterBounds(toNode, chemMap) : { minX: toNode.x - 36, maxX: toNode.x + 36, minY: toNode.y - 36, maxY: toNode.y + 36 };

      // For upward compact 5-step L-turn (e.g. IlvA-IlvE: L-threonine -> L-isoleucine),
      // use a crisp stair-stepped corridor exiting straight UP from L-threonine's top anchor.
      const useStairCorridor = isLTurn && !goingDown && goingRight && steps.length === 5 && Math.abs(dy) < 170 && Math.abs(dx) > 220;
      const stairCoords = useStairCorridor ? [
        { x: Math.round(fromNode.x), y: Math.round(fromB.minY - 40), lp: 'left', lOff: { dx: -6, dy: 0 }, fa: 'top', ta: 'bottom', lay: 'tandem_right', off: { dx: 6, dy: 0 } },
        { x: Math.round(fromNode.x + Math.max(118, dx * 0.42)), y: Math.round(fromB.minY - 40), lp: 'bottom', lOff: { dx: 0, dy: 10 }, fa: 'right', ta: 'left', lay: 'above', off: { dx: 0, dy: -10 } },
        { x: Math.round(fromNode.x + Math.max(118, dx * 0.42)), y: Math.round(toB.minY - 26), lp: 'left', lOff: { dx: -6, dy: 0 }, fa: 'top', ta: 'bottom', lay: 'tandem_right', off: { dx: 6, dy: 0 } },
        { x: Math.round(fromNode.x + dx * 0.72), y: Math.round(toB.minY - 26), lp: 'top', lOff: { dx: 0, dy: -8 }, fa: 'right', ta: 'left', lay: 'below', off: { dx: 0, dy: 12 } },
      ] : null;

      // For generic L-turns, place intermediates along the orthogonal elbow with generous spacing.
      const vCount = isLTurn ? Math.max(1, Math.floor((steps.length - 1) / 2)) : 0;
      const hCount = isLTurn ? (steps.length - 1 - vCount) : 0;

      let prevNodeId = fromNode.id;
      for (let i = 0; i < steps.length; i++) {
        const st = steps[i];
        const isLast = i === steps.length - 1;
        let nextNodeId = toNode.id;
        let segFa = fa;
        let segTa = ta;
        let segLayout = isHoriz ? (i % 2 === 0 ? 'above' : 'below') : 'tandem_right';
        let segOff = { dx: 0, dy: 0 };

        if (!isLast) {
          let ix, iy, lblPos, lblOff;
          if (stairCoords) {
            const sc = stairCoords[i];
            ix = sc.x; iy = sc.y; lblPos = sc.lp; lblOff = sc.lOff;
          } else if (isLTurn) {
            if (i < vCount) {
              const startY = goingDown ? (fromB.maxY + 26) : (fromB.minY - 26);
              const vf = (i + 1) / (vCount + 1);
              ix = Math.round(fromNode.x);
              iy = Math.round(startY + (toNode.y - startY) * vf);
              lblPos = 'left';
              lblOff = { dx: -4, dy: 0 };
            } else {
              const hf = (i - vCount + 1) / (hCount + 1);
              ix = Math.round(fromNode.x + dx * hf);
              iy = Math.round(toNode.y);
              lblPos = (i - vCount) % 2 === 0 ? 'bottom' : 'top';
              lblOff = { dx: 0, dy: (i - vCount) % 2 === 0 ? 10 : -10 };
            }
          } else if (!isHoriz) {
            // Distribute evenly between visual card edges (prevents inverted tiny terminal step in e_met!)
            const edgeStartY = goingDown ? fromB.maxY : fromB.minY;
            const edgeEndY = goingDown ? toB.minY : toB.maxY;
            const frac = (i + 1) / steps.length;
            ix = Math.round(fromNode.x + dx * frac);
            iy = Math.round(edgeStartY + (edgeEndY - edgeStartY) * frac);
            lblPos = 'left';
            lblOff = { dx: -4, dy: 0 };
          } else {
            const edgeStartX = goingRight ? fromB.maxX : fromB.minX;
            const edgeEndX = goingRight ? toB.minX : toB.maxX;
            const frac = (i + 1) / steps.length;
            ix = Math.round(edgeStartX + (edgeEndX - edgeStartX) * frac);
            iy = Math.round(fromNode.y + dy * frac);
            lblPos = 'top';
            lblOff = { dx: 0, dy: -10 };
          }

          nextNodeId = `exp_n_${edge.id}_${i}`;
          const showStruct = Boolean(st.productCpd) && !isDense;
          const rawLbl = st.productLabel || st.productCpd || `Step ${i + 1}`;
          pw.nodes.push({
            id: nextNodeId,
            cpd: st.productCpd || null,
            label: isDense ? wrapStepLabel(rawLbl) : rawLbl,
            showLabel: true,
            labelPos: lblPos,
            labelOffset: lblOff,
            fontSize: useCompactLabels ? 8.6 : 10.0,
            highlightBox: null,
            x: ix,
            y: iy,
            scale: 0.54,
            showStructure: showStruct,
            renderMode: showStruct ? 'chem' : 'label_only',
            _expandedFrom: edge.id,
          });
          createdNodeIds.push(nextNodeId);
        }

        if (stairCoords) {
          if (i < stairCoords.length) {
            const sc = stairCoords[i];
            segFa = sc.fa;
            segTa = sc.ta;
            segLayout = sc.lay;
            segOff = sc.off;
          } else {
            segFa = 'right';
            segTa = 'top';
            segLayout = 'above';
            segOff = { dx: 6, dy: -6 };
          }
        } else if (isLTurn) {
          if (i < vCount) {
            segFa = goingDown ? 'bottom' : 'top';
            segTa = goingDown ? 'top' : 'bottom';
            segLayout = 'tandem_right';
            segOff = { dx: 8, dy: i === 0 ? -12 : 0 };
          } else if (i === vCount) {
            segFa = goingDown ? 'bottom' : 'top';
            segTa = goingRight ? 'left' : 'right';
            segLayout = 'above';
            segOff = { dx: -16, dy: -16 };
          } else {
            segFa = goingRight ? 'right' : 'left';
            segTa = goingRight ? 'left' : 'right';
            const hi = i - vCount;
            segLayout = hi % 2 === 0 ? 'above' : 'below';
            segOff = { dx: 0, dy: hi % 2 === 0 ? -14 : 14 };
          }
          // Last step into target node: keep short labels clear of target structure
          if (isLast) {
            segTa = goingRight ? 'left' : 'right';
            segLayout = 'above';
            segOff = { dx: -10, dy: -22 };
          }
        } else if (isHoriz) {
          segLayout = 'below';
          segOff = { dx: 0, dy: i % 2 === 0 ? 22 : 28 };
        } else if (edge.id === 'e_ask_asd' && i === 1) {
          segLayout = 'tandem_left';
          segOff = { dx: -6, dy: 0 };
        } else {
          segOff = { dx: 4, dy: 0 };
        }

        const stepEdgeId = `exp_e_${edge.id}_${i}`;
        const hasCf = (st.cofactorsIn && st.cofactorsIn.length) || (st.cofactorsOut && st.cofactorsOut.length);
        pw.edges.push({
          id: stepEdgeId,
          from: prevNodeId,
          to: nextNodeId,
          fromAnchor: segFa,
          toAnchor: segTa,
          regime: edge.regime || 'denovo',
          color: edge.color,
          strokeWidth: 1.75,
          dashed: false,
          inhibition: false,
          routing: (stairCoords || isLTurn) ? 'orthogonal' : 'straight',
          cornerRadius: 10,
          midArrowheads: [],
          enzymes: [{
            protein: st.protein || '',
            locus: st.locus || '',
            reactionId: st.reactionId || null,
            cazy: st.cazy || null,
            note: st.note || null,
          }],
          labelLayout: segLayout,
          labelOffset: segOff,
          cofactors: (!suppressCofactors && hasCf) ? [{
            id: `cf_${stepEdgeId}`,
            stepIndex: 0,
            in: clone(st.cofactorsIn || []),
            out: clone(st.cofactorsOut || []),
            side: isHoriz ? (i % 2 === 0 ? 'bottom' : 'top') : 'left',
            t: 0.5,
            arcSpan: 0.24,
            arcDepth: 24,
            offset: { dx: 0, dy: 0 },
            displayOverride: null,
          }] : [],
          _expandedFrom: edge.id,
        });
        createdEdgeIds.push(stepEdgeId);
        prevNodeId = nextNodeId;
      }
      pw._expandedBranches[edge.id]._createdNodeIds = createdNodeIds;
      pw._expandedBranches[edge.id]._createdEdgeIds = createdEdgeIds;
      return true;
    }

    /* ---------- Contextual Right Inspector ---------- */
    function renderInspector() {
      const pw = getPathway();
      if (!activeSelection || !pw) {
        deps.inspectorEl.hidden = true;
        return;
      }
      const entity = findEntity(pw, activeSelection.kind, activeSelection.id);
      if (!entity) {
        deps.inspectorEl.hidden = true;
        return;
      }

      deps.inspectorEl.hidden = false;
      const body = deps.inspectorBodyEl;
      body.innerHTML = '';

      if (activeSelection.kind === 'node') {
        deps.inspectorTitleEl.textContent = 'Metabolite';
        buildNodeInspector(body, entity);
      } else if (activeSelection.kind === 'edge') {
        deps.inspectorTitleEl.textContent = 'Reaction Arrow';
        buildEdgeInspector(body, entity, pw);
      } else if (activeSelection.kind === 'transporter') {
        deps.inspectorTitleEl.textContent = 'Transporter';
        buildTransporterInspector(body, entity);
      } else if (activeSelection.kind === 'region') {
        deps.inspectorTitleEl.textContent = 'Region Box';
        buildRegionInspector(body, entity);
      } else if (activeSelection.kind === 'annotation') {
        deps.inspectorTitleEl.textContent = 'Header Text';
        buildAnnotationInspector(body, entity);
      }
    }

    function buildNodeInspector(container, node) {
      const state = deps.getState();
      const chem = node.cpd ? state.chemMap[node.cpd] : null;
      const hasHighlight = Boolean(node.highlightBox);

      container.innerHTML = `
        <div class="insp-section">
          <div class="insp-heading">Label & Display</div>
          <label class="field-label">
            <span>Label</span>
            <textarea class="field-textarea" id="in-node-label" rows="2">${escapeHtml(node.label || '')}</textarea>
          </label>
          <div class="insp-row">
            <label class="check-label"><input type="checkbox" id="in-node-show-label" ${node.showLabel !== false ? 'checked' : ''}> Show label</label>
            <select class="field-select" id="in-node-label-pos" style="width:110px;">
              ${['top', 'bottom', 'left', 'right', 'center'].map((p) => `<option value="${p}" ${(node.labelPos || 'top') === p ? 'selected' : ''}>${p}</option>`).join('')}
            </select>
          </div>
          <div class="insp-row">
            <label class="check-label"><input type="checkbox" id="in-node-highlight" ${hasHighlight ? 'checked' : ''}> Sage highlight box</label>
            <input type="color" class="color-input" id="in-node-box-color" value="${escapeHtml(node.highlightBox || '#E7F2EC')}">
          </div>
        </div>

        <div class="insp-section">
          <div class="insp-heading">Structure</div>
          <div class="insp-grid-2">
            <label class="field-label">
              <span>Render mode</span>
              <select class="field-select" id="in-node-mode">
                <option value="chem" ${(node.renderMode || 'chem') === 'chem' ? 'selected' : ''}>2D Chem</option>
                <option value="snfg" ${node.renderMode === 'snfg' ? 'selected' : ''}>SNFG glycan</option>
                <option value="label_only" ${node.renderMode === 'label_only' ? 'selected' : ''}>Label only</option>
              </select>
            </label>
            <label class="field-label">
              <span>Scale (${Math.round((node.scale || 1) * 100)}%)</span>
              <input type="range" id="in-node-scale" min="50" max="160" step="5" value="${Math.round((node.scale || 1) * 100)}">
            </label>
          </div>
          <label class="field-label">
            <span>Compound ID</span>
            <input type="text" class="field-input" id="in-node-cpd" list="compound-datalist" value="${escapeHtml(node.cpd || '')}" placeholder="e.g. C00049">
          </label>
          <div class="stack-sm">
            <label class="field-label">
              <span>Custom SMILES (local RDKit)</span>
              <input type="text" class="field-input" id="in-node-smiles" placeholder="e.g. CC(=O)O">
            </label>
            <button type="button" class="secondary-btn" id="btn-depict-smiles">Depict SMILES</button>
          </div>
        </div>

        ${chem ? `
          <div class="insp-section">
            <div class="insp-heading">Provenance</div>
            <div class="provenance-box">
              <div><strong>ID:</strong> ${escapeHtml(chem.id)}</div>
              ${chem.formula ? `<div><strong>Formula:</strong> ${escapeHtml(chem.formula)}</div>` : ''}
              ${chem.charge_ph74 !== undefined && chem.charge_ph74 !== null ? `<div><strong>Charge (pH 7.4):</strong> ${escapeHtml(chem.charge_ph74)}</div>` : ''}
              ${chem.source ? `<div><strong>Source:</strong> ${escapeHtml(chem.source)}</div>` : ''}
            </div>
          </div>
        ` : ''}

        <div class="insp-section">
          <div class="insp-grid-2">
            <button type="button" class="mini-btn" id="btn-reset-node-label">Reset label offset</button>
            <button type="button" class="danger-btn" id="btn-delete-entity">Delete node</button>
          </div>
        </div>
      `;

      const commit = (fn) => { pushUndo(); fn(); deps.render(); };

      container.querySelector('#in-node-label').addEventListener('change', (e) => {
        commit(() => { node.label = e.target.value; });
      });
      container.querySelector('#in-node-show-label').addEventListener('change', (e) => {
        commit(() => { node.showLabel = e.target.checked; });
      });
      container.querySelector('#in-node-label-pos').addEventListener('change', (e) => {
        commit(() => { node.labelPos = e.target.value; });
      });
      container.querySelector('#in-node-highlight').addEventListener('change', (e) => {
        commit(() => {
          node.highlightBox = e.target.checked ? (container.querySelector('#in-node-box-color').value || '#E7F2EC') : null;
        });
      });
      container.querySelector('#in-node-box-color').addEventListener('change', (e) => {
        commit(() => {
          node.highlightBox = e.target.value;
          container.querySelector('#in-node-highlight').checked = true;
        });
      });
      container.querySelector('#in-node-mode').addEventListener('change', (e) => {
        commit(() => {
          node.renderMode = e.target.value;
          node.showStructure = e.target.value !== 'label_only';
        });
      });
      const scaleInput = container.querySelector('#in-node-scale');
      scaleInput.addEventListener('input', (e) => {
        node.scale = Number(e.target.value) / 100;
        e.target.previousElementSibling.textContent = `Scale (${e.target.value}%)`;
        deps.render();
      });
      scaleInput.addEventListener('change', () => pushUndo());

      container.querySelector('#in-node-cpd').addEventListener('change', (e) => {
        const val = e.target.value.trim();
        commit(() => {
          node.cpd = val || null;
          if (val && state.chemMap[val] && !node.label) node.label = state.chemMap[val].name;
          renderInspector();
        });
      });

      container.querySelector('#btn-depict-smiles').addEventListener('click', async () => {
        const sm = container.querySelector('#in-node-smiles').value.trim();
        if (!sm) { deps.onToast('Enter a SMILES string first', true); return; }
        const id = `CUSTOM_${Date.now().toString(36).toUpperCase()}`;
        const entry = await deps.depictSmiles(sm, id, node.label || id);
        if (entry) {
          pushUndo();
          state.chemMap[entry.id] = entry;
          node.cpd = entry.id;
          node.renderMode = 'chem';
          node.showStructure = true;
          deps.render();
          renderInspector();
          deps.onToast('Depicted SMILES at pH 7.4');
        }
      });

      container.querySelector('#btn-reset-node-label').addEventListener('click', () => {
        commit(() => { node.labelOffset = { dx: 0, dy: 0 }; });
      });
      container.querySelector('#btn-delete-entity').addEventListener('click', deleteSelected);
    }

    function buildEdgeInspector(container, edge, pw) {
      const state = deps.getState();
      const canExpand = Array.isArray(edge.elementarySteps) && edge.elementarySteps.length >= 2;
      const expandedFrom = edge._expandedFrom && pw._expandedBranches && pw._expandedBranches[edge._expandedFrom];
      const enzymes = Array.isArray(edge.enzymes) ? edge.enzymes : [];
      const cofactors = Array.isArray(edge.cofactors) ? edge.cofactors : [];

      const linkifyCitations = (txt) => formatBioHtml(txt, true);

      const provenanceLines = [];
      for (const enz of enzymes) {
        const loc = (enz.locus || '').toLowerCase().replace(/[()]/g, '');
        const geneMeta = loc && state.genesMap ? state.genesMap[loc] : null;
        const rxnMeta = enz.reactionId && state.reactionsMap ? state.reactionsMap[enz.reactionId] : null;
        if (geneMeta || rxnMeta || enz.cazy || enz.note) {
          const parts = [];
          if (enz.protein) parts.push(`<strong>${escapeHtml(enz.protein)}</strong>`);
          if (loc) parts.push(`(<em>${escapeHtml(loc)}</em>)`);
          if (enz.reactionId) parts.push(`· ${escapeHtml(enz.reactionId)}`);
          if (geneMeta && geneMeta.tm_helices) parts.push(`· ${geneMeta.tm_helices} TM`);
          if (geneMeta && geneMeta.tcdb) parts.push(`· TCDB ${escapeHtml(geneMeta.tcdb)}`);
          if (enz.cazy) parts.push(`· ${escapeHtml(global.SpnRenderer.formatCazyBadgeText(enz.cazy))}`);
          const aliases = [];
          if (geneMeta && geneMeta.d39v_locus) aliases.push(`<em>${escapeHtml(geneMeta.d39v_locus)}</em>`);
          if (geneMeta && geneMeta.r6_locus) aliases.push(`<em>${escapeHtml(geneMeta.r6_locus)}</em>`);
          if (aliases.length) parts.push(`<br>Aliases: ${aliases.join(' · ')}`);
          const dbList = (rxnMeta && Array.isArray(rxnMeta.databases) && rxnMeta.databases.length)
            ? rxnMeta.databases
            : (rxnMeta && rxnMeta.source ? [rxnMeta.source] : []);
          if (dbList.length) {
            parts.push(`<div class="db-pill-row">${dbList.map((d) => `<span class="db-pill">${escapeHtml(d)}</span>`).join('')}</div>`);
          }
          if (rxnMeta && rxnMeta.xrefs && typeof rxnMeta.xrefs === 'object') {
            const xpairs = Object.entries(rxnMeta.xrefs).filter(([, v]) => v).map(([k, v]) => `${escapeHtml(k.toUpperCase())}: ${escapeHtml(Array.isArray(v) ? v.join(',') : v)}`);
            if (xpairs.length) parts.push(`<div style="margin-top:2px;font-size:10.5px;">${xpairs.join(' · ')}</div>`);
          }
          if (enz.note) parts.push(`<div style="margin-top:2px;">${linkifyCitations(enz.note)}</div>`);
          if (rxnMeta && rxnMeta.literature_note) parts.push(`<div style="margin-top:2px;">${linkifyCitations(rxnMeta.literature_note)}</div>`);
          provenanceLines.push(`<div style="margin-bottom:5px;">${parts.join(' ')}</div>`);
        }
      }

      container.innerHTML = `
        ${(canExpand || expandedFrom) ? `
          <div class="insp-section">
            <div class="insp-heading">Multi-step Branch</div>
            ${canExpand ? `<button type="button" class="secondary-btn" id="btn-expand-branch">Expand ${edge.elementarySteps.length} steps inline</button>` : ''}
            ${expandedFrom ? `<button type="button" class="secondary-btn" id="btn-collapse-branch">Collapse to lumped arrow</button>` : ''}
          </div>
        ` : ''}

        <div class="insp-section">
          <div class="insp-heading">Style & Routing</div>
          <div class="insp-grid-2">
            <label class="field-label">
              <span>Regime</span>
              <select class="field-select" id="in-edge-regime">
                <option value="denovo" ${edge.regime === 'denovo' ? 'selected' : ''}>De novo</option>
                <option value="salvage" ${edge.regime === 'salvage' ? 'selected' : ''}>Salvage</option>
                <option value="neutral" ${edge.regime === 'neutral' ? 'selected' : ''}>Neutral</option>
                <option value="inhibition" ${edge.regime === 'inhibition' ? 'selected' : ''}>Inhibition</option>
              </select>
            </label>
            <label class="field-label">
              <span>Color</span>
              <input type="color" class="color-input" style="width:100%;" id="in-edge-color" value="${escapeHtml(edge.color || (edge.regime === 'salvage' ? '#00BCF2' : edge.regime === 'denovo' ? '#F3352F' : '#231F20'))}">
            </label>
          </div>
          <div class="insp-row">
            <label class="check-label"><input type="checkbox" id="in-edge-dashed" ${edge.dashed ? 'checked' : ''}> Dashed</label>
            <label class="check-label"><input type="checkbox" id="in-edge-inhib" ${edge.inhibition ? 'checked' : ''}> Blunt T-bar</label>
            <label class="check-label"><input type="checkbox" id="in-edge-hidelbl" ${edge.hideLabel ? 'checked' : ''}> Hide label</label>
          </div>
          <div class="insp-grid-2">
            <label class="field-label">
              <span>Routing</span>
              <select class="field-select" id="in-edge-routing">
                <option value="orthogonal" ${(edge.routing || 'orthogonal') === 'orthogonal' ? 'selected' : ''}>Orthogonal</option>
                <option value="straight" ${edge.routing === 'straight' ? 'selected' : ''}>Straight</option>
                <option value="bezier" ${edge.routing === 'bezier' ? 'selected' : ''}>Bezier</option>
              </select>
            </label>
            <label class="field-label">
              <span>Corner radius</span>
              <input type="number" class="field-input" id="in-edge-radius" min="0" max="40" value="${Number.isFinite(edge.cornerRadius) ? edge.cornerRadius : 14}">
            </label>
          </div>
          <div class="insp-grid-2">
            <label class="field-label">
              <span>Label layout</span>
              <select class="field-select" id="in-edge-layout">
                ${['auto', 'tandem_right', 'tandem_left', 'above', 'below', 'inline', 'stacked', 'staggered_right'].map((l) => `<option value="${l}" ${(edge.labelLayout || 'auto') === l ? 'selected' : ''}>${l.replace('_', ' ')}</option>`).join('')}
              </select>
            </label>
            <label class="field-label">
              <span>Mid arrows</span>
              <input type="text" class="field-input" id="in-edge-mids" value="${escapeHtml((edge.midArrowheads || []).join(', '))}" placeholder="e.g. 0.48">
            </label>
          </div>
        </div>

        <div class="insp-section">
          <div class="insp-row">
            <span class="insp-heading">Enzymes</span>
            <button type="button" class="mini-btn" id="btn-add-enzyme">+ Add</button>
          </div>
          <div class="stack-sm" id="edge-enzymes-list">
            ${enzymes.map((enz, idx) => `
              <div class="enzyme-row" data-enz-idx="${idx}">
                <div class="enzyme-row-top">
                  <input type="text" class="field-input enz-protein" style="height:24px;" value="${escapeHtml(enz.protein || '')}" placeholder="Protein">
                  <div class="enzyme-row-actions">
                    <button type="button" class="mini-btn enz-up" title="Move up" ${idx === 0 ? 'disabled' : ''}>↑</button>
                    <button type="button" class="mini-btn enz-down" title="Move down" ${idx === enzymes.length - 1 ? 'disabled' : ''}>↓</button>
                    <button type="button" class="mini-btn enz-del" title="Remove">×</button>
                  </div>
                </div>
                <div class="insp-grid-2">
                  <input type="text" class="field-input enz-locus" style="height:24px;font-style:italic;" value="${escapeHtml(enz.locus || '')}" placeholder="spd_XXXX">
                  <input type="text" class="field-input enz-rxn" style="height:24px;" value="${escapeHtml(enz.reactionId || '')}" placeholder="R00000">
                </div>
              </div>
            `).join('')}
          </div>
        </div>

        <div class="insp-section">
          <div class="insp-row">
            <span class="insp-heading">Cofactor Arcs</span>
            <button type="button" class="mini-btn" id="btn-add-cofactor">+ Add</button>
          </div>
          <label class="field-label">
            <span>Edge cofactor override</span>
            <select class="field-select" id="in-edge-cf-override">
              <option value="" ${!edge.cofactorOverride ? 'selected' : ''}>Use global mode</option>
              <option value="hidden" ${edge.cofactorOverride === 'hidden' ? 'selected' : ''}>Hidden</option>
              <option value="curved" ${edge.cofactorOverride === 'curved' ? 'selected' : ''}>Curved labels</option>
              <option value="structures" ${edge.cofactorOverride === 'structures' ? 'selected' : ''}>Compact structures</option>
              <option value="full_structures" ${edge.cofactorOverride === 'full_structures' ? 'selected' : ''}>Full structures</option>
            </select>
          </label>
          <div class="stack-sm" id="edge-cofactors-list">
            ${cofactors.map((cf, idx) => `
              <div class="cofactor-card" data-cf-idx="${idx}">
                <div class="insp-grid-2">
                  <input type="text" class="field-input cf-in" style="height:24px;" value="${escapeHtml((cf.in || []).map((x) => x.label || x.cpd).join(', '))}" placeholder="In: ATP">
                  <input type="text" class="field-input cf-out" style="height:24px;" value="${escapeHtml((cf.out || []).map((x) => x.label || x.cpd).join(', '))}" placeholder="Out: ADP">
                </div>
                <div class="insp-row">
                  <button type="button" class="mini-btn cf-flip">Flip (${escapeHtml(cf.side || 'left')})</button>
                  <button type="button" class="mini-btn cf-del">Remove</button>
                </div>
              </div>
            `).join('')}
          </div>
        </div>

        ${provenanceLines.length ? `
          <div class="insp-section">
            <div class="insp-heading">Provenance</div>
            <div class="provenance-box">${provenanceLines.join('')}</div>
          </div>
        ` : ''}

        <div class="insp-section">
          <div class="insp-grid-2">
            <button type="button" class="mini-btn" id="btn-reset-edge-offsets">Reset offsets</button>
            <button type="button" class="danger-btn" id="btn-delete-entity">Delete arrow</button>
          </div>
        </div>
      `;

      const commit = (fn) => { pushUndo(); fn(); deps.render(); };

      const btnExp = container.querySelector('#btn-expand-branch');
      if (btnExp) btnExp.addEventListener('click', () => expandEdgeBranch(edge.id));
      const btnCol = container.querySelector('#btn-collapse-branch');
      if (btnCol) btnCol.addEventListener('click', () => collapseEdgeBranch(edge._expandedFrom));

      container.querySelector('#in-edge-regime').addEventListener('change', (e) => {
        const reg = e.target.value;
        const mapColor = { denovo: '#F3352F', salvage: '#00BCF2', neutral: '#231F20', inhibition: '#BF1E2D' };
        commit(() => {
          edge.regime = reg;
          edge.color = mapColor[reg] || edge.color;
          edge.inhibition = reg === 'inhibition';
          renderInspector();
        });
      });
      container.querySelector('#in-edge-color').addEventListener('change', (e) => {
        commit(() => { edge.color = e.target.value; });
      });
      container.querySelector('#in-edge-dashed').addEventListener('change', (e) => {
        commit(() => { edge.dashed = e.target.checked; });
      });
      container.querySelector('#in-edge-inhib').addEventListener('change', (e) => {
        commit(() => { edge.inhibition = e.target.checked; });
      });
      container.querySelector('#in-edge-hidelbl').addEventListener('change', (e) => {
        commit(() => { edge.hideLabel = e.target.checked; });
      });
      container.querySelector('#in-edge-routing').addEventListener('change', (e) => {
        commit(() => { edge.routing = e.target.value; });
      });
      container.querySelector('#in-edge-radius').addEventListener('change', (e) => {
        commit(() => { edge.cornerRadius = Math.max(0, Math.min(40, Number(e.target.value) || 0)); });
      });
      container.querySelector('#in-edge-layout').addEventListener('change', (e) => {
        commit(() => { edge.labelLayout = e.target.value; });
      });
      container.querySelector('#in-edge-mids').addEventListener('change', (e) => {
        const vals = e.target.value.split(',').map((s) => parseFloat(s.trim())).filter((n) => Number.isFinite(n) && n > 0.05 && n < 0.95);
        commit(() => { edge.midArrowheads = vals; });
      });
      container.querySelector('#in-edge-cf-override').addEventListener('change', (e) => {
        commit(() => { edge.cofactorOverride = e.target.value || null; });
      });

      container.querySelector('#btn-add-enzyme').addEventListener('click', () => {
        commit(() => {
          edge.enzymes = edge.enzymes || [];
          edge.enzymes.push({ protein: 'Enzyme', locus: '', reactionId: null, cazy: null, note: null });
          renderInspector();
        });
      });

      container.querySelectorAll('.enzyme-row').forEach((row) => {
        const idx = Number(row.getAttribute('data-enz-idx'));
        row.querySelector('.enz-protein').addEventListener('change', (e) => {
          commit(() => { edge.enzymes[idx].protein = e.target.value; });
        });
        row.querySelector('.enz-locus').addEventListener('change', (e) => {
          commit(() => { edge.enzymes[idx].locus = e.target.value.trim(); });
        });
        row.querySelector('.enz-rxn').addEventListener('change', (e) => {
          commit(() => { edge.enzymes[idx].reactionId = e.target.value.trim() || null; });
        });
        row.querySelector('.enz-up').addEventListener('click', () => {
          if (idx === 0) return;
          commit(() => {
            const tmp = edge.enzymes[idx - 1];
            edge.enzymes[idx - 1] = edge.enzymes[idx];
            edge.enzymes[idx] = tmp;
            renderInspector();
          });
        });
        row.querySelector('.enz-down').addEventListener('click', () => {
          if (idx >= edge.enzymes.length - 1) return;
          commit(() => {
            const tmp = edge.enzymes[idx + 1];
            edge.enzymes[idx + 1] = edge.enzymes[idx];
            edge.enzymes[idx] = tmp;
            renderInspector();
          });
        });
        row.querySelector('.enz-del').addEventListener('click', () => {
          commit(() => { edge.enzymes.splice(idx, 1); renderInspector(); });
        });
      });

      container.querySelector('#btn-add-cofactor').addEventListener('click', () => {
        commit(() => {
          edge.cofactors = edge.cofactors || [];
          edge.cofactors.push({
            id: `cf_${Date.now().toString(36)}`,
            stepIndex: 0,
            in: [{ cpd: 'C00002', label: 'ATP' }],
            out: [{ cpd: 'C00008', label: 'ADP' }],
            side: 'left',
            t: 0.5,
            arcSpan: 0.25,
            arcDepth: 32,
            offset: { dx: 0, dy: 0 },
            displayOverride: null,
          });
          renderInspector();
        });
      });

      const parseCfList = (str) => str.split(',').map((s) => s.trim()).filter(Boolean).map((lbl) => ({
        cpd: lookupCofactorCpd(lbl),
        label: lbl,
      }));

      container.querySelectorAll('.cofactor-card').forEach((card) => {
        const idx = Number(card.getAttribute('data-cf-idx'));
        card.querySelector('.cf-in').addEventListener('change', (e) => {
          commit(() => { edge.cofactors[idx].in = parseCfList(e.target.value); });
        });
        card.querySelector('.cf-out').addEventListener('change', (e) => {
          commit(() => { edge.cofactors[idx].out = parseCfList(e.target.value); });
        });
        card.querySelector('.cf-flip').addEventListener('click', () => {
          commit(() => {
            const flipMap = { left: 'right', right: 'left', top: 'bottom', bottom: 'top', above: 'below', below: 'above' };
            edge.cofactors[idx].side = flipMap[edge.cofactors[idx].side] || 'right';
            renderInspector();
          });
        });
        card.querySelector('.cf-del').addEventListener('click', () => {
          commit(() => { edge.cofactors.splice(idx, 1); renderInspector(); });
        });
      });

      container.querySelector('#btn-reset-edge-offsets').addEventListener('click', () => {
        commit(() => {
          edge.labelOffset = { dx: 0, dy: 0 };
          edge.curveOffset = { dx: 0, dy: 0 };
          (edge.cofactors || []).forEach((c) => { c.offset = { dx: 0, dy: 0 }; });
        });
      });
      container.querySelector('#btn-delete-entity').addEventListener('click', deleteSelected);
    }

    function lookupCofactorCpd(label) {
      const map = {
        ATP: 'C00002', ADP: 'C00008', AMP: 'C00020',
        UTP: 'C00075', UDP: 'C00015', UMP: 'C00105',
        CTP: 'C00063', CDP: 'C00112', GTP: 'C00044', GDP: 'C00035',
        'NAD+': 'C00003', NADH: 'C00004', 'NADP+': 'C00006', NADPH: 'C00005',
        FAD: 'C00016', FADH2: 'C01352',
        'ACETYL-COA': 'C00024', 'SUCCINYL-COA': 'C00091', 'COA-SH': 'C00010',
        SAM: 'C00019', SAH: 'C00021', PI: 'C00009', PPI: 'C00013',
        H2O: 'C00001', CO2: 'C00011', NH3: 'C00014',
      };
      return map[String(label || '').toUpperCase()] || null;
    }

    function buildTransporterInspector(container, tx) {
      const subs = Array.isArray(tx.subunits) ? tx.subunits : [];
      container.innerHTML = `
        <div class="insp-section">
          <div class="insp-grid-2">
            <label class="field-label">
              <span>Archetype</span>
              <select class="field-select" id="in-tx-arch">
                ${['abc_5sub', 'abc_fused', 'pts', 'mfs', 'unknown'].map((a) => `<option value="${a}" ${tx.archetype === a ? 'selected' : ''}>${a}</option>`).join('')}
              </select>
            </label>
            <label class="field-label">
              <span>Label side</span>
              <select class="field-select" id="in-tx-side">
                ${['left', 'right', 'top'].map((s) => `<option value="${s}" ${(tx.labelSide || 'left') === s ? 'selected' : ''}>${s}</option>`).join('')}
              </select>
            </label>
          </div>
          <label class="field-label">
            <span>Name</span>
            <input type="text" class="field-input" id="in-tx-label" value="${escapeHtml(tx.label || '')}">
          </label>
          <div class="insp-grid-2">
            <label class="field-label">
              <span>Locus</span>
              <input type="text" class="field-input" style="font-style:italic;" id="in-tx-locus" value="${escapeHtml(tx.locus || '')}">
            </label>
            <label class="field-label">
              <span>Position X</span>
              <input type="number" class="field-input" id="in-tx-x" value="${Math.round(tx.x || 300)}">
            </label>
          </div>
        </div>
        ${subs.length ? `
          <div class="insp-section">
            <div class="insp-heading">Subunits</div>
            <div class="stack-sm">
              ${subs.map((s, idx) => `
                <div class="insp-row" data-sub-idx="${idx}">
                  <input type="text" class="field-input sub-id" style="width:90px;height:26px;" value="${escapeHtml(s.id || '')}">
                  <input type="color" class="color-input sub-fill" value="${escapeHtml(s.fill || '#00A65F')}">
                  <input type="color" class="color-input sub-ink" value="${escapeHtml(s.textColor || '#000000')}">
                </div>
              `).join('')}
            </div>
          </div>
        ` : ''}
        <div class="insp-section">
          <button type="button" class="danger-btn" id="btn-delete-entity">Delete transporter</button>
        </div>
      `;

      const commit = (fn) => { pushUndo(); fn(); deps.render(); };
      container.querySelector('#in-tx-arch').addEventListener('change', (e) => {
        commit(() => { tx.archetype = e.target.value; renderInspector(); });
      });
      container.querySelector('#in-tx-side').addEventListener('change', (e) => {
        commit(() => { tx.labelSide = e.target.value; });
      });
      container.querySelector('#in-tx-label').addEventListener('change', (e) => {
        commit(() => { tx.label = e.target.value; });
      });
      container.querySelector('#in-tx-locus').addEventListener('change', (e) => {
        commit(() => { tx.locus = e.target.value; });
      });
      container.querySelector('#in-tx-x').addEventListener('change', (e) => {
        commit(() => { tx.x = Number(e.target.value) || 300; });
      });
      container.querySelectorAll('[data-sub-idx]').forEach((row) => {
        const idx = Number(row.getAttribute('data-sub-idx'));
        row.querySelector('.sub-id').addEventListener('change', (e) => {
          commit(() => { tx.subunits[idx].id = e.target.value; });
        });
        row.querySelector('.sub-fill').addEventListener('change', (e) => {
          commit(() => { tx.subunits[idx].fill = e.target.value; });
        });
        row.querySelector('.sub-ink').addEventListener('change', (e) => {
          commit(() => { tx.subunits[idx].textColor = e.target.value; });
        });
      });
      container.querySelector('#btn-delete-entity').addEventListener('click', deleteSelected);
    }

    function buildRegionInspector(container, reg) {
      container.innerHTML = `
        <div class="insp-section">
          <label class="field-label">
            <span>Title</span>
            <input type="text" class="field-input" id="in-reg-label" value="${escapeHtml(reg.label || '')}">
          </label>
          <div class="insp-row">
            <span class="field-label">Fill</span>
            <div class="swatch-row">
              <button type="button" class="swatch-btn" data-fill="#E9E9FC" style="background:#E9E9FC;" title="Lavender"></button>
              <button type="button" class="swatch-btn" data-fill="#E7F2EC" style="background:#E7F2EC;" title="Sage"></button>
              <button type="button" class="swatch-btn" data-fill="#FEF3C7" style="background:#FEF3C7;" title="Warm tint"></button>
              <input type="color" class="color-input" id="in-reg-fill" value="${escapeHtml(reg.fill || '#E9E9FC')}">
            </div>
          </div>
          <div class="insp-grid-2">
            <label class="field-label"><span>X</span><input type="number" class="field-input" id="in-reg-x" value="${Math.round(reg.x)}"></label>
            <label class="field-label"><span>Y</span><input type="number" class="field-input" id="in-reg-y" value="${Math.round(reg.y)}"></label>
            <label class="field-label"><span>Width</span><input type="number" class="field-input" id="in-reg-w" value="${Math.round(reg.w)}"></label>
            <label class="field-label"><span>Height</span><input type="number" class="field-input" id="in-reg-h" value="${Math.round(reg.h)}"></label>
          </div>
        </div>
        <div class="insp-section">
          <button type="button" class="danger-btn" id="btn-delete-entity">Delete region</button>
        </div>
      `;

      const commit = (fn) => { pushUndo(); fn(); deps.render(); };
      container.querySelector('#in-reg-label').addEventListener('change', (e) => {
        commit(() => { reg.label = e.target.value; });
      });
      container.querySelectorAll('.swatch-btn').forEach((btn) => {
        btn.addEventListener('click', () => {
          const fill = btn.getAttribute('data-fill');
          commit(() => { reg.fill = fill; container.querySelector('#in-reg-fill').value = fill; });
        });
      });
      container.querySelector('#in-reg-fill').addEventListener('change', (e) => {
        commit(() => { reg.fill = e.target.value; });
      });
      container.querySelector('#in-reg-x').addEventListener('change', (e) => commit(() => { reg.x = Number(e.target.value) || 0; }));
      container.querySelector('#in-reg-y').addEventListener('change', (e) => commit(() => { reg.y = Number(e.target.value) || 0; }));
      container.querySelector('#in-reg-w').addEventListener('change', (e) => commit(() => { reg.w = Math.max(40, Number(e.target.value) || 100); }));
      container.querySelector('#in-reg-h').addEventListener('change', (e) => commit(() => { reg.h = Math.max(30, Number(e.target.value) || 60); }));
      container.querySelector('#btn-delete-entity').addEventListener('click', deleteSelected);
    }

    function buildAnnotationInspector(container, ann) {
      container.innerHTML = `
        <div class="insp-section">
          <label class="field-label">
            <span>Text</span>
            <textarea class="field-textarea" id="in-ann-text" rows="3">${escapeHtml(ann.text || '')}</textarea>
          </label>
          <div class="insp-row">
            <span class="field-label">Color</span>
            <div class="swatch-row">
              <button type="button" class="swatch-btn" data-col="#F3352F" style="background:#F3352F;" title="De novo red"></button>
              <button type="button" class="swatch-btn" data-col="#00BCF2" style="background:#00BCF2;" title="Salvage cyan"></button>
              <button type="button" class="swatch-btn" data-col="#00A256" style="background:#00A256;" title="Metabolite green"></button>
              <button type="button" class="swatch-btn" data-col="#000000" style="background:#000000;" title="Black"></button>
              <input type="color" class="color-input" id="in-ann-color" value="${escapeHtml(ann.color || '#F3352F')}">
            </div>
          </div>
          <div class="insp-grid-3">
            <label class="field-label"><span>Size</span><input type="number" class="field-input" id="in-ann-size" value="${ann.fontSize || 15}"></label>
            <label class="field-label">
              <span>Weight</span>
              <select class="field-select" id="in-ann-weight">
                <option value="400" ${ann.fontWeight === '400' ? 'selected' : ''}>Regular</option>
                <option value="600" ${ann.fontWeight === '600' ? 'selected' : ''}>Semi</option>
                <option value="700" ${!ann.fontWeight || ann.fontWeight === '700' ? 'selected' : ''}>Bold</option>
              </select>
            </label>
            <label class="field-label">
              <span>Align</span>
              <select class="field-select" id="in-ann-align">
                <option value="left" ${!ann.align || ann.align === 'left' ? 'selected' : ''}>Left</option>
                <option value="center" ${ann.align === 'center' ? 'selected' : ''}>Center</option>
                <option value="right" ${ann.align === 'right' ? 'selected' : ''}>Right</option>
              </select>
            </label>
          </div>
        </div>
        <div class="insp-section">
          <button type="button" class="danger-btn" id="btn-delete-entity">Delete text</button>
        </div>
      `;

      const commit = (fn) => { pushUndo(); fn(); deps.render(); };
      container.querySelector('#in-ann-text').addEventListener('change', (e) => commit(() => { ann.text = e.target.value; }));
      container.querySelectorAll('.swatch-btn').forEach((btn) => {
        btn.addEventListener('click', () => {
          const c = btn.getAttribute('data-col');
          commit(() => { ann.color = c; container.querySelector('#in-ann-color').value = c; });
        });
      });
      container.querySelector('#in-ann-color').addEventListener('change', (e) => commit(() => { ann.color = e.target.value; }));
      container.querySelector('#in-ann-size').addEventListener('change', (e) => commit(() => { ann.fontSize = Math.max(8, Math.min(48, Number(e.target.value) || 14)); }));
      container.querySelector('#in-ann-weight').addEventListener('change', (e) => commit(() => { ann.fontWeight = e.target.value; }));
      container.querySelector('#in-ann-align').addEventListener('change', (e) => commit(() => { ann.align = e.target.value; }));
      container.querySelector('#btn-delete-entity').addEventListener('click', deleteSelected);
    }

    bindViewportEvents();

    return {
      pushUndo,
      clearHistory,
      undo,
      redo,
      fitToViewport,
      zoomAt,
      getView: () => ({ x: view.x, y: view.y, scale: view.scale }),
      applyTransform,
      getSelection,
      setSelection,
      deleteSelected,
      renderInspector,
      expandEdgeBranch,
      collapseEdgeBranch,
      toggleExpandAll,
    };
  }

  global.SpnEditor = { createEditor, formatBioHtml };
})(window);
