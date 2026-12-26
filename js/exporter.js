/**
 * exporter.js — Illustrator-native SVG 1.1, vector PDF, 600 DPI PNG,
 * and editable JSON import/export utilities.
 */
(function (global) {
  'use strict';

  const SVG_NS = 'http://www.w3.org/2000/svg';

  function slugify(str) {
    return String(str || 'pathway')
      .toLowerCase()
      .replace(/[^a-z0-9]+/g, '_')
      .replace(/^_+|_+$/g, '')
      .slice(0, 64) || 'pathway';
  }

  function triggerDownload(blob, filename) {
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    a.download = filename;
    document.body.appendChild(a);
    a.click();
    setTimeout(() => {
      a.remove();
      URL.revokeObjectURL(url);
    }, 300);
  }

  /**
   * Build a clean, standalone Illustrator-editable SVG 1.1 string with
   * editor_overlays completely stripped and zero rasterized elements.
   */
  function buildCleanSVGString(pathway, chemMap, options) {
    const tmp = document.createElementNS(SVG_NS, 'svg');
    const cleanOpts = Object.assign({}, options || {}, {
      isExport: true,
      selection: null,
      snapToGrid: false,
    });
    global.SpnRenderer.renderPathway(tmp, pathway, chemMap || {}, cleanOpts);

    // Explicitly strip editor_overlays layer from standalone export
    const ov = tmp.querySelector('#editor_overlays');
    if (ov) ov.remove();

    tmp.setAttribute('xmlns', SVG_NS);
    tmp.setAttribute('xmlns:xlink', 'http://www.w3.org/1999/xlink');
    tmp.setAttribute('version', '1.1');

    const serializer = new XMLSerializer();
    const raw = serializer.serializeToString(tmp);
    return `<?xml version="1.0" encoding="UTF-8"?>\n${raw}`;
  }

  function exportSVG(pathway, chemMap, options, onToast) {
    const svgStr = buildCleanSVGString(pathway, chemMap, options);
    const blob = new Blob([svgStr], { type: 'image/svg+xml;charset=utf-8' });
    const name = `${slugify(pathway.id || pathway.title)}.svg`;
    triggerDownload(blob, name);
    if (onToast) onToast(`Exported ${name}`);
    return svgStr;
  }

  async function exportPDF(pathway, chemMap, options, onToast) {
    const svgStr = buildCleanSVGString(pathway, chemMap, options);
    const width = (pathway.canvas && pathway.canvas.width) || 1100;
    const height = (pathway.canvas && pathway.canvas.height) || 760;
    const filename = `${slugify(pathway.id || pathway.title)}.pdf`;

    try {
      const resp = await fetch('/api/export-pdf', {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({ svg: svgStr, width, height, title: pathway.id || pathway.title || 'pathway' }),
      });
      if (resp.ok && (resp.headers.get('content-type') || '').includes('pdf')) {
        const blob = await resp.blob();
        triggerDownload(blob, filename);
        if (onToast) onToast(`Exported vector ${filename}`);
        return true;
      }
      // Server answered with error (e.g. Chrome missing or static 404)
      let msg = 'Using browser Print for PDF export';
      try {
        const data = await resp.json();
        if (data && data.error) msg = `${data.error} Opening Print dialog.`;
      } catch (_) { /* ignore */ }
      if (onToast) onToast(msg);
    } catch (_) {
      if (onToast) onToast('Static mode: opening browser Print dialog for PDF');
    }

    // Graceful print-stylesheet fallback (works identically on GitHub Pages)
    const printRoot = document.getElementById('print-root');
    if (printRoot) {
      printRoot.innerHTML = svgStr.replace(/^<\?xml[^>]*\?>\s*/, '');
      window.print();
      return false;
    }
    return false;
  }

  function exportPNG(pathway, chemMap, options, onToast) {
    return new Promise((resolve, reject) => {
      const svgStr = buildCleanSVGString(pathway, chemMap, options);
      const w = (pathway.canvas && pathway.canvas.width) || 1100;
      const h = (pathway.canvas && pathway.canvas.height) || 760;
      // 600 DPI relative to 96 CSS px/in = 6.25x scale (cap safely below max browser canvas dim)
      const desiredScale = 600 / 96;
      const maxDim = 12000;
      const scale = Math.min(desiredScale, maxDim / Math.max(w, h));
      const effectiveDpi = Math.round(scale * 96);

      const canvas = document.createElement('canvas');
      canvas.width = Math.round(w * scale);
      canvas.height = Math.round(h * scale);
      const ctx = canvas.getContext('2d');
      ctx.fillStyle = '#FFFFFF';
      ctx.fillRect(0, 0, canvas.width, canvas.height);

      const svgBlob = new Blob([svgStr], { type: 'image/svg+xml;charset=utf-8' });
      const url = URL.createObjectURL(svgBlob);
      const img = new Image();
      img.onload = () => {
        try {
          ctx.drawImage(img, 0, 0, canvas.width, canvas.height);
          URL.revokeObjectURL(url);
          canvas.toBlob((pngBlob) => {
            if (!pngBlob) {
              reject(new Error('PNG encoding failed'));
              return;
            }
            const name = `${slugify(pathway.id || pathway.title)}_${effectiveDpi}dpi.png`;
            triggerDownload(pngBlob, name);
            if (onToast) onToast(`Exported ${name} (${canvas.width}×${canvas.height} px)`);
            resolve(pngBlob);
          }, 'image/png');
        } catch (err) {
          URL.revokeObjectURL(url);
          if (onToast) onToast(`PNG export failed: ${err.message}`, true);
          reject(err);
        }
      };
      img.onerror = (err) => {
        URL.revokeObjectURL(url);
        if (onToast) onToast('Failed to rasterize SVG for PNG export', true);
        reject(err);
      };
      img.src = url;
    });
  }

  function saveJSON(pathway, onToast) {
    // Deep clone without transient UI state
    const clean = JSON.parse(JSON.stringify(pathway));
    const name = `${slugify(pathway.id || pathway.title)}.json`;
    const blob = new Blob([JSON.stringify(clean, null, 2)], { type: 'application/json;charset=utf-8' });
    triggerDownload(blob, name);
    if (onToast) onToast(`Saved ${name}`);
  }

  function loadJSONFile(file) {
    return new Promise((resolve, reject) => {
      const reader = new FileReader();
      reader.onload = () => {
        try {
          const parsed = JSON.parse(String(reader.result || ''));
          const pw = Array.isArray(parsed.pathways) ? parsed.pathways[0] : parsed;
          if (!pw || !pw.nodes || !pw.edges) {
            reject(new Error('JSON does not match the pathway document schema.'));
            return;
          }
          pw.canvas = pw.canvas || { width: 1100, height: 760, showMembrane: false };
          pw.regions = pw.regions || [];
          pw.transporters = pw.transporters || [];
          pw.annotations = pw.annotations || [];
          resolve(pw);
        } catch (err) {
          reject(err);
        }
      };
      reader.onerror = () => reject(new Error('Could not read file.'));
      reader.readAsText(file);
    });
  }

  global.SpnExporter = {
    buildCleanSVGString,
    exportSVG,
    exportPDF,
    exportPNG,
    saveJSON,
    loadJSONFile,
  };
})(window);
