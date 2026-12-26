/**
 * app.js — Main controller for Streptococcus pneumoniae D39 Pathway Studio (v2).
 * Coordinates resilient data loading, 7 biological chapters, Databases/Adjudications explorer,
 * unified multi-DB gene/reaction builder, BFS shortest-path tracer, and window.__spnApp hook.
 */
(function () {
  'use strict';

  const CHAPTER_ORDER = [
    'Core & Salvage Pathways',
    'Carbohydrate & Central Carbon',
    'Cell Envelope & Glycobiology (CAZy)',
    'Amino Acid Metabolism',
    'Lipids, FASII & Isoprenoids',
    'Nucleotides, Cofactors & Redox',
    'Membrane Transport (PTS & ABC)',
  ];

  const CURRENCY_CPDS = new Set([
    'C00001', 'C00002', 'C00003', 'C00004', 'C00005', 'C00006', 'C00007', 'C00008',
    'C00009', 'C00010', 'C00011', 'C00013', 'C00014', 'C00015', 'C00016', 'C00019',
    'C00020', 'C00021', 'C00027', 'C00028', 'C00030', 'C00035', 'C00044', 'C00055',
    'C00063', 'C00075', 'C00080', 'C00105', 'C00112', 'C00120', 'C00138', 'C00139',
    'C00144', 'C00288', 'C00342', 'C00343', 'C01352',
  ]);
  const CURRENCY_NAMES = new Set([
    'h2o', 'water', 'atp', 'adp', 'amp', 'nad+', 'nadh', 'nadp+', 'nadph',
    'o2', 'pi', 'ppi', 'orthophosphate', 'diphosphate', 'co2', 'nh3', 'h+',
    'coa', 'coa-sh', 'utp', 'udp', 'ump', 'ctp', 'cdp', 'cmp', 'gtp', 'gdp',
    'gmp', 'fad', 'fadh2', 'sam', 'sah', 'h2o2', 'hco3-',
  ]);

  const FALLBACK_TITLES = {
    fig_s13a: {
      title: 'Aspartate-Family Amino Acids (Lys, Met, Thr, Ile) & Salvage',
      subtitle: 'De novo acetyl-DAP + AmiACDEF & LysXY · Fig. S13A template',
      chapter: 'Core & Salvage Pathways',
    },
    fig_s13c: {
      title: 'Glutamate, Glutamine & Oligopeptide Salvage',
      subtitle: 'GdhA / GlnA + AmiACDEF & GlnPQ · Fig. S13C template',
      chapter: 'Core & Salvage Pathways',
    },
    pyruvate_acetate_acka: {
      title: 'Pyruvate Node, Fermentation & Acetate Kinase (AckA)',
      subtitle: 'SpxB, Ldh, PflB, Pdh, Pta–AckA ATP hub',
      chapter: 'Core & Salvage Pathways',
    },
    phospholipid_cdsa: {
      title: 'Membrane Glycerophospholipids & Cardiolipin (CdsA)',
      subtitle: 'PlsXYC, CdsA, PgsA, PgpB & Cls',
      chapter: 'Core & Salvage Pathways',
    },
    central_glycolysis_ppp: {
      title: 'Glycolysis (EMP) & Pentose Phosphate Pathway',
      subtitle: 'Glucose to pyruvate, NADPH & PRPP',
      chapter: 'Core & Salvage Pathways',
    },
  };

  const state = {
    pathway: null,
    pathwayId: null,
    featuredPathways: [],
    cazyPathways: [],
    keggPathways: [],
    allPathways: [],
    chemMap: {},
    genesMap: {},
    reactionsMap: {},
    cazyData: null,
    reconciliationData: null,
    compoundNameIndex: {},
    compoundIdToName: {},
    cofactorMode: 'minimal',
    fullCofactorStructures: false,
    showCazyBadges: false,
    snapToGrid: false,
    localServer: { available: false, pdf: false, rdkit: false },
    missingFiles: [],
    insertCounter: 0,
    activeDbView: 'adjudications',
  };

  let editor = null;

  const dom = {
    svgEl: document.getElementById('pathway-svg'),
    viewportEl: document.getElementById('canvas-viewport'),
    sheetEl: document.getElementById('canvas-sheet'),
    drawerEl: document.getElementById('drawer-left'),
    inspectorEl: document.getElementById('inspector-right'),
    inspectorTitleEl: document.getElementById('inspector-title'),
    inspectorBodyEl: document.getElementById('inspector-body'),
    mobileBackdrop: document.getElementById('mobile-backdrop'),
    activeName: document.getElementById('active-pathway-name'),
    statusSummary: document.getElementById('status-summary'),
    toastStack: document.getElementById('toast-stack'),
    btnUndo: document.getElementById('btn-undo'),
    btnRedo: document.getElementById('btn-redo'),
    btnCofactorDetail: document.getElementById('btn-cofactor-detail'),
    btnCazy: document.getElementById('btn-toggle-cazy'),
    btnExpand: document.getElementById('btn-toggle-expand'),
    btnMembrane: document.getElementById('btn-toggle-membrane'),
    btnSnap: document.getElementById('btn-toggle-snap'),
    exportMenuBtn: document.getElementById('btn-export-menu'),
    exportDropdown: document.getElementById('export-dropdown'),
    loadJsonInput: document.getElementById('input-load-json'),
  };

  function deepClone(obj) { return JSON.parse(JSON.stringify(obj)); }

  function escapeHtml(str) {
    return String(str ?? '')
      .replace(/&/g, '&amp;')
      .replace(/</g, '&lt;')
      .replace(/>/g, '&gt;')
      .replace(/"/g, '&quot;');
  }

  function formatBioHtml(str, linkify = false) {
    if (globalThis.SpnEditor && typeof globalThis.SpnEditor.formatBioHtml === 'function') {
      return globalThis.SpnEditor.formatBioHtml(str, linkify);
    }
    return escapeHtml(str);
  }

  function cleanDisplayTitle(pw) {
    const fb = FALLBACK_TITLES[pw.id];
    let t = String(pw.title || pw.shortTitle || pw.id || 'Pathway');
    if (fb && (/^Fig\.\s*S13/i.test(t) || /\(Fig\.\s*S13/i.test(t) || /…|\.\.\./.test(t))) {
      t = fb.title;
    }
    // Strip accidental leading "Fig. S13A · ", "CAZy · ", or trailing "(spd00xxx)"
    t = t
      .replace(/^Fig\.\s*S13[A-Z]?\s*[·:—-]\s*/i, '')
      .replace(/^CAZy\s*[·:—-]\s*/i, '')
      .replace(/\s*\(Fig\.\s*S13[A-Z]?\)\s*$/i, '')
      .replace(/\s*\(spd\d{5}\)\s*$/i, '')
      .replace(/…+$/g, '')
      .trim();
    return t || pw.id;
  }

  function inferChapter(pw) {
    if (pw.chapter && CHAPTER_ORDER.includes(pw.chapter)) return pw.chapter;
    const fb = FALLBACK_TITLES[pw.id];
    if (fb) return fb.chapter;
    if (pw.category === 'featured') return 'Core & Salvage Pathways';
    if (pw.category === 'cazy') return 'Cell Envelope & Glycobiology (CAZy)';
    const s = `${pw.id || ''} ${pw.title || ''}`.toLowerCase();
    if (/pts|abc|transport|import|permease|efflux/.test(s)) return 'Membrane Transport (PTS & ABC)';
    if (/glycan|cps|capsule|peptidoglycan|teichoic|murein|mucin|lta|wta|lipoglycan/.test(s)) return 'Cell Envelope & Glycobiology (CAZy)';
    if (/fatty|lipid|glycerolipid|phospholipid|mevalonate|terpenoid|isoprenoid|undecaprenyl|fasii|cardiolipin|sterol/.test(s)) return 'Lipids, FASII & Isoprenoids';
    if (/glycoly|pentose|pyruvate|fructose|galactose|starch|sucrose|sugar|glucon|propanoate|butanoate|citrate|glyoxyl|malate|lactate|inulin|amino sugar|hexose/.test(s)) return 'Carbohydrate & Central Carbon';
    if (/purine|pyrimidine|nucleotide|thiamin|riboflavin|folate|nicotinate|nad|vitamin|pantothen|biotin|porphyrin|redox|peroxide|atpase|glutathione|one carbon|lipoic|b6/.test(s)) return 'Nucleotides, Cofactors & Redox';
    if (/amino|alanine|aspartate|glutamate|glycine|serine|threonine|cysteine|methionine|valine|leucine|isoleucine|lysine|arginine|proline|histidine|phenylalanine|tyrosine|tryptophan|beta-alanine|selenocompound/.test(s)) return 'Amino Acid Metabolism';
    return 'Carbohydrate & Central Carbon';
  }

  function inferSubtitle(pw) {
    let sub = pw.subtitle || (FALLBACK_TITLES[pw.id] ? FALLBACK_TITLES[pw.id].subtitle : '');
    if (sub) {
      sub = String(sub).replace(/\bKEGG D39 pathway\s+spd\d{5}\s*·\s*/i, '').replace(/\bspd\d{5}\b/gi, '').replace(/\s{2,}/g, ' ').trim();
      sub = sub.replace(/\b1 reactions\b/i, '1 reaction').replace(/\b1 steps\b/i, '1 step');
      if (sub) return sub;
    }
    const nNodes = (pw.nodes || []).length;
    const nEdges = (pw.edges || []).length;
    return `${nNodes} metabolite${nNodes === 1 ? '' : 's'} · ${nEdges} step${nEdges === 1 ? '' : 's'}`;
  }

  function showToast(msg, isError) {
    const t = document.createElement('div');
    t.className = isError ? 'toast is-error' : 'toast';
    t.textContent = msg;
    dom.toastStack.appendChild(t);
    setTimeout(() => {
      t.style.opacity = '0';
      t.style.transition = 'opacity 180ms ease';
      setTimeout(() => t.remove(), 200);
    }, isError ? 4200 : 2400);
  }

  function render() {
    if (!state.pathway) return;
    globalThis.SpnRenderer.renderPathway(dom.svgEl, state.pathway, state.chemMap, {
      cofactorMode: state.cofactorMode,
      fullCofactorStructures: state.fullCofactorStructures,
      showCazyBadges: state.showCazyBadges,
      snapToGrid: state.snapToGrid,
      selection: editor ? editor.getSelection() : null,
      isExport: false,
    });
    updateStatusPill();
    syncToolbarButtons();
  }

  function updateStatusPill() {
    const pw = state.pathway;
    if (!pw) return;
    const nNodes = (pw.nodes || []).length;
    const nEdges = (pw.edges || []).length;
    const modeLabel = state.cofactorMode === 'minimal' ? 'Minimal'
      : state.cofactorMode === 'curved' ? 'Curved cofactors'
      : (state.fullCofactorStructures ? 'Full cofactor structures' : 'Compact cofactor structures');
    dom.statusSummary.textContent = `${modeLabel} · ${nNodes} metabolites · ${nEdges} steps`;
  }

  function syncToolbarButtons() {
    const pw = state.pathway;
    if (!pw) return;
    dom.btnMembrane.setAttribute('aria-pressed', Boolean(pw.canvas && pw.canvas.showMembrane) ? 'true' : 'false');
    dom.btnCazy.setAttribute('aria-pressed', state.showCazyBadges ? 'true' : 'false');
    dom.btnSnap.setAttribute('aria-pressed', state.snapToGrid ? 'true' : 'false');
    const hasExpanded = Boolean(pw._expandedBranches && Object.keys(pw._expandedBranches).length > 0);
    dom.btnExpand.setAttribute('aria-pressed', hasExpanded ? 'true' : 'false');
    dom.btnExpand.textContent = hasExpanded ? 'Collapse' : 'Steps';
    dom.btnCofactorDetail.classList.toggle('is-hidden', state.cofactorMode !== 'structures');
    dom.btnCofactorDetail.setAttribute('aria-pressed', state.fullCofactorStructures ? 'true' : 'false');
    dom.btnCofactorDetail.textContent = state.fullCofactorStructures ? 'Full atom' : 'Compact';
  }

  function syncMobileBackdrop() {
    const isNarrow = window.innerWidth <= 900;
    const drawerOpen = !dom.drawerEl.classList.contains('is-collapsed');
    const inspOpen = !dom.inspectorEl.hidden;
    dom.mobileBackdrop.hidden = !(isNarrow && (drawerOpen || inspOpen));
  }

  function getExportOptions() {
    return {
      cofactorMode: state.cofactorMode,
      fullCofactorStructures: state.fullCofactorStructures,
      showCazyBadges: state.showCazyBadges,
    };
  }

  /* ---------- Data Loading ---------- */
  async function fetchJsonOptional(url) {
    try {
      const resp = await fetch(url, { cache: 'no-cache' });
      if (!resp.ok) { state.missingFiles.push(url); return null; }
      return await resp.json();
    } catch (_) {
      state.missingFiles.push(url);
      return null;
    }
  }

  async function detectLocalServer() {
    try {
      const resp = await fetch('/api/health', { cache: 'no-store' });
      if (!resp.ok) return;
      const data = await resp.json();
      if (data && data.ok) {
        state.localServer = { available: true, pdf: Boolean(data.pdf), rdkit: Boolean(data.rdkit) };
      }
    } catch (_) { /* static mode */ }
  }

  function extractPathwaysList(raw) {
    if (!raw) return [];
    if (Array.isArray(raw)) return raw;
    if (Array.isArray(raw.pathways)) return raw.pathways;
    return [];
  }

  function buildCompoundIndexes() {
    const nameToId = {}, idToName = {};
    for (const [id, entry] of Object.entries(state.chemMap || {})) {
      if (!entry || !entry.name) continue;
      idToName[id] = entry.name;
      nameToId[entry.name.toLowerCase()] = id;
      if (entry.short_label) nameToId[entry.short_label.toLowerCase()] = id;
    }
    for (const rxn of Object.values(state.reactionsMap || {})) {
      for (const s of [...(rxn.main_substrates || []), ...(rxn.main_products || [])]) {
        if (s && s.id && s.name) {
          if (!idToName[s.id]) idToName[s.id] = s.name;
          if (!nameToId[s.name.toLowerCase()]) nameToId[s.name.toLowerCase()] = s.id;
        }
      }
    }
    state.compoundNameIndex = nameToId;
    state.compoundIdToName = idToName;

    const dl = document.getElementById('compound-datalist');
    if (dl) {
      const entries = Object.entries(idToName)
        .filter(([id]) => !CURRENCY_CPDS.has(id))
        .sort((a, b) => a[1].localeCompare(b[1]))
        .slice(0, 700);
      dl.innerHTML = entries.map(([id, nm]) => `<option value="${escapeHtml(nm)}">${escapeHtml(id)}</option>`).join('');
    }
  }

  async function loadAllData() {
    detectLocalServer();
    let featured, glycan, atlas, chem, genes, cazy, rxns, recon;
    if (globalThis.SpnGate && typeof globalThis.SpnGate.unlockStudio === 'function') {
      const bundle = await globalThis.SpnGate.unlockStudio();
      if (bundle) {
        ({ featured, glycan, atlas, chem, genes, cazy, rxns, recon } = bundle);
      }
    }
    if (!featured) {
      [featured, glycan, atlas, chem, genes, cazy, rxns, recon] = await Promise.all([
        fetchJsonOptional('data/presets_featured.json'),
        fetchJsonOptional('data/d39_glycan_pathways.json'),
        fetchJsonOptional('data/atlas_pathways.json'),
        fetchJsonOptional('data/chem_structures.json'),
        fetchJsonOptional('data/d39_genes.json'),
        fetchJsonOptional('data/d39_cazy.json'),
        fetchJsonOptional('data/d39_reactions.json'),
        fetchJsonOptional('data/d39_db_reconciliation.json'),
      ]);
    }

    state.featuredPathways = extractPathwaysList(featured);
    state.cazyPathways = extractPathwaysList(glycan);
    state.keggPathways = extractPathwaysList(atlas);
    state.allPathways = [...state.featuredPathways, ...state.cazyPathways, ...state.keggPathways];
    state.chemMap = chem || {};
    state.genesMap = genes || {};
    state.cazyData = cazy || null;
    state.reactionsMap = rxns || {};
    state.reconciliationData = recon || null;

    buildCompoundIndexes();
    renderPathwayChapters();
    renderDatabaseSummary();
    renderAdjudications();
    renderDbReactions();
    renderCazyCatalog();
    renderDataStatus();

    const initial = state.featuredPathways.find((p) => p.id === 'fig_s13a')
      || state.allPathways[0]
      || makeBlankPathway('Blank pathway');
    loadPathway(initial, false);
  }

  function renderDataStatus() {
    const note = document.getElementById('data-status-note');
    if (!note) return;
    const nPw = state.allPathways.length;
    const nG = Object.keys(state.genesMap).length;
    const nR = Object.keys(state.reactionsMap).length;
    const nC = Object.keys(state.chemMap).length;
    note.textContent = `${nPw} pathways · ${nG} genes · ${nR} reactions · ${nC} structures`;
  }

  function loadPathway(pwObj, pushToast = true) {
    if (!pwObj) return;
    state.pathway = deepClone(pwObj);
    state.pathway.canvas = state.pathway.canvas || { width: 1100, height: 760, showMembrane: false };
    state.pathway.regions = state.pathway.regions || [];
    state.pathway.transporters = state.pathway.transporters || [];
    state.pathway.nodes = state.pathway.nodes || [];
    state.pathway.edges = state.pathway.edges || [];
    state.pathway.annotations = state.pathway.annotations || [];
    state.pathwayId = state.pathway.id;
    state.insertCounter = 0;

    dom.activeName.textContent = cleanDisplayTitle(state.pathway);
    editor.clearHistory();
    editor.setSelection(null);
    render();
    requestAnimationFrame(() => editor.fitToViewport(28));
    highlightActiveAtlasItem();
    if (window.innerWidth <= 900) {
      dom.drawerEl.classList.add('is-collapsed');
      syncMobileBackdrop();
    }
    if (pushToast) showToast(`Loaded ${cleanDisplayTitle(state.pathway)}`);
  }

  function highlightActiveAtlasItem() {
    document.querySelectorAll('.pathway-item').forEach((btn) => {
      btn.classList.toggle('is-active', btn.getAttribute('data-pw-id') === state.pathwayId);
    });
  }

  /* ---------- Tab 1: 7 Collapsible Biological Chapters ---------- */
  function renderPathwayChapters(filterText = '') {
    const container = document.getElementById('pathways-chapters');
    if (!container) return;
    const q = filterText.trim().toLowerCase();

    const groups = new Map();
    for (const ch of CHAPTER_ORDER) groups.set(ch, []);

    for (const pw of state.allPathways) {
      const displayTitle = cleanDisplayTitle(pw);
      const sub = inferSubtitle(pw);
      if (q) {
        const enzText = (pw.edges || []).flatMap((e) => (e.enzymes || []).map((z) => `${z.protein || ''} ${z.locus || ''}`)).join(' ');
        const hay = `${pw.id || ''} ${displayTitle} ${sub} ${pw.description || ''} ${enzText}`.toLowerCase();
        if (!hay.includes(q)) continue;
      }
      const ch = inferChapter(pw);
      if (!groups.has(ch)) groups.set(ch, []);
      groups.get(ch).push({ pw, displayTitle, sub });
    }

    const html = [];
    let chIdx = 0;
    for (const [chName, items] of groups.entries()) {
      if (!items.length) continue;
      const openAttr = (q || chIdx < 3) ? ' open' : '';
      html.push(`
        <details class="chapter-block"${openAttr}>
          <summary class="chapter-summary">
            <span class="chapter-summary-left">${escapeHtml(chName)}</span>
            <span class="count-pill">${items.length}</span>
          </summary>
          <div class="chapter-items">
            ${items.map(({ pw, displayTitle, sub }) => `
              <button type="button" class="pathway-item ${pw.id === state.pathwayId ? 'is-active' : ''}" data-pw-id="${escapeHtml(pw.id)}">
                <span class="pathway-item-title">${escapeHtml(displayTitle)}</span>
                <span class="pathway-item-sub">${escapeHtml(sub)}</span>
              </button>
            `).join('')}
          </div>
        </details>
      `);
      chIdx++;
    }

    container.innerHTML = html.join('') || '<div class="muted-note" style="padding:8px 2px;">No matching pathways.</div>';
    container.querySelectorAll('.pathway-item').forEach((btn) => {
      btn.addEventListener('click', () => {
        const id = btn.getAttribute('data-pw-id');
        const found = state.allPathways.find((p) => p.id === id);
        if (found) loadPathway(found, false);
      });
    });
  }

  /* ---------- Tab 2: Multi-Database & Literature Reconciliation ---------- */
  function renderDatabaseSummary() {
    const grid = document.getElementById('db-summary-grid');
    if (!grid) return;
    const rec = state.reconciliationData;
    const counts = (rec && (rec.database_counts || rec.counts || rec.summary)) || null;
    const rxnTotal = Object.keys(state.reactionsMap).length;
    const cazyTotal = state.cazyData && Array.isArray(state.cazyData.enzymes) ? state.cazyData.enzymes.length : 0;

    // Derive counts gracefully from either reconciliation file or live reaction database tags
    const tallyFromRxns = (tag) => Object.values(state.reactionsMap).filter((r) => (r.databases || [r.source || '']).some((d) => String(d).toLowerCase().includes(tag))).length;

    const rows = [
      ['Unified', (counts && counts.unified_reactions) || rxnTotal],
      ['KEGG', (counts && counts.KEGG) || tallyFromRxns('kegg')],
      ['Rhea / UniProt', (counts && (counts.Rhea || counts.rhea_uniprot)) || tallyFromRxns('rhea')],
      ['iDS372', (counts && counts.iDS372) || tallyFromRxns('ids372')],
      ['ModelSEED', (counts && counts.ModelSEED) || tallyFromRxns('modelseed')],
      ['MetaCyc / BiGG', (counts && (counts.MetaCyc || counts.BiGG)) || tallyFromRxns('metacyc')],
      ['D39V (SPV)', (counts && (counts.PneumoBrowse || counts.d39v)) || Object.values(state.genesMap).filter((g) => g.d39v_locus).length],
      ['CAZy', (counts && counts.CAZy) || cazyTotal],
    ];
    grid.innerHTML = rows.map(([k, v]) => `
      <div class="db-stat">
        <span class="db-stat-name">${escapeHtml(k)}</span>
        <span class="db-stat-val">${escapeHtml(v)}</span>
      </div>
    `).join('');
  }

  function renderAdjudications() {
    const el = document.getElementById('list-adjudications');
    if (!el) return;
    const rec = state.reconciliationData;
    const list = rec && (rec.literature_adjudications || rec.adjudications || rec.conflicts) || [];
    const q = (document.getElementById('db-search').value || '').trim().toLowerCase();

    if (!list.length) {
      el.innerHTML = '<div class="muted-note">Multi-database literature adjudications will appear here once <code>data/d39_db_reconciliation.json</code> is generated.</div>';
      return;
    }

    const filtered = list.filter((a) => {
      if (!q) return true;
      const hay = JSON.stringify(a).toLowerCase();
      return hay.includes(q);
    });

    const htmlJoin = filtered.map((a) => {
      const title = a.topic || a.title || a.id || 'Adjudication';
      const verdict = a.verdict || a.resolution || a.summary || a.note || '';
      const refs = Array.isArray(a.references || a.citations) ? (a.references || a.citations) : [];
      const linkHtml = [];
      if (a.pmid) linkHtml.push(`<a class="ref-link" href="https://pubmed.ncbi.nlm.nih.gov/${escapeHtml(a.pmid)}/" target="_blank" rel="noopener">PMID:${escapeHtml(a.pmid)}</a>`);
      if (a.doi) linkHtml.push(`<a class="ref-link" href="https://doi.org/${escapeHtml(a.doi)}" target="_blank" rel="noopener">DOI</a>`);
      for (const rf of refs.slice(0, 4)) {
        if (rf.pmid) linkHtml.push(`<a class="ref-link" href="https://pubmed.ncbi.nlm.nih.gov/${escapeHtml(rf.pmid)}/" target="_blank" rel="noopener">PMID:${escapeHtml(rf.pmid)}</a>`);
        else if (rf.doi) linkHtml.push(`<a class="ref-link" href="https://doi.org/${escapeHtml(rf.doi)}" target="_blank" rel="noopener">${escapeHtml(rf.label || 'DOI')}</a>`);
      }
      const badge = a.status || a.category || '';
      return `
        <div class="adj-card">
          <div class="catalog-card-top">
            <span class="adj-title">${formatBioHtml(title)}</span>
            ${badge ? `<span class="catalog-chip">${escapeHtml(badge.replace(/_/g, ' '))}</span>` : ''}
          </div>
          <div class="adj-verdict">${formatBioHtml(verdict, true)}</div>
          ${linkHtml.length ? `<div class="adj-links">${linkHtml.join('')}</div>` : ''}
        </div>
      `;
    }).join('');

    const rejected = rec && (Array.isArray(rec.rejected_spurious_kegg_assignments) && rec.rejected_spurious_kegg_assignments.length
      ? rec.rejected_spurious_kegg_assignments
      : (Array.isArray(rec.rejected_kegg_artifacts) ? rec.rejected_kegg_artifacts : [])) || [];
    const filtRej = rejected.filter((rj) => !q || JSON.stringify(rj).toLowerCase().includes(q));
    const rejHtml = filtRej.length ? `
      <div class="section-heading" style="margin:10px 0 4px;">Rejected KEGG Artifacts (${filtRej.length})</div>
      ${filtRej.map((rj) => `
        <div class="adj-card">
          <div class="catalog-card-top">
            <span class="adj-title">${formatBioHtml(rj.kegg_title || rj.title || rj.kegg_id)}</span>
            <span class="catalog-chip is-pseudo">${escapeHtml(rj.kegg_id)}</span>
          </div>
          <div class="adj-verdict">${formatBioHtml(rj.authentic_d39_role || rj.reason_listed_by_kegg || rj.reason || '', true)}</div>
          <div class="adj-links">
            ${rj.pmid ? `<a class="ref-link" href="https://pubmed.ncbi.nlm.nih.gov/${escapeHtml(rj.pmid)}/" target="_blank" rel="noopener">PMID:${escapeHtml(rj.pmid)}</a>` : ''}
            ${rj.doi ? `<a class="ref-link" href="https://doi.org/${escapeHtml(rj.doi)}" target="_blank" rel="noopener">DOI</a>` : ''}
          </div>
        </div>
      `).join('')}
    ` : '';

    el.innerHTML = (htmlJoin || '') + rejHtml || '<div class="muted-note">No adjudications match your search.</div>';
  }

  function renderDbReactions() {
    const el = document.getElementById('list-db-reactions');
    const countEl = document.getElementById('db-rxn-count');
    if (!el) return;
    const q = (document.getElementById('db-search').value || '').trim().toLowerCase();
    const src = (document.getElementById('db-filter-source').value || '').trim().toLowerCase();
    const status = (document.getElementById('db-filter-status').value || '').trim().toLowerCase();

    const filtered = Object.values(state.reactionsMap).filter((r) => {
      if (src) {
        const dbs = (r.databases || [r.source || '']).map((d) => String(d).toLowerCase());
        if (!dbs.some((d) => d.includes(src))) return false;
      }
      if (status && String(r.consensus_status || '').toLowerCase() !== status) return false;
      if (q) {
        const hay = `${r.id || ''} ${r.name || ''} ${(r.ec || []).join(' ')} ${(r.genes || []).join(' ')} ${r.equation_text || ''} ${JSON.stringify(r.xrefs || {})}`.toLowerCase();
        if (!hay.includes(q)) return false;
      }
      return true;
    });

    if (countEl) countEl.textContent = `${filtered.length} reaction${filtered.length === 1 ? '' : 's'}${filtered.length > 60 ? ' (showing first 60)' : ''}`;
    el.innerHTML = filtered.slice(0, 60).map((r) => {
      const dbs = Array.isArray(r.databases) && r.databases.length ? r.databases : [r.source || 'KEGG'];
      return `
        <div class="catalog-card">
          <div class="catalog-card-top">
            <span class="catalog-card-name">${formatBioHtml(r.name || r.id)}</span>
            <span class="catalog-chip">${escapeHtml(r.id)}</span>
          </div>
          <div class="catalog-card-desc">${formatBioHtml(r.equation_text || '')}</div>
          <div class="db-pill-row">${dbs.slice(0, 5).map((d) => `<span class="db-pill">${escapeHtml(d)}</span>`).join('')}</div>
          <div class="catalog-card-actions">
            <button type="button" class="mini-btn" data-db-add-rxn="${escapeHtml(r.id)}">Add reaction</button>
          </div>
        </div>
      `;
    }).join('') || '<div class="muted-note">No reactions match this filter.</div>';

    el.querySelectorAll('[data-db-add-rxn]').forEach((btn) => {
      btn.addEventListener('click', () => addReactionToCanvas(state.reactionsMap[btn.getAttribute('data-db-add-rxn')], null));
    });
  }

  function renderCazyCatalog() {
    const container = document.getElementById('list-cazy-catalog');
    const countEl = document.getElementById('cazy-enzyme-count');
    if (!container) return;
    const enzymes = state.cazyData && Array.isArray(state.cazyData.enzymes) ? state.cazyData.enzymes : [];
    const q = (document.getElementById('db-search').value || '').trim().toLowerCase();
    const cls = (document.getElementById('cazy-class-filter').value || '').trim().toUpperCase();
    const mech = (document.getElementById('cazy-mech-filter').value || '').trim().toLowerCase();

    const filtered = enzymes.filter((enz) => {
      const fams = Array.isArray(enz.families) ? enz.families : [];
      if (cls && !fams.some((f) => String(f.class || '').toUpperCase() === cls)) return false;
      if (mech && !fams.some((f) => String(f.mechanism || '').toLowerCase().includes(mech))) return false;
      if (q) {
        const hay = `${enz.locus || ''} ${enz.gene || ''} ${enz.display_protein || ''} ${enz.substrate_class || ''} ${enz.notes || ''} ${fams.map((f) => `${f.family} ${f.mechanism}`).join(' ')}`.toLowerCase();
        if (!hay.includes(q)) return false;
      }
      return true;
    });

    if (countEl) countEl.textContent = `${filtered.length} CAZyme${filtered.length === 1 ? '' : 's'}`;
    if (!enzymes.length) { container.innerHTML = '<div class="muted-note">CAZy catalog loading…</div>'; return; }
    container.innerHTML = filtered.slice(0, 80).map((enz) => {
      const fams = (enz.families || []).map((f) => `${f.family}${f.mechanism ? ` · ${f.mechanism.slice(0, 3)}` : ''}`).join(', ');
      const pseudoBadge = enz.pseudogene ? '<span class="catalog-chip is-pseudo">pseudogene</span>' : '';
      return `
        <div class="catalog-card">
          <div class="catalog-card-top">
            <span class="catalog-card-name">${formatBioHtml(enz.display_protein || enz.gene || enz.locus)} <span class="catalog-locus">(<em>${escapeHtml(enz.locus)}</em>)</span></span>
            ${pseudoBadge || `<span class="catalog-chip">${escapeHtml(fams || 'CAZy')}</span>`}
          </div>
          <div class="catalog-card-desc">${formatBioHtml(enz.donor && enz.product ? `${enz.donor} → ${enz.product}` : (enz.substrate_class || enz.notes || ''))}</div>
          <div class="catalog-card-actions">
            <button type="button" class="mini-btn" data-add-cazy="${escapeHtml(enz.locus)}">Add reaction</button>
          </div>
        </div>
      `;
    }).join('') || '<div class="muted-note">No CAZymes match this filter.</div>';

    container.querySelectorAll('[data-add-cazy]').forEach((btn) => {
      btn.addEventListener('click', () => {
        const enz = enzymes.find((e) => e.locus === btn.getAttribute('data-add-cazy'));
        if (enz) addCazyEnzymeToCanvas(enz);
      });
    });
  }

  /* ---------- Tab 3: Unified Gene / Reaction Search & Builder ---------- */
  function renderBuildSearch(queryText) {
    const meta = document.getElementById('build-search-meta');
    const resultsEl = document.getElementById('build-search-results');
    const q = String(queryText || '').trim().toLowerCase();
    if (!q) {
      meta.textContent = `Search ${Object.keys(state.genesMap).length} D39 genes (spd_, SPV_, spr), ${Object.keys(state.reactionsMap).length} reactions, EC, or CAZy.`;
      resultsEl.innerHTML = '';
      return;
    }

    const geneHits = [];
    for (const g of Object.values(state.genesMap)) {
      const cazyStr = (g.cazy || []).map((c) => c.family || '').join(' ');
      const hay = `${g.locus || ''} ${g.d39v_locus || ''} ${g.r6_locus || ''} ${g.gene || ''} ${g.curated_symbol || ''} ${g.display_protein || ''} ${g.product || ''} ${(g.ec || []).join(' ')} ${cazyStr}`.toLowerCase();
      if (hay.includes(q)) { geneHits.push(g); if (geneHits.length >= 25) break; }
    }

    const rxnHits = [];
    for (const r of Object.values(state.reactionsMap)) {
      const hay = `${r.id || ''} ${r.name || ''} ${(r.ec || []).join(' ')} ${r.cazy_family || ''} ${r.equation_text || ''} ${(r.genes || []).join(' ')} ${JSON.stringify(r.xrefs || {})}`.toLowerCase();
      if (hay.includes(q)) { rxnHits.push(r); if (rxnHits.length >= 20) break; }
    }

    meta.textContent = `${geneHits.length} gene match${geneHits.length === 1 ? '' : 'es'} · ${rxnHits.length} reaction match${rxnHits.length === 1 ? '' : 'es'}`;

    const cards = [];
    for (const g of geneHits) {
      const rxnId = (g.reactions || [])[0] || null;
      const rxn = rxnId ? state.reactionsMap[rxnId] : null;
      const chip = (g.cazy && g.cazy[0]) ? g.cazy[0].family : ((g.ec && g.ec[0]) ? `EC ${g.ec[0]}` : (g.compartment || 'gene'));
      const aliases = [g.d39v_locus, g.r6_locus].filter(Boolean).join(' · ');
      cards.push(`
        <div class="catalog-card">
          <div class="catalog-card-top">
            <span class="catalog-card-name">${formatBioHtml(g.display_protein || g.curated_symbol || g.gene || g.locus)} <span class="catalog-locus">(<em>${escapeHtml(g.locus)}</em>)</span></span>
            <span class="catalog-chip">${escapeHtml(chip)}</span>
          </div>
          <div class="catalog-card-desc">${formatBioHtml(rxn ? rxn.equation_text : (g.product || ''))}${aliases ? ` · <em>${escapeHtml(aliases)}</em>` : ''}</div>
          <div class="catalog-card-actions">
            <button type="button" class="mini-btn" data-add-gene="${escapeHtml(g.locus)}" data-rxn-id="${escapeHtml(rxnId || '')}">Add reaction</button>
          </div>
        </div>
      `);
    }
    for (const r of rxnHits.slice(0, 12)) {
      if (geneHits.some((g) => (g.reactions || []).includes(r.id))) continue;
      cards.push(`
        <div class="catalog-card">
          <div class="catalog-card-top">
            <span class="catalog-card-name">${formatBioHtml(r.name || r.id)}</span>
            <span class="catalog-chip">${escapeHtml(r.id)}</span>
          </div>
          <div class="catalog-card-desc">${formatBioHtml(r.equation_text || '')}</div>
          <div class="catalog-card-actions">
            <button type="button" class="mini-btn" data-add-rxn="${escapeHtml(r.id)}">Add reaction</button>
          </div>
        </div>
      `);
    }

    resultsEl.innerHTML = cards.join('') || '<div class="muted-note">No matches found in unified D39 catalog.</div>';
    resultsEl.querySelectorAll('[data-add-gene]').forEach((btn) => {
      btn.addEventListener('click', () => addGeneReactionToCanvas(btn.getAttribute('data-add-gene'), btn.getAttribute('data-rxn-id') || null));
    });
    resultsEl.querySelectorAll('[data-add-rxn]').forEach((btn) => {
      btn.addEventListener('click', () => addReactionToCanvas(state.reactionsMap[btn.getAttribute('data-add-rxn')], null));
    });
  }

  function nextInsertOrigin(forDisconnectedReaction = false) {
    const pw = state.pathway;
    const minY = pw.canvas.showMembrane ? 305 : 175;
    if (forDisconnectedReaction) {
      const hasNodes = Array.isArray(pw.nodes) && pw.nodes.length > 0;
      const y = hasNodes ? Math.max(...pw.nodes.map((n) => n.y || 0)) + 150 : minY;
      if (y + 110 > (pw.canvas.height || 760)) pw.canvas.height = Math.round(y + 120);
      state.insertCounter += 1;
      return { x: 240, y: Math.round(y) };
    }
    const baseX = Math.min((pw.canvas.width || 1100) - 320, 240 + (state.insertCounter % 3) * 160);
    const baseY = Math.min((pw.canvas.height || 760) - 140, minY + Math.floor(state.insertCounter / 3) * 150);
    state.insertCounter += 1;
    return { x: baseX, y: baseY };
  }

  function uid(prefix) {
    return `${prefix}_${Date.now().toString(36)}_${Math.random().toString(36).slice(2, 6)}`;
  }

  function addGeneReactionToCanvas(locus, rxnId) {
    const gene = state.genesMap[locus];
    if (!gene) return;
    const rxn = rxnId ? state.reactionsMap[rxnId] : ((gene.reactions || []).map((id) => state.reactionsMap[id]).find(Boolean) || null);
    addReactionToCanvas(rxn, gene);
  }

  function addCazyEnzymeToCanvas(enz) {
    const pw = state.pathway;
    if (!pw) return;
    editor.pushUndo();
    const { x, y } = nextInsertOrigin(true);
    const subId = uid('n'), prodId = uid('n'), edgeId = uid('e');
    pw.nodes.push({
      id: subId, cpd: enz.donor_cpd || null, label: enz.donor || 'Substrate', showLabel: true, labelPos: 'top',
      labelOffset: { dx: 0, dy: 0 }, highlightBox: null, x, y, scale: 0.9,
      showStructure: Boolean(enz.donor_cpd), renderMode: enz.donor_cpd ? 'chem' : 'label_only',
    });
    pw.nodes.push({
      id: prodId, cpd: enz.product_cpd || null, label: enz.product || 'Product', showLabel: true, labelPos: 'top',
      labelOffset: { dx: 0, dy: 0 }, highlightBox: '#E7F2EC', x: x + 280, y, scale: 0.9,
      showStructure: Boolean(enz.product_cpd), renderMode: enz.product_cpd ? 'chem' : 'label_only',
    });
    const fam = (enz.families && enz.families[0]) || null;
    pw.edges.push({
      id: edgeId, from: subId, to: prodId, fromAnchor: 'right', toAnchor: 'left',
      regime: 'denovo', color: '#F3352F', dashed: false, inhibition: false,
      routing: 'straight', cornerRadius: 12, midArrowheads: [],
      enzymes: [{
        protein: enz.display_protein || enz.gene || enz.locus, locus: enz.locus,
        reactionId: (enz.reactions && enz.reactions[0]) || null, cazy: fam,
        note: enz.pseudogene ? 'Pseudogene / non-catalytic remnant' : (enz.notes || null),
      }],
      labelLayout: 'above', labelOffset: { dx: 0, dy: 0 },
      cofactors: enz.cofactor_out ? [{
        id: uid('cf'), stepIndex: 0,
        in: enz.donor_cpd ? [{ cpd: enz.donor_cpd, label: enz.donor || '' }] : [],
        out: [{ cpd: enz.cofactor_out_cpd || null, label: enz.cofactor_out }],
        side: 'bottom', t: 0.5, arcSpan: 0.25, arcDepth: 32, offset: { dx: 0, dy: 0 }, displayOverride: null,
      }] : [],
      elementarySteps: [],
    });
    editor.setSelection({ kind: 'edge', id: edgeId });
    showToast(`Added ${enz.display_protein || enz.gene} (${enz.locus})`);
  }

  function addReactionToCanvas(rxn, gene) {
    const pw = state.pathway;
    if (!pw) return;
    editor.pushUndo();

    const sub = rxn && rxn.main_substrates && rxn.main_substrates[0];
    const prod = rxn && rxn.main_products && rxn.main_products[0];
    const enzLabel = gene ? (gene.display_protein || gene.gene || gene.locus) : (rxn && rxn.name ? rxn.name.slice(0, 28) : 'Enzyme');
    const enzLocus = gene ? gene.locus : (rxn && rxn.genes && rxn.genes[0] ? rxn.genes[0] : '');

    let subNode = sub && sub.id ? pw.nodes.find((n) => n.cpd === sub.id) : null;
    let prodNode = prod && prod.id ? pw.nodes.find((n) => n.cpd === prod.id && (!subNode || n.id !== subNode.id)) : null;
    const { x, y } = nextInsertOrigin(!subNode && !prodNode);

    if (!subNode) {
      subNode = {
        id: uid('n'), cpd: sub ? sub.id : null, label: sub ? (sub.name || sub.id) : 'Substrate',
        showLabel: true, labelPos: 'top', labelOffset: { dx: 0, dy: 0 }, highlightBox: null, x, y,
        scale: 0.92, showStructure: Boolean(sub && sub.id && state.chemMap[sub.id]),
        renderMode: (sub && sub.id && state.chemMap[sub.id]) ? 'chem' : 'label_only',
      };
      pw.nodes.push(subNode);
    }
    if (!prodNode) {
      prodNode = {
        id: uid('n'), cpd: prod ? prod.id : null, label: prod ? (prod.name || prod.id) : 'Product',
        showLabel: true, labelPos: 'top', labelOffset: { dx: 0, dy: 0 }, highlightBox: '#E7F2EC',
        x: Math.min((pw.canvas.width || 1100) - 110, subNode.x + 280), y: subNode.y,
        scale: 0.92, showStructure: Boolean(prod && prod.id && state.chemMap[prod.id]),
        renderMode: (prod && prod.id && state.chemMap[prod.id]) ? 'chem' : 'label_only',
      };
      pw.nodes.push(prodNode);
    }

    const cfIn = (rxn && rxn.cofactors_in) || [];
    const cfOut = (rxn && rxn.cofactors_out) || [];
    const edgeId = uid('e');
    pw.edges.push({
      id: edgeId, from: subNode.id, to: prodNode.id, fromAnchor: 'auto', toAnchor: 'auto',
      regime: 'denovo', color: '#F3352F', dashed: false, inhibition: false,
      routing: 'orthogonal', cornerRadius: 14, midArrowheads: [],
      enzymes: [{
        protein: enzLabel, locus: enzLocus, reactionId: rxn ? rxn.id : null,
        cazy: gene && Array.isArray(gene.cazy) && gene.cazy[0] ? gene.cazy[0] : null,
        note: gene && gene.product ? gene.product : null,
      }],
      labelLayout: 'auto', labelOffset: { dx: 0, dy: 0 },
      cofactors: (cfIn.length || cfOut.length) ? [{
        id: uid('cf'), stepIndex: 0,
        in: cfIn.map((c) => ({ cpd: c.id || null, label: c.label || c.id || '' })),
        out: cfOut.map((c) => ({ cpd: c.id || null, label: c.label || c.id || '' })),
        side: 'bottom', t: 0.5, arcSpan: 0.28, arcDepth: 32, offset: { dx: 0, dy: 0 }, displayOverride: null,
      }] : [],
      elementarySteps: [],
    });

    editor.setSelection({ kind: 'edge', id: edgeId });
    showToast(`Added ${enzLabel}${enzLocus ? ` (${enzLocus})` : ''}`);
  }

  /* ---------- BFS Shortest Metabolic Path Tracer ---------- */
  function isCurrencyMetabolite(m) {
    if (!m) return true;
    return CURRENCY_CPDS.has(String(m.id || '')) || CURRENCY_NAMES.has(String(m.name || m.label || '').toLowerCase());
  }

  function resolveCompoundInput(raw) {
    const val = String(raw || '').trim();
    if (!val) return null;
    if (state.compoundIdToName[val]) return val;
    if (state.compoundIdToName[val.toUpperCase()]) return val.toUpperCase();
    const lc = val.toLowerCase();
    if (state.compoundNameIndex[lc]) return state.compoundNameIndex[lc];
    for (const [nm, id] of Object.entries(state.compoundNameIndex)) {
      if (nm.includes(lc) && !CURRENCY_CPDS.has(id)) return id;
    }
    return null;
  }

  function traceShortestPath(startRaw, endRaw) {
    const statusEl = document.getElementById('trace-status');
    const rxns = Object.values(state.reactionsMap || {});
    if (!rxns.length) { statusEl.textContent = 'Reaction graph not loaded yet.'; return; }
    const startId = resolveCompoundInput(startRaw);
    const endId = resolveCompoundInput(endRaw);
    if (!startId || !endId) { statusEl.textContent = 'Could not match start or end metabolite.'; return; }
    if (startId === endId) { statusEl.textContent = 'Choose two different metabolites.'; return; }

    const adj = {};
    const addE = (u, v, rxn, forward) => { if (!adj[u]) adj[u] = []; adj[u].push({ to: v, rxn, forward }); };
    for (const rxn of rxns) {
      const subs = (rxn.main_substrates || []).filter((m) => !isCurrencyMetabolite(m));
      const prods = (rxn.main_products || []).filter((m) => !isCurrencyMetabolite(m));
      for (const s of subs) {
        for (const p of prods) {
          if (!s.id || !p.id || s.id === p.id) continue;
          addE(s.id, p.id, rxn, true);
          if (rxn.reversible) addE(p.id, s.id, rxn, false);
        }
      }
    }

    const queue = [startId], visited = new Set([startId]), parent = {};
    let found = false;
    while (queue.length) {
      const u = queue.shift();
      if (u === endId) { found = true; break; }
      for (const e of adj[u] || []) {
        if (!visited.has(e.to)) { visited.add(e.to); parent[e.to] = { from: u, rxn: e.rxn, forward: e.forward }; queue.push(e.to); }
      }
    }
    if (!found) { statusEl.textContent = `No D39 path found from ${state.compoundIdToName[startId] || startId} to ${state.compoundIdToName[endId] || endId}.`; return; }

    const steps = [];
    let cur = endId;
    while (cur !== startId) { const p = parent[cur]; steps.unshift({ from: p.from, to: cur, rxn: p.rxn, forward: p.forward }); cur = p.from; }

    const cols = Math.min(4, steps.length + 1), cellW = 295, cellH = 195;
    const rows = Math.ceil((steps.length + 1) / cols);
    const wrapMetLabel = (str) => {
      const s = String(str || '');
      if (s.length <= 24) return s;
      const mid = s.lastIndexOf('-', 24);
      if (mid > 8) return `${s.slice(0, mid + 1)}\n${s.slice(mid + 1)}`;
      const sp = s.lastIndexOf(' ', 24);
      if (sp > 8) return `${s.slice(0, sp)}\n${s.slice(sp + 1)}`;
      return s;
    };

    const allCpdIds = [startId, ...steps.map((s) => s.to)];
    const nodes = allCpdIds.map((cpdId, idx) => {
      const r = Math.floor(idx / cols), rawC = idx % cols, c = r % 2 === 0 ? rawC : (cols - 1 - rawC);
      const hasStruct = Boolean(state.chemMap[cpdId]);
      return {
        id: `tr_n_${idx}`, cpd: cpdId, label: wrapMetLabel(state.compoundIdToName[cpdId] || cpdId),
        showLabel: true, labelPos: 'top', labelOffset: { dx: 0, dy: 0 },
        highlightBox: (idx === 0 || idx === allCpdIds.length - 1) ? '#E7F2EC' : null,
        x: 180 + c * cellW, y: 165 + r * cellH, scale: 0.9,
        showStructure: hasStruct, renderMode: hasStruct ? 'chem' : 'label_only',
      };
    });
    const edges = steps.map((st, idx) => {
      const rxn = st.rxn, locus = (rxn.genes && rxn.genes[0]) || '', g = locus ? state.genesMap[locus] : null;
      const cfIn = st.forward ? (rxn.cofactors_in || []) : (rxn.cofactors_out || []);
      const cfOut = st.forward ? (rxn.cofactors_out || []) : (rxn.cofactors_in || []);
      return {
        id: `tr_e_${idx}`, from: `tr_n_${idx}`, to: `tr_n_${idx + 1}`, fromAnchor: 'auto', toAnchor: 'auto',
        regime: 'denovo', color: '#F3352F', dashed: false, inhibition: false,
        routing: 'orthogonal', cornerRadius: 14, midArrowheads: [],
        enzymes: [{ protein: (g && (g.display_protein || g.gene)) || rxn.name || rxn.id, locus, reactionId: rxn.id, cazy: g && g.cazy && g.cazy[0] ? g.cazy[0] : null, note: rxn.equation_text || null }],
        labelLayout: 'auto', labelOffset: { dx: 0, dy: 0 },
        cofactors: (cfIn.length || cfOut.length) ? [{
          id: `tr_cf_${idx}`, stepIndex: 0,
          in: cfIn.map((x) => ({ cpd: x.id || null, label: x.label || x.id })),
          out: cfOut.map((x) => ({ cpd: x.id || null, label: x.label || x.id })),
          side: 'bottom', t: 0.5, arcSpan: 0.25, arcDepth: 32, offset: { dx: 0, dy: 0 }, displayOverride: null,
        }] : [],
        elementarySteps: [],
      };
    });

    loadPathway({
      id: `trace_${startId}_${endId}`.toLowerCase(),
      title: `${state.compoundIdToName[startId] || startId} to ${state.compoundIdToName[endId] || endId}`,
      shortTitle: `${state.compoundIdToName[startId] || startId} to ${state.compoundIdToName[endId] || endId}`,
      subtitle: `Traced ${steps.length}-step path in D39 network`,
      category: 'custom',
      canvas: { width: Math.max(1060, cols * cellW + 140), height: Math.max(480, rows * cellH + 170), showMembrane: false },
      regions: [], transporters: [], nodes, edges,
      annotations: [{ id: 'hdr_trace', text: `${state.compoundIdToName[startId] || startId} → ${state.compoundIdToName[endId] || endId}`, x: 36, y: 42, color: '#F3352F', fontWeight: '700', fontSize: 15, align: 'left' }],
    }, false);
    statusEl.textContent = `Traced ${steps.length} step${steps.length === 1 ? '' : 's'} in D39 network.`;
    showToast(`Traced ${steps.length}-step pathway`);
  }

  function makeBlankPathway(title) {
    return {
      id: `custom_${Date.now().toString(36)}`,
      title: title || 'Custom pathway', shortTitle: title || 'Custom pathway', category: 'custom',
      canvas: { width: 1100, height: 760, showMembrane: true, membraneY: 162, membraneHeight: 46, extracellularLabel: 'Extracellular', cytoplasmLabel: 'Cytoplasm' },
      regions: [], transporters: [], nodes: [], edges: [],
      annotations: [{ id: 'hdr_custom', text: 'De novo\nPathway', x: 42, y: 260, color: '#F3352F', fontWeight: '700', fontSize: 15, align: 'left' }],
    };
  }

  function handleAddElement(kind) {
    const pw = state.pathway;
    if (!pw) return;
    if (kind === 'new-canvas') { loadPathway(makeBlankPathway('Custom pathway'), true); return; }
    if (kind === 'membrane') { editor.pushUndo(); pw.canvas.showMembrane = !pw.canvas.showMembrane; render(); return; }
    editor.pushUndo();
    const { x, y } = nextInsertOrigin(false);
    if (kind === 'node') {
      const id = uid('n');
      pw.nodes.push({ id, cpd: null, label: 'New metabolite', showLabel: true, labelPos: 'top', labelOffset: { dx: 0, dy: 0 }, highlightBox: null, x, y, scale: 1.0, showStructure: false, renderMode: 'label_only' });
      editor.setSelection({ kind: 'node', id });
    } else if (kind === 'sage-box') {
      const id = uid('n');
      pw.nodes.push({ id, cpd: null, label: 'End product', showLabel: true, labelPos: 'center', labelOffset: { dx: 0, dy: 0 }, highlightBox: '#E7F2EC', boxPad: { x: 14, y: 10 }, x, y, scale: 1.0, showStructure: false, renderMode: 'label_only' });
      editor.setSelection({ kind: 'node', id });
    } else if (kind === 'arrow') {
      let fN = pw.nodes[pw.nodes.length - 2], tN = pw.nodes[pw.nodes.length - 1];
      if (!fN || !tN) {
        fN = { id: uid('n'), cpd: null, label: 'Substrate', showLabel: true, labelPos: 'center', labelOffset: { dx: 0, dy: 0 }, highlightBox: null, x, y, scale: 1.0, showStructure: false, renderMode: 'label_only' };
        tN = { id: uid('n'), cpd: null, label: 'Product', showLabel: true, labelPos: 'center', labelOffset: { dx: 0, dy: 0 }, highlightBox: '#E7F2EC', x: x + 220, y, scale: 1.0, showStructure: false, renderMode: 'label_only' };
        pw.nodes.push(fN, tN);
      }
      const id = uid('e');
      pw.edges.push({ id, from: fN.id, to: tN.id, fromAnchor: 'auto', toAnchor: 'auto', regime: 'denovo', color: '#F3352F', dashed: false, inhibition: false, routing: 'orthogonal', cornerRadius: 14, midArrowheads: [], enzymes: [{ protein: 'Enzyme', locus: '', reactionId: null, cazy: null, note: null }], labelLayout: 'auto', labelOffset: { dx: 0, dy: 0 }, cofactors: [], elementarySteps: [] });
      editor.setSelection({ kind: 'edge', id });
    } else if (kind === 'transporter') {
      pw.canvas.showMembrane = true;
      const id = uid('tx');
      pw.transporters.push({ id, archetype: 'abc_fused', label: 'Transporter', locus: 'spd_XXXX', x: Math.min((pw.canvas.width || 1100) - 100, 360 + pw.transporters.length * 160), labelSide: 'left', subunits: [{ id: 'SBP', fill: '#007CED', textColor: '#000000' }, { id: 'Y', fill: '#00A65F', textColor: '#000000' }, { id: 'Y', fill: '#00A65F', textColor: '#000000' }] });
      editor.setSelection({ kind: 'transporter', id });
    } else if (kind === 'region') {
      const id = uid('reg');
      pw.regions.push({ id, type: 'subpathway', label: 'sub-pathway', x, y, w: 280, h: 120, fill: '#E9E9FC', labelColor: '#000000' });
      editor.setSelection({ kind: 'region', id });
    } else if (kind === 'annotation') {
      const id = uid('ann');
      pw.annotations.push({ id, text: 'Pathway\nLabel', x, y, color: '#F3352F', fontWeight: '700', fontSize: 15, align: 'left' });
      editor.setSelection({ kind: 'annotation', id });
    }
  }

  async function depictSmiles(smiles, id, name) {
    try {
      const resp = await fetch('/api/depict-smiles', { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify({ smiles, id, name }) });
      if (!resp.ok) {
        let msg = 'Local RDKit endpoint unavailable. Start with python3 serve.py.';
        try { const err = await resp.json(); if (err && err.error) msg = err.error; } catch (_) { /* ignore */ }
        showToast(msg, true);
        return null;
      }
      const data = await resp.json();
      if (!data || !data.svg_g) { showToast('SMILES depictor did not return valid SVG.', true); return null; }
      return data;
    } catch (_) {
      showToast('Static mode: custom SMILES requires running serve.py locally.', true);
      return null;
    }
  }

  function setCofactorMode(mode) {
    state.cofactorMode = mode;
    document.querySelectorAll('[data-cofactor-mode]').forEach((b) => b.classList.toggle('is-active', b.getAttribute('data-cofactor-mode') === mode));
    render();
  }

  function setExpanded(wantExpanded) {
    if (!state.pathway) return;
    const isExp = Boolean(state.pathway._expandedBranches && Object.keys(state.pathway._expandedBranches).length > 0);
    if (Boolean(wantExpanded) !== isExp) {
      editor.toggleExpandAll();
      render();
    }
  }

  function bindUI() {
    editor = globalThis.SpnEditor.createEditor({
      svgEl: dom.svgEl, viewportEl: dom.viewportEl, sheetEl: dom.sheetEl,
      inspectorEl: dom.inspectorEl, inspectorTitleEl: dom.inspectorTitleEl, inspectorBodyEl: dom.inspectorBodyEl,
      getState: () => state, render, onToast: showToast,
      onHistoryChange: (u, r) => { dom.btnUndo.disabled = !u; dom.btnRedo.disabled = !r; },
      onSelectionChange: () => syncMobileBackdrop(),
      depictSmiles,
    });

    document.getElementById('btn-toggle-drawer').addEventListener('click', (e) => {
      const collapsed = dom.drawerEl.classList.toggle('is-collapsed');
      e.currentTarget.setAttribute('aria-expanded', collapsed ? 'false' : 'true');
      syncMobileBackdrop();
      setTimeout(() => editor.fitToViewport(28), 180);
    });
    document.getElementById('btn-close-inspector').addEventListener('click', () => { editor.setSelection(null); syncMobileBackdrop(); });
    dom.mobileBackdrop.addEventListener('click', () => { dom.drawerEl.classList.add('is-collapsed'); editor.setSelection(null); syncMobileBackdrop(); });

    // Primary 3 drawer tabs
    document.querySelectorAll('.drawer-tab').forEach((tab) => {
      tab.addEventListener('click', () => {
        const target = tab.getAttribute('data-tab');
        document.querySelectorAll('.drawer-tab').forEach((t) => { const a = t === tab; t.classList.toggle('is-active', a); t.setAttribute('aria-selected', a ? 'true' : 'false'); });
        document.querySelectorAll('.drawer-panel').forEach((p) => { const m = p.id === `panel-${target}`; p.hidden = !m; p.classList.toggle('is-active', m); });
      });
    });

    // Databases sub-tabs
    document.querySelectorAll('[data-db-view]').forEach((btn) => {
      btn.addEventListener('click', () => {
        const v = btn.getAttribute('data-db-view');
        state.activeDbView = v;
        document.querySelectorAll('[data-db-view]').forEach((b) => b.classList.toggle('is-active', b === btn));
        ['adjudications', 'reactions', 'cazy'].forEach((k) => {
          const panel = document.getElementById(`db-view-${k}`);
          if (panel) panel.hidden = k !== v;
        });
      });
    });

    // Topbar toggles
    document.querySelectorAll('[data-cofactor-mode]').forEach((btn) => btn.addEventListener('click', () => setCofactorMode(btn.getAttribute('data-cofactor-mode'))));
    dom.btnCofactorDetail.addEventListener('click', () => { state.fullCofactorStructures = !state.fullCofactorStructures; render(); });
    dom.btnCazy.addEventListener('click', () => { state.showCazyBadges = !state.showCazyBadges; render(); });
    dom.btnExpand.addEventListener('click', () => { editor.toggleExpandAll(); render(); });
    dom.btnMembrane.addEventListener('click', () => { if (!state.pathway) return; editor.pushUndo(); state.pathway.canvas.showMembrane = !state.pathway.canvas.showMembrane; render(); });
    dom.btnSnap.addEventListener('click', () => { state.snapToGrid = !state.snapToGrid; render(); });

    dom.btnUndo.addEventListener('click', () => editor.undo());
    dom.btnRedo.addEventListener('click', () => editor.redo());
    document.getElementById('btn-zoom-in').addEventListener('click', () => editor.zoomAt(1.2));
    document.getElementById('btn-zoom-out').addEventListener('click', () => editor.zoomAt(1 / 1.2));
    document.getElementById('btn-zoom-fit').addEventListener('click', () => editor.fitToViewport(28));

    dom.exportMenuBtn.addEventListener('click', (e) => {
      e.stopPropagation();
      const willOpen = dom.exportDropdown.hidden;
      dom.exportDropdown.hidden = !willOpen;
      dom.exportMenuBtn.setAttribute('aria-expanded', willOpen ? 'true' : 'false');
    });
    document.addEventListener('click', (e) => {
      if (!dom.exportDropdown.hidden && !dom.exportDropdown.contains(e.target) && e.target !== dom.exportMenuBtn) {
        dom.exportDropdown.hidden = true;
        dom.exportMenuBtn.setAttribute('aria-expanded', 'false');
      }
    });
    dom.exportDropdown.querySelectorAll('[data-export]').forEach((item) => {
      item.addEventListener('click', async () => {
        const action = item.getAttribute('data-export');
        dom.exportDropdown.hidden = true;
        dom.exportMenuBtn.setAttribute('aria-expanded', 'false');
        if (!state.pathway) return;
        const opts = getExportOptions();
        if (action === 'svg') globalThis.SpnExporter.exportSVG(state.pathway, state.chemMap, opts, showToast);
        else if (action === 'pdf') await globalThis.SpnExporter.exportPDF(state.pathway, state.chemMap, opts, showToast);
        else if (action === 'png') await globalThis.SpnExporter.exportPNG(state.pathway, state.chemMap, opts, showToast);
        else if (action === 'json') globalThis.SpnExporter.saveJSON(state.pathway, showToast);
        else if (action === 'load-json') dom.loadJsonInput.click();
      });
    });

    dom.loadJsonInput.addEventListener('change', async (e) => {
      const file = e.target.files && e.target.files[0];
      e.target.value = '';
      if (!file) return;
      try { loadPathway(await globalThis.SpnExporter.loadJSONFile(file), true); } catch (err) { showToast(err.message, true); }
    });

    // Searches & Filters
    document.getElementById('atlas-search').addEventListener('input', (e) => renderPathwayChapters(e.target.value));
    const dbSearch = document.getElementById('db-search');
    dbSearch.addEventListener('input', () => { renderAdjudications(); renderDbReactions(); renderCazyCatalog(); });
    document.getElementById('db-filter-source').addEventListener('change', renderDbReactions);
    document.getElementById('db-filter-status').addEventListener('change', renderDbReactions);
    document.getElementById('cazy-class-filter').addEventListener('change', renderCazyCatalog);
    document.getElementById('cazy-mech-filter').addEventListener('change', renderCazyCatalog);

    let searchTimer = null;
    document.getElementById('build-search').addEventListener('input', (e) => {
      clearTimeout(searchTimer);
      searchTimer = setTimeout(() => renderBuildSearch(e.target.value), 120);
    });
    document.getElementById('btn-trace-pathway').addEventListener('click', () => {
      traceShortestPath(document.getElementById('trace-start').value, document.getElementById('trace-end').value);
    });
    document.querySelectorAll('[data-add]').forEach((btn) => btn.addEventListener('click', () => handleAddElement(btn.getAttribute('data-add'))));

    window.addEventListener('keydown', (e) => {
      const tag = e.target && e.target.tagName;
      const typing = tag === 'INPUT' || tag === 'TEXTAREA' || tag === 'SELECT' || (e.target && e.target.isContentEditable);
      const mod = e.metaKey || e.ctrlKey;
      if (mod && e.key.toLowerCase() === 'z' && !typing) { e.preventDefault(); if (e.shiftKey) editor.redo(); else editor.undo(); return; }
      if (mod && e.key === '0') { e.preventDefault(); editor.fitToViewport(28); return; }
      if (e.key === 'Escape') { dom.exportDropdown.hidden = true; editor.setSelection(null); return; }
      if ((e.key === 'Delete' || e.key === 'Backspace') && !typing && editor.deleteSelected()) e.preventDefault();
    });
    window.addEventListener('resize', () => {
      if (window.innerWidth <= 900) {
        dom.drawerEl.classList.add('is-collapsed');
        document.getElementById('btn-toggle-drawer').setAttribute('aria-expanded', 'false');
      }
      syncMobileBackdrop();
      editor.fitToViewport(28);
    });

    if (window.innerWidth <= 900) {
      dom.drawerEl.classList.add('is-collapsed');
      document.getElementById('btn-toggle-drawer').setAttribute('aria-expanded', 'false');
    }
  }

  // Backward-compatible verification handle (window.SpnApp) + v2 handle (window.__spnApp)
  const selectPathwayById = (id) => {
    const found = state.allPathways.find((p) => p.id === id);
    if (found) loadPathway(found, false);
    return Boolean(found);
  };

  globalThis.SpnApp = {
    getState: () => state,
    loadPathwayById: selectPathwayById,
    exportSVGString: () => globalThis.SpnExporter.buildCleanSVGString(state.pathway, state.chemMap, getExportOptions()),
  };

  globalThis.__spnApp = {
    selectPathway: selectPathwayById,
    setCofactorMode,
    setFullCofactors: (b) => { state.fullCofactorStructures = Boolean(b); render(); },
    setCazyBadges: (b) => { state.showCazyBadges = Boolean(b); render(); },
    setExpanded,
    getAllPathwayIds: () => state.allPathways.map((p) => p.id),
    exportSVGString: () => globalThis.SpnExporter.buildCleanSVGString(state.pathway, state.chemMap, getExportOptions()),
  };

  bindUI();
  loadAllData();
})();
