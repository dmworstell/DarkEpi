// DarkEpi — Discovery-First Dark-Genome Epitope Finder, Panel Planner & Off-Target Screener
const APP = {
  epitopes: [], epitopesByPep: {}, targets: [], mirrors: [], ccle: null, hlaFreqs: null,
  worker: null, workerReady: false, lastResults: [], lastMetaMap: {}, pendingScreen: false,
  targetSummaries: [],
};

let findView = 'epitopes'; // 'epitopes' | 'targets'
let activeTrigger = '';
let activeCellHlaFilter = null; // { cell: 'SKMEL28', alleles: Set(['A*11:01',...]) }
let epPage = 1;
let filteredEpitopes = [];
let filteredCcle = [];
let selectedPanel = new Map(); // pep -> epitope obj
const PAGE_SIZE = 25;

const SORT_STATE = {
  ep:     { col: 'default', dir: 1 },
  tgt:    { col: 'safe', dir: -1 },
  screen: { col: 'assess', dir: 1 },
  ccle:   { col: 'orf', dir: 1 },
};

const DIAMOND_BOTH = '<svg width="8" height="11" viewBox="0 0 8 11" style="vertical-align:-1px"><path d="M4 0L7.5 4.2H0.5Z" fill="currentColor" opacity="0.45"/><path d="M4 11L0.5 6.8H7.5Z" fill="currentColor" opacity="0.45"/></svg>';
const DIAMOND_ASC  = '<svg width="8" height="11" viewBox="0 0 8 11" style="vertical-align:-1px"><path d="M4 0L7.5 4.2H0.5Z" fill="currentColor"/><path d="M4 11L0.5 6.8H7.5Z" fill="currentColor" opacity="0.22"/></svg>';
const DIAMOND_DESC = '<svg width="8" height="11" viewBox="0 0 8 11" style="vertical-align:-1px"><path d="M4 0L7.5 4.2H0.5Z" fill="currentColor" opacity="0.22"/><path d="M4 11L0.5 6.8H7.5Z" fill="currentColor"/></svg>';

// Clinical cancer synonyms so CRC / GBM / HCC / NSCLC / PDAC / HNSCC work naturally
const TISSUE_SYNONYMS = {
  'Colon': 'colorectal cancer crc colon coad gi gastrointestinal',
  'Rectal': 'colorectal cancer crc rectal rectum read gi gastrointestinal',
  'Glioblastoma': 'glioblastoma gbm brain cns glioma cancer',
  'Glioma': 'glioma lgg brain cancer',
  'AML': 'aml laml acute myeloid leukemia blood heme cancer',
  'Liver': 'liver hcc hepatocellular carcinoma lihc gi hepatobiliary cancer',
  'Bile duct': 'cholangiocarcinoma bile duct chol gi hepatobiliary cancer',
  'Pancreatic': 'pancreatic pdac pancreas paad gi cancer',
  'Melanoma': 'melanoma skcm skin cutaneous cancer',
  'Uveal Melanoma': 'uveal ocular melanoma uvm eye cancer',
  'Head & Neck': 'head neck hnscc hnsc oral squamous cancer',
  'Lung (adeno)': 'lung nsclc adenocarcinoma luad thoracic cancer',
  'Lung (squamous)': 'lung nsclc squamous lusc thoracic cancer',
  'Breast': 'breast brca mammary cancer',
  'Ovarian': 'ovarian ov ovary gyn cancer',
  'Esophageal': 'esophageal esophagus esca gi cancer',
  'Stomach': 'stomach gastric stad gi cancer',
  'Bladder': 'bladder urothelial blca gu cancer',
  'Endometrial': 'uterine endometrial ucec gyn cancer',
  'Uterine': 'uterine endometrial ucs gyn cancer',
  'Cervical': 'cervical cervix cesc gyn cancer',
  'Prostate': 'prostate prad gu cancer',
  'Kidney (clear cell)': 'kidney renal rcc clear cell kirc gu cancer',
  'Kidney (chromophobe)': 'kidney renal chromophobe kich gu cancer',
  'Lymphoma': 'lymphoma dlbcl dlbc heme blood cancer',
  'Thymoma': 'thymoma thymic thym cancer',
  'Thyroid': 'thyroid thca endocrine cancer',
  'Sarcoma': 'sarcoma sarc soft tissue cancer',
  'Testicular': 'testicular germ cell tgct cancer',
  'Mesothelioma': 'mesothelioma meso pleural thoracic cancer',
};

// Peptide chemistry (monoisotopic residue weights, Kyte-Doolittle GRAVY, net charge pH 7.4)
const AA_MW = { A:71.037, R:156.101, N:114.043, D:115.027, C:103.009, E:129.043, Q:128.059, G:57.021, H:137.059, I:113.084, L:113.084, K:128.095, M:131.040, F:147.068, P:97.053, S:87.032, T:101.048, W:186.079, Y:163.063, V:99.068 };
const AA_KD = { A:1.8, R:-4.5, N:-3.5, D:-3.5, C:2.5, E:-3.5, Q:-3.5, G:-0.4, H:-3.2, I:4.5, L:3.8, K:-3.9, M:1.9, F:2.8, P:-1.6, S:-0.8, T:-0.7, W:-0.9, Y:-1.3, V:4.2 };

function peptideChemistry(seq) {
  const s = String(seq || '').toUpperCase().replace(/[^A-Z]/g, '');
  let mw = 18.015;
  let kd = 0;
  let charge = 0;
  for (const ch of s) {
    mw += AA_MW[ch] || 110;
    kd += AA_KD[ch] || 0;
    if (ch === 'K' || ch === 'R') charge += 1;
    else if (ch === 'H') charge += 0.1;
    else if (ch === 'D' || ch === 'E') charge -= 1;
  }
  const gravy = s.length ? kd / s.length : 0;
  const alerts = [];
  if (s.includes('C')) alerts.push('Contains Cys (disulfide dimerization risk — consider DTT/TCEP or handling)');
  if (s.includes('M')) alerts.push('Contains Met (oxidation-sensitive)');
  if (s.startsWith('Q')) alerts.push('N-terminal Gln (pyroglutamate cyclization risk)');
  if (gravy > 1.2) alerts.push(`Hydrophobic (GRAVY ${gravy.toFixed(2)}) — reconstitute in DMSO first`);
  if (/[DE]{3}|[KR]{3}/.test(s)) alerts.push('Charged run — check HPLC purification');
  const note = alerts.length ? alerts.join('; ') : 'Favorable synthesis & solubility profile';
  return { len: s.length, mw: mw.toFixed(1), gravy: gravy.toFixed(2), charge: (charge >= 0 ? '+' : '') + charge.toFixed(1), alerts, note };
}

function tcrRiskClass(pepLen, dIl, mmPos) {
  if (dIl === 0) return { label: 'Identical (I=L)', detail: 'Exact match to normal human protein', severity: 0 };
  if (dIl === 1 && mmPos && mmPos.length === 1) {
    const p = mmPos[0];
    const isAnchor = (p === 2 || p === pepLen);
    if (isAnchor) {
      return { label: `Anchor-only diff (P${p})`, detail: 'TCR-facing core identical — elevated cross-reactivity risk', severity: 1 };
    }
    return { label: `TCR-facing diff (P${p})`, detail: `Differs in central TCR contact region (P${p})`, severity: 2 };
  }
  if (dIl === 2) return { label: '2 aa different', detail: 'Distinct sequence (2 aa from nearest normal protein)', severity: 3 };
  return { label: 'Distinct (≥3 aa)', detail: 'No close match across 20,429 human proteins', severity: 4 };
}

function updateSortHeaders(tableKey) {
  const thead = document.getElementById(`${tableKey}-thead`);
  if (!thead) return;
  const st = SORT_STATE[tableKey];
  thead.querySelectorAll('th.sortable').forEach(th => {
    const ico = th.querySelector('.sort-ico');
    const active = th.dataset.sort === st.col;
    th.classList.toggle('sorted', active);
    if (ico) ico.innerHTML = active ? (st.dir === 1 ? DIAMOND_ASC : DIAMOND_DESC) : DIAMOND_BOTH;
  });
}

function toggleSort(tableKey, col) {
  const st = SORT_STATE[tableKey];
  if (st.col === col) st.dir *= -1;
  else { st.col = col; st.dir = (tableKey === 'tgt' && (col === 'safe' || col === 'donors')) ? -1 : 1; }
  updateSortHeaders(tableKey);
  if (tableKey === 'ep') { epPage = 1; renderEpitopes(); }
  else if (tableKey === 'tgt') renderTargetsTable();
  else if (tableKey === 'screen') renderScreenTable();
  else if (tableKey === 'ccle') renderCcleTable();
}

function dlFile(name, txt, mime) {
  const a = document.createElement('a');
  a.href = URL.createObjectURL(new Blob([txt], { type: mime }));
  a.download = name; a.click(); URL.revokeObjectURL(a.href);
}

const DEMOS = {
  linc00520: `VFLKFSRRF\nKLDWAQEYV\nLSRLPSIAF\nFLLPIKPVL`,
  ervv2: `SPQMERYQL\nRFRETMEEF\nLLGPATVIL\nDEATWLHDF\nSVIGGPSTY`,
  rp4_orf: `>RP4-718J7.4_120aa_fusion\nMLRAGRRVYRGTHGHFGFEWPKPSSPGSGTMVNVFAHATGESRDTHVQEWLDPEAQAFLSGFFLSSSLMSLSPQGPSHRRLKKKKKKTKPCMGSCENLKPDTAQKTYEATGSGLEWKAE`,
};

function esc(s) {
  return String(s ?? '').replace(/[&<>"']/g, m => ({ '&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;' }[m]));
}

function switchTab(id) {
  document.querySelectorAll('.nav-btn').forEach(b => b.classList.toggle('active', b.dataset.tab === id));
  document.querySelectorAll('.tab-panel').forEach(p => p.classList.toggle('active', p.id === `tab-${id}`));
  if (!window.location.hash.includes('?')) window.location.hash = id;
  if (id === 'models') { populateCoveragePresets(); renderCcleTable(); recalcCoverage(); }
}
document.querySelectorAll('.nav-btn').forEach(b => b.addEventListener('click', () => switchTab(b.dataset.tab)));

function extractHlaList(ep) {
  const raw = String(ep.hla_all || ep.hla || '');
  const matches = raw.match(/(?:HLA-)?[ABC]\*\d{2}:\d{2}/g) || [];
  return [...new Set(matches.map(m => m.startsWith('HLA-') ? m : 'HLA-' + m))];
}

function buildSearchHaystack(e) {
  const syn = (e.tissues || []).map(t => TISSUE_SYNONYMS[t] || t).join(' ');
  return `${e.pep} ${e.hla_all} ${e.gene} ${(e.aliases || []).join(' ')} ${e.cancer_summary} ${syn} ${e.trigger} ${e.elem_type || ''} ${(e.cells || []).join(' ')} ${e.orf}`.toLowerCase();
}

async function init() {
  APP.worker = new Worker('js/sprot_worker.js?v=2.0');
  APP.worker.onmessage = (e) => {
    const msg = e.data;
    if (msg.type === 'READY') {
      APP.workerReady = true;
      if (APP.pendingScreen) { APP.pendingScreen = false; runLiveScreen(); }
    } else if (msg.type === 'RESULTS') {
      APP.lastResults = msg.results.map(r => ({ ...r, meta: APP.lastMetaMap[r.pep] || null }));
      const btn = document.getElementById('btn-run-screen');
      btn.disabled = false;
      btn.textContent = 'Screen peptides';
      const flagged = msg.results.filter(x => x.d_il <= 1).length;
      const known = msg.results.filter(x => APP.epitopesByPep[x.pep]).length;
      const capNote = APP.lastCapNote || '';
      document.getElementById('screen-meta').textContent = `${msg.results.length} checked · ${flagged} flagged${known ? ` · ${known} in DarkEpi` : ''}${capNote}`;
      renderScreenTable();
    } else if (msg.type === 'ERROR') {
      document.getElementById('screen-meta').textContent = `Could not run screen: ${msg.error}`;
      document.getElementById('btn-run-screen').disabled = false;
    }
  };
  APP.worker.postMessage({ type: 'INIT' });

  const [epitopes, targets, mirrors, ccle, hlaFreqs] = await Promise.all([
    fetch('data/epitopes.json?v=2.0').then(r => r.json()),
    fetch('data/targets.json?v=2.0').then(r => r.json()),
    fetch('data/prosit_mirrors.json?v=2.0').then(r => r.json()),
    fetch('data/ccle_models.json?v=2.0').then(r => r.json()),
    fetch('data/hla_pop_freqs.json?v=2.0').then(r => r.json()),
  ]);
  epitopes.forEach(ep => {
    ep._hay = buildSearchHaystack(ep);
    ep._hlas = extractHlaList(ep);
    APP.epitopesByPep[ep.pep] = ep;
  });
  Object.assign(APP, { epitopes, targets, mirrors, ccle, hlaFreqs });

  populateDiscoveryFilters();
  initPepDropzone();
  updateSortHeaders('ep');
  updateSortHeaders('tgt');
  updateSortHeaders('screen');
  updateSortHeaders('ccle');
  buildHlaCheckboxes();
  populateCoveragePresets();
  applyCovPreset();
  populateCcleSelect();

  // Deep-links: #screen?seq=...&name=... OR #find?q=ERVV-2
  const hash = window.location.hash;
  if (hash.includes('seq=')) {
    const params = new URLSearchParams(hash.split('?')[1] || '');
    const seq = params.get('seq');
    const nm = params.get('name') || 'Candidate_ORF';
    if (seq) {
      switchTab('screen');
      document.getElementById('pep-input').value = `>${nm}\n${seq}`;
      if (APP.workerReady) runLiveScreen();
      else APP.pendingScreen = true;
    }
  } else if (hash.includes('q=')) {
    const params = new URLSearchParams(hash.split('?')[1] || '');
    const qVal = params.get('q') || '';
    document.getElementById('f-q').value = qVal;
    switchTab('find');
    renderFind();
  } else {
    document.getElementById('pep-input').value = DEMOS.linc00520;
    renderFind();
    const tab = hash.replace('#', '').split('?')[0];
    if (tab && document.getElementById(`tab-${tab}`)) switchTab(tab);
  }
}

// =====================================================================
// TAB 1: FIND EPITOPES & TARGET OVERVIEW + PANEL SHORTLIST
// =====================================================================
function populateDiscoveryFilters() {
  const tissues = [...new Set(APP.epitopes.flatMap(e => e.tissues))].sort();
  const tSel = document.getElementById('f-tissue');
  tissues.forEach(t => {
    const o = document.createElement('option');
    o.value = t; o.textContent = t;
    tSel.appendChild(o);
  });

  const hlas = [...new Set(APP.epitopes.map(e => e.hla))].sort();
  const hSel = document.getElementById('f-hla');
  hlas.forEach(h => {
    const o = document.createElement('option');
    o.value = h; o.textContent = h;
    hSel.appendChild(o);
  });
}

function setFindView(v) {
  findView = v;
  document.querySelectorAll('#view-seg .seg-btn').forEach(b => b.classList.toggle('active', b.dataset.view === v));
  document.getElementById('view-epitopes').style.display = v === 'epitopes' ? 'block' : 'none';
  document.getElementById('view-targets').style.display = v === 'targets' ? 'block' : 'none';
  renderFind();
}

function setTrigger(val) {
  activeTrigger = val;
  epPage = 1;
  document.querySelectorAll('#trigger-seg .seg-btn').forEach(b => b.classList.toggle('active', b.dataset.trig === val));
  renderFind();
}

function clearCellHlaFilter() {
  activeCellHlaFilter = null;
  document.getElementById('cell-hla-banner').style.display = 'none';
  epPage = 1;
  renderFind();
}

function safetyHtml(ep) {
  if (ep.safety === 'Safe') return `<span class="status"><span class="dot dot-ok"></span>Safe</span>`;
  if (ep.safety === 'Caution') return `<span class="status"><span class="dot dot-warn"></span>Check normal tissue</span>`;
  return `<span class="status"><span class="dot dot-danger"></span>Avoid</span>`;
}

function getFilteredEpitopes() {
  const q = document.getElementById('f-q').value.trim().toLowerCase();
  const qTokens = q ? q.split(/\s+/).map(t => t.replace(/[.,;:!?]+$/g, '')).filter(Boolean) : [];
  const tissue = document.getElementById('f-tissue').value;
  const hla = document.getElementById('f-hla').value;
  const ev = document.getElementById('f-ev').value;
  const hervOnly = document.getElementById('f-herv').checked;
  const safeOnly = document.getElementById('f-safe').checked;

  return APP.epitopes.filter(e => {
    if (activeTrigger && e.trigger !== activeTrigger) return false;
    if (tissue && !e.tissues.includes(tissue)) return false;
    if (hla && !e._hlas.includes(hla)) return false;
    if (ev && e.evidence !== ev) return false;
    if (hervOnly && e.elem_type !== 'HERV / TE') return false;
    if (safeOnly && e.safety !== 'Safe') return false;
    if (activeCellHlaFilter) {
      if (!e._hlas.some(al => activeCellHlaFilter.alleles.has(al))) return false;
    }
    if (qTokens.length && !qTokens.every(tok => e._hay.includes(tok))) return false;
    return true;
  });
}

function renderFind() {
  filteredEpitopes = getFilteredEpitopes();
  if (findView === 'epitopes') renderEpitopes();
  else renderTargetsTable();
}

function renderEpitopes() {
  const list = [...filteredEpitopes];
  const st = SORT_STATE.ep;
  const evOrder = { 'Mass spec confirmed': 0, 'Ribo-seq / polysome': 1, 'Internal transcription (predicted ORF)': 2 };
  const safOrder = { Safe: 0, Caution: 1, Avoid: 2 };
  if (st.col !== 'default') {
    list.sort((a, b) => {
      let c = 0;
      if (st.col === 'pep') c = a.pep.localeCompare(b.pep) || (a.el - b.el);
      else if (st.col === 'gene') c = a.gene.localeCompare(b.gene, undefined, { numeric: true }) || (a.el - b.el);
      else if (st.col === 'tissue') c = (a.tissues[0] || '').localeCompare(b.tissues[0] || '') || a.trigger.localeCompare(b.trigger);
      else if (st.col === 'evidence') c = (evOrder[a.evidence] ?? 9) - (evOrder[b.evidence] ?? 9) || a.gene.localeCompare(b.gene);
      else if (st.col === 'safety') c = (safOrder[a.safety] ?? 9) - (safOrder[b.safety] ?? 9) || (b.hprc_pct - a.hprc_pct);
      return c * st.dir;
    });
  }
  filteredEpitopes = list;

  document.getElementById('ep-count').textContent = `${list.length} epitope${list.length === 1 ? '' : 's'}`;
  const totalPages = Math.max(1, Math.ceil(list.length / PAGE_SIZE));
  epPage = Math.min(epPage, totalPages);
  const slice = list.slice((epPage - 1) * PAGE_SIZE, epPage * PAGE_SIZE);

  const tb = document.getElementById('ep-tbody');
  tb.innerHTML = '';
  if (!slice.length) {
    tb.innerHTML = `<tr><td colspan="6" style="color:var(--faint);padding:24px 14px;">No matching epitopes. Try clearing a filter or searching by cancer (CRC, GBM, AML, melanoma), HERV name, or HLA allele.</td></tr>`;
  }
  slice.forEach(e => {
    const tr = document.createElement('tr');
    tr.className = 'row-click';
    const tissueLine = e.tissues.slice(0, 3).join(', ') || 'Multiple tumors';
    const cellsLine = e.cells && e.cells.length ? `Models: ${e.cells.slice(0, 3).join(', ')}` : 'Check Cell Lines tab';
    const elStr = e.el != null ? ` · EL ${Number(e.el).toFixed(2)}%` : '';
    const inPanel = selectedPanel.has(e.pep);
    tr.innerHTML = `
      <td>
        <span class="pep-seq">${esc(e.pep)}</span>
        <span class="sub mono">${esc(e.hla)}${elStr}</span>
      </td>
      <td>
        <span class="cell-primary">${esc(e.gene)}</span>
        <span class="sub">${esc(e.orf)}</span>
      </td>
      <td>
        <span class="cell-primary">${esc(tissueLine)}</span>
        <span class="sub">${esc(e.trigger)}</span>
      </td>
      <td>
        <span class="cell-primary">${esc(e.evidence)}</span>
        <span class="sub">${esc(cellsLine)}</span>
      </td>
      <td>
        ${safetyHtml(e)}
        <span class="sub">${esc(e.pop_note)}</span>
      </td>
      <td style="text-align:right;vertical-align:middle;">
        <button class="panel-toggle ${inPanel ? 'added' : ''}" onclick="event.stopPropagation();togglePanelPep('${esc(e.pep)}')">${inPanel ? 'Added' : '+ Add'}</button>
      </td>
    `;
    tr.onclick = () => openEpitopeSheet(e);
    tb.appendChild(tr);
  });

  const pager = document.getElementById('ep-pager');
  pager.innerHTML = `<span>Showing ${list.length ? (epPage - 1) * PAGE_SIZE + 1 : 0}–${Math.min(epPage * PAGE_SIZE, list.length)} of ${list.length}</span>
    <div style="display:flex;gap:8px;">
      <button class="btn btn-sm" ${epPage <= 1 ? 'disabled' : ''} id="ep-prev">Previous</button>
      <button class="btn btn-sm" ${epPage >= totalPages ? 'disabled' : ''} id="ep-next">Next</button>
    </div>`;
  if (epPage > 1) document.getElementById('ep-prev').onclick = () => { epPage--; renderEpitopes(); };
  if (epPage < totalPages) document.getElementById('ep-next').onclick = () => { epPage++; renderEpitopes(); };
}

function renderTargetsTable() {
  const byGene = new Map();
  const evOrder = { 'Mass spec confirmed': 0, 'Ribo-seq / polysome': 1, 'Internal transcription (predicted ORF)': 2 };
  filteredEpitopes.forEach(e => {
    let g = byGene.get(e.gene);
    if (!g) {
      g = {
        gene: e.gene, elemType: e.elem_type, orf: e.orf, trigger: e.trigger,
        tissues: new Set(), hlas: new Set(), cells: new Set(),
        topEv: e.evidence, topEvRank: evOrder[e.evidence] ?? 9,
        total: 0, safe: 0, caution: 0, avoid: 0, hprcPct: e.hprc_pct ?? 100, popNote: e.pop_note,
        eps: [],
      };
      byGene.set(e.gene, g);
    }
    g.eps.push(e);
    g.total++;
    if (e.safety === 'Safe') g.safe++;
    else if (e.safety === 'Caution') g.caution++;
    else g.avoid++;
    (e.tissues || []).forEach(t => g.tissues.add(t));
    e._hlas.forEach(h => g.hlas.add(h));
    (e.cells || []).forEach(c => g.cells.add(c));
    const r = evOrder[e.evidence] ?? 9;
    if (r < g.topEvRank) { g.topEvRank = r; g.topEv = e.evidence; }
  });

  const rows = [...byGene.values()];
  const st = SORT_STATE.tgt;
  rows.sort((a, b) => {
    let c = 0;
    if (st.col === 'gene') c = a.gene.localeCompare(b.gene, undefined, { numeric: true });
    else if (st.col === 'tissue') c = ([...a.tissues][0] || '').localeCompare([...b.tissues][0] || '') || a.trigger.localeCompare(b.trigger);
    else if (st.col === 'evidence') c = (a.topEvRank - b.topEvRank) || (b.safe - a.safe);
    else if (st.col === 'donors') c = (a.hprcPct - b.hprcPct) || (a.hlas.size - b.hlas.size);
    else c = (a.safe - b.safe) || (a.total - b.total);
    return c * st.dir;
  });

  document.getElementById('ep-count').textContent = `${rows.length} target${rows.length === 1 ? '' : 's'} (${filteredEpitopes.length} epitopes)`;
  const tb = document.getElementById('tgt-tbody');
  tb.innerHTML = '';
  rows.forEach(g => {
    const tr = document.createElement('tr');
    tr.className = 'row-click';
    const tissueLine = [...g.tissues].slice(0, 3).join(', ') || 'Multiple tumors';
    const flagStr = (g.caution || g.avoid) ? `${g.caution ? g.caution + ' caution' : ''}${g.caution && g.avoid ? ' · ' : ''}${g.avoid ? g.avoid + ' avoid' : ''}` : 'All clean vs. normal proteome';
    const dotCls = g.safe > 0 ? 'dot-ok' : (g.caution > 0 ? 'dot-warn' : 'dot-danger');
    tr.innerHTML = `
      <td><span class="cell-primary">${esc(g.gene)}</span><span class="sub">${esc(g.elemType)} · ${esc(g.orf)}</span></td>
      <td><span class="cell-primary">${esc(tissueLine)}</span><span class="sub">${esc(g.trigger)}</span></td>
      <td><span class="cell-primary">${esc(g.topEv)}</span><span class="sub">${g.cells.size ? 'Models: ' + [...g.cells].slice(0, 3).join(', ') : 'Check Cell Lines tab'}</span></td>
      <td><span class="status"><span class="dot ${dotCls}"></span>${g.safe} safe / ${g.total} total</span><span class="sub">${esc(flagStr)}</span></td>
      <td><span class="cell-primary">${g.hlas.size} HLA allele${g.hlas.size === 1 ? '' : 's'}</span><span class="sub">${esc(g.popNote)}</span></td>
    `;
    tr.onclick = () => {
      document.getElementById('f-q').value = g.gene;
      epPage = 1;
      setFindView('epitopes');
    };
    tb.appendChild(tr);
  });
}

// =====================================================================
// MULTI-EPITOPE PANEL SHORTLIST & COMBINED COVERAGE
// =====================================================================
function computePanelCoverage(eps) {
  const freqs = APP.hlaFreqs?.alleles || {};
  const pops = ['AFR', 'AMR', 'EAS', 'EUR', 'SAS'];
  // Group epitopes by source target gene (same diploid carrier rate per target)
  const byTarget = new Map();
  eps.forEach(e => {
    let t = byTarget.get(e.gene);
    if (!t) { t = { gene: e.gene, anc: e.hprc_anc || { AFR: e.hprc_pct ?? 100, AMR: e.hprc_pct ?? 100, EAS: e.hprc_pct ?? 100, EUR: e.hprc_pct ?? 100, SAS: e.hprc_pct ?? 100 }, hlas: new Set() }; byTarget.set(e.gene, t); }
    e._hlas.forEach(al => { if (freqs[al]) t.hlas.add(al); });
  });
  const allHlas = new Set([...byTarget.values()].flatMap(t => [...t.hlas]));

  const rows = pops.map(p => {
    let hlaMissAll = 1.0;
    allHlas.forEach(al => { hlaMissAll *= (1 - (freqs[al]?.[p] || 0)); });
    const naive = (1 - hlaMissAll) * 100;
    // Combined probability a patient in pop p is eligible for >=1 target in the panel
    let missAllTargets = 1.0;
    byTarget.forEach(t => {
      const fHap = Math.min(1, Math.max(0, (t.anc[p] ?? 100) / 100));
      const dip = 1 - Math.pow(1 - fHap, 2);
      let missHla = 1.0;
      t.hlas.forEach(al => { missHla *= (1 - (freqs[al]?.[p] || 0)); });
      const pTarget = dip * (1 - missHla);
      missAllTargets *= (1 - pTarget);
    });
    return { p, naive, adj: (1 - missAllTargets) * 100 };
  });
  let gMiss = 1.0;
  allHlas.forEach(al => { gMiss *= (1 - (freqs[al]?.Global || 0)); });
  return {
    rows,
    gNaive: (1 - gMiss) * 100,
    gAdj: rows.reduce((a, r) => a + r.adj, 0) / rows.length,
    nTargets: byTarget.size,
    allHlas: [...allHlas],
  };
}

function togglePanelPep(pep) {
  const ep = APP.epitopesByPep[pep];
  if (!ep) return;
  if (selectedPanel.has(pep)) selectedPanel.delete(pep);
  else selectedPanel.set(pep, ep);
  updatePanelBar();
  renderFind();
}

function clearPanel() {
  selectedPanel.clear();
  updatePanelBar();
  renderFind();
}

function updatePanelBar() {
  const bar = document.getElementById('panel-bar');
  if (!selectedPanel.size) { bar.style.display = 'none'; return; }
  const eps = [...selectedPanel.values()];
  const cov = computePanelCoverage(eps);
  bar.style.display = 'flex';
  document.getElementById('panel-bar-info').innerHTML =
    `<strong>Panel shortlist:</strong> ${eps.length} epitope${eps.length === 1 ? '' : 's'} (${cov.nTargets} target${cov.nTargets === 1 ? '' : 's'}) · Est. <strong>${cov.gAdj.toFixed(0)}%</strong> eligible patients across ancestries`;
}

function openPanelCoverage() {
  switchTab('models');
  const sel = document.getElementById('cov-preset');
  if (sel.querySelector('option[value="__panel__"]')) {
    sel.value = '__panel__';
    applyCovPreset();
  }
}

function exportPanelSynthesisTsv() {
  const eps = [...selectedPanel.values()];
  if (!eps.length) return;
  const hdr = ['peptide', 'length', 'mw_da', 'gravy', 'net_charge_pH7_4', 'synthesis_notes', 'hla', 'rank_el', 'gene', 'evidence', 'safety', 'donor_reach', 'closest_normal_gene'];
  const lines = [hdr.join('\t')].concat(eps.map(e => {
    const ch = peptideChemistry(e.pep);
    return [e.pep, ch.len, ch.mw, ch.gravy, ch.charge, ch.note, e.hla_all, e.el ?? '', e.gene, e.evidence, e.safety, e.pop_note, e.closest_gene || ''].join('\t');
  }));
  dlFile(`DarkEpi_panel_${eps.length}_synthesis_order.tsv`, lines.join('\n') + '\n', 'text/tab-separated-values');
}

function renderMirrorSvg(m) {
  const allMz = m.obs.map(p => p[0]).concat(m.pred.map(p => p[0]));
  const minMz = Math.max(80, Math.floor((Math.min(...allMz) - 40) / 50) * 50);
  const maxMz = Math.ceil((Math.max(...allMz) + 40) / 50) * 50;
  const W = 520, H = 240, padL = 38, padR = 14, midY = 110, scaleY = 76;
  const xOf = mz => padL + ((mz - minMz) / Math.max(1, maxMz - minMz)) * (W - padL - padR);

  const obs = m.obs.map(([mz, i]) => {
    const x = xOf(mz), y = midY - i * scaleY;
    const hit = m.pred.some(p => Math.abs(p[0] - mz) <= 0.03);
    return `<line x1="${x.toFixed(1)}" y1="${midY}" x2="${x.toFixed(1)}" y2="${y.toFixed(1)}" stroke="${hit ? '#1c1917' : '#d6d3cc'}" stroke-width="${hit ? 1.6 : 0.9}"/>`;
  }).join('');

  const topSet = new Set([...m.pred].sort((a,b) => b[1] - a[1]).slice(0, 6).map(p => p[2]));
  let lastX = -999, lastY = -999;
  const pred = [...m.pred].sort((a,b) => a[0] - b[0]).map(([mz, i, ann, hit]) => {
    const x = xOf(mz), y = midY + i * scaleY;
    let lbl = '';
    if (topSet.has(ann)) {
      let ly = y + 11;
      if (Math.abs(x - lastX) < 34 && Math.abs(ly - lastY) < 12) ly += 11;
      lastX = x; lastY = ly;
      lbl = `<text x="${x.toFixed(1)}" y="${ly.toFixed(1)}" text-anchor="middle" font-size="8.5" font-family="IBM Plex Mono,monospace" fill="${hit ? '#7f1d3a' : '#78716c'}">${ann}</text>`;
    }
    return `<line x1="${x.toFixed(1)}" y1="${midY}" x2="${x.toFixed(1)}" y2="${y.toFixed(1)}" stroke="${hit ? '#7f1d3a' : '#d6d3cc'}" stroke-width="${hit ? 1.6 : 0.9}"/>${lbl}`;
  }).join('');

  const ticks = [];
  for (let mz = minMz; mz <= maxMz; mz += 150) {
    const x = xOf(mz);
    ticks.push(`<line x1="${x.toFixed(1)}" y1="${midY-2}" x2="${x.toFixed(1)}" y2="${midY+2}" stroke="#78716c"/><text x="${x.toFixed(1)}" y="${H-14}" text-anchor="middle" font-size="9" font-family="IBM Plex Mono,monospace" fill="#78716c">${mz}</text>`);
  }

  return `<svg viewBox="0 0 ${W} ${H}" width="100%" style="display:block;">
    <text x="${padL}" y="14" font-size="10" font-weight="600" fill="#1c1917">&uarr; Observed HLA-I MS2</text>
    <text x="${padL}" y="${H-28}" font-size="10" font-weight="600" fill="#7f1d3a">&darr; Prosit prediction (cosine ${m.cos.toFixed(3)}, ${m.matched} matched ions)</text>
    <line x1="${padL}" y1="${midY}" x2="${W-padR}" y2="${midY}" stroke="#57534e" stroke-width="1"/>
    ${obs}${pred}${ticks.join('')}
    <text x="${W/2}" y="${H-2}" text-anchor="middle" font-size="9.5" fill="#57534e">Fragment m/z</text>
  </svg>`;
}

function openEpitopeSheet(e) {
  const mirror = e.mirror_id ? APP.mirrors.find(m => m.id === e.mirror_id) : null;
  const chem = peptideChemistry(e.pep);
  const inPanel = selectedPanel.has(e.pep);
  const tcr = tcrRiskClass(e.pep.length, e.d_il, e.mm_pos);

  const ancHtml = e.hprc_anc ? `
    <div class="sheet-sec">
      <h4>Population carrier frequency (HPRC)</h4>
      ${['AFR','AMR','EAS','EUR','SAS'].map(p => {
        const v = e.hprc_anc[p] ?? 0;
        return `<div class="bar-row"><span>${p}</span><div class="bar-track"><div class="bar-fill" style="width:${Math.min(100,v).toFixed(1)}%"></div></div><span style="text-align:right;">${v.toFixed(0)}%</span></div>`;
      }).join('')}
    </div>` : '';

  const closestLine = e.closest_pep
    ? `<span class="mono">${highlightDiff(e.pep, e.closest_pep)}</span> in <a href="https://www.uniprot.org/uniprotkb/${esc(e.closest_acc)}" target="_blank" rel="noopener">${esc(e.closest_gene)}</a> (${tcr.label}; ${esc(e.organ_note)})`
    : 'No close match across 20,429 canonical human proteins (≥3 aa different even treating leucine and isoleucine identically).';

  const panQuery = (e.gene || '').replace(/\s*\([^)]*\)/g, '').trim();

  openSheet(e.pep, `${e.gene} · ${e.hla_all}${e.el != null ? ' · %Rank EL ' + Number(e.el).toFixed(2) : ''}`, `
    <div class="sheet-sec">
      <h4>Overview</h4>
      <p class="sheet-p">${esc(e.summary)}</p>
      <dl class="kv">
        <dt>Where expressed</dt><dd>${esc(e.cancer_summary || e.tissues.join(', '))}</dd>
        <dt>Induction trigger</dt><dd>${esc(e.trigger_detail)}</dd>
        <dt>Source ORF</dt><dd>${esc(e.gene)} — ${esc(e.orf)}</dd>
        <dt>Presenting HLA</dt><dd class="mono">${esc(e.hla_all)}${e.el != null ? ` (EL ${Number(e.el).toFixed(2)}%)` : ''}</dd>
        <dt>Donor reach</dt><dd>${esc(e.pop_note)}</dd>
        <dt>Ready cell lines</dt><dd>${e.cells && e.cells.length ? esc(e.cells.join(', ')) : 'See Cell Lines tab'}</dd>
      </dl>
    </div>

    <div class="sheet-sec">
      <h4>Synthesis &amp; assay readiness</h4>
      <dl class="kv">
        <dt>Properties</dt><dd class="mono">${chem.len} aa · MW ${chem.mw} Da · GRAVY ${chem.gravy} · Charge ${chem.charge}</dd>
        <dt>Synthesis notes</dt><dd>${esc(chem.note)}</dd>
      </dl>
    </div>

    ${ancHtml}

    <div class="sheet-sec">
      <h4>Evidence</h4>
      <dl class="kv">
        <dt>Translation</dt><dd>${esc(e.ribo)}</dd>
        <dt>Mass spec</dt><dd>${esc(e.ms)}</dd>
        <dt>Literature</dt><dd>${esc(e.literature)}</dd>
      </dl>
      ${mirror ? `<div class="plot-box">${renderMirrorSvg(mirror)}</div>` : ''}
    </div>

    <div class="sheet-sec">
      <h4>Normal-tissue safety</h4>
      <p class="sheet-p">${safetyHtml(e)} — ${esc(e.safety_note)}</p>
      <p class="note-line" style="font-size:13px;"><strong>Closest normal protein:</strong> ${closestLine}</p>
    </div>

    <div style="display:flex;gap:8px;flex-wrap:wrap;">
      <button class="btn btn-primary btn-sm" onclick="togglePanelPep('${esc(e.pep)}');openEpitopeSheet(APP.epitopesByPep['${esc(e.pep)}'])">${inPanel ? 'Remove from panel' : '+ Add to panel'}</button>
      <button class="btn btn-sm" onclick="navigator.clipboard?.writeText('${esc(e.pep)}')">Copy peptide</button>
      <button class="btn btn-sm" onclick="sendPepToScreener('${esc(e.pep)}')">Run proteome screen</button>
      <a class="btn btn-sm" href="https://dmworstell.github.io/PanDarkDB/#lookup?q=${encodeURIComponent(panQuery)}" target="_blank" rel="noopener">View ORF variation in PanDarkDB &nearr;</a>
    </div>
  `);
}

function exportEpitopesTsv() {
  if (!filteredEpitopes.length) return;
  const hdr = ['peptide', 'length', 'mw_da', 'gravy', 'hla', 'rank_el', 'gene', 'orf', 'tissues', 'trigger', 'evidence', 'safety', 'donor_reach', 'ready_cell_lines', 'closest_normal_gene', 'organ_note'];
  const lines = [hdr.join('\t')].concat(filteredEpitopes.map(e => {
    const ch = peptideChemistry(e.pep);
    return [
      e.pep, ch.len, ch.mw, ch.gravy, e.hla_all, e.el ?? '', e.gene, e.orf, e.tissues.join('; '), e.trigger, e.evidence, e.safety,
      e.pop_note, (e.cells || []).join('; '), e.closest_gene || '', e.organ_note || ''
    ].join('\t');
  }));
  dlFile(`DarkEpi_${filteredEpitopes.length}_epitopes.tsv`, lines.join('\n') + '\n', 'text/tab-separated-values');
}

function exportEpitopesFasta() {
  if (!filteredEpitopes.length) return;
  const txt = filteredEpitopes.map(e => `>${e.pep}|${e.gene}|${e.hla.replace(/\s+/g,'')}|${e.evidence}|${e.safety}\n${e.pep}`).join('\n') + '\n';
  dlFile(`DarkEpi_${filteredEpitopes.length}_epitopes.fasta`, txt, 'text/plain');
}

function sendPepToScreener(pep) {
  closeSheet();
  document.getElementById('pep-input').value = pep;
  switchTab('screen');
  runLiveScreen();
}

// =====================================================================
// TAB 2: SCREEN YOUR OWN PEPTIDES / MULTI-FASTA ORFs
// =====================================================================
function initPepDropzone() {
  const dz = document.getElementById('pep-dropzone');
  if (!dz) return;
  ['dragenter', 'dragover'].forEach(ev => dz.addEventListener(ev, e => { e.preventDefault(); dz.classList.add('dragover'); }));
  ['dragleave', 'drop'].forEach(ev => dz.addEventListener(ev, e => { e.preventDefault(); dz.classList.remove('dragover'); }));
  dz.addEventListener('drop', e => {
    const f = e.dataTransfer?.files?.[0];
    if (f) handlePepFile(f);
  });
}

function handlePepFile(file) {
  if (!file) return;
  const reader = new FileReader();
  reader.onload = () => {
    const raw = String(reader.result || '').trim();
    if (!raw) return;
    if (raw.includes('>')) {
      document.getElementById('pep-input').value = raw;
    } else {
      const lines = raw.split(/\r?\n/).map(l => l.trim()).filter(l => l && !l.startsWith('#'));
      const peps = [];
      for (let i = 0; i < lines.length; i++) {
        const cols = lines[i].split(/[\t,;]+/).map(c => c.trim());
        const hitCol = cols.find(c => /^[ACDEFGHIKLMNPQRSTVWY]{8,}$/i.test(c));
        if (hitCol) peps.push(hitCol.toUpperCase());
      }
      document.getElementById('pep-input').value = peps.length ? peps.join('\n') : raw;
    }
    document.getElementById('screen-meta').textContent = `Loaded ${file.name}`;
    runLiveScreen();
  };
  reader.readAsText(file);
}

function loadDemo(key) {
  document.getElementById('pep-input').value = DEMOS[key];
  if (APP.workerReady) runLiveScreen();
  else APP.pendingScreen = true;
}

// Properly parses multi-FASTA without concatenating across records, and tracks source + aa coordinates
function parsePeptideInput(raw, autoTile, tileLens) {
  const peps = [];
  const metaMap = {};
  const addPep = (p, src, pos) => {
    peps.push(p);
    if (!metaMap[p]) metaMap[p] = { src, pos };
  };
  const tileSeq = (seq, src) => {
    for (const L of tileLens) {
      for (let i = 0; i <= seq.length - L; i++) {
        addPep(seq.slice(i, i + L), src, `${i + 1}–${i + L}`);
      }
    }
  };

  if (raw.includes('>')) {
    let curName = 'FASTA_1';
    let curSeq = [];
    const flush = () => {
      const seq = curSeq.join('').toUpperCase().replace(/[^A-Z]/g, '');
      if (!seq) return;
      if (seq.length >= 8 && seq.length <= 14 && !autoTile) addPep(seq, curName, `1–${seq.length}`);
      else if (seq.length >= 8 && seq.length <= 14) addPep(seq, curName, `1–${seq.length}`);
      else if (seq.length > 14 && autoTile) tileSeq(seq, curName);
    };
    raw.split(/\r?\n/).forEach(l => {
      const t = l.trim();
      if (!t) return;
      if (t.startsWith('>')) {
        flush();
        curName = t.slice(1).trim().split(/\s+/)[0] || 'ORF';
        curSeq = [];
      } else {
        curSeq.push(t);
      }
    });
    flush();
    return { peps, metaMap };
  }

  const lines = raw.split(/\r?\n/).map(l => l.trim()).filter(Boolean);
  for (let idx = 0; idx < lines.length; idx++) {
    const tok = lines[idx].split(/[\s,;|\t]+/)[0].toUpperCase().replace(/[^A-Z]/g, '');
    if (tok.length >= 8 && tok.length <= 14) addPep(tok, 'Input peptide', '');
    else if (tok.length > 14 && autoTile) tileSeq(tok, `Sequence_${idx + 1}`);
  }
  return { peps, metaMap };
}

function runLiveScreen() {
  if (!APP.workerReady) {
    APP.pendingScreen = true;
    document.getElementById('screen-meta').textContent = 'Preparing human proteome index...';
    return;
  }
  const tileMode = document.getElementById('opt-tile-len').value;
  const tileLens = tileMode === '8-11' ? [8, 9, 10, 11] : [parseInt(tileMode, 10) || 9];
  const { peps, metaMap } = parsePeptideInput(document.getElementById('pep-input').value, document.getElementById('opt-tile').checked, tileLens);
  const uniq = [...new Set(peps)];
  if (!uniq.length) {
    document.getElementById('screen-meta').textContent = 'Enter at least one peptide (8–14 aa) or protein sequence.';
    return;
  }
  const MAX_PEPS = 1500;
  APP.lastMetaMap = metaMap;
  APP.lastCapNote = uniq.length > MAX_PEPS ? ` (capped at first ${MAX_PEPS.toLocaleString()} of ${uniq.length.toLocaleString()} unique peptides)` : '';
  const batch = uniq.slice(0, MAX_PEPS);
  const btn = document.getElementById('btn-run-screen');
  btn.disabled = true;
  btn.textContent = `Checking ${batch.length}...`;
  APP.worker.postMessage({ type: 'SCREEN', reqId: Date.now(), peptides: batch });
}

function highlightDiff(query, hitPep) {
  const qa = query.replace(/I/g, 'L'), hb = hitPep.replace(/I/g, 'L');
  return [...hitPep].map((ch, i) => qa[i] !== hb[i] ? `<span class="pep-mm">${ch}</span>` : ch).join('');
}

function plainOrganRisk(hpa) {
  if (!hpa) return '<span class="note-line">Not detected in HPA single-cell atlas</span>';
  const vit = (hpa.v && hpa.v.length) ? hpa.v : (hpa.t || []);
  if (!vit.length) return '<span class="note-line">Low across vital organs</span>';
  const [topOrg, topVal] = vit[0];
  const others = vit.slice(1, 3).map(([o]) => o).join(', ');
  if (topVal >= 100) return `<span style="color:var(--danger);font-weight:500;">High in ${esc(topOrg)}</span>${others ? `<span class="sub">Also in ${esc(others)}</span>` : ''}`;
  if (topVal >= 25) return `<span style="color:var(--warn);font-weight:500;">Elevated in ${esc(topOrg)}</span>${others ? `<span class="sub">Also in ${esc(others)}</span>` : ''}`;
  return `Low in vital organs<span class="sub">Highest: ${esc(topOrg)}</span>`;
}

function openScreenDetailSheet(pep) {
  const x = APP.lastResults.find(r => r.pep === pep);
  if (!x) return;
  const chem = peptideChemistry(x.pep);
  const known = APP.epitopesByPep[x.pep];
  const topTcr = tcrRiskClass(x.pep.length, x.d_il, x.hits[0]?.mmPos);

  const hitsHtml = x.hits.length
    ? `<div class="table-surface"><table>
        <thead><tr><th>Matched Peptide</th><th>Human Protein</th><th>TCR Risk &amp; Organs</th></tr></thead>
        <tbody>${x.hits.map(h => {
          const rsk = tcrRiskClass(x.pep.length, x.d_il, h.mmPos);
          return `<tr>
            <td class="mono">${highlightDiff(x.pep, h.pep)}</td>
            <td><a href="https://www.uniprot.org/uniprotkb/${esc(h.acc)}" target="_blank" rel="noopener"><strong>${esc(h.gene)}</strong></a><span class="sub mono">${esc(h.acc)} · aa ${h.pos}</span></td>
            <td><strong>${esc(rsk.label)}</strong><div style="margin-top:3px;">${plainOrganRisk(h.hpa)}</div></td>
          </tr>`;
        }).join('')}</tbody>
      </table></div>`
    : `<p class="note-line">No match within 2 amino-acid substitutions across all 20,429 reviewed human Swiss-Prot proteins (even treating I = L).</p>`;

  openSheet(x.pep, `${topTcr.label}${x.meta?.src ? ' · ' + x.meta.src + (x.meta.pos ? ' (aa ' + x.meta.pos + ')' : '') : ''}`, `
    <div class="sheet-sec">
      <h4>Synthesis &amp; assay readiness</h4>
      <dl class="kv">
        <dt>Properties</dt><dd class="mono">${chem.len} aa · MW ${chem.mw} Da · GRAVY ${chem.gravy} · Charge ${chem.charge}</dd>
        <dt>Synthesis notes</dt><dd>${esc(chem.note)}</dd>
        ${x.meta?.src ? `<dt>Input source</dt><dd class="mono">${esc(x.meta.src)}${x.meta.pos ? ` (aa ${esc(x.meta.pos)})` : ''}</dd>` : ''}
      </dl>
    </div>

    ${known ? `<div class="sheet-sec"><h4>In DarkEpi catalog</h4>
      <p class="sheet-p">Matched curated epitope from <strong>${esc(known.gene)}</strong> (${esc(known.hla_all)} · ${esc(known.evidence)}).</p>
      <button class="btn btn-primary btn-sm" onclick="openEpitopeSheet(APP.epitopesByPep['${esc(known.pep)}'])">Open full DarkEpi record</button>
    </div>` : ''}

    <div class="sheet-sec">
      <h4>Closest normal human proteins (up to 4 shown)</h4>
      ${hitsHtml}
    </div>
  `);
}

function renderScreenTable() {
  const filt = document.getElementById('res-filter').value;
  let rows = APP.lastResults.filter(x => {
    if (!filt) return true;
    if (filt === 'SAFE') return x.d_il >= 2;
    return x.d_il <= 1;
  });
  const st = SORT_STATE.screen;
  const maxVital = x => {
    const h = x.hits[0]?.hpa;
    const vit = h ? (h.v?.length ? h.v : h.t) : null;
    return vit && vit.length ? Number(vit[0][1]) : -1;
  };
  rows.sort((a, b) => {
    let c = 0;
    if (st.col === 'pep') c = a.pep.localeCompare(b.pep);
    else if (st.col === 'match') c = (a.hits[0]?.gene || 'zzz').localeCompare(b.hits[0]?.gene || 'zzz');
    else if (st.col === 'organ') c = maxVital(b) - maxVital(a);
    else {
      const ra = tcrRiskClass(a.pep.length, a.d_il, a.hits[0]?.mmPos).severity;
      const rb = tcrRiskClass(b.pep.length, b.d_il, b.hits[0]?.mmPos).severity;
      c = (ra - rb) || a.pep.localeCompare(b.pep);
    }
    return c * st.dir;
  });
  updateSortHeaders('screen');
  document.getElementById('screen-results').style.display = 'block';
  const nClean = APP.lastResults.filter(x => x.d_il >= 2).length;
  const nFlag = APP.lastResults.length - nClean;
  document.getElementById('screen-heading').textContent = `${nClean} clean · ${nFlag} close to a normal protein`;

  document.getElementById('screen-tbody').innerHTML = rows.map(x => {
    const top = x.hits[0];
    const rsk = tcrRiskClass(x.pep.length, x.d_il, top?.mmPos);
    const known = APP.epitopesByPep[x.pep];
    const assess = x.d_il === 0
      ? '<span class="status"><span class="dot dot-danger"></span>Exact human match</span>'
      : (x.d_il === 1
        ? `<span class="status"><span class="dot ${rsk.severity === 1 ? 'dot-danger' : 'dot-warn'}"></span>Close match (1 aa)</span><span class="sub">${esc(rsk.label)}</span>`
        : '<span class="status"><span class="dot dot-ok"></span>Clean</span>');
    const srcSub = x.meta?.pos ? `${x.meta.src} · aa ${x.meta.pos}` : (x.meta?.src && x.meta.src !== 'Input peptide' ? x.meta.src : '');
    const pepCell = `<span class="pep-seq">${esc(x.pep)}</span>${known ? '<span class="tag-mini">In DarkEpi</span>' : ''}${srcSub ? `<span class="sub mono">${esc(srcSub)}</span>` : ''}`;
    if (!top) {
      return `<tr class="row-click" onclick="openScreenDetailSheet('${esc(x.pep)}')">
        <td>${pepCell}</td>
        <td>${assess}</td>
        <td class="note-line">No close match in human proteome</td>
        <td class="note-line">—</td>
      </tr>`;
    }
    const moreHits = x.hits.length > 1 ? ` · +${x.hits.length - 1} more` : '';
    return `<tr class="row-click" onclick="openScreenDetailSheet('${esc(x.pep)}')">
      <td>${pepCell}</td>
      <td>${assess}</td>
      <td>
        <span class="mono" style="letter-spacing:0.04em;">${highlightDiff(x.pep, top.pep)}</span>
        <span class="sub"><a href="https://www.uniprot.org/uniprotkb/${esc(top.acc)}" onclick="event.stopPropagation()" target="_blank" rel="noopener">${esc(top.gene)}</a>${top.mmPos.length ? ` · diff at P${top.mmPos.join(', P')}` : ' · identical (I=L)'}${moreHits}</span>
      </td>
      <td>${plainOrganRisk(top.hpa)}</td>
    </tr>`;
  }).join('');
}

function exportScreenTsv() {
  if (!APP.lastResults.length) return;
  const hdr = ['peptide', 'source', 'aa_pos', 'mw_da', 'gravy', 'synthesis_notes', 'assessment', 'tcr_risk', 'aa_diff_IL', 'in_darkepi', 'closest_normal_peptide', 'gene', 'uniprot', 'top_normal_cell_types'];
  const lines = [hdr.join('\t')].concat(APP.lastResults.map(x => {
    const t = x.hits[0];
    const ch = peptideChemistry(x.pep);
    const rsk = tcrRiskClass(x.pep.length, x.d_il, t?.mmPos);
    const hpaStr = t && t.hpa ? (t.hpa.v.length ? t.hpa.v : t.hpa.t).map(([c,v]) => `${c}:${v}`).join('; ') : '';
    const lbl = x.d_il === 0 ? 'Exact human match' : (x.d_il === 1 ? 'Close match (1 aa)' : 'Clean');
    return [x.pep, x.meta?.src || '', x.meta?.pos || '', ch.mw, ch.gravy, ch.note, lbl, rsk.label, x.d_label, APP.epitopesByPep[x.pep] ? 'yes' : 'no', t ? t.pep : '', t ? t.gene : '', t ? t.acc : '', hpaStr].join('\t');
  }));
  dlFile('DarkEpi_screen_results.tsv', lines.join('\n') + '\n', 'text/tab-separated-values');
}

// =====================================================================
// TAB 3: COVERAGE (ALL 87 TARGETS + CUSTOM PANEL) & CELL LINES
// =====================================================================
function populateCcleSelect() {
  const sel = document.getElementById('ccle-orf');
  Object.keys(APP.ccle.epitope_matrix).forEach(k => {
    const o = document.createElement('option');
    o.value = k; o.textContent = k.replace(/_/g, ' ');
    sel.appendChild(o);
  });
}

function cleanGt(raw) {
  return String(raw || '')
    .replace(/VERIFIED_AIM_A_CARRIER|VERIFIED_CARRIER/g, 'Verified carrier')
    .replace(/PUTATIVE_HOM_ALT_DEL7/g, 'Candidate carrier (del7)')
    .replace(/HOM_REF/g, 'Reference allele')
    .replace(/HET_CARRIER|HET/g, 'Heterozygous carrier')
    .replace(/NO_COV/g, 'Low coverage')
    .replace(/_/g, ' ');
}

function jumpToCellLineHlas(cellName) {
  const hObj = APP.ccle.hla_types[cellName];
  if (!hObj) return;
  const alleles = new Set();
  ['A', 'B', 'C'].forEach(loc => (hObj[loc] || []).forEach(v => alleles.add(`HLA-${loc}*${v}`)));
  activeCellHlaFilter = { cell: cellName, alleles };
  const banner = document.getElementById('cell-hla-banner');
  banner.style.display = 'flex';
  banner.innerHTML = `<span><strong>Filtered to ${esc(cellName)} HLA-I genotype:</strong> <span class="mono">${esc([...alleles].map(a => a.replace('HLA-','')).join(', '))}</span></span>
    <button class="btn btn-sm" onclick="clearCellHlaFilter()">Clear cell-line filter</button>`;
  document.getElementById('f-q').value = '';
  epPage = 1;
  switchTab('find');
  renderFind();
}

function renderCcleTable() {
  const orfF = document.getElementById('ccle-orf').value;
  const hlaQ = document.getElementById('ccle-hla-q').value.trim().toUpperCase();
  const cellRaw = document.getElementById('ccle-cell-q').value.trim().toUpperCase();
  const cellTokens = cellRaw ? cellRaw.split(/[\s,;]+/).filter(Boolean).map(t => t.replace(/[^A-Z0-9]/g, '')) : [];
  const verA = document.getElementById('ccle-verified-a').checked;

  const rows = [];
  for (const [orf, cellMap] of Object.entries(APP.ccle.epitope_matrix)) {
    if (orfF && orf !== orfF) continue;
    for (const [cell, info] of Object.entries(cellMap)) {
      const allelesStr = info.alleles.join(', ');
      if (hlaQ && !allelesStr.toUpperCase().includes(hlaQ)) continue;
      if (cellTokens.length) {
        const normCell = cell.toUpperCase().replace(/[^A-Z0-9]/g, '');
        if (!cellTokens.some(t => normCell.includes(t))) continue;
      }
      const gtObj = APP.ccle.aim_a_genotypes[cell];
      let gtSummary = '';
      if (gtObj && gtObj.loci) {
        gtSummary = Object.entries(gtObj.loci).map(([k, v]) => `${k.split('_').slice(-1)[0]}: ${cleanGt(v.gt)}`).join(' · ');
      }
      if (verA && !gtSummary) continue;
      rows.push({ orf, cell, allelesStr, gtSummary, top3: info.top3 });
    }
  }
  const st = SORT_STATE.ccle;
  rows.sort((a, b) => {
    let c = 0;
    if (st.col === 'cell') c = a.cell.localeCompare(b.cell);
    else if (st.col === 'hla') c = a.allelesStr.localeCompare(b.allelesStr);
    else c = a.orf.localeCompare(b.orf) || a.cell.localeCompare(b.cell);
    return c * st.dir;
  });
  filteredCcle = rows;
  updateSortHeaders('ccle');
  document.getElementById('ccle-count').textContent = `${rows.length} matched cell lines`;
  document.getElementById('ccle-tbody').innerHTML = rows.map(r => {
    const peps = r.top3.map(([el, al, pep]) => {
      const hasRec = Boolean(APP.epitopesByPep[pep]);
      const click = hasRec ? `openEpitopeSheet(APP.epitopesByPep['${esc(pep)}'])` : `sendPepToScreener('${esc(pep)}')`;
      return `<button class="pep-link" onclick="${click}">${esc(pep)}</button> <span class="note-line">(${esc(al.replace('HLA-',''))})</span>`;
    }).join('<br/>');
    const hasHlaObj = Boolean(APP.ccle.hla_types[r.cell]);
    return `<tr>
      <td><span class="cell-primary">${esc(r.orf.split('_')[0])}</span><span class="sub">${esc(r.orf.replace(/_/g, ' '))}</span></td>
      <td>
        <span class="mono" style="font-weight:600;">${esc(r.cell)}</span>
        ${r.gtSummary ? `<span class="sub">${esc(r.gtSummary)}</span>` : ''}
        ${hasHlaObj ? `<span class="sub"><button class="pep-link" style="font-family:var(--font);font-size:11.5px;" onclick="jumpToCellLineHlas('${esc(r.cell)}')">Match all epitopes for this line &rarr;</button></span>` : ''}
      </td>
      <td class="mono" style="font-size:12px;color:var(--muted);">${esc(r.allelesStr.replace(/HLA-/g,''))}</td>
      <td>${peps}</td>
    </tr>`;
  }).join('');
}

function exportCcleTsv() {
  if (!filteredCcle.length) return;
  const hdr = ['target_orf', 'cell_line', 'hla_genotype', 'carrier_status', 'top_epitopes'];
  const lines = [hdr.join('\t')].concat(filteredCcle.map(r => [
    r.orf, r.cell, r.allelesStr, r.gtSummary || 'Conserved ORF',
    r.top3.map(([el, al, p]) => `${p}(${al}:${el}%)`).join('; ')
  ].join('\t')));
  dlFile(`DarkEpi_CCLE_${filteredCcle.length}_models.tsv`, lines.join('\n') + '\n', 'text/tab-separated-values');
}

function buildHlaCheckboxes() {
  const alleles = Object.keys(APP.hlaFreqs.alleles);
  document.getElementById('hla-checkboxes').innerHTML = alleles.map(al => `
    <label class="hla-opt"><input type="checkbox" class="cov-hla" value="${al}" checked onchange="recalcCoverage()" /> ${al.replace('HLA-','')}</label>
  `).join('');
}

// Dynamically build presets for ALL targets in DarkEpi + Custom Selected Panel!
let DYNAMIC_PRESETS = {};
function populateCoveragePresets() {
  const sel = document.getElementById('cov-preset');
  const prevVal = sel.value;
  const knownHlas = new Set(Object.keys(APP.hlaFreqs.alleles));
  DYNAMIC_PRESETS = {};

  const byGene = new Map();
  APP.epitopes.forEach(e => {
    let g = byGene.get(e.gene);
    if (!g) {
      g = { gene: e.gene, orf: e.orf, trigger: e.trigger, anc: e.hprc_anc, hprcPct: e.hprc_pct ?? 100, popNote: e.pop_note, hlas: new Set(), safeHlas: new Set(), nSafe: 0, nTot: 0 };
      byGene.set(e.gene, g);
    }
    g.nTot++;
    if (e.safety === 'Safe') g.nSafe++;
    e._hlas.forEach(al => {
      if (knownHlas.has(al)) {
        g.hlas.add(al);
        if (e.safety === 'Safe') g.safeHlas.add(al);
      }
    });
  });

  const opts = [];
  if (selectedPanel.size > 0) {
    opts.push(`<option value="__panel__">My Selected Panel (${selectedPanel.size} epitopes)</option>`);
  }
  const sortedGenes = [...byGene.values()].sort((a, b) => (b.nSafe - a.nSafe) || a.gene.localeCompare(b.gene));
  sortedGenes.forEach(g => {
    const key = `gene:${g.gene}`;
    const anc = g.anc || { AFR: g.hprcPct, AMR: g.hprcPct, EAS: g.hprcPct, EUR: g.hprcPct, SAS: g.hprcPct };
    const useHlas = g.safeHlas.size ? [...g.safeHlas] : [...g.hlas];
    DYNAMIC_PRESETS[key] = {
      afr: Number(anc.AFR ?? g.hprcPct).toFixed(1),
      amr: Number(anc.AMR ?? g.hprcPct).toFixed(1),
      eas: Number(anc.EAS ?? g.hprcPct).toFixed(1),
      eur: Number(anc.EUR ?? g.hprcPct).toFixed(1),
      sas: Number(anc.SAS ?? g.hprcPct).toFixed(1),
      hlas: useHlas.length ? useHlas : ['HLA-A*02:01'],
      note: `${g.gene} (${g.orf}) — ${g.nSafe} safe / ${g.nTot} total epitopes · ${g.popNote}.`,
    };
    opts.push(`<option value="${esc(key)}">${esc(g.gene)} (${g.nSafe} safe epitopes · ${esc(g.popNote)})</option>`);
  });

  sel.innerHTML = opts.join('');
  if (prevVal && sel.querySelector(`option[value="${CSS.escape(prevVal)}"]`)) sel.value = prevVal;
  else if (selectedPanel.size > 0) sel.value = '__panel__';
  else if (DYNAMIC_PRESETS['gene:ERVV-2']) sel.value = 'gene:ERVV-2';
}

function applyCovPreset() {
  const val = document.getElementById('cov-preset').value;
  const singleBox = document.getElementById('cov-single-controls');
  const panelBox = document.getElementById('cov-panel-list');

  if (val === '__panel__' && selectedPanel.size > 0) {
    singleBox.style.display = 'none';
    panelBox.style.display = 'block';
    const eps = [...selectedPanel.values()];
    panelBox.innerHTML = `<div style="font-size:12.5px;color:var(--faint);margin-bottom:8px;">Selected panel epitopes (${eps.length})</div>` +
      eps.map(e => `<div style="display:flex;justify-content:space-between;align-items:center;padding:6px 10px;border:1px solid var(--line);border-radius:6px;margin-bottom:6px;background:var(--bg);font-size:12.5px;">
        <span><strong class="mono">${esc(e.pep)}</strong> · ${esc(e.gene)} <span class="note-line">(${esc(e.hla)})</span></span>
        <button class="pep-link" style="font-family:var(--font);" onclick="togglePanelPep('${esc(e.pep)}');populateCoveragePresets();applyCovPreset()">Remove</button>
      </div>`).join('') +
      `<div style="margin-top:10px;"><button class="btn btn-sm" onclick="exportPanelSynthesisTsv()">Download synthesis sheet (TSV)</button></div>`;
    recalcCoverage();
    return;
  }

  singleBox.style.display = 'block';
  panelBox.style.display = 'none';
  const p = DYNAMIC_PRESETS[val];
  if (!p) return;
  ['afr','amr','eas','eur','sas'].forEach(k => document.getElementById(`cov-${k}`).value = p[k]);
  document.querySelectorAll('.cov-hla').forEach(cb => cb.checked = p.hlas.includes(cb.value));
  document.getElementById('cov-note').textContent = p.note;
  recalcCoverage();
}

function recalcCoverage() {
  const val = document.getElementById('cov-preset').value;
  let rows, gNaive, gAdj, hlaCount;

  if (val === '__panel__' && selectedPanel.size > 0) {
    const eps = [...selectedPanel.values()];
    const cov = computePanelCoverage(eps);
    rows = cov.rows; gNaive = cov.gNaive; gAdj = cov.gAdj; hlaCount = cov.allHlas.length;
    document.getElementById('cov-note').textContent = `Combined coverage across ${eps.length} selected epitopes (${cov.nTargets} targets, ${hlaCount} HLA-I alleles), weighted by each target's diploid HPRC carrier frequency.`;
  } else {
    const selHlas = [...document.querySelectorAll('.cov-hla:checked')].map(cb => cb.value);
    const freqs = APP.hlaFreqs.alleles;
    const pops = ['AFR', 'AMR', 'EAS', 'EUR', 'SAS'];
    const hprcMap = {
      AFR: (parseFloat(document.getElementById('cov-afr').value) || 0) / 100,
      AMR: (parseFloat(document.getElementById('cov-amr').value) || 0) / 100,
      EAS: (parseFloat(document.getElementById('cov-eas').value) || 0) / 100,
      EUR: (parseFloat(document.getElementById('cov-eur').value) || 0) / 100,
      SAS: (parseFloat(document.getElementById('cov-sas').value) || 0) / 100,
    };
    const hlaCov = pop => {
      let miss = 1.0;
      for (const al of selHlas) miss *= (1.0 - (freqs[al][pop] || 0));
      return (1.0 - miss) * 100;
    };
    rows = pops.map(p => {
      const naive = hlaCov(p);
      const dip = 1 - Math.pow(1 - Math.min(1, Math.max(0, hprcMap[p])), 2);
      return { p, naive, adj: naive * dip };
    });
    gNaive = hlaCov('Global');
    gAdj = rows.reduce((a, r) => a + r.adj, 0) / rows.length;
    hlaCount = selHlas.length;
  }

  document.getElementById('cov-headline').innerHTML = `
    <div><div class="cov-big accent">${gAdj.toFixed(0)}%</div><div class="cov-lbl">Estimated eligible patients</div></div>
    <div><div class="cov-big">${gNaive.toFixed(0)}%</div><div class="cov-lbl">HLA-only estimate (${hlaCount} alleles)</div></div>
  `;

  const svgRows = rows.map((r, i) => {
    const y = 26 + i * 34;
    const wn = (r.naive / 100) * 300, wa = (r.adj / 100) * 300;
    return `
      <text x="0" y="${y + 13}" font-size="11.5" font-weight="600" font-family="IBM Plex Mono,monospace" fill="#57534e">${r.p}</text>
      <rect x="42" y="${y}" width="300" height="7" rx="2" fill="#f4f3ef"/>
      <rect x="42" y="${y}" width="${wn.toFixed(1)}" height="7" rx="2" fill="#d6d3cc"/>
      <rect x="42" y="${y + 10}" width="300" height="10" rx="2" fill="#f4f3ef"/>
      <rect x="42" y="${y + 10}" width="${wa.toFixed(1)}" height="10" rx="2" fill="#7f1d3a"/>
      <text x="352" y="${y + 18}" font-size="11.5" font-weight="600" font-family="IBM Plex Mono,monospace" fill="#1c1917">${r.adj.toFixed(0)}%</text>
    `;
  }).join('');

  document.getElementById('cov-chart').innerHTML = `
    <svg viewBox="0 0 400 202" width="100%" style="display:block;">
      <text x="42" y="13" font-size="10.5" fill="#78716c">Gray = HLA only · Burgundy = ORF carrier &times; HLA</text>
      ${svgRows}
    </svg>`;
}

function openSheet(title, sub, html) {
  document.getElementById('sheet-title').textContent = title;
  document.getElementById('sheet-sub').textContent = sub;
  document.getElementById('sheet-body').innerHTML = html;
  document.getElementById('backdrop').classList.add('open');
  document.getElementById('sheet').classList.add('open');
}
function closeSheet() {
  document.getElementById('backdrop').classList.remove('open');
  document.getElementById('sheet').classList.remove('open');
}
document.addEventListener('keydown', e => { if (e.key === 'Escape') closeSheet(); });

init();
