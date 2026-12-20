// DarkEpi — Discovery-First Dark-Genome Epitope Finder, Panel Planner & Off-Target Screener
const APP = {
  epitopes: [], epitopesById: {}, epitopesByPepList: {}, targets: [], mirrors: [], ccle: null, hlaFreqs: null, expr: null, scrnaHerv: null,
  worker: null, workerReady: false, lastResults: [], lastMetaMap: {}, pendingScreen: false,
};
const DE_BUILD_DATE = '2026-12-18';
const DE_RELEASE_ID = '2026-12-18-c3610361';
const DE_MANIFEST_URL = 'https://dmworstell.github.io/DarkEpi/data/manifest.json';
const REQ_ANC_GROUPS = ['AFR', 'AMR', 'EAS', 'EUR', 'SAS'];
let covInputOrigin = 'release_preset';
let covHlaOrigin = 'release_preset';
const EXPR_UI = { gtexSort: 'organ', gtexScale: 'log', tcgaMetric: 'pct', tcgaSort: 'val' };

function closeDeInlineMenus() {
  document.querySelectorAll('details.inline-menu[open]').forEach(d => d.removeAttribute('open'));
}
document.addEventListener('click', e => {
  if (!e.target.closest('details.inline-menu')) closeDeInlineMenus();
});

async function copyTextSafe(text) {
  const str = String(text ?? '');
  try {
    if (navigator.clipboard && typeof navigator.clipboard.writeText === 'function') {
      await navigator.clipboard.writeText(str);
      return true;
    }
  } catch (_) {}
  try {
    const ta = document.createElement('textarea');
    ta.value = str;
    ta.setAttribute('readonly', '');
    ta.style.position = 'fixed';
    ta.style.left = '-9999px';
    document.body.appendChild(ta);
    ta.select();
    const ok = document.execCommand('copy');
    document.body.removeChild(ta);
    return Boolean(ok);
  } catch (_) {
    return false;
  }
}

function showDeCopyNotice(msg) {
  const el = document.getElementById('de-view-copy-notice');
  if (!el) return;
  if (!msg) { el.style.display = 'none'; el.textContent = ''; return; }
  el.textContent = msg;
  el.style.display = 'flex';
  clearTimeout(el._t);
  el._t = setTimeout(() => { el.style.display = 'none'; }, 7000);
}

function stableAncKey(anc) {
  if (!anc || typeof anc !== 'object') return 'null';
  return JSON.stringify(REQ_ANC_GROUPS.map(g => anc[g] == null ? null : Number(anc[g])));
}

function getSourceOrfId(e) {
  if (e.source_orf_id) return e.source_orf_id;
  const sl = s => String(s || '').trim().replace(/[^A-Za-z0-9._-]+/g, '_').replace(/^_+|_+$/g, '');
  return `${sl(e.gene)}__${sl(e.tx || 'no_tx')}__${sl(e.orf || 'orf')}`;
}

function cmpDeterministicEp(a, b) {
  return String(a.gene || '').localeCompare(String(b.gene || ''))
    || String(a.orf || '').localeCompare(String(b.orf || ''))
    || String(a.tx || '').localeCompare(String(b.tx || ''))
    || String(a.id || '').localeCompare(String(b.id || ''));
}

function fmtPctLabel(v) {
  if (v == null) return 'Not estimated';
  const n = Number(v);
  return Number.isFinite(n) ? `${n.toFixed(1)}%` : 'Not estimated';
}

const TCGA_FULL_NAMES = {
  ACC: 'Adrenocortical carcinoma', BLCA: 'Bladder urothelial', BRCA: 'Breast invasive',
  CESC: 'Cervical squamous / adeno', CHOL: 'Cholangiocarcinoma', COAD: 'Colon adenocarcinoma',
  DLBC: 'Diffuse large B-cell lymphoma', ESCA: 'Esophageal carcinoma', GBM: 'Glioblastoma multiforme',
  HNSC: 'Head & neck squamous', KICH: 'Kidney chromophobe', KIRC: 'Kidney clear cell',
  KIRP: 'Kidney papillary', LAML: 'Acute myeloid leukemia', LGG: 'Lower-grade glioma',
  LIHC: 'Liver hepatocellular', LUAD: 'Lung adenocarcinoma', LUSC: 'Lung squamous',
  MESO: 'Mesothelioma', OV: 'Ovarian serous', PAAD: 'Pancreatic adenocarcinoma',
  PCPG: 'Pheochromocytoma / paraganglioma', PRAD: 'Prostate adenocarcinoma', READ: 'Rectal adenocarcinoma',
  SARC: 'Sarcoma', SKCM: 'Skin cutaneous melanoma', STAD: 'Stomach adenocarcinoma',
  TGCT: 'Testicular germ cell', THCA: 'Thyroid carcinoma', THYM: 'Thymoma',
  UCEC: 'Uterine corpus endometrial', UCS: 'Uterine carcinosarcoma', UVM: 'Uveal melanoma',
};

function classifyGtexTissue(name) {
  const s = String(name || '');
  if (/^Brain/i.test(s)) return { grp: 'Brain / CNS', ord: 1, col: '#eab308' };
  if (/^Nerve|^Pituitary/i.test(s)) return { grp: 'Nerve / Pituitary', ord: 2, col: '#ca8a04' };
  if (/^Whole Blood|^Cells - EBV|^Spleen/i.test(s)) return { grp: 'Blood / Immune', ord: 3, col: '#db2777' };
  if (/^Heart|^Artery/i.test(s)) return { grp: 'Heart / Vascular', ord: 4, col: '#dc2626' };
  if (/^Muscle/i.test(s)) return { grp: 'Skeletal Muscle', ord: 5, col: '#9333ea' };
  if (/^Lung/i.test(s)) return { grp: 'Lung', ord: 6, col: '#16a34a' };
  if (/^Liver|^Kidney|^Bladder|^Pancreas/i.test(s)) return { grp: 'Liver / Kidney / Pancreas', ord: 7, col: '#0f766e' };
  if (/^Colon|^Esophagus|^Stomach|^Small Intestine|^Minor Salivary/i.test(s)) return { grp: 'GI / Digestive', ord: 8, col: '#b45309' };
  if (/^Adrenal|^Thyroid/i.test(s)) return { grp: 'Endocrine', ord: 9, col: '#ea580c' };
  if (/^Testis/i.test(s)) return { grp: 'Testis (immune-privileged)', ord: 10, col: '#6d28d9' };
  if (/^Ovary|^Uterus|^Vagina|^Cervix|^Fallopian|^Prostate|^Breast/i.test(s)) return { grp: 'Reproductive / Breast', ord: 11, col: '#7c3aed' };
  return { grp: 'Skin / Adipose / Connective', ord: 12, col: '#2563eb' };
}

async function fetchJsonMaybeGz(url) {
  const res = await fetch(url);
  if (!res.ok) throw new Error(`HTTP ${res.status}`);
  if (url.includes('.gz') && typeof DecompressionStream !== 'undefined') {
    const ds = new DecompressionStream('gzip');
    const txt = await new Response(res.body.pipeThrough(ds)).text();
    return JSON.parse(txt);
  }
  return res.json();
}

function shortBiotypeBadge(e) {
  const bt = e.gene_biotype || e.elem_type || '';
  if (!bt) return '';
  let cls = 'biotype-pill';
  if (/herv|retro|line-1/i.test(bt)) cls += ' is-herv';
  else if (/lncrna|lincrna|antisense|non-coding/i.test(bt)) cls += ' is-lnc';
  const short = bt
    .replace('Intergenic lncRNA (lincRNA)', 'lincRNA')
    .replace('Long non-coding RNA (lncRNA)', 'lncRNA')
    .replace('Non-coding transcript (lncRNA)', 'lncRNA')
    .replace('Endogenous retrovirus (HERV)', 'HERV')
    .replace('HERV-K (HML-2) retrovirus', 'HERV-K HML-2')
    .replace('LINE-1 retrotransposon', 'LINE-1')
    .replace("5' UTR upstream ORF (uORF)", 'uORF')
    .replace("3' UTR downstream ORF (dORF)", 'dORF')
    .replace('Alternative-frame ORF (intORF)', 'intORF')
    .replace('Protein-coding host gene (non-canonical ORF)', 'Protein-coding (ncORF)');
  return `<span class="${cls}">${esc(short)}</span>`;
}

let DE_TIP_EL = null;
function initDarkEpiHoverTip() {
  if (DE_TIP_EL) return;
  DE_TIP_EL = document.createElement('div');
  DE_TIP_EL.id = 'de-tip';
  DE_TIP_EL.className = 'de-tip';
  DE_TIP_EL.setAttribute('role', 'tooltip');
  document.body.appendChild(DE_TIP_EL);

  let activeTarget = null;
  let savedSvgTitle = null;
  const showTip = (raw, x, y) => {
    if (!raw) return;
    const parts = String(raw).split('||').map(s => s.trim()).filter(Boolean);
    if (!parts.length) return;
    DE_TIP_EL.innerHTML = `<div class="dt-title">${esc(parts[0])}</div>` +
      parts.slice(1).map(l => `<div class="dt-line">${esc(l)}</div>`).join('');
    DE_TIP_EL.classList.add('open');
    posTip(x, y);
  };
  const posTip = (x, y) => {
    const r = DE_TIP_EL.getBoundingClientRect();
    const vw = window.innerWidth, vh = window.innerHeight;
    let lx = x + 14, ly = y + 14;
    if (lx + r.width > vw - 10) lx = Math.max(8, x - r.width - 14);
    if (ly + r.height > vh - 10) ly = Math.max(8, y - r.height - 14);
    DE_TIP_EL.style.transform = `translate3d(${Math.round(lx)}px, ${Math.round(ly)}px, 0)`;
  };
  const hideTip = () => {
    DE_TIP_EL.classList.remove('open');
    if (savedSvgTitle) {
      savedSvgTitle.node.textContent = savedSvgTitle.text;
      savedSvgTitle = null;
    }
    activeTarget = null;
  };
  const findTipSource = el => {
    if (!el || el.nodeType !== 1) return null;
    const dt = el.closest('[data-tip]');
    if (dt && dt.getAttribute('data-tip')) return { el: dt, text: dt.getAttribute('data-tip'), svgTitle: null };
    const svg = el.closest('svg');
    if (svg) {
      let cur = el;
      while (cur && cur !== svg) {
        const tn = [...cur.children].find(c => c.tagName && c.tagName.toLowerCase() === 'title');
        if (tn && tn.textContent && tn.textContent.trim()) {
          return { el: cur, text: tn.textContent.trim(), svgTitle: tn };
        }
        cur = cur.parentElement;
      }
    }
    return null;
  };
  document.addEventListener('pointerover', ev => {
    const src = findTipSource(ev.target);
    if (!src) { if (activeTarget) hideTip(); return; }
    if (activeTarget !== src.el) {
      hideTip();
      activeTarget = src.el;
      if (src.svgTitle) {
        savedSvgTitle = { node: src.svgTitle, text: src.svgTitle.textContent };
        src.svgTitle.textContent = '';
      }
      showTip(src.text, ev.clientX, ev.clientY);
    }
  });
  document.addEventListener('pointermove', ev => {
    if (activeTarget && DE_TIP_EL.classList.contains('open')) posTip(ev.clientX, ev.clientY);
  });
  document.addEventListener('pointerout', ev => {
    if (activeTarget && (!ev.relatedTarget || !activeTarget.contains(ev.relatedTarget))) hideTip();
  });
  window.addEventListener('scroll', hideTip, true);
}

let findView = 'epitopes'; // 'epitopes' | 'targets' | 'cancers'
let activeTrigger = '';
let activeCellHlaFilter = null;
let epPage = 1;
let filteredEpitopes = [];
let filteredTargetRows = [];
let filteredCcle = [];
let selectedPanel = new Map();
let currentSheetEp = null;
let lastCoverageRows = [];
let lastCoverageLabel = '';
let lastCoverageHlas = [];
let lastFetchedOrfDna = { header: '', seq: '', filename: '' };
let lastFocusedEl = null;
let savedScrollY = 0;
let suppressHashSync = false;
let cameFromPanDark = false;
let CATALOG_FACET_TOTALS = {};
const PAGE_SIZE = 25;

const CANONICAL_LOCUS_ALIASES = {
  'ERVK-7': 'k102 herv-k102 hml-2 1q22 hml2_1q22 hml-2_1q22',
  'ERVK-6': 'k108 herv-k108 k(hml-2.hom) hml-2 7p22.1 hml2_7p22.1 hml-2_7p22.1',
  'ERVK-18': 'k18 herv-k18 hml-2 1q23.3 hml2_1q23.3 hml-2_1q23.3',
  'ERVK-19': 'k109 herv-k19 hml-2 19q11 hml2_19q11 hml-2_19q11',
  'HERV-K113': 'k113 herv-k113 hml-2 19p12 hml2_19p12 hml-2_19p12',
  'ERVV-2': 'ervv2 herv-v2 envv2 19q13.41',
  'ERVV-1': 'ervv1 herv-v1 envv1 19q13.41',
  'ERV3-1': 'erv3 herv-r ervr 7q11.21',
  'ERVW-1': 'syncytin-1 syncytin1 herv-w 7q21.2',
  'ERVFRD-1': 'syncytin-2 syncytin2 herv-frd 6p24.2',
  'ERVMER34-1': 'hemo herv-mer34 4q12',
  'LINE-1 (L1HS)': 'l1hs line1 l1 orf1p',
};

function screenLabel(status) {
  if (status === 'Safe') return 'No screen flags';
  if (status === 'Unmeasured') return 'GTEx unmeasured';
  if (status === 'Caution') return 'Tissue / mimicry check';
  return 'Flagged (avoid)';
}

function toggleMobileFilters(open) {
  const rail = document.getElementById('facet-rail');
  if (!rail) return;
  const shouldOpen = open === undefined ? !rail.classList.contains('mobile-open') : Boolean(open);
  rail.classList.toggle('mobile-open', shouldOpen);
  document.body.style.overflow = shouldOpen ? 'hidden' : '';
}

const SORT_STATE = {
  ep:     { col: 'default', dir: 1 },
  tgt:    { col: 'safe', dir: -1 },
  can:    { col: 'safe', dir: -1 },
  screen: { col: 'assess', dir: 1 },
  ccle:   { col: 'orf', dir: 1 },
};

// Sort indicators are rendered via CSS triangles on .sort-ico (.sort-asc / .sort-desc)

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

const AA_MW = { A:71.037, R:156.101, N:114.043, D:115.027, C:103.009, E:129.043, Q:128.059, G:57.021, H:137.059, I:113.084, L:113.084, K:128.095, M:131.040, F:147.068, P:97.053, S:87.032, T:101.048, W:186.079, Y:163.063, V:99.068 };
const AA_KD = { A:1.8, R:-4.5, N:-3.5, D:-3.5, C:2.5, E:-3.5, Q:-3.5, G:-0.4, H:-3.2, I:4.5, L:3.8, K:-3.9, M:1.9, F:2.8, P:-1.6, S:-0.8, T:-0.7, W:-0.9, Y:-1.3, V:4.2 };

function peptideChemistry(seq) {
  const s = String(seq || '').toUpperCase().replace(/[^A-Z]/g, '');
  let mw = 18.015, kd = 0, charge = 0;
  for (const ch of s) {
    mw += AA_MW[ch] || 110;
    kd += AA_KD[ch] || 0;
    if (ch === 'K' || ch === 'R') charge += 1;
    else if (ch === 'H') charge += 0.1;
    else if (ch === 'D' || ch === 'E') charge -= 1;
  }
  const gravy = s.length ? kd / s.length : 0;
  const alerts = [];
  if (s.includes('C')) alerts.push('Contains Cys — dimerization risk');
  if (s.includes('M')) alerts.push('Contains Met — oxidation-sensitive');
  if (s.startsWith('Q')) alerts.push('N-terminal Gln — cyclization risk');
  if (gravy > 1.2) alerts.push(`Hydrophobic, GRAVY ${gravy.toFixed(2)} — dissolve in DMSO`);
  if (/[DE]{3}|[KR]{3}/.test(s)) alerts.push('Charged run — check HPLC purification');
  const note = alerts.length ? alerts.join('; ') : 'Favorable synthesis & solubility';
  return { len: s.length, mw: mw.toFixed(1), gravy: gravy.toFixed(2), charge: (charge >= 0 ? '+' : '') + charge.toFixed(1), alerts, note };
}

function tcrRiskClass(pepLen, dIl, mmPos) {
  if (dIl === 0) return { label: 'Identical (I=L)', detail: 'Exact match to normal human protein', severity: 0 };
  if (dIl === 1 && mmPos && mmPos.length === 1) {
    const p = mmPos[0];
    if (p === 2 || p === pepLen) {
      return { label: `Anchor-only diff at P${p}`, detail: 'TCR-facing core identical — elevated cross-reactivity risk', severity: 1 };
    }
    return { label: `TCR-facing diff at P${p}`, detail: `Differs in central TCR contact region at P${p}`, severity: 2 };
  }
  if (dIl === 2) return { label: '2 aa different', detail: '2 aa from nearest normal protein', severity: 3 };
  return { label: 'Distinct, ≥3 aa', detail: 'No match within 2 aa across 20,429 human proteins', severity: 4 };
}

function shortEvidence(ev) {
  return ev || '';
}

const EV_ORDER = {
  'Peptide detected': 0,
  'Protein detected': 1,
  'Ribosome profiling': 2,
  'Polysome association': 3,
  'RNA detected': 4,
  'ORF predicted': 5,
};

function shortCancerName(name) {
  return String(name || '')
    .replace(/Lung \(squamous\)/gi, 'Lung sq.')
    .replace(/Lung \(adeno\)/gi, 'Lung adeno')
    .replace(/Kidney \(clear cell\)/gi, 'Kidney cc')
    .replace(/Kidney \(chromophobe\)/gi, 'Kidney ch')
    .replace(/Uveal Melanoma/gi, 'Uveal Mel.')
    .trim();
}

function parseCancerPcts(cancerSummary) {
  if (!cancerSummary) return [];
  const out = [];
  const re = /([^,;]+?)\s*\((\d+(?:\.\d+)?)%\)/g;
  let m;
  while ((m = re.exec(cancerSummary)) !== null) {
    const pct = Number(Number(m[2]).toFixed(1));
    const nm = shortCancerName(m[1]);
    if (nm) out.push({ name: nm, pct });
  }
  const nonZero = out.filter(x => x.pct > 0);
  return nonZero.length ? nonZero : out;
}

function bi(name, sz = 13) {
  return `<svg class="bi" width="${sz}" height="${sz}" aria-hidden="true"><use href="#bi-${name}"></use></svg>`;
}

function renderTissueCellHtml(cancerSummary, tissues, trigger) {
  const pcts = parseCancerPcts(cancerSummary);
  if (pcts.length) {
    const items = pcts.slice(0, 3).map(p =>
      `<span class="cancer-pair">${esc(p.name)}<span class="cancer-pct">${p.pct}%</span></span>`
    ).join('');
    return `<div class="cancer-inline">${items}</div><span class="sub">${esc(trigger)}</span>`;
  }
  const cleanTissues = (tissues || []).filter(t => !/unassigned/i.test(t)).map(shortCancerName);
  const line = cleanTissues.slice(0, 3).join(', ') || 'Multiple tumors';
  return `<span class="cell-primary">${esc(line)}</span><span class="sub">${esc(trigger)}</span>`;
}

function syncMasterDarkEpi(selector, masterId) {
  const boxes = [...document.querySelectorAll(selector)];
  const master = document.getElementById(masterId);
  if (!master || !boxes.length) return;
  const n = boxes.filter(b => b.checked).length;
  master.checked = n === boxes.length;
  master.indeterminate = n > 0 && n < boxes.length;
}

function syncDarkEpiMasterBoxes() {
  syncMasterDarkEpi('.f-ev-box', 'f-ev-all');
  syncMasterDarkEpi('.f-saf-box', 'f-saf-all');
  syncMasterDarkEpi('.f-trig-box', 'f-trig-all');
  syncMasterDarkEpi('.f-cls-box', 'f-cls-all');
}

function toggleDarkEpiGroup(selector, checked) {
  document.querySelectorAll(selector).forEach(cb => { cb.checked = checked; });
  onDarkEpiFacetChange();
}

function onDarkEpiFacetChange() {
  syncDarkEpiMasterBoxes();
  epPage = 1;
  renderFind(true);
}

function resetFindFilters() {
  document.getElementById('f-q').value = '';
  document.getElementById('f-tissue').value = '';
  document.getElementById('f-hla').value = '';
  document.querySelectorAll('.f-ev-box, .f-saf-box, .f-trig-box, .f-cls-box').forEach(cb => { cb.checked = true; });
  syncDarkEpiMasterBoxes();
  activeCellHlaFilter = null;
  cameFromPanDark = false;
  document.getElementById('cell-hla-banner').style.display = 'none';
  epPage = 1;
  renderFind(true);
}

function goHome() {
  closeSheet();
  toggleMobileFilters(false);
  findView = 'epitopes';
  document.querySelectorAll('#view-seg .view-tab').forEach(b => b.classList.toggle('active', b.dataset.view === 'epitopes'));
  document.getElementById('view-epitopes').style.display = 'block';
  document.getElementById('view-targets').style.display = 'none';
  const vo = document.getElementById('view-orfs'); if (vo) vo.style.display = 'none';
  document.getElementById('view-cancers').style.display = 'none';
  SORT_STATE.ep = { col: 'default', dir: 1 };
  updateSortHeaders('ep');
  resetFindFilters();
  switchTab('find');
  window.scrollTo({ top: 0, behavior: 'smooth' });
}

function updateSortHeaders(tableKey) {
  const thead = document.getElementById(`${tableKey}-thead`);
  if (!thead) return;
  const st = SORT_STATE[tableKey];
  thead.querySelectorAll('th.sortable').forEach(th => {
    const active = th.dataset.sort === st.col;
    th.classList.toggle('sorted', active);
    th.setAttribute('aria-sort', active ? (st.dir === 1 ? 'ascending' : 'descending') : 'none');
    const ico = th.querySelector('.sort-ico');
    if (ico) ico.innerHTML = active ? (st.dir === 1 ? bi('caret-up-fill', 10) : bi('caret-down-fill', 10)) : bi('chevron-expand', 11);
  });
}

function toggleSort(tableKey, col) {
  const st = SORT_STATE[tableKey];
  if (st.col === col) st.dir *= -1;
  else { st.col = col; st.dir = (col === 'tissue' || ((tableKey === 'tgt' || tableKey === 'can') && col !== 'gene' && col !== 'tissue')) ? -1 : 1; }
  updateSortHeaders(tableKey);
  if (tableKey === 'ep') { epPage = 1; renderEpitopes(); syncUrlState(false); }
  else if (tableKey === 'tgt') { renderTargetsTable(); syncUrlState(false); }
  else if (tableKey === 'can') { renderCancersTable(); syncUrlState(false); }
  else if (tableKey === 'screen') renderScreenTable();
  else if (tableKey === 'ccle') renderCcleTable();
}

function dlFile(name, txt, mime) {
  const a = document.createElement('a');
  a.href = URL.createObjectURL(new Blob([txt], { type: mime }));
  a.download = name; a.click(); URL.revokeObjectURL(a.href);
}
function csvCell(v) {
  const s = String(v ?? '');
  return /[",\r\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s;
}
function tsvCell(v) {
  return String(v ?? '').replace(/[\t\r\n]+/g, ' ');
}
function exportTable(headers, rows, filenameBase, fmt = 'tsv') {
  if (!rows.length) return;
  if (fmt === 'csv') {
    const out = [headers.map(csvCell).join(',')].concat(rows.map(r => r.map(csvCell).join(','))).join('\r\n') + '\r\n';
    dlFile(`${filenameBase}.csv`, out, 'text/csv;charset=utf-8');
  } else {
    const out = [headers.map(tsvCell).join('\t')].concat(rows.map(r => r.map(tsvCell).join('\t'))).join('\n') + '\n';
    dlFile(`${filenameBase}.tsv`, out, 'text/tab-separated-values;charset=utf-8');
  }
}

const DEMOS = {
  linc00520: `VFLKFSRRF\nKLDWAQEYV\nLSRLPSIAF\nFLLPIKPVL`,
  ervv2: `SPQMERYQL\nRFRETMEEF\nLLGPATVIL\nDEATWLHDF\nSVIGGPSTY`,
  rp4_orf: `>RP4-718J7.4_120aa_fusion\nMLRAGRRVYRGTHGHFGFEWPKPSSPGSGTMVNVFAHATGESRDTHVQEWLDPEAQAFLSGFFLSSSLMSLSPQGPSHRRLKKKKKKTKPCMGSCENLKPDTAQKTYEATGSGLEWKAE`,
};

function esc(s) {
  return String(s ?? '').replace(/[&<>"']/g, m => ({ '&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;' }[m]));
}

function linkifyBio(s) {
  let h = esc(s);
  h = h.replace(/\bPMID[:\s]+(\d{6,9})\b/g, (m, id) =>
    `<a href="https://pubmed.ncbi.nlm.nih.gov/${id}/" target="_blank" rel="noopener">PMID:${id}</a>`);
  h = h.replace(/\b(PXD\d{6})\b/g, (m, id) =>
    `<a href="https://www.ebi.ac.uk/pride/archive/projects/${id}" target="_blank" rel="noopener">${id}</a>`);
  h = h.replace(/\b(GSE\d{4,7})\b/g, (m, id) =>
    `<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=${id}" target="_blank" rel="noopener">${id}</a>`);
  h = h.replace(/\b(PRJNA\d{5,9})\b/g, (m, id) =>
    `<a href="https://www.ncbi.nlm.nih.gov/bioproject/${id}" target="_blank" rel="noopener">${id}</a>`);
  h = h.replace(/\b(ENSG\d{11}(?:\.\d+)?)\b/g, (m, id) =>
    `<a href="https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=${id.split('.')[0]}" target="_blank" rel="noopener">${id}</a>`);
  h = h.replace(/\b(ENST\d{11}(?:\.\d+)?)\b/g, (m, id) =>
    `<a href="https://www.ensembl.org/Homo_sapiens/Transcript/Summary?t=${id.split('.')[0]}" target="_blank" rel="noopener">${id}</a>`);
  return h;
}

function shortProvenanceSub(e) {
  if (e.cells && e.cells.length) return `Models: ${e.cells.slice(0, 3).join(', ')}`;
  const ribo = String(e.ribo || '');
  if (/GENCODE/i.test(ribo)) return 'GENCODE Phase-I Ribo-seq';
  if (/nuORFdb/i.test(ribo)) return 'nuORFdb Ribo-seq';
  if (/HMel1|melanocyte/i.test(ribo)) return 'Primary melanocyte Ribo-seq';
  if (e.trigger === 'Radiation-induced') return 'GBM fractionated RT RNA-seq';
  if (e.trigger === 'Population variant') return 'HPRC non-ref pangenome';
  if (/TCGA/i.test(String(e.trigger_detail || ''))) return 'TCGA internal transcription';
  return e.elem_type || 'Dark-genome screen';
}

function activeTabId() {
  const el = document.querySelector('.tab-panel.active');
  return el ? el.id.replace('tab-', '') : 'find';
}

function encodeFacetGroup(selector) {
  const boxes = [...document.querySelectorAll(selector)];
  const checked = boxes.filter(b => b.checked).map(b => b.value);
  return checked.length === boxes.length ? null : checked.join('|');
}

function applyFacetGroupFromParam(selector, raw) {
  const boxes = [...document.querySelectorAll(selector)];
  if (raw === null) {
    boxes.forEach(b => { b.checked = true; });
    return;
  }
  const set = new Set(raw ? raw.split('|') : []);
  boxes.forEach(b => { b.checked = set.has(b.value); });
}

function syncUrlState(push = false) {
  if (suppressHashSync) return;
  const tab = activeTabId();
  let nextHash = `#${tab}`;
  if (tab === 'find') {
    const p = new URLSearchParams();
    const q = document.getElementById('f-q')?.value.trim() || '';
    const tissue = document.getElementById('f-tissue')?.value || '';
    const hla = document.getElementById('f-hla')?.value || '';
    if (q) p.set('q', q);
    if (tissue) p.set('tissue', tissue);
    if (hla) p.set('hla', hla);
    const ev = encodeFacetGroup('.f-ev-box'); if (ev !== null) p.set('ev', ev);
    const saf = encodeFacetGroup('.f-saf-box'); if (saf !== null) p.set('saf', saf);
    const trig = encodeFacetGroup('.f-trig-box'); if (trig !== null) p.set('trig', trig);
    const cls = encodeFacetGroup('.f-cls-box'); if (cls !== null) p.set('cls', cls);
    if (findView !== 'epitopes') p.set('view', findView);
    if (SORT_STATE.ep.col !== 'default') {
      p.set('sort', SORT_STATE.ep.col);
      p.set('dir', String(SORT_STATE.ep.dir));
    }
    if (selectedPanel.size > 0) {
      p.set('sel', [...selectedPanel.keys()].sort().join(','));
    }
    if (currentSheetEp && document.getElementById('sheet')?.classList.contains('open')) {
      p.set('id', currentSheetEp.id);
    }
    const qs = p.toString();
    if (qs) nextHash = `#find?${qs}`;
  }
  if (window.location.hash !== nextHash) {
    try {
      if (push) history.pushState(null, '', nextHash);
      else history.replaceState(null, '', nextHash);
    } catch (_) {
      window.location.hash = nextHash;
    }
  }
}

async function copyCurrentViewLink() {
  syncUrlState(false);
  const url = window.location.href;
  const btn = document.getElementById('btn-copy-view');
  const ok = await copyTextSafe(url);
  if (btn) {
    btn.textContent = ok ? 'Copied link' : 'Copy failed';
    setTimeout(() => { btn.textContent = 'Copy view'; }, 2200);
  }
  const omitted = [];
  if (activeCellHlaFilter && activeCellHlaFilter.alleles?.size) {
    omitted.push(`custom patient/cohort HLA filter (${activeCellHlaFilter.alleles.size} alleles)`);
  }
  if (!ok) {
    showDeCopyNotice('Clipboard copy was blocked by the browser. Copy the URL directly from the address bar.');
  } else if (omitted.length) {
    showDeCopyNotice(`Link copied. Omitted from URL: ${omitted.join(', ')} (kept local for privacy). Use Settings → Save settings (.json) to export it locally.`);
  } else {
    showDeCopyNotice('');
  }
}

function saveDarkEpiSettingsFile() {
  const cfg = {
    resource: 'DarkEpi',
    release_id: DE_RELEASE_ID,
    saved_at: new Date().toISOString(),
    q: document.getElementById('f-q')?.value || '',
    tissue: document.getElementById('f-tissue')?.value || '',
    hla: document.getElementById('f-hla')?.value || '',
    customHlaInput: activeCellHlaFilter ? [...activeCellHlaFilter.alleles].sort().join(', ') : '',
    ev: [...document.querySelectorAll('.f-ev-box:checked')].map(b => b.value),
    saf: [...document.querySelectorAll('.f-saf-box:checked')].map(b => b.value),
    trig: [...document.querySelectorAll('.f-trig-box:checked')].map(b => b.value),
    cls: [...document.querySelectorAll('.f-cls-box:checked')].map(b => b.value),
    findView,
    sort: { ...SORT_STATE.ep },
    selectedPanelIds: [...selectedPanel.keys()].sort(),
  };
  dlFile(`DarkEpi_settings_${DE_RELEASE_ID}.json`, JSON.stringify(cfg, null, 2) + '\n', 'application/json');
  showDeCopyNotice('Saved current filters (including any custom HLA list) to a local JSON settings file.');
}

async function loadDarkEpiSettingsFile(file) {
  if (!file) return;
  try {
    const cfg = JSON.parse(await file.text());
    if (!cfg || cfg.resource !== 'DarkEpi') throw new Error('Not a DarkEpi settings file.');
    suppressHashSync = true;
    try {
      document.getElementById('f-q').value = cfg.q || '';
      document.getElementById('f-tissue').value = cfg.tissue || '';
      document.getElementById('f-hla').value = cfg.hla || '';
      const setGrp = (sel, vals) => {
        if (!Array.isArray(vals)) return;
        const s = new Set(vals);
        document.querySelectorAll(sel).forEach(b => { b.checked = s.has(b.value); });
      };
      setGrp('.f-ev-box', cfg.ev);
      setGrp('.f-saf-box', cfg.saf);
      setGrp('.f-trig-box', cfg.trig);
      setGrp('.f-cls-box', cfg.cls);
      syncDarkEpiMasterBoxes();
      if (cfg.customHlaInput) {
        document.getElementById('patient-hla-input').value = cfg.customHlaInput;
        applyPatientHla();
      } else {
        clearCellHlaFilter();
      }
      selectedPanel.clear();
      if (Array.isArray(cfg.selectedPanelIds)) {
        cfg.selectedPanelIds.forEach(id => {
          const rec = APP.epitopesById[id];
          if (rec) selectedPanel.set(rec.id, rec);
        });
      }
      updatePanelBar();
      if (cfg.sort && cfg.sort.col) {
        SORT_STATE.ep = { col: cfg.sort.col, dir: cfg.sort.dir === -1 ? -1 : 1 };
        updateSortHeaders('ep');
      }
      findView = ['epitopes', 'targets', 'orfs', 'cancers'].includes(cfg.findView) ? cfg.findView : 'epitopes';
      setFindView(findView);
    } finally {
      suppressHashSync = false;
    }
    syncUrlState(false);
    showDeCopyNotice(`Loaded settings from ${file.name}.`);
  } catch (err) {
    showDeCopyNotice(`Could not load settings file: ${err?.message || 'invalid JSON'}`);
  }
}

function applyUrlState() {
  suppressHashSync = true;
  try {
    const hash = window.location.hash || '#find';
    const [rawTab, rawQuery = ''] = hash.replace(/^#/, '').split('?');
    const tab = (rawTab && document.getElementById(`tab-${rawTab}`)) ? rawTab : 'find';
    const params = new URLSearchParams(rawQuery);

    if (params.has('seq')) {
      const seq = params.get('seq');
      const nm = params.get('name') || 'Candidate_ORF';
      switchTab('screen', true);
      if (seq) {
        document.getElementById('pep-input').value = `>${nm}\n${seq}`;
        if (APP.workerReady) runLiveScreen();
        else APP.pendingScreen = true;
      }
      return;
    }

    if (tab === 'find') {
      cameFromPanDark = params.get('from') === 'pandark';
      document.getElementById('f-q').value = params.get('q') || '';
      document.getElementById('f-tissue').value = params.get('tissue') || '';
      document.getElementById('f-hla').value = params.get('hla') || '';
      applyFacetGroupFromParam('.f-ev-box', params.has('ev') ? params.get('ev') : null);
      applyFacetGroupFromParam('.f-saf-box', params.has('saf') ? params.get('saf') : null);
      applyFacetGroupFromParam('.f-trig-box', params.has('trig') ? params.get('trig') : null);
      applyFacetGroupFromParam('.f-cls-box', params.has('cls') ? params.get('cls') : null);
      syncDarkEpiMasterBoxes();

      const view = params.get('view');
      findView = (view === 'targets' || view === 'orfs' || view === 'cancers') ? view : 'epitopes';
      document.querySelectorAll('#view-seg .view-tab').forEach(b => b.classList.toggle('active', b.dataset.view === findView));
      document.getElementById('view-epitopes').style.display = findView === 'epitopes' ? 'block' : 'none';
      document.getElementById('view-targets').style.display = findView === 'targets' ? 'block' : 'none';
      document.getElementById('view-orfs').style.display = findView === 'orfs' ? 'block' : 'none';
      document.getElementById('view-cancers').style.display = findView === 'cancers' ? 'block' : 'none';

      const sortCol = params.get('sort');
      const sortDir = parseInt(params.get('dir') || '1', 10);
      SORT_STATE.ep = sortCol ? { col: sortCol, dir: sortDir === -1 ? -1 : 1 } : { col: 'default', dir: 1 };
      updateSortHeaders('ep');

      selectedPanel.clear();
      const selParam = params.get('sel');
      if (selParam) {
        selParam.split(',').map(s => s.trim()).filter(Boolean).forEach(id => {
          const rec = APP.epitopesById[id];
          if (rec) selectedPanel.set(rec.id, rec);
        });
      }
      updatePanelBar();

      switchTab('find', true);
      epPage = 1;
      renderFind(false);

      const recId = params.get('id');
      const pep = params.get('pep');
      if (recId) {
        if (APP.epitopesById[recId]) openEpitopeSheet(APP.epitopesById[recId], false);
        else openMissingEpitopeSheet(recId);
      } else if (pep) {
        const matches = APP.epitopesByPepList[pep];
        if (matches?.length === 1) openEpitopeSheet(matches[0], false);
        else if (matches?.length > 1) openPeptideDisambiguationSheet(pep, matches);
        else openMissingEpitopeSheet(pep, true);
      } else if (document.getElementById('sheet')?.classList.contains('open')) {
        closeSheet(false);
      }
    } else {
      if (document.getElementById('sheet')?.classList.contains('open')) closeSheet(false);
      switchTab(tab, true);
    }
  } finally {
    suppressHashSync = false;
  }
}

function switchTab(id, fromHash = false) {
  if (typeof closeSheet === 'function' && document.getElementById('sheet')?.classList.contains('open')) closeSheet(false);
  document.querySelectorAll('.nav-btn').forEach(b => b.classList.toggle('active', b.dataset.tab === id));
  document.querySelectorAll('.tab-panel').forEach(p => p.classList.toggle('active', p.id === `tab-${id}`));
  if (id !== 'find') toggleMobileFilters(false);
  if (id === 'models') {
    const sel = document.getElementById('cov-preset');
    const before = sel?.value || '';
    populateCoveragePresets();
    renderCcleTable();
    if (sel && sel.value !== before) applyCovPreset();
    else recalcCoverage();
  }
  if (!fromHash) syncUrlState(true);
}
document.querySelectorAll('.nav-btn').forEach(b => b.addEventListener('click', () => switchTab(b.dataset.tab)));
window.addEventListener('hashchange', () => applyUrlState());

function extractHlaList(ep) {
  const raw = String(ep.hla_all || ep.hla || '');
  const matches = raw.match(/(?:HLA-)?[ABC]\*\d{2}:\d{2}/g) || [];
  return [...new Set(matches.map(m => m.startsWith('HLA-') ? m : 'HLA-' + m))];
}

function buildSearchHaystack(e) {
  const syn = (e.tissues || []).map(t => TISSUE_SYNONYMS[t] || t).join(' ');
  const extraAliases = CANONICAL_LOCUS_ALIASES[e.gene] || '';
  return `${e.pep} ${e.hla_all} ${e.gene} ${(e.aliases || []).join(' ')} ${extraAliases} ${e.ensg || ''} ${e.tx || ''} ${e.tx_name || ''} ${e.gene_biotype || ''} ${e.gene_desc || ''} ${e.source_uniprot || ''} ${e.closest_acc || ''} ${e.closest_gene || ''} ${e.cytoband || ''} ${e.chrom || ''} ${e.cancer_summary} ${syn} ${e.trigger} ${e.elem_type || ''} ${(e.cells || []).join(' ')} ${e.orf}`.toLowerCase();
}

async function init() {
  APP.worker = new Worker('js/sprot_worker.js?r=c3610361');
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
      const known = msg.results.filter(x => (APP.epitopesByPepList[x.pep] || []).length > 0).length;
      const capNote = APP.lastCapNote || '';
      document.getElementById('screen-meta').textContent = `${msg.results.length} checked · ${flagged} flagged${known ? ` · ${known} in DarkEpi` : ''}${capNote}`;
      renderScreenTable();
    } else if (msg.type === 'ERROR') {
      document.getElementById('screen-meta').textContent = `Could not run screen: ${msg.error}`;
      document.getElementById('btn-run-screen').disabled = false;
    }
  };
  APP.worker.postMessage({ type: 'INIT' });

  const [epitopes, targets, mirrors, ccle, hlaFreqs, expr, scrnaHerv] = await Promise.all([
    fetch('data/epitopes.json?r=c3610361').then(r => r.json()),
    fetch('data/targets.json?r=c3610361').then(r => r.json()),
    fetch('data/prosit_mirrors.json?r=c3610361').then(r => r.json()),
    fetch('data/ccle_models.json?r=c3610361').then(r => r.json()),
    fetch('data/hla_pop_freqs.json?r=c3610361').then(r => r.json()),
    fetchJsonMaybeGz('data/expr_profiles.json.gz?r=c3610361').catch(() => null),
    fetchJsonMaybeGz('data/scrna_herv_profiles.json.gz?r=c3610361').catch(() => null),
  ]);
  APP.epitopesById = {};
  APP.epitopesByPepList = {};
  epitopes.forEach((ep, idx) => {
    ep._idx = idx;
    ep._hay = buildSearchHaystack(ep) + ' ' + String(ep.id || '').toLowerCase() + ' ' + String(ep.evidence || '').toLowerCase();
    ep._hlas = extractHlaList(ep);
    const pcts = parseCancerPcts(ep.cancer_summary);
    ep._maxPct = pcts.length ? Math.max(...pcts.map(x => x.pct)) : -1;
    APP.epitopesById[ep.id] = ep;
    if (!APP.epitopesByPepList[ep.pep]) APP.epitopesByPepList[ep.pep] = [];
    APP.epitopesByPepList[ep.pep].push(ep);
  });
  Object.assign(APP, { epitopes, targets, mirrors, ccle, hlaFreqs, expr, scrnaHerv });
  const subRel = document.getElementById('de-sub-rel');
  if (subRel) subRel.textContent = DE_RELEASE_ID;
  const footRel = document.getElementById('de-footer-rel');
  if (footRel) footRel.textContent = `build ${DE_RELEASE_ID}`;
  initDarkEpiHoverTip();

  populateDiscoveryFilters();
  initPepDropzone();
  updateSortHeaders('ep');
  updateSortHeaders('tgt');
  updateSortHeaders('can');
  updateSortHeaders('screen');
  updateSortHeaders('ccle');
  buildHlaCheckboxes();
  populateCoveragePresets();
  applyCovPreset();
  populateCcleSelect();

  const hash = window.location.hash;
  if (!hash.includes('seq=')) {
    document.getElementById('pep-input').value = DEMOS.linc00520;
  }
  applyUrlState();
}

// =====================================================================
// TAB 1: FIND EPITOPES & TARGET OVERVIEW + PANEL SHORTLIST
// =====================================================================
function computeDarkEpiFacetCounts(arr) {
  return {
    'cnt-ev-pep': arr.filter(e => e.evidence === 'Peptide detected').length,
    'cnt-ev-prot': arr.filter(e => e.evidence === 'Protein detected').length,
    'cnt-ev-ribo': arr.filter(e => e.evidence === 'Ribosome profiling').length,
    'cnt-ev-poly': arr.filter(e => e.evidence === 'Polysome association').length,
    'cnt-ev-rna': arr.filter(e => e.evidence === 'RNA detected').length,
    'cnt-ev-orf': arr.filter(e => e.evidence === 'ORF predicted').length,
    'cnt-saf-Safe': arr.filter(e => e.safety === 'Safe').length,
    'cnt-saf-Unmeasured': arr.filter(e => e.safety === 'Unmeasured').length,
    'cnt-saf-Caution': arr.filter(e => e.safety === 'Caution').length,
    'cnt-saf-Avoid': arr.filter(e => e.safety === 'Avoid').length,
    'cnt-trig-tumor': arr.filter(e => e.trigger === 'Tumor-expressed').length,
    'cnt-trig-rt': arr.filter(e => e.trigger === 'Radiation-induced').length,
    'cnt-trig-epi': arr.filter(e => e.trigger === 'Epigenetic / Drug').length,
    'cnt-trig-pop': arr.filter(e => e.trigger === 'Population variant').length,
    'cnt-cls-herv': arr.filter(e => (e.elem_type || 'Non-canonical ORF') === 'HERV / TE').length,
    'cnt-cls-ncorf': arr.filter(e => (e.elem_type || 'Non-canonical ORF') === 'Non-canonical ORF').length,
  };
}

function updateDarkEpiFacetCounts(filtered, narrowed, activeFilterCount) {
  const cur = computeDarkEpiFacetCounts(filtered);
  for (const [id, total] of Object.entries(CATALOG_FACET_TOTALS)) {
    const el = document.getElementById(id);
    if (!el) continue;
    const n = cur[id] ?? 0;
    if (narrowed) {
      el.textContent = `${n} / ${total}`;
      el.classList.toggle('is-zero', n === 0);
    } else {
      el.textContent = total.toLocaleString();
      el.classList.remove('is-zero');
    }
  }
  const scope = document.getElementById('facet-scope-note');
  if (scope) {
    scope.textContent = narrowed
      ? `Record counts: in results (${filtered.length}) / catalog (${APP.epitopes.length})`
      : `Catalog totals (${APP.epitopes.length} records)`;
  }
  const mobLbl = document.getElementById('mobile-filter-lbl');
  if (mobLbl) mobLbl.textContent = activeFilterCount > 0 ? `Filters (${activeFilterCount})` : 'Filters';
  const mobCnt = document.getElementById('mobile-ep-count');
  if (mobCnt) {
    mobCnt.textContent = narrowed
      ? `${filtered.length} of ${APP.epitopes.length} records`
      : `${APP.epitopes.length} record${APP.epitopes.length === 1 ? '' : 's'}`;
  }
}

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

  CATALOG_FACET_TOTALS = computeDarkEpiFacetCounts(APP.epitopes);
  updateDarkEpiFacetCounts(APP.epitopes, false, 0);
  syncDarkEpiMasterBoxes();
}

function setFindView(v) {
  findView = v;
  document.querySelectorAll('#view-seg .view-tab').forEach(b => b.classList.toggle('active', b.dataset.view === v));
  document.getElementById('view-epitopes').style.display = v === 'epitopes' ? 'block' : 'none';
  document.getElementById('view-targets').style.display = v === 'targets' ? 'block' : 'none';
  document.getElementById('view-orfs').style.display = v === 'orfs' ? 'block' : 'none';
  document.getElementById('view-cancers').style.display = v === 'cancers' ? 'block' : 'none';
  renderFind(true);
}

function togglePatientHlaDrawer() {
  const el = document.getElementById('patient-hla-drawer');
  if (!el) return;
  const open = el.style.display === 'none';
  el.style.display = open ? 'flex' : 'none';
  if (open) document.getElementById('patient-hla-input')?.focus();
}

function loadExampleHla() {
  document.getElementById('patient-hla-input').value = 'A*02:01, A*24:02, B*07:02, B*44:02, C*05:01, C*07:02';
  applyPatientHla();
}

function applyPatientHla() {
  const raw = (document.getElementById('patient-hla-input')?.value || '').toUpperCase();
  const matches = raw.match(/(?:HLA-)?[ABC]\*?\d{2}:\d{2}/g) || [];
  const alleles = new Set(matches.map(m => {
    const clean = m.replace(/^HLA-/, '').replace(/^([ABC])(\d)/, '$1*$2');
    return `HLA-${clean}`;
  }));
  if (!alleles.size) {
    clearCellHlaFilter();
    return;
  }
  activeCellHlaFilter = { cell: 'Patient / Cohort HLA-I', alleles };
  const banner = document.getElementById('cell-hla-banner');
  banner.style.display = 'flex';
  banner.innerHTML = `<span><strong>Matched to ${alleles.size} HLA-I alleles:</strong> <span class="mono">${esc([...alleles].map(a => a.replace('HLA-', '')).join(', '))}</span></span>
    <button class="btn btn-sm" onclick="clearCellHlaFilter()">Clear HLA match</button>`;
  document.getElementById('f-hla').value = '';
  epPage = 1;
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
  if (ep.safety === 'Safe') return `<span class="status st-ok">No screen flags</span>`;
  if (ep.safety === 'Unmeasured') return `<span class="status" style="background:#f1f5f9;color:#475569;border:1px solid #cbd5e1;">GTEx unmeasured</span>`;
  if (ep.safety === 'Caution') return `<span class="status st-warn">${bi('exclamation-triangle-fill', 12)} Tissue / mimicry check</span>`;
  return `<span class="status st-danger">${bi('x-circle-fill', 12)} Flagged (avoid)</span>`;
}

function getFilteredEpitopes() {
  const q = document.getElementById('f-q').value.trim().toLowerCase();
  const qTokens = q ? q.split(/\s+/).map(t => t.replace(/[.,;:!?]+$/g, '')).filter(Boolean) : [];
  const tissue = document.getElementById('f-tissue').value;
  const hla = document.getElementById('f-hla').value;

  const evBoxes = [...document.querySelectorAll('.f-ev-box')];
  const safBoxes = [...document.querySelectorAll('.f-saf-box')];
  const trigBoxes = [...document.querySelectorAll('.f-trig-box')];
  const clsBoxes = [...document.querySelectorAll('.f-cls-box')];

  const evSet = new Set(evBoxes.filter(c => c.checked).map(c => c.value));
  const safSet = new Set(safBoxes.filter(c => c.checked).map(c => c.value));
  const trigSet = new Set(trigBoxes.filter(c => c.checked).map(c => c.value));
  const clsSet = new Set(clsBoxes.filter(c => c.checked).map(c => c.value));

  let activeFilterCount = 0;
  if (tissue) activeFilterCount++;
  if (hla) activeFilterCount++;
  if (activeCellHlaFilter) activeFilterCount++;
  if (evSet.size < evBoxes.length) activeFilterCount++;
  if (safSet.size < safBoxes.length) activeFilterCount++;
  if (trigSet.size < trigBoxes.length) activeFilterCount++;
  if (clsSet.size < clsBoxes.length) activeFilterCount++;

  const narrowed = Boolean(q || activeFilterCount > 0);
  const resetBtn = document.getElementById('btn-reset-filters');
  if (resetBtn) resetBtn.style.display = narrowed ? 'inline-flex' : 'none';

  const filtered = APP.epitopes.filter(e => {
    if (!evSet.has(e.evidence)) return false;
    if (!safSet.has(e.safety)) return false;
    if (!trigSet.has(e.trigger)) return false;
    if (!clsSet.has(e.elem_type || 'Non-canonical ORF')) return false;
    if (tissue && !e.tissues.includes(tissue)) return false;
    if (hla && !e._hlas.includes(hla)) return false;
    if (activeCellHlaFilter && !e._hlas.some(al => activeCellHlaFilter.alleles.has(al))) return false;
    if (qTokens.length && !qTokens.every(tok => e._hay.includes(tok))) return false;
    return true;
  });
  updateDarkEpiFacetCounts(filtered, narrowed, activeFilterCount);
  return { filtered, narrowed };
}

function renderFind(pushUrl = false) {
  const { filtered, narrowed } = getFilteredEpitopes();
  filteredEpitopes = filtered;
  if (findView === 'epitopes') renderEpitopes(narrowed);
  else if (findView === 'targets') renderTargetsTable(narrowed);
  else if (findView === 'orfs') renderSourceOrfsTable(narrowed);
  else renderCancersTable(narrowed);
  if (!suppressHashSync) syncUrlState(pushUrl);
}

function updateParentSummaryBar(list) {
  const bar = document.getElementById('parent-summary-bar');
  if (!bar) return;
  if (!list.length) { bar.style.display = 'none'; return; }
  const genes = [...new Set(list.map(e => e.gene))];
  if (genes.length !== 1) { bar.style.display = 'none'; return; }
  const gene = genes[0];
  const allForGene = APP.epitopes.filter(e => e.gene === gene);
  const hlas = new Set(list.flatMap(e => e._hlas));
  const filtNote = list.length < allForGene.length ? ` (showing ${list.length} of ${allForGene.length})` : '';
  bar.style.display = 'block';
  bar.innerHTML = `<div class="ps-title">${esc(gene)} &nbsp;&middot;&nbsp; ${list.length} peptide record${list.length === 1 ? '' : 's'} &nbsp;&middot;&nbsp; ${hlas.size} proposed HLA assignment${hlas.size === 1 ? '' : 's'}${esc(filtNote)}</div>
    <div class="ps-sub">Source RNA, translation and peptide detection are reported separately.</div>`;
}

function cmpNullableDesc(a, b) {
  if (a == null && b == null) return 0;
  if (a == null) return 1;
  if (b == null) return -1;
  return b - a;
}

function renderEpitopes(narrowed = null) {
  const list = [...filteredEpitopes];
  const st = SORT_STATE.ep;
  const safOrder = { Safe: 0, Unmeasured: 1, Caution: 2, Avoid: 3 };
  if (st.col !== 'default') {
    list.sort((a, b) => {
      let c = 0;
      if (st.col === 'pep') c = a.pep.localeCompare(b.pep) || a.gene.localeCompare(b.gene) || (a.el - b.el);
      else if (st.col === 'gene') c = a.gene.localeCompare(b.gene, undefined, { numeric: true }) || (a.el - b.el);
      else if (st.col === 'tissue') c = ((a._maxPct ?? -1) - (b._maxPct ?? -1)) || (a.tissues[0] || '').localeCompare(b.tissues[0] || '');
      else if (st.col === 'evidence') c = (EV_ORDER[a.evidence] ?? 9) - (EV_ORDER[b.evidence] ?? 9) || a.gene.localeCompare(b.gene);
      else if (st.col === 'safety') c = (safOrder[a.safety] ?? 9) - (safOrder[b.safety] ?? 9) || cmpNullableDesc(a.hprc_pct, b.hprc_pct);
      return c * st.dir;
    });
  }
  filteredEpitopes = list;
  updateParentSummaryBar(list);

  const isNarrowed = narrowed === null ? list.length < APP.epitopes.length : narrowed;
  document.getElementById('ep-count').textContent = isNarrowed
    ? `${list.length} of ${APP.epitopes.length} records`
    : `${list.length} record${list.length === 1 ? '' : 's'}`;
  const scopeEl = document.getElementById('ep-export-scope');
  if (scopeEl) {
    scopeEl.textContent = isNarrowed
      ? `Export matching records (${list.length}):`
      : `Export full catalog (${list.length} records):`;
  }

  const totalPages = Math.max(1, Math.ceil(list.length / PAGE_SIZE));
  epPage = Math.min(epPage, totalPages);
  const slice = list.slice((epPage - 1) * PAGE_SIZE, epPage * PAGE_SIZE);

  const tb = document.getElementById('ep-tbody');
  tb.innerHTML = '';
  if (!slice.length) {
    const rawQ = document.getElementById('f-q').value.trim();
    const panBack = rawQ
      ? `<span class="sep-dot">&middot;</span><a class="act-link" href="https://dmworstell.github.io/PanDarkDB/#lookup?q=${encodeURIComponent(rawQ)}" target="_blank" rel="noopener">Look up ${esc(rawQ)} in PanDarkDB ${bi('box-arrow-up-right', 11)}</a>`
      : '';
    const extraHint = cameFromPanDark && rawQ
      ? ` This locus from PanDarkDB does not currently have curated HLA-I epitopes in DarkEpi's pre-alpha release.`
      : ` Try clearing a filter or searching by cancer (CRC, GBM, AML, melanoma), HERV locus (ERVV-2, ERVK-7 / K102), UniProt ID, or HLA allele.`;
    tb.innerHTML = `<tr><td colspan="6" style="color:var(--muted);padding:24px 14px;line-height:1.6;">
      <strong>No curated records matched${rawQ ? ` &ldquo;${esc(rawQ)}&rdquo;` : ''}.</strong>${extraHint}
      <div class="link-bar" style="margin-top:8px;">
        <button type="button" class="act-link" onclick="resetFindFilters()">Reset all filters</button>${panBack}
      </div>
    </td></tr>`;
  }
  slice.forEach(e => {
    const tr = document.createElement('tr');
    tr.className = 'row-click';
    const cellsLine = shortProvenanceSub(e);
    const elStr = e.el != null ? ` · EL ${Number(e.el).toFixed(2)}%Rank` : '';
    const locTag = e.cytoband ? ` · ${e.cytoband}` : (e.chrom === 'Multi-locus' ? ' · Multi-locus' : '');
    const txBit = e.tx_name ? `${e.tx_name} · ` : (e.tx ? `${e.tx} · ` : '');
    const upAcc = e.source_uniprot ? ` · ${e.source_uniprot.split(' ')[0]}` : '';
    const srcTip = [
      `${e.gene} (${e.gene_biotype || e.elem_type || 'Dark-genome ORF'})`,
      e.gene_desc || '',
      e.tx ? `Transcript: ${e.tx_name ? e.tx_name + ' (' + e.tx + ')' : e.tx}${e.tx_exons ? ' · ' + e.tx_exons + ' exons' : ''}` : '',
      (e.chrom && (e.gene_start || e.start_hg38)) ? `GRCh38: ${e.chrom}:${(e.gene_start || e.start_hg38).toLocaleString()}–${(e.gene_end || e.end_hg38).toLocaleString()} (${e.gene_strand || e.strand || '.'})` : '',
    ].filter(Boolean).join('||');
    const inPanel = selectedPanel.has(e.id);
    if (inPanel) tr.classList.add('row-selected');
    const sharedCnt = (APP.epitopesByPepList[e.pep] || []).length;
    const sharedTag = sharedCnt > 1 ? ` <span class="tag-mini" title="Sequence shared across ${sharedCnt} source labels">(${sharedCnt} sources)</span>` : '';
    const panelAria = inPanel
      ? `Remove ${e.pep} (${e.gene}) from panel shortlist`
      : `Add ${e.pep} (${e.gene}) to panel shortlist`;
    const popDisp = e.hprc_pct == null ? 'Not estimated' : e.pop_note;
    tr.innerHTML = `
      <td class="col-pep">
        <span class="mob-ep-src">${esc(e.gene)}</span><a class="pep-seq" href="#find?id=${encodeURIComponent(e.id)}" onclick="event.preventDefault();event.stopPropagation();openEpitopeSheet(APP.epitopes[${e._idx}])">${esc(e.pep)}</a>${sharedTag}
        <span class="sub mono desk-pep-sub">${esc(e.hla)}${elStr}</span>
      </td>
      <td class="col-src" data-tip="${esc(srcTip)}">
        <span class="cell-primary">${esc(e.gene)}${shortBiotypeBadge(e)}</span>
        <span class="sub">${esc(txBit)}${esc(cleanOrfDisplay(e.orf))}${esc(locTag)}${esc(upAcc)}</span>
      </td>
      <td class="col-ctx">
        ${renderTissueCellHtml(e.cancer_summary, e.tissues, e.trigger)}
      </td>
      <td class="col-ev">
        <span class="cell-primary">${esc(shortEvidence(e.evidence))}</span><span class="mob-ep-meta">&middot; ${esc(e.hla)}</span>
        <span class="sub">${esc(cellsLine)}</span>
      </td>
      <td class="col-saf">
        ${safetyHtml(e)}
        <span class="sub">${esc(popDisp)}</span>
      </td>
      <td class="col-act" style="text-align:right;vertical-align:middle;">
        <button type="button" class="panel-toggle ${inPanel ? 'added' : ''}" aria-label="${esc(panelAria)}" aria-pressed="${inPanel ? 'true' : 'false'}" onclick="event.stopPropagation();togglePanelId('${esc(e.id)}')">${inPanel ? bi('check2', 11) + ' Added' : bi('plus-lg', 11) + ' Add'}</button>
      </td>
    `;
    tr.onclick = () => openEpitopeSheet(e);
    tb.appendChild(tr);
  });

  const pager = document.getElementById('ep-pager');
  pager.innerHTML = `<span>Showing ${list.length ? (epPage - 1) * PAGE_SIZE + 1 : 0}–${Math.min(epPage * PAGE_SIZE, list.length)} of ${list.length} record${list.length === 1 ? '' : 's'}</span>
    <div style="display:flex;gap:8px;">
      <button type="button" class="btn btn-sm" ${epPage <= 1 ? 'disabled' : ''} id="ep-prev">Previous</button>
      <button type="button" class="btn btn-sm" ${epPage >= totalPages ? 'disabled' : ''} id="ep-next">Next</button>
    </div>`;
  if (epPage > 1) document.getElementById('ep-prev').onclick = () => { epPage--; renderEpitopes(isNarrowed); };
  if (epPage < totalPages) document.getElementById('ep-next').onclick = () => { epPage++; renderEpitopes(isNarrowed); };
}

function buildSourceOrfRows(epList) {
  const sorted = [...epList].sort(cmpDeterministicEp);
  const bySid = new Map();
  sorted.forEach(e => {
    const sid = getSourceOrfId(e);
    let o = bySid.get(sid);
    if (!o) {
      o = {
        sourceOrfId: sid,
        gene: e.gene, elemType: e.elem_type, gene_biotype: e.gene_biotype || e.elem_type || '', gene_desc: e.gene_desc || '',
        tx: e.tx || '', tx_name: e.tx_name || '', orf: e.orf, trigger: e.trigger,
        refGenome: e.ref_genome, chrom: e.chrom, start: e.start_hg38, end: e.end_hg38, strand: e.strand,
        cytoband: e.cytoband, altRef: e.alt_genome_ref, ensg: e.ensg, uniprot: e.source_uniprot,
        tissues: new Set(), hlas: new Set(), safeHlas: new Set(), cells: new Set(),
        cancerSummary: e.cancer_summary || '', maxPct: e._maxPct ?? -1,
        topEv: e.evidence, topEvRank: EV_ORDER[e.evidence] ?? 9,
        total: 0, safe: 0, unmeasured: 0, caution: 0, avoid: 0,
        safePeps: [], recordIds: [], recordFreqs: [],
        _pctSet: new Set(), _ancSet: new Set(),
        _firstPct: e.hprc_pct ?? null, _firstAnc: e.hprc_anc || null,
        _firstPopNote: e.hprc_pct == null ? 'Not estimated' : e.pop_note,
        _firstPopDenom: e.pop_denominator || '',
        popProseUnverified: e.pop_prose_unverified || '',
      };
      bySid.set(sid, o);
    }
    o.total++;
    o.recordIds.push(e.id);
    const pctKey = e.hprc_pct == null ? 'null' : String(Number(e.hprc_pct));
    o._pctSet.add(pctKey);
    o._ancSet.add(stableAncKey(e.hprc_anc));
    o.recordFreqs.push({ id: e.id, pep: e.pep, hprcPct: e.hprc_pct ?? null, popNote: e.hprc_pct == null ? 'Not estimated' : e.pop_note });
    if (e.safety === 'Safe') { o.safe++; o.safePeps.push(`${e.pep}(${e.hla.replace('HLA-','')})`); }
    else if (e.safety === 'Unmeasured') o.unmeasured++;
    else if (e.safety === 'Caution') o.caution++;
    else o.avoid++;
    if (!o.uniprot && e.source_uniprot) o.uniprot = e.source_uniprot;
    if (!o.popProseUnverified && e.pop_prose_unverified) o.popProseUnverified = e.pop_prose_unverified;
    if ((e._maxPct ?? -1) > o.maxPct) { o.maxPct = e._maxPct; o.cancerSummary = e.cancer_summary || o.cancerSummary; }
    (e.tissues || []).forEach(t => o.tissues.add(t));
    (e._hlas || []).forEach(h => { o.hlas.add(h); if (e.safety === 'Safe') o.safeHlas.add(h); });
    (e.cells || []).forEach(c => o.cells.add(c));
    const r = EV_ORDER[e.evidence] ?? 9;
    if (r < o.topEvRank) { o.topEvRank = r; o.topEv = e.evidence; }
  });
  return [...bySid.values()].map(o => {
    const freqDiffers = o._pctSet.size > 1 || o._ancSet.size > 1;
    o.freqDiffers = freqDiffers;
    if (freqDiffers) {
      const vals = [...new Set(o.recordFreqs.map(rf => fmtPctLabel(rf.hprcPct)))].sort();
      o.hprcPct = null;
      o.anc = null;
      o.popNote = `Differs across records (${vals.join(' vs. ')})`;
      o.popDenom = 'Within-ORF record values differ (see individual records)';
    } else {
      o.hprcPct = o._firstPct;
      o.anc = o._firstAnc;
      o.popNote = o._firstPopNote;
      o.popDenom = o._firstPopDenom;
    }
    o.recordIds.sort();
    o.safePeps.sort();
    o.tissues = new Set([...o.tissues].sort());
    o.hlas = new Set([...o.hlas].sort());
    o.safeHlas = new Set([...o.safeHlas].sort());
    o.cells = new Set([...o.cells].sort());
    delete o._pctSet; delete o._ancSet; delete o._firstPct; delete o._firstAnc; delete o._firstPopNote; delete o._firstPopDenom;
    return o;
  }).sort((a, b) => a.gene.localeCompare(b.gene) || a.sourceOrfId.localeCompare(b.sourceOrfId));
}

function buildTargetSummaryRows(epList) {
  const orfRows = buildSourceOrfRows(epList);
  const byGene = new Map();
  orfRows.forEach(o => {
    let g = byGene.get(o.gene);
    if (!g) {
      g = {
        gene: o.gene, elemType: o.elemType, gene_biotype: o.gene_biotype, gene_desc: o.gene_desc,
        tx: o.tx, tx_name: o.tx_name, orf: o.orf, trigger: o.trigger,
        refGenome: o.refGenome, chrom: o.chrom, start: o.start, end: o.end, strand: o.strand,
        cytoband: o.cytoband, altRef: o.altRef, ensg: o.ensg, uniprot: o.uniprot,
        tissues: new Set(), hlas: new Set(), safeHlas: new Set(), cells: new Set(),
        cancerSummary: o.cancerSummary, maxPct: o.maxPct,
        topEv: o.topEv, topEvRank: o.topEvRank,
        total: 0, safe: 0, unmeasured: 0, caution: 0, avoid: 0,
        safePeps: [], recordIds: [], orfs: [], sourceOrfIds: [],
        popProseUnverified: o.popProseUnverified || '',
      };
      byGene.set(o.gene, g);
    }
    g.orfs.push(o);
    g.sourceOrfIds.push(o.sourceOrfId);
    g.total += o.total;
    g.safe += o.safe;
    g.unmeasured += o.unmeasured;
    g.caution += o.caution;
    g.avoid += o.avoid;
    o.recordIds.forEach(id => g.recordIds.push(id));
    o.safePeps.forEach(sp => g.safePeps.push(sp));
    if (!g.uniprot && o.uniprot) g.uniprot = o.uniprot;
    if (!g.popProseUnverified && o.popProseUnverified) g.popProseUnverified = o.popProseUnverified;
    if (o.maxPct > g.maxPct) { g.maxPct = o.maxPct; g.cancerSummary = o.cancerSummary || g.cancerSummary; }
    o.tissues.forEach(t => g.tissues.add(t));
    o.hlas.forEach(h => g.hlas.add(h));
    o.safeHlas.forEach(h => g.safeHlas.add(h));
    o.cells.forEach(c => g.cells.add(c));
    if (o.topEvRank < g.topEvRank) { g.topEvRank = o.topEvRank; g.topEv = o.topEv; }
  });
  return [...byGene.values()].map(g => {
    g.sourceOrfIds.sort();
    g.recordIds.sort();
    g.safePeps.sort();
    g.tissues = new Set([...g.tissues].sort());
    g.hlas = new Set([...g.hlas].sort());
    g.safeHlas = new Set([...g.safeHlas].sort());
    g.cells = new Set([...g.cells].sort());
    const uniqOrfLabels = new Set(g.orfs.map(o => o.orf));
    g.uniqueOrfCount = uniqOrfLabels.size;
    if (uniqOrfLabels.size > 1) g.orf = `Multiple ORFs (${uniqOrfLabels.size})`;
    const anyWithinDiff = g.orfs.some(o => o.freqDiffers);
    const pctKeys = new Set(g.orfs.map(o => o.hprcPct == null ? 'null' : String(Number(o.hprcPct))));
    const ancKeys = new Set(g.orfs.map(o => stableAncKey(o.anc)));
    const acrossDiff = pctKeys.size > 1 || ancKeys.size > 1;
    g.withinOrfDiff = anyWithinDiff;
    g.acrossOrfDiff = acrossDiff;
    g.multiOrfFreq = anyWithinDiff || acrossDiff;
    if (acrossDiff || (anyWithinDiff && g.orfs.length > 1)) {
      g.hprcPct = null;
      g.anc = null;
      g.freqStatus = 'Multiple ORFs';
      g.popNote = 'Multiple ORFs';
      g.popDenom = 'Multiple source ORFs (expand or export by source ORF)';
    } else if (anyWithinDiff) {
      g.hprcPct = null;
      g.anc = null;
      g.freqStatus = 'Differs across records';
      g.popNote = g.orfs[0].popNote;
      g.popDenom = g.orfs[0].popDenom;
    } else {
      g.hprcPct = g.orfs[0].hprcPct;
      g.anc = g.orfs[0].anc;
      g.freqStatus = g.hprcPct == null ? 'Not estimated' : 'consistent';
      g.popNote = g.orfs[0].popNote;
      g.popDenom = g.orfs[0].popDenom;
    }
    return g;
  }).sort((a, b) => a.gene.localeCompare(b.gene));
}

function renderTargetsTable() {
  const psb = document.getElementById('parent-summary-bar');
  if (psb) psb.style.display = 'none';
  const rows = buildTargetSummaryRows(filteredEpitopes);
  const st = SORT_STATE.tgt;
  rows.sort((a, b) => {
    let c = 0;
    if (st.col === 'gene') c = a.gene.localeCompare(b.gene, undefined, { numeric: true });
    else if (st.col === 'tissue') c = ((a.maxPct ?? -1) - (b.maxPct ?? -1)) || ([...a.tissues][0] || '').localeCompare([...b.tissues][0] || '');
    else if (st.col === 'evidence') c = (a.topEvRank - b.topEvRank) || (b.safe - a.safe) || (b.unmeasured - a.unmeasured);
    else if (st.col === 'donors') c = cmpNullableDesc(b.hprcPct, a.hprcPct) || (a.hlas.size - b.hlas.size);
    else c = (a.safe - b.safe) || (a.unmeasured - b.unmeasured) || (a.total - b.total);
    return c * st.dir;
  });
  filteredTargetRows = rows;

  document.getElementById('ep-count').textContent = `${rows.length} target${rows.length === 1 ? '' : 's'} (${filteredEpitopes.length} record${filteredEpitopes.length === 1 ? '' : 's'})`;
  const scopeEl = document.getElementById('ep-export-scope');
  if (scopeEl) scopeEl.textContent = `Export targets (${rows.length}):`;
  const tb = document.getElementById('tgt-tbody');
  tb.innerHTML = '';
  rows.forEach(g => {
    const tr = document.createElement('tr');
    tr.className = 'row-click';
    const flagParts = [];
    if (g.unmeasured) flagParts.push(`${g.unmeasured} GTEx unmeasured`);
    if (g.caution) flagParts.push(`${g.caution} tissue/mimicry check`);
    if (g.avoid) flagParts.push(`${g.avoid} flagged`);
    const flagStr = flagParts.length
      ? flagParts.join(' · ')
      : `0/${g.total} flagged in Swiss-Prot & GTEx screen`;
    const sPct = g.total ? ((g.safe / g.total) * 100).toFixed(0) : '0';
    const stHtml = g.safe > 0
      ? `<span class="status st-ok">${g.safe} / ${g.total} (${sPct}%) no screen flags</span>`
      : (g.caution > 0
        ? `<span class="status st-warn">${bi('exclamation-triangle-fill', 12)} 0 / ${g.total} (0%) no screen flags</span>`
        : (g.avoid > 0
          ? `<span class="status st-danger">${bi('x-circle-fill', 12)} 0 / ${g.total} (0%) no screen flags</span>`
          : `<span class="status" style="background:#f1f5f9;color:#475569;border:1px solid #cbd5e1;">${g.unmeasured} / ${g.total} GTEx unmeasured</span>`));
    const locTxt = g.cytoband ? `${g.cytoband} (${g.chrom})` : (g.chrom || '');
    const upTxt = g.uniprot ? ` · ${g.uniprot.split(' ')[0]}` : '';
    const drill = `event.preventDefault();event.stopPropagation();document.getElementById('f-q').value='${esc(g.gene)}';epPage=1;setFindView('epitopes')`;
    const freqCellHtml = g.multiOrfFreq
      ? `<span class="sub"><strong>${esc(g.freqStatus)}</strong></span>
        <details class="orf-expand" onclick="event.stopPropagation()">
          <summary>Show ${g.orfs.length} source ORF${g.orfs.length === 1 ? '' : 's'}</summary>
          <ul class="orf-expand-list">${g.orfs.map(o => {
            const ancBits = o.anc ? ` · ${REQ_ANC_GROUPS.map(p => `${p} ${o.anc[p] ?? '—'}%`).join(', ')}` : '';
            const recBits = o.freqDiffers ? `<br/><span class="mono" style="font-size:11px;">${o.recordFreqs.map(rf => `${esc(rf.pep)}: ${esc(fmtPctLabel(rf.hprcPct))}`).join(' · ')}</span>` : '';
            return `<li><strong>${esc(cleanOrfDisplay(o.orf))}</strong> (${o.total} record${o.total === 1 ? '' : 's'}): ${o.freqDiffers ? esc(o.popNote) : esc(fmtPctLabel(o.hprcPct)) + esc(ancBits)}<br/><span class="note-line" style="font-size:11px;">${esc(o.sourceOrfId)} · ${esc(formatPopDenomDisplay(o.popDenom))}</span>${recBits}</li>`;
          }).join('')}</ul>
        </details>`
      : `<span class="sub">${esc(g.popNote)}</span>`;
    tr.innerHTML = `
      <td><a class="cell-primary" href="#find?q=${encodeURIComponent(g.gene)}" onclick="${drill}">${esc(g.gene)}${shortBiotypeBadge(g)}</a><span class="sub">${g.tx_name ? esc(g.tx_name) + ' · ' : ''}${esc(locTxt)}${esc(upTxt)}${g.gene_desc ? ' · ' + esc(g.gene_desc.slice(0, 56)) : ''}</span></td>
      <td>${renderTissueCellHtml(g.cancerSummary, [...g.tissues], g.trigger)}</td>
      <td><span class="cell-primary">${esc(shortEvidence(g.topEv))}</span><span class="sub">${g.cells.size ? 'Models: ' + [...g.cells].slice(0, 3).join(', ') : esc(g.elemType || 'Dark-genome screen')}</span></td>
      <td>${stHtml}<span class="sub">${esc(flagStr)}</span></td>
      <td><span class="cell-primary">${g.hlas.size} predicted HLA allele${g.hlas.size === 1 ? '' : 's'}</span>${freqCellHtml}</td>
    `;
    tr.onclick = (ev) => {
      if (ev.target.closest('details, summary, a, button')) return;
      document.getElementById('f-q').value = g.gene;
      epPage = 1;
      setFindView('epitopes');
    };
    tb.appendChild(tr);
  });
}

function renderSourceOrfsTable() {
  const psb = document.getElementById('parent-summary-bar');
  if (psb) psb.style.display = 'none';
  const rows = buildSourceOrfRows(filteredEpitopes);
  document.getElementById('ep-count').textContent = `${rows.length} source ORF${rows.length === 1 ? '' : 's'} (${filteredEpitopes.length} record${filteredEpitopes.length === 1 ? '' : 's'})`;
  const scopeEl = document.getElementById('ep-export-scope');
  if (scopeEl) scopeEl.textContent = `Export source ORFs (${rows.length}):`;
  const tb = document.getElementById('orf-tbody');
  if (!tb) return;
  tb.innerHTML = '';
  rows.forEach(o => {
    const tr = document.createElement('tr');
    const locTxt = o.cytoband ? `${o.cytoband} (${o.chrom})` : (o.chrom || '—');
    const oParts = [];
    if (o.unmeasured) oParts.push(`${o.unmeasured} unmeasured`);
    if (o.caution) oParts.push(`${o.caution} check`);
    if (o.avoid) oParts.push(`${o.avoid} flagged`);
    const oFlagStr = oParts.length ? oParts.join(' · ') : `0/${o.total} flagged`;
    const oPct = o.total ? ((o.safe / o.total) * 100).toFixed(0) : '0';
    const stHtml = o.safe > 0
      ? `<span class="status st-ok">${o.safe} / ${o.total} (${oPct}%) no screen flags</span>`
      : (o.caution > 0
        ? `<span class="status st-warn">0 / ${o.total} (0%) no screen flags</span>`
        : (o.avoid > 0
          ? `<span class="status st-danger">0 / ${o.total} (0%) no screen flags</span>`
          : `<span class="status" style="background:#f1f5f9;color:#475569;border:1px solid #cbd5e1;">${o.unmeasured} / ${o.total} GTEx unmeasured</span>`));
    const ancStr = o.anc ? REQ_ANC_GROUPS.map(p => `${p} ${o.anc[p] ?? '—'}%`).join(' · ') : '';
    const freqHtml = o.freqDiffers
      ? `<strong>${esc(o.popNote)}</strong><span class="sub mono">${o.recordFreqs.map(rf => `${esc(rf.pep)}: ${esc(fmtPctLabel(rf.hprcPct))}`).join(' · ')}</span>`
      : `<strong>${esc(fmtPctLabel(o.hprcPct))}</strong>${ancStr ? `<span class="sub mono">${esc(ancStr)}</span>` : ''}<span class="sub">${esc(o.popNote)}</span>`;
    tr.innerHTML = `
      <td><strong>${esc(cleanOrfDisplay(o.orf))}</strong><span class="sub mono">${esc(o.sourceOrfId)}</span></td>
      <td><a class="cell-primary" href="#find?q=${encodeURIComponent(o.gene)}" onclick="event.preventDefault();document.getElementById('f-q').value='${esc(o.gene)}';epPage=1;setFindView('epitopes')">${esc(o.gene)}</a><span class="sub">${esc(locTxt)}${o.tx ? ' · ' + esc(o.tx) : ''}</span></td>
      <td><span class="cell-primary">${esc(shortEvidence(o.topEv))}</span><span class="sub">${esc(o.trigger)}</span></td>
      <td>${stHtml}<span class="sub">${esc(oFlagStr)}</span></td>
      <td>${freqHtml}<span class="sub">${esc(formatPopDenomDisplay(o.popDenom))}</span></td>
    `;
    tb.appendChild(tr);
  });
}

function renderCancersTable() {
  const psb = document.getElementById('parent-summary-bar');
  if (psb) psb.style.display = 'none';
  const byTissue = new Map();
  filteredEpitopes.forEach(e => {
    const pctMap = {};
    parseCancerPcts(e.cancer_summary).forEach(p => { pctMap[p.name.toLowerCase()] = p.pct; });
    (e.tissues || []).forEach(t => {
      if (!t || /unassigned/i.test(t)) return;
      let c = byTissue.get(t);
      if (!c) {
        c = { tissue: t, safe: 0, unmeasured: 0, caution: 0, avoid: 0, total: 0, targets: new Set(), hlas: new Set(), triggers: new Set(), topGene: '', topPct: -1 };
        byTissue.set(t, c);
      }
      c.total++;
      if (e.safety === 'Safe') c.safe++;
      else if (e.safety === 'Unmeasured') c.unmeasured++;
      else if (e.safety === 'Caution') c.caution++;
      else c.avoid++;
      c.targets.add(e.gene);
      e._hlas.forEach(h => c.hlas.add(h));
      c.triggers.add(e.trigger);
      const shortT = shortCancerName(t).toLowerCase();
      const myPct = pctMap[shortT] ?? pctMap[t.toLowerCase()] ?? -1;
      if (myPct > c.topPct) { c.topPct = myPct; c.topGene = e.gene; }
      else if (!c.topGene) c.topGene = e.gene;
    });
  });

  const rows = [...byTissue.values()];
  const st = SORT_STATE.can;
  rows.sort((a, b) => {
    let c = 0;
    if (st.col === 'tissue') c = a.tissue.localeCompare(b.tissue);
    else if (st.col === 'targets') c = (a.targets.size - b.targets.size) || (a.safe - b.safe);
    else if (st.col === 'topPct') c = (a.topPct - b.topPct) || (a.safe - b.safe);
    else if (st.col === 'hlas') c = (a.hlas.size - b.hlas.size) || (a.safe - b.safe);
    else c = (a.safe - b.safe) || (a.total - b.total);
    return c * st.dir;
  });

  document.getElementById('ep-count').textContent = `${rows.length} cancer type${rows.length === 1 ? '' : 's'} (${filteredEpitopes.length} record${filteredEpitopes.length === 1 ? '' : 's'})`;
  const scopeEl = document.getElementById('ep-export-scope');
  if (scopeEl) scopeEl.textContent = `Export records (${filteredEpitopes.length}):`;
  const tb = document.getElementById('can-tbody');
  tb.innerHTML = '';
  rows.forEach(c => {
    const tr = document.createElement('tr');
    tr.className = 'row-click';
    const topHtml = c.topPct >= 0
      ? `<span class="cancer-pair">${esc(c.topGene)}<span class="cancer-pct">${c.topPct}%</span></span><span class="sub">% of TCGA tumors</span>`
      : `<span class="cell-primary">${esc(c.topGene || '—')}</span>`;
    const shortNm = shortCancerName(c.tissue);
    const drill = `event.preventDefault();event.stopPropagation();document.getElementById('f-tissue').value='${esc(c.tissue)}';SORT_STATE.ep={col:'tissue',dir:-1};updateSortHeaders('ep');epPage=1;setFindView('epitopes')`;
    const cSubParts = [];
    if (c.unmeasured) cSubParts.push(`${c.unmeasured} unmeas.`);
    if (c.caution) cSubParts.push(`${c.caution} check`);
    if (c.avoid) cSubParts.push(`${c.avoid} avoid`);
    const cPct = c.total ? ((c.safe / c.total) * 100).toFixed(1) : '0.0';
    const stHtml = c.safe > 0
      ? `<span class="status st-ok">${c.safe} / ${c.total} (${cPct}%)</span>`
      : (c.caution > 0
        ? `<span class="status st-warn">${bi('exclamation-triangle-fill', 12)} 0 / ${c.total} (0%)</span>`
        : (c.avoid > 0
          ? `<span class="status st-danger">${bi('x-circle-fill', 12)} 0 / ${c.total} (0%)</span>`
          : `<span class="status" style="background:#f1f5f9;color:#475569;border:1px solid #cbd5e1;">${c.unmeasured} unmeas. / ${c.total}</span>`));
    tr.innerHTML = `
      <td><a class="cell-primary" href="#find?tissue=${encodeURIComponent(c.tissue)}" onclick="${drill}">${esc(shortNm)}</a>${shortNm !== c.tissue ? `<span class="sub">${esc(c.tissue)}</span>` : ''}</td>
      <td class="num">${stHtml}${cSubParts.length ? `<span class="sub">${esc(cSubParts.join(' · '))}</span>` : ''}</td>
      <td class="num mono"><strong>${c.targets.size}</strong></td>
      <td>${topHtml}</td>
      <td><span class="cell-primary">${c.hlas.size} HLA alleles</span><span class="sub">${esc([...c.triggers].join(' · '))}</span></td>
    `;
    tr.onclick = () => {
      document.getElementById('f-tissue').value = c.tissue;
      SORT_STATE.ep = { col: 'tissue', dir: -1 };
      updateSortHeaders('ep');
      epPage = 1;
      setFindView('epitopes');
    };
    tb.appendChild(tr);
  });
}

// =====================================================================
// CRYSTAL-CLEAR EXPORTS (EPITOPES, TARGETS, BED6, FASTA, COVERAGE, SCREENER)
// =====================================================================
function buildEpitopeExport(arr) {
  const hdr = [
    'record_id', 'release_date', 'release_id', 'manifest_url', 'source_orf_id', 'peptide', 'length', 'hla_primary', 'hla_all', 'netmhcpan_rank_el',
    'source_gene', 'gene_biotype', 'gene_description', 'aliases', 'source_orf', 'element_type',
    'highest_evidence_tier', 'ev_peptide_ms', 'ev_protein', 'ev_orf_translation', 'ev_rna', 'parent_ms_note', 'expr_profile_status',
    'reference_genome', 'chrom_hg38', 'transcript_start_hg38', 'transcript_end_hg38', 'orf_start_hg38', 'orf_end_hg38', 'strand', 'cytoband', 'alt_genome_ref',
    'ensembl_id', 'transcript_id', 'transcript_name', 'tx_exons', 'source_uniprot', 'source_aa_pos', 'orf_origin',
    'cancers_tissues', 'cancer_prevalence_locus_pct', 'cancer_prevalence_estimand', 'cancer_prevalence_source', 'cancer_prevalence_legacy', 'expression_or_induction_context',
    'screen_status', 'orf_screen_status', 'peptide_screen_status', 'gtex_screen_status', 'gtex_max_somatic_tpm', 'gtex_max_somatic_tissue', 'tcr_risk_class', 'closest_normal_peptide', 'closest_normal_gene', 'closest_normal_uniprot', 'normal_organ_risk',
    'source_locus_freq_pct', 'source_locus_denominator', 'hprc_afr_pct', 'hprc_amr_pct', 'hprc_eas_pct', 'hprc_eur_pct', 'hprc_sas_pct',
    'curated_ccle_cell_lines', 'mw_da', 'gravy', 'net_charge_pH7_4', 'synthesis_notes', 'literature',
    'ucsc_hg38_url', 'source_uniprot_url', 'closest_normal_uniprot_url', 'pandark_uid', 'pandark_link_kind', 'pop_source_match_status',
  ];
  const rows = arr.map(e => {
    const ch = peptideChemistry(e.pep);
    const tcr = tcrRiskClass(e.pep.length, e.d_il, e.mm_pos);
    const anc = e.hprc_anc || {};
    const ucscS = e.gene_start || e.start_hg38 || 0;
    const ucscE = e.gene_end || e.end_hg38 || ucscS;
    const ucsc = (e.chrom && e.chrom.startsWith('chr') && ucscS > 0)
      ? `https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=${e.chrom}:${Math.max(1, ucscS - 500)}-${Math.max(ucscE, ucscS + 500) + 500}` : '';
    const srcUpAcc = e.source_uniprot ? e.source_uniprot.split(' ')[0] : '';
    const srcUpUrl = srcUpAcc ? `https://www.uniprot.org/uniprotkb/${srcUpAcc}` : '';
    const closeUpUrl = e.closest_acc ? `https://www.uniprot.org/uniprotkb/${e.closest_acc}` : '';
    return [
      e.id, DE_BUILD_DATE, DE_RELEASE_ID, DE_MANIFEST_URL, getSourceOrfId(e), e.pep, ch.len, e.hla, e.hla_all, e.el ?? '',
      e.gene, e.gene_biotype || e.elem_type || '', e.gene_desc || '', (e.aliases || []).join('; '), e.orf, e.elem_type || '',
      e.evidence, e.ev_peptide || '', e.ev_protein || '', e.ev_orf || '', e.ev_rna || '', e.parent_ms_note || '', e.expr_status || 'unknown',
      e.ref_genome || 'GRCh38', e.chrom || '', e.gene_start || '', e.gene_end || '', e.start_hg38 || '', e.end_hg38 || '', e.gene_strand || e.strand || '', e.cytoband || '', e.alt_genome_ref || '',
      e.ensg || '', e.tx || '', e.tx_name || '', e.tx_exons || '', e.source_uniprot || 'Novel dark ORF (not in Swiss-Prot)', e.source_aa_pos || '', e.orf_origin || '',
      (e.tissues || []).join('; '), e.cancer_summary || '', e.cancer_summary_estimand || '', e.cancer_summary_src || '', e.cancer_summary_legacy || '', e.trigger,
      screenLabel(e.safety), screenLabel(e.orf_safety), screenLabel(e.peptide_safety), e.gtex_screen_status || '', e.gtex_max_somatic_tpm ?? '', e.gtex_max_somatic_tissue || '', tcr.label, e.closest_pep || '', e.closest_gene || '', e.closest_acc || '', e.organ_note || '',
      e.hprc_pct == null ? 'Not estimated' : e.hprc_pct, e.pop_denominator || '',
      anc.AFR ?? 'Not estimated', anc.AMR ?? 'Not estimated', anc.EAS ?? 'Not estimated', anc.EUR ?? 'Not estimated', anc.SAS ?? 'Not estimated',
      (e.cells || []).join('; '), ch.mw, ch.gravy, ch.charge, ch.note, e.literature || '',
      ucsc, srcUpUrl, closeUpUrl, e.pandark_uid || '', e.pandark_link_kind || '', e.pop_source_match_status || '',
    ];
  });
  return { hdr, rows };
}

function buildSourceOrfExport(epList) {
  const rowsObj = buildSourceOrfRows(epList);
  const hdr = [
    'source_orf_id', 'release_date', 'release_id', 'manifest_url', 'target_gene', 'transcript_id', 'source_orf', 'element_type',
    'reference_genome', 'chrom_hg38', 'start_hg38', 'end_hg38', 'strand', 'cytoband', 'alt_genome_ref',
    'ensembl_id', 'source_uniprot', 'top_evidence', 'total_records', 'no_flag_records', 'gtex_unmeasured_records', 'check_records', 'flagged_avoid_records',
    'record_ids', 'hla_alleles', 'cancers_tissues', 'expression_or_induction_context',
    'source_locus_freq_pct', 'record_freq_breakdown', 'source_locus_denominator',
    'hprc_afr_pct', 'hprc_amr_pct', 'hprc_eas_pct', 'hprc_eur_pct', 'hprc_sas_pct', 'curated_cell_lines',
  ];
  const rows = rowsObj.map(o => {
    const anc = o.anc || {};
    const breakdown = o.freqDiffers ? o.recordFreqs.map(rf => `${rf.id}=${fmtPctLabel(rf.hprcPct)}`).join('; ') : '';
    const freqOut = o.freqDiffers ? 'Differs across records' : (o.hprcPct == null ? 'Not estimated' : o.hprcPct);
    return [
      o.sourceOrfId, DE_BUILD_DATE, DE_RELEASE_ID, DE_MANIFEST_URL, o.gene, o.tx, o.orf, o.elemType,
      o.refGenome || 'GRCh38', o.chrom || '', o.start || '', o.end || '', o.strand || '', o.cytoband || '', o.altRef || '',
      o.ensg || '', o.uniprot || 'Novel dark ORF (not in Swiss-Prot)', o.topEv, o.total, o.safe, o.unmeasured, o.caution, o.avoid,
      o.recordIds.join('; '), [...o.hlas].join('; '), [...o.tissues].join('; '), o.trigger,
      freqOut, breakdown, o.popDenom || '',
      anc.AFR ?? 'Not estimated', anc.AMR ?? 'Not estimated', anc.EAS ?? 'Not estimated', anc.EUR ?? 'Not estimated', anc.SAS ?? 'Not estimated',
      [...o.cells].join('; '),
    ];
  });
  return { hdr, rows };
}

function buildTargetExport(epList) {
  const rowsObj = buildTargetSummaryRows(epList);
  const hdr = [
    'target_gene', 'release_date', 'release_id', 'manifest_url', 'element_type', 'source_orf', 'source_orf_count', 'source_orf_ids', 'record_ids',
    'reference_genome', 'chrom_hg38', 'start_hg38', 'end_hg38', 'strand', 'cytoband', 'alt_genome_ref',
    'ensembl_id', 'source_uniprot', 'top_evidence', 'total_epitopes', 'no_flag_epitopes', 'gtex_unmeasured_epitopes', 'check_epitopes', 'flagged_avoid_epitopes',
    'top_no_flag_epitopes', 'hla_alleles', 'cancers_tissues', 'expression_or_induction_context',
    'source_locus_freq_pct', 'source_orf_breakdown', 'source_locus_denominator', 'hprc_afr_pct', 'hprc_amr_pct', 'hprc_eas_pct', 'hprc_eur_pct', 'hprc_sas_pct', 'curated_cell_lines',
  ];
  const rows = rowsObj.map(g => {
    const anc = g.anc || {};
    const breakdown = g.multiOrfFreq
      ? g.orfs.map(o => {
          const val = o.freqDiffers ? o.recordFreqs.map(rf => `${rf.id}=${fmtPctLabel(rf.hprcPct)}`).join(',') : fmtPctLabel(o.hprcPct);
          return `${o.sourceOrfId}|${o.orf}|${val}`;
        }).join('; ')
      : '';
    const freqOut = g.multiOrfFreq ? g.freqStatus : (g.hprcPct == null ? 'Not estimated' : g.hprcPct);
    const ancOut = k => g.multiOrfFreq ? g.freqStatus : (anc[k] ?? 'Not estimated');
    return [
      g.gene, DE_BUILD_DATE, DE_RELEASE_ID, DE_MANIFEST_URL, g.elemType, g.orf, g.orfs.length, g.sourceOrfIds.join('; '), g.recordIds.join('; '),
      g.refGenome || 'GRCh38', g.chrom || '', g.start || '', g.end || '', g.strand || '', g.cytoband || '', g.altRef || '',
      g.ensg || '', g.uniprot || 'Novel dark ORF (not in Swiss-Prot)', g.topEv, g.total, g.safe, g.unmeasured, g.caution, g.avoid,
      g.safePeps.slice(0, 6).join('; '), [...g.hlas].join('; '), [...g.tissues].join('; '), g.trigger,
      freqOut, breakdown, g.popDenom || '',
      ancOut('AFR'), ancOut('AMR'), ancOut('EAS'), ancOut('EUR'), ancOut('SAS'), [...g.cells].join('; '),
    ];
  });
  return { hdr, rows };
}

function exportEpitopesBed6(arr, filenameBase) {
  const seen = new Set();
  const lines = [];
  arr.forEach(e => {
    if (!e.chrom || !e.chrom.startsWith('chr') || !e.start_hg38) return;
    const key = e.id || `${e.gene}|${e.chrom}|${e.start_hg38}|${e.end_hg38}|${e.pep}`;
    if (seen.has(key)) return;
    seen.add(key);
    const s0 = Math.max(0, e.start_hg38 - 1);
    const e0 = Math.max(e.start_hg38, e.end_hg38 || e.start_hg38 + 1);
    const sl = screenLabel(e.safety).replace(/\s+/g, '_');
    const nm = `${e.id}|${e.hla.replace('HLA-','')}|${sl}`;
    const score = e.safety === 'Safe' ? 1000 : (e.safety === 'Unmeasured' ? 750 : (e.safety === 'Caution' ? 500 : 100));
    const st = (e.strand === '+' || e.strand === '-') ? e.strand : '.';
    lines.push(`${e.chrom}\t${s0}\t${e0}\t${nm}\t${score}\t${st}`);
  });
  if (!lines.length) return;
  dlFile(`${filenameBase}_hg38.bed`, lines.join('\n') + '\n', 'text/plain');
}

function exportEpitopesFastaList(arr, filenameBase) {
  if (!arr.length) return;
  const txt = arr.map(e => `>${e.id}|${e.pep}|${e.gene}|${e.hla.replace(/\s+/g,'')}|${e.chrom}:${e.start_hg38}-${e.end_hg38}|${e.source_uniprot ? e.source_uniprot.split(' ')[0] : 'novel'}|${e.evidence}|${screenLabel(e.safety)}\n${e.pep}`).join('\n') + '\n';
  dlFile(`${filenameBase}.fasta`, txt, 'text/plain');
}

function exportCurrentFind(fmt) {
  if (findView === 'targets' && (fmt === 'tsv' || fmt === 'csv')) {
    const { hdr, rows } = buildTargetExport(filteredEpitopes);
    return exportTable(hdr, rows, `DarkEpi_${rows.length}_targets`, fmt);
  }
  if (findView === 'orfs' && (fmt === 'tsv' || fmt === 'csv')) {
    const { hdr, rows } = buildSourceOrfExport(filteredEpitopes);
    return exportTable(hdr, rows, `DarkEpi_${rows.length}_source_orfs`, fmt);
  }
  if (fmt === 'bed') return exportEpitopesBed6(filteredEpitopes, `DarkEpi_${filteredEpitopes.length}_epitopes`);
  if (fmt === 'fasta') return exportEpitopesFastaList(filteredEpitopes, `DarkEpi_${filteredEpitopes.length}_epitopes`);
  const { hdr, rows } = buildEpitopeExport(filteredEpitopes);
  exportTable(hdr, rows, `DarkEpi_${filteredEpitopes.length}_epitopes`, fmt);
}

function exportCurated(slice, fmt) {
  if (slice === 'targets') {
    const { hdr, rows } = buildTargetExport(APP.epitopes);
    return exportTable(hdr, rows, 'DarkEpi_all_87_targets', fmt);
  }
  if (slice === 'orfs') {
    const { hdr, rows } = buildSourceOrfExport(APP.epitopes);
    return exportTable(hdr, rows, `DarkEpi_all_${rows.length}_source_orfs`, fmt);
  }
  let arr = APP.epitopes;
  if (slice === 'safe') arr = arr.filter(e => e.safety === 'Safe');
  else if (slice === 'inducible') arr = arr.filter(e => e.trigger === 'Radiation-induced' || e.trigger === 'Epigenetic / Drug');
  else if (slice === 'herv') arr = arr.filter(e => e.elem_type === 'HERV / TE');
  else if (slice === 'popvar') arr = arr.filter(e => e.trigger === 'Population variant' || (e.ref_genome || '').includes('Absent'));

  const outSlug = slice === 'safe' ? 'no_screen_flags' : slice;
  if (fmt === 'bed') return exportEpitopesBed6(arr, `DarkEpi_${outSlug}`);
  if (fmt === 'fasta') return exportEpitopesFastaList(arr, `DarkEpi_${outSlug}`);
  const { hdr, rows } = buildEpitopeExport(arr);
  exportTable(hdr, rows, `DarkEpi_${outSlug}_${arr.length}_epitopes`, fmt);
}

// =====================================================================
// MULTI-EPITOPE PANEL SHORTLIST & COMBINED COVERAGE
// =====================================================================
// Combined headline coverage computation intentionally withheld: see recalcCoverage().

function togglePanelId(id) {
  const ep = APP.epitopesById[id];
  if (!ep) return;
  if (selectedPanel.has(id)) selectedPanel.delete(id);
  else selectedPanel.set(id, ep);
  updatePanelBar();
  renderFind(false);
}
function togglePanelPep(idOrPep) {
  if (APP.epitopesById[idOrPep]) return togglePanelId(idOrPep);
  const matches = APP.epitopesByPepList[idOrPep] || [];
  if (matches.length === 1) return togglePanelId(matches[0].id);
}
function clearPanel() { selectedPanel.clear(); updatePanelBar(); renderFind(false); }

function updatePanelBar() {
  const bar = document.getElementById('panel-bar');
  if (!bar) return;
  if (!selectedPanel.size) { bar.style.display = 'none'; return; }
  const eps = [...selectedPanel.values()];
  const nSeq = new Set(eps.map(e => e.pep)).size;
  const nTargets = new Set(eps.map(e => e.gene)).size;
  const nUnest = eps.filter(e => e.hprc_pct == null).length;
  const unestBit = nUnest ? ` &middot; ${nUnest} with locus frequency not estimated` : '';
  bar.style.display = 'flex';
  document.getElementById('panel-bar-info').innerHTML =
    `<strong>Panel shortlist:</strong> ${eps.length} record${eps.length === 1 ? '' : 's'} (${nSeq} distinct sequence${nSeq === 1 ? '' : 's'}, ${nTargets} source${nTargets === 1 ? '' : 's'})${unestBit} &middot; <span class="note-line">Compare per-group frequencies in tab 3</span>`;
}

function openPanelCoverage() {
  switchTab('models');
  const sel = document.getElementById('cov-preset');
  if (sel.querySelector('option[value="__panel__"]')) { sel.value = '__panel__'; applyCovPreset(); }
}

function exportPanelSynthesis(fmt = 'tsv') {
  const eps = [...selectedPanel.values()].sort(cmpDeterministicEp);
  if (!eps.length) return;
  const { hdr, rows } = buildEpitopeExport(eps);
  exportTable(hdr, rows, `DarkEpi_panel_${eps.length}_synthesis_order`, fmt);
}

// =====================================================================
// LIVE PARENT ORF DNA FETCHER (UCSC hg38 CORS API)
// =====================================================================
function revComp(dna) {
  const mp = { A:'T', T:'A', C:'G', G:'C', N:'N', a:'t', t:'a', c:'g', g:'c', n:'n' };
  let out = '';
  for (let i = dna.length - 1; i >= 0; i--) out += mp[dna[i]] || 'N';
  return out;
}

async function fetchParentOrfDna() {
  const e = currentSheetEp;
  if (!e) return;
  const box = document.getElementById('orf-dna-box');
  if (!box) return;
  box.style.display = 'block';
  box.innerHTML = `<div class="note-line">Fetching GRCh38 DNA sequence from UCSC...</div>`;
  try {
    let intervals = [];
    let label = '';
    if (e.exons && e.exons.length) {
      intervals = e.exons;
      label = `GRCh38 spliced CDS (${intervals.length} exon${intervals.length > 1 ? 's' : ''}, ${e.chrom}:${e.start_hg38.toLocaleString()}-${e.end_hg38.toLocaleString()} ${e.strand || '+'})`;
    } else if (e.chrom && e.chrom.startsWith('chr') && e.start_hg38 > 0) {
      const e1 = Math.max(e.end_hg38 || e.start_hg38 + 1, e.start_hg38 + 1);
      if (e1 - e.start_hg38 > 25000) throw new Error(`Locus spans ${(e1 - e.start_hg38).toLocaleString()} bp (>25 kb cap). Use UCSC link.`);
      intervals = [[e.start_hg38, e1]];
      label = `GRCh38 genomic DNA (${e.chrom}:${e.start_hg38.toLocaleString()}-${e1.toLocaleString()} ${e.strand || '+'})`;
    } else {
      throw new Error('Multi-locus or non-reference locus without single GRCh38 span.');
    }
    const parts = [];
    for (const [s1, e1] of intervals) {
      const resp = await fetch(`https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=${e.chrom};start=${Math.max(0, s1 - 1)};end=${e1}`);
      if (!resp.ok) throw new Error(`UCSC API HTTP ${resp.status}`);
      const d = await resp.json();
      parts.push((d.dna || '').toUpperCase());
    }
    let seq = parts.join('');
    if (e.strand === '-') seq = revComp(seq);
    const header = `>${e.gene.replace(/\s+/g,'_')}|${e.pep}|${label}|${e.ensg || e.source_uniprot || 'DarkEpi'}`;
    lastFetchedOrfDna = { header, seq, filename: `${e.gene.replace(/[^A-Za-z0-9._-]+/g,'_')}_hg38.fna` };
    box.innerHTML = `<div class="code-block" style="max-height:150px;">${esc(header)}\n${esc(seq)}</div>
      <div style="margin-top:8px;display:flex;gap:8px;flex-wrap:wrap;align-items:center;">
        <button class="btn btn-sm" onclick="navigator.clipboard?.writeText(lastFetchedOrfDna.header + '\\n' + lastFetchedOrfDna.seq)">Copy DNA</button>
        <button class="btn btn-sm" onclick="dlFile(lastFetchedOrfDna.filename, lastFetchedOrfDna.header + '\\n' + lastFetchedOrfDna.seq + '\\n', 'text/plain')">Download DNA (.fna)</button>
        <span class="note-line">${seq.length.toLocaleString()} nt · ${esc(label)}</span>
      </div>`;
  } catch (err) {
    box.innerHTML = `<div class="note-line" style="color:var(--warn);">Could not fetch DNA sequence: ${esc(err.message)}</div>`;
  }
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
  const placedBoxes = [];
  const collides = (lx, ly, hw) => placedBoxes.some(b =>
    Math.abs(lx - b.lx) < (hw + b.hw + 3) && Math.abs(ly - b.ly) < 11.5
  );
  const pred = [...m.pred].sort((a,b) => a[0] - b[0]).map(([mz, i, ann, hit]) => {
    const x = xOf(mz), y = midY + i * scaleY;
    let lbl = '';
    if (topSet.has(ann)) {
      const hw = Math.max(12, ann.length * 2.8 + 2.5);
      const minX = padL + hw, maxX = W - padR - hw;
      const clampX = v => Math.max(minX, Math.min(maxX, v));
      const maxY = H - 40;
      const baseLy = Math.min(maxY, y + 11);
      const candidates = [
        [clampX(x), baseLy],
        [clampX(x), Math.min(maxY, baseLy + 12)],
        [clampX(x + 20), baseLy],
        [clampX(x - 20), baseLy],
        [clampX(x + 28), Math.min(maxY, baseLy + 11)],
        [clampX(x - 28), Math.min(maxY, baseLy + 11)],
        [clampX(x), Math.max(midY + 11, y - 4)],
        [clampX(x + 34), Math.max(midY + 11, y)],
        [clampX(x - 34), Math.max(midY + 11, y)],
      ];
      let chosen = candidates.find(([cx, cy]) => !collides(cx, cy, hw));
      if (!chosen) {
        chosen = [clampX(x), Math.min(maxY, baseLy + 22)];
      }
      const [lx, ly] = chosen;
      placedBoxes.push({ lx, ly, hw });
      const displaced = Math.hypot(lx - x, ly - (y + 11)) > 5;
      const leader = displaced
        ? `<line x1="${x.toFixed(1)}" y1="${y.toFixed(1)}" x2="${lx.toFixed(1)}" y2="${(ly - 8).toFixed(1)}" stroke="${hit ? '#0b57a4' : '#94a3b8'}" stroke-width="0.65" stroke-dasharray="1.5,1.5" opacity="0.7"/>`
        : '';
      lbl = `${leader}<text x="${lx.toFixed(1)}" y="${ly.toFixed(1)}" text-anchor="middle" font-size="8.5" font-family="Menlo,Consolas,monospace" fill="${hit ? '#0b57a4' : '#6b6b6b'}" stroke="#ffffff" stroke-width="2.6" stroke-linejoin="round" paint-order="stroke">${ann}</text>`;
    }
    return `<line x1="${x.toFixed(1)}" y1="${midY}" x2="${x.toFixed(1)}" y2="${y.toFixed(1)}" stroke="${hit ? '#0b57a4' : '#cccccc'}" stroke-width="${hit ? 1.6 : 0.9}"/>${lbl}`;
  }).join('');

  const ticks = [];
  for (let mz = minMz; mz <= maxMz; mz += 150) {
    const x = xOf(mz);
    ticks.push(`<line x1="${x.toFixed(1)}" y1="${midY-2}" x2="${x.toFixed(1)}" y2="${midY+2}" stroke="#6b6b6b"/><text x="${x.toFixed(1)}" y="${H-14}" text-anchor="middle" font-size="9" font-family="Menlo,Consolas,monospace" fill="#6b6b6b">${mz}</text>`);
  }

  return `<svg viewBox="0 0 ${W} ${H}" width="100%" style="display:block;">
    <text x="${padL}" y="14" font-size="10" font-weight="600" fill="#1a1a1a">&uarr; Observed HLA-I MS2</text>
    <text x="${padL}" y="${H-28}" font-size="10" font-weight="600" fill="#0b57a4">&darr; Prosit prediction (cosine ${m.cos.toFixed(3)}, ${m.matched} matched ions)</text>
    <line x1="${padL}" y1="${midY}" x2="${W-padR}" y2="${midY}" stroke="#4d4d4d" stroke-width="1"/>
    ${obs}${pred}${ticks.join('')}
    <text x="${W/2}" y="${H-2}" text-anchor="middle" font-size="9.5" fill="#4d4d4d">Fragment m/z</text>
  </svg>`;
}

function highlightEpitopeInOrf(orfSeq, pep) {
  const idx = orfSeq.indexOf(pep);
  if (idx < 0) return esc(orfSeq);
  return `${esc(orfSeq.slice(0, idx))}<strong style="background:#dcebfa;color:#08407a;padding:0 2px;border-radius:1px;">${esc(pep)}</strong>${esc(orfSeq.slice(idx + pep.length))}`;
}

function parseAaRange(posStr, orfSeq, pep) {
  const m = String(posStr || '').match(/(\d+)\s*[-–]\s*(\d+)/);
  if (m) return [parseInt(m[1], 10), parseInt(m[2], 10)];
  if (orfSeq && pep) {
    const idx = orfSeq.indexOf(pep);
    if (idx >= 0) return [idx + 1, idx + pep.length];
  }
  return null;
}

let ORF_MAP_VIEW = null;

function zoomOrfMap(factor) {
  if (!ORF_MAP_VIEW) return;
  const v = ORF_MAP_VIEW;
  const curSpan = v.end - v.start;
  const mid = (v.start + v.end) / 2;
  const newSpan = Math.max(Math.min(20, v.orfLen), Math.min(v.orfLen, curSpan * factor));
  let ns = Math.max(1, mid - newSpan / 2);
  let ne = Math.min(v.orfLen, ns + newSpan);
  ns = Math.max(1, ne - newSpan);
  v.start = ns; v.end = ne;
  renderOrfMapInto();
}

function resetOrfMap() {
  if (!ORF_MAP_VIEW) return;
  ORF_MAP_VIEW.start = 1;
  ORF_MAP_VIEW.end = ORF_MAP_VIEW.orfLen;
  renderOrfMapInto();
}

function renderOrfMapInto() {
  const v = ORF_MAP_VIEW;
  const host = document.getElementById('orf-map-svg-host');
  const lbl = document.getElementById('orf-map-range-lbl');
  if (!v || !host) return;
  const s = Math.max(1, v.start), e = Math.min(v.orfLen, v.end);
  const span = Math.max(1, e - s);
  if (lbl) lbl.textContent = `aa ${Math.round(s)}–${Math.round(e)} / ${v.orfLen}`;

  const xOf = aa => 22 + ((aa - s) / span) * 496;
  const visible = v.placed.filter(p => p.end >= s && p.s <= e)
    .slice()
    .sort((a, b) => (a.s - b.s) || ((b.ep.id === v.curId ? 1 : 0) - (a.ep.id === v.curId ? 1 : 0)));
  // Pack lanes by both bar width and label width so peptide names never overlap
  const lanes = [];
  const laid = visible.map(p => {
    const x1 = Math.max(22, xOf(p.s));
    const x2 = Math.min(518, xOf(p.end));
    const w = Math.max(6, x2 - x1);
    const active = p.ep.id === v.curId;
    const showLbl = w >= 48 || active || visible.length <= 16;
    const lblW = showLbl ? (p.ep.pep.length * 4.9 + 6) : 0;
    const cx = Math.max(22 + lblW / 2, Math.min(518 - lblW / 2, x1 + w / 2));
    const occ0 = showLbl ? Math.min(x1, cx - lblW / 2) - 2 : x1 - 1;
    const occ1 = showLbl ? Math.max(x2, cx + lblW / 2) + 2 : x2 + 1;
    let li = lanes.findIndex(iv => iv.every(([a, b]) => occ1 < a || occ0 > b));
    let drawLbl = showLbl;
    if (li === -1) {
      if (lanes.length < 7) {
        li = lanes.length;
        lanes.push([]);
      } else {
        // Fallback: pack by bar only and hide non-active colliding label
        drawLbl = active;
        li = lanes.findIndex(iv => iv.every(([a, b]) => x2 + 1 < a || x1 - 1 > b));
        if (li === -1) li = lanes.length - 1;
      }
    }
    lanes[li].push([drawLbl ? occ0 : x1, drawLbl ? occ1 : x2]);
    return { p, x1, w, active, cx, li, drawLbl };
  });
  const rowStep = 19;
  const nLanes = Math.max(1, lanes.length);
  const footY = 26 + nLanes * rowStep + 14;
  const svgH = footY + 6;
  const bars = laid.map(({ p, x1, w, active, cx, li, drawLbl }) => {
    const fill = p.ep.safety === 'Safe' ? '#3d4f63' : (p.ep.safety === 'Unmeasured' ? '#64748b' : (p.ep.safety === 'Caution' ? '#a15500' : '#b42318'));
    const y = 30 + li * rowStep;
    return `<g style="cursor:pointer" onclick="openEpitopeSheet(APP.epitopes[${p.ep._idx}])">
      <title>${esc(p.ep.pep)} · ${esc(p.ep.hla)} · aa ${p.s}-${p.end} · ${esc(screenLabel(p.ep.safety))}</title>
      <rect x="${x1.toFixed(1)}" y="${y}" width="${w.toFixed(1)}" height="7" rx="1" fill="${fill}" opacity="${active ? '1' : '0.72'}" stroke="${active ? '#1b2430' : 'none'}" stroke-width="${active ? '1.5' : '0'}"/>
      ${drawLbl ? `<text x="${cx.toFixed(1)}" y="${y - 2}" text-anchor="middle" font-size="7.6" font-weight="${active ? '700' : '400'}" font-family="Menlo,Consolas,monospace" fill="#1b2430">${esc(p.ep.pep)}</text>` : ''}
    </g>`;
  }).join('');

  host.innerHTML = `<svg viewBox="0 0 540 ${svgH}" width="100%" style="display:block;cursor:grab;user-select:none;">
    <rect x="22" y="14" width="496" height="4" rx="1" fill="#dce2e8"/>
    ${bars}
    <text x="22" y="${footY}" font-size="8.2" font-family="Menlo,Consolas,monospace" fill="#667085">${Math.round(s)} aa</text>
    <text x="270" y="${footY}" text-anchor="middle" font-size="8.0" fill="#667085">Slate = No screen flags · Amber = Check · Red = Flagged · Scroll to zoom</text>
    <text x="518" y="${footY}" text-anchor="end" font-size="8.2" font-family="Menlo,Consolas,monospace" fill="#667085">${Math.round(e)} aa</text>
  </svg>`;
}

function initOrfMapControls() {
  const card = document.getElementById('orf-map-card');
  if (!card || card._bound) return;
  card._bound = true;
  card.addEventListener('wheel', ev => {
    ev.preventDefault();
    zoomOrfMap(ev.deltaY < 0 ? 0.72 : 1.38);
  }, { passive: false });
  let dragX = null, dragStart = 1, dragSpan = 1;
  card.addEventListener('mousedown', ev => {
    if (ev.target.closest('button, g') || !ORF_MAP_VIEW) return;
    dragX = ev.clientX;
    dragStart = ORF_MAP_VIEW.start;
    dragSpan = ORF_MAP_VIEW.end - ORF_MAP_VIEW.start;
  });
  window.addEventListener('mousemove', ev => {
    if (dragX === null || !ORF_MAP_VIEW) return;
    const rect = card.getBoundingClientRect();
    const dx = (ev.clientX - dragX) / Math.max(200, rect.width);
    let ns = Math.max(1, Math.min(ORF_MAP_VIEW.orfLen - dragSpan, dragStart - dx * dragSpan));
    ORF_MAP_VIEW.start = ns;
    ORF_MAP_VIEW.end = Math.min(ORF_MAP_VIEW.orfLen, ns + dragSpan);
    renderOrfMapInto();
  });
  window.addEventListener('mouseup', () => { dragX = null; });
}

function isMatchingOrfSeq(e) {
  return Boolean(e && e.orf_seq && (!e.pep || e.orf_seq.includes(e.pep)));
}
function parseOrfAaFromLabel(orfStr) {
  const m = String(orfStr || '').match(/\b(\d+)\s*aa\b/i);
  return m ? parseInt(m[1], 10) : 0;
}
function renderOrfEpitopeMapSvg(e) {
  // Group only records from the SAME source ORF (not unrelated alternative ORFs on the same gene)
  const orfKey = e.source_orf_id || `${e.gene}::${e.orf || ''}`;
  const siblings = APP.epitopes.filter(x => (x.source_orf_id || `${x.gene}::${x.orf || ''}`) === orfKey);
  const seqOk = isMatchingOrfSeq(e);
  const placed = siblings.map(x => {
    const xSeq = isMatchingOrfSeq(x) ? x.orf_seq : (seqOk ? e.orf_seq : '');
    const rng = parseAaRange(x.source_aa_pos, xSeq, x.pep);
    return rng ? { ep: x, s: rng[0], end: rng[1] } : null;
  }).filter(Boolean);
  const labelAa = parseOrfAaFromLabel(e.orf);
  const maxPlaced = placed.length ? Math.max(...placed.map(p => p.end)) : 0;
  const orfLen = seqOk ? Math.max(e.orf_seq.length, (labelAa > e.orf_seq.length + 25 ? labelAa : 0), maxPlaced) : Math.max(labelAa, maxPlaced);
  if (!placed.length || !orfLen) { ORF_MAP_VIEW = null; return ''; }

  ORF_MAP_VIEW = { gene: e.gene, curId: e.id, curPep: e.pep, orfLen, placed, start: 1, end: orfLen };
  const otherOrfCnt = APP.epitopes.filter(x => x.gene === e.gene && (x.source_orf_id || `${x.gene}::${x.orf || ''}`) !== orfKey).length;
  return `<div id="orf-map-card" class="svg-card" title="Scroll wheel to zoom · drag to pan">
    <div style="display:flex;justify-content:space-between;align-items:center;gap:8px;margin-bottom:4px;flex-wrap:wrap;">
      <span class="note-line"><strong>${esc(e.gene)}</strong>${e.orf ? ` · ${esc(cleanOrfDisplay(e.orf))}` : ''} · ${placed.length} mapped record${placed.length === 1 ? '' : 's'}${otherOrfCnt ? ` (${otherOrfCnt} on other ORF${otherOrfCnt === 1 ? '' : 's'})` : ''}</span>
      <div class="link-bar">
        <span id="orf-map-range-lbl" class="note-line mono">aa 1–${orfLen}</span>
        <span class="sep-dot">&middot;</span>
        <button class="act-link" onclick="zoomOrfMap(0.5)">Zoom in</button><span class="sep-dot">&middot;</span>
        <button class="act-link" onclick="zoomOrfMap(2)">Zoom out</button><span class="sep-dot">&middot;</span>
        <button class="act-link" onclick="resetOrfMap()">Reset</button>
      </div>
    </div>
    <div id="orf-map-svg-host"></div>
  </div>`;
}

function renderPeptideRulerHtml(queryPep, hitPep, hitGene, hitAcc) {
  if (!queryPep || !hitPep || queryPep.length !== hitPep.length) return '';
  const L = queryPep.length;
  const qa = queryPep.replace(/I/g, 'L');
  const ha = hitPep.replace(/I/g, 'L');
  const cols = [...queryPep].map((ch, i) => {
    const p = i + 1;
    const isAnchor = p === 2 || p === L;
    const isDiff = qa[i] !== ha[i];
    const cls = !isDiff ? 'same' : (isAnchor ? 'diff-anc' : 'diff-tcr');
    const posLbl = p === L ? `P${p}*` : (p === 2 ? 'P2*' : `P${p}`);
    return `<div class="r-col">
      <span class="r-pos ${isAnchor ? 'anc' : ''}">${posLbl}</span>
      <span class="r-aa">${esc(ch)}</span>
      <span class="r-aa hit ${cls}">${esc(hitPep[i])}</span>
    </div>`;
  }).join('');
  return `<div class="svg-card" style="margin-top:8px;">
    <div class="note-line" style="margin-bottom:6px;">Anchor (*) vs. TCR-contact alignment against closest human peptide (<a href="https://www.uniprot.org/uniprotkb/${esc(hitAcc)}" target="_blank" rel="noopener">${esc(hitGene)}</a>) · Green = TCR-facing diff · Amber = Anchor diff · Red = Identical (I=L)</div>
    <div class="ruler-wrap"><div class="ruler-grid">${cols}</div></div>
  </div>`;
}

function setExprOpt(key, val) {
  EXPR_UI[key] = val;
  if (currentSheetEp) renderExpressionChartsInto(currentSheetEp);
}

const SCRNA_10X_LABELS = {
  '10x_gbm_3p_v3_fastqs': "GBM 3' v3",
  '10x_gbm_5p_v1_fastqs': "GBM 5' v1",
  '10x_melanoma_5p_v1p1_fastqs': "Melanoma 5' v1.1",
  '10x_melanoma_dtc_3p_gemx_fastqs': "Melanoma 3' GEM-X",
  '10x_melanoma_dtc_5p_gemx_fastqs': "Melanoma 5' GEM-X",
  '10x_nsclc_5p_multi_fastqs': "NSCLC 5' multi",
};

function findScrnaHervLoci(e) {
  const loci = APP.scrnaHerv && APP.scrnaHerv.loci;
  if (!loci || !e) return [];
  const hits = [];
  const uid = e.pandark_uid || null;
  const gene = e.gene || '';
  Object.keys(loci).sort().forEach(lid => {
    const loc = loci[lid];
    const genes = Array.isArray(loc.darkepi_genes) ? loc.darkepi_genes : [];
    if ((uid && loc.pandark_uid === uid) || (gene && genes.includes(gene))) {
      hits.push(loc);
    }
  });
  return hits;
}

function scrnaCohortOf(q) {
  if (q.assay === '10x_3p' || q.assay === '10x_5p') return '10x';
  if (q.assay === 'smartseq2') return 'ss2';
  if (String(q.dataset_id || '').startsWith('bulk_gbm_')) return 'gbm';
  if (/^(HG|NA)\d+$/.test(String(q.dataset_id || ''))) return 'mage';
  return 'ccle';
}

function scrnaStatusPill(st) {
  const map = {
    anchored_detected: ['anchored', 'background:#e7f4ec;color:#1b5e34;border:1px solid #b9dfc6;'],
    unanchored_bleed: ['bleed (unanchored)', 'background:#fdf0ed;color:#8c2d19;border:1px solid #f2c6bc;'],
    low_count: ['low count', 'background:#f5f3ee;color:#5a5448;border:1px solid #ddd7cb;'],
    undetected: ['undetected', 'background:#f5f5f5;color:#777;border:1px solid #e2e2e2;'],
  };
  const [lbl, sty] = map[st] || [String(st || 'n/a'), 'background:#f5f5f5;color:#666;border:1px solid #ddd;'];
  return `<span style="display:inline-block;padding:1px 6px;border-radius:10px;font-size:11px;white-space:nowrap;${sty}">${esc(lbl)}</span>`;
}

function formatScrnaCellType(ct) {
  return String(ct || '').replace(/_/g, ' ').replace(/\b\w/g, (m, i) => (i === 0 ? m.toUpperCase() : m.toLowerCase())).replace(/\b(nk|dc|t|b)\b/gi, s => s.toUpperCase());
}
function formatScrnaIdent(ident) {
  const map = {
    SNP_ANCHORED: 'SNP-anchored',
    WEAKLY_ANCHORED: 'Weakly anchored',
    UNIQUELY_ANCHORED: 'Uniquely anchored',
    UNIDENTIFIABLE: 'Unidentifiable',
    JUNCTION_ANCHORED: 'Junction-anchored',
    AMBIGUOUS: 'Ambiguous',
  };
  return map[ident] || String(ident || '').replace(/_/g, ' ').toLowerCase().replace(/^./, c => c.toUpperCase());
}
function formatScrnaSampleId(dsId) {
  const s = String(dsId || '');
  const m = s.match(/^bulk_gbm_(srr\d+)$/i);
  if (m) return m[1].toUpperCase();
  return s;
}
function cleanOrfDisplay(s) {
  return String(s || '').replace(/\bAim\s*\([ab]\d?\)\s*/gi, '').replace(/\s{2,}/g, ' ').trim();
}
function formatPopDenomDisplay(pd) {
  let s = String(pd || '').trim();
  if (!s) return '';
  if (/unverified historical 100% withheld/i.test(s)) {
    return 'Not estimated (allele frequency not yet measured in primary HPRC tables).';
  }
  s = s.replace(/;\s*source\s+[\w.-]+\.(?:tsv|csv|txt)(?:\.gz)?/gi, '');
  s = s.replace(/;\s*Aim\s*\([ab]\d?\)\s*/gi, '; ');
  s = s.replace(/\bHPRC Non-Ref ORF\s+A1\|([^|;)]+)\|(\d+aa)\b/gi, 'HPRC non-ref ORF $1 ($2)');
  s = s.replace(/\bnon-ref HPRC ORF\s+A1\|([^|;)]+)\|(\d+aa)\b/gi, 'HPRC non-ref ORF $1 ($2)');
  s = s.replace(/\bA1\|([^|;)]+)\|(\d+aa)\b/gi, '$1 ($2)');
  s = s.replace(/\b(\d+)\/(\d+)(\s+(?:intact|exact)\b)/gi, (full, a, b, tail) => {
    const den = Number(b);
    return den > 0 ? `${a}/${b} (${((Number(a) / den) * 100).toFixed(1)}%) ${tail.trim()}` : full;
  });
  return s.replace(/\s+\)/g, ')').replace(/\s{2,}/g, ' ').trim();
}

function renderScrnaHervSectionHtml(e) {
  const hits = findScrnaHervLoci(e);
  if (!hits.length) return '';
  const fmtNum = (v, d) => (v == null || Number.isNaN(Number(v))) ? '—' : Number(v).toLocaleString(undefined, { maximumFractionDigits: d });
  const fmtP = v => (v == null || Number.isNaN(Number(v))) ? '—' : (Number(v) < 0.001 ? Number(v).toExponential(2) : Number(v).toFixed(3));
  const cohortMeta = [
    ['10x', '10x scRNA-seq', 6],
    ['ss2', 'Smart-seq2', 27],
    ['gbm', 'Bulk GBM', 6],
    ['ccle', 'CCLE bulk RNA', 28],
    ['mage', 'MAGE × HPRC LCL', 59],
  ];

  const blocks = hits.map(loc => {
    const qcs = Array.isArray(loc.qc_profiles) ? loc.qc_profiles : [];
    const coord = loc.chrom && loc.chrom !== '.' ? `${loc.chrom}:${fmtNum(loc.start, 0)}–${fmtNum(loc.end, 0)} (${loc.strand || '.'})` : 'coordinates via break site';
    const decoyTag = loc.is_decoy ? ' <span class="biotype-pill" style="font-size:10px;">non-ref decoy</span>' : '';
    const caveatHtml = loc.caveat ? `<div class="notice-banner is-warn" style="margin:6px 0;">${esc(loc.caveat)}</div>` : '';

    const byC = { '10x': [], ss2: [], gbm: [], ccle: [], mage: [] };
    qcs.forEach(q => { byC[scrnaCohortOf(q)].push(q); });

    const cRows = cohortMeta.map(([key, label, denom]) => {
      const arr = byC[key];
      const anch = arr.filter(q => q.detection_status === 'anchored_detected');
      const bleed = arr.filter(q => q.detection_status === 'unanchored_bleed').length;
      if (!arr.length) {
        return `<tr><td>${esc(label)}</td><td class="mono">0 / ${denom} (0%)</td><td class="mono">0</td><td class="mono">0</td><td class="mono">0</td><td class="note-line">No non-zero rows</td></tr>`;
      }
      const best = [...(anch.length ? anch : arr)].sort((a, b) => ((b.em_counts || 0) - (a.em_counts || 0)))[0];
      const bestU = best.report_unique != null ? best.report_unique : (key === '10x' ? best.unique_umis : best.unique_reads);
      let topNote = '';
      if (key === '10x') {
        const dsLbl = SCRNA_10X_LABELS[best.dataset_id] || best.dataset_id;
        const cts = Object.entries(best.celltype_summary || {})
          .map(([ct, obj]) => [ct, obj && typeof obj === 'object' ? Number(obj.em_counts || 0) : 0])
          .filter(x => x[1] >= 0.5)
          .sort((a, b) => b[1] - a[1]);
        topNote = cts.length ? `${dsLbl}: ${formatScrnaCellType(cts[0][0])} (${fmtNum(cts[0][1], 1)})` : dsLbl;
      } else {
        topNote = `${formatScrnaSampleId(best.dataset_id)}${best.identifiability ? ' · ' + formatScrnaIdent(best.identifiability) : ''}`;
      }
      const aPct = denom > 0 ? ((anch.length / denom) * 100).toFixed(0) : '0';
      return `<tr>
        <td>${esc(label)}</td>
        <td class="mono"><strong>${anch.length}</strong> / ${denom} (${aPct}%)</td>
        <td class="mono">${bleed}</td>
        <td class="mono">${fmtNum(best.em_counts, 1)}</td>
        <td class="mono">${fmtNum(bestU, 0)}</td>
        <td class="note-line">${esc(topNote)}</td>
      </tr>`;
    }).join('');

    const tenxRows = byC['10x']
      .filter(q => (q.em_counts || 0) >= 0.5 || q.detection_status === 'anchored_detected')
      .sort((a, b) => (b.em_counts || 0) - (a.em_counts || 0))
      .map(q => {
        const cts = Object.entries(q.celltype_summary || {})
          .map(([ct, obj]) => [ct, obj && typeof obj === 'object' ? Number(obj.em_counts || 0) : 0])
          .filter(x => x[1] >= 0.5)
          .sort((a, b) => b[1] - a[1])
          .slice(0, 3)
          .map(([ct, v]) => `${esc(formatScrnaCellType(ct))} ${fmtNum(v, 1)}`)
          .join(', ');
        const uVal = q.report_unique != null ? q.report_unique : q.unique_umis;
        return `<tr>
          <td>${esc(SCRNA_10X_LABELS[q.dataset_id] || q.dataset_id)}</td>
          <td>${scrnaStatusPill(q.detection_status)}</td>
          <td class="mono">${fmtNum(q.em_counts, 1)}</td>
          <td class="mono">${fmtNum(uVal, 0)}</td>
          <td class="mono">${q.pct_internal != null ? fmtNum(q.pct_internal, 0) + '%' : '—'}</td>
          <td class="note-line">${cts || '—'}</td>
        </tr>`;
      }).join('');

    const tenxHitN = byC['10x'].filter(q => (q.em_counts || 0) >= 0.5).length;
    const tenxHtml = tenxRows ? `<details open style="margin-top:8px;">
      <summary class="note-line" style="cursor:pointer;font-weight:600;">10x cell-type EM breakdown (filtered cells, ${tenxHitN} / 6 (${((tenxHitN / 6) * 100).toFixed(1)}%) datasets with EM &ge; 0.5)</summary>
      <div class="table-wrap" style="margin-top:4px;overflow-x:auto;"><table style="font-size:11px;">
        <thead><tr><th>Dataset</th><th>Gate</th><th>EM</th><th>Unique UMIs</th><th>Internal</th><th>Top cell types (EM)</th></tr></thead>
        <tbody>${tenxRows}</tbody>
      </table></div>
    </details>` : '';

    const cleanGeveDisp = s => String(s || '').replace(
      /GEVE_([A-Za-z0-9.-]+)_chr([0-9XYM]+)_(\d+)(?:::(\w+))?/g,
      (_, fam, ch, pos, ft) => `${fam} chr${ch}:${Number(pos).toLocaleString()}${ft ? ' ' + ft : ''}`
    );
    const orfs = Array.isArray(loc.orf_support) ? loc.orf_support : [];
    let orfHtml = '';
    if (orfs.length) {
      const grp = {};
      orfs.forEach(o => {
        const k = cleanGeveDisp(o.orf || 'ORF');
        if (!grp[k]) grp[k] = { i: 0, b: 0, both: 0, u: 0 };
        if (o.orf_allele_support === 'intact_allele_observed') grp[k].i += 1;
        else if (o.orf_allele_support === 'broken_allele_only_observed') grp[k].b += 1;
        else if (o.orf_allele_support === 'both_alleles_observed') grp[k].both += 1;
        else grp[k].u += 1;
      });
      const activeKeys = Object.keys(grp).sort().filter(k => (grp[k].i + grp[k].b + grp[k].both) > 0);
      if (activeKeys.length) {
        const items = activeKeys.map(k => {
          const g = grp[k];
          return `<li><span class="mono">${esc(k)}</span>: <strong>${g.i}</strong> intact-only, <strong>${g.both}</strong> both, <strong>${g.b}</strong> broken-only, ${g.u} uncovered/ambiguous</li>`;
        }).join('');
        orfHtml = `<div style="margin-top:8px;"><div class="note-line" style="font-weight:600;">RNA-only break-site allele support (depth &ge; 3 unique fragments/UMIs; paired-end QNAME-deduplicated; not donor DNA genotype)</div><ul style="margin:3px 0 0 18px;font-size:12px;">${items}</ul></div>`;
      } else {
        orfHtml = `<p class="note-line" style="margin-top:6px;">RNA-only break-site allele support: no tracked break site reached depth &ge; 3 unique fragments/UMIs across 126 samples.</p>`;
      }
    }

    const assocs = (Array.isArray(loc.genotype_associations) ? loc.genotype_associations : [])
      .filter(a => a.status === 'ok')
      .sort((a, b) => (a.p_value ?? 1) - (b.p_value ?? 1));
    let assocHtml = '';
    if (assocs.length) {
      const aRows = assocs.map(a => `<tr>
        <td class="mono">${esc(a.orf)}</td>
        <td class="mono" style="font-size:11px;">${esc(a.test_name)}</td>
        <td class="mono">${a.n_g0}/${a.n_g1}/${a.n_g2}</td>
        <td class="mono">${fmtNum(a.median_g0, 1)} / ${fmtNum(a.median_g1, 1)} / ${fmtNum(a.median_g2, 1)}</td>
        <td class="mono">${fmtP(a.p_value)}</td>
        <td class="mono">${fmtP(a.q_value)}</td>
      </tr>`).join('');
      assocHtml = `<details style="margin-top:8px;">
        <summary class="note-line" style="cursor:pointer;font-weight:600;">MAGE × HPRC genotype–expression tests (n = 59 LCLs; ${assocs.length} tested)</summary>
        <div class="table-wrap" style="margin-top:4px;overflow-x:auto;"><table style="font-size:10.5px;">
          <thead><tr><th style="padding:3px 4px;">ORF</th><th style="padding:3px 4px;">Test</th><th style="padding:3px 4px;">n (0/1/2)</th><th style="padding:3px 4px;">Med EM</th><th style="padding:3px 4px;">p</th><th style="padding:3px 4px;">BH q</th></tr></thead>
          <tbody>${aRows}</tbody>
        </table></div>
      </details>`;
    }

    return `<div style="margin-top:8px;">
      <div style="font-size:12.5px;margin-bottom:4px;"><strong class="mono">${esc(cleanGeveDisp(loc.locus_id || '').replace(/_/g, ' '))}</strong>${decoyTag} <span class="note-line">· ${esc(String(coord || '').replace(/_/g, ' '))}</span></div>
      ${caveatHtml}
      ${qcs.length ? `<div class="table-wrap" style="overflow-x:auto;"><table style="font-size:11px;">
        <thead><tr><th>Cohort</th><th>Anchored</th><th>Bleed</th><th>Max EM</th><th>Max unique</th><th>Top sample / cell type</th></tr></thead>
        <tbody>${cRows}</tbody>
      </table></div>` : `<p class="note-line">No locus-level retro GTF quantification rows (break-site pileup only).</p>`}
      ${tenxHtml}
      ${orfHtml}
      ${assocHtml}
    </div>`;
  }).join('');

  return `<div class="sheet-sec" id="de-scrna-herv-sec">
    <h4>Locus-level scRNA-seq &amp; bulk RNA-seq support (RNA-only)</h4>
    <p class="note-line" style="margin-top:0;">STAR 2.7.11b + <code>telescope_fast</code> / <code>telescope_fast_sc</code> across 126 open datasets (6 10x, 27 Smart-seq2, 6 bulk GBM, 28 CCLE, 59 MAGE × HPRC). Gated at &ge; 5 post-filter unique fragments/UMIs plus Telescope identifiability (0 / 131 (0%) non-carrier decoy false positives in MAGE). Transcription support only; does not change translation evidence tiers.</p>
    ${blocks}
  </div>`;
}

function renderExpressionSectionHtml(e) {
  return `<div class="sheet-sec">
    <h4>Expression across TCGA cancers &amp; GTEx normal tissues</h4>
    <div id="de-expr-charts-host"></div>
  </div>`;
}

function formatExprOverlapNote(raw) {
  let s = String(raw || '').trim();
  if (!s) return '';
  s = s.replace(/\bANTI:/g, 'antisense ').replace(/\bSENSE:/g, 'sense ');
  s = s.replace(/\b([a-z][a-z0-9]*(?:_[a-z0-9]+)+)\b/g, m => m.replace(/_/g, ' '));
  s = s.replace(/(\d[\d,]*)\/(\d[\d,]*)\s*bp\b/g, (full, a, b) => {
    const an = Number(a.replace(/,/g, '')), bn = Number(b.replace(/,/g, ''));
    return bn > 0 ? `${a}/${b} bp, ${((an / bn) * 100).toFixed(1)}%` : full;
  });
  return s;
}

function renderExpressionChartsInto(e) {
  const host = document.getElementById('de-expr-charts-host');
  if (!host || !e) return;
  const prof = (APP.expr && e.expr_key) ? APP.expr.profiles?.[e.expr_key] : null;
  const parts = [];
  if (e.expr_relation?.note) {
    const isWarn = e.expr_relation.kind === 'shared_host_gene';
    parts.push(`<div class="notice-banner${isWarn ? ' is-warn' : ''}">${esc(e.expr_relation.note)}</div>`);
  }

  if (prof && prof.tcga && Object.keys(prof.tcga).length > 0) {
    const cohorts = (APP.expr.tcga_cohorts || Object.keys(prof.tcga)).filter(c => prof.tcga[c]);
    const isPct = EXPR_UI.tcgaMetric === 'pct';
    const items = cohorts.map(c => {
      const [pct1, tMed, tP90, nP90, nTum, nNorm] = prof.tcga[c];
      return { code: c, name: TCGA_FULL_NAMES[c] || c, pct1, tMed, tP90, nP90, nTum, nNorm, val: isPct ? pct1 : tP90 };
    });
    if (EXPR_UI.tcgaSort === 'val') items.sort((a, b) => (b.val - a.val) || (b.pct1 - a.pct1) || a.code.localeCompare(b.code));
    else items.sort((a, b) => a.code.localeCompare(b.code));

    const maxV = isPct ? Math.max(25, Math.ceil(Math.max(...items.map(x => x.val), 1) / 10) * 10) : Math.max(2, Math.max(...items.map(x => Math.max(x.tP90, x.nP90 > 0 ? x.nP90 : 0)), 1) * 1.12);
    const padL = 34, padR = 8, plotW = 540 - padL - padR, topY = 12, plotH = 92, baseY = topY + plotH;
    const step = plotW / Math.max(1, items.length);
    const barW = Math.max(5, step - 3.2);
    const yOf = v => baseY - (Math.max(0, Math.min(maxV, v)) / maxV) * plotH;

    const yTicks = [0, 0.5, 1].map(f => {
      const v = f * maxV;
      const y = yOf(v);
      const lbl = isPct ? `${Math.round(v)}%` : (v >= 10 ? v.toFixed(0) : v.toFixed(1));
      return `<line x1="${padL}" y1="${y.toFixed(1)}" x2="${540 - padR}" y2="${y.toFixed(1)}" stroke="#e5e9ef" stroke-width="0.8" ${f > 0 ? 'stroke-dasharray="2,2"' : ''}/>
        <text x="${padL - 4}" y="${(y + 3).toFixed(1)}" text-anchor="end" font-size="7.2" font-family="Menlo,Consolas,monospace" fill="#6b7280">${lbl}</text>`;
    }).join('');

    const bars = items.map((it, idx) => {
      const x = padL + idx * step + (step - barW) / 2;
      const y = yOf(it.val);
      const h = Math.max(it.val > 0 ? 1.5 : 0.8, baseY - y);
      const col = it.pct1 >= 25 ? '#0b57a4' : (it.pct1 >= 10 ? '#2b70b8' : (it.pct1 >= 3 ? '#7aa4cf' : '#cbd5e1'));
      const normDot = (!isPct && it.nP90 >= 0)
        ? `<circle cx="${(x + barW / 2).toFixed(1)}" cy="${yOf(it.nP90).toFixed(1)}" r="2.2" fill="#dc2626" stroke="#ffffff" stroke-width="0.7"/>`
        : '';
      const tip = [
        `${it.name} (${it.code})`,
        `Tumors >1 TPM: ${it.pct1.toFixed(1)}% (n = ${it.nTum})`,
        `Tumor median / p90: ${it.tMed.toFixed(2)} / ${it.tP90.toFixed(2)} TPM`,
        it.nP90 >= 0 ? `Matched normal p90: ${it.nP90.toFixed(2)} TPM (n = ${it.nNorm})` : 'Matched normal: not profiled in cohort',
      ].join('||');
      return `<g data-tip="${esc(tip)}">
        <rect x="${x.toFixed(1)}" y="${topY}" width="${barW.toFixed(1)}" height="${plotH}" fill="transparent"/>
        <rect x="${x.toFixed(1)}" y="${y.toFixed(1)}" width="${barW.toFixed(1)}" height="${h.toFixed(1)}" rx="0.6" fill="${col}"/>
        ${normDot}
        <text x="${(x + barW / 2).toFixed(1)}" y="${baseY + 8}" text-anchor="end" transform="rotate(-55 ${(x + barW / 2).toFixed(1)} ${baseY + 8})" font-size="6.8" font-family="Menlo,Consolas,monospace" fill="${it.pct1 >= 10 ? '#111827' : '#6b7280'}" font-weight="${it.pct1 >= 10 ? '700' : '400'}">${it.code}</text>
      </g>`;
    }).join('');

    const top3 = [...items].sort((a, b) => b.pct1 - a.pct1).filter(x => x.pct1 > 0).slice(0, 4);
    const nGe10 = items.filter(x => x.pct1 >= 10).length;
    const tcgaTitle = prof.tcga_src || `TCGA Pan-Cancer (${items.length} cohorts · recount3 coverage TPM, unstranded)`;
    parts.push(`<div class="expr-chart-box">
      <div class="expr-chart-head">
        <strong>${esc(tcgaTitle)}</strong>
        <div class="expr-chart-controls">
          <button type="button" class="expr-btn ${isPct ? 'is-active' : ''}" onclick="setExprOpt('tcgaMetric','pct')">% Tumors &gt;1 TPM</button>
          <button type="button" class="expr-btn ${!isPct ? 'is-active' : ''}" onclick="setExprOpt('tcgaMetric','tpm')">p90 TPM (+normal)</button>
          <button type="button" class="expr-btn ${EXPR_UI.tcgaSort === 'val' ? 'is-active' : ''}" onclick="setExprOpt('tcgaSort','val')">By level</button>
          <button type="button" class="expr-btn ${EXPR_UI.tcgaSort === 'az' ? 'is-active' : ''}" onclick="setExprOpt('tcgaSort','az')">A–Z</button>
        </div>
      </div>
      <svg viewBox="0 0 540 136" width="100%" style="display:block;">
        ${yTicks}
        ${bars}
      </svg>
      <div class="note-line" style="margin-top:4px;font-size:11.3px;">
        <strong>${nGe10}/${items.length}</strong> (${items.length ? ((nGe10 / items.length) * 100).toFixed(1) : '0.0'}%) cohorts &ge;10% positive${top3.length ? ' · Top: ' + top3.map(x => `${x.code} ${x.pct1.toFixed(0)}% (p90 ${x.tP90} TPM)`).join(', ') : ''}${!isPct ? ' · <span style="color:#dc2626;font-weight:600;">Red dot = matched normal p90</span>' : ''} · Hover any bar for full stats
      </div>
      ${prof.tcga_note && !(prof.gtex_note && prof.gtex_note.includes(prof.tcga_note)) ? `<div class="note-line" style="margin-top:5px;font-size:11.3px;color:#475569;">${esc(formatExprOverlapNote(prof.tcga_note))}</div>` : ''}
    </div>`);
  } else {
    const parsed = parseCancerPcts(e.cancer_summary);
    if (parsed.length) {
      const barsHtml = parsed.map(p => `<div class="bar-row" style="grid-template-columns:124px 1fr 48px;">
        <span style="font-family:var(--sans);font-size:12px;">${esc(p.name)}</span>
        <div class="bar-track"><div class="bar-fill" style="width:${Math.min(100, p.pct).toFixed(1)}%"></div></div>
        <span style="text-align:right;">${p.pct}%</span>
      </div>`).join('');
      parts.push(`<div class="expr-chart-box"><div class="expr-chart-head"><strong>Reported TCGA tumor prevalence</strong><span class="note-line">Curated cohort summary</span></div>${barsHtml}</div>`);
    } else {
      const tumCtx = (e.tissues && e.tissues.length) ? `<div class="note-line" style="margin-top:6px;font-size:11.5px;color:#334155;"><strong>Reported tumor / model context:</strong> ${esc(e.tissues.join(', '))}${e.cells && e.cells.length ? ` · Cell lines: ${esc(e.cells.join(', '))}` : ''}</div>` : '';
      const tcgaNote = (prof && prof.tcga_note) ? esc(prof.tcga_note) : 'No independent TCGA tumor TPM profile is attached for this identifier.';
      parts.push(`<div class="expr-chart-box">
        <div class="expr-chart-head"><strong>TCGA Pan-Cancer (recount3 / GDC)</strong><span class="note-line">Not available</span></div>
        <div class="note-line" style="font-size:11.6px;line-height:1.48;color:#334155;">${tcgaNote}</div>
        ${tumCtx}
      </div>`);
    }
  }

  if (prof && Array.isArray(prof.gtex) && prof.gtex.length && Array.isArray(APP.expr.gtex_tissues)) {
    const tisNames = APP.expr.gtex_tissues;
    const isLog = EXPR_UI.gtexScale === 'log';
    const gtexTitle = prof.gtex_src || 'GTEx v8 Normal Tissues (54 tissues · TPM)';
    const items = tisNames.map((nm, i) => {
      const rawV = prof.gtex[i];
      const missing = rawV === null || rawV === undefined;
      const tpm = missing ? 0 : Number(rawV);
      const cls = classifyGtexTissue(nm);
      return { name: nm, tpm, missing, plotV: isLog ? Math.log2(tpm + 1) : tpm, ...cls };
    });
    if (EXPR_UI.gtexSort === 'val') items.sort((a, b) => (b.tpm - a.tpm) || a.name.localeCompare(b.name));
    else items.sort((a, b) => (a.ord - b.ord) || a.name.localeCompare(b.name));

    const maxRaw = Math.max(...items.map(x => x.tpm), 0.5);
    const maxV = isLog ? Math.max(1.2, Math.log2(maxRaw + 1) * 1.12) : Math.max(0.5, maxRaw * 1.15);
    const padL = 38, padR = 8, plotW = 540 - padL - padR, topY = 12, plotH = 88, baseY = topY + plotH;
    const step = plotW / Math.max(1, items.length);
    const barW = Math.max(4, step - 1.6);
    const yOf = v => baseY - (Math.max(0, Math.min(maxV, v)) / maxV) * plotH;

    const yTicks = [0, 0.5, 1].map(f => {
      const v = f * maxV;
      const y = yOf(v);
      const rawEquiv = isLog ? (Math.pow(2, v) - 1) : v;
      const lbl = rawEquiv >= 10 ? rawEquiv.toFixed(0) : (rawEquiv >= 1 ? rawEquiv.toFixed(1) : rawEquiv.toFixed(2));
      return `<line x1="${padL}" y1="${y.toFixed(1)}" x2="${540 - padR}" y2="${y.toFixed(1)}" stroke="#e5e9ef" stroke-width="0.8" ${f > 0 ? 'stroke-dasharray="2,2"' : ''}/>
        <text x="${padL - 4}" y="${(y + 3).toFixed(1)}" text-anchor="end" font-size="7" font-family="Menlo,Consolas,monospace" fill="#6b7280">${lbl}</text>`;
    }).join('');

    const thrVal = isLog ? Math.log2(0.25 + 1) : 0.25;
    const thrLine = thrVal <= maxV
      ? `<line x1="${padL}" y1="${yOf(thrVal).toFixed(1)}" x2="${540 - padR}" y2="${yOf(thrVal).toFixed(1)}" stroke="#dc2626" stroke-width="0.9" stroke-dasharray="3,2" opacity="0.75"/>`
      : '';

    const bars = items.map((it, idx) => {
      const x = padL + idx * step + (step - barW) / 2;
      const y = yOf(it.plotV);
      const h = Math.max(it.tpm > 0 ? 1.5 : 0.8, baseY - y);
      const tip = [
        it.name,
        `Organ system: ${it.grp}`,
        `GTEx median: ${it.tpm.toFixed(4)} TPM`,
        it.tpm > 0.25 ? (it.name === 'Testis' ? 'Note: Immune-privileged testis expression' : 'Above 0.25 TPM somatic quiet threshold') : 'Below 0.25 TPM quiet threshold',
      ].join('||');
      return `<g data-tip="${esc(tip)}">
        <rect x="${x.toFixed(1)}" y="${topY}" width="${barW.toFixed(1)}" height="${plotH + 4}" fill="transparent"/>
        <rect x="${x.toFixed(1)}" y="${y.toFixed(1)}" width="${barW.toFixed(1)}" height="${h.toFixed(1)}" rx="0.4" fill="${it.col}" opacity="${it.tpm > 0 ? '0.92' : '0.32'}"/>
      </g>`;
    }).join('');

    const labeledX = [];
    const peakLbls = [...items].map((it, idx) => ({ it, idx })).filter(o => o.it.tpm >= 0.05).sort((a, b) => b.it.tpm - a.it.tpm).slice(0, 4).map(({ it, idx }) => {
      const cx = padL + idx * step + step / 2;
      const shortNm = it.name.replace(/^Brain - /, 'Br:').replace(/^Cells - /, '').replace(/^Adipose - /, 'Adip:').replace(/^Artery - /, 'Art:').replace(/^Esophagus - /, 'Esoph:').replace(/^Minor Salivary Gland/, 'Salivary').replace(/^Breast - Mammary Tissue/, 'Breast').replace(/^Adrenal Gland/, 'Adrenal').replace(/^Whole Blood/, 'Blood').slice(0, 11);
      const lx = Math.max(padL + 18, Math.min(540 - padR - 22, cx));
      if (labeledX.some(px => Math.abs(px - lx) < 46)) return '';
      labeledX.push(lx);
      return `<text x="${lx.toFixed(1)}" y="${baseY + 10}" text-anchor="middle" font-size="6.8" font-family="Menlo,Consolas,monospace" font-weight="600" fill="#374151">${esc(shortNm)}</text>`;
    }).join('');

    const somItems = items.filter(x => !/Testis|Ovary|Cells - EBV|Cells - Cultured/i.test(x.name));
    const maxSom = somItems.reduce((m, x) => x.tpm > m.tpm ? x : m, { name: 'None', tpm: 0 });
    const testis = items.find(x => x.name === 'Testis');
    const legHtml = [
      ['Brain', '#eab308'], ['Blood/Immune', '#db2777'], ['Heart/Vasc', '#dc2626'],
      ['Muscle', '#9333ea'], ['Lung/Liver/Kid', '#0f766e'], ['GI', '#b45309'],
      ['Endocrine', '#ea580c'], ['Testis/Repro', '#6d28d9'], ['Skin/Adip', '#2563eb'],
    ].map(([l, c]) => `<span><i style="background:${c};"></i>${l}</span>`).join('');

    parts.push(`<div class="expr-chart-box">
      <div class="expr-chart-head">
        <strong>${esc(gtexTitle)}</strong>
        <div class="expr-chart-controls">
          <button type="button" class="expr-btn ${EXPR_UI.gtexSort === 'organ' ? 'is-active' : ''}" onclick="setExprOpt('gtexSort','organ')">UCSC organ order</button>
          <button type="button" class="expr-btn ${EXPR_UI.gtexSort === 'val' ? 'is-active' : ''}" onclick="setExprOpt('gtexSort','val')">Highest first</button>
          <button type="button" class="expr-btn ${isLog ? 'is-active' : ''}" onclick="setExprOpt('gtexScale','log')">Log₂(TPM+1)</button>
          <button type="button" class="expr-btn ${!isLog ? 'is-active' : ''}" onclick="setExprOpt('gtexScale','lin')">Linear</button>
        </div>
      </div>
      <svg viewBox="0 0 540 116" width="100%" style="display:block;">
        ${yTicks}
        ${thrLine}
        ${bars}
        ${peakLbls}
      </svg>
      <div class="expr-legend">${legHtml}</div>
      <div class="note-line" style="margin-top:4px;font-size:11.3px;">
        Max adult somatic: <strong>${maxSom.tpm.toFixed(3)} TPM</strong> (${esc(maxSom.name)})${testis ? ` · Testis: <strong>${testis.tpm.toFixed(3)} TPM</strong>` : ''} · <span style="color:#dc2626;">Dashed red = 0.25 TPM somatic threshold</span> · Hover any bar
      </div>
      ${prof.gtex_note ? `<div class="note-line" style="margin-top:5px;font-size:11.3px;color:#475569;">${esc(formatExprOverlapNote(prof.gtex_note))}</div>` : ''}
    </div>`);
  } else {
    const gtexNote = (prof && prof.gtex_note) ? esc(prof.gtex_note) : 'No independent GTEx normal-tissue TPM profile is attached for this identifier.';
    parts.push(`<div class="expr-chart-box">
      <div class="expr-chart-head"><strong>GTEx Normal Tissues</strong><span class="note-line">Not available</span></div>
      <div class="note-line" style="font-size:11.6px;line-height:1.48;color:#334155;">${gtexNote}</div>
    </div>`);
  }

  host.innerHTML = parts.join('');
}

function setSheetRecordActionsVisible(show) {
  ['sheet-copy-btn', 'sheet-export-btn', 'sheet-cite-btn'].forEach(id => {
    const el = document.getElementById(id);
    if (el) el.style.display = show ? 'inline-flex' : 'none';
  });
  document.querySelectorAll('.sheet-rec-sep').forEach(el => {
    el.style.display = show ? 'inline' : 'none';
  });
}

async function copyCurrentEpitopeLink() {
  if (!currentSheetEp) return;
  const url = `${window.location.origin}${window.location.pathname}#find?id=${encodeURIComponent(currentSheetEp.id)}`;
  const ok = await copyTextSafe(url);
  const btn = document.getElementById('sheet-copy-btn');
  if (btn) {
    btn.textContent = ok ? 'Copied link' : 'Copy failed';
    setTimeout(() => { btn.textContent = 'Copy link'; }, 2000);
  }
}

async function copyDeCiteText(btn) {
  const pre = document.getElementById('de-cite-pre');
  if (!pre) return;
  const ok = await copyTextSafe(pre.textContent || '');
  if (btn) {
    btn.textContent = ok ? 'Copied citation' : 'Copy failed — select text above';
    setTimeout(() => { btn.textContent = 'Copy citation'; }, 2200);
  }
}

function buildEpitopeCitationText(e) {
  const refs = (e.refs || []).slice(0, 3).map(r => r.label).join('; ');
  const url = `${window.location.origin}${window.location.pathname}#find?id=${encodeURIComponent(e.id)}`;
  return `DarkEpi (build ${DE_BUILD_DATE}, release ${DE_RELEASE_ID}), record ${e.id} (${e.pep}, ${e.gene}, ${e.evidence}, ${screenLabel(e.safety)}). Source denominator: ${e.pop_denominator || e.pop_note}. URL: ${url}. Manifest: ${DE_MANIFEST_URL}${refs ? '. Primary references: ' + refs : ''}. Worstell D., Coffin Lab, Tufts University.`;
}

function toggleEpitopeCiteBox() {
  const box = document.getElementById('sheet-cite-box');
  if (!box || !currentSheetEp) return;
  if (box.style.display !== 'none') { box.style.display = 'none'; return; }
  const txt = buildEpitopeCitationText(currentSheetEp);
  box.innerHTML = `<strong>Cite this record (build ${esc(DE_RELEASE_ID)})</strong>
    <pre id="de-cite-pre">${esc(txt)}</pre>
    <div class="link-bar">
      <button type="button" class="act-link" onclick="copyDeCiteText(this)">Copy citation</button>
      <span class="sep-dot">&middot;</span>
      <a class="act-link" href="data/manifest.json" target="_blank" rel="noopener">View manifest.json</a>
    </div>`;
  box.style.display = 'block';
}

function openMissingEpitopeSheet(queryId, isPep = false) {
  currentSheetEp = null;
  setSheetRecordActionsVisible(false);
  const kind = isPep ? 'peptide' : 'record ID';
  const body = `<div class="sheet-sec">
    <h4>Record not found</h4>
    <p class="sheet-p">No record in DarkEpi (release <span class="mono">${esc(DE_RELEASE_ID)}</span>) matches the requested ${kind} <code class="mono">${esc(queryId)}</code>. The link may refer to a retired or mistyped identifier.</p>
    <div style="display:flex;gap:8px;flex-wrap:wrap;margin-top:10px;">
      <button type="button" class="btn btn-sm" onclick="closeSheet(false);document.getElementById('f-q').value='${esc(queryId)}';epPage=1;renderFind(true)">Search catalog</button>
      ${isPep ? `<button type="button" class="btn btn-primary btn-sm" onclick="closeSheet(false);sendPepToScreener('${esc(queryId)}')">Screen peptide in proteome</button>` : ''}
    </div>
  </div>`;
  openSheet('Record not found', queryId, body);
}

function openPeptideDisambiguationSheet(pep, matches) {
  currentSheetEp = null;
  setSheetRecordActionsVisible(false);
  const items = matches.map(e => `<div class="disambig-item">
    <div>
      <div><strong>${esc(e.gene)}</strong> <span class="mono note-line">${esc(e.id)}</span></div>
      <div class="note-line">${esc(e.evidence)} &middot; <span class="mono">${esc(e.hla_all)}</span> &middot; ${esc(screenLabel(e.safety))}</div>
    </div>
    <button type="button" class="btn btn-primary btn-sm" onclick="openEpitopeSheet(APP.epitopes[${e._idx}], true)">Open record</button>
  </div>`).join('');
  openSheet(pep, `Shared sequence across ${matches.length} source labels — choose exact record`, `
    <div class="sheet-sec">
      <p class="sheet-p">The legacy link specified peptide <code>${esc(pep)}</code> without a source identifier. Because ${matches.length} records share this sequence, select the exact peptide&ndash;source record below. New links use <code>#find?id=&hellip;</code>.</p>
      <div class="disambig-list">${items}</div>
    </div>`);
}

function openEpitopeByPepOrPick(pep) {
  const matches = APP.epitopesByPepList[pep] || [];
  if (matches.length === 1) openEpitopeSheet(matches[0], true);
  else if (matches.length > 1) openPeptideDisambiguationSheet(pep, matches);
  else sendPepToScreener(pep);
}

function openEpitopeSheet(e, syncUrl = true) {
  currentSheetEp = e;
  setSheetRecordActionsVisible(true);
  const mirrorIds = Array.isArray(e.mirror_ids) && e.mirror_ids.length ? e.mirror_ids : (e.mirror_id ? [e.mirror_id] : []);
  const matchingMirrors = mirrorIds
    .map(id => APP.mirrors.find(m => m.id === id))
    .filter(m => m && m.pep === e.pep);
  const chem = peptideChemistry(e.pep);
  const inPanel = selectedPanel.has(e.id);
  const tcr = tcrRiskClass(e.pep.length, e.d_il, e.mm_pos);

  const ancHtml = e.hprc_anc ? `
    <div class="sheet-sec">
      <h4>Source-locus frequency by ancestry (HPRC)</h4>
      <p class="note-line" style="margin-bottom:8px;">${esc(formatPopDenomDisplay(e.pop_denominator) || '% of HPRC haplotypes carrying this intact source locus/allele (separate from HLA-I carrier frequency).')}</p>
      ${['AFR','AMR','EAS','EUR','SAS'].map(p => {
        const v = e.hprc_anc[p] ?? 0;
        const cntStr = e.pop_counts && e.pop_counts[p] ? ` title="${esc(e.pop_counts[p])} haplotypes"` : '';
        return `<div class="bar-row"${cntStr}><span>${p}</span><div class="bar-track"><div class="bar-fill" style="width:${Math.min(100,v).toFixed(1)}%"></div></div><span style="text-align:right;">${v.toFixed(1)}%</span></div>`;
      }).join('')}
    </div>` : '';

  const closestLine = e.closest_pep
    ? `<span class="mono">${highlightDiff(e.pep, e.closest_pep)}</span> in <a href="https://www.uniprot.org/uniprotkb/${esc(e.closest_acc)}" target="_blank" rel="noopener">${esc(e.closest_gene)}</a> · ${esc(e.closest_acc)} · ${tcr.label} · ${esc(e.organ_note)}`
    : 'No match within 2 aa (I=L) across 20,429 reviewed human Swiss-Prot proteins.';

  const panQuery = (e.gene || '').replace(/\s*\([^)]*\)/g, '').trim();
  const hasHg38 = e.chrom && e.chrom.startsWith('chr') && e.start_hg38 > 0;
  const hasGeneSpan = e.chrom && e.chrom.startsWith('chr') && e.gene_start > 0 && e.gene_end > e.gene_start;
  const spansDiffer = hasGeneSpan && hasHg38 && (Math.abs(e.gene_start - e.start_hg38) > 50 || Math.abs(e.gene_end - e.end_hg38) > 50);
  const geneSpanStr = hasGeneSpan
    ? `<a href="https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=${e.chrom}:${Math.max(1, e.gene_start - 500)}-${e.gene_end + 500}" target="_blank" rel="noopener" class="mono">${esc(e.chrom)}:${e.gene_start.toLocaleString()}–${e.gene_end.toLocaleString()} (${esc(e.gene_strand || e.strand || '.')})</a>${e.cytoband ? ' · ' + esc(e.cytoband) : ''} · ${((e.gene_end - e.gene_start + 1) / 1000).toFixed(1)} kb`
    : '';
  const coordSpanTxt = (e.end_hg38 && e.end_hg38 !== e.start_hg38)
    ? `${e.start_hg38.toLocaleString()}–${e.end_hg38.toLocaleString()}`
    : `${e.start_hg38.toLocaleString()}`;
  const coordStr = hasHg38
    ? `<a href="https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=${e.chrom}:${Math.max(1, e.start_hg38 - 500)}-${Math.max(e.end_hg38, e.start_hg38 + 500) + 500}" target="_blank" rel="noopener" class="mono">${esc(e.chrom)}:${coordSpanTxt}${e.strand && e.strand !== '.' ? ` (${esc(e.strand)})` : ''}</a>${e.cytoband ? ' · ' + esc(e.cytoband) : ''}`
    : `<span class="mono">${esc(e.chrom || '—')}</span>`;
  const ensgRedundant = Boolean(e.ensg && e.gene && e.gene.trim().toUpperCase() === e.ensg.split('.')[0].trim().toUpperCase());
  const txParts = [];
  if (e.ensg && !ensgRedundant) txParts.push(linkifyBio(e.ensg));
  if (e.tx) txParts.push(e.tx_name ? `<strong>${esc(e.tx_name)}</strong> (${linkifyBio(e.tx)})` : linkifyBio(e.tx));
  if (e.tx_exons) txParts.push(`${e.tx_exons} exon${e.tx_exons === 1 ? '' : 's'}${e.tx_bp ? ' (' + e.tx_bp.toLocaleString() + ' spliced bp)' : ''}`);
  const txLineHtml = txParts.join(' · ');
  const orfMapSvg = renderOrfEpitopeMapSvg(e);
  const seqMatchesPep = isMatchingOrfSeq(e);
  const srcUpHtml = e.source_uniprot
    ? (seqMatchesPep || !e.orf_seq
        ? `<a href="https://www.uniprot.org/uniprotkb/${esc(e.source_uniprot.split(' ')[0])}" target="_blank" rel="noopener" class="mono">${esc(e.source_uniprot)}</a>${e.source_aa_pos ? ' · ' + esc(e.source_aa_pos) : ''}`
        : `<span class="note-line">Novel alternative ORF — not in reviewed UniProtKB/Swiss-Prot</span> (host canonical UniProt: <a href="https://www.uniprot.org/uniprotkb/${esc(e.source_uniprot.split(' ')[0])}" target="_blank" rel="noopener" class="mono">${esc(e.source_uniprot)}</a>)${e.source_aa_pos ? ' · <span class="mono">' + esc(e.source_aa_pos) + ' (in alt ORF)</span>' : ''}`)
    : `<span class="note-line">Novel dark ORF — not in reviewed UniProtKB/Swiss-Prot</span>${e.source_aa_pos ? ' · <span class="mono">' + esc(e.source_aa_pos) + '</span>' : ''}`;
  const isNonRefEp = Boolean(e.alt_genome_ref && /absent from grch38/i.test(e.alt_genome_ref)) || /absent from grch38/i.test(String(e.ref_genome || ''));
  const cleanOrf = cleanOrfDisplay(e.orf);
  const seqMismatchNote = (!seqMatchesPep && e.orf_seq)
    ? `<p class="note-line" style="margin:6px 0 0;">Translated amino acid sequence for this alternative ORF (${esc(cleanOrf || 'non-canonical ORF')}) is not stored in this record${e.source_uniprot ? `; UniProt ${esc(e.source_uniprot)} (${e.orf_seq.length} aa) is a distinct canonical/isoform sequence and does not contain ${esc(e.pep)}` : ''}.</p>`
    : ((!seqMatchesPep && !orfMapSvg) ? `<p class="note-line" style="margin:6px 0 0;">Exact peptide coordinate and translated sequence for this ORF (${esc(cleanOrf || 'predicted ORF')}) are not stored in this record.</p>` : '');
  const labelAaLen = parseOrfAaFromLabel(e.orf);
  const seqLenDiff = (seqMatchesPep && labelAaLen > 0 && Math.abs(e.orf_seq.length - labelAaLen) > 2);
  const seqLenDiffNote = seqLenDiff
    ? `<p class="note-line" style="margin:6px 0 0;">Stored parent ORF sequence (${e.orf_seq.length} aa${e.source_uniprot ? ', UniProt ' + esc(e.source_uniprot) : ''}) differs in length from the labeled ${labelAaLen} aa isoform (${esc(cleanOrf)}) because this epitope lies in a shared coding segment containing ${esc(e.pep)}.</p>`
    : '';
  const fastaLabel = seqLenDiff
    ? `${cleanOrf} [stored seq ${e.orf_seq.length} aa]`
    : cleanOrf;
  const orfSeqHtml = orfMapSvg || seqMatchesPep || seqMismatchNote || hasHg38 ? `
    <div class="sheet-sec">
      <h4>Parent ORF epitope map &amp; sequences</h4>
      ${orfMapSvg}
      ${seqMismatchNote || seqLenDiffNote}
      ${seqMatchesPep ? `<div class="code-block" style="max-height:150px;">&gt;${esc(e.gene)}|${esc(fastaLabel)}${(!e.source_uniprot && ensgRedundant) ? '' : '|' + esc(e.source_uniprot || e.ensg || 'DarkEpi')}\n${highlightEpitopeInOrf(e.orf_seq, e.pep)}</div>` : ''}
      <div class="link-bar" style="margin-top:8px;">
        ${seqMatchesPep ? `<button type="button" class="act-link" onclick="navigator.clipboard?.writeText(currentSheetEp.orf_seq)">Copy ORF AA (${e.orf_seq.length} aa)</button><span class="sep-dot">&middot;</span>
          <button type="button" class="act-link" onclick="dlFile('${esc(e.gene.replace(/[^A-Za-z0-9._-]+/g,'_'))}_ORF.faa','>${esc(e.gene)}|${esc(e.chrom)}:${e.start_hg38}-${e.end_hg38}|${esc(e.source_uniprot || 'novel')}\\n'+currentSheetEp.orf_seq+'\\n','text/plain')">Download AA (.faa)</button>` : ''}
        ${seqMatchesPep && hasHg38 ? '<span class="sep-dot">&middot;</span>' : ''}
        ${hasHg38 ? `<button type="button" class="act-link" onclick="fetchParentOrfDna()">Fetch ${isNonRefEp ? 'GRCh38 empty site ±250 bp' : (e.exons && e.exons.length ? 'spliced CDS DNA' : 'GRCh38 DNA')} (.fna)</button>` : ''}
      </div>
      <div id="orf-dna-box" style="display:none;margin-top:10px;"></div>
    </div>` : '';

  const isInduced = e.trigger === 'Radiation-induced' || e.trigger === 'Epigenetic / Drug';
  const refsHtml = (e.refs && e.refs.length)
    ? `<ul class="ref-list">${e.refs.map(r => `<li><a href="${esc(r.url)}" target="_blank" rel="noopener">${esc(r.label)} ${bi('box-arrow-up-right', 11)}</a></li>`).join('')}</ul>`
    : '<span class="note-line">No linked primary study curated yet</span>';
  const orfSafBadge = e.orf_safety === 'Avoid'
    ? `<span class="status st-danger">${bi('x-circle-fill', 11)} Flagged (normal-tissue expression)</span>`
    : (e.orf_safety === 'Caution'
      ? `<span class="status st-warn">${bi('exclamation-triangle-fill', 11)} Check normal tissue</span>`
      : (e.orf_safety === 'Unmeasured'
        ? `<span class="status" style="background:#f1f5f9;color:#475569;border:1px solid #cbd5e1;">GTEx unmeasured</span>`
        : `<span class="status st-ok">No normal-tissue flag in screen</span>`));
  const pepSafBadge = e.peptide_safety === 'Avoid'
    ? `<span class="status st-danger">${bi('x-circle-fill', 11)} Flagged (proteome mimicry)</span>`
    : (e.peptide_safety === 'Caution'
      ? `<span class="status st-warn">${bi('exclamation-triangle-fill', 11)} Check 1-aa mimicry</span>`
      : `<span class="status st-ok">No proteome mimicry flag (d_IL &ge; 2)</span>`);

  const cellsVal = (e.cells && e.cells.length)
    ? esc(e.cells.join(', '))
    : '<span class="note-line">Not in curated CCLE HLA-I panel (unmeasured)</span>';

  const mirrorsHtml = matchingMirrors.length
    ? `<div class="plot-box" style="margin-top:10px;">
        <div class="note-line" style="margin-bottom:6px;">Showing ${matchingMirrors.length} matched MS2 mirror panel${matchingMirrors.length === 1 ? '' : 's'} for exact sequence <code>${esc(e.pep)}</code>. A text or cosine match alone does not validate a spectrum. (Bundle holds 6 panels across 5 distinct sequences: 3 matching catalog rows, 1 canonical runner-up <code>LRLAEALAF</code>, and 1 control <code>YQADIERMY</code>.)</div>
        ${matchingMirrors.map(m => `<div style="margin-bottom:8px;"><div class="note-line mono" style="font-size:11.5px;color:var(--ink);">${esc(m.label || m.id)}</div>${renderMirrorSvg(m)}</div>`).join('')}
        ${e.pep === 'LSRLPSIAF' ? `<div class="notice-banner is-warn">Runner-up caution on same scan (sc=47981): canonical <code>LRLAEALAF</code> (INT1_HUMAN, cos=0.921) is retained in <code>prosit_mirrors.json</code> as role <code>RUNNERUP</code> alongside <code>LSRLPSIAF</code> (cos=0.963).</div>` : ''}
      </div>`
    : '';

  const sharedPeers = (APP.epitopesByPepList[e.pep] || []).filter(x => x.id !== e.id);
  const sharedBanner = sharedPeers.length
    ? `<div class="notice-banner">Shared peptide sequence: also listed under ${sharedPeers.map(p => `<button type="button" class="act-link" onclick="openEpitopeSheet(APP.epitopes[${p._idx}], true)">${esc(p.gene)}</button>`).join(', ')}. Each peptide&ndash;source pair has its own link and evidence record.</div>`
    : '';

  let panLinkHtml = '';
  if (e.pandark_uid) {
    const isRel = e.pandark_link_kind === 'related_parent_transcript_or_orf';
    const lbl = isRel
      ? 'Open related locus/ORF in PanDarkDB (disjoint interval; not exact ORF overlap)'
      : 'Open locus in PanDarkDB';
    panLinkHtml = `<a class="act-link" href="https://dmworstell.github.io/PanDarkDB/#browse?uid=${encodeURIComponent(e.pandark_uid)}" target="_blank" rel="noopener">${lbl} ${bi('box-arrow-up-right', 11)}</a>`;
  } else if (Array.isArray(e.pandark_candidates) && e.pandark_candidates.length) {
    panLinkHtml = `<span class="note-line">PanDarkDB candidates (ambiguous mapping):</span> ` +
      e.pandark_candidates.slice(0, 4).map(c => `<a class="act-link" href="https://dmworstell.github.io/PanDarkDB/#browse?uid=${encodeURIComponent(c.uid)}" target="_blank" rel="noopener">${esc(c.label)}</a>`).join(' <span class="sep-dot">&middot;</span> ');
  } else if (e.pandark_scope === 'multi_locus_family') {
    const fq = e.pandark_search_query || panQuery;
    panLinkHtml = `<a class="act-link" href="https://dmworstell.github.io/PanDarkDB/#browse?q=${encodeURIComponent(fq)}" target="_blank" rel="noopener">Browse ${esc(fq)} family in PanDarkDB (multi-locus family) ${bi('box-arrow-up-right', 11)}</a>`;
  } else {
    panLinkHtml = `<a class="act-link" href="https://dmworstell.github.io/PanDarkDB/#lookup?q=${encodeURIComponent(panQuery)}" target="_blank" rel="noopener">Search PanDarkDB for ${esc(panQuery)} (no 1:1 locus link) ${bi('box-arrow-up-right', 11)}</a>`;
  }

  openSheet(e.pep, `${e.gene} (${e.gene_biotype || e.elem_type || 'Dark ORF'}) · ${e.hla_all}${e.el != null ? ' · NetMHCpan 4.1 EL %Rank ' + Number(e.el).toFixed(2) : ''} · ID ${e.id}`, `
    ${sharedBanner}
    <div class="sheet-sec">
      <h4>Source element &amp; overview</h4>
      <p class="sheet-p">${linkifyBio(e.summary)}</p>
      <dl class="kv">
        <dt>Record ID</dt><dd class="mono">${esc(e.id)}</dd>
        <dt>Element / Biotype</dt><dd><strong>${esc(e.gene_biotype || e.elem_type || 'Non-canonical ORF')}</strong>${e.gene_desc ? ` <span class="note-line">· ${esc(String(e.gene_desc).replace(/\s*—\s*/g, ' · '))}</span>` : ''}</dd>
        <dt>Gene &amp; Transcript</dt><dd><strong>${ensgRedundant ? linkifyBio(e.gene) : esc(e.gene)}</strong>${txLineHtml ? ` · ${txLineHtml}` : ''}</dd>
        ${hasGeneSpan && (spansDiffer || !hasHg38) ? `<dt>Transcript coords</dt><dd>${geneSpanStr}</dd>` : ''}
        ${hasHg38 || !hasGeneSpan ? `<dt>${spansDiffer ? 'ORF / exon coords' : 'GRCh38 coords'}</dt><dd>${coordStr}</dd>` : ''}
        <dt>Source ORF</dt><dd>${esc(cleanOrf)}${e.source_aa_pos ? ` <span class="mono note-line">(${esc(e.source_aa_pos)})</span>` : ''}</dd>
        <dt>${/%/.test(e.cancer_summary || '') ? 'TCGA locus %' : 'Tumor context'}</dt><dd>${esc(e.cancer_summary || e.tissues.join(', '))}${/%/.test(e.cancer_summary || '') ? ` <span class="note-line">· ${esc(String(e.cancer_summary_estimand || 'gene/locus-level % >1.0 TPM, not ORF-specific').replace(/\s*\(not ORF-specific\)/i, '; not ORF-specific'))}</span>` : ''}</dd>
        <dt>${isInduced ? 'Induction trigger' : 'Expression context'}</dt><dd>${esc(e.trigger_detail)}</dd>
        <dt>Predicted presentation</dt><dd class="mono">${esc(e.hla_all)}${e.el != null ? ` (NetMHCpan 4.1 EL ${Number(e.el).toFixed(2)} %Rank)` : ' (HLA binding unmeasured)'}</dd>
        <dt>Source-locus freq</dt><dd>${esc(e.hprc_pct == null ? (e.pop_note && e.pop_note.startsWith('Not estimated') ? e.pop_note : 'Not estimated') : e.pop_note)}<span class="sub">${esc(formatPopDenomDisplay(e.pop_denominator) || 'Separate from HLA-I reference frequency')}</span>${e.pop_prose_unverified ? `<span class="sub">${esc(e.pop_prose_unverified)}</span>` : ''}</dd>
        <dt>Curated CCLE lines</dt><dd>${cellsVal}</dd>
      </dl>
    </div>

    ${renderExpressionSectionHtml(e)}

    ${renderScrnaHervSectionHtml(e)}

    <div class="sheet-sec">
      <h4>Evidence &amp; data sources</h4>
      <dl class="kv">
        <dt>Highest reported tier</dt><dd><strong>${esc(shortEvidence(e.evidence))}</strong></dd>
        <dt>Peptide (MS)</dt><dd>${linkifyBio(String(e.ev_peptide || 'No direct peptide detection documented in this record.').replace(/\b0\/(\d+)(\s+HERVs\b)/g, '0/$1 (0%)$2'))}</dd>
        <dt>Protein</dt><dd>${linkifyBio(e.ev_protein || 'Not measured / not documented in catalog.')}</dd>
        <dt>ORF / Translation</dt><dd>${linkifyBio(e.ev_orf || e.ribo || 'Unknown')}</dd>
        <dt>RNA</dt><dd>${linkifyBio(e.ev_rna || 'Unknown')}</dd>
        ${e.parent_ms_note ? `<dt>Parent MS note</dt><dd><div class="notice-banner is-warn" style="margin:0;">${linkifyBio(e.parent_ms_note)}</div></dd>` : ''}
        <dt>Literature</dt><dd>${e.literature ? linkifyBio(e.literature) : '<span class="note-line">No curated citation attached</span>'}</dd>
        <dt>Primary links</dt><dd>${refsHtml}</dd>
      </dl>
      ${mirrorsHtml}
    </div>

    <div class="sheet-sec">
      <h4>Screen status (proteome &amp; tissue)</h4>
      <p class="sheet-p">${safetyHtml(e)} <span class="note-line" style="margin-left:6px;">Criteria: d_IL &ge; 2 vs. 20,429 Swiss-Prot proteins; measured GTEx v8 adult somatic median &le; 0.25 TPM (excl. Testis, Ovary, EBV/fibroblast cell lines; unmeasured loci labeled separately); no curated lineage or thymic flag.</span></p>
      <dl class="kv">
        <dt>Parent ORF / locus</dt><dd>${orfSafBadge}<div style="margin-top:3px;">${linkifyBio(String(e.orf_safety_note || e.safety_note || '').replace(/Parent locus:\s*Parent\s+/gi, 'Parent '))}${e.gtex_max_somatic_tissue && !String(e.orf_safety_note || e.safety_note || '').includes(e.gtex_max_somatic_tissue) && e.gtex_max_somatic_tpm > 0 ? ` <span class="note-line">(peak somatic GTEx: ${esc(e.gtex_max_somatic_tissue)}, ${Number(e.gtex_max_somatic_tpm).toFixed(3)} TPM)</span>` : ''}</div></dd>
        <dt>Peptide mimicry</dt><dd>${pepSafBadge}<div style="margin-top:3px;">${closestLine}</div></dd>
      </dl>
      ${e.closest_pep ? renderPeptideRulerHtml(e.pep, e.closest_pep, e.closest_gene, e.closest_acc) : ''}
    </div>

    ${ancHtml}

    <div class="sheet-sec">
      <h4>Genomic &amp; protein references</h4>
      <dl class="kv">
        <dt>Reference genome</dt><dd>${esc(e.ref_genome || 'GRCh38')}</dd>
        <dt>GRCh38 coords</dt><dd>${coordStr}</dd>
        ${e.alt_genome_ref ? `<dt>Alt / pangenome</dt><dd>${esc(e.alt_genome_ref)}</dd>` : ''}
        ${e.ensg || e.tx ? `<dt>Ensembl / Tx</dt><dd class="mono">${linkifyBio([e.ensg, e.tx].filter(Boolean).join(' · '))}</dd>` : ''}
        <dt>Source UniProt</dt><dd>${srcUpHtml}</dd>
        <dt>Origin</dt><dd>${linkifyBio(e.orf_origin || '')}</dd>
      </dl>
    </div>

    ${orfSeqHtml}

    <div class="sheet-sec">
      <h4>Synthesis &amp; assay readiness</h4>
      <dl class="kv">
        <dt>Properties</dt><dd class="mono">${chem.len} aa · MW ${chem.mw} Da · GRAVY ${chem.gravy} · Charge ${chem.charge}</dd>
        <dt>Synthesis notes</dt><dd>${esc(chem.note)}</dd>
      </dl>
    </div>

    <div class="link-bar" style="padding-top:10px;border-top:1px solid var(--line-soft);">
      <button type="button" class="act-link ${inPanel ? 'active' : ''}" onclick="togglePanelId('${esc(e.id)}');openEpitopeSheet(APP.epitopes[${e._idx}])">${inPanel ? '✓ In panel shortlist' : '+ Add to panel'}</button><span class="sep-dot">&middot;</span>
      <button type="button" class="act-link" onclick="navigator.clipboard?.writeText('${esc(e.pep)}')">Copy peptide</button><span class="sep-dot">&middot;</span>
      <button type="button" class="act-link" onclick="sendPepToScreener('${esc(e.pep)}')">Screen proteome</button><span class="sep-dot">&middot;</span>
      ${panLinkHtml}<span class="sep-dot">&middot;</span>
      <a class="act-link" href="https://blast.ncbi.nlm.nih.gov/Blast.cgi?PROGRAM=blastp&PAGE_TYPE=BlastSearch&DATABASE=swissprot&QUERY=${encodeURIComponent(e.pep)}" target="_blank" rel="noopener">BLASTp ${bi('box-arrow-up-right', 11)}</a><span class="sep-dot">&middot;</span>
      <a class="act-link" href="https://www.iedb.org/" target="_blank" rel="noopener">IEDB ${bi('box-arrow-up-right', 11)}</a>
    </div>
  `);
  if (syncUrl) syncUrlState(true);
  renderExpressionChartsInto(e);
  if (ORF_MAP_VIEW) {
    renderOrfMapInto();
    initOrfMapControls();
  }
}

function exportCurrentEpitopeRecord() {
  if (!currentSheetEp) return;
  const { hdr, rows } = buildEpitopeExport([currentSheetEp]);
  exportTable(hdr, rows, `DarkEpi_${currentSheetEp.pep}_${currentSheetEp.gene.replace(/[^A-Za-z0-9._-]+/g,'_')}`, 'tsv');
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

function parsePeptideInput(raw, autoTile, tileLens) {
  const peps = [];
  const metaMap = {};
  const addPep = (p, src, pos) => { peps.push(p); if (!metaMap[p]) metaMap[p] = { src, pos }; };
  const tileSeq = (seq, src) => {
    for (const L of tileLens) {
      for (let i = 0; i <= seq.length - L; i++) addPep(seq.slice(i, i + L), src, `${i + 1}–${i + L}`);
    }
  };
  if (raw.includes('>')) {
    let curName = 'FASTA_1', curSeq = [];
    const flush = () => {
      const seq = curSeq.join('').toUpperCase().replace(/[^A-Z]/g, '');
      if (!seq) return;
      if (seq.length >= 8 && seq.length <= 14) addPep(seq, curName, `1–${seq.length}`);
      else if (seq.length > 14 && autoTile) tileSeq(seq, curName);
    };
    raw.split(/\r?\n/).forEach(l => {
      const t = l.trim();
      if (!t) return;
      if (t.startsWith('>')) { flush(); curName = t.slice(1).trim().split(/\s+/)[0] || 'ORF'; curSeq = []; }
      else curSeq.push(t);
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
  APP.lastCapNote = uniq.length > MAX_PEPS ? ` · capped at first ${MAX_PEPS.toLocaleString()} of ${uniq.length.toLocaleString()} peptides` : '';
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
  currentSheetEp = null;
  setSheetRecordActionsVisible(false);
  const chem = peptideChemistry(x.pep);
  const knownList = APP.epitopesByPepList[x.pep] || [];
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
    : `<p class="note-line">No match within 2 aa across 20,429 reviewed human Swiss-Prot proteins.</p>`;

  openSheet(x.pep, `${topTcr.label}${x.meta?.src ? ' · ' + x.meta.src + (x.meta.pos ? ' (aa ' + x.meta.pos + ')' : '') : ''}`, `
    <div class="sheet-sec">
      <h4>Synthesis &amp; assay readiness</h4>
      <dl class="kv">
        <dt>Properties</dt><dd class="mono">${chem.len} aa · MW ${chem.mw} Da · GRAVY ${chem.gravy} · Charge ${chem.charge}</dd>
        <dt>Synthesis notes</dt><dd>${esc(chem.note)}</dd>
        ${x.meta?.src ? `<dt>Input source</dt><dd class="mono">${esc(x.meta.src)}${x.meta.pos ? ` (aa ${esc(x.meta.pos)})` : ''}</dd>` : ''}
      </dl>
    </div>

    ${knownList.length ? `<div class="sheet-sec"><h4>In DarkEpi catalog (${knownList.length} source${knownList.length === 1 ? '' : 's'})</h4>
      ${knownList.map(k => `<p class="sheet-p" style="display:flex;justify-content:space-between;align-items:center;gap:8px;flex-wrap:wrap;"><span><strong>${esc(k.gene)}</strong> (${esc(k.hla_all)} &middot; ${esc(k.evidence)})</span><button class="btn btn-primary btn-sm" onclick="openEpitopeSheet(APP.epitopes[${k._idx}])">Open record</button></p>`).join('')}
    </div>` : ''}

    <div class="sheet-sec">
      <h4>Closest normal human proteins</h4>
      ${x.hits[0] ? renderPeptideRulerHtml(x.pep, x.hits[0].pep, x.hits[0].gene, x.hits[0].acc) : ''}
      ${hitsHtml}
    </div>
    <div style="display:flex;gap:8px;flex-wrap:wrap;">
      <button class="btn btn-sm" onclick="navigator.clipboard?.writeText('${esc(x.pep)}')">Copy peptide</button>
      <a class="btn btn-sm" href="https://blast.ncbi.nlm.nih.gov/Blast.cgi?PROGRAM=blastp&PAGE_TYPE=BlastSearch&DATABASE=swissprot&QUERY=${encodeURIComponent(x.pep)}" target="_blank" rel="noopener">BLASTp vs. Swiss-Prot</a>
      <a class="btn btn-sm" href="https://www.iedb.org/" target="_blank" rel="noopener">Check IEDB</a>
    </div>
  `);
  if (ORF_MAP_VIEW) {
    renderOrfMapInto();
    initOrfMapControls();
  }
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
  const nExact = APP.lastResults.filter(x => x.d_il === 0).length;
  const nAnchor = APP.lastResults.filter(x => x.d_il === 1 && tcrRiskClass(x.pep.length, x.d_il, x.hits[0]?.mmPos).severity === 1).length;
  const nTcr1 = APP.lastResults.filter(x => x.d_il === 1 && tcrRiskClass(x.pep.length, x.d_il, x.hits[0]?.mmPos).severity === 2).length;
  const nFlag = APP.lastResults.length - nClean;
  document.getElementById('screen-heading').textContent = `${nClean} no proteome flag · ${nFlag} close to a normal protein`;
  const pillEl = document.getElementById('screen-summary-pills');
  if (pillEl) {
    pillEl.innerHTML = [
      `<span class="sum-pill"><strong>${nClean}</strong> no flag (&ge;2 aa)</span>`,
      `<span class="sum-pill"><strong>${nTcr1}</strong> 1 aa TCR-facing diff</span>`,
      `<span class="sum-pill"><strong>${nAnchor}</strong> 1 aa anchor-only risk</span>`,
      `<span class="sum-pill"><strong>${nExact}</strong> exact human match</span>`,
    ].join('');
  }

  document.getElementById('screen-tbody').innerHTML = rows.map(x => {
    const top = x.hits[0];
    const rsk = tcrRiskClass(x.pep.length, x.d_il, top?.mmPos);
    const knownList = APP.epitopesByPepList[x.pep] || [];
    const assess = x.d_il === 0
      ? `<span class="status st-danger">${bi('x-circle-fill', 12)} Exact human match</span>`
      : (x.d_il === 1
        ? `<span class="status ${rsk.severity === 1 ? 'st-danger' : 'st-warn'}">${bi(rsk.severity === 1 ? 'x-circle-fill' : 'exclamation-triangle-fill', 12)} Close match (1 aa)</span><span class="sub">${esc(rsk.label)}</span>`
        : `<span class="status st-ok">No proteome flag</span>`);
    const srcSub = x.meta?.pos ? `${x.meta.src} · aa ${x.meta.pos}` : (x.meta?.src && x.meta.src !== 'Input peptide' ? x.meta.src : '');
    const pepCell = `<a class="pep-seq" href="#screen" onclick="event.preventDefault();event.stopPropagation();openScreenDetailSheet('${esc(x.pep)}')">${esc(x.pep)}</a>${knownList.length ? `<span class="tag-mini">In DarkEpi${knownList.length > 1 ? ' (' + knownList.length + ')' : ''}</span>` : ''}${srcSub ? `<span class="sub mono">${esc(srcSub)}</span>` : ''}`;
    if (!top) {
      return `<tr class="row-click" onclick="openScreenDetailSheet('${esc(x.pep)}')">
        <td>${pepCell}</td><td>${assess}</td>
        <td class="note-line">No close match in human proteome</td><td class="note-line">—</td>
      </tr>`;
    }
    const moreHits = x.hits.length > 1 ? ` · +${x.hits.length - 1} more` : '';
    return `<tr class="row-click" onclick="openScreenDetailSheet('${esc(x.pep)}')">
      <td>${pepCell}</td><td>${assess}</td>
      <td>
        <span class="mono" style="letter-spacing:0.04em;">${highlightDiff(x.pep, top.pep)}</span>
        <span class="sub"><a href="https://www.uniprot.org/uniprotkb/${esc(top.acc)}" onclick="event.stopPropagation()" target="_blank" rel="noopener">${esc(top.gene)}</a>${top.mmPos.length ? ` · diff at P${top.mmPos.join(', P')}` : ' · identical (I=L)'}${moreHits}</span>
      </td>
      <td>${plainOrganRisk(top.hpa)}</td>
    </tr>`;
  }).join('');
}

function exportScreen(fmt = 'tsv') {
  if (!APP.lastResults.length) return;
  const hdr = [
    'release_date', 'release_id', 'manifest_url', 'peptide', 'source', 'aa_pos', 'mw_da', 'gravy', 'net_charge', 'synthesis_notes',
    'assessment', 'tcr_risk', 'aa_diff_IL', 'in_darkepi', 'darkepi_record_ids', 'darkepi_genes',
    'closest_normal_peptide', 'closest_gene', 'closest_uniprot', 'closest_uniprot_url',
    'top_normal_cell_types', 'all_top_normal_matches',
  ];
  const rows = APP.lastResults.map(x => {
    const t = x.hits[0];
    const ch = peptideChemistry(x.pep);
    const rsk = tcrRiskClass(x.pep.length, x.d_il, t?.mmPos);
    const knownList = APP.epitopesByPepList[x.pep] || [];
    const hpaStr = t && t.hpa ? (t.hpa.v.length ? t.hpa.v : t.hpa.t).map(([c,v]) => `${c}:${v}`).join('; ') : '';
    const allHits = x.hits.map(h => `${h.gene}(${h.acc}):${h.pep}@aa${h.pos}`).join('; ');
    const lbl = x.d_il === 0 ? 'Exact human match' : (x.d_il === 1 ? 'Close match (1 aa)' : 'No proteome flag');
    return [
      DE_BUILD_DATE, DE_RELEASE_ID, DE_MANIFEST_URL, x.pep, x.meta?.src || '', x.meta?.pos || '', ch.mw, ch.gravy, ch.charge, ch.note,
      lbl, rsk.label, x.d_label, knownList.length ? 'yes' : 'no',
      knownList.map(k => k.id).join('; '), [...new Set(knownList.map(k => k.gene))].join('; '),
      t ? t.pep : '', t ? t.gene : '', t ? t.acc : '', t ? `https://www.uniprot.org/uniprotkb/${t.acc}` : '',
      hpaStr, allHits,
    ];
  });
  exportTable(hdr, rows, 'DarkEpi_proteome_screen_results', fmt);
}

// =====================================================================
// TAB 3: COVERAGE & CELL LINES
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
      const click = `openEpitopeByPepOrPick('${esc(pep)}')`;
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

function exportCcle(fmt = 'tsv') {
  if (!filteredCcle.length) return;
  const hdr = ['release_date', 'release_id', 'manifest_url', 'target_orf', 'cell_line', 'hla_genotype', 'carrier_status', 'top_matched_epitopes'];
  const rows = filteredCcle.map(r => [
    DE_BUILD_DATE, DE_RELEASE_ID, DE_MANIFEST_URL, r.orf, r.cell, r.allelesStr, r.gtSummary || 'Conserved ORF',
    r.top3.map(([el, al, p]) => `${p}(${al}:EL=${el}%)`).join('; '),
  ]);
  exportTable(hdr, rows, `DarkEpi_CCLE_${filteredCcle.length}_cell_lines`, fmt);
}

function buildHlaCheckboxes() {
  const alleles = Object.keys(APP.hlaFreqs.alleles);
  document.getElementById('hla-checkboxes').innerHTML = alleles.map(al => `
    <label class="hla-opt"><input type="checkbox" class="cov-hla" value="${al}" checked onchange="covHlaOrigin='manual_edit';updateCovOriginUi();recalcCoverage()" /> ${al.replace('HLA-','')}</label>
  `).join('');
}

let DYNAMIC_PRESETS = {};
let lastCoverageMeta = { overall: '', sourceOrfId: '' };

function updateCovOriginUi() {
  const badge = document.getElementById('cov-origin-badge');
  const btn = document.getElementById('btn-cov-reset');
  const isManual = covInputOrigin === 'manual_edit' || covHlaOrigin === 'manual_edit';
  if (badge) {
    badge.textContent = covInputOrigin === 'manual_edit' ? 'Manual edit' : (covHlaOrigin === 'manual_edit' ? 'Release freq · HLA edited' : 'Release values');
    badge.classList.toggle('is-manual', isManual);
  }
  if (btn) btn.style.display = isManual ? 'inline' : 'none';
}

function onCovInputEdit() {
  covInputOrigin = 'manual_edit';
  updateCovOriginUi();
  recalcCoverage();
}

function resetCovInputs() {
  applyCovPreset();
}

function populateCoveragePresets() {
  const sel = document.getElementById('cov-preset');
  const prevVal = sel.value;
  const knownHlas = new Set(Object.keys(APP.hlaFreqs.alleles));
  DYNAMIC_PRESETS = {};

  const targetRows = buildTargetSummaryRows(APP.epitopes);
  const sortedGenes = [...targetRows].sort((a, b) => (b.safe - a.safe) || (b.unmeasured - a.unmeasured) || a.gene.localeCompare(b.gene));
  const fmtVal = v => (v == null ? '' : Number(v).toFixed(1));
  const pickHlas = (safeSet, allSet) => {
    const s = [...safeSet].filter(a => knownHlas.has(a)).sort();
    if (s.length) return s;
    const all = [...allSet].filter(a => knownHlas.has(a)).sort();
    return all.length ? all : ['HLA-A*02:01'];
  };

  const opts = [];
  if (selectedPanel.size > 0) opts.push(`<option value="__panel__">My Selected Panel (${selectedPanel.size} record${selectedPanel.size === 1 ? '' : 's'})</option>`);

  sortedGenes.forEach(g => {
    const emitPreset = (key, label, sourceOrfId, orfLabel, nSafe, nUnmeas, nTot, hprcPct, anc, popNote, popDenom, proseUnv, hlas, freqDiffers, recordFreqs) => {
      const statusTxt = nSafe > 0
        ? `${nSafe} no-flag${nUnmeas ? `, ${nUnmeas} GTEx unmeasured` : ''}`
        : (nUnmeas > 0 ? `${nUnmeas} GTEx unmeasured` : '0 no-flag');
      // NEVER copy overall hprcPct into ancestry-specific inputs! Leave blank when absent.
      DYNAMIC_PRESETS[key] = {
        label,
        sourceOrfId,
        orfLabel,
        hprcPct: freqDiffers ? null : hprcPct,
        freqDiffers: Boolean(freqDiffers),
        recordFreqs: recordFreqs || [],
        popNote,
        popDenom: popDenom || '',
        proseUnv: proseUnv || '',
        hasAnc: Boolean(!freqDiffers && anc && REQ_ANC_GROUPS.some(k => anc[k] != null)),
        afr: (!freqDiffers && anc) ? fmtVal(anc.AFR) : '',
        amr: (!freqDiffers && anc) ? fmtVal(anc.AMR) : '',
        eas: (!freqDiffers && anc) ? fmtVal(anc.EAS) : '',
        eur: (!freqDiffers && anc) ? fmtVal(anc.EUR) : '',
        sas: (!freqDiffers && anc) ? fmtVal(anc.SAS) : '',
        hlas,
        note: `${label} (${statusTxt} / ${nTot} total records, ${nTot ? Math.round((nSafe / nTot) * 100) : 0}% no-flag) · ${popNote}.`,
      };
      opts.push(`<option value="${esc(key)}">${esc(label)} — ${statusTxt} · ${esc(popNote)}</option>`);
    };

    if ((g.acrossOrfDiff || g.withinOrfDiff) && g.orfs.length > 1) {
      g.orfs.forEach(o => {
        emitPreset(
          `orf:${o.sourceOrfId}`,
          `${g.gene} — ${o.orf}`,
          o.sourceOrfId,
          o.orf,
          o.safe,
          o.unmeasured,
          o.total,
          o.hprcPct,
          o.anc,
          o.popNote,
          o.popDenom,
          o.popProseUnverified,
          pickHlas(o.safeHlas, o.hlas),
          o.freqDiffers,
          o.recordFreqs
        );
      });
    } else if (g.withinOrfDiff && g.orfs.length === 1) {
      const o = g.orfs[0];
      emitPreset(
        `orf:${o.sourceOrfId}`,
        `${g.gene} (${o.orf})`,
        o.sourceOrfId,
        o.orf,
        o.safe,
        o.unmeasured,
        o.total,
        null,
        null,
        o.popNote,
        o.popDenom,
        o.popProseUnverified,
        pickHlas(o.safeHlas, o.hlas),
        true,
        o.recordFreqs
      );
    } else {
      emitPreset(
        `gene:${g.gene}`,
        g.gene,
        g.sourceOrfIds.join('; '),
        g.orf,
        g.safe,
        g.unmeasured,
        g.total,
        g.hprcPct,
        g.anc,
        g.popNote,
        g.popDenom,
        g.popProseUnverified,
        pickHlas(g.safeHlas, g.hlas),
        false,
        []
      );
    }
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
    covInputOrigin = 'selected_panel';
    covHlaOrigin = 'selected_panel';
    singleBox.style.display = 'none';
    panelBox.style.display = 'block';
    const eps = [...selectedPanel.values()].sort(cmpDeterministicEp);
    const panelHlas = new Set(eps.flatMap(e => e._hlas));
    const matchedCells = Object.entries(APP.ccle.hla_types || {}).map(([cell, hObj]) => {
      const cellAlleles = [];
      ['A', 'B', 'C'].forEach(loc => (hObj[loc] || []).forEach(v => cellAlleles.push(`HLA-${loc}*${v}`)));
      const hits = cellAlleles.filter(a => panelHlas.has(a));
      return hits.length ? { cell, hits: [...new Set(hits)] } : null;
    }).filter(Boolean).sort((a, b) => b.hits.length - a.hits.length || a.cell.localeCompare(b.cell));

    panelBox.innerHTML = `<div style="font-size:12.5px;color:var(--faint);margin-bottom:8px;">Selected panel records (${eps.length})</div>` +
      eps.map(e => `<div style="display:flex;justify-content:space-between;align-items:center;padding:6px 10px;border:1px solid var(--line);border-radius:6px;margin-bottom:6px;background:var(--bg);font-size:12.5px;">
        <span><strong class="mono">${esc(e.pep)}</strong> · ${esc(e.gene)} <span class="note-line">${esc(cleanOrfDisplay(e.orf))} · ${esc(e.hla)}</span></span>
        <button class="pep-link" style="font-family:var(--font);" onclick="togglePanelId('${esc(e.id)}');populateCoveragePresets();applyCovPreset()">Remove</button>
      </div>`).join('') +
      (matchedCells.length ? `<div style="margin-top:10px;padding:8px 10px;border:1px solid var(--line);border-radius:6px;background:var(--bg);font-size:12px;">
        <div style="color:var(--faint);margin-bottom:4px;">HLA-matched CCLE bench test lines (${matchedCells.length})</div>
        <div>${matchedCells.slice(0, 8).map(m => `<button class="pep-link" style="margin-right:8px;" onclick="jumpToCellLineHlas('${esc(m.cell)}')">${esc(m.cell)}</button>`).join('')}</div>
      </div>` : '') +
      `<div style="margin-top:10px;display:flex;gap:6px;flex-wrap:wrap;">
        <button class="btn btn-sm" onclick="exportPanelSynthesis('tsv')">Synthesis TSV</button>
        <button class="btn btn-sm" onclick="exportPanelSynthesis('csv')">CSV</button>
      </div>`;
    recalcCoverage();
    return;
  }

  singleBox.style.display = 'block';
  panelBox.style.display = 'none';
  const p = DYNAMIC_PRESETS[val];
  if (!p) return;
  covInputOrigin = 'release_preset';
  covHlaOrigin = 'release_preset';
  ['afr','amr','eas','eur','sas'].forEach(k => document.getElementById(`cov-${k}`).value = p[k]);
  document.querySelectorAll('.cov-hla').forEach(cb => cb.checked = p.hlas.includes(cb.value));
  const ovBox = document.getElementById('cov-overall-box');
  if (ovBox) {
    if (p.freqDiffers) {
      const list = p.recordFreqs.map(rf => `${esc(rf.pep)}: ${esc(fmtPctLabel(rf.hprcPct))}`).join(' · ');
      ovBox.innerHTML = `<strong>Overall source-locus freq:</strong> Differs across records sharing this ORF ID (<span class="mono">${list}</span>). Leave blank or enter a manual value below.`;
    } else if (p.hprcPct == null) {
      ovBox.innerHTML = `<strong>Overall source-locus freq:</strong> Not estimated.`;
    } else if (!p.hasAnc) {
      ovBox.innerHTML = `<strong>Overall source-locus freq:</strong> <span class="mono">${Number(p.hprcPct).toFixed(1)}%</span> (shown once; not ancestry-stratified in this release — per-group inputs left blank).${p.proseUnv ? `<div class="note-line" style="font-size:11.5px;margin-top:3px;">${esc(p.proseUnv)}</div>` : ''}`;
    } else {
      ovBox.innerHTML = `<strong>Overall source-locus freq:</strong> <span class="mono">${Number(p.hprcPct).toFixed(1)}%</span> (ancestry-specific values loaded below).`;
    }
  }
  updateCovOriginUi();
  document.getElementById('cov-note').textContent = p.note;
  recalcCoverage();
}

function recalcCoverage() {
  const val = document.getElementById('cov-preset').value;
  const freqs = APP.hlaFreqs?.alleles || {};
  const pops = REQ_ANC_GROUPS;
  let rows = [];
  let hlaList = [];
  let panelTargets = [];
  let headlineTitle = '';
  let headlineSub = '';

  if (val === '__panel__' && selectedPanel.size > 0) {
    const eps = [...selectedPanel.values()].sort(cmpDeterministicEp);
    const orfGroups = buildSourceOrfRows(eps);
    const hlaSet = new Set();
    eps.forEach(e => { e._hlas.forEach(al => { if (freqs[al]) hlaSet.add(al); }); });
    panelTargets = orfGroups;
    hlaList = [...hlaSet].sort();
    lastCoverageLabel = `Selected_Panel_${eps.length}_records`;
    const overallSummary = panelTargets.map(t => {
      const tag = `${t.gene} (${t.orf})`;
      if (t.freqDiffers) return `${tag}: differs across records (${t.recordFreqs.map(rf => `${rf.pep} ${fmtPctLabel(rf.hprcPct)}`).join(', ')})`;
      return `${tag}: ${fmtPctLabel(t.hprcPct)}`;
    }).join('; ');
    lastCoverageMeta = { overall: overallSummary, sourceOrfId: panelTargets.map(t => t.sourceOrfId).join('; ') };
    rows = pops.map(p => {
      const locusStrs = panelTargets.map(t => {
        const tag = `${t.gene} [${t.orf}]`;
        if (t.freqDiffers) return `${tag}: Differs across records`;
        const v = (t.anc && t.anc[p] != null) ? t.anc[p] : null;
        return `${tag}: ${v == null ? 'Not estimated' : Number(v).toFixed(1) + '%'}`;
      });
      const hlaPairs = hlaList.map(al => `${al.replace('HLA-', '')}: ${((freqs[al]?.[p] || 0) * 100).toFixed(1)}%`);
      return { p, hapPct: null, locusLabel: locusStrs.join('; '), hlaPairs, hlaMap: Object.fromEntries(hlaList.map(al => [al, freqs[al]?.[p] ?? null])) };
    });
    headlineTitle = `Selected panel (${eps.length} record${eps.length === 1 ? '' : 's'} across ${panelTargets.length} source ORF${panelTargets.length === 1 ? '' : 's'})`;
    headlineSub = `Overall: ${overallSummary}.`;
    document.getElementById('cov-note').textContent = `Per-group values are shown only where structured ancestry data exist (never copied from overall locus values).`;
  } else {
    const preset = DYNAMIC_PRESETS[val] || {};
    hlaList = [...document.querySelectorAll('.cov-hla:checked')].map(cb => cb.value).sort();
    const readPct = id => {
      const raw = document.getElementById(id)?.value.trim();
      if (raw === '' || raw == null) return null;
      const n = parseFloat(raw);
      return Number.isFinite(n) ? Math.min(100, Math.max(0, n)) : null;
    };
    const hprcMap = { AFR: readPct('cov-afr'), AMR: readPct('cov-amr'), EAS: readPct('cov-eas'), EUR: readPct('cov-eur'), SAS: readPct('cov-sas') };
    rows = pops.map(p => {
      const hap = hprcMap[p];
      const locusLabel = hap == null ? 'Not estimated' : `${hap.toFixed(1)}%`;
      const hlaPairs = hlaList.map(al => `${al.replace('HLA-', '')}: ${((freqs[al]?.[p] || 0) * 100).toFixed(1)}%`);
      return { p, hapPct: hap == null ? null : hap.toFixed(1), locusLabel, hlaPairs, hlaMap: Object.fromEntries(hlaList.map(al => [al, freqs[al]?.[p] ?? null])) };
    });
    lastCoverageLabel = (preset.label || val).replace(/^(?:gene|orf):/, '');
    const ovStr = preset.freqDiffers
      ? 'Differs across records'
      : (preset.hprcPct == null ? 'Not estimated' : `${Number(preset.hprcPct).toFixed(1)}%`);
    lastCoverageMeta = { overall: ovStr, sourceOrfId: preset.sourceOrfId || '' };
    headlineTitle = preset.label || lastCoverageLabel;
    headlineSub = `Overall source-locus freq: ${ovStr} · Input origin: ${covInputOrigin === 'manual_edit' ? 'manual edit' : 'release values'} · ${hlaList.length} HLA-I allele${hlaList.length === 1 ? '' : 's'} selected.`;
    document.getElementById('cov-note').textContent = preset.note || '';
  }

  lastCoverageRows = rows;
  lastCoverageHlas = hlaList;

  document.getElementById('cov-headline').innerHTML = `
    <div>
      <div class="cov-big" style="font-size:15px;">${esc(headlineTitle)}</div>
      <div class="cov-lbl">${esc(headlineSub)}</div>
    </div>
  `;

  const trs = rows.map(r => `<tr>
    <td class="mono"><strong>${r.p}</strong></td>
    <td class="${r.hapPct == null && !panelTargets.length ? 'note-line' : 'mono'}">${esc(r.locusLabel)}</td>
    <td class="mono" style="font-size:11.8px;">${r.hlaPairs.length ? esc(r.hlaPairs.join(' · ')) : '<span class="note-line">No HLA allele selected</span>'}</td>
  </tr>`).join('');

  document.getElementById('cov-chart').innerHTML = `
    <div class="table-wrap">
      <table class="cov-table">
        <thead><tr><th>Group</th><th>Source-locus freq (HPRC)</th><th>Selected HLA-I carrier freq*</th></tr></thead>
        <tbody>${trs}</tbody>
      </table>
    </div>`;
}

function exportCoverage(fmt = 'tsv') {
  if (!lastCoverageRows.length) return;
  const hdr = [
    'target_or_panel', 'source_orf_id', 'release_date', 'release_id', 'manifest_url',
    'input_origin', 'hla_input_origin', 'overall_source_locus_freq_pct',
    'superpopulation', 'source_locus_hprc_freq', 'hla_frequency_type', 'selected_hla_reference_freqs',
  ];
  const rows = lastCoverageRows.map(r => [
    lastCoverageLabel, lastCoverageMeta.sourceOrfId || '', DE_BUILD_DATE, DE_RELEASE_ID, DE_MANIFEST_URL,
    covInputOrigin, covHlaOrigin, lastCoverageMeta.overall || 'Not estimated',
    r.p, r.locusLabel || 'Not estimated',
    'observed_carrier_frequency_1kgp_2504', r.hlaPairs.join('; '),
  ]);
  exportTable(hdr, rows, `DarkEpi_frequencies_${lastCoverageLabel.replace(/[^A-Za-z0-9._-]+/g,'_')}`, fmt);
}

function setDeBackgroundInert(isInert) {
  document.querySelectorAll('header.site-header, main, footer.site-footer').forEach(el => {
    el.inert = Boolean(isInert);
    if (isInert) el.setAttribute('aria-hidden', 'true');
    else el.removeAttribute('aria-hidden');
  });
}

function getDeFocusableElements(container) {
  if (!container) return [];
  const sel = 'a[href], button:not([disabled]), input:not([disabled]):not([type="hidden"]), select:not([disabled]), textarea:not([disabled]), [tabindex]:not([tabindex="-1"]), summary';
  return [...container.querySelectorAll(sel)].filter(el => el.offsetParent !== null && !el.closest('[inert], [hidden], [aria-hidden="true"]'));
}

function openSheet(title, sub, html) {
  const sheet = document.getElementById('sheet');
  if (!sheet.classList.contains('open')) {
    savedScrollY = window.scrollY;
    const ae = document.activeElement;
    if (ae && !sheet.contains(ae)) lastFocusedEl = ae;
  }
  const citeBox = document.getElementById('sheet-cite-box');
  if (citeBox) citeBox.style.display = 'none';
  const titleEl = document.getElementById('sheet-title');
  const bodyEl = document.getElementById('sheet-body');
  const jumpEl = document.getElementById('sheet-jump');
  titleEl.textContent = title;
  document.getElementById('sheet-sub').textContent = sub;
  bodyEl.innerHTML = html;
  bodyEl.scrollTop = 0;

  // Build in-drawer section jump bar (desktop links + mobile select)
  const heads = [...bodyEl.querySelectorAll('.sheet-sec > h4')];
  if (jumpEl) {
    if (heads.length >= 2) {
      const items = heads.map((h, i) => {
        const sid = `de-sec-${i}`;
        h.id = sid;
        return { sid, shortTxt: h.textContent.replace(/\s*\([^)]*\)/g, '').trim() };
      });
      const links = items.map(it => `<a href="#${it.sid}" onclick="event.preventDefault();document.getElementById('${it.sid}')?.scrollIntoView({behavior:'smooth',block:'start'})">${esc(it.shortTxt)}</a>`).join('');
      const opts = items.map(it => `<option value="${esc(it.sid)}">${esc(it.shortTxt)}</option>`).join('');
      jumpEl.innerHTML = `<div class="sheet-jump-links"><span class="jump-lbl">Jump to:</span>${links}</div>
        <label class="sheet-jump-select-wrap"><span class="sr-only">Jump to section</span><select class="sheet-jump-select" aria-label="Jump to section" onchange="if(this.value){document.getElementById(this.value)?.scrollIntoView({behavior:'smooth',block:'start'});this.selectedIndex=0;}"><option value="">Jump to section…</option>${opts}</select></label>`;
      jumpEl.style.display = 'flex';
    } else {
      jumpEl.style.display = 'none';
      jumpEl.innerHTML = '';
    }
  }

  document.getElementById('backdrop').classList.add('open');
  sheet.inert = false;
  sheet.setAttribute('aria-hidden', 'false');
  sheet.classList.add('open');
  setDeBackgroundInert(true);
  requestAnimationFrame(() => titleEl.focus({ preventScroll: true }));
}

function closeSheet(syncUrl = true) {
  const sheet = document.getElementById('sheet');
  const wasOpen = sheet?.classList.contains('open');
  document.getElementById('backdrop').classList.remove('open');
  sheet?.classList.remove('open');
  if (sheet) {
    sheet.inert = true;
    sheet.setAttribute('aria-hidden', 'true');
  }
  setDeBackgroundInert(false);
  const citeBox = document.getElementById('sheet-cite-box');
  if (citeBox) citeBox.style.display = 'none';
  currentSheetEp = null;
  if (wasOpen && syncUrl && activeTabId() === 'find') syncUrlState(false);
  if (wasOpen) {
    window.scrollTo({ top: savedScrollY, behavior: 'instant' });
    if (lastFocusedEl && typeof lastFocusedEl.focus === 'function' && document.contains(lastFocusedEl)) {
      const target = lastFocusedEl;
      lastFocusedEl = null;
      requestAnimationFrame(() => target.focus({ preventScroll: true }));
    }
  }
}

document.addEventListener('keydown', e => {
  const sheet = document.getElementById('sheet');
  if (e.key === 'Escape') {
    if (sheet?.classList.contains('open')) closeSheet();
    else if (document.getElementById('facet-rail')?.classList.contains('mobile-open')) toggleMobileFilters(false);
  } else if (e.key === 'Tab' && sheet?.classList.contains('open')) {
    const focusables = getDeFocusableElements(sheet);
    if (!focusables.length) { e.preventDefault(); return; }
    const first = focusables[0];
    const last = focusables[focusables.length - 1];
    if (e.shiftKey) {
      if (document.activeElement === first || !sheet.contains(document.activeElement) || document.activeElement === document.getElementById('sheet-title')) {
        e.preventDefault();
        last.focus();
      }
    } else if (document.activeElement === last || !sheet.contains(document.activeElement)) {
      e.preventDefault();
      first.focus();
    }
  }
});

init();
