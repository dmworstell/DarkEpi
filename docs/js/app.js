// DarkEpi Client Application — Live Web Worker I=L Swiss-Prot Screener, HPRC x HLA Coverage, Prosit Mirror Plots & CCLE Matcher
const APP = {
  targets: [],
  mirrors: [],
  ccle: null,
  hlaFreqs: null,
  worker: null,
  workerReady: false,
  lastResults: [],
  pendingScreen: null,
};

const DEMOS = {
  linc00520: `VFLKFSRRF\nKLDWAQEYV\nLSRLPSIAF\nFLLPIKPVL`,
  pancancer: `VFLKFSRRF\nKLDWAQEYV\nLSRLPSIAF\nFLLPIKPVL\nSLFAGLFTL\nLGDQSPVLL\nGLFTLTRVK\nSPATLYPSL\nSRLPSLFLL\nFLSSSLMSL\nEATGSGLEW\nRRTPLSVTF\nHTKPLITRY\nSPQMERYQL`,
  rp4_orf: `>RP4-718J7.4_120aa_HPRC_del7_fusion\nMLRAGRRVYRGTHGHFGFEWPKPSSPGSGTMVNVFAHATGESRDTHVQEWLDPEAQAFLSGFFLSSSLMSLSPQGPSHRRLKKKKKKTKPCMGSCENLKPDTAQKTYEATGSGLEWKAE`,
  ervv2: `SPQMERYQL\nRFRETMEEF\nLLGPATVIL\nDEATWLHDF\nSVIGGPSTY\nRLSEIMEEV\nLMSENMWCL\nWLDGVTILL\nIMSELPFAI\nATWNFLLIK`,
};

function esc(s) {
  return String(s ?? '').replace(/[&<>"']/g, m => ({ '&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;' }[m]));
}

function switchTab(tabId) {
  document.querySelectorAll('.nav-tab').forEach(b => b.classList.toggle('active', b.dataset.tab === tabId));
  document.querySelectorAll('.tab-panel').forEach(p => p.classList.toggle('active', p.id === `tab-${tabId}`));
  if (tabId === 'targets') renderTargets();
  if (tabId === 'coverage') recalcCoverage();
  if (tabId === 'mirrors') renderMirrorPlot();
  if (tabId === 'ccle') renderCcleTable();
}

document.querySelectorAll('.nav-tab').forEach(b => b.addEventListener('click', () => switchTab(b.dataset.tab)));

// Boot Web Worker + Load Static JSON Bundles
async function init() {
  // 1. Launch real-time Swiss-Prot + HPA Web Worker immediately
  APP.worker = new Worker('js/sprot_worker.js');
  APP.worker.onmessage = (e) => {
    const msg = e.data;
    const pill = document.getElementById('engine-status');
    if (msg.type === 'READY') {
      APP.workerReady = true;
      pill.classList.add('ready');
      pill.textContent = `Live Engine Ready · ${msg.nProteins.toLocaleString()} Swiss-Prot + ${msg.nHpa.toLocaleString()} HPA genes (${msg.ms} ms)`;
      if (APP.pendingScreen) {
        const p = APP.pendingScreen;
        APP.pendingScreen = null;
        runLiveScreen(p);
      }
    } else if (msg.type === 'RESULTS') {
      APP.lastResults = msg.results;
      document.getElementById('btn-run-screen').disabled = false;
      document.getElementById('btn-run-screen').textContent = 'Run Live I=L Safety Screen';
      document.getElementById('screen-meta').textContent = `Screened ${msg.results.length} unique peptides across 20,429 human proteins in ${msg.elapsedMs} ms`;
      renderScreenSummary();
      renderScreenTable();
    } else if (msg.type === 'ERROR') {
      pill.textContent = `Engine error: ${msg.error}`;
      document.getElementById('btn-run-screen').disabled = false;
    }
  };
  APP.worker.postMessage({ type: 'INIT' });

  // 2. Load curated JSON data
  const [targets, mirrors, ccle, hlaFreqs] = await Promise.all([
    fetch('data/targets.json').then(r => r.json()),
    fetch('data/prosit_mirrors.json').then(r => r.json()),
    fetch('data/ccle_models.json').then(r => r.json()),
    fetch('data/hla_pop_freqs.json').then(r => r.json()),
  ]);
  APP.targets = targets;
  APP.mirrors = mirrors;
  APP.ccle = ccle;
  APP.hlaFreqs = hlaFreqs;

  buildHlaCheckboxes();
  applyCovPreset();
  populateMirrorSelect();
  populateCcleSelect();
  renderTargets();

  // Handle PanDarkDB deep-link handoff: #screener?seq=...&name=...
  const hash = window.location.hash;
  if (hash.includes('seq=')) {
    const qstr = hash.split('?')[1] || '';
    const params = new URLSearchParams(qstr);
    const seq = params.get('seq');
    const nm = params.get('name') || 'PanDarkDB_ORF';
    if (seq) {
      document.getElementById('pep-input').value = `>${nm}\n${seq}`;
      if (APP.workerReady) runLiveScreen();
      else APP.pendingScreen = true;
    }
  } else {
    // Preload LINC00520 demo so reviewers see an instant compelling input
    document.getElementById('pep-input').value = DEMOS.linc00520;
    const tab = hash.replace('#', '').split('?')[0];
    if (tab && document.getElementById(`tab-${tab}`)) switchTab(tab);
  }
}

// TAB 1: LIVE I=L SCREENER
function loadDemo(key) {
  document.getElementById('pep-input').value = DEMOS[key];
  if (APP.workerReady) runLiveScreen();
  else APP.pendingScreen = true;
}

function parsePeptideInput(raw, autoTile) {
  const lines = raw.split(/\r?\n/).map(l => l.trim()).filter(l => l && !l.startsWith('>'));
  const peps = [];
  // Detect FASTA multi-line protein vs per-line peptides
  const hasFastaHeader = raw.includes('>');
  if (hasFastaHeader && autoTile) {
    const seq = lines.join('').toUpperCase().replace(/[^A-Z]/g, '');
    if (seq.length > 14) {
      for (let i = 0; i <= seq.length - 9; i++) peps.push(seq.slice(i, i + 9));
      return peps;
    }
  }
  for (const l of lines) {
    const tok = l.split(/[\s,;|\t]+/)[0].toUpperCase().replace(/[^A-Z]/g, '');
    if (tok.length >= 8 && tok.length <= 14) peps.push(tok);
    else if (tok.length > 14 && autoTile) {
      for (let i = 0; i <= tok.length - 9; i++) peps.push(tok.slice(i, i + 9));
    }
  }
  return peps;
}

function runLiveScreen() {
  if (!APP.workerReady) {
    APP.pendingScreen = true;
    document.getElementById('screen-meta').textContent = 'Waiting for Swiss-Prot index to finish decompressing (~0.5s)...';
    return;
  }
  const raw = document.getElementById('pep-input').value;
  const autoTile = document.getElementById('opt-tile').checked;
  const peps = parsePeptideInput(raw, autoTile);
  if (!peps.length) {
    document.getElementById('screen-meta').textContent = 'Enter at least one 8–14 aa peptide or a protein sequence.';
    return;
  }
  const btn = document.getElementById('btn-run-screen');
  btn.disabled = true;
  btn.textContent = `Scanning ${peps.length} peptides...`;
  APP.worker.postMessage({ type: 'SCREEN', reqId: Date.now(), peptides: peps.slice(0, 400) });
}

function highlightDiff(query, hitPep) {
  const qa = query.replace(/I/g, 'L'), hb = hitPep.replace(/I/g, 'L');
  return [...hitPep].map((ch, i) => qa[i] !== hb[i] ? `<span class="pep-mm">${ch}</span>` : `<span class="pep-eq">${ch}</span>`).join('');
}

function formatHpa(hpa) {
  if (!hpa) return '<span class="muted">Not in HPA scRNA</span>';
  const vit = hpa.v && hpa.v.length ? hpa.v : hpa.t;
  const high = vit.some(([, v]) => v >= 50);
  const str = vit.map(([ct, v]) => `${esc(ct)}: <strong>${v}</strong>`).join(' · ');
  return high ? `<span style="color:var(--red);">${str}</span>` : str;
}

function renderScreenSummary() {
  const r = APP.lastResults;
  const n0 = r.filter(x => x.d_il === 0).length;
  const n1 = r.filter(x => x.d_il === 1).length;
  const n2 = r.filter(x => x.d_il >= 2).length;
  const box = document.getElementById('screen-summary-kpis');
  box.style.display = 'grid';
  box.innerHTML = `
    <div class="kpi"><div class="kpi-label">Total Screened</div><div class="kpi-val">${r.length}</div><div class="kpi-sub">Unique 8–14 aa peptides</div></div>
    <div class="kpi"><div class="kpi-label">Clean (d_IL &ge; 2)</div><div class="kpi-val" style="color:var(--emerald)">${n2}</div><div class="kpi-sub">${(n2/Math.max(1,r.length)*100).toFixed(1)}% pass TCR safety</div></div>
    <div class="kpi"><div class="kpi-label">Caution (d_IL = 1)</div><div class="kpi-val" style="color:var(--amber)">${n1}</div><div class="kpi-sub">1-mismatch self cross-reactivity risk</div></div>
    <div class="kpi"><div class="kpi-label">Exact Self (d_IL = 0)</div><div class="kpi-val" style="color:var(--red)">${n0}</div><div class="kpi-sub">Canonical Swiss-Prot match</div></div>
  `;
}

function renderScreenTable() {
  const filt = document.getElementById('res-filter').value;
  const rows = APP.lastResults.filter(x => {
    if (!filt) return true;
    if (filt === 'SAFE') return x.d_il >= 2;
    return x.status === filt;
  });
  document.getElementById('screen-results-card').style.display = 'block';
  const tb = document.getElementById('screen-tbody');
  tb.innerHTML = rows.map(x => {
    const badge = x.d_il === 0 ? '<span class="badge b-danger">EXACT SELF</span>'
      : (x.d_il === 1 ? '<span class="badge b-caution">CAUTION d_IL=1</span>'
        : `<span class="badge b-safe">SAFE (${x.d_il >= 3 ? 'd_IL ≥ 3' : 'd_IL = ' + x.d_label})</span>`);
    const top = x.hits[0];
    if (!top) {
      return `<tr><td class="mono"><strong>${esc(x.pep)}</strong></td><td>${badge}</td><td class="mono">&ge;3</td><td class="muted">No Swiss-Prot hit &le;2 mm</td><td>—</td><td>—</td><td class="muted">Clean (&ge;3 mm from all 20,429 proteins)</td></tr>`;
    }
    return `<tr>
      <td class="mono"><strong>${esc(x.pep)}</strong></td>
      <td>${badge}</td>
      <td class="mono"><strong>${x.d_label}</strong></td>
      <td class="pep-diff">${highlightDiff(x.pep, top.pep)}</td>
      <td class="mono"><a href="https://www.uniprot.org/uniprotkb/${esc(top.acc)}" target="_blank" rel="noopener">${esc(top.gene)}</a> <span class="muted">(${esc(top.acc)})</span></td>
      <td class="mono">${top.mmPos.length ? 'P' + top.mmPos.join(', P') : 'EXACT'}</td>
      <td style="font-size:12px;">${formatHpa(top.hpa)}</td>
    </tr>`;
  }).join('');
}

function exportScreenTsv() {
  if (!APP.lastResults.length) return;
  const hdr = ['peptide','verdict','min_d_IL','closest_self_pep','self_gene','uniprot_acc','mismatch_positions','hpa_vital_top'];
  const lines = [hdr.join('\t')].concat(APP.lastResults.map(x => {
    const t = x.hits[0];
    const hpaStr = t && t.hpa ? (t.hpa.v.length ? t.hpa.v : t.hpa.t).map(([c,v]) => `${c}:${v}`).join('; ') : '';
    return [x.pep, x.status, x.d_label, t ? t.pep : '', t ? t.gene : '', t ? t.acc : '', t ? t.mmPos.join(',') : '', hpaStr].join('\t');
  }));
  const a = document.createElement('a');
  a.href = URL.createObjectURL(new Blob([lines.join('\n')], { type: 'text/tab-separated-values' }));
  a.download = 'DarkEpi_IL_Safety_Screen.tsv';
  a.click();
}

// TAB 2: CURATED TARGET ATLAS
function renderTargets() {
  const q = (document.getElementById('tg-q')?.value || '').trim().toLowerCase();
  const trk = document.getElementById('tg-track')?.value || '';
  const saf = document.getElementById('tg-safety')?.value || '';
  const rows = APP.targets.filter(t => {
    if (trk && t.track !== trk) return false;
    if (saf && t.safety_verdict !== saf) return false;
    if (q && !`${t.id} ${t.aliases.join(' ')} ${t.cancers} ${t.clinical_highlight} ${t.literature} ${t.safety_notes}`.toLowerCase().includes(q)) return false;
    return true;
  });
  const tb = document.getElementById('targets-tbody');
  tb.innerHTML = '';
  rows.forEach(t => {
    const tr = document.createElement('tr');
    tr.className = 'clickable';
    const sb = t.safety_verdict === 'CLEAN' ? 'b-safe' : (t.safety_verdict === 'GATE' ? 'b-caution' : 'b-danger');
    const tkb = t.track.includes('Radiation') ? 'b-crimson' : (t.track.includes('Aim a') ? 'b-blue' : 'b-slate');
    const peps = t.hero_epitopes.filter(e => e.status === 'SAFE').slice(0, 2).map(e => `<span class="mono" style="font-weight:600;">${e.pep}</span>`).join(', ') || '<span class="muted">—</span>';
    tr.innerHTML = `
      <td><strong>${esc(t.id)}</strong><div class="muted" style="font-size:11.5px;">${esc(t.aliases.join(', '))}</div></td>
      <td><span class="badge ${tkb}">${esc(t.tier)}</span><div class="muted" style="font-size:11.5px;">${esc(t.track)}</div></td>
      <td><strong>${esc(t.cancers)}</strong><div class="muted" style="font-size:12px;">${esc(t.clinical_highlight)}</div></td>
      <td class="mono"><strong>${t.hprc_global}%</strong></td>
      <td class="mono" style="font-size:12px;">GTEx ${t.gtex_som} · RM ${t.roadmap_max}<div class="muted" style="font-size:11px;">Thymus: ${esc(t.thymus_mtec_hi)}</div></td>
      <td><span class="badge ${sb}">${esc(t.safety_verdict)}</span></td>
      <td>${peps}</td>
    `;
    tr.onclick = () => openTargetDrawer(t);
    tb.appendChild(tr);
  });
}

function openTargetDrawer(t) {
  const sb = t.safety_verdict === 'CLEAN' ? 'b-safe' : (t.safety_verdict === 'GATE' ? 'b-caution' : 'b-danger');
  const tcgaHtml = t.tcga_rows && t.tcga_rows.length ? `
    <div style="margin:12px 0;">
      <div class="kv-k" style="margin-bottom:5px;">TCGA Survival &amp; Immune/HLA-I Integrity Audit</div>
      <div class="table-wrap"><table>
        <thead><tr><th>Cohort</th><th>n+/n-</th><th>OS HR (p)</th><th>CD8A ρ</th><th>CD274 ρ</th><th>Med HLA-A</th></tr></thead>
        <tbody>${t.tcga_rows.map(r => `<tr>
          <td class="mono"><strong>${r.cohort}</strong></td>
          <td class="mono">${r.n_pos}/${r.n_neg}</td>
          <td class="mono">${r.HR_pos_vs_neg} (p=${r.logrank_p})</td>
          <td class="mono">${r.spearman.CD8A}</td>
          <td class="mono">${r.spearman.CD274}</td>
          <td class="mono">${r.med_HLAA_in_pos}</td>
        </tr>`).join('')}</tbody>
      </table></div>
    </div>` : '';

  const epHtml = t.hero_epitopes.length ? `
    <div style="margin:12px 0;">
      <div class="kv-k" style="margin-bottom:5px;">Hero Epitopes &amp; I=L TCR Off-Target Audit</div>
      <div class="table-wrap"><table>
        <thead><tr><th>Peptide</th><th>HLA-I (%EL)</th><th>d_IL</th><th>Status</th><th>Closest Self</th></tr></thead>
        <tbody>${t.hero_epitopes.map(e => `<tr>
          <td class="mono"><strong>${e.pep}</strong></td>
          <td class="mono">${esc(e.hla)} (${e.el}%)</td>
          <td class="mono">${e.d_il}</td>
          <td><span class="badge ${e.status==='SAFE'?'b-safe':'b-caution'}">${e.status}</span></td>
          <td style="font-size:12px;">${esc(e.closest)}</td>
        </tr>`).join('')}</tbody>
      </table></div>
      <button class="btn btn-sm btn-primary" style="margin-top:8px;" onclick="sendTargetToScreener('${esc(t.id)}')">Re-Screen All Epitopes Live in Web Worker &rarr;</button>
    </div>` : '';

  openDrawer(`${t.id} (${t.tier})`, `${t.ensg} · Aliases: ${t.aliases.join(', ')}`, `
    <div style="margin-bottom:10px;"><span class="badge ${sb}">${t.safety_verdict}</span> <span class="muted">${esc(t.safety_notes)}</span></div>
    <div class="kv-grid">
      <div class="kv"><div class="kv-k">Primary Cancers</div><div class="kv-v">${esc(t.cancers)}</div></div>
      <div class="kv"><div class="kv-k">ORF &amp; HPRC Coverage</div><div class="kv-v">${esc(t.orf_name)} (${t.hprc_global}%)</div></div>
      <div class="kv"><div class="kv-k">GTEx Som / TCGA Norm / Roadmap</div><div class="kv-v">${t.gtex_som} / ${t.tcga_norm_p90} / ${t.roadmap_max}</div></div>
      <div class="kv"><div class="kv-k">Postnatal Thymus mTEC_hi</div><div class="kv-v">${esc(t.thymus_mtec_hi)}</div></div>
    </div>
    <div class="kv" style="margin-bottom:8px;"><div class="kv-k">Ribo-seq &amp; Translation Proof</div><div class="kv-v" style="font-weight:400;">${esc(t.ribo_evidence)}</div></div>
    <div class="kv" style="margin-bottom:8px;"><div class="kv-k">HLA-I Mass Spectrometry Proof</div><div class="kv-v" style="font-weight:400;">${esc(t.ms_evidence)}</div></div>
    <div class="kv" style="margin-bottom:8px;"><div class="kv-k">Published Literature (Alias-Audited)</div><div class="kv-v" style="font-weight:400;">${esc(t.literature)}</div></div>
    <div class="kv" style="margin-bottom:8px;"><div class="kv-k">Ready CCLE / Wet-Lab Models</div><div class="kv-v" style="font-weight:400;">${esc(t.ccle_top.join(' · '))}</div></div>
    ${epHtml}
    ${tcgaHtml}
  `);
}

function sendTargetToScreener(tid) {
  const t = APP.targets.find(x => x.id === tid);
  if (!t) return;
  closeDrawer();
  document.getElementById('pep-input').value = t.hero_epitopes.map(e => e.pep).join('\n');
  switchTab('screener');
  runLiveScreen();
}

// TAB 3: HPRC x HLA-I COVERAGE CALCULATOR
function buildHlaCheckboxes() {
  const alleles = Object.keys(APP.hlaFreqs.alleles);
  document.getElementById('hla-checkboxes').innerHTML = alleles.map(al => `
    <label class="hla-opt"><input type="checkbox" class="cov-hla" value="${al}" checked onchange="recalcCoverage()" /> ${al}</label>
  `).join('');
}

const COV_PRESETS = {
  rp11_297: { afr:100, amr:100, eas:100, eur:100, sas:100, hlas:['HLA-A*02:01','HLA-A*03:01','HLA-A*11:01','HLA-A*24:02','HLA-B*07:02','HLA-B*08:01','HLA-B*15:01','HLA-B*35:01','HLA-B*40:01','HLA-C*07:02'], note:'Pan-human invariant 42 aa ORF: zero equity loss across populations (~91% global eligibility).' },
  ervv2: { afr:100, amr:100, eas:100, eur:100, sas:100, hlas:['HLA-A*02:01','HLA-A*01:01','HLA-A*03:01','HLA-A*11:01','HLA-A*24:02','HLA-B*07:02','HLA-B*08:01','HLA-B*15:01','HLA-B*35:01','HLA-B*40:01','HLA-B*44:02','HLA-C*07:02'], note:'535 aa radiation-triggered envelope ORF: 100% intact across all 462 haplotypes, covering >94% globally.' },
  rp4_120: { afr:5.0, amr:5.7, eas:7.8, eur:20.0, sas:4.2, hlas:['HLA-A*02:01','HLA-A*01:01','HLA-A*03:01','HLA-A*11:01','HLA-A*24:02','HLA-B*07:02','HLA-B*08:01','HLA-B*15:01','HLA-B*35:01','HLA-B*40:01','HLA-B*44:02','HLA-C*07:02'], note:'Non-reference -7 bp 120 aa fusion: invisible on GRCh38, carried by ~36% of diploid European patients with 12/12 HLA allele coverage.' },
  rp4_566: { afr:74.3, amr:26.1, eas:36.3, eur:15.0, sas:27.8, hlas:['HLA-A*02:01','HLA-A*03:01','HLA-A*24:02','HLA-B*07:02','HLA-B*35:01','HLA-C*07:02'], note:'African-enriched non-reference 102 aa AML ORF: ~93% diploid carrier rate in AFR vs ~28% in EUR.' },
  linc1531_broken: { afr:56.0, amr:78.0, eas:92.0, eur:84.0, sas:86.0, hlas:['HLA-A*02:01','HLA-A*03:01','HLA-A*11:01','HLA-A*24:02','HLA-B*07:02','HLA-B*35:01','HLA-C*07:02'], note:'Cautionary equity example: targeting LINC01531 113 aa instead of its 100%-intact sister 94 aa ORF silently drops African patient coverage.' },
  linc00520: { afr:100, amr:100, eas:100, eur:100, sas:100, hlas:['HLA-A*02:01','HLA-A*24:02','HLA-C*07:02'], note:'Safest LINC00520 48 aa epitopes (VFLKFSRRF + KLDWAQEYV, both d_IL=3): 100% HPRC invariant, covering ~71% globally.' },
};

function applyCovPreset() {
  const p = COV_PRESETS[document.getElementById('cov-preset').value];
  if (!p) return;
  ['afr','amr','eas','eur','sas'].forEach(k => document.getElementById(`cov-${k}`).value = p[k]);
  document.querySelectorAll('.cov-hla').forEach(cb => cb.checked = p.hlas.includes(cb.value));
  document.getElementById('cov-note').textContent = p.note;
  recalcCoverage();
}

function recalcCoverage() {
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
  const colors = { AFR:'#e69f00', AMR:'#d55e00', EAS:'#009e73', EUR:'#0072b2', SAS:'#cc79a7', Global:'#1e293b' };

  function hlaCov(pop) {
    let miss = 1.0;
    for (const al of selHlas) miss *= (1.0 - (freqs[al][pop] || 0));
    return (1.0 - miss) * 100;
  }

  const rows = pops.map(p => {
    const naive = hlaCov(p);
    const dipCarrier = 1 - Math.pow(1 - Math.min(1, Math.max(0, hprcMap[p])), 2);
    const adj = naive * dipCarrier;
    return { p, naive, adj, dipCarrier: dipCarrier * 100 };
  });
  const gNaive = hlaCov('Global');
  const gAdj = rows.reduce((a, r) => a + r.adj, 0) / rows.length;
  const maxGap = Math.max(...rows.map(r => r.adj)) - Math.min(...rows.map(r => r.adj));

  document.getElementById('cov-kpis').innerHTML = `
    <div class="kpi"><div class="kpi-label">Ref-Naive HLA Cov</div><div class="kpi-val">${gNaive.toFixed(1)}%</div><div class="kpi-sub">${selHlas.length}/12 HLA alleles</div></div>
    <div class="kpi"><div class="kpi-label">True HPRC-Adj Cov</div><div class="kpi-val" style="color:var(--crimson)">${gAdj.toFixed(1)}%</div><div class="kpi-sub">Diploid HPRC × HLA-I</div></div>
    <div class="kpi"><div class="kpi-label">Ancestry Disparity</div><div class="kpi-val">${maxGap.toFixed(1)}%</div><div class="kpi-sub">Max–Min across 5 superpops</div></div>
  `;

  const svgRows = rows.map((r, i) => {
    const y = 24 + i * 36;
    const wn = (r.naive / 100) * 320;
    const wa = (r.adj / 100) * 320;
    return `
      <text x="0" y="${y + 12}" font-size="11.5" font-weight="700" font-family="monospace" fill="#334155">${r.p}</text>
      <rect x="44" y="${y}" width="320" height="10" rx="2" fill="#f1f5f9"/>
      <rect x="44" y="${y}" width="${wn.toFixed(1)}" height="10" rx="2" fill="#cbd5e1"/>
      <rect x="44" y="${y + 12}" width="320" height="12" rx="2" fill="#f1f5f9"/>
      <rect x="44" y="${y + 12}" width="${wa.toFixed(1)}" height="12" rx="2" fill="${colors[r.p]}"/>
      <text x="372" y="${y + 10}" font-size="10.5" font-family="monospace" fill="#64748b">Naive ${r.naive.toFixed(1)}%</text>
      <text x="372" y="${y + 23}" font-size="11" font-weight="700" font-family="monospace" fill="#0f172a">True  ${r.adj.toFixed(1)}%</text>
    `;
  }).join('');

  document.getElementById('cov-chart').innerHTML = `
    <svg viewBox="0 0 520 212" width="100%" style="display:block;">
      <text x="44" y="13" font-size="10.5" fill="#64748b">Gray = Ref-Naive HLA Coverage · Color = True HPRC × HLA-I Eligibility</text>
      ${svgRows}
    </svg>`;
}

// TAB 4: PROSIT 2020 HCD MS2 MIRROR PLOTS
function populateMirrorSelect() {
  const sel = document.getElementById('mirror-select');
  sel.innerHTML = APP.mirrors.map((m, i) => `<option value="${i}">${m.pep} (z=${m.chg}+, cos=${m.cos.toFixed(4)}) — ${m.label}</option>`).join('');
  renderMirrorPlot();
}

function renderMirrorPlot() {
  const idx = parseInt(document.getElementById('mirror-select').value, 10) || 0;
  const m = APP.mirrors[idx];
  if (!m) return;
  const tagCls = m.tag === 'DARK_HIT' ? 'b-safe' : (m.tag === 'RUNNERUP' ? 'b-caution' : 'b-blue');
  document.getElementById('mirror-badges').innerHTML = `
    <span class="badge ${tagCls}">${m.tag}</span>
    <span class="badge b-slate">Cosine = ${m.cos.toFixed(4)}</span>
    <span class="badge b-slate">Spectral Angle = ${m.sa.toFixed(4)}</span>
    <span class="badge b-slate">Matched = ${m.matched}</span>
    <span class="badge b-slate">NCE = ${m.nce}</span>
  `;

  const allMz = m.obs.map(p => p[0]).concat(m.pred.map(p => p[0]));
  const minMz = Math.max(80, Math.floor((Math.min(...allMz) - 40) / 50) * 50);
  const maxMz = Math.ceil((Math.max(...allMz) + 40) / 50) * 50;
  const W = 820, H = 336, padL = 54, padR = 24, midY = 155, scaleY = 116;
  const xOf = mz => padL + ((mz - minMz) / Math.max(1, maxMz - minMz)) * (W - padL - padR);

  // Observed peaks (UP)
  const obsLines = m.obs.map(([mz, inten]) => {
    const x = xOf(mz), y = midY - inten * scaleY;
    const isHit = m.pred.some(p => Math.abs(p[0] - mz) <= 0.03);
    const col = isHit ? '#0d9488' : '#94a3b8';
    const sw = isHit ? 2.2 : 1.1;
    return `<line x1="${x.toFixed(1)}" y1="${midY}" x2="${x.toFixed(1)}" y2="${y.toFixed(1)}" stroke="${col}" stroke-width="${sw}"><title>Observed m/z ${mz}: rel ${(inten*100).toFixed(1)}%</title></line>`;
  }).join('');

  // Predicted Prosit peaks (DOWN) + collision-staggered labels for top predicted ions
  const topPred = [...m.pred].sort((a,b) => b[1] - a[1]).slice(0, 8);
  const topSet = new Set(topPred.map(p => p[2]));
  let lastLblX = -999, lastLblY = -999;
  const predLines = m.pred.map(([mz, inten, ann, matched]) => {
    const x = xOf(mz), y = midY + inten * scaleY;
    const col = matched ? '#be123c' : '#cbd5e1';
    let lbl = '';
    if (topSet.has(ann)) {
      let ly = y + 12;
      if (Math.abs(x - lastLblX) < 38 && Math.abs(ly - lastLblY) < 12) ly += 11;
      lastLblX = x; lastLblY = ly;
      lbl = `<text x="${x.toFixed(1)}" y="${ly.toFixed(1)}" text-anchor="middle" font-size="9.5" font-weight="700" font-family="monospace" fill="${matched?'#be123c':'#64748b'}">${ann}</text>`;
    }
    return `<line x1="${x.toFixed(1)}" y1="${midY}" x2="${x.toFixed(1)}" y2="${y.toFixed(1)}" stroke="${col}" stroke-width="${matched?2.2:1.2}"><title>Prosit ${ann} (${mz}): ${(inten*100).toFixed(1)}% (${matched?'MATCHED':'unmatched'})</title></line>${lbl}`;
  }).join('');

  // X ticks
  const ticks = [];
  for (let mz = minMz; mz <= maxMz; mz += 100) {
    const x = xOf(mz);
    ticks.push(`<line x1="${x.toFixed(1)}" y1="${midY-3}" x2="${x.toFixed(1)}" y2="${midY+3}" stroke="#475569"/><text x="${x.toFixed(1)}" y="${H-20}" text-anchor="middle" font-size="10.5" font-family="monospace" fill="#64748b">${mz}</text>`);
  }

  document.getElementById('mirror-svg-box').innerHTML = `
    <svg viewBox="0 0 ${W} ${H}" width="100%" style="display:block;">
      <text x="${padL}" y="18" font-size="12" font-weight="700" fill="#0d9488">&uarr; Observed Orbitrap MS2 (Matched ions in Teal, background in Gray)</text>
      <text x="${padL}" y="${H-36}" font-size="12" font-weight="700" fill="#be123c">&darr; Prosit 2020 HCD Prediction (Matched ions in Crimson)</text>
      <line x1="${padL}" y1="${midY}" x2="${W-padR}" y2="${midY}" stroke="#334155" stroke-width="1.2"/>
      <text x="10" y="45" font-size="10" font-family="monospace" fill="#64748b">100%</text>
      <text x="18" y="${midY+3}" font-size="10" font-family="monospace" fill="#64748b">0%</text>
      <text x="10" y="275" font-size="10" font-family="monospace" fill="#64748b">100%</text>
      ${obsLines}
      ${predLines}
      ${ticks.join('')}
      <text x="${W/2}" y="${H-4}" text-anchor="middle" font-size="10.5" fill="#334155" font-weight="600">Fragment m/z</text>
    </svg>`;
  document.getElementById('mirror-details').innerHTML = `<strong>${esc(m.label)}</strong> · Peptide: <code style="font-weight:700;">${esc(m.pep)}</code> (z=${m.chg}+) · Matched <strong>${m.matched}</strong> Prosit ions within 0.025 Da.`;
}

// TAB 5: CCLE MODEL & 4-DIGIT HLA MATCHER
function populateCcleSelect() {
  const sel = document.getElementById('ccle-orf');
  Object.keys(APP.ccle.epitope_matrix).forEach(k => {
    const o = document.createElement('option');
    o.value = k; o.textContent = k;
    sel.appendChild(o);
  });
}

function renderCcleTable() {
  const orfF = document.getElementById('ccle-orf').value;
  const hlaQ = document.getElementById('ccle-hla-q').value.trim().toUpperCase();
  const cellQ = document.getElementById('ccle-cell-q').value.trim().toUpperCase();
  const verA = document.getElementById('ccle-verified-a').checked;

  const rows = [];
  for (const [orf, cellMap] of Object.entries(APP.ccle.epitope_matrix)) {
    if (orfF && orf !== orfF) continue;
    for (const [cell, info] of Object.entries(cellMap)) {
      const allelesStr = info.alleles.join(', ');
      if (hlaQ && !allelesStr.toUpperCase().includes(hlaQ)) continue;
      if (cellQ && !cell.toUpperCase().includes(cellQ)) continue;
      const gtObj = APP.ccle.aim_a_genotypes[cell];
      let gtSummary = '—';
      if (gtObj && gtObj.loci) {
        gtSummary = Object.entries(gtObj.loci).map(([k, v]) => `${k.split('_').slice(-1)[0]}: ${v.gt}`).join('; ');
      }
      if (verA && gtSummary === '—') continue;
      rows.push({ orf, cell, allelesStr, gtSummary, n_sb: info.n_sb, top3: info.top3 });
    }
  }
  document.getElementById('ccle-count').textContent = `${rows.length} matched CCLE target–HLA pairs`;
  const tb = document.getElementById('ccle-tbody');
  tb.innerHTML = rows.map(r => {
    const gtBadge = r.gtSummary.includes('VERIFIED') || r.gtSummary.includes('Aim-a') ? 'b-safe'
      : (r.gtSummary.includes('HOM_REF') ? 'b-blue' : 'b-slate');
    const peps = r.top3.map(([el, al, pep]) => `<span class="mono"><strong>${pep}</strong> <span class="muted">(${al.replace('HLA-','')} ${el}%)</span></span>`).join('<br/>');
    return `<tr>
      <td class="mono"><strong>${esc(r.orf)}</strong></td>
      <td class="mono"><strong>${esc(r.cell)}</strong></td>
      <td class="mono" style="font-size:11.5px;">${esc(r.allelesStr.replace(/HLA-/g,''))}</td>
      <td>${r.gtSummary === '—' ? '<span class="muted">Aim (b) conserved</span>' : `<span class="badge ${gtBadge}" style="white-space:normal;text-align:left;">${esc(r.gtSummary)}</span>`}</td>
      <td class="mono"><strong>${r.n_sb}</strong></td>
      <td>${peps}</td>
    </tr>`;
  }).join('');
}

function openDrawer(title, sub, html) {
  document.getElementById('drawer-title').textContent = title;
  document.getElementById('drawer-sub').textContent = sub;
  document.getElementById('drawer-body').innerHTML = html;
  document.getElementById('drawer-backdrop').classList.add('open');
  document.getElementById('detail-drawer').classList.add('open');
}
function closeDrawer() {
  document.getElementById('drawer-backdrop').classList.remove('open');
  document.getElementById('detail-drawer').classList.remove('open');
}
document.addEventListener('keydown', e => { if (e.key === 'Escape') closeDrawer(); });

init();
