// DarkEpi — Clean Academic Interface
const APP = {
  targets: [], mirrors: [], ccle: null, hlaFreqs: null,
  worker: null, workerReady: false, lastResults: [], pendingScreen: false,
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

function switchTab(id) {
  document.querySelectorAll('.nav-btn').forEach(b => b.classList.toggle('active', b.dataset.tab === id));
  document.querySelectorAll('.tab-panel').forEach(p => p.classList.toggle('active', p.id === `tab-${id}`));
  if (!window.location.hash.includes('seq=')) window.location.hash = id;
  if (id === 'targets') renderTargets();
  if (id === 'coverage') { recalcCoverage(); renderCcleTable(); }
  if (id === 'spectra') renderMirrorPlot();
}
document.querySelectorAll('.nav-btn').forEach(b => b.addEventListener('click', () => switchTab(b.dataset.tab)));

async function init() {
  APP.worker = new Worker('js/sprot_worker.js');
  APP.worker.onmessage = (e) => {
    const msg = e.data;
    const status = document.getElementById('engine-status');
    if (msg.type === 'READY') {
      APP.workerReady = true;
      status.className = 'engine-line ready';
      status.textContent = `Ready · ${msg.nProteins.toLocaleString()} Swiss-Prot proteins + ${msg.nHpa.toLocaleString()} HPA genes indexed in ${msg.ms} ms`;
      if (APP.pendingScreen) { APP.pendingScreen = false; runLiveScreen(); }
    } else if (msg.type === 'RESULTS') {
      APP.lastResults = msg.results;
      const btn = document.getElementById('btn-run-screen');
      btn.disabled = false;
      btn.textContent = 'Run I=L screen';
      document.getElementById('screen-meta').textContent = `Screened ${msg.results.length} peptides in ${msg.elapsedMs} ms`;
      renderScreenSummary();
      renderScreenTable();
    } else if (msg.type === 'ERROR') {
      status.className = 'engine-line error';
      status.textContent = `Worker error: ${msg.error}`;
      document.getElementById('btn-run-screen').disabled = false;
    }
  };
  APP.worker.postMessage({ type: 'INIT' });

  const [targets, mirrors, ccle, hlaFreqs] = await Promise.all([
    fetch('data/targets.json').then(r => r.json()),
    fetch('data/prosit_mirrors.json').then(r => r.json()),
    fetch('data/ccle_models.json').then(r => r.json()),
    fetch('data/hla_pop_freqs.json').then(r => r.json()),
  ]);
  Object.assign(APP, { targets, mirrors, ccle, hlaFreqs });

  buildHlaCheckboxes();
  applyCovPreset();
  populateMirrorSelect();
  populateCcleSelect();
  renderTargets();

  const hash = window.location.hash;
  if (hash.includes('seq=')) {
    const params = new URLSearchParams(hash.split('?')[1] || '');
    const seq = params.get('seq');
    const nm = params.get('name') || 'PanDarkDB_ORF';
    if (seq) {
      document.getElementById('pep-input').value = `>${nm}\n${seq}`;
      if (APP.workerReady) runLiveScreen();
      else APP.pendingScreen = true;
    }
  } else {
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
  if (raw.includes('>') && autoTile) {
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
    document.getElementById('screen-meta').textContent = 'Waiting for Swiss-Prot index...';
    return;
  }
  const peps = parsePeptideInput(document.getElementById('pep-input').value, document.getElementById('opt-tile').checked);
  if (!peps.length) {
    document.getElementById('screen-meta').textContent = 'Enter at least one 8–14 aa peptide or protein sequence.';
    return;
  }
  const btn = document.getElementById('btn-run-screen');
  btn.disabled = true;
  btn.textContent = `Scanning ${peps.length}...`;
  APP.worker.postMessage({ type: 'SCREEN', reqId: Date.now(), peptides: peps.slice(0, 400) });
}

function highlightDiff(query, hitPep) {
  const qa = query.replace(/I/g, 'L'), hb = hitPep.replace(/I/g, 'L');
  return [...hitPep].map((ch, i) => qa[i] !== hb[i] ? `<span class="pep-mm">${ch}</span>` : ch).join('');
}

function formatHpa(hpa) {
  if (!hpa) return '<span class="sec-note">Not in HPA scRNA</span>';
  const vit = hpa.v && hpa.v.length ? hpa.v : hpa.t;
  const high = vit.some(([, v]) => v >= 50);
  const str = vit.map(([ct, v]) => `${esc(ct)}: ${v}`).join(' · ');
  return high ? `<span style="color:var(--danger);font-weight:500;">${str}</span>` : str;
}

function renderScreenSummary() {
  const r = APP.lastResults;
  const n0 = r.filter(x => x.d_il === 0).length;
  const n1 = r.filter(x => x.d_il === 1).length;
  const n2 = r.filter(x => x.d_il >= 2).length;
  const box = document.getElementById('screen-summary');
  box.style.display = 'flex';
  box.innerHTML = `
    <div class="stat-item"><div class="stat-num">${r.length}</div><div class="stat-lbl">Unique peptides screened</div></div>
    <div class="stat-item"><div class="stat-num" style="color:var(--ok)">${n2}</div><div class="stat-lbl">Clean (d_IL &ge; 2)</div></div>
    <div class="stat-item"><div class="stat-num" style="color:var(--warn)">${n1}</div><div class="stat-lbl">Caution (d_IL = 1)</div></div>
    <div class="stat-item"><div class="stat-num" style="color:var(--danger)">${n0}</div><div class="stat-lbl">Exact self (d_IL = 0)</div></div>
  `;
}

function renderScreenTable() {
  const filt = document.getElementById('res-filter').value;
  const rows = APP.lastResults.filter(x => !filt ? true : (filt === 'SAFE' ? x.d_il >= 2 : x.status === filt));
  document.getElementById('screen-results').style.display = 'block';
  document.getElementById('screen-tbody').innerHTML = rows.map(x => {
    const verdict = x.d_il === 0
      ? '<span class="tag-danger">Self (d_IL = 0)</span>'
      : (x.d_il === 1
        ? '<span class="tag-warn">Caution (d_IL = 1)</span>'
        : `<span class="tag-ok">Clean (${x.d_il >= 3 ? 'd_IL ≥ 3' : 'd_IL = 2'})</span>`);
    const top = x.hits[0];
    if (!top) {
      return `<tr><td class="mono"><strong>${esc(x.pep)}</strong></td><td>${verdict}</td><td class="num">&ge;3</td><td class="sec-note">No match &le;2 mm</td><td>—</td><td>—</td><td class="sec-note">—</td></tr>`;
    }
    return `<tr>
      <td class="mono"><strong>${esc(x.pep)}</strong></td>
      <td>${verdict}</td>
      <td class="num">${esc(x.d_label)}</td>
      <td class="pep-diff">${highlightDiff(x.pep, top.pep)}</td>
      <td class="mono"><a href="https://www.uniprot.org/uniprotkb/${esc(top.acc)}" target="_blank" rel="noopener">${esc(top.gene)}</a> <span class="sec-note">${esc(top.acc)}</span></td>
      <td class="mono">${top.mmPos.length ? 'P' + top.mmPos.join(', P') : 'Exact'}</td>
      <td style="font-size:12.5px;">${formatHpa(top.hpa)}</td>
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
  a.download = 'DarkEpi_IL_Screen.tsv';
  a.click();
}

// TAB 2: CURATED TARGETS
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
    tr.className = 'row-click';
    const sCls = t.safety_verdict === 'CLEAN' ? 'tag-ok' : (t.safety_verdict === 'GATE' ? 'tag-warn' : 'tag-danger');
    const sLbl = t.safety_verdict === 'CLEAN' ? 'Clean' : (t.safety_verdict === 'GATE' ? 'Check normal' : 'Excluded');
    const peps = t.hero_epitopes.filter(e => e.status === 'SAFE').slice(0, 2).map(e => `<span class="mono">${e.pep}</span>`).join(', ') || '—';
    tr.innerHTML = `
      <td><strong>${esc(t.id)}</strong><span class="subtext">${esc(t.aliases.join(', '))}</span></td>
      <td>${esc(t.tier)}<span class="subtext">${esc(t.track)}</span></td>
      <td>${esc(t.cancers)}<span class="subtext">${esc(t.clinical_highlight)}</span></td>
      <td class="num">${t.hprc_global}%</td>
      <td class="mono" style="font-size:12px;">GTEx ${t.gtex_som} · RM ${t.roadmap_max}<span class="subtext">Thymus: ${esc(t.thymus_mtec_hi)}</span></td>
      <td><span class="${sCls}">${sLbl}</span></td>
      <td>${peps}</td>
    `;
    tr.onclick = () => openTargetSheet(t);
    tb.appendChild(tr);
  });
}

function openTargetSheet(t) {
  const tcgaHtml = t.tcga_rows && t.tcga_rows.length ? `
    <div style="margin:16px 0;">
      <div class="sec-note" style="font-weight:600;color:var(--ink);margin-bottom:6px;">TCGA survival &amp; immune integrity</div>
      <div class="table-wrap"><table>
        <thead><tr><th>Cohort</th><th class="num">n+/n-</th><th class="num">OS HR (p)</th><th class="num">CD8A &rho;</th><th class="num">HLA-A</th></tr></thead>
        <tbody>${t.tcga_rows.map(r => `<tr>
          <td class="mono">${r.cohort}</td><td class="num">${r.n_pos}/${r.n_neg}</td>
          <td class="num">${r.HR_pos_vs_neg} (${r.logrank_p})</td><td class="num">${r.spearman.CD8A}</td><td class="num">${r.med_HLAA_in_pos}</td>
        </tr>`).join('')}</tbody>
      </table></div>
    </div>` : '';

  const epHtml = t.hero_epitopes.length ? `
    <div style="margin:16px 0;">
      <div class="sec-note" style="font-weight:600;color:var(--ink);margin-bottom:6px;">Candidate epitopes &amp; I=L distance</div>
      <div class="table-wrap"><table>
        <thead><tr><th>Peptide</th><th>HLA-I (%EL)</th><th class="num">d_IL</th><th>Closest Self</th></tr></thead>
        <tbody>${t.hero_epitopes.map(e => `<tr>
          <td class="mono"><strong>${e.pep}</strong></td>
          <td class="mono">${esc(e.hla)} (${e.el}%)</td>
          <td class="num ${e.status==='SAFE'?'tag-ok':'tag-warn'}">${e.d_il}</td>
          <td style="font-size:12px;">${esc(e.closest)}</td>
        </tr>`).join('')}</tbody>
      </table></div>
      <button class="btn btn-primary btn-sm" style="margin-top:10px;" onclick="sendTargetToScreener('${esc(t.id)}')">Screen epitopes in worker</button>
    </div>` : '';

  openSheet(`${t.id} (${t.tier})`, `${t.ensg} · ${t.aliases.join(', ')}`, `
    <dl class="meta-list">
      <dt>Safety status</dt><dd><strong>${esc(t.safety_verdict)}</strong> — ${esc(t.safety_notes)}</dd>
      <dt>Cancers</dt><dd>${esc(t.cancers)}</dd>
      <dt>ORF &amp; HPRC</dt><dd>${esc(t.orf_name)} (${t.hprc_global}%)</dd>
      <dt>Normal ceilings</dt><dd class="mono">GTEx ${t.gtex_som} · TCGA norm ${t.tcga_norm_p90} · Roadmap ${t.roadmap_max}</dd>
      <dt>Thymus mTEC</dt><dd>${esc(t.thymus_mtec_hi)}</dd>
      <dt>Translation</dt><dd>${esc(t.ribo_evidence)}</dd>
      <dt>HLA-I MS</dt><dd>${esc(t.ms_evidence)}</dd>
      <dt>Literature</dt><dd>${esc(t.literature)}</dd>
      <dt>Cell lines</dt><dd>${esc(t.ccle_top.join(' · '))}</dd>
    </dl>
    ${epHtml}
    ${tcgaHtml}
  `);
}

function sendTargetToScreener(tid) {
  const t = APP.targets.find(x => x.id === tid);
  if (!t) return;
  closeSheet();
  document.getElementById('pep-input').value = t.hero_epitopes.map(e => e.pep).join('\n');
  switchTab('screener');
  runLiveScreen();
}

// TAB 3: HPRC x HLA-I COVERAGE & CCLE MODELS
function buildHlaCheckboxes() {
  const alleles = Object.keys(APP.hlaFreqs.alleles);
  document.getElementById('hla-checkboxes').innerHTML = alleles.map(al => `
    <label class="hla-opt"><input type="checkbox" class="cov-hla" value="${al}" checked onchange="recalcCoverage()" /> ${al.replace('HLA-','')}</label>
  `).join('');
}

const COV_PRESETS = {
  rp11_297: { afr:100, amr:100, eas:100, eur:100, sas:100, hlas:['HLA-A*02:01','HLA-A*03:01','HLA-A*11:01','HLA-A*24:02','HLA-B*07:02','HLA-B*08:01','HLA-B*15:01','HLA-B*35:01','HLA-B*40:01','HLA-C*07:02'], note:'Invariant 42 aa ORF across all 462 haplotypes (~91% global eligibility).' },
  ervv2: { afr:100, amr:100, eas:100, eur:100, sas:100, hlas:['HLA-A*02:01','HLA-A*01:01','HLA-A*03:01','HLA-A*11:01','HLA-A*24:02','HLA-B*07:02','HLA-B*08:01','HLA-B*15:01','HLA-B*35:01','HLA-B*40:01','HLA-B*44:02','HLA-C*07:02'], note:'535 aa radiation-induced envelope ORF: 100% intact across all 462 haplotypes.' },
  rp4_120: { afr:5.0, amr:5.7, eas:7.8, eur:20.0, sas:4.2, hlas:['HLA-A*02:01','HLA-A*01:01','HLA-A*03:01','HLA-A*11:01','HLA-A*24:02','HLA-B*07:02','HLA-B*08:01','HLA-B*15:01','HLA-B*35:01','HLA-B*40:01','HLA-B*44:02','HLA-C*07:02'], note:'Non-reference 7 bp deletion fusion absent from GRCh38; ~36% diploid carrier rate in EUR.' },
  rp4_566: { afr:74.3, amr:26.1, eas:36.3, eur:15.0, sas:27.8, hlas:['HLA-A*02:01','HLA-A*03:01','HLA-A*24:02','HLA-B*07:02','HLA-B*35:01','HLA-C*07:02'], note:'African-enriched non-reference 102 aa AML ORF: ~93% diploid carrier rate in AFR vs. ~28% in EUR.' },
  linc1531_broken: { afr:56.0, amr:78.0, eas:92.0, eur:84.0, sas:86.0, hlas:['HLA-A*02:01','HLA-A*03:01','HLA-A*11:01','HLA-A*24:02','HLA-B*07:02','HLA-B*35:01','HLA-C*07:02'], note:'Targeting the polymorphic 113 aa ORF reduces AFR coverage; the 94 aa sister ORF is 100% intact.' },
  linc00520: { afr:100, amr:100, eas:100, eur:100, sas:100, hlas:['HLA-A*02:01','HLA-A*24:02','HLA-C*07:02'], note:'Two d_IL = 3 epitopes from LINC00520 48 aa (VFLKFSRRF + KLDWAQEYV); ~71% global HLA-I coverage.' },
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
  const hlaCov = pop => {
    let miss = 1.0;
    for (const al of selHlas) miss *= (1.0 - (freqs[al][pop] || 0));
    return (1.0 - miss) * 100;
  };

  const rows = pops.map(p => {
    const naive = hlaCov(p);
    const dip = 1 - Math.pow(1 - Math.min(1, Math.max(0, hprcMap[p])), 2);
    return { p, naive, adj: naive * dip };
  });
  const gNaive = hlaCov('Global');
  const gAdj = rows.reduce((a, r) => a + r.adj, 0) / rows.length;
  const maxGap = Math.max(...rows.map(r => r.adj)) - Math.min(...rows.map(r => r.adj));

  document.getElementById('cov-summary').innerHTML = `
    <div class="stat-item"><div class="stat-num">${gNaive.toFixed(1)}%</div><div class="stat-lbl">Ref-naive HLA (${selHlas.length}/12)</div></div>
    <div class="stat-item"><div class="stat-num" style="color:var(--accent)">${gAdj.toFixed(1)}%</div><div class="stat-lbl">HPRC-adjusted</div></div>
    <div class="stat-item"><div class="stat-num">${maxGap.toFixed(1)}%</div><div class="stat-lbl">Max–min gap</div></div>
  `;

  const svgRows = rows.map((r, i) => {
    const y = 26 + i * 34;
    const wn = (r.naive / 100) * 320, wa = (r.adj / 100) * 320;
    return `
      <text x="0" y="${y + 13}" font-size="11.5" font-weight="600" font-family="ui-monospace,monospace" fill="#374151">${r.p}</text>
      <rect x="42" y="${y}" width="320" height="8" fill="#f3f4f6"/>
      <rect x="42" y="${y}" width="${wn.toFixed(1)}" height="8" fill="#9ca3af"/>
      <rect x="42" y="${y + 10}" width="320" height="10" fill="#f3f4f6"/>
      <rect x="42" y="${y + 10}" width="${wa.toFixed(1)}" height="10" fill="#881337"/>
      <text x="372" y="${y + 8}" font-size="10.5" font-family="ui-monospace,monospace" fill="#6b7280">${r.naive.toFixed(1)}%</text>
      <text x="372" y="${y + 20}" font-size="11" font-weight="600" font-family="ui-monospace,monospace" fill="#111827">${r.adj.toFixed(1)}%</text>
    `;
  }).join('');

  document.getElementById('cov-chart').innerHTML = `
    <svg viewBox="0 0 430 202" width="100%" style="display:block;">
      <text x="42" y="13" font-size="10.5" fill="#6b7280">Gray = reference-naive HLA · Burgundy = HPRC-adjusted</text>
      ${svgRows}
    </svg>`;
}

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
      let gtSummary = '';
      if (gtObj && gtObj.loci) {
        gtSummary = Object.entries(gtObj.loci).map(([k, v]) => `${k.split('_').slice(-1)[0]}: ${v.gt}`).join('; ');
      }
      if (verA && !gtSummary) continue;
      rows.push({ orf, cell, allelesStr, gtSummary, n_sb: info.n_sb, top3: info.top3 });
    }
  }
  document.getElementById('ccle-count').textContent = `${rows.length} matched target–cell line pairs`;
  document.getElementById('ccle-tbody').innerHTML = rows.map(r => {
    const peps = r.top3.map(([el, al, pep]) => `<span class="mono">${pep} <span class="sec-note">(${al.replace('HLA-','')} ${el}%)</span></span>`).join('<br/>');
    return `<tr>
      <td class="mono"><strong>${esc(r.orf)}</strong></td>
      <td class="mono"><strong>${esc(r.cell)}</strong></td>
      <td class="mono" style="font-size:12px;">${esc(r.allelesStr.replace(/HLA-/g,''))}</td>
      <td style="font-size:12px;color:var(--muted);">${r.gtSummary ? esc(r.gtSummary) : 'Conserved ORF'}</td>
      <td class="num">${r.n_sb}</td>
      <td>${peps}</td>
    </tr>`;
  }).join('');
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
  document.getElementById('mirror-metrics').innerHTML = `
    <span>Peptide <strong>${esc(m.pep)}</strong> (z=${m.chg}+)</span>
    <span>Cosine <strong>${m.cos.toFixed(4)}</strong></span>
    <span>Spectral angle <strong>${m.sa.toFixed(4)}</strong></span>
    <span>Matched ions <strong>${m.matched}</strong></span>
    <span>NCE <strong>${m.nce}</strong></span>
  `;

  const allMz = m.obs.map(p => p[0]).concat(m.pred.map(p => p[0]));
  const minMz = Math.max(80, Math.floor((Math.min(...allMz) - 40) / 50) * 50);
  const maxMz = Math.ceil((Math.max(...allMz) + 40) / 50) * 50;
  const W = 860, H = 344, padL = 52, padR = 24, midY = 156, scaleY = 114;
  const xOf = mz => padL + ((mz - minMz) / Math.max(1, maxMz - minMz)) * (W - padL - padR);

  const obsLines = m.obs.map(([mz, inten]) => {
    const x = xOf(mz), y = midY - inten * scaleY;
    const isHit = m.pred.some(p => Math.abs(p[0] - mz) <= 0.03);
    return `<line x1="${x.toFixed(1)}" y1="${midY}" x2="${x.toFixed(1)}" y2="${y.toFixed(1)}" stroke="${isHit ? '#111827' : '#d1d5db'}" stroke-width="${isHit ? 1.8 : 1.0}"><title>Observed m/z ${mz}: ${(inten*100).toFixed(1)}%</title></line>`;
  }).join('');

  const topPred = [...m.pred].sort((a,b) => b[1] - a[1]).slice(0, 8);
  const topSet = new Set(topPred.map(p => p[2]));
  let lastLblX = -999, lastLblY = -999;
  const predSorted = [...m.pred].sort((a,b) => a[0] - b[0]);
  const predLines = predSorted.map(([mz, inten, ann, matched]) => {
    const x = xOf(mz), y = midY + inten * scaleY;
    let lbl = '';
    if (topSet.has(ann)) {
      let ly = y + 12;
      if (Math.abs(x - lastLblX) < 38 && Math.abs(ly - lastLblY) < 13) ly += 12;
      lastLblX = x; lastLblY = ly;
      lbl = `<text x="${x.toFixed(1)}" y="${ly.toFixed(1)}" text-anchor="middle" font-size="9.5" font-family="ui-monospace,monospace" fill="${matched ? '#881337' : '#6b7280'}">${ann}</text>`;
    }
    return `<line x1="${x.toFixed(1)}" y1="${midY}" x2="${x.toFixed(1)}" y2="${y.toFixed(1)}" stroke="${matched ? '#881337' : '#d1d5db'}" stroke-width="${matched ? 1.8 : 1.0}"><title>Prosit ${ann} (${mz}): ${(inten*100).toFixed(1)}%</title></line>${lbl}`;
  }).join('');

  const ticks = [];
  for (let mz = minMz; mz <= maxMz; mz += 100) {
    const x = xOf(mz);
    ticks.push(`<line x1="${x.toFixed(1)}" y1="${midY-3}" x2="${x.toFixed(1)}" y2="${midY+3}" stroke="#6b7280"/><text x="${x.toFixed(1)}" y="${H-22}" text-anchor="middle" font-size="10.5" font-family="ui-monospace,monospace" fill="#6b7280">${mz}</text>`);
  }

  document.getElementById('mirror-svg-box').innerHTML = `
    <svg viewBox="0 0 ${W} ${H}" width="100%" style="display:block;">
      <text x="${padL}" y="18" font-size="11.5" font-weight="600" fill="#111827">&uarr; Observed Orbitrap MS2</text>
      <text x="${padL}" y="${H-38}" font-size="11.5" font-weight="600" fill="#881337">&darr; Prosit 2020 HCD prediction</text>
      <line x1="${padL}" y1="${midY}" x2="${W-padR}" y2="${midY}" stroke="#374151" stroke-width="1"/>
      <text x="10" y="46" font-size="10" font-family="ui-monospace,monospace" fill="#6b7280">100%</text>
      <text x="20" y="${midY+3}" font-size="10" font-family="ui-monospace,monospace" fill="#6b7280">0%</text>
      <text x="10" y="274" font-size="10" font-family="ui-monospace,monospace" fill="#6b7280">100%</text>
      ${obsLines}
      ${predLines}
      ${ticks.join('')}
      <text x="${W/2}" y="${H-4}" text-anchor="middle" font-size="10.5" fill="#374151">Fragment m/z</text>
    </svg>`;
  document.getElementById('mirror-details').textContent = `${m.label} · ${m.matched} Prosit fragment ions matched within 0.025 Da.`;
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
