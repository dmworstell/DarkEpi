// DarkEpi — Discovery-First Dark-Genome Epitope Finder & Safety Screener
const APP = {
  epitopes: [], targets: [], mirrors: [], ccle: null, hlaFreqs: null,
  worker: null, workerReady: false, lastResults: [], pendingScreen: false,
};

let activeTrigger = '';
let epPage = 1;
const PAGE_SIZE = 25;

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
  if (!window.location.hash.includes('seq=')) window.location.hash = id;
  if (id === 'models') { renderCcleTable(); recalcCoverage(); }
}
document.querySelectorAll('.nav-btn').forEach(b => b.addEventListener('click', () => switchTab(b.dataset.tab)));

async function init() {
  // Boot proteome screening worker quietly in the background
  APP.worker = new Worker('js/sprot_worker.js');
  APP.worker.onmessage = (e) => {
    const msg = e.data;
    if (msg.type === 'READY') {
      APP.workerReady = true;
      if (APP.pendingScreen) { APP.pendingScreen = false; runLiveScreen(); }
    } else if (msg.type === 'RESULTS') {
      APP.lastResults = msg.results;
      const btn = document.getElementById('btn-run-screen');
      btn.disabled = false;
      btn.textContent = 'Screen peptides';
      const flagged = msg.results.filter(x => x.d_il <= 1).length;
      document.getElementById('screen-meta').textContent = `${msg.results.length} checked · ${flagged} flagged`;
      renderScreenTable();
    } else if (msg.type === 'ERROR') {
      document.getElementById('screen-meta').textContent = `Could not run screen: ${msg.error}`;
      document.getElementById('btn-run-screen').disabled = false;
    }
  };
  APP.worker.postMessage({ type: 'INIT' });

  const [epitopes, targets, mirrors, ccle, hlaFreqs] = await Promise.all([
    fetch('data/epitopes.json?v=1.2').then(r => r.json()),
    fetch('data/targets.json?v=1.2').then(r => r.json()),
    fetch('data/prosit_mirrors.json?v=1.2').then(r => r.json()),
    fetch('data/ccle_models.json?v=1.2').then(r => r.json()),
    fetch('data/hla_pop_freqs.json?v=1.2').then(r => r.json()),
  ]);
  Object.assign(APP, { epitopes, targets, mirrors, ccle, hlaFreqs });

  populateDiscoveryFilters();
  renderEpitopes();
  buildHlaCheckboxes();
  applyCovPreset();
  populateCcleSelect();

  // Deep-link handoff from PanDarkDB (#screener?seq=...&name=...)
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
  } else {
    document.getElementById('pep-input').value = DEMOS.linc00520;
    const tab = hash.replace('#', '').split('?')[0];
    if (tab && document.getElementById(`tab-${tab}`)) switchTab(tab);
  }
}

// =====================================================================
// TAB 1: FIND EPITOPES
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

function setTrigger(val) {
  activeTrigger = val;
  epPage = 1;
  document.querySelectorAll('#trigger-seg .seg-btn').forEach(b => b.classList.toggle('active', b.dataset.trig === val));
  renderEpitopes();
}

function safetyHtml(ep) {
  if (ep.safety === 'Safe') return `<span class="status"><span class="dot dot-ok"></span>Safe</span>`;
  if (ep.safety === 'Caution') return `<span class="status"><span class="dot dot-warn"></span>Check normal tissue</span>`;
  return `<span class="status"><span class="dot dot-danger"></span>Avoid</span>`;
}

function renderEpitopes() {
  const q = document.getElementById('f-q').value.trim().toLowerCase();
  const tissue = document.getElementById('f-tissue').value;
  const hla = document.getElementById('f-hla').value;
  const ev = document.getElementById('f-ev').value;
  const hervOnly = document.getElementById('f-herv').checked;
  const hideUnsafe = document.getElementById('f-safe').checked;

  const list = APP.epitopes.filter(e => {
    if (activeTrigger && e.trigger !== activeTrigger) return false;
    if (tissue && !e.tissues.includes(tissue)) return false;
    if (hla && !e.hla_all.includes(hla.replace('HLA-', ''))) return false;
    if (ev && e.evidence !== ev) return false;
    if (hervOnly && e.elem_type !== 'HERV / TE') return false;
    if (hideUnsafe && e.safety === 'Avoid') return false;
    if (q) {
      const hay = `${e.pep} ${e.hla_all} ${e.gene} ${(e.aliases||[]).join(' ')} ${e.cancer_summary} ${e.trigger} ${e.elem_type||''} ${(e.cells||[]).join(' ')} ${e.orf}`.toLowerCase();
      if (!hay.includes(q)) return false;
    }
    return true;
  });

  document.getElementById('ep-count').textContent = `${list.length} epitope${list.length === 1 ? '' : 's'}`;
  const totalPages = Math.max(1, Math.ceil(list.length / PAGE_SIZE));
  epPage = Math.min(epPage, totalPages);
  const slice = list.slice((epPage - 1) * PAGE_SIZE, epPage * PAGE_SIZE);

  const tb = document.getElementById('ep-tbody');
  tb.innerHTML = '';
  slice.forEach(e => {
    const tr = document.createElement('tr');
    tr.className = 'row-click';
    const tissueLine = e.tissues.slice(0, 3).join(', ') || 'Multiple tumors';
    const cellsLine = e.cells && e.cells.length ? `Models: ${e.cells.slice(0, 3).join(', ')}` : 'Check CCLE tab';
    tr.innerHTML = `
      <td>
        <span class="pep-seq">${esc(e.pep)}</span>
        <span class="sub mono">${esc(e.hla)}</span>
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
  const ancHtml = e.hprc_anc ? `
    <div class="sheet-sec">
      <h4>Population carrier frequency (HPRC)</h4>
      ${['AFR','AMR','EAS','EUR','SAS'].map(p => {
        const v = e.hprc_anc[p] ?? 0;
        return `<div class="bar-row"><span>${p}</span><div class="bar-track"><div class="bar-fill" style="width:${Math.min(100,v).toFixed(1)}%"></div></div><span style="text-align:right;">${v.toFixed(0)}%</span></div>`;
      }).join('')}
    </div>` : '';

  const closestLine = e.closest_pep
    ? `<span class="mono">${highlightDiff(e.pep, e.closest_pep)}</span> in <a href="https://www.uniprot.org/uniprotkb/${esc(e.closest_acc)}" target="_blank" rel="noopener">${esc(e.closest_gene)}</a> (${e.d_il === 0 ? 'exact match' : `${e.d_il} aa difference`}; ${esc(e.organ_note)})`
    : 'No close match across 20,429 canonical human proteins (≥3 aa different even treating leucine and isoleucine identically).';

  openSheet(e.pep, `${e.gene} · ${e.hla_all}`, `
    <div class="sheet-sec">
      <h4>Overview</h4>
      <p class="sheet-p">${esc(e.summary)}</p>
      <dl class="kv">
        <dt>Where expressed</dt><dd>${esc(e.cancer_summary || e.tissues.join(', '))}</dd>
        <dt>Induction trigger</dt><dd>${esc(e.trigger_detail)}</dd>
        <dt>Source ORF</dt><dd>${esc(e.gene)} — ${esc(e.orf)}</dd>
        <dt>Presenting HLA</dt><dd class="mono">${esc(e.hla_all)}</dd>
        <dt>Donor reach</dt><dd>${esc(e.pop_note)}</dd>
        <dt>Ready cell lines</dt><dd>${e.cells && e.cells.length ? esc(e.cells.join(', ')) : 'See Cell Lines tab'}</dd>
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

    <div style="display:flex;gap:10px;flex-wrap:wrap;">
      <button class="btn btn-primary btn-sm" onclick="sendPepToScreener('${esc(e.pep)}')">Run proteome screen</button>
      <a class="btn btn-sm" href="https://dmworstell.github.io/PanDarkDB/#ncorfs" target="_blank" rel="noopener">View ORF variation in PanDarkDB &nearr;</a>
    </div>
  `);
}

function sendPepToScreener(pep) {
  closeSheet();
  document.getElementById('pep-input').value = pep;
  switchTab('screen');
  runLiveScreen();
}

// =====================================================================
// TAB 2: SCREEN YOUR OWN PEPTIDES
// =====================================================================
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
    document.getElementById('screen-meta').textContent = 'Preparing human proteome index...';
    return;
  }
  const peps = parsePeptideInput(document.getElementById('pep-input').value, document.getElementById('opt-tile').checked);
  if (!peps.length) {
    document.getElementById('screen-meta').textContent = 'Enter at least one peptide (8–14 aa) or protein sequence.';
    return;
  }
  const btn = document.getElementById('btn-run-screen');
  btn.disabled = true;
  btn.textContent = `Checking ${peps.length}...`;
  APP.worker.postMessage({ type: 'SCREEN', reqId: Date.now(), peptides: peps.slice(0, 400) });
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

function renderScreenTable() {
  const filt = document.getElementById('res-filter').value;
  const rows = APP.lastResults.filter(x => {
    if (!filt) return true;
    if (filt === 'SAFE') return x.d_il >= 2;
    return x.d_il <= 1;
  });
  document.getElementById('screen-results').style.display = 'block';
  const nClean = APP.lastResults.filter(x => x.d_il >= 2).length;
  const nFlag = APP.lastResults.length - nClean;
  document.getElementById('screen-heading').textContent = `${nClean} clean · ${nFlag} close to a normal protein`;

  document.getElementById('screen-tbody').innerHTML = rows.map(x => {
    const assess = x.d_il === 0
      ? '<span class="status"><span class="dot dot-danger"></span>Exact human match</span>'
      : (x.d_il === 1
        ? '<span class="status"><span class="dot dot-warn"></span>Close match (1 aa)</span>'
        : '<span class="status"><span class="dot dot-ok"></span>Clean</span>');
    const top = x.hits[0];
    if (!top) {
      return `<tr>
        <td><span class="pep-seq">${esc(x.pep)}</span></td>
        <td>${assess}</td>
        <td class="note-line">No close match in human proteome</td>
        <td class="note-line">—</td>
      </tr>`;
    }
    return `<tr>
      <td><span class="pep-seq">${esc(x.pep)}</span></td>
      <td>${assess}</td>
      <td>
        <span class="mono" style="letter-spacing:0.04em;">${highlightDiff(x.pep, top.pep)}</span>
        <span class="sub"><a href="https://www.uniprot.org/uniprotkb/${esc(top.acc)}" target="_blank" rel="noopener">${esc(top.gene)}</a>${top.mmPos.length ? ` · differs at position ${top.mmPos.join(', ')}` : ' · identical (I=L)'}</span>
      </td>
      <td>${plainOrganRisk(top.hpa)}</td>
    </tr>`;
  }).join('');
}

function exportScreenTsv() {
  if (!APP.lastResults.length) return;
  const hdr = ['peptide','assessment','aa_diff_IL','closest_normal_peptide','gene','uniprot','top_normal_cell_types'];
  const lines = [hdr.join('\t')].concat(APP.lastResults.map(x => {
    const t = x.hits[0];
    const hpaStr = t && t.hpa ? (t.hpa.v.length ? t.hpa.v : t.hpa.t).map(([c,v]) => `${c}:${v}`).join('; ') : '';
    const lbl = x.d_il === 0 ? 'Exact human match' : (x.d_il === 1 ? 'Close match (1 aa)' : 'Clean');
    return [x.pep, lbl, x.d_label, t ? t.pep : '', t ? t.gene : '', t ? t.acc : '', hpaStr].join('\t');
  }));
  const a = document.createElement('a');
  a.href = URL.createObjectURL(new Blob([lines.join('\n')], { type: 'text/tab-separated-values' }));
  a.download = 'DarkEpi_screen_results.tsv';
  a.click();
}

// =====================================================================
// TAB 3: CELL LINES & POPULATION COVERAGE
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
        gtSummary = Object.entries(gtObj.loci).map(([k, v]) => `${k.split('_').slice(-1)[0]}: ${cleanGt(v.gt)}`).join(' · ');
      }
      if (verA && !gtSummary) continue;
      rows.push({ orf, cell, allelesStr, gtSummary, top3: info.top3 });
    }
  }
  document.getElementById('ccle-count').textContent = `${rows.length} matched cell lines`;
  document.getElementById('ccle-tbody').innerHTML = rows.map(r => {
    const peps = r.top3.map(([el, al, pep]) => `<span class="mono">${pep}</span> <span class="note-line">(${al.replace('HLA-','')})</span>`).join('<br/>');
    return `<tr>
      <td><span class="cell-primary">${esc(r.orf.split('_')[0])}</span><span class="sub">${esc(r.orf.replace(/_/g, ' '))}</span></td>
      <td><span class="mono" style="font-weight:600;">${esc(r.cell)}</span>${r.gtSummary ? `<span class="sub">${esc(r.gtSummary)}</span>` : ''}</td>
      <td class="mono" style="font-size:12px;color:var(--muted);">${esc(r.allelesStr.replace(/HLA-/g,''))}</td>
      <td>${peps}</td>
    </tr>`;
  }).join('');
}

function buildHlaCheckboxes() {
  const alleles = Object.keys(APP.hlaFreqs.alleles);
  document.getElementById('hla-checkboxes').innerHTML = alleles.map(al => `
    <label class="hla-opt"><input type="checkbox" class="cov-hla" value="${al}" checked onchange="recalcCoverage()" /> ${al.replace('HLA-','')}</label>
  `).join('');
}

const COV_PRESETS = {
  rp11_297: { afr:100, amr:100, eas:100, eur:100, sas:100, hlas:['HLA-A*02:01','HLA-A*03:01','HLA-A*11:01','HLA-A*24:02','HLA-B*07:02','HLA-B*08:01','HLA-B*15:01','HLA-B*35:01','HLA-B*40:01','HLA-C*07:02'], note:'Intact across all ancestries — patient eligibility is governed solely by HLA type (~91% globally).' },
  ervv2: { afr:100, amr:100, eas:100, eur:100, sas:100, hlas:['HLA-A*02:01','HLA-A*01:01','HLA-A*03:01','HLA-A*11:01','HLA-A*24:02','HLA-B*07:02','HLA-B*08:01','HLA-B*15:01','HLA-B*35:01','HLA-B*40:01','HLA-B*44:02','HLA-C*07:02'], note:'Full 535 aa radiation-induced ORF is intact across all ancestries, covering >94% of patients.' },
  rp4_120: { afr:5.0, amr:5.7, eas:7.8, eur:20.0, sas:4.2, hlas:['HLA-A*02:01','HLA-A*01:01','HLA-A*03:01','HLA-A*11:01','HLA-A*24:02','HLA-B*07:02','HLA-B*08:01','HLA-B*15:01','HLA-B*35:01','HLA-B*40:01','HLA-B*44:02','HLA-C*07:02'], note:'Absent from GRCh38; carried by ~36% of European patients (diploid) and requires carrier genotyping.' },
  rp4_566: { afr:74.3, amr:26.1, eas:36.3, eur:15.0, sas:27.8, hlas:['HLA-A*02:01','HLA-A*03:01','HLA-A*24:02','HLA-B*07:02','HLA-B*35:01','HLA-C*07:02'], note:'Enriched in African-ancestry donors (~93% diploid carriers in AFR vs. ~28% in EUR).' },
  linc1531_broken: { afr:56.0, amr:78.0, eas:92.0, eur:84.0, sas:86.0, hlas:['HLA-A*02:01','HLA-A*03:01','HLA-A*11:01','HLA-A*24:02','HLA-B*07:02','HLA-B*35:01','HLA-C*07:02'], note:'Targeting this polymorphic 113 aa ORF reduces African-ancestry coverage; use the conserved 94 aa sister ORF instead.' },
  linc00520: { afr:100, amr:100, eas:100, eur:100, sas:100, hlas:['HLA-A*02:01','HLA-A*24:02','HLA-C*07:02'], note:'Two clean epitopes from the 48 aa ORF cover ~71% of patients globally.' },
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

  document.getElementById('cov-headline').innerHTML = `
    <div><div class="cov-big accent">${gAdj.toFixed(0)}%</div><div class="cov-lbl">Estimated eligible patients</div></div>
    <div><div class="cov-big">${gNaive.toFixed(0)}%</div><div class="cov-lbl">HLA-only estimate (${selHlas.length} alleles)</div></div>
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
