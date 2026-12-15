// DarkEpi Real-Time Web Worker:
// Exhaustive I=L-normalized TCR off-target screener across ALL 20,429 reviewed human Swiss-Prot proteins
// + live HPA single-cell vital-organ nTPM lookup across 18,929 human genes.

let PROTEINS = []; // [{acc, gene, entry, seqIL, seqRaw}]
let HPA = {};      // {GENE: {m, t, v}}
let READY = false;

async function fetchGzText(url) {
  const res = await fetch(url);
  if (!res.ok) throw new Error(`HTTP ${res.status} loading ${url}`);
  const buf = await res.arrayBuffer();
  const u8 = new Uint8Array(buf);
  if (u8.length >= 2 && u8[0] === 0x1f && u8[1] === 0x8b) {
    const ds = new DecompressionStream('gzip');
    const stream = new Blob([u8]).stream().pipeThrough(ds);
    return await new Response(stream).text();
  }
  return new TextDecoder().decode(u8);
}

async function initEngine() {
  try {
    const t0 = performance.now();
    const [spTxt, hpaTxt] = await Promise.all([
      fetchGzText('../data/sprot_human.min.gz'),
      fetchGzText('../data/hpa_vital_lookup.json.gz'),
    ]);
    HPA = JSON.parse(hpaTxt);
    const lines = spTxt.split('\n');
    PROTEINS = [];
    for (let i = 0; i < lines.length; i++) {
      const l = lines[i];
      if (!l) continue;
      const tab = l.indexOf('\t');
      if (tab < 0) continue;
      const meta = l.slice(0, tab).split('|');
      const raw = l.slice(tab + 1);
      PROTEINS.push({
        acc: meta[0],
        gene: meta[1] || meta[0],
        entry: meta[2] || '',
        raw,
        il: raw.replace(/I/g, 'L'),
      });
    }
    READY = true;
    const ms = Math.round(performance.now() - t0);
    self.postMessage({ type: 'READY', nProteins: PROTEINS.length, nHpa: Object.keys(HPA).length, ms });
  } catch (err) {
    self.postMessage({ type: 'ERROR', error: String(err) });
  }
}

// Fast exact pigeonhole 3-mer seeded I=L Hamming distance (exact for d_IL = 0, 1, 2 for any L >= 8!)
// For L >= 8, any pair with Hamming distance <= 2 MUST share an exact 3-mer at offset 0, 3, or L-3 (3 disjoint/covering seeds).
// Actually for L=9: offsets 0, 3, 6 are strictly disjoint (3x3=9)!
// For L=8: offsets 0, 3, 5 -> 3 blocks, wait: 2 mismatches could hit pos 3 and 5? Let's use 2-mer/3-mer exact cover:
// For L=8: 2-mers at 0,2,4,6 (4 disjoint) -> with <=2 mm at least TWO match! Even simpler: 2-mer at 0,3,6? No, 3-mer at 0,2,5?
// For L=9..12: 3 disjoint 3-mers at 0, 3, 6 ALWAYS guarantee >=1 exact 3-mer hit for d <= 2!
// For L=8: 3 disjoint blocks of lengths 3,3,2 -> 3-mers at 0 and 3, plus 2-mer at 6 (or check 3-mer at 0, 3, 5 + fallback 2-mer at 6).
function screenBatch(peptides) {
  const t0 = performance.now();
  const qList = peptides.map(p => p.trim().toUpperCase().replace(/[^A-Z]/g, '')).filter(p => p.length >= 8 && p.length <= 14);
  const uniq = [...new Set(qList)];
  const nq = uniq.length;
  const qIL = uniq.map(p => p.replace(/I/g, 'L'));

  // Build seed map (3-mers for L>=9, 2-mers at 0,2,4,6 for L=8)
  const seed3 = new Map();
  const seed2 = new Map();
  for (let qi = 0; qi < nq; qi++) {
    const s = qIL[qi];
    const L = s.length;
    if (L >= 9) {
      const offs = [0, 3, 6];
      for (const off of offs) {
        const k = s.slice(off, off + 3);
        let arr = seed3.get(k);
        if (!arr) { arr = []; seed3.set(k, arr); }
        arr.push([qi, off]);
      }
    } else {
      // L === 8: 3 disjoint blocks (0..2, 2..4, 4..6, 6..8 -> 4 disjoint 2-mers!)
      for (const off of [0, 2, 4, 6]) {
        const k = s.slice(off, off + 2);
        let arr = seed2.get(k);
        if (!arr) { arr = []; seed2.set(k, arr); }
        arr.push([qi, off]);
      }
    }
  }

  const bestD = new Int8Array(nq).fill(99);
  const bestHits = Array.from({ length: nq }, () => []);
  const has3 = seed3.size > 0;
  const has2 = seed2.size > 0;

  for (let pi = 0; pi < PROTEINS.length; pi++) {
    const prot = PROTEINS[pi];
    const seq = prot.il;
    const raw = prot.raw;
    const n = seq.length;

    if (has3 && n >= 9) {
      for (let i = 0; i <= n - 3; i++) {
        const hits = seed3.get(seq.slice(i, i + 3));
        if (!hits) continue;
        for (let h = 0; h < hits.length; h++) {
          const qi = hits[h][0];
          const off = hits[h][1];
          const st = i - off;
          const ql = qIL[qi];
          const L = ql.length;
          if (st < 0 || st + L > n) continue;
          const curBest = bestD[qi];
          let d = 0;
          const maxAllow = curBest < 2 ? curBest : 2;
          for (let j = 0; j < L; j++) {
            if (seq.charCodeAt(st + j) !== ql.charCodeAt(j)) {
              d++;
              if (d > maxAllow) break;
            }
          }
          if (d <= maxAllow) {
            const matchedRaw = raw.slice(st, st + L);
            if (d < bestD[qi]) {
              bestD[qi] = d;
              bestHits[qi] = [{ acc: prot.acc, gene: prot.gene, entry: prot.entry, pep: matchedRaw, pos: st + 1 }];
            } else if (d === bestD[qi] && bestHits[qi].length < 4) {
              if (!bestHits[qi].some(x => x.gene === prot.gene && x.pep === matchedRaw)) {
                bestHits[qi].push({ acc: prot.acc, gene: prot.gene, entry: prot.entry, pep: matchedRaw, pos: st + 1 });
              }
            }
          }
        }
      }
    }

    if (has2 && n >= 8) {
      for (let i = 0; i <= n - 2; i++) {
        const hits = seed2.get(seq.slice(i, i + 2));
        if (!hits) continue;
        for (let h = 0; h < hits.length; h++) {
          const qi = hits[h][0];
          const off = hits[h][1];
          const st = i - off;
          const ql = qIL[qi];
          const L = ql.length;
          if (st < 0 || st + L > n) continue;
          const curBest = bestD[qi];
          let d = 0;
          const maxAllow = curBest < 2 ? curBest : 2;
          for (let j = 0; j < L; j++) {
            if (seq.charCodeAt(st + j) !== ql.charCodeAt(j)) {
              d++;
              if (d > maxAllow) break;
            }
          }
          if (d <= maxAllow) {
            const matchedRaw = raw.slice(st, st + L);
            if (d < bestD[qi]) {
              bestD[qi] = d;
              bestHits[qi] = [{ acc: prot.acc, gene: prot.gene, entry: prot.entry, pep: matchedRaw, pos: st + 1 }];
            } else if (d === bestD[qi] && bestHits[qi].length < 4) {
              if (!bestHits[qi].some(x => x.gene === prot.gene && x.pep === matchedRaw)) {
                bestHits[qi].push({ acc: prot.acc, gene: prot.gene, entry: prot.entry, pep: matchedRaw, pos: st + 1 });
              }
            }
          }
        }
      }
    }
  }

  const results = uniq.map((pep, qi) => {
    const d = bestD[qi];
    const hits = bestHits[qi].map(h => {
      const hpa = HPA[h.gene] || null;
      // Find mismatch positions (1-based) under I=L
      const mmPos = [];
      const a = pep.replace(/I/g, 'L'), b = h.pep.replace(/I/g, 'L');
      for (let j = 0; j < a.length; j++) if (a[j] !== b[j]) mmPos.push(j + 1);
      return { ...h, mmPos, hpa };
    });
    const status = d === 0 ? 'EXACT_SELF' : (d === 1 ? 'CAUTION_D1' : (d === 2 ? 'SAFE_D2' : 'SAFE_D3PLUS'));
    return { pep, len: pep.length, d_il: d >= 99 ? 3 : d, d_label: d >= 99 ? '>=3' : String(d), status, hits };
  });

  return { results, elapsedMs: Math.round(performance.now() - t0) };
}

self.onmessage = (e) => {
  const msg = e.data;
  if (msg.type === 'INIT') initEngine();
  else if (msg.type === 'SCREEN') {
    if (!READY) { self.postMessage({ type: 'ERROR', error: 'Swiss-Prot index still loading.' }); return; }
    const out = screenBatch(msg.peptides || []);
    self.postMessage({ type: 'RESULTS', reqId: msg.reqId, ...out });
  }
};
