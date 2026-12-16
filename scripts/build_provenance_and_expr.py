#!/usr/bin/env python3
"""
Enrich all 358 DarkEpi epitopes with:
  1. Complete GRCh38 gene & transcript identity from Ensembl REST (biotype, HGNC full name,
     canonical ENST ID & transcript name, full gene coordinates, exon count, spliced bp,
     and recovered missing ATG-ORF AA sequences such as LPAPGQKPL / FRGCA 163 aa ORF).
  2. Exact 54-tissue GTEx v8 median TPM matrix (from local gtex_v8_median_tpm.gct.gz + GTEx v2 fallback).
  3. Exact 33-cancer TCGA expression profiles (tumor % >= 1 RPKM, median, p90, matched normal p90, n)
     streamed directly from recount3 TCGA G026 gene_sums across all 33 TCGA cohorts!
Outputs:
  - Updates DarkEpi/docs/data/epitopes.json (gene_biotype, gene_desc, tx, tx_name, gene_start, gene_end, tx_exons, tx_bp, orf_seq, expr_key)
  - Writes DarkEpi/docs/data/expr_profiles.json.gz (compact 54-tissue GTEx + 33-cancer TCGA profiles)
"""
import csv, gzip, io, json, os, re, time, urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np

BASE = "/Users/Daniel/Documents/Gemini/HML2_Work"
SCRATCH_PANC = "/Users/Daniel/.gemini/antigravity/brain/5c6ea73c-14e0-48a2-b947-cef77ea6225d/scratch/pancancer_hprc"
DATA_DIR = f"{BASE}/DarkEpi/docs/data"
EP_PATH = f"{DATA_DIR}/epitopes.json"
EXPR_OUT = f"{DATA_DIR}/expr_profiles.json.gz"

TCGA_COHORTS = [
    "ACC", "BLCA", "BRCA", "CESC", "CHOL", "COAD", "DLBC", "ESCA", "GBM", "HNSC",
    "KICH", "KIRC", "KIRP", "LAML", "LGG", "LIHC", "LUAD", "LUSC", "MESO", "OV",
    "PAAD", "PCPG", "PRAD", "READ", "SARC", "SKCM", "STAD", "TGCT", "THCA", "THYM",
    "UCEC", "UCS", "UVM",
]

CODON = {
    'ATA':'I','ATC':'I','ATT':'I','ATG':'M','ACA':'T','ACC':'T','ACG':'T','ACT':'T',
    'AAC':'N','AAT':'N','AAA':'K','AAG':'K','AGC':'S','AGT':'S','AGA':'R','AGG':'R',
    'CTA':'L','CTC':'L','CTG':'L','CTT':'L','CCA':'P','CCC':'P','CCG':'P','CCT':'P',
    'CAC':'H','CAT':'H','CAA':'Q','CAG':'Q','CGA':'R','CGC':'R','CGG':'R','CGT':'R',
    'GTA':'V','GTC':'V','GTG':'V','GTT':'V','GCA':'A','GCC':'A','GCG':'A','GCT':'A',
    'GAC':'D','GAT':'D','GAA':'E','GAG':'E','GGA':'G','GGC':'G','GGG':'G','GGT':'G',
    'TCA':'S','TCC':'S','TCG':'S','TCT':'S','TTC':'F','TTT':'F','TTA':'L','TTG':'L',
    'TAC':'Y','TAT':'Y','TAA':'*','TAG':'*','TGC':'C','TGT':'C','TGA':'*','TGG':'W',
}

def clean_desc(d):
    if not d:
        return ""
    return re.sub(r"\s*\[Source:[^\]]+\]\s*$", "", str(d)).strip()

def human_biotype(raw_bt, orf_origin="", elem_type="", gene=""):
    s = f"{raw_bt or ''} {orf_origin or ''}".lower()
    if elem_type == "HERV / TE":
        if re.search(r"hml-?2|herv-?k|ervk|k113|k102", f"{gene} {orf_origin}", re.I):
            return "HERV-K (HML-2) retrovirus"
        if re.search(r"l1re1|line-?1|l1hs", f"{gene} {orf_origin}", re.I):
            return "LINE-1 retrotransposon"
        return "Endogenous retrovirus (HERV)"
    if "antisense" in s:
        return "Antisense lncRNA"
    if "lincrna" in s:
        return "Intergenic lncRNA (lincRNA)"
    if "lncrna" in s or "lnc" in s:
        return "Long non-coding RNA (lncRNA)"
    if "pseudogene" in s:
        return "Transcribed pseudogene"
    if "processed_transcript" in s or "sense_intronic" in s or "sense_overlapping" in s:
        return "Non-coding transcript (lncRNA)"
    if "uorf" in s or "5' utr" in s:
        return "5' UTR upstream ORF (uORF)"
    if "dorf" in s or "3' utr" in s:
        return "3' UTR downstream ORF (dORF)"
    if "intorf" in s or "alt-frame" in s or "out-of-frame" in s:
        return "Alternative-frame ORF (intORF)"
    if "protein_coding" in s:
        return "Protein-coding host gene (non-canonical ORF)"
    return "Non-coding transcript"

def find_orf_containing_pep(dna, pep):
    dna = dna.upper().replace("U", "T")
    pep = pep.upper()
    best = ""
    for frame in range(3):
        aa = "".join(CODON.get(dna[i:i+3], "X") for i in range(frame, len(dna)-2, 3))
        for seg in aa.split("*"):
            if pep in seg:
                # Find earliest M before pep
                idx = seg.find(pep)
                m_idx = seg.rfind("M", 0, idx + 1)
                if m_idx == -1:
                    m_idx = seg.find("M")
                cand = seg[m_idx:] if (m_idx != -1 and m_idx <= idx) else seg
                if len(cand) > len(best):
                    best = cand
    return best

print("1. Loading DarkEpi epitopes...", flush=True)
eps = json.load(open(EP_PATH))
uniq_ensgs = sorted({e["ensg"].split(".")[0] for e in eps if e.get("ensg") and str(e["ensg"]).startswith("ENSG")})
print(f"   {len(eps)} epitopes, {len(uniq_ensgs)} unique ENSG IDs.", flush=True)

# 2. Ensembl batch POST /lookup/id (expand=1) for all 76 ENSG IDs
print("2. Querying Ensembl GRCh38 for gene biotype, HGNC description, canonical ENST, exons & coordinates...", flush=True)
ens_info = {}
for i in range(0, len(uniq_ensgs), 40):
    chunk = uniq_ensgs[i:i+40]
    req = urllib.request.Request(
        "https://rest.ensembl.org/lookup/id?expand=1",
        data=json.dumps({"ids": chunk}).encode(),
        headers={"Content-Type": "application/json", "Accept": "application/json", "User-Agent": "DarkEpi"},
    )
    res = json.loads(urllib.request.urlopen(req, timeout=30).read().decode())
    for eid, obj in res.items():
        if isinstance(obj, dict) and obj.get("id"):
            ens_info[eid] = obj
print(f"   Resolved {len(ens_info)}/{len(uniq_ensgs)} genes from Ensembl REST.", flush=True)

# Also read local pancancer_dark_genome_candidates.tsv & verified_clean_pancancer_dark_genes.tsv for G026 biotypes & spliced exon_bp
g026_meta = {}
for fn in ["pancancer_dark_genome_candidates.tsv", "verified_clean_pancancer_dark_genes.tsv"]:
    p = f"{SCRATCH_PANC}/{fn}"
    if not os.path.exists(p):
        continue
    with open(p) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            eid = row.get("ensg", "").split(".")[0]
            if eid:
                g026_meta[eid] = row

# Recover missing orf_seq by checking Ensembl cDNA of all transcripts for epitopes with empty orf_seq & valid ensg
missing_seq_ensgs = sorted({e["ensg"].split(".")[0] for e in eps if not e.get("orf_seq") and e.get("ensg") and e["ensg"].split(".")[0] in ens_info})
print(f"3. Recovering missing ORF AA sequences from Ensembl cDNA for {len(missing_seq_ensgs)} genes...", flush=True)
cdna_cache = {}
def fetch_gene_cdnas(eid):
    g = ens_info.get(eid) or {}
    txs = sorted(g.get("Transcript") or [], key=lambda t: (0 if t.get("is_canonical") else 1, -len(t.get("Exon") or [])))
    out = []
    for tx in txs[:5]:
        tid = tx.get("id")
        if not tid:
            continue
        try:
            req = urllib.request.Request(f"https://rest.ensembl.org/sequence/id/{tid}?type=cdna;content-type=application/json", headers={"Accept": "application/json", "User-Agent": "DarkEpi"})
            seq = json.loads(urllib.request.urlopen(req, timeout=20).read().decode()).get("seq", "")
            if seq:
                out.append((tx, seq))
        except Exception:
            pass
    return eid, out

with ThreadPoolExecutor(max_workers=6) as ex:
    for eid, tx_seqs in ex.map(fetch_gene_cdnas, missing_seq_ensgs):
        cdna_cache[eid] = tx_seqs

# 4. Extract exact 54-tissue GTEx v8 median TPM from local gtex_v8_median_tpm.gct.gz
print("4. Loading 54-tissue GTEx v8 median TPM from local GCT...", flush=True)
gtex_tissues = []
gtex_by_ensg = {}
gtex_by_sym = {}
wanted_ensg_set = set(uniq_ensgs)
wanted_sym_set = {e["gene"] for e in eps if e.get("gene")}
with gzip.open(f"{SCRATCH_PANC}/gtex_v8_median_tpm.gct.gz", "rt") as f:
    f.readline(); f.readline()
    hdr = f.readline().rstrip("\n").split("\t")
    gtex_tissues = hdr[2:]
    for line in f:
        tab1 = line.find("\t")
        eid = line[:tab1].split(".")[0]
        tab2 = line.find("\t", tab1 + 1)
        sym = line[tab1 + 1 : tab2]
        if eid in wanted_ensg_set or sym in wanted_sym_set:
            vals = [round(float(v), 4) for v in line[tab2 + 1 :].rstrip("\n").split("\t")]
            if eid in wanted_ensg_set:
                gtex_by_ensg[eid] = vals
            if sym in wanted_sym_set and sym not in gtex_by_sym:
                gtex_by_sym[sym] = vals
print(f"   Matched GTEx v8 (54 tissues): {len(gtex_by_ensg)}/{len(uniq_ensgs)} ENSGs, {len(gtex_by_sym)} symbols.", flush=True)

# Also fetch GTEx v2 API fallback for the few ENSGs not in gtex_v8_median_tpm.gct.gz
missing_gtex = [eid for eid in uniq_ensgs if eid not in gtex_by_ensg]
if missing_gtex:
    print(f"   Checking GTEx v2 API for {len(missing_gtex)} missing ENSGs: {missing_gtex}", flush=True)
    # Build mapping from GTEx v2 tissueSiteDetailId -> index in gtex_tissues
    norm_tis = {re.sub(r"[^a-z0-9]", "", t.lower()): idx for idx, t in enumerate(gtex_tissues)}
    for eid in missing_gtex:
        try:
            gr = json.loads(urllib.request.urlopen(f"https://gtexportal.org/api/v2/reference/gene?geneId={eid}", timeout=15).read().decode()).get("data") or []
            if gr:
                gid = gr[0]["gencodeId"]
                mr = json.loads(urllib.request.urlopen(f"https://gtexportal.org/api/v2/expression/medianGeneExpression?gencodeId={gid}&datasetId=gtex_v8&itemsPerPage=100", timeout=15).read().decode()).get("data") or []
                if mr:
                    vec = [0.0] * len(gtex_tissues)
                    for row in mr:
                        k = re.sub(r"[^a-z0-9]", "", row.get("tissueSiteDetailId", "").lower())
                        if k in norm_tis:
                            vec[norm_tis[k]] = round(float(row.get("median", 0.0)), 4)
                    gtex_by_ensg[eid] = vec
        except Exception:
            pass

# 5. Compute exact 33-cancer TCGA expression profiles across ALL 76 ENSGs from recount3 TCGA G026!
print("5. Computing exact 33-cancer TCGA expression (tumor % >=1 RPKM, median, p90, matched normal p90) via recount3...", flush=True)
# Compute merged exonic length (bp) for each ENSG (preferring G026 bp from local table, else Ensembl union exon bp)
track_exbp = {}
for eid in uniq_ensgs:
    if eid in g026_meta and int(g026_meta[eid].get("bp") or 0) > 0:
        track_exbp[eid] = float(g026_meta[eid]["bp"])
    elif eid in ens_info:
        ivs = []
        for tx in ens_info[eid].get("Transcript") or []:
            for ex in tx.get("Exon") or []:
                ivs.append((int(ex["start"]), int(ex["end"])))
        if ivs:
            ivs.sort()
            tot, cs, ce = 0, ivs[0][0], ivs[0][1]
            for s0, e0 in ivs[1:]:
                if s0 <= ce:
                    ce = max(ce, e0)
                else:
                    tot += ce - cs + 1
                    cs, ce = s0, e0
            tot += ce - cs + 1
            track_exbp[eid] = float(max(100, tot))
        else:
            track_exbp[eid] = 1000.0
    else:
        track_exbp[eid] = 1000.0

def eval_tcga_cohort(cohort):
    base = "https://recount-opendata.s3.amazonaws.com/recount3/release/human/data_sources/tcga"
    suf = cohort[-2:]
    try:
        md_raw = urllib.request.urlopen(f"{base}/metadata/{suf}/{cohort}/tcga.tcga.{cohort}.MD.gz", timeout=45).read()
        is_norm, is_tum = set(), set()
        with gzip.open(io.BytesIO(md_raw), "rt", errors="replace") as f:
            hdr = f.readline().rstrip("\n").split("\t")
            ei = hdr.index("external_id")
            si = hdr.index("gdc_cases.samples.sample_type")
            for l in f:
                p = l.rstrip("\n").split("\t")
                if len(p) > max(ei, si):
                    if "Normal" in p[si]:
                        is_norm.add(p[ei])
                    else:
                        is_tum.add(p[ei])
        qc_raw = urllib.request.urlopen(f"{base}/metadata/{suf}/{cohort}/tcga.recount_qc.{cohort}.MD.gz", timeout=45).read()
        auc = {}
        with gzip.open(io.BytesIO(qc_raw), "rt", errors="replace") as f:
            hdr = f.readline().rstrip("\n").split("\t")
            ei = hdr.index("external_id")
            ai = hdr.index("bc_auc.all_reads_all_bases")
            for l in f:
                p = l.rstrip("\n").split("\t")
                if len(p) > max(ei, ai):
                    try:
                        auc[p[ei]] = float(p[ai])
                    except Exception:
                        pass
        gs_raw = urllib.request.urlopen(f"{base}/gene_sums/{suf}/{cohort}/tcga.gene_sums.{cohort}.G026.gz", timeout=120).read()
        out = {}
        with gzip.open(io.BytesIO(gs_raw), "rt") as f:
            t_mask = n_mask = t_inv = n_inv = None
            n_t = n_n = 0
            for l in f:
                if l.startswith("##"):
                    continue
                if l.startswith("gene_id"):
                    samps = l.rstrip("\n").split("\t")[1:]
                    arr = np.array([auc.get(s, 0.0) for s in samps], dtype=np.float64)
                    tm = np.array([s in is_tum for s in samps], dtype=bool)
                    nm = np.array([s in is_norm for s in samps], dtype=bool)
                    t_mask = (arr > 0) & tm
                    n_mask = (arr > 0) & nm
                    t_inv = 1e9 / arr[t_mask]
                    n_inv = (1e9 / arr[n_mask]) if n_mask.sum() >= 3 else None
                    n_t, n_n = int(t_mask.sum()), int(n_mask.sum())
                    continue
                tab = l.find("\t")
                gid = l[:tab].split(".")[0]
                bp = track_exbp.get(gid)
                if bp is None:
                    continue
                vals = np.fromstring(l[tab + 1 :], sep="\t", dtype=np.float64)
                tr = (vals[t_mask] * t_inv) / bp
                pct1 = round(100.0 * float(np.mean(tr >= 1.0)), 1)
                t_med = round(float(np.median(tr)), 2)
                t_p90 = round(float(np.percentile(tr, 90)), 2)
                if n_inv is not None:
                    nr = (vals[n_mask] * n_inv) / bp
                    n_p90 = round(float(np.percentile(nr, 90)), 2)
                else:
                    n_p90 = -1
                # Compact array: [pct_ge1, t_med, t_p90, n_p90, n_tum, n_norm]
                out[gid] = [pct1, t_med, t_p90, n_p90, n_t, n_n]
        return cohort, out
    except Exception as ex:
        print(f"   WARN {cohort} failed: {ex}", flush=True)
        return cohort, {}

tcga_by_ensg = {eid: {} for eid in uniq_ensgs}
t0 = time.time()
with ThreadPoolExecutor(max_workers=8) as ex:
    futs = [ex.submit(eval_tcga_cohort, c) for c in TCGA_COHORTS]
    done_n = 0
    for fut in as_completed(futs):
        coh, res = fut.result()
        done_n += 1
        for gid, stats in res.items():
            tcga_by_ensg[gid][coh] = stats
        if done_n % 11 == 0 or done_n == len(TCGA_COHORTS):
            print(f"   TCGA cohorts done: {done_n}/{len(TCGA_COHORTS)} ({time.time()-t0:.1f}s)", flush=True)

n_tcga_ok = sum(1 for eid, d in tcga_by_ensg.items() if len(d) >= 20)
print(f"   TCGA 33-cancer profiles built for {n_tcga_ok}/{len(uniq_ensgs)} ENSGs.", flush=True)

# 6. Enrich every DarkEpi epitope record with complete gene/transcript metadata & recovered ORF sequence
n_seq_rec = 0
n_tx_rec = 0
for e in eps:
    eid = (e.get("ensg") or "").split(".")[0]
    g = ens_info.get(eid)
    gm = g026_meta.get(eid) or {}
    raw_bt = (gm.get("biotype") or (g.get("biotype") if g else "") or "")
    e["gene_biotype"] = human_biotype(raw_bt, e.get("orf_origin", ""), e.get("elem_type", ""), e.get("gene", ""))
    if g:
        desc = clean_desc(g.get("description"))
        if desc:
            e["gene_desc"] = desc
        elif e.get("elem_type") == "HERV / TE":
            e["gene_desc"] = f"{e.get('gene')} endogenous retroviral locus"
        else:
            e["gene_desc"] = f"{e['gene_biotype']} locus ({eid})"
        e["gene_start"] = int(g.get("start") or 0)
        e["gene_end"] = int(g.get("end") or 0)
        e["gene_strand"] = "+" if g.get("strand") == 1 else "-"

        # Match canonical or ORF-bearing transcript
        txs = g.get("Transcript") or []
        canon_tx = next((t for t in txs if t.get("is_canonical")), txs[0] if txs else None)
        matched_tx = None
        if not e.get("orf_seq") and eid in cdna_cache:
            for tx_obj, cdna in cdna_cache[eid]:
                found = find_orf_containing_pep(cdna, e["pep"])
                if found:
                    e["orf_seq"] = found
                    idx = found.find(e["pep"])
                    if idx != -1:
                        e["source_aa_pos"] = f"aa {idx+1}–{idx+len(e['pep'])} / {len(found)}"
                    matched_tx = tx_obj
                    n_seq_rec += 1
                    break
        use_tx = matched_tx or canon_tx
        if use_tx:
            if not e.get("tx"):
                e["tx"] = use_tx.get("id") or ""
                n_tx_rec += 1
            e["tx_name"] = use_tx.get("display_name") or ""
            ex_list = sorted(use_tx.get("Exon") or [], key=lambda x: int(x["start"]))
            e["tx_exons"] = len(ex_list)
            e["tx_bp"] = sum(int(x["end"]) - int(x["start"]) + 1 for x in ex_list)
            e["tx_start"] = int(use_tx.get("start") or e["gene_start"])
            e["tx_end"] = int(use_tx.get("end") or e["gene_end"])
            if not e.get("exons") and ex_list:
                e["exons"] = [[int(x["start"]), int(x["end"])] for x in ex_list]
    else:
        # HERV / TE or non-ENSG locus — provide crystal-clear provenance description!
        if not e.get("gene_desc"):
            if e.get("elem_type") == "HERV / TE":
                e["gene_desc"] = f"{e.get('gene')} — {e.get('orf')} ({e.get('orf_origin') or 'GRCh38 retroelement'})"
            else:
                e["gene_desc"] = f"{e.get('gene')} — {e.get('orf')} ({e.get('orf_origin') or 'Dark-genome ORF'})"

    # Link to expr_profiles key (ENSG if available, else gene symbol if GTEx matched)
    if eid and (eid in gtex_by_ensg or tcga_by_ensg.get(eid)):
        e["expr_key"] = eid
    elif e.get("gene") in gtex_by_sym:
        e["expr_key"] = e["gene"]
    else:
        e["expr_key"] = ""

# 7. Write updated epitopes.json + compact expr_profiles.json.gz
with open(EP_PATH, "w") as f:
    json.dump(eps, f, separators=(",", ":"))

profiles = {}
for eid in uniq_ensgs:
    gt = gtex_by_ensg.get(eid)
    tc = tcga_by_ensg.get(eid) or {}
    if gt or tc:
        profiles[eid] = {"gtex": gt, "tcga": tc}
for sym, gt in gtex_by_sym.items():
    if sym not in profiles:
        profiles[sym] = {"gtex": gt, "tcga": {}}

payload = {
    "gtex_tissues": gtex_tissues,
    "tcga_cohorts": TCGA_COHORTS,
    "profiles": profiles,
}
with gzip.open(EXPR_OUT, "wt") as f:
    json.dump(payload, f, separators=(",", ":"))

sz_kb = os.path.getsize(EXPR_OUT) / 1024
print(f"\nDONE! Updated {EP_PATH} (recovered {n_tx_rec} ENSTs, {n_seq_rec} missing ORF AA seqs).")
print(f"Wrote {EXPR_OUT} ({sz_kb:.1f} KB, {len(profiles)} gene expression profiles across 54 GTEx tissues & 33 TCGA cancers).")
lp = next(x for x in eps if x["pep"] == "LPAPGQKPL")
print("\nVerify LPAPGQKPL after enrichment:")
for k in ["pep", "gene", "gene_biotype", "gene_desc", "ensg", "tx", "tx_name", "tx_exons", "tx_bp", "chrom", "gene_start", "gene_end", "start_hg38", "end_hg38", "strand", "source_aa_pos", "expr_key"]:
    print(f"  {k:15s}: {lp.get(k)}")
print(f"  orf_seq len    : {len(lp.get('orf_seq') or '')}")
if lp.get("expr_key") in profiles:
    p = profiles[lp["expr_key"]]
    top_tcga = sorted(p["tcga"].items(), key=lambda kv: -kv[1][0])[:6]
    print("  LPAPGQKPL top TCGA:", top_tcga)
