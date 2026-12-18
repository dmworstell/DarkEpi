#!/usr/bin/env python3
"""
Rebuild DarkEpi expression profiles (docs/data/expr_profiles.json.gz) and fix
HERV locus metadata in docs/data/epitopes.json:
  1. True exact TCGA TPM across all 33 TCGA cohorts via recount3 G026 gene_sums,
     normalizing every sample over ALL 63,856 GENCODE v26 genes using exact merged
     exonic bp lengths from recount3's human.exon_sums.G026.gtf.gz.
  2. 54-tissue GTEx normal expression from:
       - GTEx v8 median TPM (GENCODE v26)
       - GTEx v10 median TPM (GENCODE v39 API) for PCAT7 & ENSG00000286230
       - Burn et al. 2022 (PLOS Biology, 10.1371/journal.pbio.3001826, S1 Data)
         locus-specific GTEx v8 HML-2 Telescope median TPM (n=13,812) for
         ERVK-7 (1q22), ERVK-6 (7p22.1a), ERVK-18 (1q23.3), ERVK-19 (19q11).
  3. Explicit, biologically accurate quantification notes for loci absent from
     standard GRCh38 gene tables (HERV-K113 absent from GRCh38 & T2T-CHM13,
     multicopy L1HS, post-v26 ENSGs, RefSeq-only ERVPABLB-1, TE chimeras).
  4. Also exports all 90 GRCh38 HML-2 loci x 54 GTEx tissues from Burn et al. 2022
     to scratch for reuse in PanDarkDB.
"""
import gzip, io, json, os, re, statistics, time, urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import numpy as np
import openpyxl

BASE = Path("/Users/Daniel/Documents/Gemini/HML2_Work")
SCRATCH = Path("/Users/Daniel/.gemini/antigravity/brain/5c6ea73c-14e0-48a2-b947-cef77ea6225d/scratch/pancancer_hprc")
EP_PATH = BASE / "DarkEpi/docs/data/epitopes.json"
EXPR_OUT = BASE / "DarkEpi/docs/data/expr_profiles.json.gz"
BURN_OUT = SCRATCH / "burn2022_hml2_gtex54_tpm.json.gz"

TCGA_COHORTS = [
    "ACC", "BLCA", "BRCA", "CESC", "CHOL", "COAD", "DLBC", "ESCA", "GBM", "HNSC",
    "KICH", "KIRC", "KIRP", "LAML", "LGG", "LIHC", "LUAD", "LUSC", "MESO", "OV",
    "PAAD", "PCPG", "PRAD", "READ", "SARC", "SKCM", "STAD", "TGCT", "THCA", "THYM",
    "UCEC", "UCS", "UVM",
]

print("1. Loading DarkEpi epitopes & correcting verified HERV locus metadata...", flush=True)
eps = json.load(open(EP_PATH))

# Fix verified locus metadata errors discovered during HGNC/Ensembl/HPRC audit
for e in eps:
    g = e.get("gene")
    if g == "HERV-K113":
        e["alt_genome_ref"] = "Absent from GRCh38 (empty site chr19:21,658,733-21,658,734) and T2T-CHM13; present in 122/753 HPRC haplotypes (16.2%)"
        e["orf_origin"] = "HML-2 Type 2 (Rec) · HML-2_19p12b (HERV-K113, non-reference polymorphic provirus)"
        e["gene_desc"] = f"HERV-K113 — {e.get('orf')} (polymorphic HML-2 provirus at 19p12; absent from GRCh38 and T2T-CHM13)"
    elif g == "ERVK-19":
        e["alt_genome_ref"] = "GRCh38 HML-2 19q11 provirus (HGNC:39026; GENCODE v26 ENSG00000267696)"
        e["orf_origin"] = "HML-2 Type 2 (Rec) · HML-2_19q11 (ERVK-19, HGNC:39026)"
        e["gene_desc"] = f"ERVK-19 — {e.get('orf')} (endogenous retrovirus group K member 19, 19q11)"
    elif g == "ERVFC1-1":
        e["orf"] = "527 aa Env (HERV-Fc2 / ERVFC1-1, 7q36.2)"
        e["alt_genome_ref"] = "GRCh38 7q36.2 HERV-Fc2 envelope (HGNC:38137, alias envF(c)2; overlaps LINC01287 / ENSG00000234722)"
        e["orf_origin"] = "GRCh38 · Intact 7q36.2 HERV-Fc2 envelope (HGNC:38137, alias envF(c)2)"
        e["gene_desc"] = "ERVFC1-1 — endogenous retrovirus group FC1 member 1, envelope (envF(c)2 at 7q36.2)"
        if "X-linked" in (e.get("trigger_detail") or ""):
            e["trigger_detail"] = "Intact 7q36.2 HERV-Fc2 envelope (envF(c)2); quiet in adult somatic tissues and derepressed by hypomethylating agents"
    elif g == "ERVPABLB-1":
        e["orf"] = "514 aa Env (HERV-R(b) / ERVPABLB-1, 3p24.3)"
        e["alt_genome_ref"] = "GRCh38 3p24.3 HERV-R(b) envelope (HGNC:39042, RefSeq GeneID:100862693)"
        e["orf_origin"] = "GRCh38 · Intact 3p24.3 HERV-R(b) envelope (HGNC:39042, alias envR(b))"
        e["gene_desc"] = "ERVPABLB-1 — endogenous retrovirus group PABLB member 1, envelope (envR(b) at 3p24.3)"
    elif g == "ERVS71-1":
        e["orf"] = "626 aa Env (HERV-T / ERVS71-1, 19p12)"
        e["alt_genome_ref"] = "GRCh38 19p12 HERV-T envelope (HGNC:41525, ENSG00000293570)"
        e["orf_origin"] = "GRCh38 · Intact 19p12 HERV-T envelope (HGNC:41525 / ENSG00000293570)"
        e["gene_desc"] = "endogenous retrovirus group S71 member 1, envelope (envT at 19p12)"

# Collect all ENSGs to quantify in TCGA + GTEx
uniq_ensgs = sorted({e["ensg"].split(".")[0] for e in eps if e.get("ensg") and str(e["ensg"]).startswith("ENSG")})
# Add verified GENCODE v26 proxies for ERVK-19 (exact match ENSG00000267696) and ERVFC1-1 (overlapping host LINC01287 ENSG00000234722)
EXTRA_ENSGS = ["ENSG00000267696", "ENSG00000234722"]
watch_ensgs = sorted(set(uniq_ensgs) | set(EXTRA_ENSGS))
print(f"   {len(eps)} epitopes, {len(watch_ensgs)} GENCODE ENSGs queued for exact TCGA TPM.", flush=True)

# 2. Load 54-tissue GTEx v8 median TPM from local GCT
print("2. Loading 54-tissue GTEx v8 median TPM...", flush=True)
gtex_tissues = []
gtex_by_ensg = {}
gtex_src_by_ensg = {}
wanted_set = set(watch_ensgs)
with gzip.open(SCRATCH / "gtex_v8_median_tpm.gct.gz", "rt") as f:
    f.readline(); f.readline()
    hdr = f.readline().rstrip("\n").split("\t")
    gtex_tissues = hdr[2:]
    for line in f:
        tab1 = line.find("\t")
        eid = line[:tab1].split(".")[0]
        if eid in wanted_set:
            tab2 = line.find("\t", tab1 + 1)
            gtex_by_ensg[eid] = [round(float(v), 4) for v in line[tab2 + 1 :].rstrip("\n").split("\t")]
            gtex_src_by_ensg[eid] = "GTEx v8 (GENCODE v26 median TPM)"
print(f"   GTEx v8 GCT matched {len(gtex_by_ensg)}/{len(watch_ensgs)} ENSGs.", flush=True)

# Helper to map arbitrary tissue name string -> canonical index in gtex_tissues (54 tissues)
def norm_t(s):
    return re.sub(r"[^a-z0-9]", "", s.lower())

gtex_norm_idx = {norm_t(t): i for i, t in enumerate(gtex_tissues)}

# Query GTEx v10 Portal API for any ENSG missing from GTEx v8 (PCAT7, ENSG00000286230, etc.)
missing_gtex = [eid for eid in watch_ensgs if eid not in gtex_by_ensg]
print(f"   Checking GTEx v10 API for {len(missing_gtex)} missing ENSGs: {missing_gtex}", flush=True)
for eid in missing_gtex:
    try:
        req = urllib.request.Request(
            f"https://gtexportal.org/api/v2/reference/gene?geneId={eid}&gencodeVersion=v39&genomeBuild=GRCh38%2Fhg38",
            headers={"User-Agent": "DarkEpi"},
        )
        gr = json.loads(urllib.request.urlopen(req, timeout=20).read().decode()).get("data") or []
        if gr:
            gid = gr[0]["gencodeId"]
            req2 = urllib.request.Request(
                f"https://gtexportal.org/api/v2/expression/medianGeneExpression?datasetId=gtex_v10&gencodeId={gid}&itemsPerPage=100",
                headers={"User-Agent": "DarkEpi"},
            )
            mr = json.loads(urllib.request.urlopen(req2, timeout=20).read().decode()).get("data") or []
            if mr:
                vec = [0.0] * len(gtex_tissues)
                matched_n = 0
                for row in mr:
                    k = norm_t(row.get("tissueSiteDetailId", ""))
                    if k in gtex_norm_idx:
                        vec[gtex_norm_idx[k]] = round(float(row.get("median", 0.0)), 4)
                        matched_n += 1
                if matched_n >= 40:
                    gtex_by_ensg[eid] = vec
                    gtex_src_by_ensg[eid] = f"GTEx v10 (GENCODE v39 median TPM · {gid})"
                    print(f"     GTEx v10 matched {eid} -> {gid} ({matched_n}/54 tissues)", flush=True)
    except Exception as ex:
        print(f"     GTEx v10 miss {eid}: {ex}", flush=True)

# 3. Parse Burn et al. 2022 (PLOS Biology) GTEx v8 HML-2 Telescope 54-tissue TPM workbook!
print("3. Parsing Burn et al. 2022 GTEx v8 HML-2 54-tissue Telescope TPM workbook...", flush=True)
BURN_SHEET_TO_GTEX = {}
# Map each Burn sheet name (truncated at 31 Excel chars) -> canonical GTEx tissue name
for sh_raw, gtex_nm in [
    ("Adipose_Subcutaneous_TPM_HML2", "Adipose - Subcutaneous"),
    ("Adipose_Visceral_TPM_HML2", "Adipose - Visceral (Omentum)"),
    ("Adrenal_Gland_TPM_HML2", "Adrenal Gland"),
    ("Artery_Aorta_TPM_HML2", "Artery - Aorta"),
    ("Artery_Coronary_TPM_HML2", "Artery - Coronary"),
    ("Artery_Tibial_TPM_HML2", "Artery - Tibial"),
    ("Bladder_TPM_HML2", "Bladder"),
    ("Brain_Amygdala_TPM_HML2", "Brain - Amygdala"),
    ("Brain_Anterior_cingulate_cortex", "Brain - Anterior cingulate cortex (BA24)"),
    ("Brain_Caudate_TPM_HML2", "Brain - Caudate (basal ganglia)"),
    ("Brain_Cerebellar_Hemisphere_TPM", "Brain - Cerebellar Hemisphere"),
    ("Brain_Cerebellum_TPM_HML2", "Brain - Cerebellum"),
    ("Brain_Cortex_TPM_HML2", "Brain - Cortex"),
    ("Brain_Frontal_Cortex_TPM_HML2", "Brain - Frontal Cortex (BA9)"),
    ("Brain_Hippocampus_TPM_HML2", "Brain - Hippocampus"),
    ("Brain_Hypothalamus_TPM_HML2", "Brain - Hypothalamus"),
    ("Brain_Nucleus_accumbens_TPM_HML", "Brain - Nucleus accumbens (basal ganglia)"),
    ("Brain_Putamen_TPM_HML2", "Brain - Putamen (basal ganglia)"),
    ("Brain_Spinal_cord_TPM_HML2", "Brain - Spinal cord (cervical c-1)"),
    ("Brain_Substantia_nigra_TPM_HML2", "Brain - Substantia nigra"),
    ("Breast_Mammary_Tissue_TPM_HML2", "Breast - Mammary Tissue"),
    ("Cells_Cultured_fibroblasts_TPM_", "Cells - Cultured fibroblasts"),
    ("Cells_EBV-transformed_lymphocyt", "Cells - EBV-transformed lymphocytes"),
    ("Cervix_Ectocervix_TPM_HML2", "Cervix - Ectocervix"),
    ("Cervix_Endocervix_TPM_HML2", "Cervix - Endocervix"),
    ("Colon_Sigmoid_TPM_HML2", "Colon - Sigmoid"),
    ("Colon_Transverse_TPM_HML2", "Colon - Transverse"),
    ("Esophagus_Gastroesophageal_Junc", "Esophagus - Gastroesophageal Junction"),
    ("Esophagus_Mucosa_TPM_HML2", "Esophagus - Mucosa"),
    ("Esophagus_Muscularis_TPM_HML2", "Esophagus - Muscularis"),
    ("Fallopian_Tube_TPM_HML2", "Fallopian Tube"),
    ("Heart_Atrial_Appendage_TPM_HML2", "Heart - Atrial Appendage"),
    ("Heart_Left_Ventricle_TPM_HML2", "Heart - Left Ventricle"),
    ("Kidney_Cortex_TPM_HML2", "Kidney - Cortex"),
    ("Liver_TPM_HML2", "Liver"),
    ("Lung_TPM_HML2", "Lung"),
    ("Minor_Salivary_Gland_TPM_HML2", "Minor Salivary Gland"),
    ("Muscle_Skeletal_TPM_HML2", "Muscle - Skeletal"),
    ("Nerve_Tibial_TPM_HML2", "Nerve - Tibial"),
    ("Ovary_TPM_HML2", "Ovary"),
    ("Pancreas_TPM_HML2", "Pancreas"),
    ("Pituitary_TPM_HML2", "Pituitary"),
    ("Prostate_TPM_HML2", "Prostate"),
    ("Skin_Not_Sun_Exposed_TPM_HML2", "Skin - Not Sun Exposed (Suprapubic)"),
    ("Skin_Sun_Exposed_TPM_HML2", "Skin - Sun Exposed (Lower leg)"),
    ("Small_Intestine_Terminal_Ileum_", "Small Intestine - Terminal Ileum"),
    ("Spleen_TPM_HML2", "Spleen"),
    ("Stomach_TPM_HML2", "Stomach"),
    ("Testis_TPM_HML2", "Testis"),
    ("Thyroid_TPM_HML2", "Thyroid"),
    ("Uterus_TPM_HML2", "Uterus"),
    ("Vagina_TPM_HML2", "Vagina"),
    ("Whole_Blood_TPM_HML2", "Whole Blood"),
]:
    idx = gtex_tissues.index(gtex_nm)
    BURN_SHEET_TO_GTEX[sh_raw] = idx

SKIP_BURN_ROWS = {"Donor Mean", "Donor SD", "Donor Total>1", "GAPDH", "ACTB", "None", ""}
wb = openpyxl.load_workbook(SCRATCH / "burn2022_S1_Data.xlsx", read_only=True, data_only=True)
burn_med = {}   # locus -> [54 median TPMs]
burn_mean = {}  # locus -> [54 mean TPMs]
for sh_name in wb.sheetnames[1:]:
    t_idx = BURN_SHEET_TO_GTEX.get(sh_name)
    if t_idx is None:
        continue  # Cells_Leukemia_Cell_Line_TPM_HM (not one of the 54 standard GTEx v8 GCT tissues; Kidney - Medulla absent in Burn)
    ws = wb[sh_name]
    for r_i, row in enumerate(ws.iter_rows(values_only=True)):
        if r_i == 0 or not row or not row[0]:
            continue
        loc = str(row[0]).strip()
        if loc in SKIP_BURN_ROWS:
            continue
        vals = [float(v) for v in row[1:] if isinstance(v, (int, float))]
        if not vals:
            continue
        if loc not in burn_med:
            burn_med[loc] = [0.0] * len(gtex_tissues)
            burn_mean[loc] = [0.0] * len(gtex_tissues)
        burn_med[loc][t_idx] = round(statistics.median(vals), 4)
        burn_mean[loc][t_idx] = round(statistics.mean(vals), 4)
wb.close()
print(f"   Parsed Burn et al. 2022 GTEx Telescope TPM for {len(burn_med)} GRCh38 HML-2 loci across {len(BURN_SHEET_TO_GTEX)} GTEx tissues.", flush=True)

with gzip.open(BURN_OUT, "wt") as f:
    json.dump({"gtex_tissues": gtex_tissues, "median_tpm": burn_med, "mean_tpm": burn_mean}, f, separators=(",", ":"))
print(f"   Saved {BURN_OUT} ({BURN_OUT.stat().st_size/1024:.1f} KB) for PanDarkDB reuse.", flush=True)

# 4. Compute EXACT 33-cohort TCGA TPM (all 63,856 GENCODE v26 genes in denominator!)
print("4. Computing exact 33-cohort TCGA TPM (full 63,856-gene denominator) via recount3...", flush=True)
bp_map = json.load(open(SCRATCH / "gencode_v26_gene_bp_lengths.json"))
bp_nodot = {k.split(".")[0]: float(v) for k, v in bp_map.items()}
watch_set = set(watch_ensgs)

def eval_tcga_tpm(cohort):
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
        gs_raw = urllib.request.urlopen(f"{base}/gene_sums/{suf}/{cohort}/tcga.gene_sums.{cohort}.G026.gz", timeout=150).read()
        kept = {}
        denom = None
        t_mask = n_mask = None
        with gzip.open(io.BytesIO(gs_raw), "rt") as f:
            for l in f:
                if l.startswith("##"):
                    continue
                if l.startswith("gene_id"):
                    samps = l.rstrip("\n").split("\t")[1:]
                    t_mask = np.array([s in is_tum for s in samps], dtype=bool)
                    n_mask = np.array([s in is_norm for s in samps], dtype=bool)
                    denom = np.zeros(len(samps), dtype=np.float64)
                    continue
                tab = l.find("\t")
                gid_full = l[:tab]
                gid = gid_full.split(".")[0]
                bp = bp_map.get(gid_full) or bp_nodot.get(gid)
                if not bp:
                    continue
                vals = np.fromstring(l[tab + 1 :], sep="\t", dtype=np.float64)
                rate = vals / float(bp)
                denom += rate
                if gid in watch_set:
                    kept[gid] = rate
        valid_t = t_mask & (denom > 0)
        valid_n = n_mask & (denom > 0)
        n_t = int(valid_t.sum())
        n_n = int(valid_n.sum())
        out = {}
        for gid, rate in kept.items():
            t_tpm = 1e6 * rate[valid_t] / denom[valid_t]
            pct1 = round(100.0 * float(np.mean(t_tpm >= 1.0)), 1)
            t_med = round(float(np.median(t_tpm)), 2)
            t_p90 = round(float(np.percentile(t_tpm, 90)), 2)
            if n_n >= 3:
                n_tpm = 1e6 * rate[valid_n] / denom[valid_n]
                n_p90 = round(float(np.percentile(n_tpm, 90)), 2)
            else:
                n_p90 = -1
            out[gid] = [pct1, t_med, t_p90, n_p90, n_t, n_n]
        return cohort, out
    except Exception as ex:
        print(f"   WARN {cohort} failed: {ex}", flush=True)
        return cohort, {}

tcga_by_ensg = {eid: {} for eid in watch_ensgs}
t0 = time.time()
with ThreadPoolExecutor(max_workers=8) as ex:
    futs = [ex.submit(eval_tcga_tpm, c) for c in TCGA_COHORTS]
    done_n = 0
    for fut in as_completed(futs):
        coh, res = fut.result()
        done_n += 1
        for gid, stats in res.items():
            tcga_by_ensg[gid][coh] = stats
        if done_n % 6 == 0 or done_n == len(TCGA_COHORTS):
            print(f"   TCGA exact TPM cohorts done: {done_n}/{len(TCGA_COHORTS)} ({time.time()-t0:.1f}s)", flush=True)

# 5. Assemble unified profiles dict (with exact source & caveat annotations!)
profiles = {}
for eid in uniq_ensgs:
    gt = gtex_by_ensg.get(eid)
    tc = tcga_by_ensg.get(eid) or {}
    if gt or tc:
        prof = {}
        if gt:
            prof["gtex"] = gt
            prof["gtex_src"] = gtex_src_by_ensg.get(eid, "GTEx v8 (GENCODE v26 median TPM)")
        if tc:
            prof["tcga"] = tc
            prof["tcga_src"] = "TCGA Pan-Cancer (33 cohorts · recount3 exact TPM)"
        profiles[eid] = prof

# Add special locus-specific HERV / TE & non-G026 profiles!
profiles["HERV-K113"] = {
    "tcga": {},
    "gtex": None,
    "tcga_note": (
        "Not quantifiable in standard GRCh38 TCGA RNA-seq gene tables (recount3/GDC). "
        "HERV-K113 (19p12b) is a polymorphic non-reference HML-2 insertion absent from both GRCh38 "
        "(empty pre-integration site chr19:21,658,733-21,658,734) and T2T-CHM13, present in 122/753 HPRC haplotypes (16.2%; "
        "~14.5% global carrier frequency). Reads from K113-positive tumors either fail to align or multimap to closely related "
        "GRCh38 HML-2 proviruses (7p22.1, 19q11, 6q14.1). Measuring K113 in TCGA requires carrier genotyping plus re-alignment "
        "to a K113-augmented or pangenome reference."
    ),
    "gtex_note": (
        "Not quantifiable in GTEx v8/v10 or GRCh38 Telescope atlases (Burn et al. 2022 explicitly excluded polymorphic non-reference "
        "proviruses because hg38 lacks the K113 insertion). Note: the locus named '19p12b' in Burn et al. 2022 S1 Data corresponds "
        "to a distinct hg38-present 19p12 locus, not HERV-K113. Healthy-tissue safety therefore remains unmeasured in GTEx and must be "
        "evaluated directly in genotyped K113-positive donors."
    ),
}

profiles["ERVK-7"] = {
    "gtex": burn_med["1q22"],
    "gtex_src": "GTEx v8 HML-2 Locus Atlas (Burn et al. 2022 PLOS Biol · Telescope median TPM, n=13,812, 53 tissues)",
    "gtex_note": "Locus-specific Telescope TPM for HML-2 1q22 (K102) across 13,812 GTEx v8 samples (Burn et al. 2022; Kidney - Medulla not profiled). Broadly transcribed across normal adult somatic tissues (median 5-10 TPM in fibroblasts, spleen, small intestine, adipose, breast; >=1 TPM in 50/54 tissue sheets). Spliced Np9 translation may be more restricted than total proviral RNA, so check protein/immunopeptidome evidence.",
    "tcga": {},
    "tcga_note": "Not annotated as an independent GENCODE v26 gene in recount3/GDC TCGA (overlaps sense-strand pseudogene locus RP11-29H23.5 / GON4L pseudogene, which is excluded here to avoid host-gene confounding). Pan-cancer locus-specific TCGA quantification requires repeat-aware EM assignment (e.g. Telescope) on controlled-access BAMs.",
}

profiles["ERVK-6"] = {
    "gtex": burn_med["7p22.1a"],
    "gtex_src": "GTEx v8 HML-2 Locus Atlas (Burn et al. 2022 PLOS Biol · Telescope median TPM for 7p22.1a, n=13,812)",
    "gtex_note": "Locus-specific Telescope median TPM for the primary intact copy 7p22.1a (K108a) across 13,812 GTEx v8 samples (Burn et al. 2022); adjacent tandem copy 7p22.1b is lower across all tissues (max median 0.28 TPM in fibroblasts). Constitutive baseline transcription (~1.3-2.0 TPM) is present in Testis, Cerebellum, Fibroblasts, Pituitary, and Thyroid.",
    "tcga": {},
    "tcga_note": "Not annotated in GENCODE v26 gene_sums (recount3/GDC TCGA). Because 7p22.1 is a tandem HML-2 duplication sharing >98% sequence identity with other young LTR5_Hs proviruses, locus-specific TCGA quantification requires repeat-aware EM reassignment (e.g. Telescope) on controlled-access BAMs.",
}

profiles["ERVK-18"] = {
    "gtex": burn_med["1q23.3"],
    "gtex_src": "GTEx v8 HML-2 Locus Atlas (Burn et al. 2022 PLOS Biol · Telescope median TPM for 1q23.3, n=13,812)",
    "gtex_note": "Locus-specific Telescope median TPM for HML-2 1q23.3 (K18 / K110, antisense inside CD48 intron 1) across 13,812 GTEx v8 samples (Burn et al. 2022). Highest in Testis (3.37 TPM), EBV-LCLs (2.80 TPM), and Spleen (1.16 TPM); induced by IFN-alpha.",
    "tcga": {},
    "tcga_note": "Not independently quantified in GENCODE v26 gene_sums (recount3/GDC TCGA; embedded antisense inside CD48 intron 1). Pan-cancer locus-specific TCGA quantification requires strand-aware Telescope/EM assignment on controlled-access BAMs.",
}

profiles["ERVK-19"] = {
    "gtex": burn_med["19q11"],
    "gtex_src": "GTEx v8 HML-2 Locus Atlas (Burn et al. 2022 PLOS Biol · Telescope median TPM for 19q11, n=13,812)",
    "gtex_note": "Locus-specific Telescope median TPM for HML-2 19q11 (ERVK-19) across 13,812 GTEx v8 samples (Burn et al. 2022); concordant with GENCODE v26 ENSG00000267696 (max GTEx median <=0.11 TPM). Quiet across normal adult tissues.",
    "tcga": tcga_by_ensg.get("ENSG00000267696") or {},
    "tcga_src": "TCGA Pan-Cancer (33 cohorts · recount3 exact TPM via GENCODE v26 ENSG00000267696 at chr19:27,638,483-27,646,483)",
}

profiles["ERVFC1-1"] = {
    "gtex": gtex_by_ensg.get("ENSG00000234722"),
    "gtex_src": "GTEx v8 (GENCODE v26 median TPM via overlapping host transcript LINC01287 / ENSG00000234722)",
    "gtex_note": "Quantified via overlapping same-strand GENCODE v26 gene LINC01287 (ENSG00000234722, chr7:153,399,920-153,413,963 -, exons directly span ERVFC1-1 / envF(c)2). Quiet across adult somatic organs (max somatic median 0.235 TPM in skin; 0.552 TPM in testis).",
    "tcga": tcga_by_ensg.get("ENSG00000234722") or {},
    "tcga_src": "TCGA Pan-Cancer (33 cohorts · recount3 exact TPM via overlapping host LINC01287 / ENSG00000234722)",
}

profiles["ERVPABLB-1"] = {
    "tcga": {},
    "gtex": None,
    "tcga_note": "ERVPABLB-1 (envR(b) at 3p24.3, HGNC:39042) is annotated in RefSeq (GeneID:100862693) but lacks an Ensembl/GENCODE gene model, so it is absent from recount3 G026 TCGA gene_sums.",
    "gtex_note": "Absent from GTEx v8/v10 GENCODE gene tables because ERVPABLB-1 has no Ensembl ENSG annotation; requires locus-level Telescope/RepeatMasker quantification on raw BAMs.",
}

profiles["ERVS71-1"] = {
    "tcga": {},
    "gtex": None,
    "tcga_note": "ERVS71-1 (envT at 19p12, ENSG00000293570) was added to Ensembl/GENCODE after release v26 and is therefore absent from recount3 G026 TCGA gene_sums (note: overlapping antisense pseudogene ZNF826P is excluded to avoid strand confounding).",
    "gtex_note": "ENSG00000293570 was added after GENCODE v39 and is not yet included in GTEx v8 or GTEx v10 gene TPM tables.",
}

profiles["LINE-1 (L1HS)"] = {
    "tcga": {},
    "gtex": None,
    "tcga_note": "Multi-copy human-specific LINE-1 (L1HS) family (>100 active copies in GRCh38; 1,341 dual-intact loci across HPRC haplotypes) cannot be assigned to a single GENCODE gene in recount3/GDC TCGA. By ORF1p immunohistochemistry and TE-aware RNA-seq, L1HS is reactivated in 40-70% of epithelial cancers (esophageal, HNSCC, lung squamous, colorectal, ovarian, pancreatic).",
    "gtex_note": "Multi-copy L1HS retrotransposons are not quantified as a single gene in GTEx v8/v10 gene tables; normal adult somatic tissues silence L1HS promoters via DNA methylation and KRAB-ZNF/HUSH complexes.",
}

profiles["THE1B_chr2_113M"] = {
    "tcga": {},
    "gtex": None,
    "tcga_note": "Unannotated radiation-induced THE1B TE-chimeric exon (chr2:113,052,987-113,054,183 -, 2q14.1) discovered in irradiated GBM models; absent from GENCODE v26 gene_sums.",
    "gtex_note": "Not annotated in GENCODE v26/v39 GTEx gene tables; silent in healthy adult organs and specifically induced by fractionated radiotherapy in GBM cell lines (A172, LN229).",
}

profiles["ENSG00000298500"] = {
    "tcga": {},
    "gtex": None,
    "tcga_note": "HERV9NC->ENSG00000298500 (chr4:102,216,945-102,247,776 +, 4q24) was added in recent GENCODE builds (post-v26) and is absent from recount3 G026 TCGA gene_sums.",
    "gtex_note": "ENSG00000298500 is absent from GTEx v8 (GENCODE v26) and GTEx v10 (GENCODE v39); induced as a radiation-responsive TE chimera in GBM models (A172, LN229).",
}

# Attach explicit note for ENSG00000286230 (has GTEx v10, lacks recount3 G026 TCGA)
if "ENSG00000286230" in profiles and not profiles["ENSG00000286230"].get("tcga"):
    profiles["ENSG00000286230"]["tcga_note"] = (
        "ENSG00000286230 (19q13.42) was added to GENCODE after release v26 and is therefore absent from recount3 G026 TCGA gene_sums "
        "(GTEx v10 GENCODE v39 54-tissue normal profile shown below)."
    )

# Wire expr_key for ALL 358 epitopes so ZERO epitopes silently drop the expression section!
GENE_TO_PROF = {
    "HERV-K113": "HERV-K113",
    "ERVK-7": "ERVK-7",
    "ERVK-6": "ERVK-6",
    "ERVK-18": "ERVK-18",
    "ERVK-19": "ERVK-19",
    "ERVFC1-1": "ERVFC1-1",
    "ERVPABLB-1": "ERVPABLB-1",
    "ERVS71-1": "ERVS71-1",
    "LINE-1 (L1HS)": "LINE-1 (L1HS)",
    "THE1B_chr2_113M": "THE1B_chr2_113M",
    "HERV9NC->ENSG00000298500": "ENSG00000298500",
}
for e in eps:
    g = e.get("gene") or ""
    eid = (e.get("ensg") or "").split(".")[0]
    if g in GENE_TO_PROF:
        e["expr_key"] = GENE_TO_PROF[g]
    elif eid and eid in profiles:
        e["expr_key"] = eid
    else:
        e["expr_key"] = ""

# Save updated epitopes.json & expr_profiles.json.gz
with open(EP_PATH, "w") as f:
    json.dump(eps, f, separators=(",", ":"))

payload = {
    "unit": "TPM",
    "gtex_tissues": gtex_tissues,
    "tcga_cohorts": TCGA_COHORTS,
    "profiles": profiles,
}
with gzip.open(EXPR_OUT, "wt") as f:
    json.dump(payload, f, separators=(",", ":"))

n_with_gtex = sum(1 for e in eps if (profiles.get(e["expr_key"]) or {}).get("gtex"))
n_with_tcga = sum(1 for e in eps if (profiles.get(e["expr_key"]) or {}).get("tcga"))
n_with_any  = sum(1 for e in eps if e["expr_key"] in profiles)
print(f"\nDONE! Wrote {EXPR_OUT} ({EXPR_OUT.stat().st_size/1024:.1f} KB, {len(profiles)} profiles).")
print(f"Epitope coverage (n={len(eps)}): GTEx chart={n_with_gtex}, TCGA exact TPM chart={n_with_tcga}, Express/quantification panel={n_with_any}/{len(eps)}")
for check_g in ["LPAPGQKPL", "AYVPFPPLI", "QVYPTAPKR", "GPARKNPAL"]:
    matches = [x for x in eps if x["pep"] == check_g]
    for m in matches:
        p = profiles.get(m["expr_key"], {})
        tc = p.get("tcga") or {}
        top_tc = sorted(tc.items(), key=lambda kv: -kv[1][0])[:3]
        gt = p.get("gtex") or []
        print(f"  {m['pep']} ({m['gene']}, key={m['expr_key']}): tcga_cohorts={len(tc)} top={top_tc} | gtex_max={max(gt) if gt else None}")
