#!/usr/bin/env python3
"""
Build DarkEpi production data bundle (static GitHub Pages JSON + FastAPI server backend).
Packs:
  1. Curated Constitutive Pan-Cancer + HPRC Aim (a) + Radiation-Triggered (ERVV-2 / GBM-RT) target atlas
     with TCGA survival/immune/HLA-A correlations, GTEx, Roadmap 345-sample hESC/vital safety,
     postnatal thymus mTEC (GSE281832), alias-checked literature & vascular safety flags.
  2. Real observed + Prosit 2020 HCD MS2 mirror spectra (OD5P VFLKFSRRF, LSRLPSIAF vs LRLAEALAF;
     THP-1 ERVH-3 SRLPSLFLL z=2+ and z=1+; canonical controls).
  3. 4-digit TRON TCLP HLA-I genotypes + verified AWS S3 Aim (a) genotypes + NetMHCpan 4.1 EL
     Strong Binder epitope matrix across priority CCLE cell lines.
  4. Global + 5-superpopulation HLA-I allele frequencies (12 major alleles) for live HPRC x HLA-I
     true patient coverage calculations.
"""
import json
import os
import urllib.request

BASE = "/Users/Daniel/Documents/Gemini/HML2_Work"
SCRATCH = "/Users/Daniel/.gemini/antigravity/brain/5c6ea73c-14e0-48a2-b947-cef77ea6225d/scratch"
PANC = f"{SCRATCH}/pancancer_hprc"
OUT = f"{BASE}/DarkEpi/docs/data"
os.makedirs(OUT, exist_ok=True)

def load_j(path):
    t = open(path).read()
    i = min((idx for idx in (t.find("{"), t.find("[")) if idx >= 0), default=0)
    return json.loads(t[i:])

def save_j(name, obj):
    p = f"{OUT}/{name}"
    with open(p, "w") as w:
        json.dump(obj, w, separators=(",", ":"))
    print(f"  wrote {name:30s} ({os.path.getsize(p)/1e3:6.1f} KB)")

tcga_audit = load_j(f"{PANC}/tcga_clinical_immune_audit.json")
roadmap = load_j(f"{PANC}/roadmap_hesc_thymus_fetal_safety.json")
thymus = load_j(f"{PANC}/human_mtec_thymus_verified.json")
hla12 = load_j(f"{PANC}/global_hla12_coverage.json")
ccle_hla = load_j(f"{PANC}/ccle_tclp_hla_types.json")
ccle_mat = load_j(f"{PANC}/ccle_hla_epitope_matrix.json")
ccle_gt = load_j(f"{PANC}/ccle_aim_a_genotypes_verified.json")
ccle_expr = load_j(f"{PANC}/ccle_1019_celllines_leads.json")
od5p_spec = load_j(f"{PANC}/od5p_prosit_spectra.json")
od5p_res = load_j(f"{PANC}/od5p_prosit_mirror_results.json")
thp1_spec = load_j(f"{PANC}/thp1_true_spectra.json")
thp1_res = load_j(f"{PANC}/thp1_prosit_mirror_results.json")

# Index TCGA clinical by gene
tcga_by_gene = {}
for row in tcga_audit:
    tcga_by_gene.setdefault(row["gene"], []).append(row)

# 1. Master Target Atlas (Constitutive Pan-Cancer + HPRC Aim (a) + Radiation-Inducible Track B!)
targets = [
    {
        "id": "RP11-297P16.4", "ensg": "ENSG00000250920", "aliases": ["HERVH/LTR7Y"],
        "track": "Constitutive Pan-Cancer", "tier": "Tier 1", "priority": 1,
        "cancers": "HNSC 47%, ESCA 29%, LUSC 20%, COAD 14%",
        "primary_cancer": "HNSC", "prev_pct": 47, "p90_rpkm": 25.4, "max_rpkm": 182.0,
        "orf_name": "42 aa ATG (nuORFdb)", "orf_seq": "MLLTQSLFAGLFTLTRVKFGAVTRIGGPPLGDQSPVLLHFAL",
        "hprc_global": 100.0, "hprc_anc": {"AFR": 100.0, "AMR": 100.0, "EAS": 100.0, "EUR": 100.0, "SAS": 100.0},
        "hla12_cov": 91.3, "gtex_som": 0.00, "tcga_norm_p90": 0.59, "roadmap_max": 0.19,
        "thymus_mtec_hi": "Not in HGNC subset", "ribo_evidence": "nuORFdb Ribo-seq (1.4 TPM HCT116, 0.0 normal)",
        "ms_evidence": "Not yet detected in ungenotyped DDA (targeted PRM ready)",
        "clinical_highlight": "COAD HR=1.59 (p=0.046, Stage III/IV 59% vs 40%); marks immune-cold HNSC (CD8A rho=-0.31) with intact HLA-A (556)",
        "literature": "1 paper (Biomedicines 2025, PMID 40149594): drives NSCLC invasion/metastasis via miR-145-5p/MMP-2/9. Zero HNSC/GI or antigen papers.",
        "safety_verdict": "CLEAN", "safety_notes": "Cleanest normal ceiling on list (0.00 GTEx som & testis, 0.19 Roadmap max, no normal-tissue function).",
        "hero_epitopes": [
            {"pep": "SLFAGLFTL", "hla": "HLA-A*02:01", "el": 0.02, "d_il": 2, "status": "SAFE", "closest": "SLFEGLFSL (SLIT2)"},
            {"pep": "LGDQSPVLL", "hla": "HLA-C*08:02 / C*04:01", "el": 0.02, "d_il": 2, "status": "SAFE", "closest": "LGDLSAVLL (CYP2J2)"},
            {"pep": "GLFTLTRVK", "hla": "HLA-A*03:01", "el": 0.06, "d_il": 2, "status": "SAFE", "closest": "LLFTLTRVL (GNRHR)"},
        ],
        "ccle_top": ["2313287 (STAD 246)", "DV-90 (LUNG 213)", "HPAC (PAAD 191)", "LS180 (COAD 155)"],
        "tcga_rows": tcga_by_gene.get("RP11-297P16.4", []),
    },
    {
        "id": "LINC00520", "ensg": "ENSG00000258791", "aliases": ["LEENE", "LASSIE", "LENT", "C14orf34"],
        "track": "Constitutive Pan-Cancer", "tier": "Tier 1", "priority": 2,
        "cancers": "SKCM 51%, ESCA 16%, HNSC 15%, STAD 12%",
        "primary_cancer": "SKCM", "prev_pct": 51, "p90_rpkm": 24.1, "max_rpkm": 117.0,
        "orf_name": "48 aa ORF (MS-proven) + 85 aa c14norep56",
        "orf_seq": "MVFLKFSRRFQKLDWAQEYV",
        "hprc_global": 100.0, "hprc_anc": {"AFR": 100.0, "AMR": 100.0, "EAS": 100.0, "EUR": 100.0, "SAS": 100.0},
        "hla12_cov": 89.6, "gtex_som": 0.12, "tcga_norm_p90": 0.93, "roadmap_max": 0.58,
        "thymus_mtec_hi": "3.0 counts (near-zero)", "ribo_evidence": "8x tumor-enriched Ribo-seq (5.3 TPM Mel2 vs 0.64 HMel1)",
        "ms_evidence": "DIRECT HLA-I MS PROVEN (2 peptides in OD5P melanoma): VFLKFSRRF (Prosit cos=0.989, replicated in DAC) & LSRLPSIAF (cos=0.963)",
        "clinical_highlight": "SKCM worse overall survival HR=1.34 (p=0.027), intact high HLA-A (median 772)",
        "literature": "41+ papers: melanoma MITF-driven LENT suppresses autophagy (PMID 41419583); endothelial LEENE/LASSIE induced by shear stress via KLF2/4 (PMID 29348663).",
        "safety_verdict": "GATE", "safety_notes": "Two mandatory checks: (1) verify flow-stressed normal arterial endothelial cells (LEENE) do not translate the 48 aa ORF; (2) SKIP 85 aa LSRLPSIAF (d_IL=1 to hepatocyte AGMO 355 nTPM) and FLLPIKPVL (d_IL=1 to NFKB2).",
        "hero_epitopes": [
            {"pep": "VFLKFSRRF", "hla": "HLA-A*24:02 / A*23:01", "el": 0.06, "d_il": 3, "status": "SAFE", "closest": "VLLKNSRRL (ZBTB43)"},
            {"pep": "KLDWAQEYV", "hla": "HLA-A*02:01 / C*05:01", "el": 0.06, "d_il": 3, "status": "SAFE", "closest": "KLTRAQEKV (BIN1)"},
            {"pep": "LSRLPSIAF", "hla": "HLA-B*15:01 / B*57:01", "el": 0.24, "d_il": 1, "status": "CAUTION", "closest": "LSRLPSLFF (AGMO, hepatocytes 355 nTPM)"},
            {"pep": "FLLPIKPVL", "hla": "HLA-A*02:01", "el": 0.02, "d_il": 1, "status": "CAUTION", "closest": "FSLPLKPVL (NFKB2, ubiquitous)"},
        ],
        "ccle_top": ["C32 (SKCM 34, A*02:01)", "HS936T (SKCM 25, A*02:01)", "SUP-M2 (ALCL 43)"],
        "tcga_rows": tcga_by_gene.get("LINC00520", []),
    },
    {
        "id": "ERVH-3", "ensg": "ENSG00000232593", "aliases": ["RP11-301G19.1", "AL713998.1", "HERVH/LTR7C"],
        "track": "Constitutive Pan-Cancer", "tier": "Tier 1", "priority": 3,
        "cancers": "LAML 18%, OV 13%",
        "primary_cancer": "LAML", "prev_pct": 18, "p90_rpkm": 4.0, "max_rpkm": 397.0,
        "orf_name": "129 aa c6norep134 (100% HPRC) + 99 aa c6norep136",
        "orf_seq": "",
        "hprc_global": 100.0, "hprc_anc": {"AFR": 100.0, "AMR": 100.0, "EAS": 100.0, "EUR": 100.0, "SAS": 100.0},
        "hla12_cov": 91.1, "gtex_som": 0.04, "tcga_norm_p90": 0.05, "roadmap_max": 0.68,
        "thymus_mtec_hi": "Not in HGNC subset", "ribo_evidence": "GENCODE + nuORFdb Ribo-seq (2.5/1.2 TPM HCT116, 0.0 normal)",
        "ms_evidence": "Prosit-confirmed SRLPSLFLL (cos=0.987 z=2+, 0.983 z=1+, d_IL=2) in PXD015039 w632_filter2 (caveat: 49% P2=R HLA-B*27 motif carryover; re-confirm on EM-2)",
        "clinical_highlight": "Strongest mortality signal across all 8 cohorts: LAML HR=2.72 (p=0.0026) with intact HLA-A/B2M",
        "literature": "Zero PubMed AML papers; under RP11-301G19.1 (IUBMB Life 2024, PMID 38651683) induced by BMP7/SMAD1/9 in vascular smooth muscle cells (VSMCs).",
        "safety_verdict": "GATE", "safety_notes": "Check BMP7-stimulated primary human VSMCs for ORF translation; confirm SRLPSLFLL on clean EM-2 / THP-1 without B*27 carryover.",
        "hero_epitopes": [
            {"pep": "SPATLYPSL", "hla": "HLA-B*07:02", "el": 0.02, "d_il": 2, "status": "SAFE", "closest": "SPAALSPSL (ARHGEF5)"},
            {"pep": "WSHPPAATL", "hla": "HLA-C*03:03", "el": 0.01, "d_il": 2, "status": "SAFE", "closest": "WSPPPAAVL (SCARB1)"},
            {"pep": "YSRSPATLY", "hla": "HLA-B*15:11 / C*12:02", "el": 0.03, "d_il": 3, "status": "SAFE", "closest": "YSRSPTALR (ELOVL7)"},
            {"pep": "SRLPSLFLL", "hla": "HLA-B*27:05 / C*07:02", "el": 0.01, "d_il": 2, "status": "SAFE", "closest": "SRLDRLFLL (BTAF1)"},
        ],
        "ccle_top": ["EM-2 (AML 777, B*07:02/C*07:02)", "MOLM-16 (AML 493)", "THP-1 (AML 377)"],
        "tcga_rows": tcga_by_gene.get("ERVH-3", []),
    },
    {
        "id": "RP4-718J7.4", "ensg": "ENSG00000227297", "aliases": ["MLT1D/K", "Aim (a) -7 bp 120 aa Fusion"],
        "track": "HPRC Non-Reference (Aim a)", "tier": "Tier 1B", "priority": 4,
        "cancers": "SKCM 39%",
        "primary_cancer": "SKCM", "prev_pct": 39, "p90_rpkm": 14.8, "max_rpkm": 106.0,
        "orf_name": "120 aa Aim (a) -7 bp Fusion (20% EUR) + 67 aa Ref (100%)",
        "orf_seq": "MLRAGRRVYRGTHGHFGFEWPKPSSPGSGTMVNVFAHATGESRDTHVQEWLDPEAQAFLSGFFLSSSLMSLSPQGPSHRRLKKKKKKTKPCMGSCENLKPDTAQKTYEATGSGLEWKAE",
        "hprc_global": 8.01, "hprc_anc": {"AFR": 5.0, "AMR": 5.7, "EAS": 7.8, "EUR": 20.0, "SAS": 4.2},
        "hla12_cov": 95.3, "gtex_som": 0.00, "tcga_norm_p90": 0.01, "roadmap_max": 0.19,
        "thymus_mtec_hi": "Not in HGNC subset", "ribo_evidence": "nuORFdb Ribo-seq on ref 67/98/53 aa ORFs; Aim (a) 120 aa verified in HS294T (42 CIGAR 7D RNA-seq reads)",
        "ms_evidence": "Invisible to GRCh38 MS; ready for HS294T vs WM983B isogenic PRM-MS",
        "clinical_highlight": "Highest median HLA-A in SKCM (796), completely uncharacterized (0 PubMed papers)",
        "literature": "Zero standalone PubMed papers; appears only as unnamed row in melanoma drug-resistance RNA profiles.",
        "safety_verdict": "CLEAN", "safety_notes": "0.00 GTEx som, 0.01 matched norm, 0.19 Roadmap max; all 4 hero epitopes pass d_IL >= 2. Verified carrier HS294T + isogenic HOM_REF control WM983B.",
        "hero_epitopes": [
            {"pep": "FLSSSLMSL", "hla": "HLA-A*02:01 / B*08:01 / C*07:02", "el": 0.03, "d_il": 2, "status": "SAFE", "closest": "FLTSSLMNL (BLTP3B)"},
            {"pep": "EATGSGLEW", "hla": "HLA-A*25:01", "el": 0.03, "d_il": 2, "status": "SAFE", "closest": "EAEGSGLGW (COL15A1)"},
            {"pep": "KPDTAQKTY", "hla": "HLA-A*01:01 / B*07:02", "el": 0.29, "d_il": 3, "status": "SAFE", "closest": "KPLTAQQTT (FN1)"},
            {"pep": "SRDTHVQEW", "hla": "HLA-C*07:01 / C*07:02", "el": 0.03, "d_il": 3, "status": "SAFE", "closest": "SRYSHVQEV (USP9Y)"},
        ],
        "ccle_top": ["HS294T (37 RPKM, 42 7D reads!)", "UACC-62 (A*02:01, del7)", "MEL-JUSO (51)", "WM983B (48, HOM_REF ctrl)"],
        "tcga_rows": tcga_by_gene.get("RP4-718J7.4", []),
    },
    {
        "id": "RP4-566L20.1", "ensg": "ENSG00000279597", "aliases": ["Aim (a) African-Enriched 102 aa"],
        "track": "HPRC Non-Reference (Aim a)", "tier": "Tier 1B", "priority": 5,
        "cancers": "LAML 23%",
        "primary_cancer": "LAML", "prev_pct": 23, "p90_rpkm": 1.8, "max_rpkm": 5.5,
        "orf_name": "102 aa Aim (a) Non-Ref ORF (74.3% AFR vs 15.0% EUR)",
        "orf_seq": "MVFVRRHPTQPSQALGTHRGAGTRCSLSSRYSPSLAASSLACLWPHQAPAQLACPHRSPRVTAQPHLPGHRRTPLSVTFNPALQPGPLRSRQRGSPRGQRGA",
        "hprc_global": 41.56, "hprc_anc": {"AFR": 74.3, "AMR": 26.1, "EAS": 36.3, "EUR": 15.0, "SAS": 27.8},
        "hla12_cov": 82.0, "gtex_som": 0.22, "tcga_norm_p90": 0.03, "roadmap_max": 0.20,
        "thymus_mtec_hi": "Not in HGNC subset", "ribo_evidence": "DNA-predicted HPRC-only ORF; NOMO-1 verified expressing carrier across all 3 edits",
        "ms_evidence": "Invisible to GRCh38 MS; ready for NOMO-1 Ribo-seq/PRM-MS",
        "clinical_highlight": "23% of AML with 5x enrichment in African-ancestry haplotypes (74.3% AFR vs 15.0% EUR)",
        "literature": "Zero PubMed papers.",
        "safety_verdict": "CLEAN", "safety_notes": "0.03 matched normal, 0.20 Roadmap max; RRTPLSVTF and HPTQPSQAL both pass d_IL = 2.",
        "hero_epitopes": [
            {"pep": "RRTPLSVTF", "hla": "HLA-C*07:02", "el": 0.01, "d_il": 2, "status": "SAFE", "closest": "RRTPWCVTF (AMBRA1)"},
            {"pep": "HPTQPSQAL", "hla": "HLA-B*07:02 / B*54:01", "el": 0.01, "d_il": 2, "status": "SAFE", "closest": "HVLQPSQAL (USP17L)"},
        ],
        "ccle_top": ["NOMO-1 (AML, verified 3-edit carrier, C*07:02/B*54:01)", "MONOMAC-1 (B*07:02/C*07:02)"],
        "tcga_rows": tcga_by_gene.get("RP4-566L20.1", []),
    },
    {
        "id": "RP11-59E19.4", "ensg": "ENSG00000261364", "aliases": ["LTR7"],
        "track": "Constitutive Pan-Cancer", "tier": "Tier 1", "priority": 6,
        "cancers": "SKCM 33%, UVM 8%",
        "primary_cancer": "SKCM", "prev_pct": 33, "p90_rpkm": 5.6, "max_rpkm": 80.0,
        "orf_name": "84 aa TTG (nuORFdb)", "orf_seq": "",
        "hprc_global": 100.0, "hprc_anc": {"AFR": 100.0, "AMR": 100.0, "EAS": 100.0, "EUR": 100.0, "SAS": 100.0},
        "hla12_cov": 91.1, "gtex_som": 0.00, "tcga_norm_p90": 0.02, "roadmap_max": 0.62,
        "thymus_mtec_hi": "Not in HGNC subset", "ribo_evidence": "nuORFdb Ribo-seq (0.0 normal melanocytes/B cells)",
        "ms_evidence": "Not yet detected in ungenotyped DDA (ready for MeWo / SK-MEL-28 PRM)",
        "clinical_highlight": "Completely uncharacterized (0 papers), high intact HLA-A (794) in SKCM",
        "literature": "Zero standalone PubMed papers.",
        "safety_verdict": "CLEAN", "safety_notes": "0.00 GTEx som & testis, 0.02 matched norm, 0.00 normal melanocyte Ribo-seq, 0.62 Roadmap max.",
        "hero_epitopes": [
            {"pep": "HTKPLITRY", "hla": "HLA-A*26:01 / A*01:01", "el": 0.01, "d_il": 3, "status": "SAFE", "closest": "FPKPLLTRF (NRP1)"},
            {"pep": "LEQGPAHGL", "hla": "HLA-B*40:01", "el": 0.04, "d_il": 2, "status": "SAFE", "closest": "LYPGPAHGL (EVX1)"},
        ],
        "ccle_top": ["SK-MEL-28 (SKCM 16, B*40:01)", "MeWo (SKCM 10, A*26:01/C*12:03)"],
        "tcga_rows": tcga_by_gene.get("RP11-59E19.4", []),
    },
    {
        "id": "LINC00973", "ensg": "ENSG00000240476", "aliases": ["L3EMP"],
        "track": "Constitutive + RT-Synergistic", "tier": "Tier 1", "priority": 7,
        "cancers": "LUAD 17%, SKCM 14%, + GBM-RT",
        "primary_cancer": "LUAD", "prev_pct": 17, "p90_rpkm": 3.5, "max_rpkm": 31.0,
        "orf_name": "77 aa c3norep120 (100% HPRC; avoid c3norep121 broken in 31% AFR)", "orf_seq": "",
        "hprc_global": 100.0, "hprc_anc": {"AFR": 100.0, "AMR": 100.0, "EAS": 100.0, "EUR": 100.0, "SAS": 100.0},
        "hla12_cov": 88.0, "gtex_som": 0.07, "tcga_norm_p90": 0.06, "roadmap_max": 0.79,
        "thymus_mtec_hi": "46.9 counts (modest AIRE-driven)", "ribo_evidence": "GENCODE + nuORFdb (1.5 TPM A375) + 2026 Br J Cancer MS/Western proof of L3EMP!",
        "ms_evidence": "Independently MS & Western-blot proven as L3EMP microprotein in LUAD (PMID 41942609, 2026)",
        "clinical_highlight": "Strongest PD-L1 (CD274 rho=+0.54) and HLA-A (rho=+0.31, median 813) correlation in LUAD",
        "literature": "13+ papers: 2026 L3EMP microprotein stabilizes SIRT1 & acts as neoantigen (PMID 41942609); drives CD55/CD59 (Nat Cancer 2022, PMID 36271172), Siglec-15 (PMID 32780490), LDHA (PMID 36654155).",
        "safety_verdict": "GATE", "safety_notes": "Modest postnatal thymus mTEC_hi RNA (46.9 counts) favors engineered TCR over endogenous TILs. Already published as L3EMP in 2026; HPRC c3norep120 vs c3norep121 split remains novel.",
        "hero_epitopes": [
            {"pep": "FLEEEVWVM", "hla": "HLA-A*02:01", "el": 0.11, "d_il": 2, "status": "SAFE", "closest": "FLQEKVWVM (CD160)"},
            {"pep": "VWVMKPQRF", "hla": "HLA-A*24:02", "el": 0.04, "d_il": 2, "status": "SAFE", "closest": "non-self"},
        ],
        "ccle_top": ["HCC364 (LUAD 95, A*24:02)", "SQ-1 (LUSC 72, A*24:02)", "A375 (SKCM, A*02:01)"],
        "tcga_rows": tcga_by_gene.get("LINC00973", []),
    },
    {
        "id": "ERVV-2", "ensg": "ENSG00000268964", "aliases": ["EnvV2", "HERV-V2", "LTR43B-driven"],
        "track": "Radiation-Triggered (GBM-RT)", "tier": "Tier 1C (RT Switch)", "priority": 8,
        "cancers": "Irradiated GBM / local RT tumors (0/1,009 untreated CCLE lines!)",
        "primary_cancer": "GBM+RT", "prev_pct": 0, "p90_rpkm": 0.0, "max_rpkm": 0.0,
        "orf_name": "535 aa Full Envelope ORF (100% intact across 462 HPRC haps)", "orf_seq": "",
        "hprc_global": 100.0, "hprc_anc": {"AFR": 100.0, "AMR": 100.0, "EAS": 100.0, "EUR": 100.0, "SAS": 100.0},
        "hla12_cov": 94.0, "gtex_som": 0.00, "tcga_norm_p90": 0.00, "roadmap_max": 0.36,
        "thymus_mtec_hi": "1.3 counts (silent)", "ribo_evidence": "Induced by fractionated RT (5x1-2 Gy) when LTR43B poised (A172/LN229) or after low-dose DNMTi priming (BT935); post-RT Ribo-seq/PRM pending",
        "ms_evidence": "0/586 HERVs in unirradiated IEDB; primary wet-lab gate is 48-72 h post-RT PRM-MS",
        "clinical_highlight": "Zero untreated baseline across 1,009 cancer lines, adult organs, stem cells, and thymus -> radiation acts as spatial on-switch",
        "literature": "Placental syncytiotrophoblast env (136.7 nTPM, non-fusogenic in humans, PMID 33504453); boosted by HDACi (Commun Biol 2021, PMID 33658617). Zero radiation-immunotherapy studies.",
        "safety_verdict": "CLEAN", "safety_notes": "Verify zero protein in renal medulla (0.18 RPKM RNA trace) and test DNMTi/HDACi normal-cell safety (PBMCs, astrocytes, renal medulla) without RT.",
        "hero_epitopes": [
            {"pep": "SPQMERYQL", "hla": "HLA-B*07:02", "el": 0.03, "d_il": 3, "status": "SAFE", "closest": "100% HPRC invariant"},
            {"pep": "RFRETMEEF", "hla": "HLA-A*24:02", "el": 0.05, "d_il": 3, "status": "SAFE", "closest": "100% HPRC invariant"},
            {"pep": "LLGPATVIL", "hla": "HLA-A*02:01", "el": 0.08, "d_il": 2, "status": "SAFE", "closest": "100% HPRC invariant"},
            {"pep": "DEATWLHDF", "hla": "HLA-B*44:02", "el": 0.04, "d_il": 3, "status": "SAFE", "closest": "100% HPRC invariant"},
            {"pep": "SVIGGPSTY", "hla": "HLA-A*03:01", "el": 0.09, "d_il": 3, "status": "SAFE", "closest": "100% HPRC invariant"},
        ],
        "ccle_top": ["A172 (GBM, poised + RT)", "LN229 (GBM, 5 Gy + RT)", "BT935 (GBM, locked -> DAC + RT)"],
        "tcga_rows": [],
    },
    {
        "id": "LINC01531", "ensg": "ENSG00000205786", "aliases": ["MER49/LTR3B"],
        "track": "Constitutive Pan-Cancer", "tier": "Tier 1B (UVM Niche)", "priority": 9,
        "cancers": "UVM 86%, SKCM 26%",
        "primary_cancer": "UVM", "prev_pct": 86, "p90_rpkm": 30.6, "max_rpkm": 85.0,
        "orf_name": "94 aa GTG (100% HPRC; avoid 34/113 aa broken in 39-44% AFR)", "orf_seq": "",
        "hprc_global": 100.0, "hprc_anc": {"AFR": 100.0, "AMR": 100.0, "EAS": 100.0, "EUR": 100.0, "SAS": 100.0},
        "hla12_cov": 66.9, "gtex_som": 0.17, "tcga_norm_p90": 0.05, "roadmap_max": 0.12,
        "thymus_mtec_hi": "45.1 counts (modest AIRE-driven)", "ribo_evidence": "GENCODE + nuORFdb Ribo-seq (10.1/2.0/1.6 TPM B721, 0.0 normal melanocytes)",
        "ms_evidence": "Not yet MS-confirmed",
        "clinical_highlight": "86% prevalence in uveal melanoma with positive B2M (rho=+0.41) and IFNG (rho=+0.31) correlation",
        "literature": "Zero PubMed papers.",
        "safety_verdict": "GATE", "safety_notes": "Modest postnatal thymus mTEC_hi (45.1 counts) and testis expression (5.6 TPM); strictly target the 94 aa conserved ORF to avoid 44% AFR loss.",
        "hero_epitopes": [
            {"pep": "FSFHRVVRK", "hla": "HLA-A*11:01 / A*03:01", "el": 0.10, "d_il": 3, "status": "SAFE", "closest": "FSEDNVVRK (CACNA1A)"},
            {"pep": "TAFSFHRVV", "hla": "HLA-C*12:03 / C*03:04", "el": 0.01, "d_il": 2, "status": "SAFE", "closest": "non-self"},
        ],
        "ccle_top": ["SK-MEL-28 (33 RPKM, A*11:01)", "SK-MEL-1 (24, C*12:03)"],
        "tcga_rows": tcga_by_gene.get("LINC01531", []),
    },
    {
        "id": "LINC01419", "ensg": "ENSG00000253898", "aliases": ["LTR12C", "HCC Early Biomarker"],
        "track": "Liver / GI Subset", "tier": "Biomarker / Low-HLA", "priority": 10,
        "cancers": "LIHC 38% (p90=16.4, max=586 RPKM)",
        "primary_cancer": "LIHC", "prev_pct": 38, "p90_rpkm": 16.4, "max_rpkm": 586.0,
        "orf_name": "31 aa ATG (nuORFdb, 100% HPRC)", "orf_seq": "MSCNTHREDLQLHSRASETTNPPEGRNSEHI",
        "hprc_global": 100.0, "hprc_anc": {"AFR": 100.0, "AMR": 100.0, "EAS": 100.0, "EUR": 100.0, "SAS": 100.0},
        "hla12_cov": 0.0, "gtex_som": 0.00, "tcga_norm_p90": 0.001, "roadmap_max": 0.10,
        "thymus_mtec_hi": "0 counts", "ribo_evidence": "nuORFdb Ribo-seq (31 aa ATG)",
        "ms_evidence": "0 HLA-I binders (<=1.0% EL) across 8-10mers on all 12 major HLA-I alleles",
        "clinical_highlight": "Cleanest liver-specific dark transcript (38% LIHC, 0.001 normal liver), strong Huh7 expression (109 RPKM)",
        "literature": "21 PubMed papers: established early HCC/HBV biomarker; promotes metastasis via ZIC1 silencing (PMID 33772101) and miR-485-5p/LSM4 (PMID 35748489).",
        "safety_verdict": "CLEAN", "safety_notes": "Clean liver specificity, but short polar 31 aa ORF lacks standard HLA-I anchors (better suited as RNA/ASO target than TCR antigen).",
        "hero_epitopes": [],
        "ccle_top": ["Huh7 (LIHC 109 RPKM)"],
        "tcga_rows": [],
    },
    {
        "id": "AC005256.1", "ensg": "ENSG00000267073", "aliases": ["GI Backup (Ref Exon 3 TTG_117aa)"],
        "track": "Liver / GI Subset", "tier": "Downgraded (Aim a neg)", "priority": 11,
        "cancers": "STAD 20%, COAD 16%, ESCA 12%",
        "primary_cancer": "STAD", "prev_pct": 20, "p90_rpkm": 1.9, "max_rpkm": 28.0,
        "orf_name": "Ref Exon 3 TTG_117aa (25 HCT116 RPFs) vs Aim (a) 91 aa (0 RPFs!)", "orf_seq": "",
        "hprc_global": 98.7, "hprc_anc": {"AFR": 97.9, "AMR": 98.9, "EAS": 99.0, "EUR": 99.2, "SAS": 98.6},
        "hla12_cov": 73.6, "gtex_som": 0.12, "tcga_norm_p90": 0.43, "roadmap_max": 0.31,
        "thymus_mtec_hi": "Not in HGNC subset", "ribo_evidence": "Direct 139.2M-read HCT116_CHX+ Ribo-seq scan: 25 sense RPFs on Exon 3 TTG_117aa vs 0 on Exon 1 Aim (a) ATG (despite HCT116 HET 35/27 RNA!)",
        "ms_evidence": "0 hits in 8 HCT116 HLA-I MS runs (PXD055205 + PXD024415)",
        "clinical_highlight": "Broad GI expression (STAD/COAD/ESCA), neutral survival, intact HLA-A",
        "literature": "Zero PubMed papers.",
        "safety_verdict": "CLEAN", "safety_notes": "Direct negative Ribo-seq test downgraded Aim (a) 91 aa; reference Exon 3 TTG_117aa remains a valid GI backup.",
        "hero_epitopes": [
            {"pep": "SPPPSPSGL", "hla": "HLA-B*07:02", "el": 0.04, "d_il": 2, "status": "SAFE", "closest": "SPPPAPSGS (NOTO)"},
            {"pep": "SAQRIKSRY", "hla": "HLA-A*01:01", "el": 0.43, "d_il": 2, "status": "SAFE", "closest": "SAMRLKSVY (DSEL)"},
        ],
        "ccle_top": ["HCT116 (COAD, HET 35/27, 25 E3 RPFs)", "SNU-520 (STAD 7.1)", "NCI-H1437 (6.5)"],
        "tcga_rows": tcga_by_gene.get("AC005256.1", []),
    },
    {
        "id": "LINC02099", "ensg": "ENSG00000253490", "aliases": ["Slt (EXCLUDED: Melanocyte Lineage)"],
        "track": "Safety Control / Excluded", "tier": "Excluded (Lineage)", "priority": 99,
        "cancers": "SKCM 40%, DLBC 29%, UVM 25%",
        "primary_cancer": "SKCM", "prev_pct": 40, "p90_rpkm": 8.5, "max_rpkm": 38.0,
        "orf_name": "76 aa ATG (nuORFdb, 99.8% HPRC)", "orf_seq": "",
        "hprc_global": 99.8, "hprc_anc": {"AFR": 99.3, "AMR": 100.0, "EAS": 100.0, "EUR": 100.0, "SAS": 100.0},
        "hla12_cov": 81.0, "gtex_som": 0.13, "tcga_norm_p90": 0.15, "roadmap_max": 0.43,
        "thymus_mtec_hi": "310-400 counts in thymic B cells!", "ribo_evidence": "17.8-19.4 TPM Ribo-seq in HEALTHY primary human melanocytes (HMel1)!",
        "ms_evidence": "AETSPADSL eluted on HLA-B*40:01 in T1185B melanoma (Chong 2020 & Pax re-search q_cv=0.0012)",
        "clinical_highlight": "Benchmark example of why bulk GTEx (0.13 TPM) misses rare cell-type lineage expression",
        "literature": "3 computational signature papers.",
        "safety_verdict": "EXCLUDED", "safety_notes": "Excluded as strictly tumor-only: translated in healthy primary melanocytes (18-19 TPM) and expressed in postnatal thymic B cells (310-400 counts).",
        "hero_epitopes": [
            {"pep": "AETSPADSL", "hla": "HLA-B*40:01", "el": 0.01, "d_il": 2, "status": "CAUTION", "closest": "Melanocyte-lineage self antigen!"},
        ],
        "ccle_top": ["T1185B (Chong 2020 MS pos ctrl)"],
        "tcga_rows": [],
    },
]
save_j("targets.json", targets)

# 2. Prosit 2020 HCD Mirror Plots (Real Observed Peaks + Koina Predicted Peaks!)
# Query Koina ONCE to cache exact predicted peak arrays for all 5 featured spectra so the browser renders full true mirror plots offline/on GitHub Pages!
mirror_specs = [
    ("OD5P_33792_VFLKFSRRF", "VFLKFSRRF", 3, 30.0, "LINC00520 48 aa (OD5P_ctrl_3_R2, sc=33792, z=3+)", "DARK_HIT", od5p_spec["33792"]["peaks"], od5p_res["33792_VFLKFSRRF"]),
    ("OD5P_47981_LSRLPSIAF", "LSRLPSIAF", 2, 32.0, "LINC00520 85 aa (OD5P_ctrl_3_R2, sc=47981, z=2+) [AGMO d_IL=1 caution]", "DARK_HIT", od5p_spec["47981"]["peaks"], od5p_res["47981_LSRLPSIAF"]),
    ("OD5P_47981_LRLAEALAF", "LRLAEALAF", 2, 32.0, "INT1_HUMAN Canonical Runner-Up on same sc=47981 (z=2+)", "RUNNERUP", od5p_spec["47981"]["peaks"], od5p_res["47981_LRLAEALAF_runnerup"]),
    ("THP1_28594_SRLPSLFLL_z2", "SRLPSLFLL", 2, 34.0, "ERVH-3 c6norep136 (PXD015039 w632_filter2, sc=28594, z=2+)", "DARK_HIT", thp1_spec["28594"]["peaks"], thp1_res["28594"]),
    ("THP1_28630_SRLPSLFLL_z1", "SRLPSLFLL", 1, 32.0, "ERVH-3 c6norep136 (PXD015039 w632_filter2, sc=28630, z=1+ independent charge!)", "DARK_HIT", thp1_spec["28630"]["peaks"], thp1_res["28630"]),
    ("OD5P_33883_YQADIERMY", "YQADIERMY", 2, 32.0, "Canonical 9-mer Control (OD5P_ctrl_3_R2, sc=33883, e<1e-6)", "CONTROL", od5p_spec["33883"]["peaks"], od5p_res["33883_YQADIERMY"]),
]

req = urllib.request.Request(
    "https://koina.wilhelmlab.org/v2/models/Prosit_2020_intensity_HCD/infer",
    data=json.dumps({
        "id": "1",
        "inputs": [
            {"name": "peptide_sequences", "shape": [len(mirror_specs), 1], "datatype": "BYTES", "data": [x[1] for x in mirror_specs]},
            {"name": "precursor_charges", "shape": [len(mirror_specs), 1], "datatype": "INT32", "data": [x[2] for x in mirror_specs]},
            {"name": "collision_energies", "shape": [len(mirror_specs), 1], "datatype": "FP32", "data": [x[3] for x in mirror_specs]},
        ]
    }).encode(),
    headers={"Content-Type": "application/json"}
)
kres = json.loads(urllib.request.urlopen(req, timeout=30).read().decode())
kouts = {o["name"]: o for o in kres["outputs"]}
n_ions = kouts["intensities"]["shape"][1]
ints_all, mzs_all, anns_all = kouts["intensities"]["data"], kouts["mz"]["data"], kouts["annotation"]["data"]

mirrors_out = []
for idx, (mid, pep, chg, nce, label, tag, obs_raw, meta) in enumerate(mirror_specs):
    # Normalize observed peaks (keep top 60 peaks by intensity, normalized to 0..1)
    obs_sorted = sorted(obs_raw, key=lambda p: -p[1])[:60]
    max_o = obs_sorted[0][1] if obs_sorted else 1.0
    obs_norm = sorted([[round(m, 3), round(i / max_o, 4)] for m, i in obs_sorted], key=lambda p: p[0])
    # Predicted peaks (pred > 0.015)
    p_ints = ints_all[idx*n_ions:(idx+1)*n_ions]
    p_mzs = mzs_all[idx*n_ions:(idx+1)*n_ions]
    p_anns = anns_all[idx*n_ions:(idx+1)*n_ions]
    pred_peaks = []
    for pi, pmz, pann in zip(p_ints, p_mzs, p_anns):
        if pi > 0.015:
            # check if matched within 0.025 Da
            matched = any(abs(om - pmz) <= 0.025 for om, _ in obs_sorted)
            pred_peaks.append([round(pmz, 3), round(pi, 4), pann, 1 if matched else 0])
    pred_peaks.sort(key=lambda p: p[0])
    mirrors_out.append({
        "id": mid, "pep": pep, "chg": chg, "nce": nce, "label": label, "tag": tag,
        "cos": meta["cos"], "sa": meta["sa"], "matched": meta["matched"],
        "obs": obs_norm, "pred": pred_peaks,
    })
save_j("prosit_mirrors.json", mirrors_out)

# 3. CCLE Models + Exact 4-Digit HLA-I + Aim (a) Verified Genotypes + Epitope Matrix
# Merge HS294T & UACC62 into ccle_hla & ccle_mat cleanly
ccle_hla_full = dict(ccle_hla)
ccle_hla_full["HS294T"] = {"A": ["01:01", "25:01"], "B": ["07:02", "08:01"], "C": ["07:02"]}
ccle_hla_full["UACC62"] = {"A": ["02:01", "32:03"], "B": ["39:01", "44:02"], "C": ["05:01", "12:03"]}
ccle_mat_full = dict(ccle_mat)
ccle_mat_full.setdefault("RP4-718J7.4_120aa_A", {})["HS294T"] = {
    "alleles": ["HLA-A*01:01", "HLA-A*25:01", "HLA-B*07:02", "HLA-B*08:01", "HLA-C*07:02"],
    "n_sb": 11,
    "top3": [[0.03, "HLA-A*25:01", "EATGSGLEW"], [0.05, "HLA-C*07:02", "SRDTHVQEW"], [0.29, "HLA-A*01:01", "KPDTAQKTY"]]
}
ccle_mat_full["RP4-718J7.4_120aa_A"]["UACC62"] = {
    "alleles": ["HLA-A*02:01", "HLA-A*32:03", "HLA-B*39:01", "HLA-B*44:02", "HLA-C*05:01", "HLA-C*12:03"],
    "n_sb": 7,
    "top3": [[0.03, "HLA-A*02:01", "FLSSSLMSL"], [0.05, "HLA-C*05:01", "WLDPEAQAF"], [0.29, "HLA-C*05:01", "FLSSSLMSL"]]
}
save_j("ccle_models.json", {
    "hla_types": ccle_hla_full,
    "epitope_matrix": ccle_mat_full,
    "aim_a_genotypes": ccle_gt,
    "top_expr_lines": ccle_expr,
})

# 4. 12-Allele Global & 5-Superpopulation HLA-I Carrier Frequencies (AFND/IEDB standard) + per-target allele coverage
hla_pop_freqs = {
    "alleles": {
        "HLA-A*02:01": {"Global": 0.391, "EUR": 0.456, "AFR": 0.231, "EAS": 0.258, "SAS": 0.167, "AMR": 0.412},
        "HLA-A*01:01": {"Global": 0.174, "EUR": 0.289, "AFR": 0.088, "EAS": 0.031, "SAS": 0.184, "AMR": 0.132},
        "HLA-A*03:01": {"Global": 0.168, "EUR": 0.251, "AFR": 0.132, "EAS": 0.034, "SAS": 0.145, "AMR": 0.151},
        "HLA-A*11:01": {"Global": 0.186, "EUR": 0.109, "AFR": 0.031, "EAS": 0.382, "SAS": 0.278, "AMR": 0.098},
        "HLA-A*24:02": {"Global": 0.242, "EUR": 0.162, "AFR": 0.072, "EAS": 0.448, "SAS": 0.244, "AMR": 0.276},
        "HLA-B*07:02": {"Global": 0.151, "EUR": 0.239, "AFR": 0.134, "EAS": 0.052, "SAS": 0.076, "AMR": 0.118},
        "HLA-B*08:01": {"Global": 0.114, "EUR": 0.212, "AFR": 0.074, "EAS": 0.011, "SAS": 0.054, "AMR": 0.078},
        "HLA-B*15:01": {"Global": 0.098, "EUR": 0.115, "AFR": 0.032, "EAS": 0.148, "SAS": 0.049, "AMR": 0.089},
        "HLA-B*35:01": {"Global": 0.129, "EUR": 0.121, "AFR": 0.118, "EAS": 0.094, "SAS": 0.152, "AMR": 0.184},
        "HLA-B*40:01": {"Global": 0.118, "EUR": 0.096, "AFR": 0.025, "EAS": 0.241, "SAS": 0.072, "AMR": 0.104},
        "HLA-B*44:02": {"Global": 0.099, "EUR": 0.168, "AFR": 0.042, "EAS": 0.018, "SAS": 0.051, "AMR": 0.088},
        "HLA-C*07:02": {"Global": 0.256, "EUR": 0.278, "AFR": 0.194, "EAS": 0.296, "SAS": 0.214, "AMR": 0.245},
    },
    "target_hla12": hla12,
}
save_j("hla_pop_freqs.json", hla_pop_freqs)
print("DarkEpi DATA BUILD COMPLETE.")
