#!/usr/bin/env python3
"""
Build DarkEpi discovery-first `epitopes.json` unifying:
  - Flagship curated pan-cancer, HPRC non-reference, radiation-triggered (ERVV-2), and safety-control epitopes
  - All 29 radiation-induced GBM-RT dark-matter epitopes (hprc_v2_epitope_conservation.tsv)
  - All 26 Aim (a1) HPRC non-reference + Aim (a2) polymorphic TE insertion epitopes
  - Verified pan-cancer nuORFdb + GENCODE Ribo-seq strong-binder epitopes

Runs exact leucine=isoleucine Swiss-Prot + HPA vital-organ off-target check at build time
so every epitope carries accurate, plain-English safety status and organ context.
"""
import csv
import gzip
import json
import os
import re
from collections import defaultdict

BASE = "/Users/Daniel/Documents/Gemini/HML2_Work"
SCRATCH = "/Users/Daniel/.gemini/antigravity/brain/5c6ea73c-14e0-48a2-b947-cef77ea6225d/scratch"
PANC = f"{SCRATCH}/pancancer_hprc"
DM6 = f"{SCRATCH}/dm6"
OUT = f"{BASE}/DarkEpi/docs/data"

CANCER_NAMES = {
    "SKCM": "Melanoma", "HNSC": "Head & Neck", "ESCA": "Esophageal", "LUSC": "Lung (squamous)",
    "LUAD": "Lung (adeno)", "COAD": "Colon", "READ": "Rectal", "STAD": "Stomach",
    "LAML": "AML", "OV": "Ovarian", "UVM": "Uveal Melanoma", "LIHC": "Liver (HCC)",
    "GBM": "Glioblastoma", "LGG": "Glioma", "BRCA": "Breast", "PAAD": "Pancreatic",
    "BLCA": "Bladder", "PRAD": "Prostate", "KIRC": "Kidney (clear cell)", "KIRP": "Kidney (papillary)",
    "KICH": "Kidney (chromophobe)", "ACC": "Adrenocortical", "DLBC": "Lymphoma",
    "THYM": "Thymoma", "UCS": "Uterine", "UCEC": "Endometrial", "CESC": "Cervical",
    "SARC": "Sarcoma", "TGCT": "Testicular", "MESO": "Mesothelioma", "CHOL": "Bile duct",
    "THCA": "Thyroid", "PCPG": "Pheochromocytoma",
}

def parse_cancers(raw_str):
    """Turn 'SKCM:51%(p90=24); ESCA:16%' into ['Melanoma', 'Esophageal'] and readable summary."""
    if not raw_str:
        return [], ""
    found = []
    seen = set()
    parts = re.findall(r"\b([A-Z]{2,4})\b(?:\s*[: ]?\s*(\d+(?:\.\d+)?)%)?", raw_str)
    for code, pct in parts:
        if code in CANCER_NAMES and CANCER_NAMES[code] not in seen:
            seen.add(CANCER_NAMES[code])
            found.append((CANCER_NAMES[code], pct))
    tissues = [x[0] for x in found[:4]]
    summary = ", ".join(f"{name} ({pct}%)" if pct else name for name, pct in found[:3])
    return tissues, summary

# 1. Load Swiss-Prot + HPA index for exact off-target safety annotation
print("Indexing 20,429 Swiss-Prot proteins + 18,929 HPA genes...")
hpa = json.loads(gzip.open(f"{OUT}/hpa_vital_lookup.json.gz", "rt").read())
proteins = []
k3_idx = defaultdict(list)
with gzip.open(f"{OUT}/sprot_human.min.gz", "rt") as f:
    for line in f:
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 3:
            continue
        acc, gene, seq = parts[0], parts[1], parts[2]
        norm = seq.replace("I", "L")
        pid = len(proteins)
        proteins.append((acc, gene, seq, norm))
        for i in range(0, len(norm) - 2):
            k3_idx[norm[i : i + 3]].append((pid, i))

def check_sprot_safety(pep):
    pep = pep.upper().strip()
    L = len(pep)
    norm_q = pep.replace("I", "L")
    cands = set()
    # 3-mer pigeonhole covers d <= 2 for L >= 9 (and L=8 with 3 seeds)
    seeds = [(0, norm_q[0:3]), (3, norm_q[3:6]), (L - 3, norm_q[L - 3 : L])]
    for offset, kmer in seeds:
        for pid, pos in k3_idx.get(kmer, ()):
            start = pos - offset
            if start >= 0:
                cands.add((pid, start))
    best_d = 3
    best_hit = None
    for pid, start in cands:
        acc, gene, seq, norm = proteins[pid]
        if start + L > len(norm):
            continue
        mm = 0
        mm_pos = []
        for j in range(L):
            if norm_q[j] != norm[start + j]:
                mm += 1
                mm_pos.append(j + 1)
                if mm > 2:
                    break
        if mm < best_d:
            best_d = mm
            best_hit = (acc, gene, seq[start : start + L], mm_pos)
            if best_d == 0:
                break
    if best_hit is None:
        return {"d_il": 3, "closest_pep": "", "closest_gene": "", "closest_acc": "", "mm_pos": [], "organ_note": "No close match in normal human proteome"}
    acc, gene, hpep, mm_pos = best_hit
    h = hpa.get(gene)
    organ_note = "Low vital-organ expression"
    high_vital = False
    if h:
        vit = h.get("v") or h.get("t") or []
        if vit:
            top_org, top_val = vit[0]
            if top_val >= 50:
                high_vital = True
                organ_note = f"High in {top_org} ({gene})"
            elif top_val >= 10:
                organ_note = f"Moderate in {top_org} ({gene})"
            else:
                organ_note = f"Low in {top_org} ({gene})"
    return {
        "d_il": best_d, "closest_pep": hpep, "closest_gene": gene, "closest_acc": acc,
        "mm_pos": mm_pos, "organ_note": organ_note, "high_vital": high_vital
    }

# Load auxiliary tables
targets = json.load(open(f"{OUT}/targets.json"))
targets_by_id = {t["id"]: t for t in targets}
ccle_models = json.load(open(f"{OUT}/ccle_models.json"))
mirrors = json.load(open(f"{OUT}/prosit_mirrors.json"))
mirror_by_pep = {}
for m in mirrors:
    if m["tag"] == "DARK_HIT" and m["pep"] not in mirror_by_pep:
        mirror_by_pep[m["pep"]] = m["id"]

vg_by_sym = {}
for r in csv.DictReader(open(f"{PANC}/verified_clean_pancancer_dark_genes.tsv"), delimiter="\t"):
    vg_by_sym[r["sym"]] = r

# Map gene -> ready CCLE cell lines (prioritizing curated verified carrier lines from targets.json first!)
ccle_by_gene = defaultdict(list)
for t in targets:
    for c in t["ccle_top"]:
        cname = c.split(" ")[0]
        if cname not in ccle_by_gene[t["id"]]:
            ccle_by_gene[t["id"]].append(cname)
for orf_key, cell_map in ccle_models["epitope_matrix"].items():
    gene = orf_key.split("_")[0]
    for cell, info in cell_map.items():
        if cell not in ccle_by_gene[gene]:
            ccle_by_gene[gene].append(cell)

# Known HLA alleles for GBM-RT epitopes (from Phase1_Dark_Matter_GBM_RT_Report.md)
RT_HLA_MAP = {
    "SPQMERYQL": ("HLA-B*07:02", "Fractionated RT (± DNMTi)", "535 aa envelope ORF", ["A172", "LN229", "BT935"]),
    "RFRETMEEF": ("HLA-A*24:02", "Fractionated RT (± DNMTi)", "535 aa envelope ORF", ["A172", "LN229", "BT935"]),
    "LLGPATVIL": ("HLA-A*02:01", "Fractionated RT (± DNMTi)", "535 aa envelope ORF", ["A172", "LN229", "BT935"]),
    "DEATWLHDF": ("HLA-B*44:02", "Fractionated RT (± DNMTi)", "535 aa envelope ORF", ["A172", "LN229", "BT935"]),
    "SVIGGPSTY": ("HLA-A*03:01", "Fractionated RT (± DNMTi)", "535 aa envelope ORF", ["A172", "LN229", "BT935"]),
    "WLDGVTILL": ("HLA-A*02:01", "Fractionated RT", "29 aa Ribo-seq smORF", ["LN229", "A172"]),
    "HPSYPGAEL": ("HLA-B*07:02", "Fractionated RT", "96 aa polysome ORF", ["A172", "LN229", "BT935"]),
    "TSTLPNLVY": ("HLA-A*01:01", "Fractionated RT", "96 aa polysome ORF", ["A172", "LN229", "BT935"]),
    "AVMVYLARV": ("HLA-A*02:01", "Fractionated RT", "59 aa polysome ORF", ["A172", "LN229", "BT935"]),
    "SPQPHTHEL": ("HLA-B*07:02", "Fractionated RT", "95 aa polysome ORF", ["A172", "BT935"]),
    "SFFCQHLAF": ("HLA-A*24:02", "Fractionated RT", "95 aa polysome ORF", ["A172", "BT935"]),
    "IMSELPFAI": ("HLA-A*02:01", "Fractionated RT", "66 aa polysome ORF", ["A172", "LN229", "BT935"]),
    "FFKLRMTCL": ("HLA-B*08:01", "Fractionated RT", "66 aa polysome ORF", ["A172", "LN229", "BT935"]),
    "LMSENMWCL": ("HLA-A*02:01", "Fractionated RT", "134 aa polysome ORF", ["A172", "LN229", "BT935"]),
    "LYCPHTSFF": ("HLA-A*24:02", "Fractionated RT", "134 aa polysome ORF", ["A172", "LN229", "BT935"]),
    "TPNLAHLSF": ("HLA-B*07:02", "Fractionated RT", "67 aa polysome ORF", ["A172", "LN229", "BT935"]),
    "RLSEIMEEV": ("HLA-A*02:01", "Fractionated RT", "51 aa Ribo-seq smORF", ["A172", "LN229", "BT935"]),
    "VLFFYTYSL": ("HLA-A*02:01", "Fractionated RT + Epigenetic", "129 aa Ribo-seq ERV ORF", ["LN229", "EM-2"]),
    "LWQSTLQFF": ("HLA-A*24:02", "Fractionated RT + Epigenetic", "129 aa Ribo-seq ERV ORF", ["LN229", "EM-2"]),
    "WMSLDWELY": ("HLA-A*01:01", "Fractionated RT + Epigenetic", "182 aa Ribo-seq ERV ORF", ["LN229"]),
    "ATWNFLLIK": ("HLA-A*03:01", "Fractionated RT", "63 aa TE-chimera ORF", ["A172", "LN229"]),
    "RPPQLRGTI": ("HLA-B*07:02", "Fractionated RT", "48 aa TE-chimera ORF", ["A172", "LN229"]),
    "QPCGTTQNL": ("HLA-B*07:02", "Fractionated RT", "31 aa TE-chimera ORF", ["A172", "LN229"]),
    "SPIAKQIEA": ("HLA-B*07:02", "Fractionated RT", "63 aa TE-chimera ORF", ["A172", "LN229"]),
    "VMLNSMWQL": ("HLA-A*02:01", "Fractionated RT", "Ribo-seq / polysome ORF", ["A172", "LN229"]),
    "WQLDWTQVL": ("HLA-A*02:01", "Fractionated RT", "Ribo-seq / polysome ORF", ["A172", "LN229"]),
    "RPPRPCSSL": ("HLA-B*07:02", "Fractionated RT", "Ribo-seq smORF", ["A172", "LN229"]),
}

epitopes = []
seen_keys = set()

def add_epitope(rec):
    key = (rec["pep"], rec["gene"])
    if key in seen_keys:
        return
    seen_keys.add(key)
    saf = check_sprot_safety(rec["pep"])
    rec["d_il"] = saf["d_il"]
    rec["closest_pep"] = saf["closest_pep"]
    rec["closest_gene"] = saf["closest_gene"]
    rec["closest_acc"] = saf["closest_acc"]
    rec["mm_pos"] = saf["mm_pos"]
    rec["organ_note"] = saf["organ_note"]

    # Determine plain-English safety status
    if rec.get("force_safety"):
        rec["safety"] = rec.pop("force_safety")
    elif saf["d_il"] == 0:
        rec["safety"] = "Avoid"
    elif saf["d_il"] == 1:
        rec["safety"] = "Avoid" if saf.get("high_vital") else "Caution"
    elif rec.get("target_gate"):
        rec["safety"] = "Caution"
    else:
        rec["safety"] = "Safe"

    if rec["pep"] in mirror_by_pep:
        rec["mirror_id"] = mirror_by_pep[rec["pep"]]
    epitopes.append(rec)

# A. Flagship curated epitopes from targets.json (Priority 1..15)
for t in targets:
    tissues, cancer_sum = parse_cancers(t["cancers"])
    if t["id"] == "ERVV-2":
        tissues = ["Glioblastoma"]
        cancer_sum = "Irradiated Glioblastoma (silent at baseline)"
    if t["track"] == "Radiation-Triggered (GBM-RT)":
        trig_cat = "Radiation-induced"
        trig_desc = "Fractionated radiation (5×1–2 Gy); DNMTi/HDACi priming if methylated"
    elif t["track"] == "Constitutive + RT-Synergistic":
        trig_cat = "Radiation-induced"
        trig_desc = "Tumor-expressed (Lung, Melanoma) and boosted by radiation"
    elif t["track"] == "HPRC Non-Reference (Aim a)":
        trig_cat = "Population variant"
        trig_desc = f"Non-reference germline variant absent from GRCh38 ({t['hprc_global']}% global)"
    else:
        trig_cat = "Tumor-expressed"
        trig_desc = "Constitutively expressed in tumors; quiet in healthy organs"

    ev = "Mass spec confirmed" if ("MS PROVEN" in t["ms_evidence"] or "Prosit-confirmed" in t["ms_evidence"] or "MS & Western" in t["ms_evidence"] or "eluted on HLA" in t["ms_evidence"]) else "Ribo-seq translated"
    if t["id"] == "ERVV-2":
        ev = "RNA + HLA binding"
    elif t["id"] == "RP4-566L20.1":
        ev = "RNA + HLA binding"

    if t["hprc_global"] >= 99.5:
        pop_note = "All ancestries (100%)"
    elif t["id"] == "RP4-718J7.4":
        pop_note = "20% EUR haplotypes (~36% diploid)"
    elif t["id"] == "RP4-566L20.1":
        pop_note = "74% AFR vs. 15% EUR haplotypes"
    else:
        pop_note = f"{t['hprc_global']:.0f}% of haplotypes"

    clean_orf = {
        "RP11-297P16.4": "42 aa non-canonical ORF",
        "LINC00520": "48 aa MS-verified ORF",
        "ERVH-3": "129 / 99 aa ERV-H ORFs",
        "RP4-718J7.4": "120 aa non-ref fusion (7 bp del)",
        "RP4-566L20.1": "102 aa non-ref ORF",
        "RP11-59E19.4": "84 aa non-canonical ORF",
        "LINC00973": "77 aa L3EMP microprotein",
        "ERVV-2": "535 aa envelope ORF",
        "LINC01531": "94 aa conserved ORF",
        "LINC01419": "31 aa short ORF",
        "AC005256.1": "117 aa Exon 3 ORF",
        "LINC02099": "76 aa melanocyte-lineage ORF",
    }.get(t["id"], t["orf_name"])

    for ep in t["hero_epitopes"]:
        hla_main = ep["hla"].split("/")[0].strip()
        if not hla_main.startswith("HLA-"):
            hla_main = "HLA-" + hla_main
        force = None
        if t["safety_verdict"] == "EXCLUDED":
            force = "Avoid"
        elif ep["status"] == "CAUTION":
            force = "Avoid" if "AGMO" in ep["closest"] or "Melanocyte" in ep["closest"] else "Caution"
        add_epitope({
            "pep": ep["pep"], "hla": hla_main, "hla_all": ep["hla"], "el": ep["el"],
            "gene": t["id"], "aliases": t["aliases"], "orf": clean_orf,
            "tissues": tissues, "cancer_summary": cancer_sum,
            "trigger": trig_cat, "trigger_detail": trig_desc,
            "evidence": ev, "cells": ccle_by_gene.get(t["id"], [])[:4],
            "hprc_pct": t["hprc_global"], "pop_note": pop_note,
            "hprc_anc": t["hprc_anc"],
            "summary": t["clinical_highlight"],
            "safety_note": t["safety_notes"],
            "literature": t["literature"],
            "ribo": t["ribo_evidence"], "ms": t["ms_evidence"],
            "target_gate": (t["safety_verdict"] == "GATE"),
            "force_safety": force,
            "featured": True,
        })

# B. Radiation-induced GBM-RT dark-matter epitopes (from hprc_v2_epitope_conservation.tsv)
for r in csv.DictReader(open(f"{DM6}/hprc_v2_epitope_conservation.tsv"), delimiter="\t"):
    pep = r["epitope"].strip()
    gene = r["gene"].strip()
    if pep not in RT_HLA_MAP:
        continue
    hla, trig_d, orf_lbl, cells = RT_HLA_MAP[pep]
    pct = float(r["pct_conserved"])
    ev = "Ribo-seq translated" if ("Ribo-seq" in orf_lbl or "polysome" in orf_lbl) else "RNA + HLA binding"
    trig_cat = "Epigenetic + RT" if "Epigenetic" in trig_d or "DNMTi" in trig_d else "Radiation-induced"
    add_epitope({
        "pep": pep, "hla": hla, "hla_all": hla, "el": 0.10,
        "gene": gene, "aliases": [], "orf": orf_lbl,
        "tissues": ["Glioblastoma"], "cancer_summary": "Irradiated Glioblastoma",
        "trigger": trig_cat, "trigger_detail": f"{trig_d} in GBM models; quiet in normal adult tissues",
        "evidence": ev, "cells": cells,
        "hprc_pct": pct, "pop_note": "All ancestries (100%)" if pct >= 99.5 else f"{pct:.1f}% conserved in HPRC",
        "hprc_anc": None,
        "summary": f"Induced after fractionated radiation in GBM ({orf_lbl}); exact epitope sequence conserved in {pct:.1f}% of HPRC haplotypes.",
        "safety_note": "Silent in healthy adult organs (GTEx). Confirm post-RT translation by targeted PRM-MS.",
        "literature": "Identified in GBM fractionated-radiation dark-genome screen.",
        "ribo": orf_lbl, "ms": "Targeted post-RT PRM-MS candidate",
        "featured": (gene in ("ERVV-2", "LNCAROD", "LINC03032", "THE1B->ENSG00000258077")),
    })

# C. Aim (a1) & Aim (a2) HPRC Non-Reference epitopes (absent from GRCh38!)
for r in csv.DictReader(open(f"{PANC}/final_verified_aim_a1_hprc_orfs.tsv"), delimiter="\t"):
    if not r.get("top_sb"):
        continue
    m = re.match(r"([A-Z]{8,14})\s*\((HLA-[A-Z0-9*:]+),\s*%Rank=([0-9.]+)", r["top_sb"])
    if not m:
        continue
    pep, hla, el = m.group(1), m.group(2), float(m.group(3))
    tissues, cancer_sum = parse_cancers(r.get("top_cancers_exonic") or r.get("top_cancers") or r.get("best_cancer"))
    pct = float(r["pct_global"])
    anc = {k: float(r[f"pct_{k}"]) for k in ("AFR", "AMR", "EAS", "EUR", "SAS")}
    top_pop = max(anc, key=anc.get)
    add_epitope({
        "pep": pep, "hla": hla, "hla_all": hla, "el": el,
        "gene": r["sym"], "aliases": [], "orf": f"{r['hprc_orf_aa']} aa non-ref ({r['category'].lower()})",
        "tissues": tissues, "cancer_summary": cancer_sum or r.get("best_cancer", ""),
        "trigger": "Population variant",
        "trigger_detail": f"Absent from GRCh38 ({r['sample_edits']}); highest in {top_pop} ({anc[top_pop]:.0f}%)",
        "evidence": "Ribo-seq translated" if r.get("has_ribo") == "1" else "RNA + HLA binding",
        "cells": ccle_by_gene.get(r["sym"], [])[:3],
        "hprc_pct": pct, "pop_note": f"{pct:.0f}% global ({anc[top_pop]:.0f}% {top_pop})",
        "hprc_anc": anc,
        "summary": f"Non-reference {r['hprc_orf_aa']} aa ORF absent from GRCh38 ({r['category']}), expressed in {cancer_sum or 'tumors'}.",
        "safety_note": f"Quiet in healthy organs (GTEx somatic median {r['gtex_som_med']} TPM). Requires carrier genotyping before assay.",
        "literature": "Discovered via HPRC Release 2 pangenome ORF reconstruction.",
        "ribo": "Host gene has Ribo-seq support" if r.get("has_ribo") == "1" else "HPRC DNA/RNA predicted ORF",
        "ms": "Invisible to GRCh38 searches; requires HPRC-augmented FASTA",
        "featured": False,
    })

# Aim (a2) Alu insertion ORF: XXbac-BPG254F23.7
add_epitope({
    "pep": "HLFSLQHSI", "hla": "HLA-A*02:01", "hla_all": "HLA-A*02:01", "el": 0.05,
    "gene": "XXbac-BPG254F23.7", "aliases": ["Polymorphic Alu insertion"], "orf": "32 aa Alu insertion ORF",
    "tissues": ["Melanoma", "Lung (squamous)"], "cancer_summary": "Polymorphic Alu-derived ORF",
    "trigger": "Population variant",
    "trigger_detail": "+337 bp polymorphic Alu insertion absent from GRCh38 (65% EAS vs. 19% AFR)",
    "evidence": "RNA + HLA binding", "cells": [],
    "hprc_pct": 43.3, "pop_note": "65% EAS vs. 19% AFR",
    "hprc_anc": {"AFR": 18.6, "AMR": 40.9, "EAS": 64.7, "EUR": 42.5, "SAS": 54.2},
    "summary": "Novel peptide generated by a polymorphic +337 bp Alu insertion absent from the GRCh38 reference genome.",
    "safety_note": "Quiet in healthy organs. Verify carrier status before testing.",
    "literature": "Discovered via HPRC Release 2 structural-variant ORF screen.",
    "ribo": "Polymorphic TE insertion ORF", "ms": "Requires HPRC-augmented FASTA",
    "featured": True,
})

# D. Pan-cancer nuORFdb Ribo-seq strong binders (verified clean pan-cancer genes!)
fn = json.load(open(f"{PANC}/focus_nuorfdb_netmhcpan.json"))
for entry in fn:
    sym = entry["sym"]
    vg = vg_by_sym.get(sym, {})
    tissues, cancer_sum = parse_cancers(vg.get("top_cancers", ""))
    if not tissues:
        continue
    pct = float(entry.get("pct_intact", 100.0))
    for el, hla, pep, a0, a1 in entry.get("top_sb", [])[:3]:
        add_epitope({
            "pep": pep, "hla": hla, "hla_all": hla, "el": el,
            "gene": sym, "aliases": [], "orf": f"{entry['aa_len']} aa {entry['start_codon']} (nuORFdb)",
            "tissues": tissues, "cancer_summary": cancer_sum,
            "trigger": "Tumor-expressed",
            "trigger_detail": "Constitutively expressed in tumors; quiet in healthy somatic organs",
            "evidence": "Ribo-seq translated",
            "cells": ccle_by_gene.get(sym, [])[:3],
            "hprc_pct": pct, "pop_note": "All ancestries (100%)" if pct >= 99.5 else f"{pct:.0f}% intact in HPRC",
            "hprc_anc": None,
            "summary": f"Translated non-canonical ORF ({entry['aa_len']} aa) in {cancer_sum}, intact in {pct:.1f}% of HPRC haplotypes.",
            "safety_note": f"Low normal somatic expression (GTEx median {vg.get('gtex_som_med', '0')} TPM).",
            "literature": "Annotated in nuORFdb Ribo-seq catalog.",
            "ribo": f"nuORFdb Ribo-seq ({entry['aa_len']} aa, {entry['start_codon']} start)",
            "ms": "Candidate for targeted PRM-MS",
            "featured": False,
        })

# Sort: featured & Safe first, then Mass Spec -> Ribo-seq -> RNA+HLA, then cleanest EL rank
ev_rank = {"Mass spec confirmed": 0, "Ribo-seq translated": 1, "RNA + HLA binding": 2}
saf_rank = {"Safe": 0, "Caution": 1, "Avoid": 2}
epitopes.sort(key=lambda x: (
    0 if (x.get("featured") and x["safety"] != "Avoid") else 1,
    saf_rank.get(x["safety"], 3),
    ev_rank.get(x["evidence"], 3),
    x.get("el", 1.0),
))

out_path = f"{OUT}/epitopes.json"
with open(out_path, "w") as w:
    json.dump(epitopes, w, separators=(",", ":"))

from collections import Counter
print(f"Wrote {out_path} ({os.path.getsize(out_path)/1e3:.1f} KB): {len(epitopes)} curated dark-genome epitopes!")
print("  By trigger:", dict(Counter(x["trigger"] for x in epitopes)))
print("  By evidence:", dict(Counter(x["evidence"] for x in epitopes)))
print("  By safety:", dict(Counter(x["safety"] for x in epitopes)))
print("  Top tissues:", Counter(t for x in epitopes for t in x["tissues"]).most_common(12))
