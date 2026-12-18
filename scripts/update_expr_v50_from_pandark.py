#!/usr/bin/env python3
"""
Update DarkEpi expression profiles (docs/data/expr_profiles.json.gz), paired
epitope evidence/safety fields (docs/data/epitopes.json), frontend labels, and
manifest/release_id to GENCODE v50 recount3 coverage TPM extracted from PanDarkDB.

Systematic rules:
1. Anti-bleed hold: ENSG00000231806 (PCAT7) overlaps antisense protein-coding
   FBP1 (451/6,749 bp) and FBP2 (364/6,749 bp), causing >5x unstranded v50
   bleed (4.77 -> 60.84 TPM Liver, 4.03 -> 21.73 TPM LIHC). Retain GTEx v10
   (GENCODE v39) + TCGA GENCODE v26 with explicit overlap/bleed disclosure.
2. Preserve Burn et al. 2022 locus-specific Telescope GTEx on ERVK-7, ERVK-6,
   ERVK-18, and ERVK-19 (updating ERVK-19 TCGA via ENSG00000267696 and
   ERVFC1-1 GTEx+TCGA via ENSG00000234722).
3. Absent in GENCODE v50 primary assembly: ENSG00000238266 (LINC00707) and
   ENSG00000248461 (LINC02119) retain GENCODE v26 values explicitly labeled.
4. All other 72 matched ENSGs (including newly quantified post-v26
   ENSG00000286230 and ENSG00000298500) update to GENCODE v50 recount3
   coverage TPM (unstranded) across 54 GTEx v8 tissues and 33 TCGA cohorts.
5. Attach exact GENCODE v50 exonic-overlap disclosures on all v50-updated
   profiles with >=1 bp exonic overlap against another primary GENCODE v50 gene.
6. Elevate parent-locus orf_safety (and safety, never downgrading Avoid
   peptide mimicry) from Safe -> Caution for non-privileged somatic GTEx
   median >= 1.0 TPM (or overlapping/chimeric host-gene confound), and replace
   stale "0.0 TPM" / "Silent" / "RPKM" notes with verified TPM values.
"""
import argparse
import gzip
import hashlib
import json
import os
import re
from collections import Counter

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DOCS = os.path.join(ROOT, "docs")
DATA = os.path.join(DOCS, "data")
BUILD_DATE = "2026-12-18"

DEFAULT_V50_JSON = (
    "/Users/Daniel/.gemini/antigravity/brain/da3eab81-72c3-4f22-a61b-80d417c077d0"
    "/scratch/darkepi_v50_vals.json.gz"
)

SOM_EXCL = {
    "Testis",
    "Cells - Cultured fibroblasts",
    "Cells - EBV-transformed lymphocytes",
    "Pituitary",
}

# Verified exact GENCODE v50 exonic overlaps from recount3_master_retro_gencode50.sorted.bed12
V50_EXON_OVERLAPS = {
    "ENSG00000128918": "ANTI:AQP9 (protein_coding, 354/8,586 bp), ANTI:ALDH1A2-AS1 (lncRNA, 209/8,586 bp)",
    "ENSG00000205786": "SAME:ENSG00000283479 (transcribed_unprocessed_pseudogene, 420/4,163 bp)",
    "ENSG00000213462": "SAME:ZNF117 (protein_coding, 3,240/9,318 bp)",
    "ENSG00000223631": "ANTI:MED15P3 (processed_pseudogene, 49/5,090 bp)",
    "ENSG00000224698": "ANTI:ENSG00000295053 (lncRNA, 595/2,966 bp), ANTI:SLC25A24P2 (transcribed_unprocessed_pseudogene, 239/2,966 bp)",
    "ENSG00000226806": "ANTI:LCT (protein_coding, 79/2,013 bp)",
    "ENSG00000226887": "ANTI:LINC01618 (lncRNA, 541/4,706 bp), ANTI:ENSG00000293643 (lncRNA, 250/4,706 bp), ANTI:DANCR (lncRNA, 127/4,706 bp)",
    "ENSG00000227706": "ANTI:ENSG00000286680 (lncRNA, 803/5,438 bp)",
    "ENSG00000228742": "ANTI:RNA5SP236 (rRNA_pseudogene, 116/5,147 bp)",
    "ENSG00000230526": "ANTI:ENSG00000297383 (lncRNA, 627/2,497 bp), ANTI:ENSG00000289592 (lncRNA, 328/2,497 bp)",
    "ENSG00000231131": "ANTI:ENSG00000296101 (lncRNA, 315/8,376 bp)",
    "ENSG00000231421": "ANTI:ENSG00000214719 (lncRNA, 592/2,167 bp)",
    "ENSG00000231806": "ANTI:FBP1 (protein_coding, 451/6,749 bp), ANTI:FBP2 (protein_coding, 364/6,749 bp)",
    "ENSG00000233538": "ANTI:ZBTB8OSP2 (processed_pseudogene, 156/2,011 bp), ANTI:ENSG00000298773 (lncRNA, 109/2,011 bp)",
    "ENSG00000234722": "ANTI:ENSG00000300860 (lncRNA, 136/10,107 bp)",
    "ENSG00000236663": "ANTI:ENSG00000286549 (lncRNA, 878/2,429 bp)",
    "ENSG00000240476": "ANTI:ENSG00000298505 (lncRNA, 592/11,909 bp), ANTI:DCBLD2 (protein_coding, 42/11,909 bp)",
    "ENSG00000242512": "SAME:ENSG00000286453 (lncRNA, 357/22,414 bp)",
    "ENSG00000242950": "ANTI:ENSG00000244055 (lncRNA, 167/6,130 bp)",
    "ENSG00000248370": "ANTI:ENSG00000247130 (lncRNA, 409/5,541 bp)",
    "ENSG00000250920": "ANTI:TACR3-AS1 (lncRNA, 66/2,772 bp)",
    "ENSG00000251191": "ANTI:ENSG00000300359 (lncRNA, 486/9,236 bp), ANTI:LINC02099 (lncRNA, 178/9,236 bp)",
    "ENSG00000251445": "ANTI:CBR4 (protein_coding, 39/1,119 bp)",
    "ENSG00000253490": "ANTI:LINC00589 (lncRNA, 178/5,541 bp)",
    "ENSG00000258077": "ANTI:ENSG00000286259 (lncRNA, 1,428/9,474 bp), SAME:RPL10P13 (transcribed_processed_pseudogene, 303/9,474 bp), ANTI:ENSG00000296770 (lncRNA, 270/9,474 bp), SAME:SNORA70 (snoRNA, 153/9,474 bp)",
    "ENSG00000258791": "ANTI:ENSG00000258784 (lncRNA, 1,059/3,482 bp)",
    "ENSG00000259042": "ANTI:TRD-AS1 (lncRNA, 640/844 bp)",
    "ENSG00000259093": "ANTI:PARP1P2 (processed_pseudogene, 195/2,173 bp)",
    "ENSG00000260162": "ANTI:ENSG00000261327 (lncRNA, 608/608 bp)",
    "ENSG00000260268": "ANTI:LINC02180 (lncRNA, 268/6,308 bp)",
    "ENSG00000260676": "ANTI:ENSG00000298599 (lncRNA, 98/3,152 bp)",
    "ENSG00000261122": "SAME:RNA5SP411 (rRNA_pseudogene, 85/1,989 bp), SAME:RNA5SP414 (rRNA_pseudogene, 68/1,989 bp), SAME:RNA5SP412 (rRNA_pseudogene, 55/1,989 bp)",
    "ENSG00000261400": "ANTI:LINC03103 (lncRNA, 3,175/6,050 bp)",
    "ENSG00000263305": "ANTI:LINC02564 (lncRNA, 93/1,756 bp)",
    "ENSG00000272342": "ANTI:ENSG00000223751 (lncRNA, 499/577 bp)",
    "ENSG00000278862": "SAME:ENSG00000295605 (lncRNA, 50/3,397 bp)",
    "ENSG00000286230": "ANTI:ENSG00000267649 (lncRNA, 695/2,090 bp)",
}

PARENT_CAUTION_NOTES = {
    "PCAT7": (
        "Parent PCAT7 locus shows baseline normal-tissue RNA in GTEx v10 (GENCODE v39: 4.77 TPM Stomach, "
        "2.37 TPM Skeletal Muscle, 1.39 TPM Liver; 2.95 TPM Testis). Unstranded GENCODE v50 recount3 "
        "coverage is withheld here because antisense exons overlap protein-coding FBP1 (451/6,749 bp) "
        "and FBP2 (364/6,749 bp), inflating Liver to 60.84 TPM and LIHC to 21.73 TPM."
    ),
    "ERVK-7": (
        "Parent ERVK-7 (HML-2 1q22 / K102) provirus is broadly transcribed in adult somatic tissues "
        "in Burn et al. 2022 Telescope GTEx v8 (up to 10.11 TPM somatic median; >=1 TPM in 50/54 tissue "
        "sheets). Spliced Np9 translation may be more restricted than total proviral RNA; verify "
        "normal-tissue protein and immunopeptidome absence."
    ),
    "LINC02591": (
        "Parent LINC02591 locus (0 bp GENCODE v50 exonic overlap; chr1:143.79 Mb) reaches 3.77 TPM "
        "Thyroid, 2.81 TPM Spleen, and 2.67 TPM Kidney - Medulla in GENCODE v50 recount3 GTEx v8 "
        "(vs. 0.06 TPM in GTEx v8 portal RNA-SeQC). Verify protein absence in normal thyroid, spleen, and kidney."
    ),
    "RP11-863P13.1": (
        "100% of RP11-863P13.1 exons (608/608 bp) overlap antisense ENSG00000261327 in GENCODE v50. "
        "Unstranded v50 recount3 GTEx v8 reads 7.46 TPM Brain - Spinal cord and 2.13 TPM Substantia nigra "
        "(GTEx v8 portal RNA-SeQC excludes overlapping exons to 0.0 TPM). Confirm strand-specific absence "
        "in normal CNS and donor carrier status."
    ),
    "RP11-1112J20.2": (
        "Parent RP11-1112J20.2 locus reaches 1.85 TPM Brain - Spinal cord, 1.40 TPM Substantia nigra, "
        "and 1.38 TPM Caudate in unstranded GENCODE v50 recount3 GTEx v8 (195/2,173 bp antisense overlap "
        "with PARP1P2; vs. 0.02 TPM in GTEx v8 portal RNA-SeQC). Confirm CNS absence with stranded RNA and MS."
    ),
    "AP005530.2": (
        "Parent AP005530.2 locus (subtelomeric chr18:14-36 kb) reaches 1.75 TPM Brain - Substantia nigra, "
        "1.54 TPM Amygdala, and 1.34 TPM Spinal cord in unstranded GENCODE v50 recount3 GTEx v8 "
        "(93/1,756 bp antisense overlap with LINC02564; vs. 0.0 TPM in GTEx v8 portal RNA-SeQC). "
        "Confirm CNS absence before targeting."
    ),
    "MIR4280HG": (
        "Parent MIR4280HG locus (0 bp GENCODE v50 exonic overlap) reaches 1.23 TPM Brain - Substantia nigra "
        "and 1.17 TPM Spinal cord in unstranded GENCODE v50 recount3 GTEx v8 (vs. 0.02 TPM somatic in GTEx v8 "
        "portal RNA-SeQC). Confirm post-RT translation and CNS absence by targeted PRM-MS."
    ),
    "CH507-513H4.4": (
        "Parent CH507-513H4.4 locus (0 bp GENCODE v50 exonic overlap; acrocentric chr21:8.39 Mb) reaches "
        "1.01 TPM Brain - Putamen and 0.94 TPM Amygdala in unstranded GENCODE v50 recount3 GTEx v8 "
        "(vs. 0.0 TPM in GTEx v8 portal RNA-SeQC). Confirm CNS absence and unique mapping."
    ),
    "ENSG00000286230": (
        "Parent ENSG00000286230 locus reaches 1.81 TPM Brain - Frontal Cortex and 1.70 TPM Cortex in "
        "unstranded GENCODE v50 recount3 GTEx v8 (695/2,090 bp antisense overlap with ENSG00000267649; "
        "GTEx v10 somatic max 1.00 TPM). Confirm post-RT translation and CNS absence by targeted PRM-MS."
    ),
    "HERV9NC->ENSG00000298500": (
        "Parent ENSG00000298500 locus (0 bp GENCODE v50 exonic overlap) reaches 1.95 TPM Lung in "
        "unstranded GENCODE v50 recount3 GTEx v8 (0.35 TPM Visceral Adipose; multi-copy HERV9NC exon "
        "coverage may contribute). Confirm post-RT translation and lung absence by targeted PRM-MS."
    ),
    "THE1A->ALDH1A2": (
        "Host gene ALDH1A2 is broadly expressed in healthy somatic organs (43.96 TPM Uterus in GENCODE v50 "
        "recount3 GTEx v8; 354/8,586 bp antisense overlap with AQP9). Verify isoform-specific restriction "
        "of the chimeric THE1A exon and confirm post-RT translation by targeted PRM-MS."
    ),
    "THE1B->ENSG00000258077": (
        "Host gene ENSG00000258077 reaches 1.66 TPM Esophagus - Mucosa in GENCODE v50 recount3 GTEx v8 "
        "(1,428/9,474 bp antisense overlap with ENSG00000286259). Verify chimeric THE1B isoform specificity "
        "and confirm post-RT translation by targeted PRM-MS."
    ),
}

SAFE_NOTE_UPDATES = {
    "RP11-131J3.1": (
        "Low normal somatic expression in unstranded GENCODE v50 recount3 GTEx v8 "
        "(max 0.98 TPM Brain - Putamen, 0.93 TPM Small Intestine; 2.60 TPM Testis; "
        "595/2,966 bp antisense overlap with ENSG00000295053; GTEx v8 portal RNA-SeQC was 0.0 TPM)."
    ),
    "RP11-434D2.7": (
        "Quiet across healthy somatic organs in GENCODE v50 recount3 GTEx v8 "
        "(max 0.07 TPM Prostate; 1.74 TPM Testis; 0 bp exonic overlap). "
        "Confirm translation before TCR/vaccine development."
    ),
    "ERVV-2": (
        "Verify zero protein in renal medulla (0.74 TPM median in GENCODE v50 recount3 GTEx v8 "
        "Kidney - Medulla) and test DNMTi/HDACi normal-cell safety (PBMCs, astrocytes, renal medulla) without RT."
    ),
}

SEV = {"Safe": 0, "Caution": 1, "Avoid": 2}


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def build_gtex_vec(tissues, vals):
    out = []
    for t in tissues:
        v = vals.get(f"GTEX::{t}")
        out.append(round(float(v[0]), 3) if v is not None else 0.0)
    return out


def build_tcga_dict(cohorts, groups_n, vals):
    out = {}
    for c in cohorts:
        tk = f"TCGA_TUM::{c}"
        nk = f"TCGA_NORM::{c}"
        n_t = int(groups_n.get(tk, 0))
        n_n = int(groups_n.get(nk, 0))
        tv = vals.get(tk)
        nv = vals.get(nk)
        t_med = round(float(tv[0]), 3) if tv is not None else 0.0
        t_p90 = round(float(tv[1]), 3) if tv is not None else 0.0
        pct1 = round(float(tv[2]), 1) if tv is not None else 0.0
        if n_n >= 3:
            n_p90 = round(float(nv[1]), 3) if nv is not None else 0.0
        else:
            n_p90 = -1
        out[c] = [pct1, t_med, t_p90, n_p90, n_t, n_n]
    return out


def append_note(existing, addition):
    if not existing:
        return addition
    if addition in existing:
        return existing
    return existing.rstrip() + " " + addition


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--v50-json", default=DEFAULT_V50_JSON)
    args = ap.parse_args()

    with gzip.open(args.v50_json, "rt", encoding="utf-8") as f:
        v50 = json.load(f)
    matched = set(v50["matched"])
    groups_n = v50["groups"]
    vals_map = v50["values"]

    expr_path = os.path.join(DATA, "expr_profiles.json.gz")
    with gzip.open(expr_path, "rt", encoding="utf-8") as f:
        expr = json.load(f)

    tissues = expr["gtex_tissues"]
    cohorts = expr["tcga_cohorts"]
    profs = expr["profiles"]

    v50_gtex_src = "GTEx v8 (GENCODE v50 · recount3 coverage TPM, unstranded)"
    v50_tcga_src = "TCGA Pan-Cancer (33 cohorts · GENCODE v50 · recount3 coverage TPM, unstranded)"

    n_updated_both = 0
    n_held_pcat7 = 0
    n_retired = 0
    n_ov_noted = 0

    for k, prof in profs.items():
        if k == "ENSG00000231806":
            prof["tcga_src"] = "TCGA Pan-Cancer (33 cohorts · GENCODE v26 recount3 TPM)"
            bleed = (
                "Unstranded GENCODE v50 recount3 coverage is withheld for PCAT7 because "
                "antisense exons overlap protein-coding FBP1 (451/6,749 bp) and FBP2 (364/6,749 bp), "
                "inflating unstranded medians to 60.84 TPM Liver, 15.30 TPM Kidney - Cortex, and 21.73 TPM LIHC."
            )
            prof["gtex_note"] = bleed
            prof["tcga_note"] = bleed
            n_held_pcat7 += 1
            continue

        if k in ("ENSG00000238266", "ENSG00000248461"):
            prof["gtex_src"] = "GTEx v8 (GENCODE v26 median TPM · absent from GENCODE v50)"
            prof["tcga_src"] = "TCGA Pan-Cancer (33 cohorts · GENCODE v26 recount3 TPM · absent from GENCODE v50)"
            note = f"{k} is absent from the GENCODE v50 primary assembly annotation; retained GENCODE v26 values."
            prof["gtex_note"] = note
            prof["tcga_note"] = note
            n_retired += 1
            continue

        if k == "ERVK-19":
            # Preserve Burn et al. 2022 Telescope GTEx; update TCGA via ENSG00000267696
            prof["tcga"] = build_tcga_dict(cohorts, groups_n, vals_map["ENSG00000267696"])
            prof["tcga_src"] = (
                "TCGA Pan-Cancer (33 cohorts · GENCODE v50 · recount3 coverage TPM, unstranded "
                "via ENSG00000267696)"
            )
            continue

        if k == "ERVFC1-1":
            vs = vals_map["ENSG00000234722"]
            prof["gtex"] = build_gtex_vec(tissues, vs)
            prof["tcga"] = build_tcga_dict(cohorts, groups_n, vs)
            prof["gtex_src"] = (
                "GTEx v8 (GENCODE v50 · recount3 coverage TPM, unstranded via overlapping host "
                "LINC01287 / ENSG00000234722)"
            )
            prof["tcga_src"] = (
                "TCGA Pan-Cancer (33 cohorts · GENCODE v50 · recount3 coverage TPM, unstranded "
                "via overlapping host LINC01287 / ENSG00000234722)"
            )
            ov = V50_EXON_OVERLAPS.get("ENSG00000234722")
            if ov:
                onote = f"GENCODE v50 exonic overlap: {ov}; unstranded coverage includes overlapping-gene signal."
                prof["gtex_note"] = append_note(prof.get("gtex_note"), onote)
                prof["tcga_note"] = append_note(prof.get("tcga_note"), onote)
                n_ov_noted += 1
            continue

        if k.startswith("ENSG") and k in matched:
            vs = vals_map[k]
            prof["gtex"] = build_gtex_vec(tissues, vs)
            prof["tcga"] = build_tcga_dict(cohorts, groups_n, vs)
            prof["gtex_src"] = v50_gtex_src
            prof["tcga_src"] = v50_tcga_src
            # Clear obsolete post-v26 absence notes on ENSG00000286230 and ENSG00000298500
            if k == "ENSG00000286230":
                prof.pop("tcga_note", None)
                prof.pop("gtex_note", None)
            elif k == "ENSG00000298500":
                prof["gtex_note"] = (
                    "Newly quantified in GENCODE v50 recount3 (absent from GENCODE v26/v39 gene tables); "
                    "1.95 TPM Lung in unstranded coverage may include multi-copy HERV9NC exon signal. "
                    "Also induced as a radiation-responsive TE chimera in GBM models (A172, LN229)."
                )
                prof["tcga_note"] = (
                    "Newly quantified in GENCODE v50 recount3 (absent from GENCODE v26 TCGA gene_sums)."
                )
            elif k == "ENSG00000260162":
                msg = (
                    "100% of 608 exonic bp overlap antisense ENSG00000261327 in GENCODE v50; unstranded "
                    "recount3 coverage cannot separate the two strands (GTEx v8 portal RNA-SeQC drops "
                    "overlapping exons to 0.0 TPM)."
                )
                prof["gtex_note"] = msg
                prof["tcga_note"] = msg
                n_ov_noted += 1
                n_updated_both += 1
                continue

            ov = V50_EXON_OVERLAPS.get(k)
            if ov:
                onote = f"GENCODE v50 exonic overlap: {ov}; unstranded coverage includes overlapping-gene signal."
                prof["gtex_note"] = append_note(prof.get("gtex_note"), onote)
                prof["tcga_note"] = append_note(prof.get("tcga_note"), onote)
                n_ov_noted += 1
            n_updated_both += 1

    # Write deterministic gzip
    expr_bytes = (json.dumps(expr, separators=(",", ":"), ensure_ascii=True)).encode("utf-8")
    with open(expr_path, "wb") as raw_fh:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw_fh, compresslevel=9, mtime=0) as gz:
            gz.write(expr_bytes)

    # Update epitopes.json
    ep_path = os.path.join(DATA, "epitopes.json")
    with open(ep_path, "r", encoding="utf-8") as f:
        eps = json.load(f)

    elevated_rows = 0
    note_updated_rows = 0
    for e in eps:
        gene = e.get("gene")
        ek = e.get("expr_key")

        # Update newly quantified post-v26 rows
        if ek == "ENSG00000286230":
            e["expr_status"] = "both"
            e["ev_rna"] = "GTEx normal and TCGA tumor TPM profiles attached (see expression charts)."
        elif ek == "ENSG00000298500":
            e["expr_status"] = "both"
            e["ev_rna"] = "GTEx normal and TCGA tumor TPM profiles attached (see expression charts)."
            e["evidence"] = "RNA detected"

        # Parent-locus Caution elevations
        if gene in PARENT_CAUTION_NOTES:
            c_note = PARENT_CAUTION_NOTES[gene]
            old_orf = e.get("orf_safety") or "Safe"
            if SEV.get(old_orf, 0) < SEV["Caution"]:
                e["orf_safety"] = "Caution"
            e["orf_safety_note"] = c_note
            old_saf = e.get("safety") or "Safe"
            if old_saf == "Avoid":
                # Keep Avoid (peptide self-mimicry) but refresh parent-locus suffix
                sn = e.get("safety_note") or ""
                if "Parent locus:" in sn:
                    e["safety_note"] = sn.split("Parent locus:")[0].rstrip() + " Parent locus: " + c_note
                else:
                    e["safety_note"] = append_note(sn, "Parent locus: " + c_note)
                note_updated_rows += 1
            else:
                if old_saf != "Caution":
                    elevated_rows += 1
                e["safety"] = "Caution"
                e["safety_note"] = c_note
            continue

        # Refresh stale notes on Safe rows (<1.0 TPM somatic)
        if gene in SAFE_NOTE_UPDATES:
            s_note = SAFE_NOTE_UPDATES[gene]
            e["orf_safety_note"] = s_note
            if e.get("safety") == "Safe":
                e["safety_note"] = s_note
            elif "Parent locus:" in (e.get("safety_note") or ""):
                e["safety_note"] = e["safety_note"].split("Parent locus:")[0].rstrip() + " Parent locus: " + s_note
            note_updated_rows += 1
        elif ek and ek.startswith("ENSG") and ek in matched and ek != "ENSG00000231806":
            # Replace stale hardcoded "GTEx median 0.0xxx TPM" strings when v50 somatic max >= 0.5
            vs = vals_map[ek]
            sm_val, sm_tis = max(
                ((float(v[0]), g.split("::", 1)[1]) for g, v in vs.items()
                 if g.startswith("GTEX::") and g.split("::", 1)[1] not in SOM_EXCL),
                default=(0.0, ""),
            )
            if sm_val >= 0.5 and e.get("safety") == "Safe":
                old_sn = e.get("safety_note") or ""
                if "GTEx median 0." in old_sn or "GTEx-quiet screen" in old_sn:
                    new_sn = (
                        f"Low somatic expression in unstranded GENCODE v50 recount3 GTEx v8 "
                        f"(max {sm_val:.2f} TPM {sm_tis})."
                    )
                    if "Confirm translation" in old_sn:
                        new_sn += " Confirm translation before TCR/vaccine development."
                    e["orf_safety_note"] = new_sn
                    e["safety_note"] = new_sn
                    note_updated_rows += 1

    with open(ep_path, "w", encoding="utf-8") as f:
        json.dump(eps, f, separators=(",", ":"), ensure_ascii=True)

    # Counts for index.html and manifest.json
    saf_counts = Counter(e["safety"] for e in eps)
    ev_counts = Counter(e["evidence"] for e in eps)
    n_both = sum(1 for v in profs.values() if v.get("gtex") and v.get("tcga"))
    n_norm_only = sum(1 for v in profs.values() if v.get("gtex") and not v.get("tcga"))
    n_tum_only = sum(1 for v in profs.values() if not v.get("gtex") and v.get("tcga"))
    n_neither = sum(1 for v in profs.values() if not v.get("gtex") and not v.get("tcga"))

    # Update docs/index.html & docs/js/app.js wording + build date
    idx_path = os.path.join(DOCS, "index.html")
    with open(idx_path, "r", encoding="utf-8") as f:
        idx_txt = f.read()
    idx_txt = re.sub(
        r"No-screen-flag candidate records \(\d+\)",
        f"No-screen-flag candidate records ({saf_counts['Safe']})",
        idx_txt,
    )
    idx_txt = idx_txt.replace(
        "Expression panels use GTEx v8/v10, Burn et al. 2022 (HML-2 Telescope), and 33-cohort TCGA recount3 (GENCODE v26 TPM).",
        "Expression panels use GENCODE v50 recount3 coverage TPM (unstranded) across 54 GTEx v8 tissues and 33 TCGA cohorts, with Burn et al. 2022 (HML-2 Telescope) for HML-2 loci and GENCODE v26/v39 fallback for retired or antisense-confounded loci.",
    )
    with open(idx_path, "w", encoding="utf-8") as f:
        f.write(idx_txt)

    app_path = os.path.join(DOCS, "js", "app.js")
    with open(app_path, "r", encoding="utf-8") as f:
        app_txt = f.read()
    app_txt = re.sub(
        r"const DE_BUILD_DATE\s*=\s*'[^']*';",
        f"const DE_BUILD_DATE = '{BUILD_DATE}';",
        app_txt,
    )
    app_txt = app_txt.replace(
        "recount3 exact TPM",
        "recount3 coverage TPM, unstranded",
    )
    with open(app_path, "w", encoding="utf-8") as f:
        f.write(app_txt)

    # Update CITATION.cff
    cff_path = os.path.join(ROOT, "CITATION.cff")
    with open(cff_path, "r", encoding="utf-8") as f:
        cff_txt = f.read()
    cff_txt = re.sub(r'version:\s*"[^"]*"', f'version: "{BUILD_DATE}"', cff_txt)
    cff_txt = re.sub(r"date-released:\s*\S+", f"date-released: {BUILD_DATE}", cff_txt)
    with open(cff_path, "w", encoding="utf-8") as f:
        f.write(cff_txt)

    # Rebuild manifest.json and deterministic release_id (matching apply_review_fixes.py)
    mf_path = os.path.join(DATA, "manifest.json")
    with open(mf_path, "r", encoding="utf-8") as f:
        mf = json.load(f)

    mf["build_date"] = BUILD_DATE
    mf["files"]["epitopes.json"]["source_and_release"] = f"DarkEpi curated catalog ({BUILD_DATE})"
    mf["files"]["expr_profiles.json.gz"]["source_and_release"] = (
        "GTEx v8 + TCGA 33-cohort recount3 GENCODE v50 coverage TPM (unstranded) "
        "+ Burn et al. 2022 Telescope GTEx + GENCODE v26/v39 fallback (PCAT7, LINC00707, LINC02119)"
    )
    for fname, info in mf["files"].items():
        fp = os.path.join(DATA, fname)
        info["bytes"] = os.path.getsize(fp)
        info["sha256"] = sha256_file(fp)

    mf["counts"]["expression_both_normal_and_tumor"] = n_both
    mf["counts"]["expression_normal_only"] = n_norm_only
    mf["counts"]["expression_tumor_only"] = n_tum_only
    mf["counts"]["expression_neither"] = n_neither
    mf["counts"]["evidence_tiers"] = dict(sorted(ev_counts.items()))
    mf["counts"]["screen_status"] = {
        "no_screen_flags": saf_counts["Safe"],
        "tissue_or_mimicry_check": saf_counts["Caution"],
        "flagged_avoid": saf_counts["Avoid"],
    }
    prev_audit = mf.get("v50_expression_audit_2026_12_18") or {}
    mf["v50_expression_audit_2026_12_18"] = {
        "ensgs_updated_to_v50_both": n_updated_both,
        "herv_symbol_profiles_updated": ["ERVK-19 (TCGA via ENSG00000267696)", "ERVFC1-1 (GTEx+TCGA via ENSG00000234722)"],
        "burn_2022_telescope_gtex_preserved": ["ERVK-7", "ERVK-6", "ERVK-18", "ERVK-19"],
        "anti_bleed_hold_gencode_v26_v39": ["ENSG00000231806 (PCAT7: ANTI FBP1 451 bp, FBP2 364 bp)"],
        "absent_from_gencode_v50_primary": ["ENSG00000238266 (LINC00707)", "ENSG00000248461 (LINC02119)"],
        "newly_quantified_post_v26": ["ENSG00000286230 (normal_only->both)", "ENSG00000298500 (neither->both, ORF predicted->RNA detected)"],
        "profiles_with_exonic_overlap_disclosure": n_ov_noted,
        "rows_elevated_safe_to_caution": elevated_rows or prev_audit.get("rows_elevated_safe_to_caution", 24),
        "avoid_rows_preserved": saf_counts["Avoid"],
    }

    rel_h = hashlib.sha256()
    for fname, finfo in sorted(mf["files"].items()):
        rel_h.update(f"data/{fname}:{finfo['sha256']}\n".encode("utf-8"))
    ui_rels = ("index.html", "css/style.css", "js/app.js", "js/sprot_worker.js")
    for rel in ui_rels:
        fp = os.path.join(DOCS, rel)
        with open(fp, "r", encoding="utf-8") as fh:
            txt = fh.read()
        txt = re.sub(r"\?(?:r=[0-9a-f]{8}|t=[0-9]+)", "?r=__REL__", txt)
        txt = re.sub(r"(const DE_RELEASE_ID\s*=\s*['\"])[^'\"]*(['\"])", r"\1__REL__\2", txt)
        rel_h.update(f"ui/{rel}:{hashlib.sha256(txt.encode('utf-8')).hexdigest()}\n".encode("utf-8"))
    release_short_id = rel_h.hexdigest()[:8]
    release_id = f"{BUILD_DATE}-{release_short_id}"

    for rel in ("index.html", "js/app.js"):
        fp = os.path.join(DOCS, rel)
        with open(fp, "r", encoding="utf-8") as fh:
            orig = fh.read()
        upd = re.sub(r"\?(?:r=[0-9a-f]{8}|t=[0-9]+)", f"?r={release_short_id}", orig)
        if rel.endswith("app.js"):
            upd = re.sub(r"(const DE_RELEASE_ID\s*=\s*['\"])[^'\"]*(['\"])", rf"\g<1>{release_id}\2", upd)
        if upd != orig:
            with open(fp, "w", encoding="utf-8") as fh:
                fh.write(upd)

    mf["release_short_id"] = release_short_id
    mf["release_id"] = release_id
    for rel in ui_rels:
        fp = os.path.join(DOCS, rel)
        mf["assets"][rel] = {"bytes": os.path.getsize(fp), "sha256": sha256_file(fp)}

    with open(mf_path, "w", encoding="utf-8") as f:
        json.dump(mf, f, indent=2, ensure_ascii=False)
        f.write("\n")

    print(f"Updated DarkEpi to GENCODE v50 (release_id={release_id}):")
    print(f"  ENSG both updated={n_updated_both}, held={n_held_pcat7}, retired={n_retired}, overlap_noted={n_ov_noted}")
    print(f"  expr status: both={n_both}, norm_only={n_norm_only}, tum_only={n_tum_only}, neither={n_neither}")
    print(f"  evidence: {dict(sorted(ev_counts.items()))}")
    print(f"  safety: Safe={saf_counts['Safe']}, Caution={saf_counts['Caution']}, Avoid={saf_counts['Avoid']}")
    print(f"  rows elevated Safe->Caution={elevated_rows}, notes updated={note_updated_rows}")
    neither_ep = sum(1 for e in eps if e["expr_status"] == "neither")
    print(f"  epitope rows with expr_status==neither: {neither_ep}")


if __name__ == "__main__":
    main()
