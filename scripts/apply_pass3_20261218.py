#!/usr/bin/env python3
"""
Apply approved 2026-12-18 DarkEpi updates (Items 2 & 3):
1. Reassign SPPPSPSGL__AC005256.1 from 117 aa Exon 3 TTG ORF (98.7%, lacks peptide)
   to Aim (a1) non-ref 91 aa ATG ORF (chr19:1747027 G>A, 106/462 = 22.94%,
   AFR 12.1%, AMR 38.6%, EAS 29.4%, EUR 20.0%, SAS 18.1%; preserves legacy fields).
   Updates evidence from Ribosome profiling -> RNA detected because direct
   HCT116_CHX+ Ribo-seq showed 0 sense RPFs on Exon 1 Aim (a1) ATG (25 RPFs were
   on the overlapping Exon 3 TTG_117aa ORF).
2. Relabel FLLPIKPVL__LINC00520 (aa 74-82) and LSRLPSIAF__LINC00520 (aa 64-72)
   from '48 aa MS-verified ORF' to '85 aa GENCODE Ribo-seq (c14norep56)'
   (matching the exact 85 aa sequence in all_7264_gencode_riboseq_hprc_v2.tsv,
   462/462 = 100.0%; preserves orf_legacy).
3. Attach exact GENCODE v50 / RepeatMasker recount3 coverage TPM profiles
   (med, p90, pct_gt1, n_ok across 54 GTEx v8 tissues + 33 TCGA cohorts, extracted
   from PanDarkDB Pax merged per_group TSVs in herv6_v50_recount3_20261218.json.gz)
   for 6 previously partial/unprofiled targets:
   - ERVS71-1: GTEx + TCGA via ENSG00000293570.1 (0 bp GENCODE v50 exonic overlap)
   - ERVPABLB-1: GTEx + TCGA via stitched PABL_B-int__3p24.3__chr3_16764697_16771916_p
   - THE1B_chr2_113M: GTEx + TCGA via THE1B__2q14.1__chr2_113054101_113056020_m
   - ERVK-6 (7p22.1a / K108a): TCGA only (retains Burn et al. 2022 Telescope GTEx)
   - ERVK-7 (1q22 / K102): TCGA only (retains Burn et al. 2022 Telescope GTEx)
   - ERVK-18 (1q23.3 / K18): TCGA only (retains Burn et al. 2022 Telescope GTEx)

Run `python3 scripts/fix_audit_20261218.py` afterward to sync cancer_summary,
gtex_screen_status, manifest.json counts/checksums, and release_id.
"""
import gzip
import json
import os

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DATA = os.path.join(ROOT, "docs", "data")
SCRIPTS = os.path.dirname(os.path.abspath(__file__))
HERV6_PATH = os.path.join(SCRIPTS, "herv6_v50_recount3_20261218.json.gz")
PRIMARY_PATH = os.path.join(SCRIPTS, "primary_hprc_v2_counts_20261218.json")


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
        n_p90 = round(float(nv[1]), 3) if (n_n >= 3 and nv is not None) else -1
        out[c] = [pct1, t_med, t_p90, n_p90, n_t, n_n]
    return out


def main():
    with gzip.open(HERV6_PATH, "rt", encoding="utf-8") as f:
        h6 = json.load(f)
    groups_n = h6["groups"]
    vals_map = h6["values"]

    # 1. Update primary_hprc_v2_counts_20261218.json
    with open(PRIMARY_PATH, "r", encoding="utf-8") as f:
        pc = json.load(f)

    a1_anc = {"AFR": 12.1, "AMR": 38.6, "EAS": 29.4, "EUR": 20.0, "SAS": 18.1}
    pc["SPPPSPSGL__AC005256.1"] = {
        "anc": a1_anc,
        "curated_tx": "ENST00000844822",
        "denom": 462,
        "match_status": "verified_primary_a1",
        "n_intact": 106,
        "pct_global": 22.94,
        "sample_edits": "1747027:G>A",
        "source_aa": 91,
        "source_file": "final_verified_aim_a1_hprc_orfs.tsv",
        "source_id": "A1|AC005256.1|91aa",
        "source_tx": "ENST00000844822",
        "track": "Aim (a1) non-ref HPRC ORF",
    }
    for rid in ("FLLPIKPVL__LINC00520", "LSRLPSIAF__LINC00520"):
        pc[rid] = {
            "anc": {"AFR": 100.0, "AMR": 100.0, "EAS": 100.0, "EUR": 100.0, "SAS": 100.0},
            "curated_orf": "85 aa GENCODE Ribo-seq (c14norep56)",
            "denom": 462,
            "match_status": "verified_primary_gc",
            "n_intact": 462,
            "pct_global": 100.0,
            "source_aa": 85,
            "source_file": "all_7264_gencode_riboseq_hprc_v2.tsv",
            "source_id": "c14norep56",
            "track": "Aim (b) GENCODE Ribo-seq",
        }
    with open(PRIMARY_PATH, "w", encoding="utf-8") as f:
        json.dump(pc, f, indent=2, sort_keys=True)
        f.write("\n")

    # 2. Update expr_profiles.json.gz for the 6 targets
    expr_path = os.path.join(DATA, "expr_profiles.json.gz")
    with gzip.open(expr_path, "rt", encoding="utf-8") as f:
        expr = json.load(f)
    tissues = expr["gtex_tissues"]
    cohorts = expr["tcga_cohorts"]
    profs = expr["profiles"]

    # ERVS71-1 (GTEx + TCGA via ENSG00000293570.1)
    ervs_v = vals_map["ENSG00000293570.1"]
    ervs_note = (
        "GENCODE v50 protein-coding gene ENSG00000293570.1 (ERVS71-1 / envT, chr19:20,358,163-20,371,960 +, "
        "3,123 bp; 0 bp exonic overlap with other GENCODE v50 genes, intronic to antisense ENSG00000291130.2). "
        "Unstranded STAR coverage TPM; full-length stitched HERVS71-int (8,739 bp) shows concordant thyroid "
        "enrichment (28.28 TPM GTEx Thyroid, 88.9% TCGA THCA)."
    )
    profs["ERVS71-1"] = {
        "gtex": build_gtex_vec(tissues, ervs_v),
        "gtex_src": "GTEx v8 (GENCODE v50 · recount3 coverage TPM, unstranded via ENSG00000293570.1)",
        "gtex_note": ervs_note,
        "tcga": build_tcga_dict(cohorts, groups_n, ervs_v),
        "tcga_src": "TCGA Pan-Cancer (33 cohorts · GENCODE v50 · recount3 coverage TPM, unstranded via ENSG00000293570.1)",
        "tcga_note": ervs_note,
    }

    # ERVPABLB-1 (GTEx + TCGA via stitched PABL_B-int)
    pabl_v = vals_map["PABL_B-int__3p24.3__chr3_16764697_16771916_p"]
    pabl_note = (
        "Stitched RepeatMasker PABL_B-int locus (chr3:16,764,697-16,771,916 +, 6,924 bp), enclosing the "
        "514 aa ERVPABLB-1 envelope ORF (chr3:16,767,539-16,770,423 +). Overlaps sense-strand GENCODE v50 "
        "lncRNA PLCL2UT (ENSG00000303350.1, 409/6,924 bp; max somatic 0.127 TPM). Unstranded STAR coverage TPM "
        "(not repeat-aware EM)."
    )
    profs["ERVPABLB-1"] = {
        "gtex": build_gtex_vec(tissues, pabl_v),
        "gtex_src": "GTEx v8 (recount3 coverage TPM, unstranded via stitched PABL_B-int 3p24.3)",
        "gtex_note": pabl_note,
        "tcga": build_tcga_dict(cohorts, groups_n, pabl_v),
        "tcga_src": "TCGA Pan-Cancer (33 cohorts · recount3 coverage TPM, unstranded via stitched PABL_B-int 3p24.3)",
        "tcga_note": pabl_note,
    }

    # THE1B_chr2_113M (GTEx + TCGA via THE1B LTR)
    the1b_v = vals_map["THE1B__2q14.1__chr2_113054101_113056020_m"]
    the1b_note = (
        "RepeatMasker THE1B locus (chr2:113,054,101-113,056,020 -, 1,920 bp; 0 bp GENCODE v50 exonic overlap), "
        "overlapping the 5' 83 bp of the radiation-induced THE1B chimeric exon (chr2:113,052,987-113,054,183 -). "
        "Unstranded STAR coverage TPM in baseline un-irradiated GTEx/TCGA cohorts (does not capture radiation-induced GBM signal)."
    )
    profs["THE1B_chr2_113M"] = {
        "gtex": build_gtex_vec(tissues, the1b_v),
        "gtex_src": "GTEx v8 (recount3 coverage TPM, unstranded via THE1B 2q14.1)",
        "gtex_note": the1b_note,
        "tcga": build_tcga_dict(cohorts, groups_n, the1b_v),
        "tcga_src": "TCGA Pan-Cancer (33 cohorts · recount3 coverage TPM, unstranded via THE1B 2q14.1)",
        "tcga_note": the1b_note,
    }

    # ERVK-6 / ERVK-7 / ERVK-18: preserve Burn et al. 2022 Telescope GTEx, add TCGA from stitched HERVK-int
    hml2_tcga_cfg = {
        "ERVK-6": (
            "HERVK-int__7p22.1__chr7_4582426_4591897_m",
            "TCGA Pan-Cancer (33 cohorts · recount3 coverage TPM, unstranded via HERVK-int 7p22.1a)",
            "Unstranded STAR coverage TPM over stitched HERVK-int 7p22.1a (K108a; chr7:4,582,426-4,591,897 -, "
            "9,383 bp; overlaps sense-strand lncRNA ENSG00000293573.1 9,294/9,383 bp, 0 bp antisense exonic overlap). "
            "Not repeat-aware EM reassignment; adjacent tandem copy 7p22.1b (chr7:4,591,987-4,600,400) is lower "
            "(35.3% TGCT, 28.8% UVM, 16.1% SKCM). GTEx retains Burn et al. 2022 locus-specific Telescope TPM.",
        ),
        "ERVK-7": (
            "HERVK-int__1q22__chr1_155626666_155635845_m",
            "TCGA Pan-Cancer (33 cohorts · recount3 coverage TPM, unstranded via HERVK-int 1q22)",
            "Unstranded STAR coverage TPM over stitched HERVK-int 1q22 (K102; chr1:155,626,666-155,635,845 -, "
            "9,083 bp; not Telescope EM). Overlaps sense-strand GENCODE v50 ENSG00000287839.3 "
            "(GON4L pseudogene/ERVK-7 locus, 8,003/9,083 bp); unstranded coverage includes overlapping locus signal. "
            "Note LAML shows elevated non-exonic retroelement-to-gene coverage (2.83x; no matched bone-marrow normal). "
            "GTEx retains Burn et al. 2022 locus-specific Telescope TPM.",
        ),
        "ERVK-18": (
            "HERVK-int__1q23.3__chr1_160690785_160700016_p",
            "TCGA Pan-Cancer (33 cohorts · recount3 coverage TPM, unstranded via HERVK-int 1q23.3)",
            "Unstranded STAR coverage TPM over stitched HERVK-int 1q23.3 (K18; chr1:160,690,785-160,700,016 +, "
            "9,144 bp; not Telescope EM). Embedded antisense inside CD48 intron 1 (0 bp CD48 exonic overlap; "
            "intronic pre-mRNA from CD48 in unstranded libraries can contribute) and overlaps sense-strand lncRNA "
            "ENSG00000228863.9 (1,265/9,144 bp). GTEx retains Burn et al. 2022 locus-specific Telescope TPM.",
        ),
    }
    for sym, (lid, tsrc, tnote) in hml2_tcga_cfg.items():
        p = profs[sym]
        assert p.get("gtex"), f"Expected existing Burn 2022 GTEx for {sym}"
        p["tcga"] = build_tcga_dict(cohorts, groups_n, vals_map[lid])
        p["tcga_src"] = tsrc
        p["tcga_note"] = tnote

    expr_bytes = json.dumps(expr, separators=(",", ":"), ensure_ascii=True).encode("utf-8")
    with open(expr_path, "wb") as raw_fh:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw_fh, compresslevel=9, mtime=0) as gz:
            gz.write(expr_bytes)

    # 3. Update epitopes.json
    ep_path = os.path.join(DATA, "epitopes.json")
    with open(ep_path, "r", encoding="utf-8") as f:
        eps = json.load(f)

    for e in eps:
        rid = e.get("id")
        gene = e.get("gene")

        if rid == "SPPPSPSGL__AC005256.1":
            e.setdefault("orf_legacy", e.get("orf"))
            e.setdefault("hprc_pct_legacy", e.get("hprc_pct"))
            e.setdefault("hprc_anc_legacy", e.get("hprc_anc"))
            e.setdefault("evidence_legacy_pass2", e.get("evidence"))
            e["orf"] = "91 aa Aim (a1) non-ref ORF"
            e["source_orf_id"] = "AC005256.1__ENST00000844822__91_aa_Aim_a1_non_ref_ORF"
            e["aliases"] = ["Aim (a1) non-ref 91 aa ATG (1747027:G>A)"]
            e["hprc_pct"] = 22.94
            e["hprc_anc"] = dict(a1_anc)
            e["pop_note"] = "22.9% overall (AMR 38.6%, AFR 12.1%)"
            e["evidence"] = "RNA detected"
            e["ev_orf"] = (
                "No translation confirmed on Aim (a1) 91 aa ATG: direct 139.2M-read HCT116_CHX+ Ribo-seq "
                "showed 0 sense RPFs on Exon 1 Aim (a1) ATG (the 25 sense RPFs map to overlapping Exon 3 "
                "TTG_117aa, which does not encode SPPPSPSGL)."
            )
            note = (
                "Reassigned from Exon 3 TTG_117aa (lacks SPPPSPSGL) to Aim (a1) non-ref 91 aa ATG ORF "
                "(chr19:1747027 G>A; 106/462 = 22.94% HPRC v2.0 haplotypes). Direct HCT116_CHX+ Ribo-seq "
                "showed 0 RPFs on Exon 1 Aim (a1) ATG; confirm translation before targeting."
            )
            e["orf_safety_note"] = note
            e["safety_note"] = note

        elif rid in ("FLLPIKPVL__LINC00520", "LSRLPSIAF__LINC00520"):
            e.setdefault("orf_legacy", e.get("orf"))
            e["orf"] = "85 aa GENCODE Ribo-seq (c14norep56)"
            e["source_orf_id"] = "LINC00520__ENST00000649691__85_aa_GENCODE_Ribo-seq_c14norep56"

        if gene == "ERVS71-1":
            e["expr_status"] = "both"
            e["evidence"] = "RNA detected"
            e["ev_rna"] = "GTEx normal and TCGA tumor TPM profiles attached (see expression charts)."
            e["safety"] = "Caution"
            e["orf_safety"] = "Caution"
            sn = (
                "Parent ERVS71-1 (ENSG00000293570.1, HERV-T envT; 0 bp GENCODE v50 exonic overlap) is highly "
                "expressed in normal GTEx v8 Thyroid (104.78 TPM median; 3.10 TPM Prostate) and TCGA THCA "
                "(97.7%), PRAD (90.9%), and UCEC (62.6%) in unstranded recount3 coverage TPM (concordant with "
                "stitched HERVS71-int: 28.28 TPM Thyroid, 88.9% THCA). Verify normal thyroid and prostate protein ceiling."
            )
            e["orf_safety_note"] = sn
            e["safety_note"] = sn

        elif gene == "ERVPABLB-1":
            e["expr_status"] = "both"
            e["evidence"] = "RNA detected"
            e["ev_rna"] = "GTEx normal and TCGA tumor TPM profiles attached (see expression charts)."
            if e.get("d_il", 0) >= 2 and e.get("peptide_safety") == "Safe":
                e["safety"] = "Safe"
                e["orf_safety"] = "Safe"
            sn = (
                "Low baseline RNA in unstranded recount3 GTEx v8 over stitched PABL_B-int "
                "(chr3:16,764,697-16,771,916; max somatic 0.077 TPM Brain - Amygdala, 0.185 TPM Testis; "
                "<= 0.25 TPM screen; overlaps sense PLCL2UT 409/6,924 bp). Confirm translation before targeting."
            )
            e["orf_safety_note"] = sn
            e["safety_note"] = sn

        elif gene == "THE1B_chr2_113M":
            e["expr_status"] = "both"
            e["evidence"] = "RNA detected"
            e["ev_rna"] = "GTEx normal and TCGA tumor TPM profiles attached (see expression charts)."
            if e.get("d_il", 0) >= 2 and e.get("peptide_safety") == "Safe":
                e["safety"] = "Safe"
                e["orf_safety"] = "Safe"
            sn = (
                "0.000 TPM median across adult somatic tissues in unstranded recount3 GTEx v8 (0.057 TPM Testis) "
                "over THE1B locus chr2:113,054,101-113,056,020 (0 bp GENCODE v50 exonic overlap; overlaps 5' 83 bp "
                "of the radiation-induced chimeric exon). Confirm post-RT translation by targeted PRM-MS."
            )
            e["orf_safety_note"] = sn
            e["safety_note"] = sn

        elif gene in ("ERVK-6", "ERVK-7", "ERVK-18"):
            e["expr_status"] = "both"
            e["ev_rna"] = (
                "GTEx normal (Burn et al. 2022 Telescope) and TCGA tumor "
                "(recount3 coverage TPM, unstranded) profiles attached (see expression charts)."
            )

    with open(ep_path, "w", encoding="utf-8") as f:
        json.dump(eps, f, separators=(",", ":"), ensure_ascii=True)

    # 4. Refresh manifest.json expression metadata & source_and_release note
    mf_path = os.path.join(DATA, "manifest.json")
    with open(mf_path, "r", encoding="utf-8") as f:
        mf = json.load(f)
    mf["files"]["expr_profiles.json.gz"]["source_and_release"] = (
        "GTEx v8 + TCGA 33-cohort recount3 GENCODE v50 & stitched RepeatMasker coverage TPM (unstranded) "
        "+ Burn et al. 2022 Telescope GTEx (ERVK-6/7/18/19) + GENCODE v26/v39 fallback (PCAT7, LINC00707, LINC02119)"
    )
    mf["v50_expression_audit_2026_12_18"]["herv_recount3_attached_pass3"] = [
        "ERVS71-1 (GTEx+TCGA via ENSG00000293570.1; 0 bp exonic overlap; 104.78 TPM Thyroid, 97.7% THCA)",
        "ERVPABLB-1 (GTEx+TCGA via stitched PABL_B-int; overlaps sense PLCL2UT 409/6,924 bp; 0.077 TPM Amygdala, 1.3% LGG)",
        "THE1B_chr2_113M (GTEx+TCGA via THE1B 2q14.1; 0 bp exonic overlap; 0.000 TPM somatic, 1.6% ESCA)",
        "ERVK-6 (TCGA via HERVK-int 7p22.1a; Burn 2022 GTEx kept; 62.8% TGCT, 35.0% UVM, 22.0% SKCM)",
        "ERVK-7 (TCGA via HERVK-int 1q22; Burn 2022 GTEx kept; overlaps sense ENSG00000287839.3; 82.0% LAML, 74.1% ESCA, 70.6% CESC)",
        "ERVK-18 (TCGA via HERVK-int 1q23.3; Burn 2022 GTEx kept; intronic to antisense CD48, sense ENSG00000228863.9; 52.5% THYM, 44.9% TGCT, 27.0% LAML)",
    ]
    with open(mf_path, "w", encoding="utf-8") as f:
        json.dump(mf, f, indent=2, ensure_ascii=False)
        f.write("\n")

    print("apply_pass3_20261218.py complete. Next: run python3 scripts/fix_audit_20261218.py")


if __name__ == "__main__":
    main()
