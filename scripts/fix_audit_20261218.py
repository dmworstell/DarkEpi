#!/usr/bin/env python3
"""
Apply DarkEpi independent-audit fixes (2026-12-18):
1. Reconcile GTEx screen threshold with DarkEpi's own displayed criterion
   (adult somatic median <= 0.25 TPM, excluding Testis, Ovary, Cells - EBV,
   and Cells - Cultured fibroblasts, matching the GTEx chart in app.js).
   - Elevate the 46 Safe rows with 0.25 < max_som <= 1.0 TPM to Caution
     (tissue_or_mimicry_check), distinguishing locus-level RNA coverage from
     translation/protein and preserving all Avoid rows.
   - Move the 24 Safe rows lacking any GTEx profile (HERV-K113, ERVPABLB-1,
     LINE-1 (L1HS), THE1B_chr2_113M) to a dedicated `Unmeasured` status
     ("GTEx unmeasured (d_IL >= 2)") instead of lumping them into
     "No screen flags (GTEx <= 0.25)".
   - Tag every record with `gtex_screen_status` (pass_le_0.25,
     flag_gt_0.25_to_1.0, flag_gt_1.0, unmeasured_no_gtex) and
     `gtex_max_somatic_tpm` / `gtex_max_somatic_tissue` for exact filtering and
     exports.
2. Synchronize `cancer_summary` (table, sort, filter, detail KV, export) with
   the exact live `expr_profiles.json.gz` TCGA percentages (`% > 1.0 TPM`,
   gene/locus-level, NOT ORF-specific), preserving the prior curated string in
   `cancer_summary_legacy` and adding explicit `cancer_summary_estimand` and
   `cancer_summary_src`.
3. Replace stale `quiet`/`silent` prose in `trigger_detail` (and `summary`)
   wherever live somatic GTEx peak >= 1.0 TPM, and replace embedded historical
   percentages in `trigger_detail` when synced to `cancer_summary`.
4. Replace the generic `462-754 depending on panel` string on all 42 affected
   `pop_denominator` rows deterministically using the primary HPRC v2.0 count
   lookup (`scripts/primary_hprc_v2_counts_20261218.json`, extracted directly
   from `final_verified_aim_a1_hprc_orfs.tsv`, `verified_pancancer_nuorfdb_hprc_v2.tsv`,
   and `all_7264_gencode_riboseq_hprc_v2.tsv`; never back-calculated from
   rounded percentages). Also fix the 7 stale `hprc_anc` vectors where the
   legacy row disagreed with the verified primary superpopulation counts
   (`RP4-718J7.4` 4 rows, `RP4-566L20.1` 2 rows, `SAQRIKSRY__AC005256.1` 1 row),
   preserving prior values in `hprc_anc_legacy`.
5. Classify `pandark_link_kind` on every record by checking actual GRCh38
   interval overlap against PanDarkDB `ncorfs.json.gz`, `lncrna_te_exons.json.gz`,
   `pseudogenes_te.json.gz`, `noncoding_1992.json.gz`, `hml2_322.json`, and
   `te_loci.json.gz` (`exact_overlap` vs `related_parent_transcript_or_orf` vs
   `candidate_ambiguous` / `multi_locus_family` / `none`).
6. Rebuild manifest.json counts, SHA-256 checksums, and deterministic
   release_id.
"""
import gzip
import hashlib
import json
import os
import re
from collections import Counter

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DOCS = os.path.join(ROOT, "docs")
DATA = os.path.join(DOCS, "data")
PANDARK_DATA = os.path.abspath(os.path.join(ROOT, "..", "PanDarkDB", "docs", "data"))
PANDARK_NCORFS = os.path.join(PANDARK_DATA, "ncorfs.json.gz")
BUILD_DATE = "2026-12-18"

# Exact 42 record IDs that carried the generic "462-754 depending on panel" string in commit 554f880
GENERIC_462_754_IDS = frozenset({
    "AETSPADSL__LINC02099", "EATGSGLEW__RP4-718J7.4", "FIKKKSVLL__LINC00973",
    "FLEEEVWVM__LINC00973", "FLLPIKPVL__LINC00520", "FLSSSLMSL__RP4-718J7.4",
    "FSFHRVVRK__LINC01531", "GLFTLTRVK__RP11-297P16.4", "HLFSLQHSI__XXbac-BPG254F23.7",
    "HPLRLPLLL__RP4-566L20.1", "HPTQPSQAL__RP4-566L20.1", "HTKPLITRY__RP11-59E19.4",
    "HYYYFFFFF__RP11-571O6.2", "ILHGQSFRK__RP1-155D22.2", "IYIYIYIYI__CTC-546K23.2",
    "IYIYMYAKI__CTC-546K23.2", "KAKRHITHL__RP11-354G16.1", "KLDWAQEYV__LINC00520",
    "KPDTAQKTY__RP4-718J7.4", "KYCNVYQLL__AC011525.2", "LEQGPAHGL__RP11-59E19.4",
    "LGDQSPVLL__RP11-297P16.4", "LLPERGKSL__RP11-472G21.2", "LPSWAQLRL__LINC00588",
    "LSRLPSIAF__LINC00520", "MLYLKRHVL__RP11-863P13.1", "NSGDWPGSY__LINC00588",
    "RRTPLSVTF__RP4-566L20.1", "RVHRGRETK__RP11-67L14.1", "SAQRIKSRY__AC005256.1",
    "SFYEIVQPF__LINC01077", "SLFAGLFTL__RP11-297P16.4", "SLMSELCHV__RP11-67L14.1",
    "SLPFRLLSL__RP4-718J7.4", "SPPPSPSGL__AC005256.1", "SPRLEYSGM__RP11-571O6.2",
    "SPSLSGGPL__AC074389.5", "SRDTHVQEW__RP4-718J7.4", "SWADNRHLW__RP11-309M7.1",
    "TAFSFHRVV__LINC01531", "VFLKFSRRF__LINC00520", "VWVMKPQRF__LINC00973",
})

# Exact somatic exclusion regex matching DarkEpi/docs/js/app.js GTEx chart (line 2141)
SOM_EXCL_RE = re.compile(r"Testis|Ovary|Cells - EBV|Cells - Cultured", re.I)

TCGA_TO_LABEL = {
    "ACC": "Adrenocortical",
    "BLCA": "Bladder",
    "BRCA": "Breast",
    "CESC": "Cervical",
    "CHOL": "Bile duct",
    "COAD": "Colon",
    "DLBC": "Lymphoma",
    "ESCA": "Esophageal",
    "GBM": "Glioblastoma",
    "HNSC": "Head & Neck",
    "KICH": "Kidney (chromophobe)",
    "KIRC": "Kidney (clear cell)",
    "KIRP": "Kidney (papillary)",
    "LAML": "AML",
    "LGG": "Glioma",
    "LIHC": "Liver",
    "LUAD": "Lung (adeno)",
    "LUSC": "Lung (squamous)",
    "MESO": "Mesothelioma",
    "OV": "Ovarian",
    "PAAD": "Pancreatic",
    "PCPG": "Pheochromocytoma",
    "PRAD": "Prostate",
    "READ": "Rectal",
    "SARC": "Sarcoma",
    "SKCM": "Melanoma",
    "STAD": "Stomach",
    "TGCT": "Testicular",
    "THCA": "Thyroid",
    "THYM": "Thymoma",
    "UCEC": "Endometrial",
    "UCS": "Uterine",
    "UVM": "Uveal Melanoma",
}

QUIET_RE = re.compile(r"quiet in healthy|silent in|silent across|quiet in adult|quiet across|quiet in normal", re.I)

SUPERPOPS = ("AFR", "AMR", "EAS", "EUR", "SAS")


def dedup_ncorfs(raw_ncorfs):
    """Deduplicate PanDarkDB ncorfs by stable id, merging sorted track names."""
    by_id = {}
    for x in raw_ncorfs:
        nid = x.get("id")
        if not nid:
            continue
        cur = by_id.get(nid)
        if cur is None:
            rec = dict(x)
            rec["_tracks"] = {x["track"]} if x.get("track") else set()
            by_id[nid] = rec
        else:
            if x.get("track"):
                cur["_tracks"].add(x["track"])
    out = []
    for nid in sorted(by_id):
        rec = by_id[nid]
        rec["_tracks_sorted"] = sorted(rec.pop("_tracks"))
        out.append(rec)
    return out


def resolve_pop_denominator_42(e, uniq_ncorfs):
    """Deterministic, order-independent source matching without inferred counts."""
    if e.get("hprc_pct") is None:
        return (
            e.get("pop_denominator") or "Not estimated (source panel unverified; numeric frequency withheld)",
            e.get("pop_source_match_status") or "unresolved_withheld",
            list(e.get("pop_source_candidate_ids") or []),
        )
    pct = float(e["hprc_pct"])
    pep = e.get("pep") or ""
    ea = e.get("hprc_anc") or {}
    tx_base = (e.get("tx") or "").split(".")[0]
    m_aa = re.search(r"(\d+)\s*aa", e.get("orf") or "", re.I)
    aa_len = int(m_aa.group(1)) if m_aa else None

    cands = [
        x for x in uniq_ncorfs
        if x.get("sym") == e.get("gene")
        and x.get("intact") is not None
        and abs(float(x["intact"]) - pct) < 0.05
    ]

    def anc_eq(x):
        if not ea:
            return False
        for p in SUPERPOPS:
            if p not in ea or ea[p] is None:
                continue
            xv = x.get(p.lower())
            if xv is None or abs(float(xv) - float(ea[p])) >= 0.05:
                return False
        return True

    def anc_diff_str(x):
        diffs = []
        for p in SUPERPOPS:
            if p in ea and ea[p] is not None and x.get(p.lower()) is not None:
                ev, xv = float(ea[p]), float(x[p.lower()])
                if abs(ev - xv) >= 0.05:
                    diffs.append(f"{p} {ev:.1f}% vs {xv:.1f}%")
        return ", ".join(diffs)

    def nc_tx_base(x):
        t = (x.get("tx") or "").split(".")[0]
        if t:
            return t
        if (x.get("id") or "").startswith("ENST"):
            return x["id"].split(".")[0]
        return ""

    exact = [
        x for x in cands
        if anc_eq(x)
        and (not pep or pep in (x.get("seq") or ""))
        and (aa_len is None or x.get("aa") == aa_len)
    ]
    if len(exact) == 1:
        x = exact[0]
        tracks = " / ".join(x["_tracks_sorted"]) or "PanDarkDB ncORF track"
        nctx = nc_tx_base(x)
        if tx_base and nctx and tx_base != nctx:
            return (
                f"HPRC v2.0 ncORF panel (percentages only; integer numerator/denominator not stored in source table; "
                f"matched {tracks} {x['id']}; note transcript isoform {nctx} differs from curated {tx_base})",
                "unique_exact_isoform_diff",
                [x["id"]],
            )
        return (
            f"HPRC v2.0 ncORF panel (percentages only; integer numerator/denominator not stored in source table; "
            f"matched {tracks} {x['id']})",
            "unique_exact",
            [x["id"]],
        )
    if len(exact) > 1:
        ids = [x["id"] for x in exact]
        return (
            f"HPRC v2.0 ncORF panel (percentages only; integer numerator/denominator not stored in source table; "
            f"{len(ids)} PanDarkDB ncORF IDs share peptide, length, and ancestry percentages; exact source ID unresolved)",
            "ambiguous_multi",
            ids,
        )

    seq_aa = [
        x for x in cands
        if (not pep or pep in (x.get("seq") or ""))
        and (aa_len is None or x.get("aa") == aa_len)
    ]
    if len(seq_aa) == 1:
        x = seq_aa[0]
        ds = anc_diff_str(x)
        return (
            f"Source panel unverified (percentages only; integer numerator/denominator not stored; "
            f"PanDarkDB {x['id']} matches peptide, length, and global % but differs in ancestry: {ds}; review required)",
            "ancestry_mismatch",
            [x["id"]],
        )

    aa_only = [x for x in cands if aa_len is None or x.get("aa") == aa_len]
    if len(aa_only) == 1:
        x = aa_only[0]
        ds = anc_diff_str(x)
        pep_note = "; peptide absent from candidate sequence" if (pep and pep not in (x.get("seq") or "")) else ""
        return (
            f"Source panel unverified (percentages only; integer numerator/denominator not stored; "
            f"closest PanDarkDB {x['id']} differs in ancestry: {ds}{pep_note}; review required)",
            "ancestry_or_seq_mismatch",
            [x["id"]],
        )

    cand_ids = [x["id"] for x in cands]
    if cand_ids:
        aa_note = f"no {aa_len} aa candidate matches" if aa_len is not None else "no unique candidate matches"
        return (
            f"Source panel unverified (percentages only; integer numerator/denominator not stored; "
            f"{len(cand_ids)} PanDarkDB ncORF IDs share gene and global %, but {aa_note}; exact source ID unresolved)",
            "unmatched_length_or_seq",
            cand_ids,
        )
    return (
        "Source panel unverified (percentages only; integer numerator/denominator not stored; "
        "no matching PanDarkDB ncORF entry found)",
        "unmatched",
        [],
    )


def load_pandark_spans(uniq_ncorfs):
    """Map PanDarkDB uid -> (chrom, start, end) for GRCh38 interval-overlap checks."""
    spans = {}
    for x in uniq_ncorfs:
        c, s, en = x.get("c"), x.get("s"), x.get("e")
        if c and s is not None and en is not None:
            spans[f"orf:{x['id']}"] = (str(c), int(s), int(en))
    for fn, pfx in (
        ("lncrna_te_exons.json.gz", "lnc"),
        ("pseudogenes_te.json.gz", "pg"),
        ("noncoding_1992.json.gz", "ncg"),
    ):
        fp = os.path.join(PANDARK_DATA, fn)
        if os.path.isfile(fp):
            for x in json.load(gzip.open(fp, "rt", encoding="utf-8")):
                eid = x.get("ensg") or x.get("id")
                c, s, en = x.get("c"), x.get("s"), x.get("e")
                if eid and c and s is not None and en is not None:
                    base = str(eid).split(".")[0]
                    spans[f"{pfx}:{base}"] = (str(c), int(s), int(en))
    hml_path = os.path.join(PANDARK_DATA, "hml2_322.json")
    hml_ids = set()
    if os.path.isfile(hml_path):
        for x in json.load(open(hml_path, "r", encoding="utf-8")):
            if x.get("id"):
                hml_ids.add(x["id"])
            c, s, en = x.get("c"), x.get("s"), x.get("e")
            if x.get("id") and c and s is not None and en is not None:
                spans[f"hml2:{x['id']}"] = (str(c), int(s), int(en))
    loci_path = os.path.join(PANDARK_DATA, "te_loci.json.gz")
    if os.path.isfile(loci_path):
        for x in json.load(gzip.open(loci_path, "rt", encoding="utf-8")):
            c, s, en = x.get("c"), x.get("s"), x.get("e")
            if x.get("id") and x["id"] not in hml_ids and c and s is not None and en is not None:
                spans[f"loc:{x['id']}"] = (str(c), int(s), int(en))
    return spans


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def compute_somatic_peak(tissues, gtex_vec):
    if not gtex_vec:
        return None, None
    vals = [(float(v), t) for t, v in zip(tissues, gtex_vec) if v is not None and not SOM_EXCL_RE.search(t)]
    if not vals:
        return None, None
    peak_v, peak_t = max(vals, key=lambda x: x[0])
    return peak_v, peak_t


def build_tcga_summary(tcga_dict):
    items = [(float(row[0]), c) for c, row in tcga_dict.items() if row and len(row) >= 1]
    items.sort(key=lambda x: (-x[0], x[1]))
    ge5 = [x for x in items if x[0] >= 5.0]
    if ge5:
        pick = ge5[:3]
    else:
        ge1 = [x for x in items if x[0] >= 1.0]
        pick = ge1[:3]
    if not pick:
        return "No TCGA cohort >=1% (>1.0 TPM)", []
    text = ", ".join(f"{TCGA_TO_LABEL.get(c, c)} ({pct:.1f}%)" for pct, c in pick)
    labels = [TCGA_TO_LABEL.get(c, c) for _, c in pick]
    return text, labels


PRIMARY_COUNTS_PATH = os.path.join(os.path.dirname(__file__), "primary_hprc_v2_counts_20261218.json")


def fmt_pop_note_from_anc(pct, anc):
    if pct is None:
        return "Not estimated"
    vals = [anc[p] for p in SUPERPOPS if p in anc and anc[p] is not None]
    if vals and all(abs(v - 100.0) < 0.05 for v in vals) and abs(pct - 100.0) < 0.05:
        return "All ancestries (100%)"
    if vals:
        lo_p = min(SUPERPOPS, key=lambda p: anc[p])
        hi_p = max(SUPERPOPS, key=lambda p: anc[p])
        if anc[hi_p] - anc[lo_p] < 1.0:
            return f"All ancestries ({pct:.1f}%; min {lo_p} {anc[lo_p]:.1f}%)"
        return f"{pct:.1f}% overall ({hi_p} {anc[hi_p]:.1f}%, {lo_p} {anc[lo_p]:.1f}%)"
    return f"{pct:.1f}% overall"


def resolve_pop_from_primary(e, primary_map, uniq_ncorfs):
    """Return (pop_denominator, status, candidate_ids, updated_anc_or_None)."""
    rec = primary_map.get(e.get("id"))
    if not rec:
        pd_txt, st, cands = resolve_pop_denominator_42(e, uniq_ncorfs)
        return pd_txt, st, cands, None
    st = rec["match_status"]
    if st in ("verified_primary_a1", "verified_primary_gc", "verified_primary_nuorfdb", "verified_primary_nuorfdb_with_gc_alias"):
        n, d = rec["n_intact"], rec["denom"]
        sid = rec["source_id"]
        src_fn = rec["source_file"]
        track = rec["track"]
        tx_note = ""
        if rec.get("curated_tx") and rec.get("source_tx") and rec["curated_tx"] != rec["source_tx"]:
            tx_note = f"; isoform {rec['source_tx']} vs curated {rec['curated_tx']}"
        alias_note = ""
        if rec.get("identical_gencode_orf_ids"):
            alias_note = f"; identical 77 aa sequence to GENCODE Ribo-seq {', '.join(rec['identical_gencode_orf_ids'])}"
        cnt_str = f"{n}/{d}" if n is not None else f"n={d}; percentage only"
        cands = [sid] + list(rec.get("identical_gencode_orf_ids") or [])
        return (
            f"HPRC v2.0 phased haplotypes ({cnt_str} intact; 231 diploid assemblies; "
            f"{track} {sid}{alias_note}{tx_note}; source {src_fn})",
            st,
            sorted(set(cands)),
            rec.get("anc"),
        )
    if st == "verified_primary_gc_label_length_diff":
        n, d = rec["n_intact"], rec["denom"]
        sid = rec["source_id"]
        return (
            f"HPRC v2.0 phased haplotypes ({n}/{d} intact; 231 diploid assemblies; "
            f"exact peptide match to GENCODE Ribo-seq {sid} ({rec['source_aa']} aa); "
            f"note curated label '{rec['curated_orf']}' is shorter than source_aa_pos; review; source {rec['source_file']})",
            st,
            [sid],
            rec.get("anc"),
        )
    if st == "orf_assignment_conflict_review":
        return (
            f"Source panel review required (percentages only for displayed 98.7%; {rec['note']})",
            st,
            [rec["candidate_a1_id"]],
            None,
        )
    return (
        f"Source panel unverified (percentages only; {rec.get('note', 'exact panel unresolved')})",
        st,
        [],
        None,
    )


def main():
    ep_path = os.path.join(DATA, "epitopes.json")
    eps = json.load(open(ep_path, "r", encoding="utf-8"))
    expr = json.load(gzip.open(os.path.join(DATA, "expr_profiles.json.gz"), "rt", encoding="utf-8"))
    tissues = expr["gtex_tissues"]
    profs = expr["profiles"]

    ncorfs = json.load(gzip.open(PANDARK_NCORFS, "rt", encoding="utf-8")) if os.path.isfile(PANDARK_NCORFS) else []
    uniq_ncorfs = dedup_ncorfs(ncorfs)
    pandark_spans = load_pandark_spans(uniq_ncorfs)
    primary_map = json.load(open(PRIMARY_COUNTS_PATH, "r", encoding="utf-8")) if os.path.isfile(PRIMARY_COUNTS_PATH) else {}

    n_elev_025 = 0
    n_orf_elev_025 = 0
    n_unmeas = 0
    n_orf_unmeas = 0
    n_cs_synced = 0
    n_quiet_fixed = 0
    n_denom_fixed = 0
    n_anc_fixed = 0
    n_unver_withheld = 0
    denom_status_counts = Counter()
    link_kind_counts = Counter()

    def short_gtex_src(src_str):
        if "GENCODE v26" in src_str:
            return "GENCODE v26 GTEx v8"
        if "GENCODE v39" in src_str:
            return "GENCODE v39 GTEx"
        if "Burn et al. 2022" in src_str:
            return "Burn et al. 2022 GTEx v8"
        return "unstranded GENCODE v50 recount3 GTEx v8"

    for e in eps:
        ek = e.get("expr_key") or ""
        prof = profs.get(ek) or {}
        gtex_src = prof.get("gtex_src") or ""
        src_short = short_gtex_src(gtex_src)
        peak_v, peak_t = compute_somatic_peak(tissues, prof.get("gtex"))

        # 1. Exact GTEx screen status (<= 0.25 TPM criterion matching chart);
        #    score parent `orf_safety` independently of combined `safety`.
        if peak_v is None:
            e["gtex_screen_status"] = "unmeasured_no_gtex"
            e["gtex_max_somatic_tpm"] = None
            e["gtex_max_somatic_tissue"] = None
            if e.get("safety") == "Safe":
                e["safety"] = "Unmeasured"
                n_unmeas += 1
            if e.get("orf_safety") == "Safe":
                e["orf_safety"] = "Unmeasured"
                n_orf_unmeas += 1
                osn = (e.get("orf_safety_note") or "").strip()
                tag = "No GTEx expression profile attached (parent GTEx screen: Unmeasured)."
                if tag not in osn:
                    e["orf_safety_note"] = f"{osn} {tag}".strip()
                sn = e.get("safety_note") or ""
                if "Parent locus:" in sn and tag not in sn:
                    prefix = sn.split("Parent locus:", 1)[0]
                    e["safety_note"] = f"{prefix}Parent locus: {e['orf_safety_note']}"
        else:
            e["gtex_max_somatic_tpm"] = round(peak_v, 4)
            e["gtex_max_somatic_tissue"] = peak_t
            if peak_v <= 0.25:
                e["gtex_screen_status"] = "pass_le_0.25"
            elif peak_v < 1.0:
                e["gtex_screen_status"] = "flag_gt_0.25_to_1.0"
                is_ov = bool(prof.get("gtex_note") and "overlap" in prof["gtex_note"].lower())
                ov_tail = " (overlaps another GENCODE v50 gene; unstranded coverage includes neighbor signal)" if is_ov else ""
                new_note = (
                    f"Exceeds displayed 0.25 TPM somatic RNA screen: peak {peak_v:.3f} TPM in {peak_t} "
                    f"({src_short}; locus-level RNA coverage, not ORF-specific translation){ov_tail}."
                )
                if e.get("gene") == "ERVV-2":
                    new_note += " Verify zero protein in renal medulla and test DNMTi/HDACi normal-cell safety."
                elif e.get("gene") == "ERVMER61-1":
                    new_note += " Shared host-gene identifier ENSG00000230426 (~160 kb from LINC01036)."
                if e.get("safety") == "Safe":
                    e["safety"] = "Caution"
                    if e.get("orf_safety") == "Safe":
                        e["orf_safety"] = "Caution"
                    n_elev_025 += 1
                    e["orf_safety_note"] = new_note
                    e["safety_note"] = new_note
                elif e.get("orf_safety") == "Safe":
                    # Overall safety is already Caution/Avoid (e.g. peptide mimicry); update parent orf_safety independently
                    e["orf_safety"] = "Caution"
                    n_orf_elev_025 += 1
                    prev_osn = e.get("orf_safety_note") or ""
                    keep_tail = ""
                    for phrase in ("Requires donor carrier genotyping.", "Confirm translation before TCR/vaccine development."):
                        if phrase in prev_osn and phrase not in new_note:
                            keep_tail += " " + phrase
                    e["orf_safety_note"] = new_note + keep_tail
                    sn = e.get("safety_note") or ""
                    if "Parent locus:" in sn:
                        prefix = sn.split("Parent locus:", 1)[0]
                        e["safety_note"] = f"{prefix}Parent locus: {e['orf_safety_note']}"
                    elif "Peptide self-mimicry:" not in sn:
                        e["safety_note"] = e["orf_safety_note"]
            else:
                e["gtex_screen_status"] = "flag_gt_1.0"
                if e.get("orf_safety") == "Safe":
                    e["orf_safety"] = "Caution"

        # 2. Sync cancer_summary with exact live TCGA chart
        tcga = prof.get("tcga")
        if tcga:
            if "cancer_summary_legacy" not in e:
                e["cancer_summary_legacy"] = e.get("cancer_summary") or ""
            new_cs, new_lbls = build_tcga_summary(tcga)
            if e.get("cancer_summary") != new_cs:
                n_cs_synced += 1
            e["cancer_summary"] = new_cs
            e["cancer_summary_estimand"] = "Gene/locus-level % of profiled TCGA tumors >1.0 TPM (not ORF-specific)"
            e["cancer_summary_src"] = prof.get("tcga_src") or ""
            # Keep tissues filter aligned with top live cohorts (preserve curated GBM label for RT-induced GBM models)
            cur_t = [t for t in (e.get("tissues") or []) if t != "Unassigned (quiet in normal organs)"]
            if new_lbls:
                merged = list(new_lbls)
                if e.get("trigger") == "Radiation-induced" and "Glioblastoma" in cur_t and "Glioblastoma" not in merged:
                    merged.append("Glioblastoma")
                e["tissues"] = merged
            elif not cur_t:
                e["tissues"] = ["Low TCGA (<1% at >1.0 TPM)"]
            else:
                e["tissues"] = cur_t
        else:
            e.setdefault("cancer_summary_estimand", "Curated context (no independent TCGA gene-table profile attached)")
            e.setdefault("cancer_summary_src", "Curated literature / catalog metadata")

        # 3. Remove stale quiet/silent prose in trigger_detail & summary when somatic peak >= 1.0 TPM
        if peak_v is not None and peak_v >= 1.0:
            td = e.get("trigger_detail") or ""
            if QUIET_RE.search(td):
                n_quiet_fixed += 1
                gene = e.get("gene") or ""
                if gene in ("THE1A->ALDH1A2", "THE1B->ENSG00000258077"):
                    e["trigger_detail"] = (
                        f"Fractionated RT in GBM models (chimeric TE isoform); host-gene-level GTEx RNA "
                        f"reaches {peak_v:.2f} TPM in {peak_t} (unstranded v50 recount3; isoform-specific translation unverified)."
                    )
                elif gene in ("ENSG00000286230", "HERV9NC->ENSG00000298500", "MIR4280HG"):
                    e["trigger_detail"] = (
                        f"Fractionated RT in GBM models; locus-level unstranded v50 recount3 GTEx RNA "
                        f"reaches {peak_v:.2f} TPM in {peak_t} (normal-tissue protein/translation unverified)."
                    )
                elif gene == "PCAT7":
                    e["trigger_detail"] = (
                        f"Constitutive tumor-expressed transcript; baseline GTEx v10 RNA reaches "
                        f"{peak_v:.2f} TPM in {peak_t} (unstranded v50 withheld due to antisense FBP1/FBP2 overlap)."
                    )
                elif gene == "ERVFRD-1":
                    e["trigger_detail"] = (
                        f"Placental envelope (Syncytin-2) reactivated by hypomethylation / tumors; "
                        f"locus-level unstranded v50 recount3 GTEx RNA reaches {peak_v:.2f} TPM in {peak_t} (adult somatic protein check required)."
                    )
                elif gene == "ERVH48-1":
                    e["trigger_detail"] = (
                        f"Truncated HERV-Fb1 envelope (Suppressyn); locus-level unstranded v50 recount3 GTEx RNA "
                        f"reaches {peak_v:.2f} TPM in {peak_t} (adult somatic protein check required)."
                    )
                else:
                    cs_ref = e.get("cancer_summary") or "TCGA cohorts"
                    e["trigger_detail"] = (
                        f"Locus-level TCGA expression ({cs_ref}; >1.0 TPM); unstranded v50 recount3 GTEx RNA "
                        f"reaches {peak_v:.2f} TPM in {peak_t} (RNA coverage only; translation/protein unverified)."
                    )
            # Also fix stale quiet/silent in summary if present
            sm = e.get("summary") or ""
            if QUIET_RE.search(sm):
                e["summary"] = re.sub(
                    r"\b(?:quiet|silent)\s+(?:in|across)\s+(?:most\s+)?(?:healthy|adult|normal)[^.;]*",
                    f"low in most adult tissues (locus-level GTEx RNA peak {peak_v:.2f} TPM in {peak_t}; translation unverified)",
                    sm,
                    flags=re.I,
                )

        # Also clean ALL stale quiet/silent prose whenever somatic peak > 0.25 TPM (across all 4 narrative fields)
        broad_quiet_re = re.compile(r"\b(?:quiet|silent)\b", re.I)
        if peak_v is not None and peak_v > 0.25:
            repl_phrase = f"locus-level GTEx somatic RNA peak {peak_v:.3f} TPM in {peak_t} ({src_short}; >0.25 TPM screen)"
            td = e.get("trigger_detail") or ""
            if broad_quiet_re.search(td):
                td_new = td
                td_new = td_new.replace(
                    "Constitutive tumor-restricted expression (no induction required); quiet in healthy adult organs",
                    f"Constitutive expression (no induction required); {repl_phrase}",
                )
                td_new = td_new.replace(
                    "Constitutive tumor-restricted expression (no drug or radiation induction required); quiet in adult GTEx organs",
                    f"Constitutive expression (no drug or radiation induction required); {repl_phrase}",
                )
                td_new = td_new.replace(
                    "Fractionated RT in GBM models; silent in healthy adult organs",
                    f"Fractionated RT in GBM models; {repl_phrase}",
                )
                if broad_quiet_re.search(td_new):
                    td_new = re.sub(
                        r"quiet in healthy organs \(GTEx [0-9.]+ TPM\)",
                        repl_phrase,
                        td_new,
                        flags=re.I,
                    )
                if broad_quiet_re.search(td_new):
                    td_new = re.sub(
                        r"\b(?:quiet|silent)\s+(?:in|across)\s+(?:most\s+)?(?:healthy|adult|normal)[^.;]*",
                        repl_phrase,
                        td_new,
                        flags=re.I,
                    )
                if td_new != td:
                    e["trigger_detail"] = td_new
                    n_quiet_fixed += 1
            for fk in ("summary", "orf_safety_note", "safety_note"):
                val = e.get(fk) or ""
                if broad_quiet_re.search(val):
                    val_new = re.sub(
                        r"\b(?:quiet|silent)\s+(?:in|across)\s+(?:most\s+)?(?:healthy|adult|normal)[^.;]*",
                        repl_phrase[0].upper() + repl_phrase[1:] if fk in ("orf_safety_note", "safety_note") else repl_phrase,
                        val,
                        flags=re.I,
                    )
                    if val_new != val:
                        e[fk] = val_new
                        n_quiet_fixed += 1
        td = e.get("trigger_detail") or ""
        # Update embedded historical TCGA % in trigger_detail ("Constitutive internal transcription in TCGA tumors (...)")
        if tcga and td.startswith("Constitutive internal transcription in TCGA tumors ("):
            e["trigger_detail"] = re.sub(
                r"^Constitutive internal transcription in TCGA tumors \([^;]+?\)(?=(;|$))",
                f"Locus-level TCGA transcription ({e['cancer_summary']}; >1.0 TPM)",
                td,
            )

        # 4. Deterministic replacement on the 42 generic 462-754 rows using verified primary HPRC v2 tables
        if e.get("id") in GENERIC_462_754_IDS or (e.get("hprc_pct") is not None and "462-754" in (e.get("pop_denominator") or "")):
            if e.get("pop_source_match_status") != "unresolved_peptide_absent_from_primary_tables" and e.get("hprc_pct") is not None:
                pd_txt, pd_status, pd_cands, new_anc = resolve_pop_from_primary(e, primary_map, uniq_ncorfs)
                e["pop_denominator"] = pd_txt
                e["pop_source_match_status"] = pd_status
                e["pop_source_candidate_ids"] = pd_cands
                if new_anc and e.get("hprc_anc") != new_anc:
                    if "hprc_anc_legacy" not in e and e.get("hprc_anc"):
                        e["hprc_anc_legacy"] = e["hprc_anc"]
                    e["hprc_anc"] = new_anc
                    e["pop_note"] = fmt_pop_note_from_anc(float(e["hprc_pct"]), new_anc)
                    n_anc_fixed += 1
                denom_status_counts[pd_status] += 1
                n_denom_fixed += 1
            elif e.get("pop_source_match_status") == "unresolved_peptide_absent_from_primary_tables":
                denom_status_counts["unresolved_peptide_absent_from_primary_tables"] += 1
                n_denom_fixed += 1

        # 4b. Withhold unverified historical 100% frequency on unresolved rows (e.g. VFLKFSRRF/KLDWAQEYV LINC00520 48 aa)
        if e.get("pop_source_match_status") == "unresolved_peptide_absent_from_primary_tables":
            if e.get("hprc_pct") is not None:
                e.setdefault("hprc_pct_unverified_legacy", e["hprc_pct"])
            if e.get("hprc_anc") is not None:
                e.setdefault("hprc_anc_unverified_legacy", e["hprc_anc"])
            if e.get("pop_note") and not str(e["pop_note"]).startswith("Not estimated"):
                e.setdefault("pop_note_unverified_legacy", e["pop_note"])
            e["hprc_pct"] = None
            e["hprc_anc"] = None
            e["pop_note"] = "Not estimated (source panel unverified)"
            e["pop_denominator"] = (
                "Not estimated (unverified historical 100% withheld from numeric calculations; "
                "peptide absent from all_7264_gencode_riboseq_hprc_v2.tsv, verified_pancancer_nuorfdb_hprc_v2.tsv, "
                "and final_verified_aim_a1_hprc_orfs.tsv; exact panel and integer count unresolved.)"
            )
            n_unver_withheld += 1

        # 5. Classify pandark_link_kind (exact GRCh38 overlap vs related parent/transcript/ORF)
        puid = e.get("pandark_uid") or ""
        if puid:
            span = pandark_spans.get(puid)
            ec, es, ee = e.get("chrom") or "", e.get("start_hg38"), e.get("end_hg38")
            if span and ec.startswith("chr") and es and ee:
                sc, ss, se = span
                ov = (ec == sc) and (int(es) <= se) and (int(ee) >= ss)
                e["pandark_link_kind"] = "exact_overlap" if ov else "related_parent_transcript_or_orf"
            else:
                e["pandark_link_kind"] = "direct_non_hg38_or_uncomparable"
        elif e.get("pandark_candidates"):
            e["pandark_link_kind"] = "candidate_ambiguous"
        elif e.get("pandark_scope") == "multi_locus_family":
            e["pandark_link_kind"] = "multi_locus_family"
        else:
            e["pandark_link_kind"] = "none"
        link_kind_counts[e["pandark_link_kind"]] += 1

    with open(ep_path, "w", encoding="utf-8") as f:
        json.dump(eps, f, separators=(",", ":"), ensure_ascii=True)

    # Update manifest.json & release_id
    saf_counts = Counter(e["safety"] for e in eps)
    gtex_st_counts = Counter(e["gtex_screen_status"] for e in eps)

    # Update index.html download count & facet placeholder
    idx_path = os.path.join(DOCS, "index.html")
    idx_txt = open(idx_path, "r", encoding="utf-8").read()
    idx_txt = re.sub(
        r"No-screen-flag candidate records \(\d+\)",
        f"No-screen-flag candidate records ({saf_counts['Safe']})",
        idx_txt,
    )
    open(idx_path, "w", encoding="utf-8").write(idx_txt)

    mf_path = os.path.join(DATA, "manifest.json")
    mf = json.load(open(mf_path, "r", encoding="utf-8"))
    mf["counts"]["screen_status"] = {
        "no_screen_flags": saf_counts["Safe"],
        "gtex_unmeasured": saf_counts["Unmeasured"],
        "tissue_or_mimicry_check": saf_counts["Caution"],
        "flagged_avoid": saf_counts["Avoid"],
    }
    mf["counts"]["gtex_screen_status"] = dict(sorted(gtex_st_counts.items()))
    mf["counts"]["gtex_missing_records"] = gtex_st_counts.get("unmeasured_no_gtex", 0)
    mf["counts"]["orf_screen_status"] = dict(sorted(Counter(e["orf_safety"] for e in eps).items()))
    mf["counts"]["population_freq_not_estimated"] = sum(1 for e in eps if e.get("hprc_pct") is None)
    mf["counts"]["evidence_tiers"] = dict(sorted(Counter(e["evidence"] for e in eps).items()))
    mf["counts"]["expression_both_normal_and_tumor"] = sum(1 for v in profs.values() if v.get("gtex") and v.get("tcga"))
    mf["counts"]["expression_normal_only"] = sum(1 for v in profs.values() if v.get("gtex") and not v.get("tcga"))
    mf["counts"]["expression_tumor_only"] = sum(1 for v in profs.values() if not v.get("gtex") and v.get("tcga"))
    mf["counts"]["expression_neither"] = sum(1 for v in profs.values() if not v.get("gtex") and not v.get("tcga"))
    mf["screen_criteria"] = {
        "proteome_mimicry": "d_IL >= 2 vs. 20,429 reviewed UniProtKB/Swiss-Prot proteins",
        "gtex_somatic_threshold_tpm": 0.25,
        "gtex_somatic_exclusions": ["Testis", "Ovary", "Cells - EBV-transformed lymphocytes", "Cells - Cultured fibroblasts"],
        "unmeasured_gtex_handling": "Overall screen_status.gtex_unmeasured (18) counts rows missing GTEx with d_IL >= 2; gtex_missing_records / gtex_screen_status.unmeasured_no_gtex (19) includes TPRHIIVRF__LINE-1_L1HS (overall Caution for d_IL=1 mimicry, parent orf_safety=Unmeasured). Distinct from <= 0.25 TPM.",
    }
    prev_rec = mf.get("audit_2026_12_18_reconciliation") or {}
    mf["audit_2026_12_18_reconciliation"] = {
        "rows_elevated_safe_to_caution_gt_0.25_to_1.0": n_elev_025 or prev_rec.get("rows_elevated_safe_to_caution_gt_0.25_to_1.0", 46),
        "rows_moved_safe_to_unmeasured_no_gtex": n_unmeas or prev_rec.get("rows_moved_safe_to_unmeasured_no_gtex", 24),
        "rows_cancer_summary_synced_to_live_tcga": n_cs_synced or prev_rec.get("rows_cancer_summary_synced_to_live_tcga", 311),
        "rows_quiet_silent_prose_updated": n_quiet_fixed or prev_rec.get("rows_quiet_silent_prose_updated", 32),
        "rows_pop_denominator_462_754_processed": n_denom_fixed,
        "rows_hprc_anc_synced_to_primary_tsv": n_anc_fixed or prev_rec.get("rows_hprc_anc_synced_to_primary_tsv", 7),
        "pop_denominator_462_754_status": dict(sorted(denom_status_counts.items())),
        "pandark_link_kind_counts": dict(sorted(link_kind_counts.items())),
    }
    for fname, info in mf["files"].items():
        fp = os.path.join(DATA, fname)
        info["bytes"] = os.path.getsize(fp)
        info["sha256"] = sha256_file(fp)

    rel_h = hashlib.sha256()
    for fname, finfo in sorted(mf["files"].items()):
        rel_h.update(f"data/{fname}:{finfo['sha256']}\n".encode("utf-8"))
    ui_rels = ("index.html", "css/style.css", "js/app.js", "js/sprot_worker.js")
    for rel in ui_rels:
        fp = os.path.join(DOCS, rel)
        txt = open(fp, "r", encoding="utf-8").read()
        txt = re.sub(r"\?(?:r=[0-9a-f]{8}|t=[0-9]+)", "?r=__REL__", txt)
        txt = re.sub(r"(const DE_RELEASE_ID\s*=\s*['\"])[^'\"]*(['\"])", r"\1__REL__\2", txt)
        rel_h.update(f"ui/{rel}:{hashlib.sha256(txt.encode('utf-8')).hexdigest()}\n".encode("utf-8"))
    short_id = rel_h.hexdigest()[:8]
    release_id = f"{BUILD_DATE}-{short_id}"
    for rel in ("index.html", "js/app.js"):
        fp = os.path.join(DOCS, rel)
        orig = open(fp, "r", encoding="utf-8").read()
        upd = re.sub(r"\?(?:r=[0-9a-f]{8}|t=[0-9]+)", f"?r={short_id}", orig)
        if rel.endswith("app.js"):
            upd = re.sub(r"(const DE_RELEASE_ID\s*=\s*['\"])[^'\"]*(['\"])", rf"\g<1>{release_id}\2", upd)
        if upd != orig:
            open(fp, "w", encoding="utf-8").write(upd)
    mf["release_short_id"] = short_id
    mf["release_id"] = release_id
    for rel in ui_rels:
        fp = os.path.join(DOCS, rel)
        mf["assets"][rel] = {"bytes": os.path.getsize(fp), "sha256": sha256_file(fp)}
    with open(mf_path, "w", encoding="utf-8") as f:
        json.dump(mf, f, indent=2, ensure_ascii=False)
        f.write("\n")

    print(f"DarkEpi audit fix complete (release_id={release_id}):")
    print(f"  safety: {dict(sorted(saf_counts.items()))}")
    print(f"  gtex_screen_status: {dict(sorted(gtex_st_counts.items()))}")
    print(f"  elev_0.25={n_elev_025}, orf_elev_0.25={n_orf_elev_025}, unmeas={n_unmeas}, orf_unmeas={n_orf_unmeas}, cs_synced={n_cs_synced}, quiet_fixed={n_quiet_fixed}, denom_fixed={n_denom_fixed}, anc_fixed={n_anc_fixed}, unver_withheld={n_unver_withheld}")
    print(f"  pop_source_match_status: {dict(sorted(denom_status_counts.items()))}")
    print(f"  pandark_link_kind: {dict(sorted(link_kind_counts.items()))}")


if __name__ == "__main__":
    main()
