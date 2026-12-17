#!/usr/bin/env python3
"""
Apply December 17, 2026 review fixes to DarkEpi static data bundle and build dated manifest.json.

Idempotent: safe to re-run against docs/data/epitopes.json without losing preserved caveats
or double-prefixing parent MS notes.
"""
import gzip
import hashlib
import json
import os
import re
from collections import Counter, defaultdict

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DOCS = os.path.join(ROOT, "docs")
DATA = os.path.join(DOCS, "data")
PANDARK_DATA = os.path.abspath(os.path.join(ROOT, "..", "PanDarkDB", "docs", "data"))
BUILD_DATE = "2026-12-17"
REQ_ANC_GROUPS = ("AFR", "AMR", "EAS", "EUR", "SAS")

EXACT_PEPTIDE_MS = {
    ("ERVH-3", "SRLPSLFLL"),
    ("LINC00520", "VFLKFSRRF"),
    ("LINC00520", "LSRLPSIAF"),
    ("LINC02099", "AETSPADSL"),
}
PROTEIN_ONLY_MS = {
    ("LINC00973", "VWVMKPQRF"),
    ("LINC00973", "FLEEEVWVM"),
}
PARENT_OTHER_PEPTIDE_MS = {
    ("ERVH-3", "WSHPPAATL"),
    ("ERVH-3", "SPATLYPSL"),
    ("ERVH-3", "YSRSPATLY"),
    ("LINC00520", "FLLPIKPVL"),
    ("LINC00520", "KLDWAQEYV"),
}

NOT_ESTIMATED_NOTES = {
    "GRCh38 predicted ORF": (
        "Not estimated (GRCh38 predicted ORF)",
        "Not estimated (GRCh38 predicted ORF; no HPRC denominator)",
    ),
    "Not estimated (GRCh38 predicted ORF)": (
        "Not estimated (GRCh38 predicted ORF)",
        "Not estimated (GRCh38 predicted ORF; no HPRC denominator)",
    ),
    "GENCODE Ribo-seq catalog": (
        "Not estimated (GENCODE Ribo-seq catalog)",
        "Not estimated (GENCODE Phase-I Ribo-seq catalog; no HPRC denominator)",
    ),
    "Not estimated (GENCODE Ribo-seq catalog)": (
        "Not estimated (GENCODE Ribo-seq catalog)",
        "Not estimated (GENCODE Phase-I Ribo-seq catalog; no HPRC denominator)",
    ),
}

# Verified 1:1 HML-2 alias -> PanDarkDB hml2 loc/id prefix
HML2_GENE_TO_LOC = {
    "ERVK-7": "HML-2_1q22",
    "ERVK-6": "HML-2_7p22.1",
    "ERVK-18": "HML-2_1q23.3",
    "ERVK-19": "HML-2_19q11",
    "HERV-K113": "DISCOV_HERV_K_chr19_21658733_21658734",
}

EXPR_RELATIONS = {
    "ENSG00000227706": {
        "kind": "same_locus_alias",
        "genes": ["AL713998.1", "ERVH-3"],
        "note": (
            "Same locus / alias: ERVH-3 and AL713998.1 share identical GRCh38 coordinates "
            "(chr6:67,883,060-67,883,449, -) and Ensembl ID ENSG00000227706."
        ),
    },
    "ENSG00000230426": {
        "kind": "shared_host_gene",
        "genes": ["ERVMER61-1", "LINC01036"],
        "note": (
            "Shared host-gene identifier (~160 kb apart, not the same locus): ERVMER61-1 "
            "(chr1:187,641,226-187,643,860, +) and LINC01036 (chr1:187,480,505-187,480,570, +) "
            "both map to ENSG00000230426 (chr1:187,070,700-187,687,674). Gene-level TPM cannot "
            "separate these two transcripts."
        ),
    },
}


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def slug(s):
    return re.sub(r"[^A-Za-z0-9._-]+", "_", str(s or "").strip()).strip("_")


def load_json(path):
    if path.endswith(".gz"):
        with gzip.open(path, "rt", encoding="utf-8") as f:
            return json.load(f)
    with open(path, "r", encoding="utf-8") as f:
        return json.load(f)


def build_pandark_index():
    """Load unambiguous PanDarkDB UID lookup tables."""
    if not os.path.isdir(PANDARK_DATA):
        return {}, {}, {}
    hml2 = load_json(os.path.join(PANDARK_DATA, "hml2_322.json"))
    te_loci = load_json(os.path.join(PANDARK_DATA, "te_loci.json.gz"))
    ncorfs = load_json(os.path.join(PANDARK_DATA, "ncorfs.json.gz"))
    lnc = load_json(os.path.join(PANDARK_DATA, "lncrna_te_exons.json.gz"))
    ncg = load_json(os.path.join(PANDARK_DATA, "noncoding_1992.json.gz"))
    pg = load_json(os.path.join(PANDARK_DATA, "pseudogenes_te.json.gz"))

    by_hml2_loc = {}
    by_hml2_id = {}
    for x in hml2:
        uid = f"hml2:{x['id']}"
        lbl = f"{x.get('loc') or x['id']} ({x.get('alias') or 'HML-2'})"
        if x.get("loc"):
            by_hml2_loc[x["loc"]] = (uid, lbl)
        by_hml2_id[x["id"]] = (uid, lbl)

    hml2_ids = set(by_hml2_id.keys())
    by_ensg = defaultdict(list)
    by_sym = defaultdict(list)

    def add_cand(bucket, key, uid, label, priority):
        if not key:
            return
        k = key.split(".")[0].upper() if key.upper().startswith("ENSG") else key.upper()
        if any(u == uid for u, _, _ in bucket[k]):
            return
        bucket[k].append((uid, label, priority))

    for x in hml2:
        uid = f"hml2:{x['id']}"
        lbl = f"HML-2 {x.get('loc') or x['id']} ({x.get('c','')})"
        if x.get("gn"):
            add_cand(by_sym, x["gn"], uid, lbl, 0)
        for a in re.split(r"[,;]+", x.get("alias") or ""):
            a = a.strip()
            if a and len(a) >= 4:
                add_cand(by_sym, a, uid, lbl, 0)

    for x in te_loci:
        if x["id"] in hml2_ids:
            continue
        uid = f"loc:{x['id']}"
        lbl = f"{x.get('gn') or x.get('sub') or x['id']} ({x.get('c','')}:{x.get('s','')})"
        if x.get("gn") and x["gn"] != "NA":
            add_cand(by_sym, x["gn"], uid, lbl, 1)

    for x in ncorfs:
        uid = f"orf:{x['id']}"
        lbl = f"{x.get('sym') or x['id']} · {x['id']} ({x.get('aa','?')} aa)"
        if x.get("ensg"):
            add_cand(by_ensg, x["ensg"], uid, lbl, 3)
        if x.get("sym"):
            add_cand(by_sym, x["sym"], uid, lbl, 3)

    live_uids = set()
    for x in hml2:
        live_uids.add(f"hml2:{x['id']}")
        if x.get("sl"):
            live_uids.add(f"sltr:{x['id']}")
            if x["sl"].get("lid"):
                live_uids.add(f"sltr:{x['sl']['lid']}")
        for old_id in x.get("leg") or []:
            live_uids.add(f"loc:{old_id}")
            live_uids.add(f"hml2:{old_id}")
    for x in te_loci:
        if x["id"] in hml2_ids:
            continue
        live_uids.add(f"loc:{x['id']}")
        if x.get("sl"):
            live_uids.add(f"sltr:{x['id']}")
            if x["sl"].get("lid"):
                live_uids.add(f"sltr:{x['sl']['lid']}")
        for old_id in x.get("leg") or []:
            live_uids.add(f"loc:{old_id}")
    for x in ncorfs:
        live_uids.add(f"orf:{x['id']}")
        if x.get("track"):
            live_uids.add(f"orf:{x['id']}::{x['track']}")

    seen_lnc_pg_ensg = set()
    for x in lnc:
        uid = f"lnc:{x['ensg']}"
        live_uids.add(uid)
        seen_lnc_pg_ensg.add(x["ensg"].split(".")[0].upper())
        lbl = f"{x.get('sym') or x['ensg']} (lncRNA)"
        add_cand(by_ensg, x["ensg"], uid, lbl, 1)
        if x.get("sym"):
            add_cand(by_sym, x["sym"], uid, lbl, 2)

    for x in pg:
        uid = f"pg:{x['ensg']}"
        live_uids.add(uid)
        seen_lnc_pg_ensg.add(x["ensg"].split(".")[0].upper())
        lbl = f"{x.get('sym') or x['ensg']} (pseudogene)"
        add_cand(by_ensg, x["ensg"], uid, lbl, 1)
        if x.get("sym"):
            add_cand(by_sym, x["sym"], uid, lbl, 2)

    # Match PanDarkDB browser deduplication: skip ncg entries whose ENSG is already in lnc or pg
    for x in ncg:
        if x["ensg"].split(".")[0].upper() in seen_lnc_pg_ensg:
            continue
        uid = f"ncg:{x['ensg']}"
        live_uids.add(uid)
        lbl = f"{x.get('sym') or x['ensg']} (ncRNA)"
        add_cand(by_ensg, x["ensg"], uid, lbl, 2)
        if x.get("sym"):
            add_cand(by_sym, x["sym"], uid, lbl, 3)

    return (by_hml2_loc, by_hml2_id), by_ensg, by_sym, live_uids


def resolve_pandark_link(e, idx):
    (by_hml2_loc, by_hml2_id), by_ensg, by_sym, _live_uids = idx
    gene = (e.get("gene") or "").strip()
    if gene in HML2_GENE_TO_LOC:
        tgt = HML2_GENE_TO_LOC[gene]
        hit = by_hml2_loc.get(tgt) or by_hml2_id.get(tgt)
        if hit:
            return hit[0], None

    # Exact coordinate-filtered HERV/TE locus check when gene is an ERV symbol
    cands = []
    ensg = (e.get("ensg") or "").split(".")[0].strip()
    if ensg and ensg.upper() in by_ensg:
        cands.extend(by_ensg[ensg.upper()])
    if gene.upper() in by_sym:
        for item in by_sym[gene.upper()]:
            if all(u != item[0] for u, _, _ in cands):
                cands.append(item)

    if not cands:
        return None, []

    # If the gene belongs to an explicit non-alias shared ENSG, do not force a single link
    # unless a gene-symbol-specific match exists.
    if ensg == "ENSG00000230426":
        sym_only = [c for c in by_sym.get(gene.upper(), []) if c[2] <= 2]
        if len(sym_only) == 1:
            return sym_only[0][0], None
        cands.sort(key=lambda t: (t[2], t[0]))
        return None, [{"uid": u, "label": l} for u, l, _ in cands[:8]]

    # Check if an exact ORF ID in aliases matches an ncorf record
    for al in e.get("aliases") or []:
        if isinstance(al, str):
            for u, l, _ in cands:
                if u == f"orf:{al}":
                    return u, None

    # Filter to highest-priority tier (0=HML-2, 1=lnc/pg/te_locus) only if unambiguous
    if len(cands) == 1:
        return cands[0][0], None
    best_p = min(c[2] for c in cands)
    top = [c for c in cands if c[2] == best_p]
    # Only return a direct 1:1 link if there is exactly 1 candidate in the highest locus-level tier
    # and the source itself is not multi-locus (e.g. LINE-1)
    if len(top) == 1 and best_p <= 1 and (e.get("chrom") or "") != "Multi-locus":
        return top[0][0], None

    cands.sort(key=lambda t: (t[2], t[0]))
    return None, [{"uid": u, "label": l} for u, l, _ in cands[:8]]


def infer_pop_denominator(e):
    pn = (e.get("pop_note") or "").strip()
    if pn.startswith("Not estimated") or pn in NOT_ESTIMATED_NOTES:
        return NOT_ESTIMATED_NOTES.get(pn, (pn, "Not estimated (no HPRC denominator)"))[1]
    if e.get("hprc_pct") is None:
        return "Not estimated (no HPRC denominator)"
    if e.get("chrom") == "Multi-locus":
        return "Multi-locus HPRC Rel. 2-3 survey (1,341 dual-intact L1 loci; 377 donors / 754 haplotypes)"
    if e.get("hprc_anc"):
        # Check if GENCODE/Aim-a/b (462) vs Pan-HERV (754)
        if e.get("elem_type") == "HERV / TE":
            return "HPRC Rel. 2-3 haplotypes (up to 754 autosomal / 377 donors)"
        return "HPRC Rel. 2-3 phased haplotypes (462-754 depending on panel; see manifest)"
    return "HPRC Rel. 2-3 survey (group-specific counts not attached in row; see summary)"


def main():
    ep_path = os.path.join(DATA, "epitopes.json")
    eps = load_json(ep_path)
    mirrors = load_json(os.path.join(DATA, "prosit_mirrors.json"))
    expr = load_json(os.path.join(DATA, "expr_profiles.json.gz"))
    mirrors_by_id = {m["id"]: m for m in mirrors}
    mirrors_by_pep = defaultdict(list)
    for m in mirrors:
        mirrors_by_pep[m["pep"]].append(m)

    pandark_idx = build_pandark_index()

    seen_ids = set()
    n_not_est = 0
    n_ms_exact = n_ms_prot = n_ms_down = 0
    n_ribo_keep = n_poly_keep = n_ribo_down = 0
    n_rna = n_orf_pred = 0
    n_cleared_mirror = 0
    n_direct_pd = n_cand_pd = n_none_pd = 0

    for e in eps:
        gene = e.get("gene", "")
        pep = e.get("pep", "")
        key = (gene, pep)

        # 1. Stable unique ID per peptide-source pair
        base_id = f"{pep}__{slug(gene)}"
        uid = base_id
        suffix = 2
        while uid in seen_ids:
            uid = f"{base_id}__{suffix}"
            suffix += 1
        seen_ids.add(uid)
        e["id"] = uid

        # 2. 134 fabricated 100% population frequencies -> None / Not estimated
        pn = (e.get("pop_note") or "").strip()
        if pn in NOT_ESTIMATED_NOTES:
            short_note, denom = NOT_ESTIMATED_NOTES[pn]
            e["hprc_pct"] = None
            e["hprc_anc"] = None
            e["pop_note"] = short_note
            e["pop_denominator"] = denom
            n_not_est += 1
        else:
            # 2b. Reserve absolute "All ancestries (100%)" strictly when all 5 required groups == 100 and global == 100.
            # Keep unverified prose ancestry claims separate from structured numeric fields (idempotent).
            anc = e.get("hprc_anc")
            pct_val = e.get("hprc_pct")
            has_all_anc = isinstance(anc, dict) and all(anc.get(g) is not None for g in REQ_ANC_GROUPS)
            if pn == "14.5% global (23% AFR vs. 7% EUR)" and not has_all_anc:
                e["pop_prose_unverified"] = "Legacy unverified prose note: 23% AFR vs. 7% EUR (not verified in structured HPRC table)."
                e["pop_note"] = "14.5% overall (no ancestry breakdown)"
            elif pn == "Polymorphic stop (~1% EUR)" and not has_all_anc:
                e["pop_prose_unverified"] = "Legacy unverified prose note: polymorphic stop (~1% EUR; not verified in structured HPRC table)."
                e["pop_note"] = "98.5% overall (no ancestry breakdown)"
            elif pn in ("All ancestries (100%)", "All ancestries (99%)"):
                if has_all_anc and pct_val == 100 and all(float(anc[g]) == 100.0 for g in REQ_ANC_GROUPS):
                    e["pop_note"] = "All ancestries (100%)"
                elif has_all_anc:
                    min_g = min(REQ_ANC_GROUPS, key=lambda g: float(anc[g]))
                    min_v = float(anc[min_g])
                    e["pop_note"] = f"{float(pct_val):.1f}% overall (min {min_g} {min_v:.1f}%)"
                elif pct_val is not None:
                    pct_s = "100%" if float(pct_val) == 100.0 else f"{float(pct_val):.1f}%"
                    e["pop_note"] = f"{pct_s} overall (no ancestry breakdown)"
            e["pop_denominator"] = infer_pop_denominator(e)

        # 2c. Deterministic stable source ORF identifier
        e["source_orf_id"] = f"{slug(gene)}__{slug(e.get('tx') or 'no_tx')}__{slug(e.get('orf') or 'orf')}"

        # 3. Verify Prosit mirror exact peptide match (allow multiple charge states)
        mid = e.get("mirror_id")
        if mid:
            mobj = mirrors_by_id.get(mid)
            if not mobj or mobj.get("pep") != pep:
                e.pop("mirror_id", None)
                n_cleared_mirror += 1
        matching_mirrors = [
            m["id"]
            for m in mirrors_by_pep.get(pep, [])
            if "RUNNERUP" not in (m.get("role") or m.get("label") or "").upper()
            and "CONTROL" not in (m.get("role") or m.get("label") or "").upper()
        ]
        if matching_mirrors:
            e["mirror_ids"] = matching_mirrors
            if not e.get("mirror_id"):
                e["mirror_id"] = matching_mirrors[0]
        else:
            e["mirror_ids"] = []

        # 4. Separate evidence layers + recounted evidence tier
        ek = e.get("expr_key") or ""
        prof = expr.get("profiles", {}).get(ek) or {}
        has_gtex = bool(prof.get("gtex"))
        has_tcga = bool(prof.get("tcga"))
        if has_gtex and has_tcga:
            expr_status = "both"
            ev_rna_from_profile = "GTEx normal and TCGA tumor TPM profiles attached (see expression charts)."
        elif has_gtex:
            expr_status = "normal_only"
            ev_rna_from_profile = "Normal-tissue RNA profile attached (GTEx/Telescope); independent tumor profile not available (distinct from 0 TPM)."
        elif has_tcga:
            expr_status = "tumor_only"
            ev_rna_from_profile = "TCGA tumor TPM profile attached; independent normal-tissue profile not available (distinct from 0 TPM)."
        else:
            expr_status = "neither"
            ev_rna_from_profile = ""
        e["expr_status"] = expr_status

        # Preserve original ms text without double-prefixing on re-run
        if "ms_orig" not in e:
            e["ms_orig"] = (e.get("ms") or "").strip()
        orig_ms = e["ms_orig"]
        ribo_txt = (e.get("ribo") or "").strip()
        ribo_low = ribo_txt.lower()
        old_ev = e.get("evidence_legacy") or e.get("evidence") or ""
        e["evidence_legacy"] = old_ev

        if key in EXACT_PEPTIDE_MS:
            e["evidence"] = "Peptide detected"
            n_ms_exact += 1
            extra = "" if matching_mirrors else " No Prosit mirror panel in bundle."
            e["ev_peptide"] = (
                f"Reported in the cited material (no new spectral validation performed here): "
                f"{orig_ms}{extra}"
            )
            e["ev_protein"] = "Inferred only from the named peptide report in the cited material (review caveats above)."
            e["ev_orf"] = f"Cited translation record: {ribo_txt}" if ribo_txt else "Unknown (no separate ORF assay cited)"
            e["ev_rna"] = ev_rna_from_profile or "Unknown (no GTEx or TCGA profile attached in this bundle)."
            e.pop("parent_ms_note", None)
        elif key in PROTEIN_ONLY_MS:
            e["evidence"] = "Protein detected"
            n_ms_prot += 1
            e["parent_ms_note"] = (
                "Parent protein only (this exact peptide sequence is not directly named in the MS record): "
                + orig_ms
            )
            e["ms"] = ""
            e["ev_peptide"] = "No direct peptide detection documented in this record (parent protein reported; neither peptide sequence is named in the MS record)."
            e["ev_protein"] = f"Reported in the cited material (parent protein): {orig_ms}"
            e["ev_orf"] = f"Cited translation record: {ribo_txt}" if ribo_txt else "Parent microprotein L3EMP (PMID:41942609)"
            e["ev_rna"] = ev_rna_from_profile or "Unknown (no GTEx or TCGA profile attached in this bundle)."
        elif key in PARENT_OTHER_PEPTIDE_MS:
            e["evidence"] = "Ribosome profiling"
            n_ms_down += 1
            e["parent_ms_note"] = (
                "Parent ORF only (a different peptide from this ORF was reported; this exact peptide "
                "was not named): " + orig_ms
            )
            e["ms"] = ""
            e["ev_peptide"] = "No direct peptide detection documented in this record (parent ORF has another reported peptide; this exact sequence was not named)."
            e["ev_protein"] = "No direct protein detection documented for this peptide."
            e["ev_orf"] = f"Ribosome profiling: {ribo_txt}" if ribo_txt else "Ribosome profiling (cited record)"
            e["ev_rna"] = ev_rna_from_profile or "Unknown (no GTEx or TCGA profile attached in this bundle)."
        elif old_ev == "Ribo-seq / polysome":
            ms_detail = orig_ms if orig_ms else "no HLA-I MS2 spectrum curated"
            if "ribo" in ribo_low:
                e["evidence"] = "Ribosome profiling"
                n_ribo_keep += 1
                e["ev_peptide"] = f"No direct peptide detection documented in this record ({ms_detail})."
                e["ev_protein"] = "Not measured / not documented in catalog."
                e["ev_orf"] = f"Ribosome profiling: {ribo_txt}"
                e["ev_rna"] = ev_rna_from_profile or "Unknown (no GTEx or TCGA profile attached in this bundle)."
            elif "polysome" in ribo_low:
                e["evidence"] = "Polysome association"
                n_poly_keep += 1
                e["ev_peptide"] = f"No direct peptide detection documented in this record ({ms_detail})."
                e["ev_protein"] = "Not measured / not documented in catalog."
                e["ev_orf"] = f"Polysome association: {ribo_txt}"
                e["ev_rna"] = ev_rna_from_profile or "Unknown (no GTEx or TCGA profile attached in this bundle)."
            else:
                # 4 GBM fractionated-radiation records without Ribo-seq/polysome text
                e["ev_peptide"] = f"No direct peptide detection documented in this record ({ms_detail})."
                e["ev_protein"] = "Not measured / not documented in catalog."
                e["ev_orf"] = (
                    f"Predicted ORF ({ribo_txt or e.get('orf')}); no Ribo-seq or polysome assay cited on this record."
                )
                if has_gtex or has_tcga:
                    e["evidence"] = "RNA detected"
                    n_ribo_down += 1
                    e["ev_rna"] = ev_rna_from_profile
                else:
                    e["evidence"] = "ORF predicted"
                    n_orf_pred += 1
                    e["ev_rna"] = "Unknown (no GTEx or TCGA profile attached; cited only from internal screen note)."
        else:
            # Previously 'Internal transcription (predicted ORF)'
            ms_detail = orig_ms if orig_ms else "not documented"
            e["ev_peptide"] = f"No direct peptide detection documented in this record ({ms_detail})."
            e["ev_protein"] = "Not measured / not documented in catalog."
            if "dna-predicted hprc-only" in ribo_low:
                e["evidence"] = "ORF predicted"
                n_orf_pred += 1
                e["ev_orf"] = f"DNA-predicted ORF ({ribo_txt})."
                e["ev_rna"] = ev_rna_from_profile or "Unknown (no GTEx or TCGA profile attached; see summary notes)."
            elif has_gtex or has_tcga:
                e["evidence"] = "RNA detected"
                n_rna += 1
                e["ev_orf"] = f"ORF predicted ({ribo_txt or e.get('orf')}); translation not yet documented by Ribo-seq or MS."
                e["ev_rna"] = ev_rna_from_profile
            else:
                # Neither GTEx nor TCGA profile attached (31 records: HERV-K113, LINE-1, ERVS71-1, ERVPABLB-1, THE1B_chr2_113M, HERV9NC->ENSG00000298500)
                # Do NOT infer RNA detection from generic 'transcript' or 'RT' words alone.
                e["evidence"] = "ORF predicted"
                n_orf_pred += 1
                e["ev_orf"] = f"ORF predicted ({ribo_txt or e.get('orf')}); translation not yet documented by Ribo-seq or MS."
                if gene == "HERV-K113":
                    e["ev_rna"] = "Unknown (no GTEx or TCGA profile attached; polymorphic non-reference insertion absent from GRCh38)."
                elif gene == "LINE-1 (L1HS)":
                    e["ev_rna"] = "Unknown at single-locus level (no GTEx or TCGA gene-table profile attached; multi-copy L1HS family)."
                elif gene in ("ERVS71-1", "ERVPABLB-1"):
                    e["ev_rna"] = "Unknown (no GTEx or TCGA gene-table profile attached; see annotation note)."
                else:
                    e["ev_rna"] = "Unknown (no GTEx, TCGA, or external quantitative RNA profile attached; internal screen note only)."

        # 5. Expression identifier relation note (alias vs shared host gene)
        if ek in EXPR_RELATIONS:
            e["expr_relation"] = EXPR_RELATIONS[ek]
        else:
            e.pop("expr_relation", None)

        # 6. Unambiguous PanDarkDB link (verified against live PanDarkDB public index)
        pd_uid, pd_cands = resolve_pandark_link(e, pandark_idx)
        live_uids = pandark_idx[3]
        if pd_uid:
            assert pd_uid in live_uids, f"Dead PanDarkDB direct link on {e['id']}: {pd_uid}"
        for c in pd_cands or []:
            assert c["uid"] in live_uids, f"Dead PanDarkDB candidate link on {e['id']}: {c['uid']}"
        e["pandark_uid"] = pd_uid
        e["pandark_candidates"] = pd_cands or []
        if pd_uid:
            n_direct_pd += 1
        elif pd_cands:
            n_cand_pd += 1
        else:
            n_none_pd += 1

    with open(ep_path, "w", encoding="utf-8") as f:
        json.dump(eps, f, separators=(",", ":"))

    # Add explicit frequency-type metadata to hla_pop_freqs.json (mark as unresolved beyond code comment)
    hla_path = os.path.join(DATA, "hla_pop_freqs.json")
    hla = load_json(hla_path)
    hla["metadata"] = {
        "frequency_type": "unresolved_unverified_beyond_code_comment",
        "code_comment_claim": "build_darkepi.py:384 comment describes these as AFND/IEDB HLA-I carrier frequencies, not independently verified against an upstream primary source table in this repository.",
        "note": (
            "The original HLA frequency definition (carrier vs. allele frequency) has not been independently "
            "verified against a primary AFND/IEDB table in this repository (only labeled as carrier frequencies "
            "in a build_darkepi.py code comment). Because that definition is unresolved, the 'Global' value uses "
            "separate weighting from the five superpopulations, and HLA-A/B/C alleles at the same locus are not "
            "independent, DarkEpi displays source-locus frequency and HLA reference frequency side by side per "
            "superpopulation and withholds a single combined headline coverage percentage."
        ),
        "source": "Hardcoded 12-allele table in scripts/build_darkepi.py (comment cites AFND/IEDB; primary table not bundled)",
        "build_date": BUILD_DATE,
    }
    with open(hla_path, "w", encoding="utf-8") as f:
        json.dump(hla, f, separators=(",", ":"))

    # Annotate prosit_mirrors.json with explicit role metadata (runner-up / control vs target)
    m_path = os.path.join(DATA, "prosit_mirrors.json")
    for m in mirrors:
        lbl_u = (m.get("label") or "").upper()
        if "RUNNER-UP" in lbl_u or "RUNNERUP" in lbl_u:
            m["role"] = "RUNNERUP"
        elif "CONTROL" in lbl_u:
            m["role"] = "CONTROL"
        else:
            m["role"] = "TARGET_CANDIDATE"
    with open(m_path, "w", encoding="utf-8") as f:
        json.dump(mirrors, f, separators=(",", ":"))

    # Count expression profile breakdown
    profs = expr.get("profiles", {})
    n_both = n_norm_only = n_tum_only = n_neither = 0
    for k, v in profs.items():
        hg = bool(v.get("gtex"))
        ht = bool(v.get("tcga"))
        if hg and ht:
            n_both += 1
        elif hg:
            n_norm_only += 1
        elif ht:
            n_tum_only += 1
        else:
            n_neither += 1

    # Count shared peptides
    pep_counts = Counter(e["pep"] for e in eps)
    mult_dist = dict(sorted(Counter(pep_counts.values()).items()))
    shared_peps = sorted(p for p, c in pep_counts.items() if c > 1)
    shared_rows = sum(c for c in pep_counts.values() if c > 1)

    # Build dated manifest.json
    file_meta = {
        "epitopes.json": ("peptide-source pair", "DarkEpi curated catalog (2026-12-17)", len(eps)),
        "targets.json": ("curated parent target", "DarkEpi 12-parent target subset (local /api/targets endpoint)", len(load_json(os.path.join(DATA, "targets.json")))),
        "prosit_mirrors.json": ("MS2 spectrum mirror panel", "PRIDE PXD015039 + OD5P melanoma + Prosit predictions (6 panels, 5 distinct sequences, 3 matching catalog rows)", len(mirrors)),
        "expr_profiles.json.gz": ("expression identifier profile", "GTEx v8/v10 + Burn et al. 2022 + TCGA 33-cohort recount3 GENCODE v26 TPM", len(profs)),
        "hla_pop_freqs.json": ("HLA-I reference frequency row", "Hardcoded 12-allele table in build_darkepi.py (comment cites AFND/IEDB carrier frequencies; definition unresolved without primary table)", len(hla.get("alleles", {}))),
        "ccle_models.json": ("CCLE HLA-I typed cell line", "CCLE / DepMap 4-digit HLA-I genotypes and verified non-ref carrier calls", len(load_json(os.path.join(DATA, "ccle_models.json")).get("hla_types", {}))),
        "hpa_vital_lookup.json.gz": ("gene single-cell expression entry", "Human Protein Atlas single-cell RNA expression", len(load_json(os.path.join(DATA, "hpa_vital_lookup.json.gz")))),
        "sprot_human.min.gz": ("reviewed human protein", "UniProtKB/Swiss-Prot reviewed human proteome", 20429),
    }

    # Count actual lines in sprot_human.min.gz
    with gzip.open(os.path.join(DATA, "sprot_human.min.gz"), "rt", encoding="utf-8") as f:
        sprot_n = sum(1 for ln in f if "\t" in ln)
    file_meta["sprot_human.min.gz"] = ("reviewed human protein", "UniProtKB/Swiss-Prot reviewed human proteome", sprot_n)

    files_manifest = {}
    for fname in sorted(os.listdir(DATA)):
        if fname == "manifest.json":
            continue
        fpath = os.path.join(DATA, fname)
        if not os.path.isfile(fpath):
            continue
        unit, src, cnt = file_meta.get(fname, ("record", "DarkEpi data bundle", None))
        files_manifest[fname] = {
            "record_unit": unit,
            "count": cnt,
            "source_and_release": src,
            "bytes": os.path.getsize(fpath),
            "sha256": sha256_file(fpath),
        }

    # Compute deterministic content-derived short release ID covering data + UI assets
    rel_h = hashlib.sha256()
    for fname, finfo in sorted(files_manifest.items()):
        rel_h.update(f"data/{fname}:{finfo['sha256']}\n".encode("utf-8"))
    ui_rels = ("index.html", "css/style.css", "js/app.js", "js/sprot_worker.js")
    for rel in ui_rels:
        fp = os.path.join(DOCS, rel)
        if os.path.isfile(fp):
            with open(fp, "r", encoding="utf-8") as fh:
                txt = fh.read()
            txt = re.sub(r"\?(?:r=[0-9a-f]{8}|t=[0-9]+)", "?r=__REL__", txt)
            txt = re.sub(r"(const DE_RELEASE_ID\s*=\s*['\"])[^'\"]*(['\"])", r"\1__REL__\2", txt)
            rel_h.update(f"ui/{rel}:{hashlib.sha256(txt.encode('utf-8')).hexdigest()}\n".encode("utf-8"))
    release_short_id = rel_h.hexdigest()[:8]
    release_id = f"{BUILD_DATE}-{release_short_id}"
    for rel in ("index.html", "js/app.js"):
        fp = os.path.join(DOCS, rel)
        if os.path.isfile(fp):
            with open(fp, "r", encoding="utf-8") as fh:
                orig = fh.read()
            upd = re.sub(r"\?(?:r=[0-9a-f]{8}|t=[0-9]+)", f"?r={release_short_id}", orig)
            if rel.endswith("app.js"):
                upd = re.sub(r"(const DE_RELEASE_ID\s*=\s*['\"])[^'\"]*(['\"])", rf"\g<1>{release_id}\2", upd)
            if upd != orig:
                with open(fp, "w", encoding="utf-8") as fh:
                    fh.write(upd)
    asset_sha256 = {}
    for rel in ui_rels:
        fp = os.path.join(DOCS, rel)
        if os.path.isfile(fp):
            asset_sha256[rel] = {"bytes": os.path.getsize(fp), "sha256": sha256_file(fp)}

    manifest = {
        "resource": "DarkEpi",
        "build_date": BUILD_DATE,
        "release_id": release_id,
        "release_short_id": release_short_id,
        "status": "Pre-alpha research build (not a clinical or safety certification tool)",
        "license": {"code": "MIT", "curated_data": "CC-BY 4.0"},
        "counts": {
            "epitope_source_pairs": len(eps),
            "distinct_peptide_sequences": len(pep_counts),
            "peptide_multiplicity": {str(k): v for k, v in mult_dist.items()},
            "shared_peptide_sequences": len(shared_peps),
            "shared_peptide_rows": shared_rows,
            "distinct_source_labels": len({e["gene"] for e in eps}),
            "expression_identifiers": len(profs),
            "expression_both_normal_and_tumor": n_both,
            "expression_normal_only": n_norm_only,
            "expression_tumor_only": n_tum_only,
            "expression_neither": n_neither,
            "evidence_tiers": dict(sorted(Counter(e["evidence"] for e in eps).items())),
            "screen_status": {
                "no_screen_flags": sum(1 for e in eps if e["safety"] == "Safe"),
                "tissue_or_mimicry_check": sum(1 for e in eps if e["safety"] == "Caution"),
                "flagged_avoid": sum(1 for e in eps if e["safety"] == "Avoid"),
            },
            "population_freq_not_estimated": n_not_est,
            "spectrum_mirror_panels": len(mirrors),
            "spectrum_mirror_distinct_sequences": len({m["pep"] for m in mirrors}),
            "spectrum_mirror_matching_catalog_sequences": len({m["pep"] for m in mirrors if m["pep"] in pep_counts}),
            "local_api_targets_subset": file_meta["targets.json"][2],
            "pandark_direct_links": n_direct_pd,
            "pandark_candidate_lists": n_cand_pd,
            "pandark_unmapped": n_none_pd,
        },
        "shared_expression_identifiers": EXPR_RELATIONS,
        "reclassification_summary_2026_12_17": {
            "previous_mass_spec_confirmed_11": {
                "Peptide detected": n_ms_exact,
                "Protein detected": n_ms_prot,
                "Downgraded to Ribosome profiling (parent ORF only)": n_ms_down,
            },
            "previous_ribo_seq_polysome_154": {
                "Ribosome profiling": n_ribo_keep,
                "Polysome association": n_poly_keep,
                "Downgraded to RNA detected (no Ribo-seq/polysome cited)": n_ribo_down,
            },
            "previous_internal_transcription_193": {
                "RNA detected": n_rna,
                "ORF predicted": n_orf_pred,
            },
        },
        "assets": asset_sha256,
        "files": files_manifest,
    }

    with open(os.path.join(DATA, "manifest.json"), "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2)
        f.write("\n")

    print(f"DarkEpi review fixes applied (release_id={release_id}):")
    print(f"  epitopes: {len(eps)} (unique IDs: {len(seen_ids)}, distinct peps: {len(pep_counts)})")
    print(f"  shared peptides: {len(shared_peps)} ({shared_rows} rows), mult={mult_dist}")
    print(f"  not estimated hprc_pct: {n_not_est}")
    print(f"  cleared mismatched mirror_id: {n_cleared_mirror}")
    print(f"  evidence tiers: {manifest['counts']['evidence_tiers']}")
    print(f"  expr profiles: {len(profs)} (both={n_both}, norm_only={n_norm_only}, tum_only={n_tum_only}, neither={n_neither})")
    print(f"  pandark links: direct={n_direct_pd}, candidates={n_cand_pd}, none={n_none_pd}")
    print(f"  sprot proteins: {sprot_n}")


if __name__ == "__main__":
    main()
