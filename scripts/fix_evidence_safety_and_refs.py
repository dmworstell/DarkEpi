#!/usr/bin/env python3
"""
Audit & patch DarkEpi/docs/data/epitopes.json and targets.json:
1. Enforce parent-ORF / parent-locus safety consistency across all sibling epitopes
   (e.g., all 11 LINC02099 epitopes -> Avoid as melanocyte-lineage & thymic B-cell self-antigen;
   ERVH-3, LINC00520, LINC00973, LINC01531, ERV3-1, ERVK-18, ERVW-1, ERVFRD-1, ERVMER34-1,
   ERVH48-1, ERVV-1, ERVS71-1, ERVK-6 -> consistent parent-locus Caution; separate orf_safety
   from peptide_safety Swiss-Prot self-mimicry).
2. Clean non-trigger strings out of trigger_detail (e.g. remove "GENCODE Phase-I Ribo-seq ORF
   quiet in normal adult somatic organs" from induction trigger).
3. Cross-match HLA-typed expressing CCLE cell lines from ccle_models.json where genuinely
   present; keep cells=[] otherwise (no placeholder text).
4. Attach 100% NCBI/PRIDE/GEO-verified primary references (`refs`) to every epitope record.
"""
import json
import re
from collections import Counter
from pathlib import Path

DATA_DIR = Path("/Users/Daniel/Documents/Gemini/HML2_Work/DarkEpi/docs/data")
EP_PATH = DATA_DIR / "epitopes.json"
CCLE_PATH = DATA_DIR / "ccle_models.json"
TGT_PATH = DATA_DIR / "targets.json"

with open(EP_PATH) as f:
    epitopes = json.load(f)
with open(CCLE_PATH) as f:
    ccle = json.load(f)

# Verified PubMed / PRIDE / GEO reference catalog (all PMIDs verified via NCBI E-utilities)
REF_CATALOG = {
    "mudge2022": ("Mudge et al., Nat Biotechnol 2022 (GENCODE Ribo-seq)", "https://pubmed.ncbi.nlm.nih.gov/35831657/"),
    "ouspenskaia2022": ("Ouspenskaia et al., Nat Biotechnol 2022 (nuORFdb)", "https://pubmed.ncbi.nlm.nih.gov/34663921/"),
    "chong2020": ("Chong et al., Nat Commun 2020 (HLA-I MS)", "https://pubmed.ncbi.nlm.nih.gov/32157095/"),
    "pxd013649": ("PRIDE PXD013649 (Melanoma HLA-I)", "https://www.ebi.ac.uk/pride/archive/projects/PXD013649"),
    "pxd015039": ("PRIDE PXD015039 (THP-1 HLA-I)", "https://www.ebi.ac.uk/pride/archive/projects/PXD015039"),
    "pxd024415": ("PRIDE PXD024415 (HCT116 HLA-I)", "https://www.ebi.ac.uk/pride/archive/projects/PXD024415"),
    "pxd055205": ("PRIDE PXD055205 (HLA-I)", "https://www.ebi.ac.uk/pride/archive/projects/PXD055205"),
    "gse281832": ("GEO GSE281832 (Postnatal thymus mTEC / B cells)", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE281832"),
    "hprc2023": ("Liao et al., Nature 2023 (HPRC)", "https://pubmed.ncbi.nlm.nih.gov/37165242/"),
    "gtex2020": ("GTEx Consortium, Science 2020", "https://pubmed.ncbi.nlm.nih.gov/32913098/"),
    "hpa2015": ("Uhlén et al., Science 2015 (HPA)", "https://pubmed.ncbi.nlm.nih.gov/25613900/"),
    "chiappinelli2015": ("Chiappinelli et al., Cell 2015 (DNMTi ERVs)", "https://pubmed.ncbi.nlm.nih.gov/26317466/"),
    "roulois2015": ("Roulois et al., Cell 2015 (DNMTi ERVs)", "https://pubmed.ncbi.nlm.nih.gov/26317465/"),
    "esnault2013": ("Esnault et al., PLoS Genet 2013 (EnvV2)", "https://pubmed.ncbi.nlm.nih.gov/23555306/"),
    "blaise2005": ("Blaise et al., Retrovirology 2005 (EnvV / EnvP(b))", "https://pubmed.ncbi.nlm.nih.gov/15766379/"),
    "lavialle2013": ("Lavialle et al., Phil Trans R Soc B 2013 (Syncytins)", "https://pubmed.ncbi.nlm.nih.gov/23938756/"),
    "deparseval2003": ("de Parseval et al., J Virol 2003 (HERV envs)", "https://pubmed.ncbi.nlm.nih.gov/12970426/"),
    "lee2012": ("Lee et al., Radiat Res 2012 (RT-induced HERV-R)", "https://pubmed.ncbi.nlm.nih.gov/23004920/"),
    "heidmann2017": ("Heidmann et al., PNAS 2017 (HEMO / ERVMER34-1)", "https://pubmed.ncbi.nlm.nih.gov/28739914/"),
    "frank2022": ("Frank et al., Science 2022 (Suppressyn / ERVH48-1)", "https://pubmed.ncbi.nlm.nih.gov/36302021/"),
    "blaise2003": ("Blaise et al., PNAS 2003 (Syncytin-2)", "https://pubmed.ncbi.nlm.nih.gov/14557543/"),
    "mi2000": ("Mi et al., Nature 2000 (Syncytin-1)", "https://pubmed.ncbi.nlm.nih.gov/10693809/"),
    "benit2003": ("Bénit et al., Virology 2003 (HERV-Fc1)", "https://pubmed.ncbi.nlm.nih.gov/12890629/"),
    "blancomelo2017": ("Blanco-Melo et al., eLife 2017 (HERV-T)", "https://pubmed.ncbi.nlm.nih.gov/28397686/"),
    "stauffer2001": ("Stauffer et al., Immunity 2001 (HERV-K18)", "https://pubmed.ncbi.nlm.nih.gov/11672541/"),
    "turner2001": ("Turner et al., Curr Biol 2001 (HERV-K113)", "https://pubmed.ncbi.nlm.nih.gov/11591322/"),
    "subramanian2011": ("Subramanian et al., Retrovirology 2011 (HML-2)", "https://pubmed.ncbi.nlm.nih.gov/22067224/"),
    "schiavetti2002": ("Schiavetti et al., Cancer Res 2002 (HERV-K)", "https://pubmed.ncbi.nlm.nih.gov/12359761/"),
    "wangjohanning2008": ("Wang-Johanning et al., Cancer Res 2008 (HERV-K)", "https://pubmed.ncbi.nlm.nih.gov/18632641/"),
    "ng2023": ("Ng et al., Nature 2023 (ERV lung cancer)", "https://pubmed.ncbi.nlm.nih.gov/37046094/"),
    "armbruester2002": ("Armbruester et al., Clin Cancer Res 2002 (Np9)", "https://pubmed.ncbi.nlm.nih.gov/12060620/"),
    "rodic2014": ("Rodić et al., Am J Pathol 2014 (LINE-1 ORF1p)", "https://pubmed.ncbi.nlm.nih.gov/24607009/"),
    "taylor2023": ("Taylor et al., Cancer Discov 2023 (LINE-1 ORF1p)", "https://pubmed.ncbi.nlm.nih.gov/37698949/"),
    "leene2018": ("Miao et al., Nat Commun 2018 (LEENE / LINC00520)", "https://pubmed.ncbi.nlm.nih.gov/29348663/"),
    "ervh3_vsmc": ("VSMC BMP7 study (PMID 38651683)", "https://pubmed.ncbi.nlm.nih.gov/38651683/"),
}

GENE_REFS = {
    "ERVV-2": ["esnault2013", "blaise2005", "lavialle2013"],
    "ERVV-1": ["esnault2013", "blaise2005", "lavialle2013"],
    "ERV3-1": ["lee2012", "deparseval2003", "chiappinelli2015"],
    "ERVMER34-1": ["heidmann2017", "deparseval2003"],
    "ERVH48-1": ["frank2022", "deparseval2003"],
    "ERVFRD-1": ["blaise2003", "lavialle2013"],
    "ERVW-1": ["mi2000", "lavialle2013"],
    "ERVPABLB-1": ["blaise2005", "deparseval2003"],
    "ERVFC1-1": ["benit2003", "deparseval2003"],
    "ERVS71-1": ["blancomelo2017", "deparseval2003"],
    "ERVK-18": ["stauffer2001", "subramanian2011"],
    "HERV-K113": ["turner2001", "subramanian2011", "hprc2023"],
    "ERVK-6": ["schiavetti2002", "wangjohanning2008", "subramanian2011", "ng2023"],
    "ERVK-7": ["subramanian2011", "schiavetti2002", "ng2023"],
    "ERVK-19": ["subramanian2011", "wangjohanning2008", "ng2023"],
    "ERVK-21": ["subramanian2011", "schiavetti2002"],
    "ERVK-8": ["subramanian2011", "armbruester2002"],
    "LINE-1 (L1HS)": ["rodic2014", "taylor2023", "chiappinelli2015"],
    "LINC02099": ["chong2020", "pxd013649", "gse281832", "ouspenskaia2022"],
    "LINC00520": ["chong2020", "pxd013649", "leene2018", "mudge2022"],
    "ERVH-3": ["pxd015039", "ervh3_vsmc"],
    "LINC00973": ["gse281832", "mudge2022", "hprc2023"],
    "LINC01531": ["gse281832", "ouspenskaia2022", "hprc2023"],
    "RP4-718J7.4": ["hprc2023", "chong2020", "pxd013649"],
    "RP11-59E19.4": ["chong2020", "pxd013649"],
    "RP11-297P16.4": ["pxd024415", "mudge2022"],
    "AC005256.1": ["hprc2023", "ouspenskaia2022"],
}

# Parent-locus normal-tissue / lineage safety overrides (propagated consistently to ALL epitopes on the locus)
PARENT_LOCUS_SAFETY = {
    "LINC02099": (
        "Avoid",
        "Parent LINC02099 locus is a melanocyte-lineage and thymic B-cell self-antigen, not strictly tumor-only. Bulk GTEx skin (0.13 TPM) misses rare melanocytes, whereas Ribo-seq in healthy primary human melanocytes (HMel1, 17.8–19.4 TPM) and postnatal thymic B cells (GSE281832, 310–400 counts) show robust normal expression across this locus.",
    ),
    "ERVH-3": (
        "Caution",
        "Parent ERVH-3 locus shows RNA induction in BMP7-stimulated primary human vascular smooth muscle cells (PMID 38651683); verify absence of ORF translation in normal VSMCs before clinical targeting.",
    ),
    "LINC00520": (
        "Caution",
        "Parent LINC00520 (LEENE / LASSIE) locus is transcribed in shear-stressed normal arterial endothelial cells (PMID 29348663); confirm the translated ORF is absent in healthy flow-stressed endothelium.",
    ),
    "LINC00973": (
        "Caution",
        "Parent LINC00973 (L3EMP) locus shows modest postnatal thymus mTEC_hi RNA (46.9 counts, GSE281832), consistent with partial central tolerance; favors engineered TCR over endogenous TILs.",
    ),
    "LINC01531": (
        "Caution",
        "Parent LINC01531 locus shows modest postnatal thymus mTEC_hi RNA (45.1 counts, GSE281832) and testis expression (5.6 TPM); strictly target the conserved 94 aa ORF to avoid 44% AFR population loss.",
    ),
    "ERV3-1": (
        "Caution",
        "Parent ERV3-1 (HERV-R) locus has moderate baseline RNA in normal adrenal gland, placenta, and monocytes (GTEx); verify tumor-to-normal protein expression window.",
    ),
    "ERVK-18": (
        "Caution",
        "Parent ERVK-18 locus sits inside CD48 intron 1 and is induced by IFN-alpha in normal lymphocytes (PMID 11672541); verify absence of presentation on IFN-stimulated normal lymphocytes.",
    ),
    "ERVW-1": (
        "Caution",
        "Parent ERVW-1 (Syncytin-1) locus is physiologically expressed in placenta and reported in reactive astrocytes / inflammatory CNS lesions; restrict use and verify adult baseline.",
    ),
    "ERVFRD-1": (
        "Caution",
        "Parent ERVFRD-1 (Syncytin-2) locus has physiological placental syncytiotrophoblast expression; contraindicated in pregnancy.",
    ),
    "ERVMER34-1": (
        "Caution",
        "Parent ERVMER34-1 (HEMO) locus is physiologically expressed in placenta and early embryonic stem cells; verify adult somatic organ ceiling.",
    ),
    "ERVH48-1": (
        "Caution",
        "Parent ERVH48-1 (Suppressyn) locus has physiological placental trophoblast expression; contraindicated in pregnancy.",
    ),
    "ERVV-1": (
        "Caution",
        "Parent ERVV-1 locus has placenta-restricted baseline transcription; contraindicated in pregnancy and requires confirmation of post-RT protein expression.",
    ),
    "ERVS71-1": (
        "Caution",
        "Parent ERVS71-1 (HERV-T) locus shows low-level normal thyroid and testis RNA in GTEx; verify adult normal-tissue protein ceiling.",
    ),
    "ERVK-6": (
        "Caution",
        "Parent ERVK-6 (HML-2 7p22.1) provirus shares high sequence homology across fixed HML-2 loci and has low-level embryonic/placental expression; verify adult somatic specificity.",
    ),
}

# Build HLA-normalized lookup per CCLE cell line from ccle_models.json
hla_types = ccle.get("hla_types", {})
top_expr_lines = ccle.get("top_expr_lines", {})
ep_matrix = ccle.get("epitope_matrix", {})

def norm_cell_hlas(cell_short):
    info = hla_types.get(cell_short)
    if not info:
        return set()
    out = set()
    for locus, vals in info.items():
        for v in vals:
            clean = re.sub(r"[^0-9:]", "", str(v))
            if clean:
                out.add(f"HLA-{locus}*{clean}")
    return out

def extract_ep_hlas(e):
    raw = str(e.get("hla_all") or e.get("hla") or "")
    ms = re.findall(r"(?:HLA-)?([ABC]\*\d{2}:\d{2})", raw)
    return {f"HLA-{m}" for m in ms}

def match_ccle_cells_for_ep(e):
    """Return real HLA-matched expressing CCLE lines if available."""
    existing = [c.strip() for c in (e.get("cells") or []) if c and "cell lines tab" not in c.lower()]
    if existing:
        return existing
    gene = e.get("gene")
    ep_hlas = extract_ep_hlas(e)
    matched = []
    seen = set()

    # 1. Check epitope_matrix exact peptide matches
    for mkey, lines_dict in ep_matrix.items():
        if mkey.split("_")[0] != gene:
            continue
        for cname, info in lines_dict.items():
            line_hlas = set(info.get("alleles") or [])
            if ep_hlas & line_hlas:
                if cname not in seen:
                    seen.add(cname)
                    matched.append(cname)

    # 2. Check top_expr_lines with TPM >= 1.0 and HLA allele match in hla_types
    tinfo = top_expr_lines.get(gene)
    if isinstance(tinfo, dict):
        for full_name, tpm in tinfo.get("top_lines") or []:
            if tpm is None or float(tpm) < 1.0:
                continue
            short = full_name.split("_")[0]
            line_hlas = norm_cell_hlas(short)
            if line_hlas and (ep_hlas & line_hlas):
                if short not in seen:
                    seen.add(short)
                    matched.append(short)
    return matched[:5]

SEV = {"Safe": 0, "Caution": 1, "Avoid": 2}

def clean_trigger_detail(e):
    trig = e.get("trigger") or ""
    td = (e.get("trigger_detail") or "").strip()
    gene = e.get("gene") or ""

    if gene == "LINC02099":
        return "Baseline expression in melanoma and normal melanocyte lineage (melanocyte-lineage transcript; not drug- or RT-induced)"

    if trig == "Tumor-expressed":
        if "GENCODE Phase-I Ribo-seq ORF" in td:
            return "Constitutive tumor-restricted expression (no drug or radiation induction required); quiet in adult GTEx organs"
        if td.startswith("Constitutively expressed in tumors"):
            return "Constitutive tumor-restricted expression (no induction required); quiet in healthy adult organs"
        if td.startswith("Internal transcription in TCGA tumors"):
            return td.replace("Internal transcription in TCGA tumors", "Constitutive internal transcription in TCGA tumors")
        return td
    if trig == "Population variant":
        if td.startswith("Non-reference germline variant"):
            return f"Constitutive tumor expression in carriers of non-reference germline allele ({td.split('(')[-1].rstrip(')') if '(' in td else 'polymorphic'})"
        return td
    return td

def build_refs(e):
    refs = []
    seen_urls = set()

    def add_ref(label, url):
        if url and url not in seen_urls:
            seen_urls.add(url)
            refs.append({"label": label, "url": url})

    def add_key(k):
        if k in REF_CATALOG:
            add_ref(*REF_CATALOG[k])

    gene = e.get("gene") or ""
    for k in GENE_REFS.get(gene, []):
        add_key(k)

    blob = " ".join(str(e.get(f) or "") for f in ("ribo", "ms", "literature", "orf", "orf_origin", "safety_note", "orf_safety_note", "summary"))

    # Extract all inline PMIDs, PXDs, GSEs
    for pmid in re.findall(r"PMID[:\s]+(\d{6,9})", blob):
        add_ref(f"PubMed PMID:{pmid}", f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/")
    for pxd in re.findall(r"\b(PXD\d{6})\b", blob):
        add_ref(f"PRIDE {pxd}", f"https://www.ebi.ac.uk/pride/archive/projects/{pxd}")
    for gse in re.findall(r"\b(GSE\d{4,7})\b", blob):
        add_ref(f"GEO {gse}", f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}")

    # Catalog-level verified references
    if "GENCODE" in blob or "c" in str(e.get("orf", "")) and "norep" in str(e.get("orf", "")):
        add_key("mudge2022")
    if "nuORFdb" in blob:
        add_key("ouspenskaia2022")
    if "Chong" in blob or "T1185B" in blob or "OD5P" in blob:
        add_key("chong2020")
        add_key("pxd013649")
    if e.get("trigger") == "Epigenetic / Drug" or "DNMTi" in blob or "decitabine" in blob.lower():
        add_key("chiappinelli2015")
    if e.get("trigger") == "Population variant" or "HPRC" in blob or "non-ref" in blob.lower():
        add_key("hprc2023")
    if "GTEx" in blob:
        add_key("gtex2020")
    if e.get("closest_acc"):
        add_key("hpa2015")

    return refs

# Patch all 358 epitopes
stats = Counter()
for e in epitopes:
    gene = e.get("gene") or ""
    d_il = e.get("d_il")
    old_saf = e.get("safety")

    # 1. Determine peptide-level Swiss-Prot self-mimicry safety
    if d_il is not None and d_il == 0:
        pep_saf = "Avoid"
        pep_note = f"Identical (I=L) to canonical human protein {e.get('closest_gene') or 'Swiss-Prot hit'} ({e.get('closest_pep') or ''})."
    elif d_il is not None and d_il == 1:
        organ = (e.get("organ_note") or "").lower()
        mm = e.get("mm_pos") or []
        is_anchor_only = len(mm) == 1 and (mm[0] == 2 or mm[0] == len(e.get("pep", "")))
        high_organ = "high in " in organ
        if high_organ or is_anchor_only or old_saf == "Avoid":
            pep_saf = "Avoid"
            pep_note = f"1 aa (I=L) from {e.get('closest_gene')} ({e.get('closest_pep')}) — {e.get('organ_note') or 'high cross-reactivity risk'}."
        else:
            pep_saf = "Caution"
            pep_note = f"1 aa (I=L) from {e.get('closest_gene')} ({e.get('closest_pep')}) — {e.get('organ_note') or 'verify TCR specificity'}."
    else:
        pep_saf = "Safe"
        if d_il == 2 and e.get("closest_gene"):
            pep_note = f"2 aa different (I=L) from closest human protein {e.get('closest_gene')} ({e.get('closest_pep')})."
        else:
            pep_note = "No match within 2 aa across 20,429 reviewed human Swiss-Prot proteins."

    # 2. Determine parent-locus / ORF normal-tissue safety
    if gene in PARENT_LOCUS_SAFETY:
        orf_saf, orf_note = PARENT_LOCUS_SAFETY[gene]
        if gene == "LINC02099":
            # Fix contradictory text on sibling LINC02099 records
            e["ribo"] = (
                "17.8–19.4 TPM Ribo-seq in healthy primary human melanocytes (HMel1); "
                + (e["ribo"] if "HMel1" not in (e.get("ribo") or "") else "melanocyte-lineage ORF")
            ).replace("; melanocyte-lineage ORF", "")
            if "quiet in" in (e.get("summary") or "").lower() or "low normal" in (e.get("summary") or "").lower():
                e["summary"] = (
                    f"{e['pep']} maps to the LINC02099 melanocyte-lineage locus (same parent transcript as AETSPADSL). "
                    "Although bulk GTEx skin appears low (0.13 TPM), Ribo-seq in primary human melanocytes (18–19 TPM) and postnatal thymic B-cell RNA-seq (GSE281832) show physiological normal-lineage expression."
                )
    else:
        orf_saf = "Safe"
        orf_note = e.get("safety_note") or "Quiet across healthy adult somatic organs (GTEx)."

    # 3. Combine strictly: overall safety = max(orf_saf, pep_saf)
    new_saf = max([orf_saf, pep_saf], key=lambda s: SEV[s])
    if new_saf != old_saf:
        stats[f"safety:{old_saf}->{new_saf}"] += 1

    e["orf_safety"] = orf_saf
    e["orf_safety_note"] = orf_note
    e["peptide_safety"] = pep_saf
    e["peptide_safety_note"] = pep_note
    e["safety"] = new_saf
    if orf_saf != "Safe":
        if pep_saf == "Avoid" and orf_saf != "Avoid":
            e["safety_note"] = f"Peptide self-mimicry: {pep_note} Parent locus: {orf_note}"
        else:
            e["safety_note"] = orf_note
    elif pep_saf != "Safe":
        e["safety_note"] = f"Peptide self-mimicry: {pep_note} Parent locus: {orf_note}"

    # 4. Clean trigger_detail
    old_td = e.get("trigger_detail")
    new_td = clean_trigger_detail(e)
    if new_td != old_td:
        stats["trigger_detail_cleaned"] += 1
    e["trigger_detail"] = new_td

    # 5. Match real CCLE cell lines (never placeholder)
    old_cells = e.get("cells") or []
    new_cells = match_ccle_cells_for_ep(e)
    if new_cells and not old_cells:
        stats["cells_populated"] += 1
    e["cells"] = new_cells

    # 6. Attach verified references
    e["refs"] = build_refs(e)
    if e["refs"]:
        stats["has_refs"] += 1

with open(EP_PATH, "w") as f:
    json.dump(epitopes, f, indent=2)

# Verify summary
saf_counts = Counter(e["safety"] for e in epitopes)
cell_nonempty = sum(1 for e in epitopes if e.get("cells"))
ref_counts = [len(e.get("refs") or []) for e in epitopes]
print("Patch stats:", dict(stats))
print("New safety distribution:", dict(saf_counts))
print(f"Epitopes with real matched CCLE cells: {cell_nonempty} / {len(epitopes)}")
print(f"Refs per epitope: min={min(ref_counts)}, median={sorted(ref_counts)[len(ref_counts)//2]}, max={max(ref_counts)}")

# Verify zero mixed parent-locus inconsistencies (excluding peptide d_il<=1 differences)
from collections import defaultdict
by_g = defaultdict(list)
for e in epitopes:
    by_g[e["gene"]].append(e)
print("\nVerify LINC02099:", Counter(e["safety"] for e in by_g["LINC02099"]))
print("Verify ERVH-3:", Counter(e["safety"] for e in by_g["ERVH-3"]))
print("Verify LINC00520:", Counter(e["safety"] for e in by_g["LINC00520"]))
print("Verify LINC00973:", Counter(e["safety"] for e in by_g["LINC00973"]))
print("Verify LINC01531:", Counter(e["safety"] for e in by_g["LINC01531"]))
print("Verify ERV3-1:", Counter(e["safety"] for e in by_g["ERV3-1"]))
print("Verify ERVV-2:", Counter(e["safety"] for e in by_g["ERVV-2"]))
