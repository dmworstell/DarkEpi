# DarkEpi

**Dark-Genome Epitope Finder, Proteome Screener, and Cell-Line Matcher**

- **Live site:** https://dmworstell.github.io/DarkEpi/
- **Sister variation database:** https://dmworstell.github.io/PanDarkDB/
- **Current release build:** `2026-12-18` (pre-alpha research build; see [`docs/data/manifest.json`](docs/data/manifest.json) for SHA-256 checksums, record units, and counts).

> **Research-use notice:** Automated proteome-distance and normal-tissue checks are computational prioritization screens, not clinical safety certifications or validation of immunogenicity. "No screen flags" indicates only that a peptide passed the documented Swiss-Prot (`d_IL >= 2`) and GTEx/curated-lineage thresholds in this screen.

## Catalog Summary (Build 2026-12-18)

- **358 peptide-source pairs** across **342 distinct peptide sequences** (`333` sequences have one source label, `4` have two, `3` have three, and `2` have four; `9` shared sequences span `25` rows). Each pair carries a stable unique record identifier (`<peptide>__<source>`) used in deep links (`#find?id=...`), the panel shortlist (`sel=...`), and exports. Legacy `#find?pep=...` links resolve directly when unique and open a source disambiguation picker when shared.
- **87 distinct source labels** mapped to **85 expression identifiers** (`83` with both GTEx normal and TCGA tumor profiles, `0` normal-only, `0` tumor-only, and `2` with neither profile attached: non-reference `HERV-K113` and multi-locus `LINE-1 (L1HS)`). Unavailable measurements are shown distinctly from `0 TPM`. Two shared identifiers are explicitly annotated:
  - `ENSG00000227706`: `ERVH-3` and `AL713998.1` share identical GRCh38 coordinates (`chr6:67,883,060-67,883,449`, `-`) and represent the same locus/alias.
  - `ENSG00000230426`: `ERVMER61-1` (`chr1:187,641,226-187,643,860`, `+`) and `LINC01036` (`chr1:187,480,505-187,480,570`, `+`) lie roughly 160 kb apart inside the same host-gene annotation and are not the same locus.
- **Highest reported evidence tier** (peptide, protein, ORF/translation, and RNA observations are stored and displayed separately on each record):
  - `Peptide detected`: **4** (exact peptide sequence named in the cited MS material, preserving source caveats; no new spectral validation performed here).
  - `Protein detected`: **2** (parent microprotein `L3EMP` reported at `LINC00973`; neither peptide sequence directly named in MS).
  - `Ribosome profiling`: **144** (`140` previously labeled `Ribo-seq / polysome` plus `5` reclassified from parent-only MS rows where a different peptide from the same ORF was reported, minus `SPPPSPSGL__AC005256.1` after reassignment to Aim (a1) 91 aa ATG, which had 0 RPFs in HCT116_CHX+ Ribo-seq).
  - `Polysome association`: **10** (distinguished from ribosome profiling where the source specifies polysome association).
  - `RNA detected`: **177** (quantitative GTEx/TCGA RNA profile attached; predicted or unconfirmed ORF without Ribo-seq or MS documented on the row).
  - `ORF predicted`: **21** (`19` rows with neither GTEx nor TCGA profile attached, plus `2` DNA-predicted HPRC-only `RP4-566L20.1` ORFs).
- **Spectrum mirror panels (`prosit_mirrors.json`):** `6` panels representing `5` distinct sequences (`3` matching catalog rows: `VFLKFSRRF`, `LSRLPSIAF`, and `SRLPSLFLL` at `z=2+` and `z=1+`; plus `1` canonical runner-up `LRLAEALAF` on the same scan `sc=47981` as `LSRLPSIAF`, and `1` control `YQADIERMY`). A text or cosine match alone does not validate a spectrum.
- **Population-frequency missingness:** `136` records (`78` GRCh38 predicted ORFs, `56` GENCODE Phase-I Ribo-seq catalog entries, and `2` unresolved `LINC00520` 48 aa MS-verified ORF rows [`VFLKFSRRF__LINC00520`, `KLDWAQEYV__LINC00520`] whose historical unverified `100%` values are retained in `*_unverified_legacy` fields and withheld from numeric calculations) have no verified HPRC denominator and are stored as `null` (`Not estimated`) across UI, sorting, comparisons, coverage presets, and exports rather than defaulted to `100%`. The two distinct `LINC00520` 85 aa `c14norep56` rows (`FLLPIKPVL`, `LSRLPSIAF`) remain `100%` (`462/462`).
- **Overall screen status vs. GTEx missingness:** `18` rows have overall `Unmeasured` status (no GTEx profile and `d_IL >= 2`), while `19` rows total lack a GTEx profile (`gtex_screen_status = unmeasured_no_gtex`); the 19th row (`TPRHIIVRF__LINE-1_L1HS`) carries overall `Caution` for `d_IL = 1` peptide mimicry (`L1TD1`) and parent `orf_safety = Unmeasured`. Parent `orf_safety` and `peptide_safety` are scored independently and exported alongside overall `screen_status`.
- **Source-locus and HLA-I frequencies:** `hla_pop_freqs.json` reports observed 2-field HLA-I carrier frequencies (fraction of unrelated diploid individuals carrying at least one unambiguous copy; slash-ambiguous calls excluded and counted separately) and allele frequencies (`allele_freqs`, fraction of unambiguous typed chromosomes) across 21 HLA-I alleles referenced in the catalog. All figures are computed directly from the bundled 1000 Genomes Phase 3 HLA typing table (`data_sources/20181129_HLA_types_full_1000_Genomes_Project_panel.txt`, Abi-Rached et al., *PLOS ONE* 2018, DOI:10.1371/journal.pone.0206512), restricted to the 2,504 unrelated individuals (`data_sources/integrated_call_samples_v3.20130502.ALL.panel`: AFR=661, AMR=347, EAS=504, EUR=503, SAS=489). The interface displays HPRC source-locus frequencies and selected HLA-I carrier frequencies side by side per superpopulation because they come from separate cohorts and alleles at the same HLA locus are not independent.

## Provenance, Source Versions, and Selection Basis

- **Proteome screening:** `20,429` reviewed human proteins from UniProtKB/Swiss-Prot (`sprot_human.min.gz`), screened locally with `I=L` equivalence.
- **Normal-tissue single-cell expression:** `18,929` genes from the Human Protein Atlas (`hpa_vital_lookup.json.gz`).
- **Bulk expression:** GENCODE v50 and stitched RepeatMasker `recount3` coverage TPM (unstranded) across `54` GTEx v8 tissues and `33` TCGA Pan-Cancer cohorts, Burn et al. 2022 (*PLOS Biology*) locus-specific HML-2 Telescope TPM (`n = 13,812`, `53` GTEx v8 tissues) retained for `ERVK-6/7/18/19`, and GENCODE v26/v39 fallback for `PCAT7`, `LINC00707`, and `LINC02119`.
- **Binding predictions & MS references:** NetMHCpan 4.1 EL %Rank; PRIDE `PXD015039` (THP-1 HLA-I), `PXD013649` / Chong et al. 2020 (melanoma HLA-I), OD5P melanoma immunopeptidomics, GENCODE Phase-I Ribo-seq (Mudge et al. 2022), nuORFdb (Ouspenskaia et al. 2022), and HPRC Release 2-3 pangenome haplotypes.
- **Cell lines:** CCLE / DepMap 4-digit HLA-I genotypes and verified non-reference variant carrier annotations (`ccle_models.json`).
- **Cross-linking to PanDarkDB:** Direct `#browse?uid=...` links are emitted only when an unambiguous 1:1 mapping exists (`350` rows); shared/ambiguous mappings (such as `ERVMER61-1`) display candidate locus links (`3` rows), and multi-locus family records (`5` rows, `LINE-1 (L1HS)`) fall back to search (`0` unmapped).

## Local REST API

```bash
python3 server/app.py --port 8020
curl http://127.0.0.1:8020/api/health      # checks manifest.json SHA-256 & counts
curl http://127.0.0.1:8020/api/manifest    # dated build manifest
curl http://127.0.0.1:8020/api/epitopes    # all 358 browser peptide-source rows
curl http://127.0.0.1:8020/api/targets     # 12 curated parent target records only
curl -X POST http://127.0.0.1:8020/api/screen \
  -H "Content-Type: application/json" \
  -d '{"peptides":["VFLKFSRRF","KLDWAQEYV","LSRLPSIAF"]}'
```

Note: `/api/targets` returns the legacy **12-parent curated subset**; use `/api/epitopes` to retrieve all **358** peptide-source rows shown in the browser.

## Reproducibility & Tests

```bash
python3 scripts/apply_review_fixes.py
node --check docs/js/app.js
python3 -m unittest discover -s tests -v
```

## License & Data Permissions

Code: MIT. Curated DarkEpi summary tables: CC-BY 4.0. Upstream public datasets (UniProtKB/Swiss-Prot, Human Protein Atlas, GTEx open-access summary TPM, TCGA/recount3 open-access summary TPM, PRIDE, 1000 Genomes Phase 3 / IGSR (Abi-Rached et al. 2018), IEDB, GENCODE, CCLE/DepMap, HPRC) remain subject to their respective upstream terms; no controlled-access individual-level BAM/FASTQ data are hosted here. Coffin Lab, Tufts University.
