# DarkEpi

**Dark-Genome Epitope Finder, Safety Screener, and Cell-Line Matcher**

Live site: https://dmworstell.github.io/DarkEpi/
Sister variation database: https://dmworstell.github.io/PanDarkDB/

## What DarkEpi Does

- **Find Epitopes:** Browse 137 cancer-expressed, radiation-induced (`ERVV-2` and GBM-RT dark matter), epigenetic-primed, and population-variable (HPRC non-reference) HLA-I epitopes by cancer type, induction trigger, HLA allele, or evidence level, with ready CCLE cell-line models, Prosit MS2 spectra inside the detail sheet, and normal-tissue safety flags.
- **Screen a Sequence:** Check candidate peptides or full dark-ORF sequences locally in your browser against 20,429 reviewed human Swiss-Prot proteins (accounting for leucine/isoleucine equivalence) paired with Human Protein Atlas single-cell organ expression (18,929 genes).
- **Cell Lines & Population Coverage:** Match targets to 4-digit HLA-typed CCLE cell lines (including verified non-reference variant carriers) and estimate patient eligibility across ancestries combining diploid ORF frequency with HLA-I prevalence.

## Local REST API

```bash
python3 server/app.py --port 8020
curl -X POST http://127.0.0.1:8020/api/screen \
  -H "Content-Type: application/json" \
  -d '{"peptides":["VFLKFSRRF","KLDWAQEYV","LSRLPSIAF"]}'
```

## Custom Logo

Drop a custom SVG or PNG mark at `docs/img/logo.svg` and uncomment the `<img>` line inside `.wordmark` in `docs/index.html`.

## License

Code: MIT · Data: CC-BY 4.0 · Coffin Lab, Tufts University.
