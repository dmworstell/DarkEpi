# DarkEpi

**Dark-Genome Epitope Finder, Safety Screener, and Cell-Line Matcher**

Live site: https://dmworstell.github.io/DarkEpi/
Sister variation database: https://dmworstell.github.io/PanDarkDB/

## What DarkEpi Does

- **Find Epitopes:** Browse **358** safety-audited HLA-I epitopes across non-canonical ORFs, HERVs, LINE-1, and TE-chimeric junctions — spanning mass-spec confirmed targets (`11`), Ribo-seq/polysome translated ORFs (`154`), and lower-evidence internally transcribed predicted ORFs (`193`, including `HERV-K113`, `ERVV-1/2`, `ERVK-6/7/18/19`, `ERVMER34-1`, `ERV3-1`, `ERVFRD-1`, `ERVW-1`, `ERVH48-1`, `LINE-1`, and 37 pan-cancer transcribed lncRNAs without Ribo-seq yet). Filter by cancer/tissue, induction trigger (`Tumor-expressed`, `Radiation-induced`, `Epigenetic / Drug`, `Population variant`), HLA allele, evidence level, or HERV/TE subset.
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
