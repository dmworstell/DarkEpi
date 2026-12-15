# DarkEpi

**Dark-Genome and Radiation-Triggered Epitope Safety, Pangenome Coverage, and Validation Server**

Live server: https://dmworstell.github.io/DarkEpi/
Sister variation database: https://dmworstell.github.io/PanDarkDB/

## Capabilities (v1.0)

- **Live `I=L` Swiss-Prot + HPA Screener (in-browser Web Worker):** Exact pigeonhole Hamming scan (`d_IL = 0, 1, 2`) against all **20,429 reviewed human Swiss-Prot proteins** treating Isoleucine and Leucine identically, annotated with **18,929-gene Human Protein Atlas single-cell vital-organ expression**.
- **Curated Target Atlas:** Constitutive pan-cancer, HPRC non-reference, radiation-triggered (`ERVV-2` / GBM-RT), GI/liver, and lineage-excluded control targets with TCGA survival/immune metrics, normal ceilings, and alias-audited literature.
- **HPRC × HLA-I Population Coverage & CCLE Matcher:** Diploid HPRC ORF frequency × Hardy-Weinberg HLA-I coverage across 5 superpopulations, paired with 4-digit HLA-typed CCLE cell-line matches.
- **Prosit 2020 HCD MS2 Mirror Plots:** Interactive Orbitrap observed vs. Prosit HCD spectral comparisons.

## Local REST API

```bash
python3 server/app.py --port 8020
curl -X POST http://127.0.0.1:8020/api/screen \
  -H "Content-Type: application/json" \
  -d '{"peptides":["VFLKFSRRF","KLDWAQEYV","LSRLPSIAF","FLLPIKPVL"]}'
```

## Custom Logo

Drop a custom SVG or PNG mark at `docs/img/logo.svg` and uncomment the `<img>` line inside `.wordmark` in `docs/index.html`.

## License

Code: MIT · Data: CC-BY 4.0 · Coffin Lab, Tufts University.
