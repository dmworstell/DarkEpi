# DarkEpi

**Interactive Web Server for Dark-Genome & Radiation-Triggered Epitope Safety, Pangenome Coverage, and Experimental Validation**

- **Live Web Server (GitHub Pages):** https://dmworstell.github.io/DarkEpi/ *(zero login, open access, runs live in browser)*
- **Sister Pangenome Database:** [PanDarkDB](https://dmworstell.github.io/PanDarkDB/) ([`dmworstell/PanDarkDB`](https://github.com/dmworstell/PanDarkDB))

## Core Interactive Capabilities

1. **Real-Time `I=L` Swiss-Prot TCR Off-Target & HPA Single-Cell Safety Screener (Web Worker):**
   - Screens any user-submitted peptide list (`8–14 aa`) or full ORF sequence (auto-tiled into 9-mers) against all **20,429 reviewed human UniProtKB/Swiss-Prot proteins (`11.4M` residues)** under Isoleucine = Leucine (`I=L`) equivalence using exact 3-mer/2-mer pigeonhole seeding (`d_IL = 0, 1, 2, >=3`).
   - Annotates every closest human self-match with **Human Protein Atlas single-cell RNA expression across 18,929 genes** (highlighting vital-organ risks such as hepatocyte `AGMO` `355 nTPM` on `LSRLPSIAF` and ubiquitous `NFKB2` on `FLLPIKPVL`).
2. **Curated Pan-Cancer, HPRC Aim (a) & Radiation-Triggered (`ERVV-2`) Target Atlas:**
   - Unifies constitutive pan-cancer leads (`RP11-297P16.4`, `LINC00520`, `ERVH-3`, `RP11-59E19.4`, `LINC00973`/`L3EMP`), HPRC non-reference Aim (a) leads (`RP4-718J7.4` `-7 bp` `120 aa`, `RP4-566L20.1` `102 aa`), fractionated-radiation-triggered `ERVV-2` (`HERV-V2`), GI/liver hits (`LINC01419`), and safety-excluded lineage benchmarks (`LINC02099`).
   - Integrates TCGA survival (`HR`, `p`) and immune/`HLA-A` integrity, GTEx v8, 345-sample Roadmap hESC/normal safety, postnatal human thymus `mTEC_hi` (`GSE281832`), and alias-checked literature safety gates.
3. **Live HPRC × HLA-I True Population Coverage Calculator:**
   - Computes reference-naive HLA coverage vs. true diploid HPRC-adjusted global and 5-superpopulation (`AFR`, `AMR`, `EAS`, `EUR`, `SAS`) patient eligibility across 12 major HLA-I alleles.
4. **Interactive Prosit 2020 HCD MS2 Spectral Mirror-Plot Viewer:**
   - Inspects observed Orbitrap HLA-I fragment spectra against Prosit 2020 HCD predictions (`VFLKFSRRF` `cos = 0.989`, `LSRLPSIAF` `cos = 0.963` vs. `INT1_HUMAN` `LRLAEALAF` `0.921`, `ERVH-3` `SRLPSLFLL` `z=2+` `0.987` & `z=1+` `0.983`).
5. **Wet-Lab CCLE Model & 4-Digit HLA-I Matcher:**
   - Matches target ORFs to TRON TCLP 2024 4-digit HLA-typed CCLE lines, NetMHCpan 4.1 EL Strong Binders, and direct AWS S3 RNA-seq Aim (a) genotypes (`HS294T` `42` `7D` reads vs. `WM983B` `HOM_REF`, `NOMO-1`, `HCT116`).

## Local Development & REST API

```bash
# 1. Serve the static GitHub Pages app locally
python3 -m http.server 8002 --directory docs

# 2. Run the optional Python REST API
python3 server/app.py --port 8020
curl -X POST http://127.0.0.1:8020/api/screen \
  -H "Content-Type: application/json" \
  -d '{"peptides":["VFLKFSRRF","KLDWAQEYV","LSRLPSIAF","FLLPIKPVL"]}'
```

## License

Code is released under the MIT License; curated benchmark tables are released under CC-BY 4.0.
