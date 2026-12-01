# Validation against R

Compares q2-eco-processes with picante, vegan, iCAMP and NST on the QIIME 2
*Moving Pictures* tutorial data. The latest report is in [RESULTS.md](RESULTS.md).

## Environments

```bash
# QIIME 2 with the plugin installed (pip install --no-deps -e .. from here)
micromamba env list | grep qiime2-2026.10

# R reference packages (separate environment, so QIIME 2 is not touched)
micromamba create -n r-eco-validation -c conda-forge r-base=4.5 r-picante \
  r-vegan r-ape r-bigmemory r-permute r-data.table r-minpack.lm r-ggplot2 \
  r-rcpp r-hmisc r-fs r-sass r-bslib r-rmarkdown r-htmlwidgets r-htmltable \
  r-dirichletreg compilers make
micromamba run -n r-eco-validation Rscript -e \
  'install.packages(c("iCAMP", "NST"), repos = "https://cloud.r-project.org")'
```

## Run

```bash
./run_all.sh 999 4   # iterations, workers; about 20 min on 4 cores
```

| Script | What it does |
|---|---|
| `fetch_data.sh` | downloads table, tree and metadata into `data/` |
| `export_data.py` | writes `counts.tsv`, `tree.nwk`, `groups.tsv` for R |
| `reference.R` | picante, vegan, iCAMP and NST reference values and run times |
| `compare.py` | Python vs R vs a second Python seed (sections 1–3) |
| `nst_replicates.*` | NST over 30 seeds in each language (section 4) |
| `benchmark.py` | Python run times (section 5) |
| `bnti_replicates.*` | βNTI over 8 runs in each language (section 6) |

R's parallel workers (`nworker > 1`) are not seeded, so R numbers change from
run to run; Python numbers are fixed by their seeds.
