# `q2-eco-processes`

**Community assembly processes (βNTI / RC<sub>bray</sub>, NST) — a QIIME 2 plugin**

[![CI](https://github.com/LaBiOmicS/q2-eco-processes/actions/workflows/ci.yml/badge.svg)](https://github.com/LaBiOmicS/q2-eco-processes/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://github.com/LaBiOmicS/q2-eco-processes/blob/main/LICENSE)
[![QIIME 2](https://img.shields.io/badge/QIIME%202-2024.10%20%7C%202026.10-purple.svg)](https://qiime2.org)
[![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB.svg)](https://www.python.org)

**Website:** <https://labiomics.github.io/q2-eco-processes/>

QIIME 2 plugin to quantify the relative influence of **selection, dispersal and
drift** on microbial community assembly with the βNTI / RC<sub>bray</sub>
null-model framework of Stegen et al. (2012, 2013, 2015), and the
**normalized stochasticity ratio (NST)** of Ning et al. (2019).

Developed by **LaBiOmicS** — Laboratory of Bioinformatics and Omics Sciences, University of Mogi das Cruzes.

## What the validation shows

`validation/` compares every quantity with the R packages used in the
literature (picante, vegan, iCAMP, NST) on a real 16S rRNA dataset (QIIME 2
*Moving Pictures* tutorial) and reruns with `validation/run_all.sh`. Results
are in [`validation/RESULTS.md`](https://github.com/LaBiOmicS/q2-eco-processes/blob/main/validation/RESULTS.md).

Summary (999 randomisations):

| Quantity | R reference | Agreement |
|---|---|---|
| observed βMNTD, Bray-Curtis, Ruzicka | picante, vegan | identical (max diff ≤ 5 × 10⁻⁸, rounding of R's text output) |
| RC<sub>bray</sub> | `iCAMP::RC.pc` | r = 0.9995, same as between two Python runs |
| βNTI | `iCAMP::bNTIn.p` | single runs: same r across languages as within either (median 0.990); means of 8 runs: r = 0.9982 vs R, 0.9987 between two sets of plugin runs; mean difference −0.001 (95% CI −0.015 to 0.013), equivalent within ±0.05 |
| five-process classification | iCAMP | 96–97% of pairs identical (97.8% between two Python runs) |
| NST, ST, MST per group | `NST::tNST` | 30 runs each: all 95% CIs of the difference within ±0.009, equivalent within ±0.02 |
| zero null variance, ties, sparse tables | iCAMP | constructed edge cases agree (βNTI = 0 where the null has no variance) |

Null-model statistics are Monte Carlo estimates, so Python and R never give
identical numbers; the criterion is that Python-vs-R differences match
Python-vs-Python differences computed from the same number of runs, with
confidence intervals and equivalence tests on run-level means.

## 1. Installation

`q2-eco-processes` is tested in CI against **QIIME 2 2026.10** and the
**QIIME 2 amplicon 2024.10** distribution. Since 2026.4 the amplicon
plugins ship in the main QIIME 2 distribution.

```bash
# QIIME 2 2026.10
wget https://raw.githubusercontent.com/qiime2/distributions/refs/heads/dev/2026.10/qiime2/released/rachis-qiime2-linux-64-conda.yml
conda env create -n qiime2-2026.10 --file rachis-qiime2-linux-64-conda.yml
conda activate qiime2-2026.10
pip install --no-deps git+https://github.com/LaBiOmicS/q2-eco-processes.git
qiime dev refresh-cache
qiime eco-processes --help
```

For QIIME 2 amplicon 2024.10, use
`https://data.qiime2.org/distro/amplicon/qiime2-amplicon-2024.10-py310-linux-conda.yml`
as the environment file. Every runtime dependency of the plugin is part of
both distributions, hence `--no-deps`. Ready-made environment files that
include the plugin are in [environment-files/](https://github.com/LaBiOmicS/q2-eco-processes/tree/main/environment-files/).

For development:

```bash
git clone https://github.com/LaBiOmicS/q2-eco-processes.git
cd q2-eco-processes
conda env update -n qiime2-2026.10 --file environment.yml   # pytest, pytest-cov, flake8
pip install -e . --no-deps
pytest && flake8
```

## 2. What it computes

For every pair of samples:

* **βNTI**: standardised effect size of the abundance-weighted β mean nearest
  taxon distance (βMNTD) against a null model that shuffles taxa labels across
  the tips of the phylogeny (Stegen et al. 2012).
* **RC<sub>bray</sub>**: abundance-based Raup–Crick metric (Chase et al. 2011,
  as modified by Stegen et al. 2013), in [−1, 1]. The null model keeps the
  richness and read depth of each sample; features are drawn with probability
  proportional to their occurrence frequency and reads with probability
  proportional to regional abundance.

Each pair is then assigned to one process (Stegen et al. 2015):

| Process | Rule |
|---|---|
| Homogeneous selection | βNTI < −2 |
| Variable selection | βNTI > +2 |
| Dispersal limitation | \|βNTI\| ≤ 2 and RC<sub>bray</sub> > +0.95 |
| Homogenizing dispersal | \|βNTI\| ≤ 2 and RC<sub>bray</sub> < −0.95 |
| Drift (undominated) | \|βNTI\| ≤ 2 and \|RC<sub>bray</sub>\| ≤ 0.95 |

The summary reports the fraction of pairs in each process for all samples and,
optionally, for each group of a categorical metadata column (within-group pairs
only).

### 2.1 NST

`nst` computes the taxonomic normalized stochasticity ratio for each group of
samples, as `tNST` in the NST R package (default "PF" null model: feature
occurrence proportional to observed frequency, sample richness fixed, reads
assigned in proportion to regional abundance; this is the same null community
as the RC<sub>bray</sub> model). NST ranges from 0 to 1; Ning et al. use 0.5
as the boundary between more deterministic (< 0.5) and more stochastic
(> 0.5) assembly. ST and MST are reported as well. Dissimilarity: Ruzicka
(quantitative Jaccard, the NST default) or Bray-Curtis, abundance-weighted or
presence/absence.

## 3. Usage

### 3.1 Actions

| Action | Type | Output |
|---|---|---|
| `calculate-null-models` | method | `beta_nti`, `rc_bray` (`DistanceMatrix`) |
| `summarize-processes` | visualizer | process fractions, βNTI × RC<sub>bray</sub> plot, TSVs |
| `assembly-processes` | pipeline | the two above in one call |
| `phylogenetic-signal` | visualizer | Mantel correlogram of niche optima vs phylogenetic distance |
| `nst` | visualizer | NST, ST and MST per group, TSVs |

### 3.2 Typical workflow

```bash
# 1. Optional: drop very rare features (fewer features = less memory and time).
#    Filter before rarefying, so every sample keeps the same depth.
qiime feature-table filter-features \
  --i-table table.qza --p-min-frequency 10 --o-filtered-table table-flt.qza

# 2. Even sequencing depth (Bray-Curtis and the Raup-Crick null are depth-sensitive)
qiime feature-table rarefy \
  --i-table table-flt.qza --p-sampling-depth 10000 --o-rarefied-table table-rare.qza

# 3. Check the assumption behind betaNTI (phylogenetic signal in habitat preference)
qiime eco-processes phylogenetic-signal \
  --i-table table-rare.qza --i-tree rooted-tree.qza \
  --m-metadata-file metadata.tsv --m-metadata-column pH \
  --o-visualization phylo-signal.qzv

# 4. Null models + summary
qiime eco-processes assembly-processes \
  --i-table table-rare.qza --i-tree rooted-tree.qza \
  --m-metadata-file metadata.tsv --m-metadata-column treatment \
  --p-iterations 999 --p-n-jobs auto --p-random-seed 42 \
  --output-dir assembly/

# 5. Normalized stochasticity ratio per group (no tree needed)
qiime eco-processes nst \
  --i-table table-rare.qza \
  --m-metadata-file metadata.tsv --m-metadata-column treatment \
  --p-iterations 999 --p-n-jobs auto --p-random-seed 42 \
  --o-visualization nst.qzv
```

The table and tree must contain the same features (every table feature must be
a tip of the tree). The tree must be rooted and have branch lengths.

`summarize-processes` can be re-run on the saved matrices with other groupings
or thresholds without recomputing the null models.

## 4. Cautions

* **βNTI and RC<sub>bray</sub> are not dissimilarities.** They are stored as
  `DistanceMatrix` so they can be passed between actions, but they can be
  negative; do not use them for PCoA.
* **Pairs are not independent.** Process fractions are descriptive. Do not run
  tests that treat each pair as an independent observation.
* **"Drift" is a residual category.** It also collects weak selection, weak
  dispersal and mixtures of processes (Stegen et al. 2015).
* **βNTI assumes phylogenetic signal** in habitat preferences over short
  phylogenetic distances. Use `phylogenetic-signal` to check it for the
  measured variables.
* **Memory**: the cophenetic distance matrix is dense
  (n<sub>features</sub>² × 8 bytes; 15 000 features ≈ 1.8 GB) and each
  worker process holds a copy.
* **Regional pool**: all samples in the table define the species pool, and
  this choice can decide the result. In arctic soil, stream and lake samples
  (EMP study 1883), 68% of soil pairs were homogeneous selection with one pool
  for all habitats, but 7% with a pool of soils only. Run separate analyses if
  different habitats should have different pools, and report the pool used.

Results are reproducible for a given `--p-random-seed`, independently of
`--p-n-jobs`.

## 5. Not implemented

* NST: bootstrap confidence intervals and tests between groups
  (`nst.boot`/`nst.panova` in R), between-group NST, null models other than
  "PF", and phylogenetic NST (`pNST`).
* Separate regional pools per habitat (`meta.group` in R); see *Regional
  pool* above.

## 6. Documentation

| Document | Content |
|---|---|
| [CHANGELOG.md](https://github.com/LaBiOmicS/q2-eco-processes/blob/main/CHANGELOG.md) | Release notes |
| [validation/README.md](https://github.com/LaBiOmicS/q2-eco-processes/blob/main/validation/README.md) | How to reproduce the validation |
| [validation/RESULTS.md](https://github.com/LaBiOmicS/q2-eco-processes/blob/main/validation/RESULTS.md) | Full comparison with picante, vegan, iCAMP and NST |
| [CONTRIBUTING.md](https://github.com/LaBiOmicS/q2-eco-processes/blob/main/CONTRIBUTING.md) | Development setup and rules for changing the null models |

## 7. Citations

Cite the methods (`qiime eco-processes --citations` prints BibTeX):

1. Stegen JC, Lin X, Konopka AE, Fredrickson JK (2012). Stochastic and
   deterministic assembly processes in subsurface microbial communities.
   *ISME J* 6:1653–1664.
2. Stegen JC et al. (2013). Quantifying community assembly processes and
   identifying features that impose them. *ISME J* 7:2069–2079.
3. Stegen JC, Lin X, Fredrickson JK, Konopka AE (2015). Estimating and mapping
   ecological processes influencing microbial community assembly.
   *Front Microbiol* 6:370.
4. Chase JM et al. (2011). Using null models to disentangle variation in
   community dissimilarity from variation in α-diversity. *Ecosphere* 2:art24.
5. Ning D, Deng Y, Tiedje JM, Zhou J (2019). A general framework for
   quantitatively assessing ecological stochasticity. *PNAS*
   116:16892–16898 (if you use `nst`).

To cite the plugin itself, see [CITATION.cff](https://github.com/LaBiOmicS/q2-eco-processes/blob/main/CITATION.cff).

## 8. License

MIT ([LICENSE](https://github.com/LaBiOmicS/q2-eco-processes/blob/main/LICENSE)). Developed at LaBiOmicS — Laboratory of Bioinformatics and Omics Sciences, University of Mogi das Cruzes.
