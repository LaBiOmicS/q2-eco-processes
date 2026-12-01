# Changelog

All notable changes to `q2-eco-processes` are documented in this file. The
project follows the QIIME 2 calendar versioning (`YYYY.MM.patch`).

## [Unreleased]

## [2026.12.1] — 2026-12-01

First public release. Tested with QIIME 2 2026.10 and QIIME 2 amplicon
2024.10.

### Actions
- `calculate-null-models`: βNTI and RC<sub>bray</sub> as `DistanceMatrix`
  artifacts, with the null models of Stegen et al. (2012, 2013); the
  Raup–Crick null community keeps each sample's richness and read depth.
- `summarize-processes`: fractions of homogeneous and heterogeneous
  selection, dispersal limitation, homogenizing dispersal and drift, per
  group, as TSVs inside the visualization.
- `phylogenetic-signal`: Mantel correlogram by phylogenetic distance class,
  with Holm correction.
- `assembly-processes`: pipeline running the three actions above.
- `nst`: normalized stochasticity ratio, ST and MST per group, equivalent to
  `NST::tNST` with the "PF" null model (Ning et al. 2019).

### Behaviour
- The unit of analysis is the sample pair.
- `--p-random-seed`: results are identical for any `--p-n-jobs`.
- Memory is O(n²) whatever the number of iterations.
- Inputs are checked strictly: a table feature missing from the tree, an
  empty sample or non-integer counts stop the run with an error. A
  zero-variance null distribution is reported with a warning.
- Visualizations work offline.

### Validation
- `validation/` compares every quantity with picante, vegan, iCAMP and NST
  on the QIIME 2 *Moving Pictures* data (`validation/RESULTS.md`);
  `validation/fetch_data.sh` checks the SHA-256 checksums of the inputs.

### Distribution
- Installed from GitHub (`pip install --no-deps git+...`) or with the files
  in `environment-files/` (QIIME 2 Library format); `recipe/` builds a
  conda package from the release tag.
- CI: flake8 plus the test suite in the QIIME 2 2024.10 and 2026.10
  distributions, with coverage and a wheel-contents check.
