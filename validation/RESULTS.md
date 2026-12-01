# Validation against R

Data: QIIME 2 *Moving Pictures* tutorial, rarefied table (31 samples x 666 features, 1103 reads/sample), rooted tree; 465 sample pairs. Groups: body site.

Null-model iterations: 999 (Python and R). R: R version 4.5.3 (2026-03-11); picante 1.8.2; iCAMP 1.9.1; NST 3.1.10; vegan 2.7.5.

## 1. Observed (deterministic) quantities

| Quantity | R reference | max abs diff |
|---|---|---|
| betaMNTD (abundance-weighted) | `picante::comdistnt` | 6.11e-16 |
| Bray-Curtis | `vegan::vegdist` | 5.00e-16 |

## 2. betaNTI and RCbray (null models)

R: `iCAMP::bNTIn.p` (taxa shuffle) and `iCAMP::RC.pc` (abundance-based Raup-Crick, Stegen et al. 2013). "Py seed 1 vs Py seed 2" is the Monte Carlo baseline.

### betaNTI

| Comparison | Pearson r | mean abs diff | max abs diff | mean diff |
|---|---|---|---|---|
| Python vs R (iCAMP) | 0.98438 | 0.0991 | 0.5401 | +0.0136 |
| Python seed 2 vs R | 0.98937 | 0.0891 | 0.4043 | +0.0200 |
| Py seed 1 vs Py seed 2 (baseline) | 0.99399 | 0.0619 | 0.3354 | -0.0064 |

### RCbray

| Comparison | Pearson r | mean abs diff | max abs diff | mean diff |
|---|---|---|---|---|
| Python vs R (iCAMP) | 0.99945 | 0.0140 | 0.1071 | +0.0035 |
| Python seed 2 vs R | 0.99937 | 0.0152 | 0.1341 | -0.0017 |
| Py seed 1 vs Py seed 2 (baseline) | 0.99946 | 0.0144 | 0.1111 | +0.0053 |

### Five-process classification of the 465 pairs

| Comparison | identical class |
|---|---|
| Python vs R | 96.6% |
| Python seed 2 vs R | 97.0% |
| Py seed 1 vs Py seed 2 (baseline) | 97.8% |

Fraction of pairs per process (all pairs):

| Process | Python seed 1 | Python seed 2 | R |
|---|---|---|---|
| homogeneous_selection | 0.0% | 0.2% | 0.4% |
| variable_selection | 0.0% | 0.0% | 0.0% |
| dispersal_limitation | 38.5% | 38.7% | 38.5% |
| homogenizing_dispersal | 11.4% | 11.8% | 12.3% |
| drift | 50.1% | 49.2% | 48.8% |

Pairs classified differently by Python (seed 1) and R: 16. Distance of their Python value to the nearest threshold (|betaNTI| = 2 or |RC| = 0.95): median 0.012, max 0.195.

## 3. NST (Ning et al. 2019)

R: `NST::tNST(null.model = "PF", abundance.weighted = TRUE)`; regional pool = all samples; groups = body site.

### Ruzicka (quantitative Jaccard)

| Group | n pairs | ST Py1 | ST Py2 | ST R | NST Py1 | NST Py2 | NST R | MST Py1 | MST Py2 | MST R |
|---|---|---|---|---|---|---|---|---|---|---|
| gut | 28 | 0.6902 | 0.6862 | 0.6866 | 0.5311 | 0.5210 | 0.5231 | 0.5524 | 0.5520 | 0.5537 |
| left palm | 28 | 0.8583 | 0.8586 | 0.8583 | 0.6784 | 0.6889 | 0.6968 | 0.5302 | 0.5279 | 0.5274 |
| right palm | 15 | 0.8219 | 0.8206 | 0.8258 | 0.6598 | 0.6591 | 0.6746 | 0.4344 | 0.4337 | 0.4397 |
| tongue | 36 | 0.2556 | 0.2563 | 0.2556 | 0.2024 | 0.2041 | 0.2011 | 0.1860 | 0.1867 | 0.1861 |

Pair level (107 pairs): observed dissimilarity max abs diff = 4.95e-08; null mean dissimilarity G.ij Pearson r = 0.99856, max abs diff = 0.0094; ST.ij Pearson r = 0.99947.

### Bray-Curtis

| Group | n pairs | ST Py1 | ST Py2 | ST R | NST Py1 | NST Py2 | NST R | MST Py1 | MST Py2 | MST R |
|---|---|---|---|---|---|---|---|---|---|---|
| gut | 28 | 0.7149 | 0.7116 | 0.7172 | 0.5908 | 0.5919 | 0.5962 | 0.5545 | 0.5551 | 0.5603 |
| left palm | 28 | 0.8141 | 0.8137 | 0.8119 | 0.6728 | 0.6849 | 0.6890 | 0.5386 | 0.5363 | 0.5331 |
| right palm | 15 | 0.7920 | 0.7910 | 0.7874 | 0.6434 | 0.6281 | 0.6493 | 0.4300 | 0.4292 | 0.4265 |
| tongue | 36 | 0.2911 | 0.2917 | 0.2921 | 0.1930 | 0.1958 | 0.1941 | 0.1704 | 0.1710 | 0.1711 |

Pair level (107 pairs): observed dissimilarity max abs diff = 4.99e-08; null mean dissimilarity G.ij Pearson r = 0.99874, max abs diff = 0.0161; ST.ij Pearson r = 0.99931.


## 4. NST: Monte Carlo distribution over 30 seeds

Ruzicka, PF null model, 999 iterations per run; Python seeds 0-29, R runs unseeded (parallel workers). Mean +- SD across runs. Difference: Python - R with Welch 95% confidence interval over run-level values. TOST: two one-sided tests for equivalence within +-0.02.

| Group | index | Python | R | Python - R (95% CI) | TOST p |
|---|---|---|---|---|---|
| gut | ST | 0.6896 +- 0.0020 | 0.6904 +- 0.0019 | -0.0008 (-0.0018 to 0.0002) | 3.2e-43 |
| gut | NST | 0.5261 +- 0.0077 | 0.5248 +- 0.0072 | 0.0012 (-0.0026 to 0.0051) | 4.4e-14 |
| gut | MST | 0.5536 +- 0.0023 | 0.5544 +- 0.0018 | -0.0009 (-0.0019 to 0.0002) | 1.9e-40 |
| left palm | ST | 0.8571 +- 0.0013 | 0.8567 +- 0.0011 | 0.0004 (-0.0002 to 0.0010) | 3.3e-53 |
| left palm | NST | 0.6942 +- 0.0150 | 0.6930 +- 0.0142 | 0.0011 (-0.0064 to 0.0087) | 2.7e-06 |
| left palm | MST | 0.5269 +- 0.0023 | 0.5266 +- 0.0020 | 0.0003 (-0.0008 to 0.0014) | 5.1e-41 |
| right palm | ST | 0.8203 +- 0.0029 | 0.8208 +- 0.0022 | -0.0005 (-0.0018 to 0.0008) | 1.4e-35 |
| right palm | NST | 0.6628 +- 0.0083 | 0.6631 +- 0.0070 | -0.0003 (-0.0043 to 0.0037) | 2.8e-14 |
| right palm | MST | 0.4337 +- 0.0027 | 0.4340 +- 0.0022 | -0.0003 (-0.0015 to 0.0010) | 2.9e-37 |
| tongue | ST | 0.2550 +- 0.0022 | 0.2557 +- 0.0021 | -0.0007 (-0.0018 to 0.0005) | 6.6e-41 |
| tongue | NST | 0.2021 +- 0.0026 | 0.2030 +- 0.0022 | -0.0009 (-0.0022 to 0.0003) | 2.0e-37 |
| tongue | MST | 0.1857 +- 0.0017 | 0.1863 +- 0.0018 | -0.0006 (-0.0015 to 0.0003) | 3.9e-46 |

## 5. Run time (999 iterations, same machine)

| Implementation | Analysis | workers | seconds |
|---|---|---|---|
| Python | betaNTI + RCbray | 1 | 3.2 |
| Python | NST (Ruzicka) | 1 | 3.6 |
| Python | betaNTI + RCbray | 4 | 1.4 |
| Python | NST (Ruzicka) | 4 | 1.4 |
| R | betaNTI (iCAMP::bNTIn.p) | 4 | 80.4 |
| R | RCbray (iCAMP::RC.pc) | 4 | 6.2 |
| R | NST, jaccard (NST::tNST) | 4 | 6.8 |
| R | NST, bray (NST::tNST) | 4 | 6.3 |


## 6. betaNTI: repeated runs with matched baselines

999 iterations per run; 16 Python runs (seeds 100-115) and 8 R runs (`iCAMP::bNTIn.p`, unseeded parallel workers). "Python A" = seeds 100-107, "Python B" = seeds 108-115. Correlations of single runs: median (range) over all combinations.

| Statistic | Value |
|---|---|
| single runs, r, Python-Python (120) | 0.9905 (0.9747-0.9966) |
| single runs, r, R-R (28) | 0.9915 (0.9856-0.9956) |
| single runs, r, Python-R (128) | 0.9904 (0.9753-0.9963) |
| means of 8 runs, r (mean abs diff): Python A vs R | 0.9982 (0.0291) |
| means of 8 runs, r (mean abs diff): Python A vs Python B | 0.9987 (0.0248) |
| means of 8 runs, r (mean abs diff): Python B vs R | 0.9990 (0.0222) |
| Bland-Altman, R - Python A: bias (95% CI, bootstrap over runs) | -0.0010 (-0.0126 to 0.0104) |
| Bland-Altman limits of agreement: R vs Python A / Python B vs A | +-0.089 / +-0.076 |
| Bland-Altman slope of difference on mean (95% CI) | -0.012 (-0.039 to 0.014) |
| run-level mean betaNTI, Python A (mean +- SD over runs) | -0.4748 +- 0.0150 |
| run-level mean betaNTI, R (mean +- SD over runs) | -0.4759 +- 0.0097 |
| R - Python A, Welch 95% CI | -0.0010 (-0.0148 to 0.0128) |
| TOST, equivalence within +-0.05, p | 2.6e-06 |
