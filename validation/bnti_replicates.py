"""Test for systematic betaNTI differences between Python and R.

Usage: python bnti_replicates.py <data_dir> <iterations> <n_runs> <n_jobs>
Run bnti_replicates.R first (n_runs R runs). Appends a section to
<data_dir>/results.md.

The plugin is run 2 * n_runs times (seeds 100, 101, ...), so that the mean
of n_runs Python runs can be compared both with the mean of the n_runs R
runs and with the mean of n_runs further Python runs: every comparison has
a baseline with the same number of runs.

Monte Carlo errors are shared by all pairs of one run (same null
realisations), so pairs are not independent. Inference therefore uses runs
as units: Welch confidence interval and TOST on run-level means, and
bootstrap over runs for the Bland-Altman bias and slope.
"""
import glob
import itertools
import sys

import numpy as np
import pandas as pd
import qiime2
import skbio
from scipy import stats

from q2_eco_processes._engine import null_model_matrices
from q2_eco_processes._util import cophenetic_matrix

DELTA = 0.05   # equivalence margin for the mean betaNTI, betaNTI units
NBOOT = 2000

d, iters, nr, jobs = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), \
    int(sys.argv[4])
c = pd.read_csv(f'{d}/counts.tsv', sep='\t', index_col=0)
ids = list(c.index)
D = cophenetic_matrix(
    qiime2.Artifact.load(f'{d}/rooted-tree.qza').view(skbio.TreeNode),
    list(c.columns))
iu = np.triu_indices(len(ids), 1)
seeds = list(range(100, 100 + 2 * nr))
py_all = np.array([null_model_matrices(c.values, D, iters, random_seed=s,
                                       n_jobs=jobs)[0][iu] for s in seeds])
py, py2 = py_all[:nr], py_all[nr:]
files = sorted(glob.glob(f'{d}/r/bnti_reps/run*.tsv'))
r = np.array([pd.read_csv(f, sep='\t', index_col=0).loc[ids, ids].values[iu]
              for f in files])
rng = np.random.default_rng(20261130)


def cor(a, b):
    return np.corrcoef(a, b)[0, 1]


def mad(a, b):
    return np.abs(a - b).mean()


def med_range(v):
    v = np.asarray(v)
    return '%.4f (%.4f-%.4f)' % (np.median(v), v.min(), v.max())


def ba(x, y):
    dd = y.mean(0) - x.mean(0)
    avg = (x.mean(0) + y.mean(0)) / 2
    return dd.mean(), 1.96 * dd.std(ddof=1), np.polyfit(avg, dd, 1)[0]


def ba_ci(x, y):
    b = np.array([ba(x[rng.integers(0, len(x), len(x))],
                     y[rng.integers(0, len(y), len(y))])
                  for _ in range(NBOOT)])
    return np.percentile(b, [2.5, 97.5], axis=0)


pp = [cor(a, b) for a, b in itertools.combinations(py_all, 2)]
rr = [cor(a, b) for a, b in itertools.combinations(r, 2)]
pr = [cor(a, b) for a in py_all for b in r]
b_pr, b_pp = ba(py, r), ba(py, py2)
ci_pr = ba_ci(py, r)
mp, mr = py.mean(1), r.mean(1)
vp, vr = mp.var(ddof=1) / len(mp), mr.var(ddof=1) / len(mr)
se = np.sqrt(vp + vr)
df = (vp + vr) ** 2 / (vp ** 2 / (len(mp) - 1) + vr ** 2 / (len(mr) - 1))
est = mr.mean() - mp.mean()
h = stats.t.ppf(0.975, df) * se
tost = max(stats.t.sf((est + DELTA) / se, df),
           stats.t.cdf((est - DELTA) / se, df))

lines = [
    '\n## 6. betaNTI: repeated runs with matched baselines\n',
    '%d iterations per run; %d Python runs (seeds %d-%d) and %d R runs '
    '(`iCAMP::bNTIn.p`, unseeded parallel workers). "Python A" = seeds '
    '%d-%d, "Python B" = seeds %d-%d. Correlations of single runs: median '
    '(range) over all combinations.\n'
    % (iters, len(seeds), seeds[0], seeds[-1], len(r), seeds[0],
       seeds[nr - 1], seeds[nr], seeds[-1]),
    '| Statistic | Value |', '|---|---|',
    '| single runs, r, Python-Python (%d) | %s |' % (len(pp), med_range(pp)),
    '| single runs, r, R-R (%d) | %s |' % (len(rr), med_range(rr)),
    '| single runs, r, Python-R (%d) | %s |' % (len(pr), med_range(pr)),
    '| means of %d runs, r (mean abs diff): Python A vs R | %.4f (%.4f) |'
    % (nr, cor(py.mean(0), r.mean(0)), mad(py.mean(0), r.mean(0))),
    '| means of %d runs, r (mean abs diff): Python A vs Python B | '
    '%.4f (%.4f) |' % (nr, cor(py.mean(0), py2.mean(0)),
                       mad(py.mean(0), py2.mean(0))),
    '| means of %d runs, r (mean abs diff): Python B vs R | %.4f (%.4f) |'
    % (nr, cor(py2.mean(0), r.mean(0)), mad(py2.mean(0), r.mean(0))),
    '| Bland-Altman, R - Python A: bias (95%% CI, bootstrap over runs) | '
    '%.4f (%.4f to %.4f) |' % (b_pr[0], ci_pr[0, 0], ci_pr[1, 0]),
    '| Bland-Altman limits of agreement: R vs Python A / Python B vs A | '
    '+-%.3f / +-%.3f |' % (b_pr[1], b_pp[1]),
    '| Bland-Altman slope of difference on mean (95%% CI) | '
    '%.3f (%.3f to %.3f) |' % (b_pr[2], ci_pr[0, 2], ci_pr[1, 2]),
    '| run-level mean betaNTI, Python A (mean +- SD over runs) | '
    '%.4f +- %.4f |' % (mp.mean(), mp.std(ddof=1)),
    '| run-level mean betaNTI, R (mean +- SD over runs) | %.4f +- %.4f |'
    % (mr.mean(), mr.std(ddof=1)),
    '| R - Python A, Welch 95%% CI | %.4f (%.4f to %.4f) |'
    % (est, est - h, est + h),
    '| TOST, equivalence within +-%.2f, p | %.1e |' % (DELTA, tost),
]
txt = '\n'.join(lines) + '\n'
open(f'{d}/results.md', 'a').write(txt)
print(txt)
