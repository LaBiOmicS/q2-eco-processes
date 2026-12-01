"""Compare the Monte Carlo distribution of group NST in Python and R.

Usage: python nst_replicates.py <data_dir> <iterations> <n_seeds> <n_jobs>
Run nst_replicates.R first. Appends a section to <data_dir>/results.md.
"""
import sys

import numpy as np
import pandas as pd
from scipy import stats

from q2_eco_processes._nst import tnst

d, iters, ns, jobs = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), \
    int(sys.argv[4])
c = pd.read_csv(f'{d}/counts.tsv', sep='\t', index_col=0)
groups = pd.read_csv(f'{d}/groups.tsv', sep='\t', index_col=0).iloc[:, 0]
py = pd.concat([
    tnst(c.values, list(c.index), groups, iterations=iters, random_seed=s,
         n_jobs=jobs)['groups'].reset_index().assign(seed=s)
    for s in range(ns)])
r = pd.read_csv(f'{d}/r/nst_replicates.tsv', sep='\t')

DELTA = 0.02  # equivalence margin on the 0-1 scale of ST, NST and MST
lines = ['\n## 4. NST: Monte Carlo distribution over %d seeds\n' % ns,
         'Ruzicka, PF null model, %d iterations per run; Python seeds '
         '0-%d, R runs unseeded (parallel workers). Mean +- SD across runs. '
         'Difference: Python - R with Welch 95%% confidence interval over '
         'run-level values. TOST: two one-sided tests for equivalence '
         'within +-%.2f.\n' % (iters, ns - 1, DELTA),
         '| Group | index | Python | R | Python - R (95% CI) | TOST p |',
         '|---|---|---|---|---|---|']
for g in sorted(py['group'].unique()):
    for k in ('ST', 'NST', 'MST'):
        a = py.loc[py['group'] == g, k].values
        b = r.loc[r['group'] == g, k].values
        va, vb = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b)
        se = np.sqrt(va + vb)
        df = (va + vb) ** 2 / (va ** 2 / (len(a) - 1) +
                               vb ** 2 / (len(b) - 1))
        est = a.mean() - b.mean()
        h = stats.t.ppf(0.975, df) * se
        tost = max(stats.t.sf((est + DELTA) / se, df),
                   stats.t.cdf((est - DELTA) / se, df))
        lines.append('| %s | %s | %.4f +- %.4f | %.4f +- %.4f | '
                     '%.4f (%.4f to %.4f) | %.1e |'
                     % (g, k, a.mean(), a.std(ddof=1), b.mean(),
                        b.std(ddof=1), est, est - h, est + h, tost))
txt = '\n'.join(lines) + '\n'
open(f'{d}/results.md', 'a').write(txt)
print(txt)
