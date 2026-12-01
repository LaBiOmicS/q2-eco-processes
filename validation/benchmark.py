"""Wall-clock time of the null models on the validation data.

Usage: python benchmark.py <data_dir> <iterations>
"""
import sys
import time

import numpy as np
import pandas as pd
import qiime2
import skbio

from q2_eco_processes._engine import null_model_matrices
from q2_eco_processes._nst import tnst
from q2_eco_processes._util import cophenetic_matrix

d, iters = sys.argv[1], int(sys.argv[2])
c = pd.read_csv(f'{d}/counts.tsv', sep='\t', index_col=0)
tree = qiime2.Artifact.load(f'{d}/rooted-tree.qza').view(skbio.TreeNode)
D = cophenetic_matrix(tree, list(c.columns))
groups = pd.read_csv(f'{d}/groups.tsv', sep='\t', index_col=0).iloc[:, 0]
rows = []
for jobs in (1, 4):
    t = time.perf_counter()
    null_model_matrices(c.values, D, iters, random_seed=0, n_jobs=jobs)
    rows.append(('betaNTI + RCbray', jobs, time.perf_counter() - t))
    t = time.perf_counter()
    tnst(c.values, list(c.index), groups, iterations=iters, n_jobs=jobs)
    rows.append(('NST (Ruzicka)', jobs, time.perf_counter() - t))
r = pd.read_csv(f'{d}/r/timing.tsv', sep='\t')
nw = sys.argv[3] if len(sys.argv) > 3 else '?'
txt = ('\n## 5. Run time (%d iterations, same machine)\n\n'
       '| Implementation | Analysis | workers | seconds |\n|---|---|---|---|\n'
       % iters +
       '\n'.join('| Python | %s | %d | %.1f |' % x for x in rows) + '\n' +
       '\n'.join('| R | %s | %s | %.1f |' % (a, nw, s)
                  for a, s in zip(r['analysis'], r['seconds'])) + '\n')
open(f'{d}/results.md', 'a').write(txt)
print(txt)
