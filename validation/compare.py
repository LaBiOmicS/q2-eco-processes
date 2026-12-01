"""Compare q2-eco-processes against the R reference implementations.

Usage: python compare.py <data_dir> <iterations> <n_jobs>

Run ``reference.R`` first. The script writes ``<data_dir>/results.md`` and
prints it.

Null-model statistics are Monte Carlo estimates, so Python and R cannot give
identical numbers (different random number generators). The yardstick for
"agreement" is the spread between two Python runs with different seeds:
if Python-vs-R differences are of the same size as Python-vs-Python
differences, the two implementations estimate the same quantity.
"""
import sys

import biom
import numpy as np
import pandas as pd
import qiime2
import skbio

from q2_eco_processes._engine import (beta_mntd, bray_curtis, classify,
                                      null_model_matrices, PROCESSES)
from q2_eco_processes._nst import tnst
from q2_eco_processes._util import cophenetic_matrix

d, iters, jobs = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
counts_df = pd.read_csv(f'{d}/counts.tsv', sep='\t', index_col=0)
ids = list(counts_df.index)
fids = list(counts_df.columns)
counts = counts_df.values.astype(np.int64)
tree = qiime2.Artifact.load(f'{d}/rooted-tree.qza').view(skbio.TreeNode)
D = cophenetic_matrix(tree, fids)
groups = pd.read_csv(f'{d}/groups.tsv', sep='\t', index_col=0).iloc[:, 0]


def rmat(name):
    m = pd.read_csv(f'{d}/r/{name}', sep='\t', index_col=0)
    return m.loc[ids, ids].values


iu = np.triu_indices(len(ids), 1)
lines = []
out = lines.append


def stats(a, b):
    a, b = a[iu], b[iu]
    diff = a - b
    return {
        'pearson_r': np.corrcoef(a, b)[0, 1],
        'mean_abs_diff': np.abs(diff).mean(),
        'max_abs_diff': np.abs(diff).max(),
        'mean_diff': diff.mean(),
    }


def fmt_row(label, s):
    return ('| %s | %.5f | %.4f | %.4f | %+.4f |'
            % (label, s['pearson_r'], s['mean_abs_diff'], s['max_abs_diff'],
               s['mean_diff']))


hdr = ('| Comparison | Pearson r | mean abs diff | max abs diff | '
       'mean diff |\n|---|---|---|---|---|')

versions = open(f'{d}/r/versions.txt').read().strip().splitlines()
out('# Validation against R\n')
out('Data: QIIME 2 *Moving Pictures* tutorial, rarefied table '
    '(%d samples x %d features, %d reads/sample), rooted tree; %d sample '
    'pairs. Groups: body site.\n'
    % (counts.shape[0], counts.shape[1], counts.sum(1)[0], len(iu[0])))
out('Null-model iterations: %d (Python and R). R: %s.\n'
    % (iters, '; '.join(versions)))

# --- deterministic parts ----------------------------------------------------
P = counts / counts.sum(1, keepdims=True)
bm = beta_mntd(P, D)
bc = bray_curtis(counts)
out('## 1. Observed (deterministic) quantities\n')
out('| Quantity | R reference | max abs diff |\n|---|---|---|')
out('| betaMNTD (abundance-weighted) | `picante::comdistnt` | %.2e |'
    % np.abs(bm - rmat('bmntd_obs.tsv')).max())
out('| Bray-Curtis | `vegan::vegdist` | %.2e |\n'
    % np.abs(bc - rmat('bray_obs.tsv')).max())

# --- null models ------------------------------------------------------------
bnti_a, rc_a, _ = null_model_matrices(counts, D, iters, random_seed=1,
                                      n_jobs=jobs)
bnti_b, rc_b, _ = null_model_matrices(counts, D, iters, random_seed=2,
                                      n_jobs=jobs)
bnti_r, rc_r = rmat('bnti.tsv'), rmat('rc_bray.tsv')

out('## 2. betaNTI and RCbray (null models)\n')
out('R: `iCAMP::bNTIn.p` (taxa shuffle) and `iCAMP::RC.pc` '
    '(abundance-based Raup-Crick, Stegen et al. 2013). '
    '"Py seed 1 vs Py seed 2" is the Monte Carlo baseline.\n')
out('### betaNTI\n')
out(hdr)
out(fmt_row('Python vs R (iCAMP)', stats(bnti_a, bnti_r)))
out(fmt_row('Python seed 2 vs R', stats(bnti_b, bnti_r)))
out(fmt_row('Py seed 1 vs Py seed 2 (baseline)', stats(bnti_a, bnti_b)))
out('\n### RCbray\n')
out(hdr)
out(fmt_row('Python vs R (iCAMP)', stats(rc_a, rc_r)))
out(fmt_row('Python seed 2 vs R', stats(rc_b, rc_r)))
out(fmt_row('Py seed 1 vs Py seed 2 (baseline)', stats(rc_a, rc_b)))

cls_a = classify(bnti_a[iu], rc_a[iu])
cls_b = classify(bnti_b[iu], rc_b[iu])
cls_r = classify(bnti_r[iu], rc_r[iu])
out('\n### Five-process classification of the %d pairs\n' % len(cls_a))
out('| Comparison | identical class |\n|---|---|')
out('| Python vs R | %.1f%% |' % (100 * (cls_a == cls_r).mean()))
out('| Python seed 2 vs R | %.1f%% |' % (100 * (cls_b == cls_r).mean()))
out('| Py seed 1 vs Py seed 2 (baseline) | %.1f%% |\n'
    % (100 * (cls_a == cls_b).mean()))

out('Fraction of pairs per process (all pairs):\n')
out('| Process | Python seed 1 | Python seed 2 | R |\n|---|---|---|---|')
for p in PROCESSES:
    out('| %s | %.1f%% | %.1f%% | %.1f%% |'
        % (p, 100 * (cls_a == p).mean(), 100 * (cls_b == p).mean(),
           100 * (cls_r == p).mean()))
disagree = cls_a != cls_r
if disagree.any():
    near = (np.minimum(np.abs(np.abs(bnti_a[iu]) - 2),
                       np.abs(np.abs(rc_a[iu]) - 0.95)))[disagree]
    out('\nPairs classified differently by Python (seed 1) and R: %d. '
        'Distance of their Python value to the nearest threshold '
        '(|betaNTI| = 2 or |RC| = 0.95): median %.3f, max %.3f.'
        % (disagree.sum(), np.median(near), near.max()))

# --- NST ----------------------------------------------------------------------
out('\n## 3. NST (Ning et al. 2019)\n')
out('R: `NST::tNST(null.model = "PF", abundance.weighted = TRUE)`; regional '
    'pool = all samples; groups = body site.\n')
for metric, sfx in (('jaccard', ''), ('bray', '_bray')):
    rg = pd.read_csv(f'{d}/r/nst_group{sfx}.tsv', sep='\t').set_index('group')
    py1 = tnst(counts, ids, groups, metric=metric, iterations=iters,
               random_seed=1, n_jobs=jobs)['groups']
    py2 = tnst(counts, ids, groups, metric=metric, iterations=iters,
               random_seed=2, n_jobs=jobs)['groups']
    name = 'Ruzicka (quantitative Jaccard)' if metric == 'jaccard' \
        else 'Bray-Curtis'
    out('### %s\n' % name)
    out('| Group | n pairs | ST Py1 | ST Py2 | ST R | NST Py1 | NST Py2 '
        '| NST R | MST Py1 | MST Py2 | MST R |')
    out('|---|---|---|---|---|---|---|---|---|---|---|')
    cols = {c.split('.')[0] + '.' + c.split('.')[1]: c for c in rg.columns
            if '.' in c}
    for g in py1.index:
        out('| %s | %d | %.4f | %.4f | %.4f | %.4f | %.4f | %.4f | %.4f | '
            '%.4f | %.4f |'
            % (g, py1.loc[g, 'n_pairs'],
               py1.loc[g, 'ST'], py2.loc[g, 'ST'], rg.loc[g, cols['ST.i']],
               py1.loc[g, 'NST'], py2.loc[g, 'NST'], rg.loc[g, cols['NST.i']],
               py1.loc[g, 'MST'], py2.loc[g, 'MST'],
               rg.loc[g, cols['MST.i']]))
    out('')

    # pair level (deterministic observed C, Monte Carlo E)
    rp = pd.read_csv(f'{d}/r/nst_pair{sfx}.tsv', sep='\t')
    pp = tnst(counts, ids, groups, metric=metric, iterations=iters,
              random_seed=1, n_jobs=jobs)['pairs']
    key = ['name1', 'name2']
    rp = rp.rename(columns=lambda c: c.split('.')[0] + '.' + c.split('.')[1]
                   if c.count('.') >= 2 else c)
    m = pp.merge(rp, left_on=['sample_1', 'sample_2'], right_on=key,
                 how='inner')
    if len(m) < len(pp):
        sw = pp.merge(rp, left_on=['sample_2', 'sample_1'], right_on=key,
                      how='inner')
        m = pd.concat([m, sw])
    out('Pair level (%d pairs): observed dissimilarity max abs diff = %.2e; '
        'null mean dissimilarity G.ij Pearson r = %.5f, max abs diff = '
        '%.4f; ST.ij Pearson r = %.5f.\n'
        % (len(m), np.abs(m['D'] - m['D.ij']).max(),
           np.corrcoef(m['G'], m['G.ij'])[0, 1],
           np.abs(m['G'] - m['G.ij']).max(),
           np.corrcoef(m['ST'], m['ST.ij'])[0, 1]))

report = '\n'.join(lines) + '\n'
open(f'{d}/results.md', 'w').write(report)
print(report)
