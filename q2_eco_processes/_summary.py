"""Pairwise classification and group summaries (pure pandas)."""

import numpy as np
import pandas as pd

from ._engine import PROCESSES, DETERMINISTIC, STOCHASTIC, classify

ALL_SAMPLES = 'All samples'


def pairwise_table(beta_nti, rc_bray, ids, groups=None, bnti_threshold=2.0,
                   rc_threshold=0.95):
    """One row per unordered sample pair (i < j).

    ``groups`` (optional) maps sample id -> group; pairs get the group when
    both samples share it, otherwise ``within_group`` is False.
    """
    beta_nti = np.asarray(beta_nti)
    rc_bray = np.asarray(rc_bray)
    i, j = np.triu_indices(len(ids), k=1)
    ids = np.asarray(ids, dtype=object)
    df = pd.DataFrame({
        'sample_1': ids[i],
        'sample_2': ids[j],
        'beta_nti': beta_nti[i, j],
        'rc_bray': rc_bray[i, j],
    })
    df['process'] = classify(df['beta_nti'], df['rc_bray'],
                             bnti_threshold, rc_threshold)
    if groups is not None:
        g1 = df['sample_1'].map(groups)
        g2 = df['sample_2'].map(groups)
        df['group_1'] = g1
        df['group_2'] = g2
        df['within_group'] = g1.notna() & (g1 == g2)
    return df


def _summarise(sub, n_samples):
    n = len(sub)
    row = {'n_samples': n_samples, 'n_pairs': n}
    counts = sub['process'].value_counts()
    for p in PROCESSES:
        row[p] = counts.get(p, 0) / n if n else np.nan
    row['deterministic'] = sum(row[p] for p in DETERMINISTIC) if n else np.nan
    row['stochastic'] = sum(row[p] for p in STOCHASTIC) if n else np.nan
    row['mean_beta_nti'] = sub['beta_nti'].mean() if n else np.nan
    row['median_beta_nti'] = sub['beta_nti'].median() if n else np.nan
    row['mean_rc_bray'] = sub['rc_bray'].mean() if n else np.nan
    return row


def group_summary(pairs, groups=None):
    """Fractions of pairs assigned to each process.

    Always contains an ``All samples`` row (every pair); with ``groups``,
    adds one row per group computed over *within-group* pairs only, which is
    the usual way of contrasting treatments (Stegen et al. 2013, 2015).
    """
    all_ids = pd.unique(pairs[['sample_1', 'sample_2']].values.ravel())
    rows = {ALL_SAMPLES: _summarise(pairs, len(all_ids))}
    if groups is not None:
        within = pairs[pairs['within_group']]
        sizes = groups.value_counts()
        for g in sorted(sizes.index, key=str):
            rows[str(g)] = _summarise(within[within['group_1'] == g],
                                      int(sizes[g]))
    out = pd.DataFrame.from_dict(rows, orient='index')
    out.index.name = 'group'
    return out
