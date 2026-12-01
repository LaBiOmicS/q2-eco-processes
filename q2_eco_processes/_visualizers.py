"""QIIME 2 visualizers.

Figures are rendered with matplotlib and shipped inside the .qzv, so the
visualizations work offline (no CDN-hosted JavaScript).
"""

import os

import biom
import matplotlib
import numpy as np
import pandas as pd
import qiime2
import q2templates
import skbio

from ._engine import (PROCESSES, PROCESS_LABELS, mantel_correlogram,
                      niche_optima)
from ._nst import tnst
from ._summary import pairwise_table, group_summary, ALL_SAMPLES
from ._util import table_to_counts, cophenetic_matrix, warn_uneven_depth

matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

# Okabe-Ito colour-blind safe palette
PROCESS_COLOURS = {
    'homogeneous_selection': '#0072B2',
    'variable_selection': '#56B4E9',
    'dispersal_limitation': '#E69F00',
    'homogenizing_dispersal': '#009E73',
    'drift': '#999999',
}

MAX_SCATTER_POINTS = 20000


def _template_dir(name):
    return os.path.join(os.path.dirname(__file__), 'assets', name)


def _save(fig, output_dir, stem):
    for ext in ('png', 'svg'):
        fig.savefig(os.path.join(output_dir, '%s.%s' % (stem, ext)),
                    dpi=150, bbox_inches='tight')
    plt.close(fig)
    return '%s.png' % stem


def _check_same_ids(a, b):
    if set(a.ids) != set(b.ids):
        raise ValueError('beta_nti and rc_bray must contain the same '
                         'sample IDs (were they produced by the same '
                         'calculate-null-models run?).')


# ---------------------------------------------------------------------------
# summarize-processes
# ---------------------------------------------------------------------------

def _plot_fractions(summary, output_dir):
    labels = list(summary.index)
    fig, ax = plt.subplots(figsize=(max(5, 1.1 * len(labels) + 2), 4.2))
    bottom = np.zeros(len(labels))
    for p in PROCESSES:
        vals = summary[p].fillna(0).values * 100
        ax.bar(labels, vals, bottom=bottom, color=PROCESS_COLOURS[p],
               label=PROCESS_LABELS[p], edgecolor='white', linewidth=0.5)
        bottom += vals
    ax.set_ylabel('Pairwise comparisons (%)')
    ax.set_ylim(0, 100)
    ax.spines[['top', 'right']].set_visible(False)
    ax.legend(bbox_to_anchor=(1.02, 1), loc='upper left', frameon=False)
    plt.setp(ax.get_xticklabels(), rotation=30, ha='right')
    return _save(fig, output_dir, 'process-fractions')


def _plot_scatter(pairs, bnti_t, rc_t, output_dir, random_seed=0):
    pts = pairs
    if len(pts) > MAX_SCATTER_POINTS:
        pts = pts.sample(MAX_SCATTER_POINTS, random_state=random_seed)
    fig, ax = plt.subplots(figsize=(6.5, 5))
    for p in PROCESSES:
        sub = pts[pts['process'] == p]
        ax.scatter(sub['rc_bray'], sub['beta_nti'], s=12, alpha=0.7,
                   color=PROCESS_COLOURS[p], label=PROCESS_LABELS[p],
                   linewidths=0)
    for y in (-bnti_t, bnti_t):
        ax.axhline(y, color='black', lw=0.8, ls='--')
    for x in (-rc_t, rc_t):
        ax.plot([x, x], [-bnti_t, bnti_t], color='black', lw=0.8, ls=':')
    ax.set_xlim(-1.05, 1.05)
    ax.set_xlabel(r'RC$_{bray}$')
    ax.set_ylabel(r'$\beta$NTI')
    ax.spines[['top', 'right']].set_visible(False)
    ax.legend(bbox_to_anchor=(1.02, 1), loc='upper left', frameon=False)
    return _save(fig, output_dir, 'beta-nti-vs-rc-bray')


def _plot_bnti_groups(pairs, summary, bnti_t, output_dir):
    if 'within_group' in pairs:
        groups = [g for g in summary.index if g != ALL_SAMPLES]
        data = [pairs.loc[pairs['within_group'] &
                          (pairs['group_1'].astype(str) == g),
                          'beta_nti'].values for g in groups]
    else:
        groups = [ALL_SAMPLES]
        data = [pairs['beta_nti'].values]
    keep = [k for k, d in enumerate(data) if len(d)]
    groups = [groups[k] for k in keep]
    data = [data[k] for k in keep]
    if not data:
        return None
    fig, ax = plt.subplots(figsize=(max(4, 1.0 * len(groups) + 2), 4.2))
    ax.boxplot(data, showfliers=False)
    rng = np.random.default_rng(0)
    for k, d in enumerate(data, start=1):
        ax.scatter(k + rng.uniform(-0.15, 0.15, len(d)), d, s=8,
                   alpha=0.5, color='#555555', linewidths=0)
    ax.set_xticks(range(1, len(groups) + 1))
    ax.set_xticklabels(groups, rotation=30, ha='right')
    for y in (-bnti_t, bnti_t):
        ax.axhline(y, color='black', lw=0.8, ls='--')
    ax.set_ylabel(r'$\beta$NTI (within-group pairs)')
    ax.spines[['top', 'right']].set_visible(False)
    return _save(fig, output_dir, 'beta-nti-by-group')


def _fmt_summary(summary):
    out = summary.copy()
    pct_cols = list(PROCESSES) + ['deterministic', 'stochastic']
    for c in pct_cols:
        out[c] = (out[c] * 100).map(
            lambda v: '' if pd.isna(v) else '%.1f%%' % v)
    for c in ('mean_beta_nti', 'median_beta_nti', 'mean_rc_bray'):
        out[c] = out[c].map(lambda v: '' if pd.isna(v) else '%.3f' % v)
    out = out.rename(columns=PROCESS_LABELS)
    return out.to_html(classes='table table-striped table-hover',
                       border=0, escape=True)


def summarize_processes(output_dir: str,
                        beta_nti: skbio.DistanceMatrix,
                        rc_bray: skbio.DistanceMatrix,
                        metadata: qiime2.CategoricalMetadataColumn = None,
                        bnti_threshold: float = 2.0,
                        rc_threshold: float = 0.95) -> None:
    _check_same_ids(beta_nti, rc_bray)
    ids = list(beta_nti.ids)
    rc = rc_bray.filter(ids)

    groups = None
    notes = []
    if metadata is not None:
        md = metadata.to_series()
        missing = [s for s in ids if s not in md.index]
        if missing:
            raise ValueError(
                '%d sample(s) are missing from the metadata (e.g. %s).'
                % (len(missing), ', '.join(missing[:5])))
        groups = md.reindex(ids).dropna()
        dropped = len(ids) - len(groups)
        if dropped:
            notes.append('%d sample(s) with missing values in column '
                         '"%s" were not assigned to any group (they still '
                         'count in "All samples").' % (dropped, md.name))
        singletons = [str(g) for g, n in groups.value_counts().items()
                      if n < 2]
        if singletons:
            notes.append('Groups with a single sample have no within-group '
                         'pairs: %s.' % ', '.join(singletons))
        small = [str(g) for g, n in groups.value_counts().items()
                 if 2 <= n < 5]
        if small:
            notes.append('Groups with fewer than 5 samples (fewer than 10 '
                         'pairs) give very imprecise fractions: %s.'
                         % ', '.join(small))

    pairs = pairwise_table(beta_nti.data, rc.data, ids, groups,
                           bnti_threshold, rc_threshold)
    summary = group_summary(pairs, groups)

    pairs.to_csv(os.path.join(output_dir, 'pairwise-processes.tsv'),
                 sep='\t', index=False)
    summary.to_csv(os.path.join(output_dir, 'process-summary.tsv'),
                   sep='\t')

    figures = {
        'fractions': _plot_fractions(summary, output_dir),
        'scatter': _plot_scatter(pairs, bnti_threshold, rc_threshold,
                                 output_dir),
        'bnti': _plot_bnti_groups(pairs, summary, bnti_threshold,
                                  output_dir),
    }

    context = {
        'title': 'Community assembly processes',
        'summary_table': _fmt_summary(summary),
        'figures': figures,
        'notes': notes,
        'n_samples': len(ids),
        'n_pairs': len(pairs),
        'bnti_threshold': bnti_threshold,
        'rc_threshold': rc_threshold,
        'column': None if metadata is None else metadata.name,
        'scatter_subsampled': len(pairs) > MAX_SCATTER_POINTS,
        'max_points': MAX_SCATTER_POINTS,
    }
    tdir = _template_dir('summarize')
    q2templates.render(os.path.join(tdir, 'index.html'), output_dir,
                       context=context)


# ---------------------------------------------------------------------------
# phylogenetic-signal
# ---------------------------------------------------------------------------

def phylogenetic_signal(output_dir: str,
                        table: biom.Table,
                        tree: skbio.TreeNode,
                        metadata: qiime2.NumericMetadataColumn,
                        max_features: int = 1000,
                        n_classes: int = 20,
                        permutations: int = 999,
                        random_seed: int = 0) -> None:
    counts, sample_ids, feature_ids = table_to_counts(table)
    env = metadata.to_series().reindex(sample_ids)
    keep_s = env.notna().values
    if keep_s.sum() < 3:
        raise ValueError('At least 3 samples with a value in column "%s" '
                         'are required.' % metadata.name)
    counts = counts[keep_s]
    env = env.values[keep_s].astype(float)
    if np.ptp(env) == 0:
        raise ValueError('Column "%s" is constant across samples.'
                         % metadata.name)

    present = counts.sum(axis=0) > 0
    rel_total = (counts / counts.sum(axis=1, keepdims=True)).sum(axis=0)
    order = np.argsort(-rel_total)
    order = order[present[order]][:max_features]
    order = np.sort(order)
    if order.size < 10:
        raise ValueError('At least 10 features are required.')
    sub = counts[:, order]
    fids = [feature_ids[k] for k in order]
    # drop samples left empty by the feature selection
    nonempty = sub.sum(axis=1) > 0
    sub, env = sub[nonempty], env[nonempty]

    optima = niche_optima(sub, env)
    D = cophenetic_matrix(tree, fids)
    res = mantel_correlogram(D, optima, n_classes=n_classes,
                             permutations=permutations,
                             random_seed=random_seed)

    df = pd.DataFrame(res)
    df.index.name = 'distance_class'
    df.to_csv(os.path.join(output_dir, 'mantel-correlogram.tsv'), sep='\t')
    pd.DataFrame({'feature_id': fids, 'niche_optimum': optima}).to_csv(
        os.path.join(output_dir, 'niche-optima.tsv'), sep='\t', index=False)

    fig, ax = plt.subplots(figsize=(7, 4.2))
    x, r = res['class_centre'], res['mantel_r']
    tested = res['tested']
    sig = tested & (res['p_holm'] < 0.05)
    ax.plot(x[tested], r[tested], color='black', lw=1)
    ax.scatter(x[tested & ~sig], r[tested & ~sig], facecolors='white',
               edgecolors='black', zorder=3, label='not significant')
    ax.scatter(x[sig], r[sig], color='black', zorder=3,
               label='Holm-adjusted p < 0.05')
    ax.axhline(0, color='grey', lw=0.8)
    ax.set_xlabel('Phylogenetic distance class')
    ax.set_ylabel('Mantel r (niche similarity)')
    ax.spines[['top', 'right']].set_visible(False)
    ax.legend(frameon=False)
    fig_name = _save(fig, output_dir, 'mantel-correlogram')

    shown = df[df['tested']].copy()
    for c in ('class_lower', 'class_upper', 'class_centre'):
        shown[c] = shown[c].map('{:.4f}'.format)
    for c in ('mantel_r',):
        shown[c] = shown[c].map('{:.4f}'.format)
    for c in ('p_value', 'p_holm'):
        shown[c] = shown[c].map('{:.4g}'.format)
    shown = shown.drop(columns=['tested'])

    first = df[df['tested']].iloc[0] if df['tested'].any() else None
    context = {
        'title': 'Phylogenetic signal of habitat preference',
        'figure': fig_name,
        'table': shown.to_html(classes='table table-striped table-hover',
                               border=0, escape=True),
        'column': metadata.name,
        'n_features': len(fids),
        'n_samples': int(len(env)),
        'permutations': permutations,
        'short_r': None if first is None else float(first['mantel_r']),
        'short_p': None if first is None else float(first['p_holm']),
    }
    tdir = _template_dir('signal')
    q2templates.render(os.path.join(tdir, 'index.html'), output_dir,
                       context=context)


# ---------------------------------------------------------------------------
# nst
# ---------------------------------------------------------------------------

NST_MIN_GROUP_SIZE = 6


def nst(output_dir: str,
        table: biom.Table,
        metadata: qiime2.CategoricalMetadataColumn = None,
        metric: str = 'jaccard',
        abundance_weighted: bool = True,
        iterations: int = 999,
        random_seed: int = 0,
        n_jobs: int = 1) -> None:
    counts, sample_ids, _ = table_to_counts(table)
    if abundance_weighted:
        warn_uneven_depth(counts)

    notes = []
    groups = None
    if metadata is not None:
        md = metadata.to_series()
        missing = [s for s in sample_ids if s not in md.index]
        if missing:
            raise ValueError(
                '%d sample(s) are missing from the metadata (e.g. %s).'
                % (len(missing), ', '.join(missing[:5])))
        groups = md.reindex(sample_ids)
        dropped = int(groups.isna().sum())
        if dropped:
            notes.append('%d sample(s) with missing values in column "%s" '
                         'are not in any group; they still belong to the '
                         'regional pool of the null model.'
                         % (dropped, md.name))
    sizes = (pd.Series(['All samples'] * len(sample_ids)) if groups is None
             else groups.dropna()).value_counts()
    small = [str(g) for g, n in sizes.items() if n < NST_MIN_GROUP_SIZE]
    if small:
        notes.append('Groups with fewer than %d samples give unstable NST '
                     '(not recommended by the NST authors): %s.'
                     % (NST_MIN_GROUP_SIZE, ', '.join(small)))

    res = tnst(counts, sample_ids, groups, metric=metric,
               abundance_weighted=abundance_weighted, iterations=iterations,
               random_seed=random_seed, n_jobs=n_jobs)
    grp, pairs = res['groups'], res['pairs']
    grp.to_csv(os.path.join(output_dir, 'nst-groups.tsv'), sep='\t')
    pairs.to_csv(os.path.join(output_dir, 'nst-pairs.tsv'), sep='\t',
                 index=False)

    labels = list(grp.index)
    fig, ax = plt.subplots(figsize=(max(4, 1.0 * len(labels) + 2), 4.2))
    ax.bar(labels, grp['NST'].values, color='#0072B2', edgecolor='white')
    ax.axhline(0.5, color='black', lw=0.8, ls='--')
    ax.set_ylim(0, 1)
    ax.set_ylabel('NST')
    ax.spines[['top', 'right']].set_visible(False)
    plt.setp(ax.get_xticklabels(), rotation=30, ha='right')
    fig_name = _save(fig, output_dir, 'nst-by-group')

    shown = grp.copy()
    for c in ('ST', 'NST', 'MST'):
        shown[c] = shown[c].map('{:.3f}'.format)
    if metric == 'jaccard':
        metric_label = 'Ruzicka (quantitative Jaccard)' \
            if abundance_weighted else 'Jaccard (presence/absence)'
    else:
        metric_label = 'Bray-Curtis' if abundance_weighted \
            else 'Sorensen (presence/absence)'
    context = {
        'title': 'Normalized stochasticity ratio (NST)',
        'group_table': shown.to_html(
            classes='table table-striped table-hover', border=0,
            escape=True),
        'figure': fig_name,
        'notes': notes,
        'n_samples': len(sample_ids),
        'metric_label': metric_label,
        'weighted': abundance_weighted,
        'iterations': iterations,
        'column': None if metadata is None else metadata.name,
    }
    q2templates.render(os.path.join(_template_dir('nst'), 'index.html'),
                       output_dir, context=context)
