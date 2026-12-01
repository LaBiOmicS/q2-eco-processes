"""Normalized stochasticity ratio (NST; Ning et al. 2019).

Re-implementation of the taxonomic NST of the R package ``NST``
(function ``tNST``, version 3.1.10) with its default null model "PF":
features drawn with probability proportional to occurrence frequency,
sample richness fixed, reads assigned with probability proportional to
regional abundance. This is the same null community as the abundance-based
Raup-Crick model, so ``raup_crick_null_community`` is reused.

For every sample pair (i, j), with observed dissimilarity D_ij, null mean
G_ij, similarities C_ij = 1 - D_ij and E_ij = 1 - G_ij (D_max = 1):

* ST_ij = E_ij / C_ij if C_ij >= E_ij, otherwise G_ij / D_ij;
* MST_ij = (E_ij / C_ij)(D_ij / G_ij), or its reciprocal when > 1.

For a group of samples, ST is the mean of ST_ij over within-group pairs.
NST = (ST - ST_min) / (ST_max - ST_min), where ST_max is the largest group
mean of ST computed with each null realisation in place of the observed
dissimilarities (and the observed one), and ST_min is the group mean of
E_ij (or 1 - E_ij for pairs with D_ij > G_ij). NST = 0.5 is the
deterministic/stochastic boundary; NST > 0.5 means more stochastic.

References
----------
Ning D, Deng Y, Tiedje JM, Zhou J (2019) A general framework for
quantitatively assessing ecological stochasticity. PNAS 116:16892-16898.
"""

from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist

from ._engine import raup_crick_null_community, resolve_n_jobs

METRICS = ('jaccard', 'bray')
D_MAX = 1.0


def dissimilarity(X, metric='jaccard'):
    """Condensed dissimilarities, as ``vegan::vegdist``.

    ``metric='jaccard'`` on abundances is the Ruzicka index
    (vegan's quantitative Jaccard, 2B / (1 + B) with B = Bray-Curtis);
    on presence/absence data it is the classic Jaccard index.
    """
    b = pdist(np.asarray(X, dtype=float), 'braycurtis')
    if metric == 'bray':
        return b
    if metric == 'jaccard':
        return 2.0 * b / (1.0 + b)
    raise ValueError('metric must be one of %s' % (METRICS,))


def _ecgd(G, d):
    """ST of each pair when ``d`` plays the role of the observed value."""
    with np.errstate(divide='ignore', invalid='ignore'):
        ec = (D_MAX - G) / (D_MAX - d)
        gd = G / d
    ec = np.where(np.isnan(ec), 1.0, ec)
    return np.where(ec > 1.0, gd, ec)


_WORKER = {}


def _init(counts, metric, weighted, pair_group, n_groups):
    _WORKER.update(
        counts=counts, metric=metric, weighted=weighted,
        pair_group=pair_group, n_groups=n_groups,
        occ=(counts > 0).sum(axis=0).astype(float),
        abund=counts.sum(axis=0).astype(float))


def _null_dist(seed):
    w = _WORKER
    rng = np.random.default_rng(seed)
    null = raup_crick_null_community(w['counts'], w['occ'], w['abund'], rng)
    if not w['weighted']:
        null = (null > 0).astype(float)
    return dissimilarity(null, w['metric'])


def _pass_sum(seeds):
    return sum(_null_dist(s) for s in seeds)


def _pass_group_means(args):
    seeds, G = args
    pg, ng = _WORKER['pair_group'], _WORKER['n_groups']
    sel = pg >= 0
    n_in = np.bincount(pg[sel], minlength=ng)
    out = np.empty((len(seeds), ng))
    for k, s in enumerate(seeds):
        st = _ecgd(G, _null_dist(s))
        out[k] = np.bincount(pg[sel], weights=st[sel], minlength=ng) / n_in
    return out


def tnst(counts, sample_ids, groups=None, metric='jaccard',
         abundance_weighted=True, iterations=999, random_seed=0, n_jobs=1):
    """Taxonomic NST per group of samples.

    Parameters
    ----------
    counts : (n_samples, n_features) integer array
    sample_ids : list of str
    groups : pandas.Series mapping sample id -> group, or None (one group
        with every sample). Samples without a group still belong to the
        regional pool of the null model, as in ``NST::tNST``.
    metric : 'jaccard' (Ruzicka when abundance-weighted) or 'bray'
    abundance_weighted : bool
    iterations, random_seed, n_jobs : as in ``null_model_matrices``

    Returns
    -------
    dict with ``groups`` (one row per group: n_samples, n_pairs, ST, NST,
    MST) and ``pairs`` (within-group pairs: D, G, C, E, ST, NST, MST).
    """
    if metric not in METRICS:
        raise ValueError('metric must be one of %s' % (METRICS,))
    counts = np.asarray(counts, dtype=np.int64)
    counts = counts[:, counts.sum(axis=0) > 0]  # absent features: no effect
    if (counts.sum(axis=1) == 0).any():
        raise ValueError('Every sample must have at least one read.')
    if iterations < 2:
        raise ValueError('At least 2 iterations are required.')
    ids = np.asarray(sample_ids, dtype=object)
    n = len(ids)

    if groups is None:
        g = pd.Series('All samples', index=ids)
    else:
        g = pd.Series(groups).reindex(ids)
    sizes = g.dropna().value_counts()
    single = [str(k) for k, v in sizes.items() if v < 2]
    if single:
        raise ValueError('Every group needs at least 2 samples; groups with '
                         'one sample: %s.' % ', '.join(single))
    levels = sorted(sizes.index, key=str)
    code = g.map({lev: k for k, lev in enumerate(levels)})
    code = code.fillna(-1).astype(int).values

    i, j = np.triu_indices(n, k=1)  # same order as pdist
    pair_group = np.where(code[i] == code[j], code[i], -1)
    ng = len(levels)

    X = counts if abundance_weighted else (counts > 0).astype(float)
    d_obs = dissimilarity(X, metric)

    children = np.random.SeedSequence(random_seed).spawn(iterations)
    workers = min(resolve_n_jobs(n_jobs), iterations)
    chunks = [[children[k] for k in c]
              for c in np.array_split(np.arange(iterations), workers * 4)
              if len(c)]
    initargs = (counts, metric, abundance_weighted, pair_group, ng)

    def run(executor_map):
        total = sum(executor_map(_pass_sum, chunks))
        G = total / iterations
        means = np.vstack(list(executor_map(_pass_group_means,
                                            [(c, G) for c in chunks])))
        return G, means

    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers, initializer=_init,
                                 initargs=initargs) as ex:
            G, null_means = run(ex.map)
    else:
        _init(*initargs)
        G, null_means = run(map)
    _WORKER.clear()

    C = (D_MAX - d_obs) / D_MAX
    E = (D_MAX - G) / D_MAX
    st = _ecgd(G, d_obs)
    with np.errstate(divide='ignore', invalid='ignore'):
        ec, ce = E / C, C / E
        dg, gd = d_obs / G, G / d_obs
    ec, ce, dg, gd = (np.where(np.isnan(x), 1.0, x) for x in (ec, ce, dg, gd))
    mst = ec * dg
    mst = np.where(mst > 1.0, ce * gd, mst)
    st_min_pair = np.where(d_obs > G, 1.0 - E, E)

    rows, pair_rows = [], []
    for k, lev in enumerate(levels):
        sel = pair_group == k
        st_k = st[sel].mean()
        st_max = max(np.nanmax(null_means[:, k]), st_k)
        st_min = st_min_pair[sel].mean()
        nst = 0.0 if st_k == st_min else (st_k - st_min) / (st_max - st_min)
        rows.append({'group': str(lev), 'n_samples': int(sizes[lev]),
                     'n_pairs': int(sel.sum()), 'ST': st_k, 'NST': nst,
                     'MST': mst[sel].mean()})
        with np.errstate(divide='ignore', invalid='ignore'):
            nst_ij = (st[sel] - st_min) / (st_max - st_min)
        pair_rows.append(pd.DataFrame({
            'group': str(lev), 'sample_1': ids[i[sel]],
            'sample_2': ids[j[sel]], 'D': d_obs[sel], 'G': G[sel],
            'C': C[sel], 'E': E[sel], 'ST': st[sel], 'NST': nst_ij,
            'MST': mst[sel]}))

    grp = pd.DataFrame(rows).set_index('group')
    pairs = pd.concat(pair_rows, ignore_index=True)
    return {'groups': grp, 'pairs': pairs,
            'info': {'iterations': iterations, 'random_seed': random_seed,
                     'n_jobs': workers, 'metric': metric,
                     'abundance_weighted': abundance_weighted}}
