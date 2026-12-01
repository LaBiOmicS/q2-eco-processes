"""Numerical core of q2-eco-processes.

Pure NumPy/SciPy/scikit-bio code, with no dependency on the QIIME 2
framework, so it can be tested and reused on its own.

Conventions
-----------
* ``counts`` is a ``(n_samples, n_features)`` integer array.
* ``D`` is a ``(n_features, n_features)`` cophenetic (tip-to-tip) distance
  matrix, in the same feature order as ``counts``.
* Every pairwise output is a symmetric ``(n_samples, n_samples)`` array with
  a zero diagonal.

References
----------
Stegen JC et al. (2012) ISME J 6:1653-1664 (betaMNTD / betaNTI).
Stegen JC et al. (2013) ISME J 7:2069-2079 (betaNTI + RCbray framework).
Chase JM et al. (2011) Ecosphere 2:art24 (Raup-Crick null model).
"""

import os
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.spatial.distance import pdist, squareform

# Tolerance used to decide whether a null Bray-Curtis value ties with the
# observed one.
_TIE_TOL = 1e-12
# Relative tolerance on the null variance of betaMNTD. The variance comes
# from running sums (s2 - n * mean**2), whose cancellation leaves a residual
# of order eps * mean**2 even when every null value is identical, i.e. a
# standard deviation of ~1e-8 * mean. 1e-10 on the variance (1e-5 on the
# standard deviation) is far above that residual and far below any real
# null spread.
_VAR_RTOL = 1e-10

PROCESSES = (
    'homogeneous_selection',
    'variable_selection',
    'dispersal_limitation',
    'homogenizing_dispersal',
    'drift',
)

PROCESS_LABELS = {
    'homogeneous_selection': 'Homogeneous selection',
    'variable_selection': 'Variable selection',
    'dispersal_limitation': 'Dispersal limitation',
    'homogenizing_dispersal': 'Homogenizing dispersal',
    'drift': 'Drift (undominated)',
}

DETERMINISTIC = ('homogeneous_selection', 'variable_selection')
STOCHASTIC = ('dispersal_limitation', 'homogenizing_dispersal', 'drift')


# ---------------------------------------------------------------------------
# betaMNTD
# ---------------------------------------------------------------------------

def nearest_taxon_distances(P, D, max_bytes=4 * 2**20):
    """Distance from every feature to the closest feature of each sample.

    Returns ``M`` with shape ``(n_features, n_samples)`` where
    ``M[k, j] = min_{m present in j} D[k, m]``.

    D is symmetric, so the minimum is taken over contiguous rows rather
    than strided columns. The rows of each sample are gathered into one
    buffer of at most ``max_bytes``, reused for every sample, and reduced
    chunk by chunk. Gathering all rows of a sample into a new array costs
    ``richness x n_features`` floats per sample and iteration; above
    ~32 MB glibc serves each such array with a fresh mmap, and with many
    features and several workers most of the run time went to page faults.
    A cache-sized buffer avoids that and is never slower on small tables.
    """
    n_features, n_samples = D.shape[0], P.shape[0]
    Mt = np.empty((n_samples, n_features), dtype=D.dtype)
    rows = max(1, max_bytes // (D.itemsize * n_features))
    buf = np.empty((rows, n_features), dtype=D.dtype)
    tmp = np.empty(n_features, dtype=D.dtype)
    for j in range(n_samples):
        present = np.flatnonzero(P[j] > 0)
        acc = Mt[j]
        chunk = buf[:min(rows, len(present))]
        # mode='clip' lets take write straight into ``out``; with the
        # default mode='raise' numpy buffers it. Indices are always valid.
        np.take(D, present[:rows], axis=0, out=chunk, mode='clip')
        chunk.min(axis=0, out=acc)
        for start in range(rows, len(present), rows):
            idx = present[start:start + rows]
            chunk = buf[:len(idx)]
            np.take(D, idx, axis=0, out=chunk, mode='clip')
            chunk.min(axis=0, out=tmp)
            np.minimum(acc, tmp, out=acc)
    # C order, as callers multiply it with BLAS: a transposed view would
    # change the summation order and the last bits of beta_mntd.
    return np.ascontiguousarray(Mt.T)


def beta_mntd(P, D):
    """Abundance-weighted beta mean nearest taxon distance (Stegen 2012).

    ``betaMNTD_ij = 0.5 * (sum_k p_ik min_m D_km[j] + sum_m p_jm min_k D_mk[i])``

    ``P`` holds relative abundances (rows sum to 1). Every row must have at
    least one non-zero entry.
    """
    directed = P @ nearest_taxon_distances(P, D)
    out = 0.5 * (directed + directed.T)
    np.fill_diagonal(out, 0.0)
    return out


def bray_curtis(counts):
    """Bray-Curtis dissimilarity on raw counts (as in Stegen's R code)."""
    return squareform(pdist(np.asarray(counts, dtype=float), 'braycurtis'))


# ---------------------------------------------------------------------------
# Null models
# ---------------------------------------------------------------------------

def shuffle_taxa_labels(P, rng):
    """Taxa-label randomisation (picante ``taxaShuffle``).

    Permuting the tip labels of the phylogeny is equivalent to permuting the
    columns of the abundance matrix while keeping ``D`` fixed, which avoids
    copying the (large) distance matrix on every iteration.
    """
    perm = rng.permutation(P.shape[1])
    P_null = np.empty_like(P)
    P_null[:, perm] = P
    return P_null


def raup_crick_null_community(counts, occurrence, abundance, rng):
    """One null realisation of the abundance-based Raup-Crick model.

    Follows Stegen et al. (2013) ``raup_crick_abundance``: for each sample,
    (1) draw as many features as the observed richness, without replacement,
    with probability proportional to occurrence frequency across samples;
    (2) give one read to each selected feature; (3) distribute the remaining
    reads among the selected features with probability proportional to their
    regional abundance. Richness and depth of every sample are preserved.

    Weighted sampling without replacement uses the Gumbel-top-k trick, which
    is distributionally identical to successive proportional draws (R's
    ``sample(..., replace = FALSE, prob = w)``).
    """
    n_samples, n_features = counts.shape
    log_occ = np.log(occurrence)
    null = np.zeros((n_samples, n_features), dtype=np.int64)
    richness = (counts > 0).sum(axis=1)
    depth = counts.sum(axis=1)
    for i in range(n_samples):
        s = richness[i]
        keys = log_occ + rng.gumbel(size=n_features)
        chosen = np.argpartition(-keys, s - 1)[:s]
        extra = depth[i] - s
        w = abundance[chosen]
        null[i, chosen] = 1 + rng.multinomial(extra, w / w.sum())
    return null


# ---------------------------------------------------------------------------
# Parallel driver
# ---------------------------------------------------------------------------

_WORKER = {}


def _init_worker(P, D, counts, bc_obs, limit_blas=False):
    if limit_blas:
        # one BLAS thread per worker process avoids oversubscription
        try:
            from threadpoolctl import threadpool_limits
            _WORKER['blas_limit'] = threadpool_limits(1)
        except ImportError:  # pragma: no cover
            pass
    _WORKER['P'] = P
    _WORKER['D'] = D
    _WORKER['counts'] = counts
    _WORKER['bc_obs'] = bc_obs
    _WORKER['occurrence'] = (counts > 0).sum(axis=0).astype(float)
    _WORKER['abundance'] = counts.sum(axis=0).astype(float)


def _run_chunk(seeds):
    """Run a chunk of null iterations and return running sums.

    Returning sums instead of every null matrix keeps memory at
    O(n_samples^2) regardless of the number of iterations.
    """
    P, D = _WORKER['P'], _WORKER['D']
    counts, bc_obs = _WORKER['counts'], _WORKER['bc_obs']
    occ, abund = _WORKER['occurrence'], _WORKER['abundance']
    n = P.shape[0]
    s1 = np.zeros((n, n))
    s2 = np.zeros((n, n))
    less = np.zeros((n, n))
    ties = np.zeros((n, n))
    for seed in seeds:
        rng = np.random.default_rng(seed)
        mntd = beta_mntd(shuffle_taxa_labels(P, rng), D)
        s1 += mntd
        s2 += mntd * mntd
        bc_null = bray_curtis(
            raup_crick_null_community(counts, occ, abund, rng))
        diff = bc_null - bc_obs
        tie = np.abs(diff) <= _TIE_TOL
        ties += tie
        less += (diff < 0) & ~tie
    return s1, s2, less, ties


def resolve_n_jobs(n_jobs):
    cpus = os.cpu_count() or 1
    if n_jobs in ('auto', 0, None):
        return cpus
    return max(1, min(int(n_jobs), cpus))


def null_model_matrices(counts, D, iterations=999, random_seed=0, n_jobs=1):
    """Compute pairwise betaNTI and RCbray.

    Parameters
    ----------
    counts : (n_samples, n_features) int array
    D : (n_features, n_features) float array (cophenetic distances);
        must be symmetric.
    iterations : int
        Number of null-model randomisations (shared by both null models).
    random_seed : int
        Seed for ``numpy.random.SeedSequence``. Each iteration gets its own
        child seed, so results do not depend on ``n_jobs``.
    n_jobs : int or 'auto'

    Returns
    -------
    beta_nti, rc_bray : (n_samples, n_samples) arrays
    info : dict with diagnostics (number of zero-variance pairs, ...)
    """
    counts = np.asarray(counts, dtype=np.int64)
    D = np.ascontiguousarray(D, dtype=float)
    if counts.ndim != 2:
        raise ValueError('counts must be a 2-D array.')
    if (counts.sum(axis=1) == 0).any():
        raise ValueError('Every sample must have at least one read.')
    if iterations < 2:
        raise ValueError('At least 2 iterations are required.')

    P = counts / counts.sum(axis=1, keepdims=True)
    bmntd_obs = beta_mntd(P, D)
    bc_obs = bray_curtis(counts)

    children = np.random.SeedSequence(random_seed).spawn(iterations)
    workers = min(resolve_n_jobs(n_jobs), iterations)
    chunks = [c for c in np.array_split(np.arange(iterations), workers * 4)
              if len(c)]
    seed_chunks = [[children[k] for k in c] for c in chunks]

    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers,
                                 initializer=_init_worker,
                                 initargs=(P, D, counts, bc_obs, True)) as ex:
            results = list(ex.map(_run_chunk, seed_chunks))
    else:
        _init_worker(P, D, counts, bc_obs)
        results = [_run_chunk(c) for c in seed_chunks]
    _WORKER.clear()

    s1 = sum(r[0] for r in results)
    s2 = sum(r[1] for r in results)
    less = sum(r[2] for r in results)
    ties = sum(r[3] for r in results)

    mean = s1 / iterations
    # sample (ddof = 1) standard deviation, as R's sd() used by Stegen
    var = (s2 - iterations * mean * mean) / (iterations - 1)
    sd = np.sqrt(np.clip(var, 0.0, None))
    zero_sd = var <= _VAR_RTOL * np.maximum(1.0, mean * mean)
    np.fill_diagonal(zero_sd, False)
    beta_nti = np.zeros_like(mean)
    ok = ~zero_sd
    np.fill_diagonal(ok, False)
    beta_nti[ok] = (bmntd_obs[ok] - mean[ok]) / sd[ok]
    np.fill_diagonal(beta_nti, 0.0)
    beta_nti = 0.5 * (beta_nti + beta_nti.T)

    # Stegen et al. (2013): fraction of null BC *smaller* than observed,
    # ties split, rescaled to [-1, 1]. RC > +0.95 => observed communities are
    # more dissimilar than expected by chance (dispersal limitation).
    rc = ((less + 0.5 * ties) / iterations - 0.5) * 2.0
    np.fill_diagonal(rc, 0.0)
    rc = 0.5 * (rc + rc.T)

    info = {
        'iterations': iterations,
        'random_seed': random_seed,
        'n_jobs': workers,
        'zero_variance_pairs': int(np.triu(zero_sd, 1).sum()),
    }
    return beta_nti, rc, info


# ---------------------------------------------------------------------------
# Classification
# ---------------------------------------------------------------------------

def classify(beta_nti, rc_bray, bnti_threshold=2.0, rc_threshold=0.95):
    """Assign each pair to one of the five Stegen et al. (2015) processes.

    Works element-wise on arrays (or scalars) and returns an array of
    process identifiers (see ``PROCESSES``).
    """
    b = np.asarray(beta_nti, dtype=float)
    r = np.asarray(rc_bray, dtype=float)
    return np.select(
        [b < -bnti_threshold,
         b > bnti_threshold,
         r > rc_threshold,
         r < -rc_threshold],
        ['homogeneous_selection',
         'variable_selection',
         'dispersal_limitation',
         'homogenizing_dispersal'],
        default='drift')


# ---------------------------------------------------------------------------
# Phylogenetic signal (Mantel correlogram)
# ---------------------------------------------------------------------------

def niche_optima(counts, env):
    """Abundance-weighted mean of an environmental variable per feature.

    ``counts`` is (n_samples, n_features); ``env`` has length n_samples.
    Relative abundances are used so that deep samples do not dominate.
    """
    rel = counts / counts.sum(axis=1, keepdims=True)
    w = rel.sum(axis=0)
    return (rel.T @ env) / w


def _holm(pvals):
    p = np.asarray(pvals, dtype=float)
    out = np.full_like(p, np.nan)
    mask = ~np.isnan(p)
    idx = np.flatnonzero(mask)
    if idx.size == 0:
        return out
    order = idx[np.argsort(p[idx])]
    m = idx.size
    running = 0.0
    for rank, k in enumerate(order):
        running = max(running, min(1.0, (m - rank) * p[k]))
        out[k] = running
    return out


def mantel_correlogram(D, optima, n_classes=20, permutations=999,
                       random_seed=0, min_pairs=30):
    """Mantel correlogram of niche distance against phylogenetic classes.

    For each phylogenetic distance class ``c`` the statistic is the Pearson
    correlation between niche distance ``|o_a - o_b|`` and a model matrix
    that is 0 for pairs inside the class and 1 otherwise (vegan's
    ``mantel.correlog`` convention). Positive values therefore mean that
    features separated by that phylogenetic distance have *more similar*
    niches than an average pair, i.e. phylogenetic signal.

    Significance is assessed by permuting feature labels of the niche
    optima (two-sided), with Holm correction over the tested classes. As in
    vegan, only classes whose centre is below half of the maximum distance
    are tested.
    """
    n = D.shape[0]
    iu = np.triu_indices(n, k=1)
    phylo = D[iu]
    edges = np.linspace(0.0, phylo.max(), n_classes + 1)
    cls = np.clip(np.digitize(phylo, edges[1:-1]), 0, n_classes - 1)
    n_in = np.bincount(cls, minlength=n_classes).astype(float)
    N = float(phylo.size)
    centres = 0.5 * (edges[:-1] + edges[1:])
    tested = (n_in >= min_pairs) & (n_in < N) & (centres <= phylo.max() / 2)

    def stat(opt):
        y = np.abs(opt[iu[0]] - opt[iu[1]])
        sy = y.std()
        if sy == 0:
            return np.zeros(n_classes)
        mean_in = np.bincount(cls, weights=y, minlength=n_classes) / \
            np.where(n_in > 0, n_in, 1)
        mean_out = (y.sum() - mean_in * n_in) / np.where(N - n_in > 0,
                                                         N - n_in, 1)
        p = n_in / N
        # corr(y, x) with x = 1 outside the class
        return (mean_out - mean_in) * np.sqrt(p * (1 - p)) / sy

    r_obs = stat(optima)
    rng = np.random.default_rng(random_seed)
    exceed = np.zeros(n_classes)
    for _ in range(permutations):
        r_perm = stat(rng.permutation(optima))
        exceed += np.abs(r_perm) >= np.abs(r_obs) - 1e-12
    pvals = (exceed + 1) / (permutations + 1)
    pvals = np.where(tested, pvals, np.nan)
    return {
        'class_lower': edges[:-1],
        'class_upper': edges[1:],
        'class_centre': centres,
        'n_pairs': n_in.astype(int),
        'mantel_r': np.where(n_in > 0, r_obs, np.nan),
        'p_value': pvals,
        'p_holm': _holm(pvals),
        'tested': tested,
    }
