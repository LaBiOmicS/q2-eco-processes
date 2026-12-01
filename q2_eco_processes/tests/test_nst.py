import numpy as np
import pandas as pd
import pytest
from scipy.spatial.distance import squareform

from q2_eco_processes._nst import dissimilarity, tnst


def ruzicka(x, y):
    return 1 - np.minimum(x, y).sum() / np.maximum(x, y).sum()


def test_jaccard_is_ruzicka_and_binary_jaccard():
    rng = np.random.default_rng(0)
    X = rng.integers(0, 5, size=(6, 15))
    X[:, 0] = 1
    D = squareform(dissimilarity(X, 'jaccard'))
    for i in range(6):
        for j in range(6):
            assert D[i, j] == pytest.approx(ruzicka(X[i], X[j]))
    B = (X > 0).astype(float)
    Db = squareform(dissimilarity(B, 'jaccard'))
    a, b = B[0] > 0, B[1] > 0
    assert Db[0, 1] == pytest.approx(1 - (a & b).sum() / (a | b).sum())


def _random_communities(n_samples=10, n_feat=100, rich=20, seed=0):
    """Each sample: ``rich`` features drawn uniformly, even reads. This is
    the PF null process itself, so assembly is purely stochastic."""
    rng = np.random.default_rng(seed)
    c = np.zeros((n_samples, n_feat), int)
    for k in range(n_samples):
        idx = rng.choice(n_feat, rich, replace=False)
        c[k, idx] = rng.multinomial(480, np.ones(rich) / rich) + 1
    return c


def _communities(seed=0):
    """Group 'det': six identical communities (deterministic extreme);
    group 'sto': six random communities."""
    det = np.tile(_random_communities(1, seed=seed + 1)[0], (6, 1))
    sto = _random_communities(6, seed=seed)
    counts = np.vstack([det, sto])
    ids = ['d%d' % k for k in range(6)] + ['s%d' % k for k in range(6)]
    groups = pd.Series(['det'] * 6 + ['sto'] * 6, index=ids)
    return counts, ids, groups


def test_nst_high_for_null_like_communities():
    c = _random_communities()
    ids = ['s%d' % k for k in range(len(c))]
    g = tnst(c, ids, None, iterations=99, random_seed=1)['groups']
    assert g.loc['All samples', 'NST'] > 0.5
    assert g.loc['All samples', 'n_pairs'] == 45


def test_nst_zero_for_identical_communities():
    counts, ids, groups = _communities()
    res = tnst(counts, ids, groups, iterations=99, random_seed=1)
    g = res['groups']
    assert g.loc['det', 'NST'] == 0.0
    assert g.loc['det', 'NST'] < g.loc['sto', 'NST']
    assert (g[['ST', 'NST', 'MST']] >= 0).all().all()
    assert (g[['ST', 'NST', 'MST']] <= 1).all().all()
    assert (g['n_pairs'] == 15).all()
    assert len(res['pairs']) == 30


def test_nst_reproducible_across_n_jobs():
    counts, ids, groups = _communities()
    a = tnst(counts, ids, groups, iterations=40, random_seed=3, n_jobs=1)
    b = tnst(counts, ids, groups, iterations=40, random_seed=3, n_jobs=2)
    pd.testing.assert_frame_equal(a['groups'], b['groups'])
    pd.testing.assert_frame_equal(a['pairs'], b['pairs'])


def test_nst_singleton_group_raises():
    counts, ids, groups = _communities()
    groups = groups.copy()
    groups.iloc[0] = 'alone'
    with pytest.raises(ValueError, match='at least 2 samples'):
        tnst(counts, ids, groups, iterations=19)


def test_samples_without_group_stay_in_pool():
    counts, ids, groups = _communities()
    groups = groups.copy()
    groups.iloc[:2] = np.nan
    res = tnst(counts, ids, groups, iterations=19)
    assert res['groups'].loc['det', 'n_pairs'] == 6  # 4 samples left
