import numpy as np
import pytest

from q2_eco_processes import _engine as E
from q2_eco_processes._util import cophenetic_matrix

from ._data import two_clade_tree, clade_tree, half_clade_communities


@pytest.fixture(scope='module')
def clade_data():
    tree, ids = clade_tree()
    D = cophenetic_matrix(tree, ids)
    counts = half_clade_communities()
    return counts, D


def brute_beta_mntd(P, D):
    n = P.shape[0]
    out = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            pi, pj = np.flatnonzero(P[i]), np.flatnonzero(P[j])
            a = sum(P[i, k] * D[k, pj].min() for k in pi)
            b = sum(P[j, m] * D[m, pi].min() for m in pj)
            out[i, j] = 0.5 * (a + b)
    return out


def test_beta_mntd_matches_definition():
    rng = np.random.default_rng(1)
    X = rng.random((6, 6))
    D = np.abs(X - X.T) + 0.0
    D = (D + D.T) / 2
    np.fill_diagonal(D, 0)
    C = rng.integers(0, 5, size=(5, 6)).astype(float)
    C[C.sum(axis=1) == 0, 0] = 1
    P = C / C.sum(axis=1, keepdims=True)
    np.testing.assert_allclose(E.beta_mntd(P, D), brute_beta_mntd(P, D))


def test_nearest_taxon_distances_blocks_match_definition():
    rng = np.random.default_rng(3)
    n_features = 150
    X = rng.random((n_features, 2))
    D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1))
    P = (rng.random((6, n_features)) < 0.6).astype(float)
    P[0] = 0
    P[0, 7] = 1  # a sample with a single feature
    expected = np.column_stack([D[:, P[j] > 0].min(axis=1)
                                for j in range(P.shape[0])])
    # buffers of 1, 7 and 64 rows, and one larger than any sample
    for rows in (1, 7, 64, 1000):
        got = E.nearest_taxon_distances(
            P, D, max_bytes=rows * 8 * n_features)
        np.testing.assert_array_equal(got, expected)


def test_shuffling_columns_equals_shuffling_tree_labels():
    rng = np.random.default_rng(2)
    X = rng.random((8, 8))
    D = X + X.T
    np.fill_diagonal(D, 0)
    C = rng.integers(0, 4, size=(4, 8)).astype(float) + \
        np.eye(4, 8)
    P = C / C.sum(axis=1, keepdims=True)
    perm = np.random.default_rng(3).permutation(8)
    P_shuf = E.shuffle_taxa_labels(P, np.random.default_rng(3))
    D_shuf = D[perm][:, perm]
    np.testing.assert_allclose(E.beta_mntd(P_shuf, D),
                               E.beta_mntd(P, D_shuf))


def test_raup_crick_null_preserves_richness_and_depth(clade_data):
    counts, _ = clade_data
    occ = (counts > 0).sum(axis=0).astype(float)
    ab = counts.sum(axis=0).astype(float)
    null = E.raup_crick_null_community(counts, occ, ab,
                                       np.random.default_rng(0))
    np.testing.assert_array_equal(null.sum(axis=1), counts.sum(axis=1))
    np.testing.assert_array_equal((null > 0).sum(axis=1),
                                  (counts > 0).sum(axis=1))


def test_rc_bray_sign_convention():
    """Identical communities must give RC ~ -1 (homogenizing dispersal);
    communities with no shared taxa must give RC ~ +1 (dispersal
    limitation). The original plugin had this sign inverted."""
    rng = np.random.default_rng(0)
    n = 60
    base = np.zeros(n, dtype=np.int64)
    base[:15] = rng.integers(20, 60, 15)
    other1 = np.zeros(n, dtype=np.int64)
    other1[15:30] = rng.integers(20, 60, 15)
    other2 = np.zeros(n, dtype=np.int64)
    other2[30:45] = rng.integers(20, 60, 15)
    other3 = np.zeros(n, dtype=np.int64)
    other3[45:] = rng.integers(20, 60, 15)
    counts = np.vstack([base, base, other1, other2, other3])
    D = np.ones((n, n)) - np.eye(n)
    _, rc, _ = E.null_model_matrices(counts, D, iterations=199)
    assert rc[0, 1] < -0.95
    assert rc[2, 3] > 0.95


def test_beta_nti_detects_phylogenetic_structure(clade_data):
    counts, D = clade_data
    bnti, rc, info = E.null_model_matrices(counts, D, iterations=199)
    # samples 2c and 2c+1 come from the same clade -> clustered
    for c in range(16):
        assert bnti[2 * c, 2 * c + 1] < -2
    # clades 0 and 15 sit on opposite sides of the root -> overdispersed
    assert bnti[0, 30] > 2 and bnti[1, 31] > 2
    np.testing.assert_allclose(bnti, bnti.T)
    np.testing.assert_allclose(np.diag(bnti), 0)
    assert np.all(np.abs(rc) <= 1)
    assert info['zero_variance_pairs'] == 0


def test_zero_null_variance_detected():
    # equal cophenetic distances: every null betaMNTD equals the observed
    # one; running-sum cancellation must not hide the zero variance
    n = 12
    D = 2.0 * (1 - np.eye(n))
    rng = np.random.default_rng(3)
    counts = rng.integers(0, 20, size=(6, n))
    counts[:, 0] += 1
    bnti, _, info = E.null_model_matrices(counts, D, iterations=999,
                                          random_seed=1)
    assert info['zero_variance_pairs'] == 15
    assert np.all(bnti == 0)


def test_reproducible_and_independent_of_n_jobs(clade_data):
    counts, D = clade_data
    a = E.null_model_matrices(counts, D, iterations=40, random_seed=7,
                              n_jobs=1)
    b = E.null_model_matrices(counts, D, iterations=40, random_seed=7,
                              n_jobs=2)
    c = E.null_model_matrices(counts, D, iterations=40, random_seed=8,
                              n_jobs=1)
    np.testing.assert_allclose(a[0], b[0], atol=1e-10)
    np.testing.assert_allclose(a[1], b[1])
    assert not np.allclose(a[0], c[0])


def test_input_errors():
    D = np.ones((3, 3)) - np.eye(3)
    with pytest.raises(ValueError):
        E.null_model_matrices(np.array([[1, 2, 0], [0, 0, 0]]), D)
    with pytest.raises(ValueError):
        E.null_model_matrices(np.array([[1, 2, 0], [0, 1, 1]]), D,
                              iterations=1)


def test_classify_thresholds():
    b = np.array([-2.01, 2.01, -2.0, 2.0, 0, 0, 0, 0])
    r = np.array([0, 0, 0.0, 0.0, 0.96, -0.96, 0.95, -0.95])
    got = list(E.classify(b, r))
    assert got == ['homogeneous_selection', 'variable_selection',
                   'drift', 'drift', 'dispersal_limitation',
                   'homogenizing_dispersal', 'drift', 'drift']
    # selection takes precedence over RC
    assert E.classify(3.0, -1.0) == 'variable_selection'


def test_holm():
    p = np.array([0.01, 0.04, np.nan, 0.03])
    np.testing.assert_allclose(E._holm(p), [0.03, 0.06, np.nan, 0.06])


def test_mantel_correlogram_detects_conserved_niches():
    tree, ids = two_clade_tree(n_per_clade=15)
    D = cophenetic_matrix(tree, ids)
    rng = np.random.default_rng(0)
    optima = np.r_[rng.normal(5, 0.2, 15), rng.normal(8, 0.2, 15)]
    res = E.mantel_correlogram(D, optima, n_classes=10, permutations=199)
    first = np.flatnonzero(res['tested'])[0]
    assert res['mantel_r'][first] > 0.5
    assert res['p_holm'][first] < 0.05

    res0 = E.mantel_correlogram(D, rng.permutation(optima), n_classes=10,
                                permutations=199, random_seed=1)
    first0 = np.flatnonzero(res0['tested'])[0]
    assert abs(res0['mantel_r'][first0]) < abs(res['mantel_r'][first])
