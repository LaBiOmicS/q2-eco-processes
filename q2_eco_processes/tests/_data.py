"""Synthetic data with known structure for the tests."""

import io

import numpy as np
import skbio


def two_clade_tree(n_per_clade=20, tip_len=0.05, stem_len=1.0):
    """Two deep clades (A, B) of ``n_per_clade`` star-like tips each."""
    a = ','.join('A%d:%g' % (k, tip_len) for k in range(n_per_clade))
    b = ','.join('B%d:%g' % (k, tip_len) for k in range(n_per_clade))
    nwk = '((%s):%g,(%s):%g);' % (a, stem_len, b, stem_len)
    tree = skbio.TreeNode.read(io.StringIO(nwk))
    ids = ['A%d' % k for k in range(n_per_clade)] + \
        ['B%d' % k for k in range(n_per_clade)]
    return tree, ids


def clade_communities(n_per_clade=20, depth=1000, seed=0):
    """Four samples: two built from disjoint halves of clade A, two from
    disjoint halves of clade B. Same depth and richness everywhere."""
    rng = np.random.default_rng(seed)
    n = 2 * n_per_clade
    h = n_per_clade // 2
    blocks = [range(0, h), range(h, n_per_clade),
              range(n_per_clade, n_per_clade + h), range(n_per_clade + h, n)]
    counts = np.zeros((4, n), dtype=np.int64)
    for i, blk in enumerate(blocks):
        blk = list(blk)
        counts[i, blk] = rng.multinomial(depth - len(blk),
                                         np.ones(len(blk)) / len(blk)) + 1
    return counts


def clade_tree(n_clades=16, tips_per_clade=8, tip_len=0.05, inner_len=1.0):
    """Balanced tree of ``n_clades`` (power of 2) star clades.

    Tip ids are ``C<clade>_<tip>``.
    """
    nodes = ['(%s)' % ','.join('C%d_%d:%g' % (c, t, tip_len)
                               for t in range(tips_per_clade))
             for c in range(n_clades)]
    while len(nodes) > 1:
        nodes = ['(%s:%g,%s:%g)' % (nodes[k], inner_len, nodes[k + 1],
                                    inner_len)
                 for k in range(0, len(nodes), 2)]
    tree = skbio.TreeNode.read(io.StringIO(nodes[0] + ';'),
                               convert_underscores=False)
    ids = ['C%d_%d' % (c, t) for c in range(n_clades)
           for t in range(tips_per_clade)]
    return tree, ids


def half_clade_communities(n_clades=16, tips_per_clade=8, depth=1000,
                           seed=0):
    """Two samples per clade, each made of a disjoint half of its tips.

    Sample ``2c`` and ``2c + 1`` come from clade ``c``.
    """
    rng = np.random.default_rng(seed)
    n = n_clades * tips_per_clade
    h = tips_per_clade // 2
    counts = np.zeros((2 * n_clades, n), dtype=np.int64)
    for c in range(n_clades):
        for half in range(2):
            start = c * tips_per_clade + half * h
            blk = np.arange(start, start + h)
            counts[2 * c + half, blk] = rng.multinomial(
                depth - h, np.ones(h) / h) + 1
    return counts
