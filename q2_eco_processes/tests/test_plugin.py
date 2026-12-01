import os
import tempfile

import biom
import numpy as np
import pandas as pd
import pytest
import qiime2
import skbio

from q2_eco_processes._methods import calculate_null_models
from q2_eco_processes._summary import group_summary, pairwise_table
from q2_eco_processes._visualizers import (summarize_processes,
                                           phylogenetic_signal, nst)

from ._data import two_clade_tree, clade_tree, half_clade_communities


@pytest.fixture(scope='module')
def data():
    # 16 clades x 6 tips; samples 2c, 2c+1 from clade c.
    # Groups A-D each hold 4 neighbouring clades (8 samples).
    tree, ids = clade_tree(n_clades=16, tips_per_clade=6)
    counts = half_clade_communities(16, 6)
    sids = ['S%d' % k for k in range(counts.shape[0])]
    table = biom.Table(counts.T, observation_ids=ids, sample_ids=sids)
    clade = [g for g in 'ABCD' for _ in range(8)]
    ph = {'A': 5.0, 'B': 5.5, 'C': 7.5, 'D': 8.0}
    md = pd.DataFrame({'clade': clade, 'ph': [ph[c] for c in clade]},
                      index=pd.Index(sids, name='sample-id'))
    return table, tree, qiime2.Metadata(md)


def test_plugin_registration():
    from q2_eco_processes.plugin_setup import plugin
    assert set(plugin.actions) == {'calculate_null_models',
                                   'summarize_processes',
                                   'phylogenetic_signal',
                                   'assembly_processes', 'nst'}


def test_calculate_null_models_outputs(data):
    table, tree, _ = data
    bnti, rc = calculate_null_models(table, tree, iterations=49)
    assert isinstance(bnti, skbio.DistanceMatrix)
    assert bnti.shape == (32, 32)
    assert tuple(bnti.ids) == tuple(table.ids())
    assert tuple(rc.ids) == tuple(table.ids())


def test_missing_tips_raise(data):
    table, _, _ = data
    tree, _ = two_clade_tree(n_per_clade=3)
    with pytest.raises(ValueError, match='not tips of the phylogeny'):
        calculate_null_models(table, tree, iterations=19)


def test_relative_table_rejected(data):
    table, tree, _ = data
    rel = table.norm(axis='sample', inplace=False)
    with pytest.raises(ValueError, match='integer counts'):
        calculate_null_models(rel, tree, iterations=19)


def test_group_summary_within_group_and_sums():
    ids = ['a', 'b', 'c', 'd']
    b = np.array([[0, -3, 0, 0], [-3, 0, 0, 0], [0, 0, 0, 3],
                  [0, 0, 3, 0]], float)
    r = np.zeros((4, 4))
    groups = pd.Series({'a': 'g1', 'b': 'g1', 'c': 'g2', 'd': 'g2'})
    pairs = pairwise_table(b, r, ids, groups)
    assert len(pairs) == 6
    s = group_summary(pairs, groups)
    assert s.loc['g1', 'homogeneous_selection'] == 1.0
    assert s.loc['g2', 'variable_selection'] == 1.0
    assert s.loc['g1', 'n_pairs'] == 1
    procs = ['homogeneous_selection', 'variable_selection',
             'dispersal_limitation', 'homogenizing_dispersal', 'drift']
    np.testing.assert_allclose(s[procs].sum(axis=1), 1.0)
    np.testing.assert_allclose(s['deterministic'] + s['stochastic'], 1.0)


def test_summarize_processes_renders(data):
    table, tree, md = data
    bnti, rc = calculate_null_models(table, tree, iterations=49)
    with tempfile.TemporaryDirectory() as d:
        summarize_processes(d, bnti, rc, md.get_column('clade'))
        for f in ('index.html', 'process-summary.tsv',
                  'pairwise-processes.tsv', 'process-fractions.png',
                  'beta-nti-vs-rc-bray.png', 'beta-nti-by-group.png'):
            assert os.path.exists(os.path.join(d, f)), f
        s = pd.read_csv(os.path.join(d, 'process-summary.tsv'), sep='\t',
                        index_col=0)
        assert list(s.index) == ['All samples', 'A', 'B', 'C', 'D']
        # 4 of the 28 within-group pairs share a clade -> clustered
        for g in 'ABCD':
            assert s.loc[g, 'n_pairs'] == 28
            assert s.loc[g, 'homogeneous_selection'] > 0
        html = open(os.path.join(d, 'index.html')).read()
        assert 'np.float64' not in html


def test_summarize_processes_missing_metadata(data):
    table, tree, md = data
    bnti, rc = calculate_null_models(table, tree, iterations=19)
    sub = md.filter_ids(list(table.ids())[:5])
    with tempfile.TemporaryDirectory() as d:
        with pytest.raises(ValueError, match='missing from the metadata'):
            summarize_processes(d, bnti, rc, sub.get_column('clade'))


def test_phylogenetic_signal_renders(data):
    table, tree, md = data
    with tempfile.TemporaryDirectory() as d:
        phylogenetic_signal(d, table, tree, md.get_column('ph'),
                            n_classes=5, permutations=99)
        assert os.path.exists(os.path.join(d, 'index.html'))
        cg = pd.read_csv(os.path.join(d, 'mantel-correlogram.tsv'),
                         sep='\t')
        assert cg['tested'].any()


def test_pipeline_through_artifact_api(data):
    from qiime2.plugins import eco_processes
    table, tree, md = data
    t = qiime2.Artifact.import_data('FeatureTable[Frequency]', table)
    tr = qiime2.Artifact.import_data('Phylogeny[Rooted]', tree)
    res = eco_processes.pipelines.assembly_processes(
        table=t, tree=tr, metadata=md.get_column('clade'), iterations=19)
    assert str(res.beta_nti.type) == 'DistanceMatrix'
    assert str(res.visualization.type) == 'Visualization'


def test_nst_renders(data):
    table, _, md = data
    with tempfile.TemporaryDirectory() as d:
        nst(d, table, md.get_column('clade'), iterations=19)
        for f in ('index.html', 'nst-groups.tsv', 'nst-pairs.tsv',
                  'nst-by-group.png'):
            assert os.path.exists(os.path.join(d, f)), f
        g = pd.read_csv(os.path.join(d, 'nst-groups.tsv'), sep='\t',
                        index_col=0)
        assert list(g.index) == ['A', 'B', 'C', 'D']
        assert (g['n_pairs'] == 28).all()


def test_nst_without_metadata(data):
    table, _, _ = data
    with tempfile.TemporaryDirectory() as d:
        nst(d, table, metric='bray', abundance_weighted=False, iterations=19)
        g = pd.read_csv(os.path.join(d, 'nst-groups.tsv'), sep='\t',
                        index_col=0)
        assert list(g.index) == ['All samples']
        assert g.loc['All samples', 'n_pairs'] == 32 * 31 // 2
