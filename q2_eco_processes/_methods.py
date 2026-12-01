"""QIIME 2 methods and pipelines."""

import warnings

import biom
import skbio

from ._engine import null_model_matrices
from ._util import table_to_counts, warn_uneven_depth, cophenetic_matrix


def calculate_null_models(table: biom.Table, tree: skbio.TreeNode,
                          iterations: int = 999, random_seed: int = 0,
                          n_jobs: int = 1
                          ) -> (skbio.DistanceMatrix, skbio.DistanceMatrix):
    counts, sample_ids, feature_ids = table_to_counts(table)
    warn_uneven_depth(counts)
    D = cophenetic_matrix(tree, feature_ids)
    beta_nti, rc_bray, info = null_model_matrices(
        counts, D, iterations=iterations, random_seed=random_seed,
        n_jobs=n_jobs)
    if info['zero_variance_pairs']:
        warnings.warn(
            '%d sample pair(s) had zero variance in the null betaMNTD '
            'distribution; their betaNTI was set to 0.'
            % info['zero_variance_pairs'], UserWarning)
    return (skbio.DistanceMatrix(beta_nti, ids=sample_ids),
            skbio.DistanceMatrix(rc_bray, ids=sample_ids))


def assembly_processes(ctx, table, tree, metadata=None, iterations=999,
                       random_seed=0, n_jobs=1, bnti_threshold=2.0,
                       rc_threshold=0.95):
    calc = ctx.get_action('eco_processes', 'calculate_null_models')
    summarize = ctx.get_action('eco_processes', 'summarize_processes')

    beta_nti, rc_bray = calc(table=table, tree=tree, iterations=iterations,
                             random_seed=random_seed, n_jobs=n_jobs)
    kwargs = dict(beta_nti=beta_nti, rc_bray=rc_bray,
                  bnti_threshold=bnti_threshold, rc_threshold=rc_threshold)
    if metadata is not None:
        kwargs['metadata'] = metadata
    viz, = summarize(**kwargs)
    return beta_nti, rc_bray, viz
