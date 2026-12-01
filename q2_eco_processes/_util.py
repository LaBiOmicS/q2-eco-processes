"""Input validation shared by the QIIME 2 actions."""

import warnings

import numpy as np

# Above this many features the dense cophenetic matrix gets large
# (n^2 * 8 bytes: 20 000 features ~ 3.2 GB).
LARGE_FEATURE_WARNING = 15000
DEPTH_RATIO_WARNING = 1.1


def table_to_counts(table):
    """biom.Table -> (counts[n_samples, n_features] int64, sample_ids,
    feature_ids), dropping features that are absent from every sample."""
    data = table.matrix_data.toarray().T  # samples x features
    if not np.allclose(data, np.round(data)) or (data < 0).any():
        raise ValueError(
            'The feature table must contain non-negative integer counts '
            '(FeatureTable[Frequency]). Relative-abundance tables cannot be '
            'used with the abundance-based Raup-Crick null model.')
    counts = np.round(data).astype(np.int64)
    sample_ids = list(table.ids(axis='sample'))
    feature_ids = list(table.ids(axis='observation'))

    keep = counts.sum(axis=0) > 0
    counts = counts[:, keep]
    feature_ids = [f for f, k in zip(feature_ids, keep) if k]

    empty = [s for s, d in zip(sample_ids, counts.sum(axis=1)) if d == 0]
    if empty:
        raise ValueError(
            '%d sample(s) have zero reads (e.g. %s). Remove them with '
            '`qiime feature-table filter-samples` first.'
            % (len(empty), ', '.join(map(str, empty[:5]))))
    if len(sample_ids) < 2:
        raise ValueError('At least 2 samples are required.')
    if len(feature_ids) < 2:
        raise ValueError('At least 2 features with non-zero counts are '
                         'required.')
    return counts, sample_ids, feature_ids


def warn_uneven_depth(counts):
    depth = counts.sum(axis=1)
    ratio = depth.max() / depth.min()
    if ratio > DEPTH_RATIO_WARNING:
        warnings.warn(
            'Sequencing depth differs across samples (max/min = %.2f). '
            'Bray-Curtis on raw counts and the Raup-Crick null model are '
            'sensitive to library size; rarefying the table first '
            '(`qiime feature-table rarefy`) is recommended.' % ratio,
            UserWarning)


def cophenetic_matrix(tree, feature_ids):
    """Tip-to-tip distances for ``feature_ids`` (in that order).

    Every feature must be a tip of the tree and every branch must have a
    length.
    """
    tips = {t.name for t in tree.tips()}
    missing = [f for f in feature_ids if f not in tips]
    if missing:
        raise ValueError(
            '%d feature(s) in the table are not tips of the phylogeny '
            '(e.g. %s). Filter the table to the features present in the '
            'tree, or rebuild the tree from the same representative '
            'sequences.' % (len(missing), ', '.join(missing[:5])))
    if len(feature_ids) > LARGE_FEATURE_WARNING:
        gb = len(feature_ids) ** 2 * 8 / 1e9
        warnings.warn(
            '%d features: the cophenetic distance matrix alone needs '
            '~%.1f GB of RAM per worker. Consider filtering rare features.'
            % (len(feature_ids), gb), UserWarning)

    sheared = tree.shear(feature_ids)
    for node in sheared.postorder(include_self=False):
        if node.length is None:
            raise ValueError('The phylogeny has branches without length; '
                             'betaMNTD requires branch lengths.')
    dm = sheared.tip_tip_distances(endpoints=feature_ids)
    D = dm.filter(feature_ids).data.astype(float)
    return D
