from qiime2.plugin import (Plugin, Citations, Int, Float, Threads, Range,
                           MetadataColumn, Categorical, Numeric, Str, Bool,
                           Choices)
from q2_types.feature_table import FeatureTable, Frequency
from q2_types.tree import Phylogeny, Rooted
from q2_types.distance_matrix import DistanceMatrix
from qiime2.plugin import Visualization

import q2_eco_processes
from q2_eco_processes._methods import (calculate_null_models,
                                       assembly_processes)
from q2_eco_processes._visualizers import (summarize_processes,
                                           phylogenetic_signal, nst)

citations = Citations.load('citations.bib', package='q2_eco_processes')

plugin = Plugin(
    name='eco-processes',
    version=q2_eco_processes.__version__,
    website='https://labiomics.github.io/q2-eco-processes/',
    package='q2_eco_processes',
    user_support_text='https://github.com/LaBiOmicS/q2-eco-processes/issues',
    citations=[citations['stegen2013'], citations['stegen2015']],
    description=('Quantify the relative influence of selection, dispersal '
                 'and drift on community assembly with the betaNTI / '
                 'RCbray null-model framework of Stegen et al., and the '
                 'normalized stochasticity ratio (NST) of Ning et al.'),
    short_description='Community assembly processes (betaNTI / RCbray, '
                      'NST).',
)

_table_desc = ('Feature table of integer counts. Rarefying to an even depth '
               'first is recommended.')
_tree_desc = ('Rooted phylogeny with branch lengths containing every feature '
              'in the table.')
_iter_desc = ('Number of null-model randomisations used for both betaNTI and '
              'RCbray. 999 is the conventional value; use at least 99.')
_seed_desc = ('Seed for the random number generator. Results are identical '
              'for a given seed regardless of n_jobs.')
_jobs_desc = ('Number of worker processes ("auto" or 0 uses all CPUs). Each '
              'worker holds a copy of the features x features distance '
              'matrix.')
_bnti_t_desc = '|betaNTI| threshold for selection (Stegen et al. use 2).'
_rc_t_desc = '|RCbray| threshold for dispersal (Stegen et al. use 0.95).'
_md_desc = ('Categorical column defining groups. Each group is summarised '
            'from within-group sample pairs.')

plugin.methods.register_function(
    function=calculate_null_models,
    inputs={'table': FeatureTable[Frequency], 'tree': Phylogeny[Rooted]},
    parameters={
        'iterations': Int % Range(19, None),
        'random_seed': Int % Range(0, None),
        'n_jobs': Threads,
    },
    outputs=[('beta_nti', DistanceMatrix), ('rc_bray', DistanceMatrix)],
    input_descriptions={'table': _table_desc, 'tree': _tree_desc},
    parameter_descriptions={
        'iterations': _iter_desc,
        'random_seed': _seed_desc,
        'n_jobs': _jobs_desc,
    },
    output_descriptions={
        'beta_nti': ('Pairwise betaNTI (standardised effect size of '
                     'abundance-weighted betaMNTD against a taxa-shuffle null '
                     'model). Values can be negative: this is not a '
                     'dissimilarity, so do not use it for ordination.'),
        'rc_bray': ('Pairwise abundance-based Raup-Crick (RCbray) in [-1, 1]. '
                    'Positive values: more compositional turnover than '
                    'expected by chance.'),
    },
    name='Compute betaNTI and RCbray null-model matrices',
    description=('Computes the pairwise betaNTI (Stegen et al. 2012) and '
                 'RCbray (Chase et al. 2011, modified by Stegen et al. 2013) '
                 'matrices that underlie the five-process assembly '
                 'framework.'),
    citations=[citations['stegen2012'], citations['stegen2013'],
               citations['chase2011']],
)

plugin.visualizers.register_function(
    function=summarize_processes,
    inputs={'beta_nti': DistanceMatrix, 'rc_bray': DistanceMatrix},
    parameters={
        'metadata': MetadataColumn[Categorical],
        'bnti_threshold': Float % Range(0, None, inclusive_start=False),
        'rc_threshold': Float % Range(0, 1, inclusive_start=False,
                                      inclusive_end=False),
    },
    input_descriptions={
        'beta_nti': 'betaNTI matrix from calculate-null-models.',
        'rc_bray': 'RCbray matrix from calculate-null-models.',
    },
    parameter_descriptions={
        'metadata': _md_desc,
        'bnti_threshold': _bnti_t_desc,
        'rc_threshold': _rc_t_desc,
    },
    name='Summarize community assembly processes',
    description=('Classifies every sample pair into homogeneous selection, '
                 'variable selection, dispersal limitation, homogenizing '
                 'dispersal or drift, and reports the fraction of pairs in '
                 'each process overall and per group.'),
    citations=[citations['stegen2015']],
)

plugin.visualizers.register_function(
    function=phylogenetic_signal,
    inputs={'table': FeatureTable[Frequency], 'tree': Phylogeny[Rooted]},
    parameters={
        'metadata': MetadataColumn[Numeric],
        'max_features': Int % Range(10, None),
        'n_classes': Int % Range(3, None),
        'permutations': Int % Range(99, None),
        'random_seed': Int % Range(0, None),
    },
    input_descriptions={'table': _table_desc, 'tree': _tree_desc},
    parameter_descriptions={
        'metadata': 'Numeric environmental variable (e.g. pH, temperature).',
        'max_features': ('Use only the N features with the highest summed '
                         'relative abundance (memory and run time grow with '
                         'N squared).'),
        'n_classes': 'Number of equal-width phylogenetic distance classes.',
        'permutations': 'Permutations for each Mantel test.',
        'random_seed': 'Seed for the permutations.',
    },
    name='Phylogenetic signal in habitat preferences',
    description=('Mantel correlogram between phylogenetic distance and '
                 'differences in abundance-weighted environmental optima '
                 '(Stegen et al. 2012). Significant positive correlation at '
                 'short phylogenetic distances supports using betaNTI to '
                 'infer selection.'),
    citations=[citations['stegen2012']],
)

plugin.pipelines.register_function(
    function=assembly_processes,
    inputs={'table': FeatureTable[Frequency], 'tree': Phylogeny[Rooted]},
    parameters={
        'metadata': MetadataColumn[Categorical],
        'iterations': Int % Range(19, None),
        'random_seed': Int % Range(0, None),
        'n_jobs': Threads,
        'bnti_threshold': Float % Range(0, None, inclusive_start=False),
        'rc_threshold': Float % Range(0, 1, inclusive_start=False,
                                      inclusive_end=False),
    },
    outputs=[('beta_nti', DistanceMatrix), ('rc_bray', DistanceMatrix),
             ('visualization', Visualization)],
    input_descriptions={'table': _table_desc, 'tree': _tree_desc},
    parameter_descriptions={
        'metadata': _md_desc,
        'iterations': _iter_desc,
        'random_seed': _seed_desc,
        'n_jobs': _jobs_desc,
        'bnti_threshold': _bnti_t_desc,
        'rc_threshold': _rc_t_desc,
    },
    output_descriptions={
        'beta_nti': 'Pairwise betaNTI matrix.',
        'rc_bray': 'Pairwise RCbray matrix.',
        'visualization': 'Process summary.',
    },
    name='Community assembly processes (pipeline)',
    description=('Runs calculate-null-models followed by '
                 'summarize-processes.'),
)

plugin.visualizers.register_function(
    function=nst,
    inputs={'table': FeatureTable[Frequency]},
    parameters={
        'metadata': MetadataColumn[Categorical],
        'metric': Str % Choices(['jaccard', 'bray']),
        'abundance_weighted': Bool,
        'iterations': Int % Range(19, None),
        'random_seed': Int % Range(0, None),
        'n_jobs': Threads,
    },
    input_descriptions={'table': _table_desc},
    parameter_descriptions={
        'metadata': ('Categorical column defining groups. NST is computed '
                     'for each group from its within-group pairs; without '
                     'it, all samples form one group. Groups need at least '
                     '2 samples (6 or more recommended).'),
        'metric': ('Dissimilarity index. "jaccard" is the Ruzicka index '
                   'when abundance_weighted is true (the default of the NST '
                   'R package).'),
        'abundance_weighted': ('Use abundances (true) or presence/absence '
                               '(false).'),
        'iterations': _iter_desc,
        'random_seed': _seed_desc,
        'n_jobs': ('Number of worker processes ("auto" or 0 uses all '
                   'CPUs).'),
    },
    name='Normalized stochasticity ratio (NST)',
    description=('Taxonomic normalized stochasticity ratio (Ning et al. '
                 '2019), equivalent to tNST of the NST R package with the '
                 'default "PF" null model. NST > 0.5 indicates more '
                 'stochastic than deterministic assembly.'),
    citations=[citations['ning2019']],
)
