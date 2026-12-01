"""Export the QIIME 2 artifacts to plain files that R can read.

Usage: python export_data.py <data_dir>
Writes counts.tsv (samples x features), tree.nwk (sheared to the table
features) and groups.tsv (sample -> body-site).
"""
import sys

import pandas as pd
import qiime2
import skbio
import biom

d = sys.argv[1]
table = qiime2.Artifact.load(f'{d}/rarefied_table.qza').view(biom.Table)
tree = qiime2.Artifact.load(f'{d}/rooted-tree.qza').view(skbio.TreeNode)
df = table.to_dataframe(dense=True).T.astype(int)
df = df.loc[:, df.sum() > 0]
df.index.name = 'sample'
df.to_csv(f'{d}/counts.tsv', sep='\t')
sheared = tree.shear(list(df.columns))
sheared.prune()
sheared.write(f'{d}/tree.nwk')
md = pd.read_csv(f'{d}/sample-metadata.tsv', sep='\t', index_col=0,
                 comment=None).drop('#q2:types', errors='ignore')
md.loc[df.index, ['body-site']].to_csv(f'{d}/groups.tsv', sep='\t')
print('samples x features:', df.shape)
