#!/usr/bin/env bash
# Download the QIIME 2 "Moving Pictures" tutorial data used for validation.
# Real 16S rRNA data (Caporaso et al. 2011): 4 body sites, rarefied table.
set -euo pipefail
out="${1:-data}"
mkdir -p "$out"
base=https://moving-pictures-tutorial.readthedocs.io/en/latest/data/moving-pictures
curl -fsSL -o "$out/rarefied_table.qza" "$base/diversity-core-metrics-phylogenetic/rarefied_table.qza"
curl -fsSL -o "$out/rooted-tree.qza" "$base/rooted-tree.qza"
curl -fsSL -o "$out/sample-metadata.tsv" https://data.qiime2.org/2025.4/tutorials/moving-pictures/sample_metadata.tsv
# The tutorial URLs track the latest QIIME 2 release; fail if the files
# differ from those used for the published validation.
( cd "$out" && sha256sum -c - <<'SUMS'
a41208d25e481e0f55604f1c03be5e1c63f8e012ecc96de04ca3ff0a810030b3  rarefied_table.qza
7df9fb185e0f4d9abf796dbf1e91a878e34d01b3920b1f59d1d3ef8d4883b59d  rooted-tree.qza
9dbfbedd90776d77c431faa914d81b0d6299fff10c364216dbcd5c6df5382cc9  sample-metadata.tsv
SUMS
)
echo "data saved in $out/"
