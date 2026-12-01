#!/usr/bin/env bash
# Full validation: download data, compute R references, compare, benchmark.
#   ./run_all.sh [iterations] [workers]
# Needs two micromamba environments: qiime2-2026.10 (with this plugin
# installed) and r-eco-validation (R with picante, iCAMP, NST); see README.md.
set -euo pipefail
cd "$(dirname "$0")"
it="${1:-999}"; nw="${2:-4}"
PY="micromamba run -n qiime2-2026.10 python -I"
R="micromamba run -n r-eco-validation Rscript"
./fetch_data.sh data
$PY export_data.py data
$R reference.R data "$it" 2026 "$nw" 2>&1 | grep -v '^Now\|randomiz\|^----' || true
$PY compare.py data "$it" "$nw"
$R nst_replicates.R data "$it" 30 "$nw" 2>&1 | grep -v '^Now' || true
$PY nst_replicates.py data "$it" 30 "$nw"
$PY benchmark.py data "$it" "$nw"
$R bnti_replicates.R data "$it" 8 "$nw" 2>&1 | grep -v '^Now\|^----' || true
$PY bnti_replicates.py data "$it" 8 "$nw"
cp data/results.md RESULTS.md
echo "Report: RESULTS.md"
