#!/usr/bin/env bash
# Regenerate all Figure S3 panels (a-d) from the summary tables in this directory.
# Usage: bash run_all.sh [out_dir]   (default: PDFs are written next to each TSV)
# Interpreter can be overridden: PYTHON=... bash run_all.sh
set -euo pipefail

PYTHON=${PYTHON:-python}

cd "$(dirname "$0")"
OUT=${1:-}
out() { if [[ -n "$OUT" ]]; then mkdir -p "$OUT"; echo "$OUT/$2"; else echo "$1/$2"; fi; }

"$PYTHON" tsg_counts/tsg_counts_barplot.py \
    tsg_counts/tsg_counts_barplot.tsv "$(out tsg_counts tsg_counts_barplot.pdf)"
"$PYTHON" tsg_distributions/tsg_distribution_plot.py \
    tsg_distributions/node_number_distribution.tsv "$(out tsg_distributions node_number_distribution.pdf)" b
"$PYTHON" tsg_distributions/tsg_distribution_plot.py \
    tsg_distributions/path_number_distribution.tsv "$(out tsg_distributions path_number_distribution.pdf)" c
"$PYTHON" path_length/path_length_barplot.py \
    path_length/path_length_barplot.tsv "$(out path_length path_length_barplot.pdf)"
