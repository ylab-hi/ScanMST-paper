#!/usr/bin/env bash
# Regenerate all Figure S9 panels from the data in this directory.
# Usage: bash run_all.sh [out_dir]   (default: outputs are written next to each input)
# Interpreters can be overridden: PYTHON=... bash run_all.sh
set -euo pipefail

PYTHON=${PYTHON:-python}
export PYTHON

cd "$(dirname "$0")"
OUT=${1:-}
out() { if [[ -n "$OUT" ]]; then mkdir -p "$OUT"; echo "$OUT/$2"; else echo "$1/$2"; fi; }

"$PYTHON" ATAC-seq_expression_correlation_plot/ATAC-seq_expression_correlation_plot.py \
    ATAC-seq_expression_correlation_plot/tcga_atac_rna_met_data.tsv \
    "$(out ATAC-seq_expression_correlation_plot ATAC-seq_correlations.pdf)"
"$PYTHON" MET_Neo_comparison/MET_Neo_barplot.py \
    MET_Neo_comparison/MET_Neo_comparison.txt "$(out MET_Neo_comparison MET_Neo_barplot.pdf)"
