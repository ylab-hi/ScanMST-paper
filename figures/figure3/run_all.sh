#!/usr/bin/env bash
# Regenerate all Figure 3 panels from the data tables in this directory.
# Usage: bash run_all.sh [out_dir]   (default: PDFs are written next to each TSV)
# Interpreter can be overridden: RSCRIPT=... bash run_all.sh
set -euo pipefail

RSCRIPT=${RSCRIPT:-Rscript}

cd "$(dirname "$0")"
OUT=${1:-}
out() { if [[ -n "$OUT" ]]; then mkdir -p "$OUT"; echo "$OUT/$2"; else echo "$1/$2"; fi; }

"$RSCRIPT" dock2_expression/dock2_expression_boxplot.R \
    dock2_expression/dock2_expression_boxplot.tsv "$(out dock2_expression dock2_expression_boxplot.pdf)"
