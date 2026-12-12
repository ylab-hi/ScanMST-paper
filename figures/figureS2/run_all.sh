#!/usr/bin/env bash
# Regenerate all Figure S2 panels from the summary tables in this directory.
# Usage: bash run_all.sh [out_dir]   (default: PDFs are written next to each TSV)
# Interpreters can be overridden: PYTHON=... RSCRIPT=... bash run_all.sh
set -euo pipefail

PYTHON=${PYTHON:-python}
RSCRIPT=${RSCRIPT:-Rscript}

cd "$(dirname "$0")"
OUT=${1:-}
out() { if [[ -n "$OUT" ]]; then mkdir -p "$OUT"; echo "$OUT/$2"; else echo "$1/$2"; fi; }

"$PYTHON" saturation/saturation_lineplot.py \
    saturation/saturation_lineplot.tsv "$(out saturation saturation_lineplot.pdf)"
"$RSCRIPT" mst_number/mst_number_barplot.R \
    mst_number/mst_number_barplot.tsv "$(out mst_number mst_number_barplot.pdf)"
