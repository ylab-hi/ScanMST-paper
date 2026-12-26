#!/usr/bin/env bash
# Regenerate all Figure S10 panels from the data in this directory.
# Usage: bash run_all.sh [out_dir]   (default: outputs are written next to each input)
# Interpreters can be overridden: PYTHON=... bash run_all.sh
# Panel b (ggsashimi) calls `R` from PATH (ggplot2, gridExtra, data.table, gtable).
set -euo pipefail

PYTHON=${PYTHON:-python}
export PYTHON

cd "$(dirname "$0")"
OUT=${1:-}
out() { if [[ -n "$OUT" ]]; then mkdir -p "$OUT"; echo "$OUT/$2"; else echo "$1/$2"; fi; }

bash sashimi_plot/sashimi.sh "$(out sashimi_plot sashimi_plot)"
"$PYTHON" MET_Neo_barplot/MET_Neo_barplot.py "$(out MET_Neo_barplot MET_Neo_barplot)"
