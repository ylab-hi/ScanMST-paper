#!/usr/bin/env bash
# Figure S10b: sashimi plots of MET splicing (chr7:116,570,000-116,670,000) in matched
# CPTAC and TCGA normal / tumour RNA-seq BAMs (input_bams.tsv, palette.txt).
# Usage: bash sashimi.sh [out_prefix]   (default: sashimi_plot -> sashimi_plot.pdf here)
# ggsashimi.py needs pysam and calls `R` from PATH (ggplot2, gridExtra, data.table, gtable).
set -euo pipefail

PYTHON=${PYTHON:-python}
OUT_PREFIX=$(realpath -m "${1:-sashimi_plot}")

cd "$(dirname "$0")"
"$PYTHON" ggsashimi.py -b input_bams.tsv -c chr7:116570000-116670000 -o "$OUT_PREFIX" \
    --color-factor 3 --alpha 0.5 -M 60 --ann-height 1.2 -P palette.txt \
    --ymax-per-id "CPTAC_normal=400,TCGA_normal=100,CPTAC_tumor=400,ATCGA_tumor=100"
