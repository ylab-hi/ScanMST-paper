#!/usr/bin/env bash
# Regenerate all Figure 7 panels from the summary tables in this directory.
# Usage: bash run_all.sh [out_dir]   (default: PDFs are written next to each TSV)
# Interpreters can be overridden: PYTHON=... RSCRIPT=... bash run_all.sh
set -euo pipefail

PYTHON=${PYTHON:-python}
RSCRIPT=${RSCRIPT:-Rscript}

cd "$(dirname "$0")"
OUT=${1:-}
out() { if [[ -n "$OUT" ]]; then mkdir -p "$OUT"; echo "$OUT/$2"; else echo "$1/$2"; fi; }

"$RSCRIPT" mst_number/mst_number_barplot.R \
    mst_number/mst_number_barplot.tsv "$(out mst_number mst_number_barplot.pdf)"
"$PYTHON" segment_link_annotation/segment_link_annotation_barplot.py \
    segment_link_annotation/segment_link_annotation_barplot.tsv \
    "$(out segment_link_annotation segment_link_annotation_barplot.pdf)"
"$RSCRIPT" segment_link_annotation/segment_link_annotation_donut.R \
    segment_link_annotation/segment_link_annotation_donut.tsv \
    "$(out segment_link_annotation segment_link_annotation_donut.pdf)"
"$PYTHON" enrichment/enrichment_dotplot.py \
    enrichment/enrichment_dotplot.tsv "$(out enrichment enrichment_dotplot.pdf)"
"$RSCRIPT" met_expression/met_expression_barplot.R \
    met_expression/MET_expression.cpm.txt "$(out met_expression met_expression_barplot.pdf)"
