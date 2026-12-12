#!/usr/bin/env bash
# Regenerate all Figure 4 panels from the plot tables in this directory.
# Usage: bash run_all.sh [out_dir]   (default: PDFs are written next to each TSV)
# Interpreters can be overridden: PYTHON=... RSCRIPT=... WEBLOGO=... bash run_all.sh
set -euo pipefail

PYTHON=${PYTHON:-python}
RSCRIPT=${RSCRIPT:-Rscript}

cd "$(dirname "$0")"
OUT=${1:-}
out() { if [[ -n "$OUT" ]]; then mkdir -p "$OUT"; echo "$OUT/$2"; else echo "$1/$2"; fi; }

"$PYTHON" junction_signature_length/junction_signature_length_barplot.py \
    junction_signature_length/junction_signature_length.tsv \
    "$(out junction_signature_length junction_signature_length.pdf)"
"$RSCRIPT" sv_support_percentage/sv_support_percentage_barplot.R \
    sv_support_percentage/sv_support_percentage.tsv \
    "$(out sv_support_percentage sv_support_percentage.pdf)"
"$RSCRIPT" breakpoint_link_distance/breakpoint_link_distance_density.R \
    breakpoint_link_distance/breakpoint_link_distance.tsv \
    "$(out breakpoint_link_distance breakpoint_link_distance.pdf)"
"$RSCRIPT" natural_vs_effective_distance/natural_vs_effective_distance_boxplot.R \
    natural_vs_effective_distance/natural_vs_effective_distance.tsv \
    "$(out natural_vs_effective_distance natural_vs_effective_distance.pdf)"
for logo in splicing_5prime splicing_3prime readthrough_5prime readthrough_3prime; do
    "$PYTHON" sequence_logos/sequence_logo.py \
        "sequence_logos/${logo}.tsv" "$(out sequence_logos "${logo}.pdf")"
done
