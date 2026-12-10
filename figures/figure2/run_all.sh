#!/usr/bin/env bash
# Regenerate all Figure 2 panels from the summary tables in this directory.
# Usage: bash run_all.sh [out_dir]   (default: PDFs are written next to each TSV)
# Interpreters can be overridden: PYTHON=... RSCRIPT=... RSCRIPT_WEBR=... bash run_all.sh
set -euo pipefail

PYTHON=${PYTHON:-/projects/b1171/twp7981/bin/mambaforge/envs/bio/bin/python}
RSCRIPT=${RSCRIPT:-/projects/b1171/twp7981/bin/mambaforge/envs/R/bin/Rscript}
RSCRIPT_WEBR=${RSCRIPT_WEBR:-/projects/b1171/twp7981/bin/mambaforge/envs/webr/bin/Rscript}

cd "$(dirname "$0")"
OUT=${1:-}
out() { if [[ -n "$OUT" ]]; then mkdir -p "$OUT"; echo "$OUT/$2"; else echo "$1/$2"; fi; }

"$RSCRIPT" mst_number/mst_number_barplot.R \
    mst_number/mst_number_barplot.tsv "$(out mst_number mst_number_barplot.pdf)"
"$PYTHON" transcript_segments/tg_group_numbers_barplot.py \
    transcript_segments/tg_group_numbers.tsv "$(out transcript_segments tg_group_numbers_barplot.pdf)"
"$RSCRIPT" peptide_distribution/peptide_distribution_donut.R \
    peptide_distribution/peptide_distribution_donut.tsv "$(out peptide_distribution peptide_distribution_donut.pdf)"
"$PYTHON" adjacent_segments/segment_link_barplot.py \
    adjacent_segments/segment_link_counts.tsv "$(out adjacent_segments link_barplot.pdf)"
"$RSCRIPT_WEBR" adjacent_segments/adjacent_segments_donut.R \
    adjacent_segments/adjacent_segments_distribution.tsv "$(out adjacent_segments adjacent_segments_distribution.pdf)"
"$RSCRIPT" adjacent_segments/link_subcategories_barplot.R \
    adjacent_segments/link_subcategories_distribution.tsv "$(out adjacent_segments link_subcategories_distribution.pdf)"
