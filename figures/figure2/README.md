# Figure 2 — Transcript Segment Classification and Adjacent Segment Analysis

Plot scripts and the **summary data behind each panel** of Figure 2.
Original (per-segment / per-MST) data are not included; every TSV here is the
aggregated table the plot is drawn from, derived from the ScanMST prostate cancer results.

## Structure

```
figure2/
├── run_all.sh                 # regenerate all panels
├── mst_number/                # Fig 2b
├── transcript_segments/       # Fig 2c
├── peptide_distribution/      # Fig 2e
└── adjacent_segments/         # Fig 2f, 2g
```

## Panels

| Panel | Script | Data | Output |
|-------|--------|------|--------|
| 2b | `mst_number/mst_number_barplot.R` | `mst_number_barplot.tsv` | `mst_number_barplot.pdf` |
| 2c | `transcript_segments/tg_group_numbers_barplot.py` | `tg_group_numbers.tsv` | `tg_group_numbers_barplot.pdf` |
| 2e | `peptide_distribution/peptide_distribution_donut.R` | `peptide_distribution_donut.tsv` | `peptide_distribution_donut.pdf` |
| 2f | `adjacent_segments/segment_link_barplot.py` | `segment_link_counts.tsv` | `link_barplot.pdf` |
| 2g | `adjacent_segments/adjacent_segments_donut.R` | `adjacent_segments_distribution.tsv` | `adjacent_segments_distribution.pdf` |
| 2g | `adjacent_segments/link_subcategories_barplot.R` | `link_subcategories_distribution.tsv` | `link_subcategories_distribution.pdf` |

## Usage

```bash
bash run_all.sh            # PDFs written next to each TSV
bash run_all.sh out/       # or into one directory
PYTHON=python RSCRIPT=Rscript RSCRIPT_WEBR=Rscript bash run_all.sh   # custom interpreters
```

Each script can also be run alone: `<script> [input.tsv] [output.pdf]` (defaults to the
file names above, relative to the working directory).

## Dependencies

- Python: `pandas`, `matplotlib`
- R: `ggplot2`, `dplyr`, `tidyr`; `webr` + `ggforce` for the 2g donut
- Arial font

## Segment Categories

- **Canonical segment** — 5′/3′ fragments, internal fragments, alternative transcript ends
- **Splice-variant segment** — alternative splice sites, intron retention, exon skipping, mutually exclusive exons
- **Gene-fusion segment** — adjacent and non-adjacent fusions
- **Neo-segment** — intergenic, antisense, intronic

## Link Types (Adjacent Segments)

| Code | Description |
|------|-------------|
| ICRL | Intra-chromosomal, same strand |
| ICTL | Intra-chromosomal, opposite strand |
| ITPL | Inter-chromosomal, same strand |
| ITTL | Inter-chromosomal, opposite strand |
