# Figure 2 — Transcript Segment Classification and Adjacent Segment Analysis

This directory contains scripts and data for generating Figure 2 panels of the ScanMST paper.

## Structure

```
figure2/
├── peptide_distribution/          # Donut chart of peptide/segment type distribution
├── transcript_segments/           # Classification and counts of transcript segments
│   ├── data/                      # Input: combined_TGs.txt
│   └── transcript_segment_classification/  # Grouped bar plot by segment supergroup
└── adjacent_segments/             # Analysis of adjacent transcript segment pairs
    ├── data/                      # Input: combined_adjacentTGs.txt, segment_link.data.txt
    ├── segment_link_annotation/   # Donut + bar plots of link subcategories (R)
    └── segment_link_classification/ # Grouped bar plot by link type and subtype (Python)
```

## Panels

| Subfolder | Script | Output | Description |
|-----------|--------|--------|-------------|
| `peptide_distribution` | `doenut.R` | donut chart (PDF) | Distribution of segment categories across peptides |
| `transcript_segments/transcript_segment_classification` | `tg_group_numbers_barplot.py` | `tg_group_numbers_barplot.pdf` | Counts per segment group, grouped by supergroup |
| `adjacent_segments/segment_link_annotation` | `doenut_plot.R` | `adjacent_segments_distribution.pdf` | Donut chart of adjacent segment pair categories |
| `adjacent_segments/segment_link_annotation` | `segment_link_annotation.R` | `link_subcategories_distribution.pdf` | Bar chart of link subcategory counts (log10 scale) |
| `adjacent_segments/segment_link_classification` | `plot.py` | `link_barplot.pdf` | Grouped bar chart of link subtypes by link type |

## Segment Categories

- **Canonical segment** — standard transcript fragments (5′, internal, 3′, alternative end)
- **Splice-variant segment** — alternative splice sites, intron retention, exon skipping, mutually exclusive exons
- **Gene-fusion segment** — adjacent and non-adjacent fusion events
- **Neo-segment** — intergenic, antisense, and intronic novel segments

## Link Types (Adjacent Segments)

| Code | Description |
|------|-------------|
| ICRL | Intra-chromosomal, same strand |
| ICTL | Intra-chromosomal, opposite strand |
| ITPL | Inter-chromosomal, same strand |
| ITTL | Inter-chromosomal, opposite strand |
