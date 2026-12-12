# Transcript Segment Link Annotation (Fig 7b)

| Script | Data (columns) | Output |
|--------|----------------|--------|
| `segment_link_annotation_barplot.py` | `segment_link_annotation_barplot.tsv` (`sample`, `label`, `<category>_n`, `<category>_pct`) | `segment_link_annotation_barplot.pdf` — per-patient stacked percentages, sorted by Gene-Neo |
| `segment_link_annotation_donut.R` | `segment_link_annotation_donut.tsv` (`tg_pair_category`, `count`, `ratio`) | `segment_link_annotation_donut.pdf` — donut pooled over all patients |

Categories: Gene-Neo, Neo-Neo, Inter-Gene, Intra-Gene.
