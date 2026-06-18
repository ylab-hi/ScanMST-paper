# Peptide Distribution — Donut Chart

Donut chart showing the distribution of peptides across five segment categories.

## Script

- `doenut.R` — generates the donut chart using `ggplot2`

## Categories and Counts

| Category | Count |
|----------|-------|
| Canonical segment | 96 |
| Splice-variant segment | 84 |
| Neo-segment | 59 |
| Gene-fusion segment | 10 |
| Segment-segment junction | 3 |

## Output

The script renders directly to the R graphics device. Save manually or add a `ggsave()` call to export to PDF.

## Dependencies

- R: `webr`, `ggplot2`, `dplyr`
