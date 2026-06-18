# Segment Link Annotation — Donut and Bar Plots (R)

Two R scripts that visualize the distribution and subcategory breakdown of adjacent segment links.

## Scripts

### `doenut_plot.R`
Donut chart of adjacent segment pair categories (`tg_pair_category`).

- Input: `../data/combined_adjacentTGs.txt`
- Output: `adjacent_segments_distribution.pdf`
- Categories shown: Gene-Neo, Intra-Gene, Inter-Gene, Neo-Neo

### `segment_link_annotation.R`
Horizontal bar chart of link subcategory counts (log10 x-axis), excluding Inter-Gene and Neo-Neo pairs.

- Input: `../data/combined_adjacentTGs.txt`
- Output: `link_subcategories_distribution.pdf`
- Subcategories: `3prime-neo-exon`, `5prime-neo-exon`, `tandem-exon`, `dispersed-exon`, `novel-exon-insertion`, `exon-recombination`

## Color Scheme

| Subcategory | Color |
|-------------|-------|
| `*-neo-exon` | `#8dd3c7` (teal) |
| All others | `#fdb462` (orange) |

## Dependencies

- R: `webr` (for `PieDonut`), `ggplot2`, `dplyr`

## Project File

- `segment_link_annotation.Rproj` — RStudio project file for this analysis
