# readthrough_VS_splicing

Compares junction category composition (ICTL, ICRL) between readthrough and splicing mechanisms using a stacked barplot.

## Files

| File | Description |
|------|-------------|
| `jump_comp.R` | R script that reads `combined_adjacent_sv_with_mechanism.txt`, filters to ICTL/ICRL junctions with a valid mechanism label, and generates a comparative stacked barplot using ggplot2 and related packages. |
| `jump_comp.Rproj` | RStudio project file. |
| `combined_adjacent_sv_with_mechanism.txt` | Input data: junction table with mechanism labels. |

## Usage

Open `jump_comp.Rproj` in RStudio, or run:

```r
source("jump_comp.R")
```

## Dependencies

- R
- ggplot2, dplyr, ggcharts, webr, ggpattern, tidyverse, scales, ggbeeswarm
