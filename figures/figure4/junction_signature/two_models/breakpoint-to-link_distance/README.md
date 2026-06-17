# breakpoint-to-link_distance

Visualizes the distribution of distances between SV breakpoints and junction link coordinates, stratified by junction sequence signature (microhomology, blunt_end, microinsertion).

## Files

| File | Description |
|------|-------------|
| `link_SV_difference.R` | R script that reads `../data/combined_adjacent_sv_with_sv_details_one_corrected_with_diffs_with_mechanism.txt`, pivots link_sv_diff1/diff2 into a single column, and generates distribution plots using ggplot2/ggbeeswarm. |
| `link_SV_difference.Rproj` | RStudio project file. |

## Usage

Open `link_SV_difference.Rproj` in RStudio, or run:

```r
source("link_SV_difference.R")
```

## Dependencies

- R
- ggplot2, dplyr, tidyr, ggbeeswarm, scales, ggpattern
