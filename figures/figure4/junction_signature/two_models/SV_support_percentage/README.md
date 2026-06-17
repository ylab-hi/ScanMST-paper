# SV_support_percentage

Calculates and plots the percentage of junctions supported by concordant DNA-level structural variants, stratified by junction sequence signature category (microhomology, blunt_end, microinsertion).

## Files

| File | Description |
|------|-------------|
| `sv_percentage.R` | R script that reads `../data/combined_adjacent_sv_with_sv_details_one_corrected_with_diffs_with_mechanism.txt`, computes the fraction of `sv_support == "yes"` per `link_seq_category`, and produces a barplot ordered by signature type. |
| `sv_percentage.Rproj` | RStudio project file. |

## Usage

Open `sv_percentage.Rproj` in RStudio, or run:

```r
source("sv_percentage.R")
```

## Dependencies

- R
- ggplot2, dplyr, ggpattern
