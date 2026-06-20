# path_length — Path Length Distribution

Plots the distribution of path lengths across transcript segment graphs, with a log-scaled y-axis to capture the wide dynamic range.

## Files

| File | Description |
|------|-------------|
| `path_length.R` | Main R script; reads `data/combined_path_length.txt` and outputs `path_length_distribution.pdf` |
| `path_length.Rproj` | RStudio project file |
| `data/combined_path_length.txt` | Tab-separated input data (~4,063 rows); columns: `trx_id`, `path_length`, `cell_name` |

## Usage

Open `path_length.Rproj` in RStudio, or run from the command line:

```bash
Rscript path_length.R
```

Output: `path_length_distribution.pdf`

## Dependencies

- R packages: `ggplot2`, `dplyr`, `ggcharts`
