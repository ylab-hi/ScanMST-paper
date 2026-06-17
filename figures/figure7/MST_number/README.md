# MST_number

Bar plots showing the number of multi-segment transcripts (MSTs) detected per sample across chordoma patients and cell lines.

## Files

| File | Description |
|------|-------------|
| `MST_counts.txt` | Input table with per-sample MST counts and sample type (Patient / Cell_line) |
| `MST_number_all_samples.R` | R script that generates the two bar plots |

## Input format (`MST_counts.txt`)

Tab-separated with three columns:

| Column | Description |
|--------|-------------|
| `Sample` | Sample identifier |
| `Type` | `Patient` or `Cell_line` |
| `MST_Count` | Number of MSTs detected in that sample |

## Running

```r
Rscript MST_number_all_samples.R
```

Requires `ggplot2` and `dplyr`. Outputs are written to the current directory.
