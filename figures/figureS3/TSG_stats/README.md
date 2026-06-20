# TSG_stats — Transcript Segment Graph Statistics

Plots three panels summarizing structural statistics of transcript segment graphs (TSGs) across cell samples.

## Files

| File | Description |
|------|-------------|
| `graph_number_per_sample.R` | R script; counts distinct TSGs per cell and outputs `graph_number_distribution.pdf` |
| `graph_number_per_sample.Rproj` | RStudio project file |
| `plot_distributions.py` | Python script; plots distributions of path number and segment (node) number per TSG |
| `data/combined_TSG_stats.txt` | Tab-separated input data (~299 rows); columns: `gene_id`, `node_num`, `path_number`, `graph_size`, `cell_name` |

## Output Figures

| Figure | Script | Description |
|--------|--------|-------------|
| `graph_number_distribution.pdf` | `graph_number_per_sample.R` | Bar plot of TSG count per cell sample, ordered descending |
| `path_number_distribution.pdf` | `plot_distributions.py` | Histogram of path counts per TSG (bins 1–800) |
| `node_number_distribution.pdf` | `plot_distributions.py` | Histogram of segment (node) counts per TSG (bins 2–600) |

## Usage

```bash
# R script (from RStudio or CLI)
Rscript graph_number_per_sample.R

# Python script
python plot_distributions.py
```

## Dependencies

- R packages: `ggplot2`, `dplyr`, `ggcharts`
- Python packages: `pandas`, `numpy`, `matplotlib`, `seaborn`
