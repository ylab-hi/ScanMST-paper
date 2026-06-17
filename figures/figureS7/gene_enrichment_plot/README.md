# gene_enrichment_plot

Ranked dot plots of MST-associated gene enrichment for chordoma cell line samples.

## Files

| File | Description |
|------|-------------|
| `all_cell_lines_enrichment.txt` | Per-sample gene enrichment results for all cell line samples |
| `cell_lines_enrichment_dotplot.py` | Python script that generates a multi-panel ranked dot plot for cell lines |

## Input format (`all_cell_lines_enrichment.txt`)

Tab-separated with one row per gene per sample. Columns are identical to the patient enrichment table in `figure7/gene_enrichment_plot/`:

| Column | Description |
|--------|-------------|
| `sample` | Cell line identifier (e.g. MUGCC1, UCH\*, UMChor1) |
| `gene` | Gene symbol |
| `observed` | Observed MST count overlapping the gene |
| `sample_total` | Total MSTs in that sample |
| `background` | Background count for the gene |
| `bg_total` | Total background MSTs |
| `expected` | Expected count under the null |
| `fold_enrichment` | Observed / expected |
| `pvalue` | Fisher's exact test p-value |
| `qvalue` | BH-adjusted q-value |
| `rank` | Enrichment rank within the sample (1 = most enriched) |

## Running

```bash
python cell_lines_enrichment_dotplot.py
```

Outputs `cell_lines_enrichment_dotplot.pdf` and `cell_lines_enrichment_dotplot.png` in the current directory.

## Plot description

- Each panel is one cell line sample, ordered by number of enriched genes (descending).
- X-axis: gene rank within the sample (largest q-value → rank 1, smallest → highest rank).
- Y-axis: −log₁₀(q-value) on a log scale.
- Red dashed line: q = 0.05 significance threshold.
- The top-ranked gene per sample is labelled; for UMChor1, KPNA1 and PBRM1 are highlighted instead.
