# gene_enrichment_plot

Ranked dot plots of MST-associated gene enrichment for chordoma patient samples.

## Files

| File | Description |
|------|-------------|
| `all_patients_enrichment.txt` | Per-sample gene enrichment results (observed counts, fold enrichment, p-value, q-value) for all patient samples |
| `metainfo.txt` | Patient clinical metadata including recurrence status, used for the heatmap annotation row |
| `enrichment_dotplot.py` | Python script that generates a multi-panel ranked dot plot with a recurrence heatmap below |

## Input format (`all_patients_enrichment.txt`)

Tab-separated with one row per gene per sample:

| Column | Description |
|--------|-------------|
| `sample` | Patient sample identifier |
| `gene` | Gene symbol |
| `observed` | Observed count of MSTs overlapping the gene |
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
python enrichment_dotplot.py
```

Outputs `enrichment_dotplot.pdf` and `enrichment_dotplot.png` in the current directory.

## Plot description

- Each panel (facet) is one patient sample, ordered by number of enriched genes (descending).
- X-axis: gene rank within the sample (largest q-value → rank 1, smallest → highest rank).
- Y-axis: −log₁₀(q-value) on a log scale.
- Red dashed line: q = 0.05 significance threshold.
- The top-ranked gene (lowest q-value) is labelled with an arrow.
- A heatmap row below the dot panels shows recurrence status (red = Yes, grey = No) for each patient.
