# ATAC-seq vs MET Expression Correlation (Fig S8a)

Multi-panel scatter plots of ATAC-seq peak intensity versus MET RNA-seq normalized expression across TCGA cohorts, with Pearson correlation coefficients and 95% confidence intervals.

## Files

| File | Description |
|------|-------------|
| `tcga_atac_rna_met_data.tsv` | Input table with ATAC peak intensities and MET expression values per sample across TCGA cohorts |
| `ATAC-seq_expression_correlation_plot.py` | Python script that generates the multi-panel correlation plot |

## Input format (`tcga_atac_rna_met_data.tsv`)

Tab-separated with one row per sample per peak:

| Column | Description |
|--------|-------------|
| `peak` | TCGA ATAC-seq peak identifier (e.g. `KIRP_60505`) |
| `cohort` | TCGA cancer cohort |
| `atac` | ATAC-seq peak intensity |
| `exp` | MET normalized RNA-seq expression |

## Running

```bash
python ATAC-seq_expression_correlation_plot.py [tcga_atac_rna_met_data.tsv] [ATAC-seq_correlations.pdf]
```

Writes `ATAC-seq_correlations.pdf` and a `.png` next to it (defaults relative to the current directory).

## Peaks plotted

Seven ATAC-seq peaks near MET exons are plotted, spanning the region chr7:116,628,870–116,717,068:

| Peak ID | Genomic region | MET exon |
|---------|---------------|----------|
| KIRP_60505 | chr7:116628870-116629371 | E1 |
| KIRP_60508 | chr7:116630774-116631275 | E1 |
| KIRP_60515 | chr7:116653144-116653645 | E2 |
| KIRP_60547 | chr7:116687848-116688349 | E3 |
| MESO_33446 | chr7:116691636-116692137 | E3 |
| KIRP_60563 | chr7:116706524-116707025 | E4 |
| KIRP_60573 | chr7:116716567-116717068 | E5 |

Each panel shows a regression line with 95% CI ribbon; points are coloured by TCGA cohort.
