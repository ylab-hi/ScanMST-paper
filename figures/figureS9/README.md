# Figure S9 — Supporting Evidence for MET-associated MSTs

Plot scripts and data behind panels a, d and e of Figure S9: ATAC-seq accessibility vs MET
expression, sashimi plots, and MET vs neo-segment split-read support.

## Structure

```
figureS9/
├── run_all.sh                               # regenerate all panels
├── ATAC-seq_expression_correlation_plot/    # Fig S9a
├── sashimi_plot/                            # Fig S9d
└── MET_Neo_comparison/                      # Fig S9e
```

## Panels

| Panel | Script | Data | Output |
|-------|--------|------|--------|
| S9a | `ATAC-seq_expression_correlation_plot/ATAC-seq_expression_correlation_plot.py` | `tcga_atac_rna_met_data.tsv` | `ATAC-seq_correlations.pdf` / `.png` |
| S9d | `sashimi_plot/sashimi.sh` (runs `ggsashimi.py`) | `input_bams.tsv`, `palette.txt`, 4 MET-locus BAMs | `sashimi_plot.pdf` |
| S9e | `MET_Neo_comparison/MET_Neo_barplot.py` | `MET_Neo_comparison.txt` | `MET_Neo_barplot.pdf` / `.png` |

## Usage

```bash
bash run_all.sh            # outputs written next to each input
bash run_all.sh out/       # or into one directory
PYTHON=python bash run_all.sh   # custom interpreter
```

The Python scripts can also be run alone: `<script> [input] [output.pdf]` (defaults to the
file names above, relative to the working directory); `bash sashimi_plot/sashimi.sh [out_prefix]`.

## Dependencies

- Python: `pandas`, `numpy`, `matplotlib`, `seaborn`, `scipy` (S9a), `pysam` (S9d)
- R on `PATH` for S9d: `ggplot2`, `gridExtra`, `data.table`, `gtable`
- Arial font
