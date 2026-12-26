# Figure S10

Plot scripts and data behind panels b and c of Figure S10: sashimi plots of MET splicing in
matched CPTAC and TCGA normal / tumor RNA-seq (b), and split-read support for fusion with the
Neo-segment vs. the MET gene (c).

## Structure

```
figureS10/
├── run_all.sh          # regenerate all panels
├── sashimi_plot/       # Fig S10b
└── MET_Neo_barplot/    # Fig S10c
```

## Panels

| Panel | Script | Data | Output |
|-------|--------|------|--------|
| S10b | `sashimi_plot/sashimi.sh` (runs `ggsashimi.py`) | `input_bams.tsv`, `palette.txt`, 4 MET-locus BAMs | `sashimi_plot.pdf` |
| S10c | `MET_Neo_barplot/MET_Neo_barplot.py` | `MET_Neo_comparison.txt` | `MET_Neo_barplot.pdf` |

## Usage

```bash
bash run_all.sh            # outputs written next to each input
bash run_all.sh out/       # or into one directory
PYTHON=python bash run_all.sh   # custom interpreter
```

Each panel can also be run alone: `bash sashimi_plot/sashimi.sh [out_prefix]` or
`python MET_Neo_barplot/MET_Neo_barplot.py [out_prefix]`.

## Dependencies

- Python: `pysam` (b); `matplotlib`, `numpy`, `pandas` (c)
- R on `PATH`: `ggplot2`, `gridExtra`, `data.table`, `gtable`
