# Figure S10

Plot scripts and data behind panel b of Figure S10: sashimi plots of MET splicing in matched
CPTAC and TCGA normal / tumor RNA-seq.

## Structure

```
figureS10/
├── run_all.sh        # regenerate all panels
└── sashimi_plot/     # Fig S10b
```

## Panels

| Panel | Script | Data | Output |
|-------|--------|------|--------|
| S10b | `sashimi_plot/sashimi.sh` (runs `ggsashimi.py`) | `input_bams.tsv`, `palette.txt`, 4 MET-locus BAMs | `sashimi_plot.pdf` |

## Usage

```bash
bash run_all.sh            # outputs written next to each input
bash run_all.sh out/       # or into one directory
PYTHON=python bash run_all.sh   # custom interpreter
```

The panel can also be run alone: `bash sashimi_plot/sashimi.sh [out_prefix]`.

## Dependencies

- Python: `pysam`
- R on `PATH`: `ggplot2`, `gridExtra`, `data.table`, `gtable`
