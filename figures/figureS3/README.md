# Figure S3 — Transcript Segment Graph Statistics

This folder holds the plot scripts for Supplementary Figure 3.

## Structure

```
figureS3/
├── run_all.sh            # regenerate all panels
├── tsg_counts/           # Fig S3a
├── tsg_distributions/    # Fig S3b, S3c
└── path_length/          # Fig S3d
```

## Panels

| Panel | Script | Data | Output |
|-------|--------|------|--------|
| S3a | `tsg_counts/tsg_counts_barplot.py` | `tsg_counts_barplot.tsv` | `tsg_counts_barplot.pdf` |
| S3b | `tsg_distributions/tsg_distribution_plot.py` (`b`) | `node_number_distribution.tsv` | `node_number_distribution.pdf` |
| S3c | `tsg_distributions/tsg_distribution_plot.py` (`c`) | `path_number_distribution.tsv` | `path_number_distribution.pdf` |
| S3d | `path_length/path_length_barplot.py` | `path_length_barplot.tsv` | `path_length_barplot.pdf` |

## Usage

```bash
bash run_all.sh            # PDFs written next to each TSV
bash run_all.sh out/       # or into one directory
PYTHON=python bash run_all.sh   # custom interpreter
```

You can also run each script on its own: `<script> [input.tsv] [output.pdf]`. The defaults are the
file names in the table above, relative to the working directory. `tsg_distribution_plot.py` takes a third
argument, `b` or `c`, that selects the panel style. The default is `b`.

## Dependencies

- Python: `pandas`, `numpy`, `matplotlib`, `seaborn`
- Arial font

## Definitions

- **Transcript segment graph (TSG)**: a graph whose nodes are transcript segments and whose edges are segment links.
- **Single-link TSG**: TSG type `simple`. It has 2 segments and 1 path.
- **Multi-link TSG**: every other type (fan-in, fan-out, bipartite, homo, hetero, unique). It has ≥3 segments.
  `tsg_counts_barplot.tsv` also gives the per-type counts.
- **Node number (S3b)**: the number of segments in one TSG.
- **Path number (S3c)**: the number of paths in one TSG.
- **Path length (S3d)**: *L* = *n* − 1, where *n* is the number of segments in a path.
- **Samples**: LuCaP 35CR, VCaP, PC3, LNCaP, 22Rv1, DU145.
