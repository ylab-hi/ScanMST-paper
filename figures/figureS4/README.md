# Figure S4 — Transcript Segment Graph Statistics

This folder holds the plot scripts for Supplementary Figure 4.

## Structure

```
figureS4/
├── run_all.sh            # regenerate all panels
├── tsg_counts/           # Fig S4a
├── tsg_distributions/    # Fig S4b, S4c
└── path_length/          # Fig S4d
```

## Panels

| Panel | Script | Data | Output |
|-------|--------|------|--------|
| S4a | `tsg_counts/tsg_counts_barplot.py` | `tsg_counts_barplot.tsv` | `tsg_counts_barplot.pdf` |
| S4b | `tsg_distributions/tsg_distribution_plot.py` (`b`) | `node_number_distribution.tsv` | `node_number_distribution.pdf` |
| S4c | `tsg_distributions/tsg_distribution_plot.py` (`c`) | `path_number_distribution.tsv` | `path_number_distribution.pdf` |
| S4d | `path_length/path_length_barplot.py` | `path_length_barplot.tsv` | `path_length_barplot.pdf` |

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
- **Node number (S4b)**: the number of segments in one TSG.
- **Path number (S4c)**: the number of paths in one TSG.
- **Path length (S4d)**: *L* = *n* − 1, where *n* is the number of segments in a path.
- **Samples**: LuCaP 35CR, VCaP, PC3, LNCaP, 22Rv1, DU145.
