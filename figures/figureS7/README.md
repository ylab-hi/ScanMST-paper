# Figure S7 — MSTs in Chordoma Cell Lines

Plot scripts of Figure S7 (5 chordoma cell lines:
U-CH14, U-CH7, UM-Chor1, MUG-CC1, U-CH2).

## Structure

```
figureS7/
├── run_all.sh                    # regenerate all panels
├── mst_number/                   # Fig S7a
├── segment_link_annotation/      # Fig S7b
└── enrichment/                   # Fig S7c
```

## Panels

| Panel | Script | Data | Output |
|-------|--------|------|--------|
| S7a | `mst_number/mst_number_barplot.R` | `mst_number_barplot.tsv` | `mst_number_barplot.pdf` |
| S7b | `segment_link_annotation/segment_link_annotation_barplot.py` | `segment_link_annotation_barplot.tsv` | `segment_link_annotation_barplot.pdf` |
| S7b | `segment_link_annotation/segment_link_annotation_donut.R` | `segment_link_annotation_donut.tsv` | `segment_link_annotation_donut.pdf` |
| S7c | `enrichment/enrichment_dotplot.py` | `enrichment_dotplot.tsv` | `enrichment_dotplot.pdf` / `.png` |

## Usage

```bash
bash run_all.sh            # PDFs written next to each TSV
bash run_all.sh out/       # or into one directory
PYTHON=python RSCRIPT=Rscript bash run_all.sh   # custom interpreters
```

Each script can also be run alone: `<script> [input] [output.pdf]` (defaults to the
file names above, relative to the working directory).

## Dependencies

- Python: `pandas`, `numpy`, `matplotlib`
- R: `ggplot2`, `dplyr`
- Arial font

## Definitions

- **MST** — multi-segment transcript; panel S7a splits MSTs into 2 segments vs >2 segments.
- **Segment link annotation (S7b)** — `Gene-Neo`, `Neo-Neo`, `Inter-Gene`, `Intra-Gene`.
- **Enrichment (S7c)** — MST-associated gene enrichment, adjusted for gene expression; FDR threshold 0.05; cell lines ordered by number of genes hit by ≥1 MST.
