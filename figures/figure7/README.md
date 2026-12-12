# Figure 7 — MSTs in Chordoma Patient Tumours

Plot scripts and the **summary data behind each panel** of Figure 7 (18 chordoma patients).

## Structure

```
figure7/
├── run_all.sh                    # regenerate all panels
├── mst_number/                   # Fig 7a
├── segment_link_annotation/      # Fig 7b
├── enrichment/                   # Fig 7c
└── met_expression/               # Fig 7g
```

## Panels

| Panel | Script | Data | Output |
|-------|--------|------|--------|
| 7a | `mst_number/mst_number_barplot.R` | `mst_number_barplot.tsv` | `mst_number_barplot.pdf` |
| 7b | `segment_link_annotation/segment_link_annotation_barplot.py` | `segment_link_annotation_barplot.tsv` | `segment_link_annotation_barplot.pdf` |
| 7b | `segment_link_annotation/segment_link_annotation_donut.R` | `segment_link_annotation_donut.tsv` | `segment_link_annotation_donut.pdf` |
| 7c | `enrichment/enrichment_dotplot.py` | `enrichment_dotplot.tsv` | `enrichment_dotplot.pdf` / `.png` |
| 7g | `met_expression/met_expression_barplot.R` | `MET_expression.cpm.txt` | `met_expression_barplot.pdf` |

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
- R: `ggplot2`, `dplyr`, `tidyr`
- Arial font

## Definitions

- **MST** — multi-segment transcript; panel 7a splits MSTs into 2 segments vs >2 segments.
- **Segment link annotation (7b)** — `Gene-Neo`, `Neo-Neo`, `Inter-Gene`, `Intra-Gene`.
- **Enrichment (7c)** — MST-associated gene enrichment, adjusted for gene expression; FDR threshold 0.05; patients ordered by number of genes hit by ≥1 MST.
- **MET expression (7g)** — Iso-Seq gene counts per million; Chord20c (red) vs other patients (gray).
