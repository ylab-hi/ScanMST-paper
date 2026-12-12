# Figure S2 — Supporting-read Saturation and MST Numbers in Reference Samples

Plot scripts and the data of Supplementary Figure 2 (panels d and e).
plot is drawn from.

## Structure

```
figureS2/
├── run_all.sh        # regenerate all panels
├── saturation/       # Fig S2d
└── mst_number/       # Fig S2e
```

## Panels

| Panel | Script | Data | Output |
|-------|--------|------|--------|
| S2d | `saturation/saturation_lineplot.py` | `saturation_lineplot.tsv` | `saturation_lineplot.pdf` |
| S2e | `mst_number/mst_number_barplot.R` | `mst_number_barplot.tsv` | `mst_number_barplot.pdf` |

## Usage

```bash
bash run_all.sh            # PDFs written next to each TSV
bash run_all.sh out/       # or into one directory
PYTHON=python RSCRIPT=Rscript bash run_all.sh   # custom interpreters
```

Each script can also be run alone: `<script> [input.tsv] [output.pdf]` (defaults to the
file names above, relative to the working directory).

## Dependencies

- Python: `pandas`, `matplotlib`, `seaborn`
- R: `ggplot2`, `dplyr`, `tidyr`
- Arial font

## Definitions

- **Saturation (S2d)** — PacBio Iso-Seq is the discovery dataset. An Iso-Seq ScanMST segment link is *shared* when a breakpoint pair within ±20 bp is also called in ONT directRNA or direct cDNA (ScanMST) or in Illumina RNA-seq (Arriba). The curves show the shared fraction for supporting-read (SR) cutoffs 1–15; the gray line marks SR = 3. The "ONT and Illumina" panel is the union (ONT or Illumina support).
- **MST number (S2e)** — MSTs in the GIAB reference samples (HG002, HG004, HG005); all have 2 segments.
