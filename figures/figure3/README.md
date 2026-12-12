# Figure 3 — DOCK2 Multi-Segment Transcript Characterization

Plot scripts and data behind the quantitative panels of Figure 3.

## Structure

```
figure3/
├── run_all.sh                 # regenerate all panels
└── dock2_expression/          # Fig 3i
```

## Panels

| Panel | Script | Data | Output |
|-------|--------|------|--------|
| 3i | `dock2_expression/dock2_expression_boxplot.R` | `dock2_expression_boxplot.tsv` | `dock2_expression_boxplot.pdf` |

## Usage

```bash
bash run_all.sh                   # PDFs written next to each TSV
bash run_all.sh out/              # or into one directory
RSCRIPT=Rscript bash run_all.sh   # custom interpreter
```

Each script can also be run alone: `<script> [input.tsv] [output.pdf]` (defaults to the
file names above, relative to the working directory).

## Dependencies

- R: `ggplot2`, `dplyr`
- Arial font

## Data Source (Fig 3i)

*DOCK2* mRNA expression values (log₂ TPM) across five prostate cancer cell lines
(**VCaP**, **PC3**, **DU145**, **LNCaP**, and **22RV1**, ordered high-to-low by mean expression)
were obtained from the [CTPC dataset](https://pcatools.shinyapps.io/CTPC_V2).

| Column | Description |
|--------|-------------|
| `ID` | Sample identifier (DepMap ACH or GEO GSM accession) |
| `group` | Cell line name |
| `Treatment` | Treatment condition (e.g., `WT`) |
| `Batch` | Source study / batch (e.g., `CCLE`, GEO series accession; semicolon-delimited when multiple) |
| `mRNA` | *DOCK2* expression level (log₂ TPM) |
