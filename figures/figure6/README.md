# Figure 6 — ZDHHC7

Plot scripts and data behind the quantitative panels of Figure 6.

## Structure

```
figure6/
├── run_all.sh                 # regenerate all panels
└── zdhhc7_expression/         # Fig 6c
```

## Panels

| Panel | Script | Data | Output |
|-------|--------|------|--------|
| 6c | `zdhhc7_expression/zdhhc7_expression_boxplot.R` | `zdhhc7_expression_boxplot.tsv` | `zdhhc7_expression_boxplot.pdf` |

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

## Data Source (Fig 6c)

*ZDHHC7* mRNA expression values (log₂ TPM) across five prostate cancer cell lines
(**VCaP**, **22RV1**, **PC3**, **LNCaP**, and **DU145**, ordered low-to-high by mean expression)
were obtained from the [CTPC dataset](https://pcatools.shinyapps.io/CTPC_V2).

| Column | Description |
|--------|-------------|
| `ID` | Sample identifier (DepMap ACH or GEO GSM accession) |
| `group` | Cell line name |
| `Treatment` | Treatment condition (e.g., `WT`) |
| `Batch` | Source study / batch (e.g., `CCLE`, GEO series accession; semicolon-delimited when multiple) |
| `mRNA` | *ZDHHC7* expression level (log₂ TPM) |
