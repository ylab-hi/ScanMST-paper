# DOCK2 Expression Across Prostate Cancer Cell Lines

## Overview

Boxplot of DOCK2 mRNA expression levels across five prostate cancer cell lines, displayed as part of Figure 3.

## Files

| File | Description |
|------|-------------|
| `expression.csv` | DOCK2 expression values (log₂ TPM) per sample, with cell line, treatment, and batch annotations |
| `boxplot.R` | R script generating the boxplot with jittered points |

## Data Source

Expression values were obtained from the **CTPC dataset** (Cancer Transcriptome Profiling for Cancer), available at:
[https://pcatools.shinyapps.io/CTPC_V2](https://pcatools.shinyapps.io/CTPC_V2)

## Data Format

`expression.csv` columns:

| Column | Description |
|--------|-------------|
| `ID` | Sample identifier (DepMap ACH accession) |
| `group` | Cell line name |
| `Treatment` | Treatment condition (e.g., `WT` for wild-type) |
| `Batch` | Data source batch (e.g., `CCLE`) |
| `Gene` | Gene symbol (`DOCK2`) |
| `mRNA` | Expression level (log₂ TPM) |

## Cell Lines

Five prostate cancer cell lines are included: **VCaP**, **LNCaP**, **PC3**, **22RV1**, and **DU145**. Groups are ordered by mean expression (high to low).

## Usage

```r
Rscript boxplot.R
```

Requires R packages: `ggplot2`, `dplyr`.
