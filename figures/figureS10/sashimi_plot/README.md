# MET Sashimi Plots (Fig S10b)

Sashimi plots visualising MET splicing junctions across matched normal and tumor samples from CPTAC and TCGA.

## Files

| File | Description |
|------|-------------|
| `ggsashimi.py` | ggsashimi tool for generating sashimi plots from BAM files |
| `input_bams.tsv` | Sample manifest listing BAM paths, sample labels, and group assignments |
| `palette.txt` | Colour palette for the four sample groups |
| `sashimi.sh` | Shell script with the exact command used to generate the figure |
| `C3N-00204-03_met.bam` / `.bai` | CPTAC tumor (metastatic) RNA-seq BAM and index |
| `C3N-00204-06_normal.bam` / `.bai` | CPTAC normal RNA-seq BAM and index |
| `TCGA-BH-A0BZ-01A-31R-A12P-07_MET.bam` / `.bai` | TCGA tumor RNA-seq BAM and index |
| `TCGA-BH-A0BZ-11A-61R-A12P-07_MET.bam` / `.bai` | TCGA normal RNA-seq BAM and index |

## Sample groups (`input_bams.tsv`)

| Group | Sample | Type |
|-------|--------|------|
| CPTAC_normal | C3N-00204-06_normal.bam | Normal |
| TCGA_normal | TCGA-BH-A0BZ-11A-61R-A12P-07_MET.bam | Normal |
| CPTAC_tumor | C3N-00204-03_met.bam | Tumor |
| TCGA_tumor | TCGA-BH-A0BZ-01A-31R-A12P-07_MET.bam | Tumor |

## Running

```bash
bash sashimi.sh [out_prefix]    # default: sashimi_plot -> sashimi_plot.pdf
```

`ggsashimi.py` needs `pysam` and calls `R` from `PATH` (ggplot2, gridExtra, data.table, gtable).
The command plots the MET locus chr7:116,570,000–116,670,000:

```bash
python ggsashimi.py -b input_bams.tsv -c chr7:116570000-116670000 -o sashimi_plot \
    --color-factor 3 --alpha 0.5 -M 60 --ann-height 1.2 -P palette.txt \
    --ymax-per-id "CPTAC_normal=400,TCGA_normal=100,CPTAC_tumor=400,ATCGA_tumor=100"
```
