# MET vs Neo-segment Split-read Support (Fig S8e)

Horizontal paired bar plot, one row per sample: number of split reads supporting fusion of the
partner exon with the neo-segment (gray-blue) vs with the MET gene (orange). Rows are grouped by
partner gene (MET, CAPZA2, ST7, PTPRZ1) with sample / gene / exon columns on the left.

- Script: `MET_Neo_barplot.py` — `python MET_Neo_barplot.py [MET_Neo_comparison.txt] [MET_Neo_barplot.pdf]`
- Data: `MET_Neo_comparison.txt` — `sample` (`<sample_id> (<GENE> exon<N>)`), `MET`, `Neo` (split-read counts)
- Output: `MET_Neo_barplot.pdf`, `MET_Neo_barplot.png`
