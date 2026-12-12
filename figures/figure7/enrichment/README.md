# MST-associated Gene Enrichment (Fig 7c)

Ranked dot plot of expression-adjusted MST-associated gene enrichment, one panel per patient
(ordered by number of genes hit by ≥1 MST), with a Recurrence row below. The top gene of each
patient is labelled; the dashed line marks FDR = 0.05.

- Script: `enrichment_dotplot.py`
- Data: `enrichment_dotplot.tsv` — `sample`, `label`, `n_mst_genes`, `recurrence` (0 = No, 1 = Yes), `gene`, `qvalue`, `rank`
- Output: `enrichment_dotplot.pdf`, `enrichment_dotplot.png`
