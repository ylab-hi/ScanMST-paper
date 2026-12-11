# Reference files

The pipeline expects these files here (names as in `config/config.yaml`). They are not
distributed with this repository.

| File | Source | Preparation |
|---|---|---|
| `GRCh38.p14.RS26.gtf` | NCBI RefSeq annotation release RS_2026_11: `https://ftp.ncbi.nlm.nih.gov/genomes/all/annotation_releases/9606/GCF_000001405.40-RS_2026_11/` (`GCF_000001405.40_GRCh38.p14_genomic.gtf.gz` + `_assembly_report.txt`) | Rename RefSeq accessions to UCSC names (chr1–22, X, Y, M), keep primary chromosomes only. |
| `hg38.fa` | UCSC: `https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz` | Unzip. |
| `polyA_motif.txt` | SQANTI3 human/mouse polyA motif list (`mouse_and_human.polyA_motif.txt`, distributed with SQANTI3) | None. |
