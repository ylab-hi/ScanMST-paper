# two_models

Comparative analysis of two mechanistic models for chimeric junction formation: **readthrough** and **splicing**. A junction is classified as *readthrough* when both breakpoint-to-link distances (abs_link_sv_diff1, abs_link_sv_diff2) are ≤ 5 bp; otherwise it is classified as *splicing*.

## Subdirectories

| Directory | Description |
|-----------|-------------|
| `data/` | Data preparation scripts and processed data files used by all sub-analyses |
| `breakpoint_comparison_between_readthrough_and_splicing/` | Annotates breakpoints with genomic context (exon/intron/intergenic) and plots stacked percentage barplots comparing the two mechanisms |
| `breakpoint-to-link_distance/` | R-based analysis and visualization of the distance between SV breakpoints and junction link coordinates |
| `readthrough_VS_splicing/` | R-based comparison of junction categories between readthrough and splicing events |
| `SV_support_percentage/` | R-based analysis of the fraction of junctions supported by concordant DNA-level SVs, stratified by sequence signature |
| `weblogo/` | Extracts flanking genomic sequences around breakpoints and generates FASTA files for weblogo visualization |

## Overall Workflow

```
data/combined_adjacent_sv.txt
  └─ select_concordant_sv.py        → combined_adjacent_sv_with_sv_details_one.txt
       └─ correct_sv_details_one.py → ..._corrected.txt
            └─ compute_link_sv_diffs.py → ..._with_diffs.txt
                 └─ jump_classification.py → ..._with_mechanism.txt  ← used by all sub-analyses
```
