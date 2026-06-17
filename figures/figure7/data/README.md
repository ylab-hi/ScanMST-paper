# data

Combined transcript segment link annotation tables for all samples.

## Files

| File | Description |
|------|-------------|
| `all_patients_combined.txt` | Merged MST transcript segment link records for all chordoma patient samples (Chord\* cohort) |
| `all_celllines_combined.txt` | Merged MST transcript segment link records for all chordoma cell line samples (MUGCC1, UCH\*, UMChor1) |

## Format

Tab-separated, one row per transcript segment link. Key columns:

| Column | Description |
|--------|-------------|
| `sample` | Sample identifier |
| `source_unique_id` / `target_unique_id` | Genomic coordinates of the source and target transcript segments |
| `source_category` / `target_category` | SQANTI3 transcript classification (e.g., FSM, ISM, NIC, genic_intron, intergenic) |
| `gene_id` | Parent gene group ID |
| `source_tg_id` / `target_tg_id` | Unique transcript segment IDs |
| `source_region` / `target_region` | Genomic span with strand |
| `source_annotation` / `target_annotation` | Gene symbol or "Neo" for novel/unannotated segments |
| `link_category` | Link type  |
| `link_subcategory` | Detailed sub-type of the link |
| `tg_pair_category` | Pair category: `Neo-Neo`, `Gene-Neo`, `Inter-Gene`, or `Intra-Gene` |

These files serve as input to `../Transcript_segment_link_annotation_distribution/plot_tg_pair_category.py`.
