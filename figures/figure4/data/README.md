# data

Raw input data for junction signature analyses.

## Files

| File | Description |
|------|-------------|
| `combined_adjacent_sv.txt` | Combined adjacent SV (structural variant) table for all samples. Each row is a source–target junction link annotated with breakpoint coordinates, homology/insertion sequences, splice-site category, SV support status, and other metadata. This file is the primary input for downstream analyses in `junction_signature_distribution/` and `two_models/`. |

## Key Columns

| Column | Description |
|--------|-------------|
| `source_unique_id` / `target_unique_id` | Unique identifiers for source and target transcript segments |
| `link_category` | Junction type (e.g. ICTL, ICRL) |
| `breakpoint_source` / `breakpoint_target` | Genomic coordinates of each breakpoint |
| `hom_seq` / `ins_seq` | Homology or microinsertion at the junction |
| `link_seq_category` | Sequence signature class: `microhomology`, `blunt_end`, or `microinsertion` |
| `splice_site` | Splice-site annotation (e.g. Canonical) |
| `sv_support` | Whether a concordant DNA-level SV supports this junction (`yes`/`no`) |
