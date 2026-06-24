# data

Data preparation pipeline that annotates junctions with mechanism labels (readthrough vs. splicing) for use by all `two_models` sub-analyses.

## Files

### Scripts (run in order)

| Script | Input | Output | Description |
|--------|-------|--------|-------------|
| `select_concordant_sv.py` | `../../data/combined_adjacent_sv.txt` | `combined_adjacent_sv_with_sv_details_one.txt` | Selects junctions with concordant DNA-level SV support and extracts SV details |
| `correct_sv_details_one.py` | `combined_adjacent_sv_with_sv_details_one.txt` | `combined_adjacent_sv_with_sv_details_one_corrected.txt` | Corrects SV detail fields |
| `compute_link_sv_diffs.py` | `combined_adjacent_sv_with_sv_details_one_corrected.txt` | `combined_adjacent_sv_with_sv_details_one_corrected_with_diffs.txt` | Computes breakpoint-to-link distances (link_sv_diff1, link_sv_diff2) |
| `jump_classification.py` | `combined_adjacent_sv_with_sv_details_one_corrected_with_diffs.txt` | `combined_adjacent_sv_with_sv_details_one_corrected_with_diffs_with_mechanism.txt` | Classifies each junction as `readthrough` (effective distance ≤ 50 bp) or `splicing` |

### Processed Data Files

| File | Description |
|------|-------------|
| `combined_adjacent_sv.txt` | Copy of the raw input (mirrors `../../data/combined_adjacent_sv.txt`) |
| `combined_adjacent_sv_with_sv_details_one.txt` | After SV detail extraction |
| `combined_adjacent_sv_with_sv_details_one_corrected.txt` | After coordinate correction |
| `combined_adjacent_sv_with_sv_details_one_corrected_with_diffs.txt` | With breakpoint-to-link distance columns added |
| `combined_adjacent_sv_with_sv_details_one_corrected_with_diffs_with_mechanism.txt` | Final annotated file used by all downstream analyses |
