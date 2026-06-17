# Transcript_segment_link_annotation_distribution

Stacked bar plots showing the distribution of transcript segment link annotation categories (`Neo-Neo`, `Gene-Neo`, `Inter-Gene`, `Intra-Gene`) per cell line sample.

## Files

| File | Description |
|------|-------------|
| `all_celllines_combined.txt` | Combined transcript segment link records for all cell line samples |
| `plot_tg_pair_category.py` | Python script that computes per-sample percentages and generates a stacked bar chart |

## Running

```bash
python plot_tg_pair_category.py \
    --input all_celllines_combined.txt \
    --output tg_pair_category_stacked_barplot_celllines
```

Outputs are saved as both `.pdf` and `.png` in the current directory.

## Arguments

| Argument | Default | Description |
|----------|---------|-------------|
| `--input` | `all_cell_lines_combined.txt` | Combined TSV with `sample` and `tg_pair_category` columns |
| `--output` | `tg_pair_category_stacked_barplot` | Output file base name (no extension) |

## Categories

| Category | Description |
|----------|-------------|
| `Neo-Neo` | Both segments are novel/unannotated |
| `Gene-Neo` | One annotated gene segment linked to a novel segment |
| `Inter-Gene` | Link between segments from different annotated genes |
| `Intra-Gene` | Both segments belong to the same annotated gene |

Samples are sorted by `Gene-Neo` percentage (ascending) for visual comparison.
