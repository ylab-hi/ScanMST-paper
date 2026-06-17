# breakpoint_comparison_between_readthrough_and_splicing

Annotates junction breakpoints with their genomic context (exon, intron, or intergenic) and compares the distribution of these contexts between readthrough and splicing junctions.

## Files

| File | Description |
|------|-------------|
| `add_breakpoint_overlapping.py` | Reads a GTF annotation file (via HTSeq) and an interval tree, then annotates each readthrough junction breakpoint with its genomic context (exon/intron/intergenic). Adds `breakpoint_source_overlapping` and `breakpoint_target_overlapping` columns. |
| `analyze_and_plot_segments.py` | Reads the annotated file, counts breakpoint context categories per mechanism, and produces a stacked percentage barplot (matplotlib, Arial font). |
| `combined_adjacent_sv_with_mechanism.txt` | Input data: junction table with mechanism labels, used by both scripts. |

## Usage

```bash
# Step 1 – annotate breakpoints
python add_breakpoint_overlapping.py --gtf <annotation.gtf> \
    --input combined_adjacent_sv_with_mechanism.txt \
    --output combined_adjacent_sv_with_mechanism_with_overlapping.txt

# Step 2 – plot
python analyze_and_plot_segments.py
```

## Dependencies

- Python 3
- HTSeq, intervaltree, pandas, matplotlib
