# Transcript Segment Classification — Bar Plot

Grouped bar plot of transcript segment counts, organized by supergroup with log-scale y-axis.

## Script

- `tg_group_numbers_barplot.py`

## Input

- `../data/combined_TGs.txt` — transcript segment table with `supergroup` and `group` columns

## Output

| File | Description |
|------|-------------|
| `tg_group_numbers_barplot.pdf` | Grouped bar chart, bars colored by group within each supergroup |
| `tg_group_numbers.md` | Aggregated counts table in Markdown format |

## Color Scheme

Each supergroup uses a distinct hue family:

| Supergroup | Color family |
|------------|-------------|
| Canonical segment | Blues (`#4292c6` → `#c6dbef`) |
| Splice-variant segment | Greens (`#41ab5d` → `#c7e9c0`) |
| Gene-fusion segment | Oranges (`#fd8d3c`, `#ffb380`) |
| Neo-segment | Blue-greys (`#6e778f` → `#b4bfc7`) |

## Dependencies

- Python: `pandas`, `matplotlib`, `seaborn`
