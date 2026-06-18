# Segment Link Classification — Grouped Bar Plot (Python)

Grouped bar chart showing the distribution of link subtypes for each link type (ICRL, ICTL, ITPL, ITTL).

## Script

- `plot.py`

## Input

- `../data/segment_link.data.txt` — tab-separated table with columns `Link`, `subtype`, `number`

## Output

- `link_barplot.pdf` — grouped bar chart, one bar group per subtype, bars colored by link type

## Color Scheme

| Link Type | Color |
|-----------|-------|
| ICRL | `#ab444f` (dark red) |
| ICTL | `#e3bc99` (light orange) |
| ITPL | `#5da0c5` (blue) |
| ITTL | `#a1ece7` (light teal) |

## Dependencies

- Python: `pandas`, `numpy`, `matplotlib`, `seaborn`
