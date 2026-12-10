# Adjacent Segments (Fig 2f, 2g)

| Script | Data (columns) | Output |
|--------|----------------|--------|
| `segment_link_barplot.py` | `segment_link_counts.tsv` (`Link`, `subtype`, `number`;) | `link_barplot.pdf` — segment links per subclass, grouped by link type |
| `adjacent_segments_donut.R` | `adjacent_segments_distribution.tsv` (`tg_pair_category`, `count`, `ratio`) | `adjacent_segments_distribution.pdf` — donut of pair categories (Gene-Neo, Intra-Gene, Inter-Gene, Neo-Neo) |
| `link_subcategories_barplot.R` | `link_subcategories_distribution.tsv` (`link_subcategory`, `count`; Gene-Neo + Intra-Gene pairs only) | `link_subcategories_distribution.pdf` — link subcategory counts (log10 x) |
