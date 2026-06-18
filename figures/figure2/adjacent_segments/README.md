# Adjacent Segments

Analysis of pairs of adjacent transcript segments (transcript groups, TGs) connected by segment links.

## Structure

```
adjacent_segments/
├── data/
│   ├── combined_adjacentTGs.txt       # Adjacent TG pairs with link and category annotations
│   └── segment_link.data.txt          # Link type × subtype counts
├── segment_link_annotation/           # R: donut + bar plots of link categories
└── segment_link_classification/       # Python: grouped bar plot of link subtypes
```

## Data: `combined_adjacentTGs.txt`

Tab-separated file with one row per adjacent TG pair.

| Column | Description |
|--------|-------------|
| `source_unique_id` / `target_unique_id` | Genomic coordinates of each segment |
| `source_category` / `target_category` | SQANTI category of each segment |
| `gene_id` | Gene group ID |
| `source_tg_id` / `target_tg_id` | Transcript group IDs |
| `source_region` / `target_region` | Genomic region strings |
| `source_annotation` / `target_annotation` | Associated gene symbols |
| `link_category` | Link type code (ICRL, ICTL, ITPL, ITTL) |
| `link_subcategory` | Fine-grained link subcategory |
| `tg_pair_category` | Pair type: Gene-Neo, Intra-Gene, Inter-Gene, Neo-Neo |

## Data: `segment_link.data.txt`

Aggregated counts of link type (`Link`) × subtype combinations.

## Link Types

| Code | Meaning |
|------|---------|
| ICRL | Intra-chromosomal, same strand (cis, same locus) |
| ICTL | Intra-chromosomal, opposite strand |
| ITPL | Inter-chromosomal, same strand (trans) |
| ITTL | Inter-chromosomal, opposite strand |

## TG Pair Categories

| Category | Description |
|----------|-------------|
| Gene-Neo | One known gene segment, one neo-segment |
| Intra-Gene | Both segments from the same gene |
| Inter-Gene | Segments from different known genes |
| Neo-Neo | Both segments are neo-segments |
