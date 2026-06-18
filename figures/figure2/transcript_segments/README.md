# Transcript Segments

Classification and count analysis of transcript segments (transcript groups, TGs).

## Structure

```
transcript_segments/
├── data/
│   └── combined_TGs.txt                        # All transcript segments with group/supergroup labels
└── transcript_segment_classification/
    └── tg_group_numbers_barplot.py             # Grouped bar plot by segment supergroup
```

## Data: `combined_TGs.txt`

Tab-separated file with one row per transcript segment.

| Column | Description |
|--------|-------------|
| `unique_id` | Genomic coordinates and strand |
| `gene_id` | Associated gene group ID |
| `tg_id` | Transcript group ID |
| `exon_number` | Number of exons |
| `category` | SQANTI-style isoform category |
| `subcategory` | Fine-grained subcategory |
| `associated_gene` | Gene symbol |
| `segment_length` | Length of the segment (bp) |
| `ref_length` | Reference transcript length |
| `group` | Functional group (e.g., `5prime_fragment`, `exon_skipping`) |
| `supergroup` | Top-level category (see below) |

### Supergroups

- **Canonical segment** — 5′/3′ fragments, internal fragments, alternative end transcripts
- **Splice-variant segment** — alternative splice sites, intron retention, exon skipping, mutually exclusive exons
- **Gene-fusion segment** — adjacent and non-adjacent fusions
- **Neo-segment** — intergenic, antisense, intronic novel segments
