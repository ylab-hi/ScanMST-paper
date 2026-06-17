# weblogo

Extracts flanking reference sequences around junction breakpoints for readthrough and splicing junctions and writes them as FASTA files for weblogo visualization.

## Files

| File | Description |
|------|-------------|
| `extract_sequences_source.py` | Extracts the 5′ flanking sequence at the **source** breakpoint for each junction, using pyfaidx against hg38. |
| `extract_sequences_target.py` | Extracts the 3′ flanking sequence at the **target** breakpoint for each junction, using pyfaidx against hg38. |
| `combined_adjacent_sv_with_mechanism.txt` | Input data: junction table with mechanism labels. |
| `readthrough_5prime.fasta` | Extracted source-side sequences for readthrough junctions. |
| `readthrough_3prime.fasta` | Extracted target-side sequences for readthrough junctions. |
| `splicing_5prime.fasta` | Extracted source-side sequences for splicing junctions. |
| `splicing_3prime.fasta` | Extracted target-side sequences for splicing junctions. |

## Usage

```bash
# Requires hg38.fa; path can be passed as argument or set via HG38_FA env var
python extract_sequences_source.py [/path/to/hg38.fa]
python extract_sequences_target.py [/path/to/hg38.fa]
```

Feed the resulting FASTA files into [WebLogo](https://weblogo.threeplusone.com/) or `logomaker` to generate sequence logo figures.

## Dependencies

- Python 3
- pyfaidx
