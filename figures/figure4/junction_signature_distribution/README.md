# junction_signature_distribution

Plots the distribution of junction sequence signature lengths (homology / insertion / blunt-end) across all ScanMST junctions.

## Files

| File | Description |
|------|-------------|
| `junction_signature_len_plot.py` | Python script that reads `../data/combined_adjacent_sv.txt`, groups homology/insertion lengths into bins, and generates distribution plots (violin/strip charts) using matplotlib and seaborn. |

## Usage

```bash
python junction_signature_len_plot.py
```

Output figures are written to the current directory.

## Dependencies

- Python 3
- pandas, numpy, matplotlib, seaborn
