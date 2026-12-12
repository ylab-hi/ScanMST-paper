# Junction Boundary Sequence Logos (Fig 4g)

Information-content sequence logos (bits) across 15-bp windows around the 5′ (`-3` to `+11`,
3 exonic + 12 intronic bp) and 3′ (`-12` to `+2`, 12 intronic + 3 exonic bp) junction
boundaries for **SV-induced splicing** and **SV-induced readthrough** junctions.

## Packages Used

- **[WebLogo](https://github.com/WebLogo/weblogo)** (`weblogo` Python package / CLI, invoked with `-D transfac -F pdf -A dna -c classic -U bits`), using **Ghostscript** (`gs`) for PDF rendering from the TRANSFAC-format position nucleotide-count matrices.
- **`pypdf`** and **`fontTools`** (`fontTools.ttLib`), used by `sequence_logo.py` to convert Ghostscript's symbolic TrueType font subsets (`ArialMT`, `Arial-BoldMT`) to `/WinAnsiEncoding` non-symbolic TrueType fonts so labels render properly in Adobe Illustrator.

## Files

- Script: `sequence_logo.py`
- Data (TRANSFAC position count matrices: `PO`, `A`, `C`, `G`, `T` across 15 positions):
  - `splicing_5prime.tsv`, `splicing_3prime.tsv`
  - `readthrough_5prime.tsv`, `readthrough_3prime.tsv`
- Outputs:
  - `splicing_5prime.pdf`, `splicing_3prime.pdf`
  - `readthrough_5prime.pdf`, `readthrough_3prime.pdf`
