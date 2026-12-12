# Figure 4 — Junction Signatures and SV-Induced MST Formation Mechanisms

## Structure

```
figure4/
├── run_all.sh                       # regenerate all panels
├── junction_signature_length/       # Fig 4b
├── sv_support_percentage/           # Fig 4c
├── breakpoint_link_distance/        # Fig 4d
├── natural_vs_effective_distance/   # Fig 4f
└── sequence_logos/                  # Fig 4g
```

## Panels

| Panel | Script | Data | Output |
|-------|--------|------|--------|
| 4b | `junction_signature_length/junction_signature_length_barplot.py` | `junction_signature_length.tsv` | `junction_signature_length.pdf` |
| 4c | `sv_support_percentage/sv_support_percentage_barplot.R` | `sv_support_percentage.tsv` | `sv_support_percentage.pdf` |
| 4d | `breakpoint_link_distance/breakpoint_link_distance_density.R` | `breakpoint_link_distance.tsv` | `breakpoint_link_distance.pdf` |
| 4f | `natural_vs_effective_distance/natural_vs_effective_distance_boxplot.R` | `natural_vs_effective_distance.tsv` | `natural_vs_effective_distance.pdf` |
| 4g | `sequence_logos/sequence_logo.py` | `{splicing,readthrough}_{5prime,3prime}.tsv` | `{splicing,readthrough}_{5prime,3prime}.pdf` |

## Usage

```bash
bash run_all.sh            # PDFs written next to each TSV
bash run_all.sh out/       # or into one directory
PYTHON=python RSCRIPT=Rscript WEBLOGO=weblogo bash run_all.sh   # custom interpreters
```

Each script can also be run alone: `<script> [input.tsv] [output.pdf]` (defaults to the
file names above, relative to the working directory; running `sequence_logo.py` with no
arguments renders all four logo PDFs).

## Dependencies

- Python: `pandas`, `numpy`, `matplotlib` (4b); **[WebLogo](https://github.com/WebLogo/weblogo)** (`weblogo`), `pypdf`, `fontTools`, plus Ghostscript (`gs`) for sequence logo PDF rendering and Illustrator-compatible TrueType font encoding (4g)
- R: `ggplot2`, `dplyr`, `tidyr`, `scales`
- Arial font

## Definitions

- **Junction Signatures (4b–4d)** — **microhomology** (negative feature length, $-\text{bp}$), **blunt end** ($0\text{ bp}$), and **microinsertion** (positive feature length, $+\text{bp}$).
- **SV-Induced Mechanisms (4f–4g)** — **SV-induced splicing** (canonical `GT`–`AG` splice motifs near SV-juxtaposed loci) vs **SV-induced readthrough** (junction boundaries directly at SV breakpoints).
- **Natural vs Effective Distance (4f)** — natural distance ($N$) is the reference-genome distance between intra-chromosomal (`ICTL`/`ICRL`) junction breakpoints; effective distance ($E$) is the sum of breakpoint-to-SV distances on both ends in the rearranged genome.
