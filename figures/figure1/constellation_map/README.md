# Constellation Map (Star Plot) Pipeline

Code and processed data to reproduce the **constellation-map / star-plot** figures
from the ScanMST study. A star plot visualizes the structure of a long-read
transcript by drawing its **reference genomic coordinates on the x-axis** against its
**long-read segment coordinates on the y-axis**.
The resulting "constellation" makes rearrangements
immediately visible:

- **`diff` loci** — transcripts whose segments map to *different* genomic loci
  Segments are laid out across chromosomes on the
  x-axis, separated by a fixed gap (`--boundary`, default 500).
- **`same` loci** — transcripts confined to a single locus
  drawn with segment grouping.

> **Note — the bundled data are dummy examples.** Every file under `data/` and
> `figures/` is a small, synthetic placeholder provided only to demonstrate the
> expected file formats and to let the plotting stage run out-of-the-box. The
> transcripts use the placeholder ids `test1`/`test2` (diff loci) and `test3`
> (same locus), and the read ids/coordinates are illustrative rather than real
> ScanMST results. Replace them with your own upstream outputs to reproduce the
> published figures.

## Repository layout

```
.
├── README.md
├── requirements.txt
├── LICENSE
├── scripts/
│   ├── anno_selection.py              # stage 1: split annotations into same/diff loci
│   ├── star_coordinate_diff_loci.py   # stage 2: coordinates for different-locus transcripts
│   ├── star_coordinate_same_loci.py   # stage 2: coordinates for same-locus transcripts
│   ├── star_plot.py                   # stage 3: render one PDF per transcript
│   └── gen_cmds.py                    # helper: emit the commands for any/all stages
├── data/
│   ├── anno_files/                    # {same,diff}.txt  (stage-1 output, provided)
│   └── coord_files/                   # {same,diff}.data (stage-2 output, provided)
└── figures/
    └── samples/                       # example rendered PDFs (one per transcript)
```

## Installation

```bash
pip install -r requirements.txt
# HTSeq may need conda if pip fails to build it:
#   conda install -c bioconda htseq
```

## Upstream inputs (not bundled)

Stages 1 and 2 consume large upstream files that are **not** included in this
repository (they are produced earlier in the ScanMST workflow):

- **SQANTI GTF**: `anno.gtf` — annotated long-read transcript models with
  `mega_exon_id`, `sr`, `osr` attributes.
- **Raw annotation**: `anno.txt` — per-transcript annotation table
  (`transcript_id`, `annotation`, `transcript_group`, `info`).

The processed outputs of those stages are shipped here under `data/`, so **stage 3
(plotting) runs out-of-the-box** without the upstream files.

## Usage

### Quick start — render a figure from bundled data (no upstream files needed)

The bundled data use the placeholder transcript ids `test1`/`test2` (diff) and
`test3` (same); see note above.

```bash
# different-locus transcript
python scripts/star_plot.py \
  -i data/coord_files/diff.data -t test1 -c diff \
  -s 50 -n black -l 1 -o test1.pdf

# same-locus transcript
python scripts/star_plot.py \
  -i data/coord_files/same.data -t test3 -c same \
  -s 50 -n black -l 1 -o test3.pdf
```

### Full three-stage pipeline

`gen_cmds.py` prints the commands for each stage (it does not run them); pipe to a
shell or a job scheduler. Supply your interpreter and upstream paths via flags.

```bash
# Stage 1 — split raw annotations into same.txt / diff.txt
python scripts/gen_cmds.py --stage anno \
  --scripts-dir scripts --raw-anno /path/to/anno.txt \
  --anno-dir data/anno_files | bash

# Stage 2 — compute coordinates from GTF + split annotations
python scripts/gen_cmds.py --stage coord \
  --scripts-dir scripts --gtf /path/to/anno.gtf \
  --anno-dir data/anno_files --coord-dir data/coord_files | bash

# Stage 3 — render one PDF per transcript into figures/
python scripts/gen_cmds.py --stage plot \
  --scripts-dir scripts --coord-dir data/coord_files \
  --anno-dir data/anno_files --fig-dir figures | bash
```

Run `python scripts/gen_cmds.py --help` for all options (node size/color, line width,
between-chromosome boundary, python interpreter, etc.).

The individual scripts also expose `-h/--help` for direct use.

## Data dictionary

**`data/anno_files/{same,diff}.txt`** — tab-separated, header row:

| column          | description                                                        |
|-----------------|--------------------------------------------------------------------|
| `transcript_id` | transcript identifier (the dummy data use `test1`/`test2`/`test3`) |
| `annotation`    | structured node/edge annotation string (`[region\|gene\|...]___edge___[...]`) |
| `transcript_group` | category, e.g. `gene_fusion`                                    |
| `info`          | `key=value;...` (e.g. `TSR`, `JSR`, `length`, `read_ids`)          |

**`data/coord_files/diff.data`** — tab-separated plot coordinates:

| column       | description                                  |
|--------------|----------------------------------------------|
| `transcript` | transcript id                                |
| `x`          | reference-axis coordinate (cumulative)       |
| `y`          | long-read-axis coordinate (cumulative)       |

**`data/coord_files/same.data`** — same as above plus a 4th column
`segment_id` used to group segments within a single locus.

## Citation

If you use this code or data, please cite the ScanMST paper.
