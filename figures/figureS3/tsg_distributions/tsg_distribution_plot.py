#!/usr/bin/env python
"""Figure S3b/c: distribution of node (segment) number (b) or path number (c)
per transcript segment graph, as binned bars with a line through the counts.

Usage: tsg_distribution_plot.py [input.tsv] [output.pdf] [b|c]
  defaults: node_number_distribution.tsv, node_number_distribution.pdf, b
Input columns: group (bin label, rows in plotting order), count
"""
import sys

import matplotlib
matplotlib.use("Agg")
from matplotlib import rcParams
rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": "Arial",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "text.usetex": False,
        "svg.fonttype": "none",
    }
)
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns

PANELS = {
    "b": dict(
        bar_col="#c6dbef",
        title="Order distribution of transcript segment graphs",
        xlabel="No. of nodes (segments) per transcript segment graph",
    ),
    "c": dict(
        bar_col="#c7e9c0",
        title="Paths in transcript segment graphs",
        xlabel="No. of paths per transcript segment graph",
    ),
}
LINE_COL = "#fd8d3c"

args = sys.argv[1:]
in_tsv = args[0] if len(args) > 0 else "node_number_distribution.tsv"
out_pdf = args[1] if len(args) > 1 else "node_number_distribution.pdf"
panel = args[2] if len(args) > 2 else "b"
if panel not in PANELS:
    sys.exit(f"panel must be one of {sorted(PANELS)}, got {panel!r}")
p = PANELS[panel]

counts = pd.read_csv(in_tsv, sep="\t", dtype={"group": str})

sns.set_theme(font_scale=1.2, style="ticks")
rcParams.update({"font.family": "sans-serif", "font.sans-serif": "Arial"})
fig, ax = plt.subplots(figsize=(8, 5))
x = range(len(counts))
ax.bar(x, counts["count"], width=0.8, color=p["bar_col"])
ax.plot(x, counts["count"], color=LINE_COL, linewidth=3, marker="o", markersize=9,
        markerfacecolor=LINE_COL, markeredgecolor="none")
ax.set_xticks(list(x))
ax.set_xticklabels(counts["group"], rotation=45)
ax.set_xlim(-0.6, len(counts) - 0.4)
ax.set_ylim(bottom=0)
ax.set_xlabel(p["xlabel"])
ax.set_ylabel("No. of transcript segment graphs")
ax.set_title(p["title"])
sns.despine(ax=ax)
fig.tight_layout()
fig.savefig(out_pdf, bbox_inches="tight", facecolor="w")
