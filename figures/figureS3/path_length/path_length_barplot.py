#!/usr/bin/env python
"""Figure S3d: number of paths per path length in transcript segment graphs (log y).

Usage: path_length_barplot.py [path_length_barplot.tsv] [path_length_barplot.pdf]
Input columns: path_length, count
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
from matplotlib.ticker import FixedLocator, NullLocator
import numpy as np
import pandas as pd
import seaborn as sns

args = sys.argv[1:]
in_tsv = args[0] if len(args) > 0 else "path_length_barplot.tsv"
out_pdf = args[1] if len(args) > 1 else "path_length_barplot.pdf"

counts = pd.read_csv(in_tsv, sep="\t")

sns.set_theme(font_scale=1.2, style="ticks")
rcParams.update({"font.family": "sans-serif", "font.sans-serif": "Arial",
                 "mathtext.fontset": "custom", "mathtext.rm": "Arial",
                 "mathtext.it": "Arial:italic"})
fig, ax = plt.subplots(figsize=(5.5, 5))
ax.bar(counts["path_length"], counts["count"], width=0.5, color="#41ab5d")
ax.set_yscale("log")
top = 10 ** np.ceil(np.log10(counts["count"].max()))
ticks = [10 ** k for k in range(0, int(np.log10(top)) + 1)]
ax.yaxis.set_major_locator(FixedLocator(ticks))
ax.yaxis.set_minor_locator(NullLocator())
ax.set_yticklabels([str(t) for t in ticks])
ax.set_ylim(1, top * 1.5)
ax.set_xticks(list(counts["path_length"]))
ax.set_xlabel("Path length (L)")
ax.set_ylabel("No. of paths")
ax.set_title("Path length in transcript segment graphs")
ax.text(0.28, 0.97, "$L$ = $n$ - 1;\n$n$ is No. of segments in each path",
        transform=ax.transAxes, ha="left", va="top", fontsize=12)
sns.despine(ax=ax)
fig.tight_layout()
fig.savefig(out_pdf, bbox_inches="tight", facecolor="w")
