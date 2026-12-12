#!/usr/bin/env python
"""Figure S3a: transcript segment graph (TSG) counts per sample, stacked as
multi-link (>=3 segments) and single-link (2 segments).

Usage: tsg_counts_barplot.py [tsg_counts_barplot.tsv] [tsg_counts_barplot.pdf]
Input columns: cell, single_link, multi_link, total (other columns: counts per TSG type)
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

args = sys.argv[1:]
in_tsv = args[0] if len(args) > 0 else "tsg_counts_barplot.tsv"
out_pdf = args[1] if len(args) > 1 else "tsg_counts_barplot.pdf"

DISPLAY = {"LuCaP": "LuCaP 35CR"}
SINGLE_COL, MULTI_COL = "#c9d1dc", "#909cac"

df = pd.read_csv(in_tsv, sep="\t").sort_values("total", ascending=False).reset_index(drop=True)

sns.set_theme(font_scale=1.2, style="ticks")
rcParams.update({"font.family": "sans-serif", "font.sans-serif": "Arial"})
fig, ax = plt.subplots(figsize=(8, 5))
x = range(len(df))
single, multi, tot = df["single_link"].values, df["multi_link"].values, df["total"].values
ax.bar(x, multi, width=0.5, color=MULTI_COL, label="Multi-link TSG (≥3 segments)")
ax.bar(x, single, width=0.5, bottom=multi, color=SINGLE_COL, label="Single-link TSG (2 segments)")
ymax = tot.max()
for i in x:
    ax.text(i, tot[i] + ymax * 0.01, str(tot[i]), ha="center", va="bottom", fontsize=14)
    for bottom, h in ((0, multi[i]), (multi[i], single[i])):
        if h >= ymax * 0.06:
            ax.text(i, bottom + h / 2, str(h), ha="center", va="center", fontsize=11, color="black")
ax.set_xticks(list(x))
ax.set_xticklabels([DISPLAY.get(c, c) for c in df["cell"]])
ax.set_ylim(0, ymax * 1.12)
ax.set_xlabel("Sample name")
ax.set_ylabel("No. of transcript segment graphs")
ax.set_title("Transcript segment graph counts per sample")
handles, labels = ax.get_legend_handles_labels()
ax.legend(handles[::-1], labels[::-1], frameon=False, loc="upper right")
sns.despine(ax=ax)
fig.tight_layout()
fig.savefig(out_pdf, bbox_inches="tight", facecolor="w")
