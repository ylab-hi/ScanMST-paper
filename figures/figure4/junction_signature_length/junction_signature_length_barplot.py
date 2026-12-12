#!/usr/bin/env python
"""Figure 4b: number of junctions by junction signature and feature length.

Feature length: -len(microhomology), 0 for blunt end, +len(microinsertion),
with 6-10 bp and 11-26 bp grouped.

Usage: junction_signature_length_barplot.py [junction_signature_length.tsv] [junction_signature_length.pdf]
Input columns: link_seq_category, hom_length_group, count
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
import numpy as np
import pandas as pd
from matplotlib.patches import Patch

args = sys.argv[1:]
in_tsv = args[0] if len(args) > 0 else "junction_signature_length.tsv"
out_pdf = args[1] if len(args) > 1 else "junction_signature_length.pdf"
rcParams.update({"font.size": 9, "mathtext.fontset": "custom",
                 "mathtext.it": "Arial:italic", "mathtext.rm": "Arial"})

SIGNATURES = ["microhomology", "blunt_end", "microinsertion"]
LABELS = {"microhomology": "microhomology", "blunt_end": "blunt end",
          "microinsertion": "microinsertion"}
COLORS = {"microhomology": "#fc8d62", "blunt_end": "#8da0cb", "microinsertion": "#a6d854"}
X_ORDER = [str(x) for x in range(-9, 0)] + [str(x) for x in range(0, 6)] + ["6-10", "11-26"]

counts = pd.read_csv(in_tsv, sep="\t", dtype={"link_seq_category": str, "hom_length_group": str})
counts["count"] = counts["count"].astype(int)

unknown_sig = sorted(set(counts["link_seq_category"]) - set(SIGNATURES))
if unknown_sig:
    sys.exit(f"Unexpected link_seq_category values: {unknown_sig}")
unknown_bin = sorted(set(counts["hom_length_group"]) - set(X_ORDER + ["Other"]))
if unknown_bin:
    sys.exit(f"Unexpected hom_length_group values: {unknown_bin}")

plotted = counts[(counts["hom_length_group"] != "Other") & (counts["count"] > 0)]
if plotted["hom_length_group"].duplicated().any():
    sys.exit("Multiple signatures have non-zero counts in the same length bin")
by_bin = plotted.set_index("hom_length_group")

fig, ax = plt.subplots(figsize=(4.0, 2.6))
x = np.arange(len(X_ORDER))
for i, b in enumerate(X_ORDER):
    if b in by_bin.index:
        ax.bar(i, by_bin.loc[b, "count"], width=0.9,
               color=COLORS[by_bin.loc[b, "link_seq_category"]], edgecolor="none")

ymax = max(1000, 10 ** np.ceil(np.log10(max(plotted["count"].max(), 1))))
ax.set_yscale("symlog", linthresh=1, linscale=0.5)
ax.set_ylim(0, ymax)
ticks = [0, 1] + [10 ** k for k in range(1, int(np.log10(ymax)) + 1)]
ax.set_yticks(ticks)
ax.set_yticklabels(["0", "1", "10"] + [f"$10^{{{k}}}$" for k in range(2, int(np.log10(ymax)) + 1)])
ax.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
ax.set_xticks(x)
ax.set_xticklabels(X_ORDER)
for label in ax.get_xticklabels()[-2:]:
    label.set_rotation(45)
    label.set_ha("right")
    label.set_rotation_mode("anchor")
ax.set_xlim(-0.6, len(X_ORDER) - 0.4)
ax.set_xlabel("Number of bases in feature")
ax.set_ylabel("Number of junctions")
for side in ("top", "right"):
    ax.spines[side].set_visible(False)
ax.legend(handles=[Patch(color=COLORS[s], label=LABELS[s]) for s in SIGNATURES],
          loc="upper right", fontsize=8, frameon=True, handlelength=1.4,
          borderaxespad=0.2)
fig.tight_layout()
fig.savefig(out_pdf, bbox_inches="tight")
