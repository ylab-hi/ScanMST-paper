#!/usr/bin/env python
"""Figure 2f (bottom): number of segment links per subclass, grouped by link type.

Usage: segment_link_barplot.py [segment_link_counts.tsv] [link_barplot.pdf]
Input columns: Link, subtype, number
"""
import sys

import matplotlib
matplotlib.use('Agg')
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
import matplotlib.ticker as mticker
import pandas as pd

args = sys.argv[1:]
in_tsv = args[0] if len(args) > 0 else 'segment_link_counts.tsv'
out_pdf = args[1] if len(args) > 1 else 'link_barplot.pdf'
rcParams.update({"font.size": 9, "mathtext.fontset": "custom",
                 "mathtext.it": "Arial:italic", "mathtext.rm": "Arial"})

layout = [
    ("ICRL", "#ab444f", ["I", "X"]),
    ("ICTL", "#e3bc99", ["II", "III", "VIII", "IX"]),
    ("ITPL", "#5da0c5", ["V", "VI"]),
    ("ITTL", "#a1ece7", ["IV", "VII"]),
]

data = pd.read_csv(in_tsv, sep='\t')
counts = data.groupby(['Link', 'subtype'])['number'].sum()
known = {(l, s) for l, _, subs in layout for s in subs}
unknown = [k for k in counts.index if k not in known]
if unknown:
    sys.exit(f"Unexpected Link/subtype combinations: {unknown}")

fig, ax = plt.subplots(figsize=(4.0, 2.4))
x, gap, bar_w = 0.0, 0.8, 0.45
ticks, tick_labels, groups = [], [], []
for link, color, subs in layout:
    start = x
    for s in subs:
        ax.bar(x, counts.get((link, s), 0), width=bar_w, color=color, edgecolor='none')
        ticks.append(x)
        tick_labels.append(s)
        x += 1
    n = int(sum(counts.get((link, s), 0) for s in subs))
    groups.append(((start + x - 1) / 2, f"{link}\n($n$={n:,})", start, x - 1))
    x += gap - 1 + 1

ax.set_xticks(ticks)
ax.set_xticklabels(tick_labels, fontsize=8)
ax.set_xlim(-0.6, x - gap + 0.6 - 1 + 1)
ax.yaxis.set_major_locator(mticker.MaxNLocator(nbins=8, integer=True, steps=[1, 2, 5, 10]))
ax.set_ylabel('Number')
for s in ('top', 'right'):
    ax.spines[s].set_visible(False)
ax.spines['bottom'].set_visible(False)
ax.axhline(0, color='black', lw=0.8)

# group bracket line + link label under the subtype ticks
for cx, label, lo, hi in groups:
    ax.annotate('', xy=(lo - 0.3, -0.13), xytext=(hi + 0.3, -0.13),
                xycoords=('data', 'axes fraction'), textcoords=('data', 'axes fraction'),
                arrowprops=dict(arrowstyle='-', lw=0.8, color='black'), annotation_clip=False)
    ax.text(cx, -0.16, label, transform=ax.get_xaxis_transform(), ha='center', va='top',
            fontsize=8)

plt.savefig(out_pdf, bbox_inches='tight')
