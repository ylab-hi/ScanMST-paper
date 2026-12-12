#!/usr/bin/env python
"""Figure S2d: supporting-read (SR) saturation curves. Fraction of PacBio Iso-Seq
segment links also found in ONT, Illumina, or ONT or Illumina, versus SR cutoff.

Usage: saturation_lineplot.py [saturation_lineplot.tsv] [saturation_lineplot.pdf]
Input columns: sr_cutoff, total_num_passed_sr, ont_support_num, ont_support_fraction,
               ont_and_illumina_support_num, ont_and_illumina_support_fraction,
               illumina_support_num, illumina_support_fraction, cell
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
import matplotlib.ticker as mtick
import pandas as pd
import seaborn as sns

sns.set(font_scale=1.8, style="ticks", palette="muted", color_codes=True)
rcParams.update({"font.family": "sans-serif", "font.sans-serif": "Arial"})

args = sys.argv[1:]
in_tsv = args[0] if len(args) > 0 else 'saturation_lineplot.tsv'
out_pdf = args[1] if len(args) > 1 else 'saturation_lineplot.pdf'

SR_LINE = 3
CELL_ORDER = ["22Rv1", "LNCaP", "DU145", "LuCaP 35CR", "PC3", "VCaP"]
PANELS = [
    ("ont_support_fraction", "Shared percentage (%)\nwith ONT"),
    ("illumina_support_fraction", "Shared percentage (%)\nwith Illumina"),
    ("ont_and_illumina_support_fraction", "Shared percentage (%)\nwith ONT and Illumina"),
]
X_TICKS = [1, 5, 10, 15]

data = pd.read_csv(in_tsv, sep='\t')
data['cell'] = data['cell'].replace({'LuCaP': 'LuCaP 35CR'})
order = [c for c in CELL_ORDER if c in set(data['cell'])]
order += sorted(set(data['cell']) - set(order))

fig, axes = plt.subplots(nrows=1, ncols=3, figsize=(18, 6))
for i, (ax, (col, ylabel)) in enumerate(zip(axes, PANELS)):
    sns.lineplot(data=data, x="sr_cutoff", y=col, hue="cell", style="cell",
                 hue_order=order, style_order=order,
                 markers=True, dashes=False, ax=ax, markersize=10)
    ax.axvline(SR_LINE, color="gray", lw=1.2, zorder=0)
    ax.text(SR_LINE + 0.2, 0.15, f"SR={SR_LINE}", color="black",
            ha="left", va="center", transform=ax.get_xaxis_transform())
    ax.set(xlabel="SR cutoff", ylabel=ylabel)
    ax.set_xticks(X_TICKS)
    ax.set_xticklabels(X_TICKS)
    ax.yaxis.set_major_formatter(mtick.PercentFormatter(1.0, symbol=""))
    ax.set_ylim((0, 1.05))
    if i < len(PANELS) - 1:
        ax.get_legend().remove()
    else:
        ax.legend(title="Sample", loc="lower right", frameon=True, bbox_to_anchor=(1.06, 0.0))
sns.despine(trim=True, left=False)
fig.tight_layout(w_pad=1.1)
fig.savefig(out_pdf, dpi=300, facecolor="w", edgecolor="w", bbox_inches="tight")
