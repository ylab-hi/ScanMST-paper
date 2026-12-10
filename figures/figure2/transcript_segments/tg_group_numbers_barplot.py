#!/usr/bin/env python
"""Figure 2c: transcript segment classification (counts per group, log y).

Usage: tg_group_numbers_barplot.py [tg_group_numbers.tsv] [tg_group_numbers_barplot.pdf]
Input columns: supergroup, group, count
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
from matplotlib.patches import Patch
import pandas as pd

args = sys.argv[1:]
in_tsv = args[0] if len(args) > 0 else 'tg_group_numbers.tsv'
out_pdf = args[1] if len(args) > 1 else 'tg_group_numbers_barplot.pdf'
rcParams.update({"font.size": 9, "mathtext.fontset": "custom",
                 "mathtext.it": "Arial:italic", "mathtext.rm": "Arial"})

df = pd.read_csv(in_tsv, sep='\t')

# supergroup -> (axis label, [(group, legend label, colour), ...]) in plotting order
layout = [
    ("Canonical segment", "Canonical segment", [
        ("3prime_fragment", "3′ fragment", '#4292c6'),
        ("5prime_fragment", "5′ fragment", '#6baed6'),
        ("internal_fragment", "internal fragment", '#9ecae1'),
        ("alternative_end_transcript", "alternative transcript end", '#c6dbef'),
    ]),
    ("Splice-variant segment", "Splice-variant segment", [
        ("alternative_splice_site", "alternative splice sites", '#41ab5d'),
        ("intron_retention", "intron retention", '#74c476'),
        ("exon_skipping", "exon skipping", '#a1d99b'),
        ("mutually_exclusive_exons", "mutually exclusive exons", '#c7e9c0'),
    ]),
    ("Gene-fusion segment", "Gene-fusion\nsegment", [
        ("readthrough fusion", "adjacent", '#fd8d3c'),
        ("non_adjacent fusion", "non-adjacent", '#ffb380'),
    ]),
    ("Neo-segment", "Neo-segment", [
        ("intergenic", "intergenic", '#6e778f'),
        ("antisense", "antisense", '#909cac'),
        ("intronic", "intronic", '#b4bfc7'),
    ]),
]

counts = df.set_index(['supergroup', 'group'])['count']
known = {(sg, g) for sg, _, gs in layout for g, _, _ in gs}
unknown = [k for k in counts.index if k not in known]
if unknown:
    sys.exit(f"Unexpected supergroup/group combinations: {unknown}")

fig, ax = plt.subplots(figsize=(5.2, 3.6))
bar_w, gap = 1.0, 0.6
x = 0.0
centers, xlabels = [], []
legend_cols = []
for sg, sg_label, groups in layout:
    start = x
    handles = []
    for g, label, color in groups:
        ax.bar(x, counts.get((sg, g), 0), width=bar_w * 0.85, color=color, edgecolor='none')
        handles.append(Patch(facecolor=color, edgecolor='none', label=label))
        x += bar_w
    centers.append((start + x - bar_w) / 2)
    n = int(counts.loc[sg].sum()) if sg in counts.index.get_level_values(0) else 0
    xlabels.append(f"{sg_label}\n($n$={n:,})")
    legend_cols.append(handles)
    x += gap

ax.set_yscale('log')
ax.yaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{v:g}"))
ax.set_ylim(bottom=5)
ax.set_xlim(-bar_w * 0.6, x - gap - bar_w * 0.4)
ax.set_xticks(centers)
ax.set_xticklabels(xlabels, fontsize=8)
ax.tick_params(axis='x', length=0)
ax.set_ylabel('Number of transcript segments')
ax.set_title('Transcript segment classification', fontsize=11)
for s in ('top', 'right'):
    ax.spines[s].set_visible(False)

# legend: one column per supergroup, padded with blank entries
rows = max(len(c) for c in legend_cols)
blank = Patch(facecolor='none', edgecolor='none', label='')
handles = [h for col in legend_cols for h in col + [blank] * (rows - len(col))]
ax.legend(handles=handles, labels=[h.get_label() for h in handles], ncol=len(legend_cols),
          loc='upper center', bbox_to_anchor=(0.5, -0.2), frameon=False, fontsize=7.5,
          handlelength=0.8, handleheight=0.8, handletextpad=0.4, columnspacing=1.0,
          labelspacing=0.2)

plt.savefig(out_pdf, bbox_inches='tight')
