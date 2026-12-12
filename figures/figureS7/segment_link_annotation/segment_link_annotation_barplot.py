#!/usr/bin/env python
"""Figure S7b (left): per-cell-line percentage of transcript segment link annotation
categories, sorted by Gene-Neo ascending.

Usage: segment_link_annotation_barplot.py [segment_link_annotation_barplot.tsv] [segment_link_annotation_barplot.pdf]
Input columns: sample, label, {Gene-Neo,Neo-Neo,Inter-Gene,Intra-Gene}_n, {...}_pct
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
import pandas as pd

args = sys.argv[1:]
in_tsv = args[0] if len(args) > 0 else 'segment_link_annotation_barplot.tsv'
out_pdf = args[1] if len(args) > 1 else 'segment_link_annotation_barplot.pdf'

STACK = ['Gene-Neo', 'Neo-Neo', 'Inter-Gene', 'Intra-Gene']   # bottom -> top
COLORS = {'Gene-Neo': '#b8d7e9', 'Neo-Neo': '#d6c7da',
          'Inter-Gene': '#a5c9a5', 'Intra-Gene': '#fdcb8c'}

df = pd.read_csv(in_tsv, sep='\t')
df = df.sort_values('Gene-Neo_pct', kind='stable')

n = len(df)
fig, ax = plt.subplots(figsize=(max(2.2, 0.3 * n + 1.2), 3.2))
x = range(n)
bottom = [0.0] * n
for cat in STACK:
    ax.bar(x, df[f'{cat}_pct'], bottom=bottom, width=0.8, color=COLORS[cat], label=cat,
           edgecolor='none')
    bottom = [b + v for b, v in zip(bottom, df[f'{cat}_pct'])]

ax.set_xticks(list(x))
ax.set_xticklabels(df['label'], rotation=45, ha='right', rotation_mode='anchor', fontsize=9)
ax.set_xlim(-0.6, n - 0.4)
ax.set_ylim(0, 100)
ax.set_ylabel('Percentage (%)', fontsize=11)
ax.set_title('Transcript segment link annotation distribution', fontsize=11)
for s in ('top', 'right'):
    ax.spines[s].set_visible(False)
ax.legend(title='Category', fontsize=8, title_fontsize=8, frameon=True,
          loc='upper left', bbox_to_anchor=(1.01, 0.6), handlelength=1.2)

plt.savefig(out_pdf, bbox_inches='tight')
