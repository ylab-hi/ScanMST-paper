#!/usr/bin/env python
"""Figure 7c: ranked dot plot of MST-associated gene enrichment per chordoma patient,
with a Recurrence row below.

- One panel per patient, ordered by number of genes hit by >=1 MST (descending)
- X: gene rank within the patient (largest q-value first); Y: -log10(FDR), log scale
- The top gene of each patient is labelled; dashed line = FDR 0.05

Usage: enrichment_dotplot.py [enrichment_dotplot.tsv] [enrichment_dotplot.pdf]
Input columns: sample, label, n_mst_genes, recurrence (0/1), gene, qvalue, rank
A PNG is written next to the PDF.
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
import matplotlib.colors as mcolors
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

args = sys.argv[1:]
in_tsv = args[0] if len(args) > 0 else 'enrichment_dotplot.tsv'
out_pdf = args[1] if len(args) > 1 else 'enrichment_dotplot.pdf'

Q_THRESHOLD = 0.05
THRESHOLD_COLOR = '#b22222'
DOT_COLOR = '#909cac'
YLABEL = 'MST-associated gene enrichment\n(-log$_{10}$FDR)'
FIG_HEIGHT = 5 * 0.65
BOLD_GENES = {'MET'}
LABEL_OFFSETS = (18, 38)      # points above the top dot; alternated between panels

df = pd.read_csv(in_tsv, sep='\t')
df['nlq'] = (-np.log10(df['qvalue'].clip(lower=1e-300))).clip(lower=0.01, upper=100)

# rank within patient: largest q-value first (rank column breaks ties)
df = df.sort_values(['sample', 'qvalue', 'rank'], ascending=[True, False, False])
df['plot_rank'] = df.groupby('sample').cumcount() + 1

order = (df.drop_duplicates('sample').sort_values('n_mst_genes', ascending=False,
                                                   kind='stable'))
samples = list(order['sample'])
n = len(samples)

fig = plt.figure(figsize=(n * 0.8, FIG_HEIGHT))
gs = gridspec.GridSpec(2, n, height_ratios=[5, 0.2], hspace=0.05, wspace=0.1)

dot_axes = []
for i, s in enumerate(samples):
    ax = fig.add_subplot(gs[0, i], sharey=dot_axes[0] if i else None)
    dot_axes.append(ax)
    sdf = df[df['sample'] == s]
    ax.scatter(sdf['plot_rank'], sdf['nlq'], c=DOT_COLOR, s=15, alpha=0.6, edgecolors='none')
    ax.patch.set_visible(False)

    top = sdf.loc[sdf['plot_rank'].idxmax()]
    ax.annotate(top['gene'], xy=(top['plot_rank'], top['nlq']),
                xytext=(0, LABEL_OFFSETS[i % 2]), textcoords='offset points',
                fontsize=10, ha='center', va='bottom', annotation_clip=False,
                fontweight='bold' if top['gene'] in BOLD_GENES else 'normal',
                arrowprops=dict(arrowstyle='-', color='black', lw=0.8), zorder=10)

    ax.set_xticks([])
    ax.axhline(y=-np.log10(Q_THRESHOLD), color=THRESHOLD_COLOR, linestyle='--', linewidth=0.8)
    ax.set_yscale('log')
    for side in ('top', 'right', 'bottom'):
        ax.spines[side].set_visible(False)
    if i == 0:
        ax.set_ylabel(YLABEL, fontsize=11)
        ax.tick_params(axis='y', labelsize=10)
    else:
        ax.tick_params(axis='y', which='both', left=False, labelleft=False)
        ax.spines['left'].set_visible(False)

# Recurrence row (0 = No, 1 = Yes)
cmap = mcolors.ListedColormap(['#efefef', '#e24b4a'])
norm = mcolors.BoundaryNorm([0, 0.5, 1.5], cmap.N)
for i, (_, r) in enumerate(order.iterrows()):
    ax = fig.add_subplot(gs[1, i])
    ax.pcolormesh([[float(r['recurrence'])]], cmap=cmap, norm=norm)
    ax.set_xlabel(r['label'], fontsize=10, rotation=30, ha='right', labelpad=4)
    if i == 0:
        ax.set_ylabel('Recurrence', fontsize=11, rotation=0, ha='right', va='center', labelpad=4)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)

# legends inside, bottom right
sig_line = Line2D([0], [0], color=THRESHOLD_COLOR, linestyle='--', linewidth=1.2,
                  label='threshold FDR = 0.05')
dot_axes[-1].legend(handles=[sig_line], loc='lower right',
                    bbox_to_anchor=(1.0, 0.14 * 5 / FIG_HEIGHT),
                    fontsize=9, frameon=True, handlelength=2.5)
fig.legend(handles=[mpatches.Patch(color='#e24b4a', label='Yes'),
                    mpatches.Patch(color='#efefef', label='No')],
           title='Recurrence', loc='lower right',
           bbox_to_anchor=(dot_axes[-1].get_position().x1, dot_axes[-1].get_position().y0),
           ncol=2, fontsize=9, title_fontsize=9, frameon=False, alignment='left',
           handlelength=1.5, columnspacing=0.8)

plt.savefig(out_pdf, dpi=300, bbox_inches='tight')
plt.savefig(out_pdf.rsplit('.', 1)[0] + '.png', dpi=300, bbox_inches='tight')
