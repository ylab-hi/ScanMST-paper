#!/usr/bin/env python
"""Figure S7c: ranked dot plot of MST-associated gene enrichment per chordoma cell line.

- One panel per cell line, ordered by number of genes hit by >=1 MST (descending)
- X: gene rank within the cell line (largest q-value first); Y: -log10(FDR), log scale
- The top gene of each cell line is labelled (UM-Chor1: KPNA1 and PBRM1);
  dashed line = FDR 0.05

Usage: enrichment_dotplot.py [enrichment_dotplot.tsv] [enrichment_dotplot.pdf]
Input columns: sample, label, n_mst_genes, gene, qvalue, rank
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
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

args = sys.argv[1:]
in_tsv = args[0] if len(args) > 0 else 'enrichment_dotplot.tsv'
out_pdf = args[1] if len(args) > 1 else 'enrichment_dotplot.pdf'

Q_THRESHOLD = 0.05
THRESHOLD_COLOR = '#d62728'
DOT_COLOR = '#d4a373'
YLABEL = 'MST-associated gene enrichment\n(-log$_{10}$FDR)'
HIGHLIGHT_GENES = {'UMChor1': ['KPNA1', 'PBRM1']}   # labelled instead of the top gene
BOLD_GENES = {'KPNA1', 'PBRM1'}

df = pd.read_csv(in_tsv, sep='\t')
df['nlq'] = (-np.log10(df['qvalue'].clip(lower=1e-300))).clip(lower=0.01, upper=100)

# rank within cell line: largest q-value first (rank column breaks ties)
df = df.sort_values(['sample', 'qvalue', 'rank'], ascending=[True, False, False])
df['plot_rank'] = df.groupby('sample').cumcount() + 1

order = (df.drop_duplicates('sample').sort_values('n_mst_genes', ascending=False,
                                                   kind='stable'))
samples = list(order['sample'])
labels = dict(zip(order['sample'], order['label']))
n = len(samples)

fig, axes = plt.subplots(1, n, figsize=(n * 0.85, 4.5), sharey=True,
                         gridspec_kw={'wspace': 0.1}, squeeze=False)
axes = axes[0]

for i, (ax, s) in enumerate(zip(axes, samples)):
    sdf = df[df['sample'] == s]
    ax.scatter(sdf['plot_rank'], sdf['nlq'], c=DOT_COLOR, s=15, alpha=0.6, edgecolors='none')
    ax.patch.set_visible(False)   # so labels are not hidden behind the next panel

    if s in HIGHLIGHT_GENES:
        to_label = sdf[sdf['gene'].isin(HIGHLIGHT_GENES[s])].sort_values('plot_rank')
    else:
        to_label = sdf.loc[[sdf['plot_rank'].idxmax()]]
    n_lab = len(to_label)
    for j, (_, r) in enumerate(to_label.iterrows()):
        # several labels in one panel: spread left/right and up so they do not overlap
        dx = 0 if n_lab == 1 else (-14 if j == 0 else 14)
        dy = 25 if n_lab == 1 else (22 if j == 0 else 38)
        ax.annotate(r['gene'], xy=(r['plot_rank'], r['nlq']),
                    xytext=(dx, dy), textcoords='offset points',
                    fontsize=10, ha='center', va='bottom', annotation_clip=False,
                    fontweight='bold' if r['gene'] in BOLD_GENES else 'normal',
                    arrowprops=dict(arrowstyle='-', color='black', lw=0.8), zorder=10)

    ax.set_xticks([])
    ax.set_xlabel(labels[s], fontsize=10, rotation=45, ha='right', labelpad=4)
    ax.axhline(y=-np.log10(Q_THRESHOLD), color=THRESHOLD_COLOR, linestyle='--', linewidth=1.0)
    ax.set_yscale('log')
    for side in ('top', 'right'):
        ax.spines[side].set_visible(False)
    if i == 0:
        ax.set_ylabel(YLABEL, fontsize=12)
        ax.tick_params(axis='y', labelsize=10)
    else:
        ax.tick_params(axis='y', which='both', left=False, labelleft=False)
        ax.spines['left'].set_visible(False)

# legend inside, lower right
sig_line = Line2D([0], [0], color=THRESHOLD_COLOR, linestyle='--', linewidth=1.2,
                  label='threshold FDR = 0.05')
fig.legend(handles=[sig_line], loc='lower right',
           bbox_to_anchor=(axes[-1].get_position().x1, axes[-1].get_position().y0 + 0.06),
           fontsize=9, frameon=True, handlelength=2.5)

plt.savefig(out_pdf, dpi=300, bbox_inches='tight')
plt.savefig(out_pdf.rsplit('.', 1)[0] + '.png', dpi=300, bbox_inches='tight')
