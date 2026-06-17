#!/usr/bin/env python3
"""
Create a ranked dot plot of ALL genes grouped by cell line sample.

- Each panel is a cell line sample
- X-axis: rank of genes (biggest qvalue → rank 1, smallest → highest plot_rank)
- Y-axis: -log10(qvalue) on log scale
- Samples ordered by number of genes (descending)
- Cell line color: #d4a373
"""

import matplotlib
matplotlib.use('Agg')
from matplotlib import rcParams
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D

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

COMBINED_INPUT = "all_cell_lines_enrichment.txt"
OUTPUT_PREFIX = "cell_lines_enrichment_dotplot"
Q_THRESHOLD = 0.05
DOT_COLOR = "#d4a373"
DOT_SIZE = 15

# Genes to highlight per sample (instead of just the top gene)
HIGHLIGHT_GENES = {"UMChor1": ["KPNA1", "PBRM1"]}


def main():
    df = pd.read_csv(COMBINED_INPUT, sep='\t')
    print(f"Total genes across cell line samples: {len(df)}")

    df['neg_log10_qvalue'] = -np.log10(df['qvalue'].clip(lower=1e-300))
    df['neg_log10_qvalue'] = df['neg_log10_qvalue'].clip(lower=0.01, upper=100)
    df['significant'] = df['qvalue'] < Q_THRESHOLD

    # Re-rank per sample: biggest qvalue → plot_rank=1, smallest → highest plot_rank
    df_ranked = []
    for sample in df['sample'].unique():
        sdf = df[df['sample'] == sample].copy()
        sdf = sdf.sort_values(['qvalue', 'rank'], ascending=[False, False])
        sdf['plot_rank'] = range(1, len(sdf) + 1)
        df_ranked.append(sdf)
    df = pd.concat(df_ranked, ignore_index=True)

    # Order samples by number of genes (descending)
    gene_counts = df.groupby('sample').size()
    samples_ordered = sorted(df['sample'].unique(), key=lambda x: -gene_counts[x])
    n_samples = len(samples_ordered)

    fig, axes = plt.subplots(
        1, n_samples,
        figsize=(n_samples * 0.8, 5),
        sharey=True,
        gridspec_kw={'wspace': 0.1},
    )
    if n_samples == 1:
        axes = [axes]

    for idx, (ax, sample) in enumerate(zip(axes, samples_ordered)):
        sdf = df[df['sample'] == sample]

        ax.scatter(sdf['plot_rank'], sdf['neg_log10_qvalue'],
                   c=DOT_COLOR, s=DOT_SIZE, alpha=0.6, edgecolors='none')

        # Determine which genes to label
        if sample in HIGHLIGHT_GENES:
            genes_to_label = sdf[sdf['gene'].isin(HIGHLIGHT_GENES[sample])]
        else:
            genes_to_label = sdf.loc[[sdf['plot_rank'].idxmax()]]

        for _, gene_row in genes_to_label.iterrows():
            ax.annotate(
                gene_row['gene'],
                xy=(gene_row['plot_rank'], gene_row['neg_log10_qvalue']),
                xytext=(0, 25), textcoords='offset points',
                fontsize=10, ha='center', va='bottom',
                arrowprops=dict(arrowstyle='-', color='black', lw=0.8),
            )

        ax.set_xticks([])
        ax.set_xlabel(sample, fontsize=11, fontweight='bold',
                      rotation=45, ha='right', labelpad=4)
        ax.axhline(y=-np.log10(Q_THRESHOLD), color='red', linestyle='--',
                   linewidth=0.8, alpha=0.7)
        ax.set_yscale('log')
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)
        ax.spines['bottom'].set_visible(False)

        if idx == 0:
            ax.set_ylabel('MST-associated gene enrichment', fontsize=14)
            ax.tick_params(axis='y', labelsize=10)
        else:
            ax.set_ylabel('')
            ax.tick_params(axis='y', which='both', left=False, labelleft=False)
            ax.spines['left'].set_visible(False)

    # Legend
    cell_patch = mpatches.Patch(color=DOT_COLOR, label='Cell line')
    sig_line = Line2D([0], [0], color='red', linestyle='--', linewidth=0.8,
                      label='q = 0.05')
    fig.legend(handles=[cell_patch, sig_line],
               loc='upper right', bbox_to_anchor=(0.99, 0.99),
               fontsize=9, frameon=True, ncol=2)

    fig.suptitle('Gene Enrichment Ranked by q-value',
                 fontsize=14, fontweight='bold', y=1.01)

    plt.savefig(f"{OUTPUT_PREFIX}.pdf", dpi=300, bbox_inches='tight')
    plt.savefig(f"{OUTPUT_PREFIX}.png", dpi=300, bbox_inches='tight')
    print(f"Saved: {OUTPUT_PREFIX}.pdf")
    print(f"Saved: {OUTPUT_PREFIX}.png")

    print(f"\nSamples plotted: {n_samples}")
    print(f"  Cell lines: {samples_ordered}")
    print(f"Total genes: {len(df)}")
    print(f"Significant genes (q < 0.05): {df['significant'].sum()}")


if __name__ == '__main__':
    main()
