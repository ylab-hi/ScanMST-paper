#!/usr/bin/env python3
"""
Create a ranked dot plot of ALL genes grouped by sample (patients only),
with a metadata heatmap below showing Prior resections only.

- Each panel (facet) is a sample
- X-axis: rank of genes (from biggest qvalue to smallest)
- Y-axis: -log10(qvalue)
- Patients only, ordered by number of genes (descending)
- Heatmap row: Prior resections (Yes=#e24b4a, No=#efefef)
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.gridspec as gridspec
import matplotlib.colors as mcolors
import matplotlib
matplotlib.use('Agg')
from matplotlib import rcParams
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

# Input files
COMBINED_INPUT = "all_patients_enrichment.txt"
METAINFO_FILE = "metainfo.txt"
OUTPUT_PREFIX = "enrichment_dotplot"

# Significance threshold
Q_THRESHOLD = 0.05

# Heatmap row definitions: (column in metainfo, short label)
HEATMAP_ROWS = [
    ("Recurrence (No = 0, Yes = 1)", "Recurrence"),
]


def main():
    # ── Load enrichment data ──────────────────────────────────────────────────
    df = pd.read_csv(COMBINED_INPUT, sep='\t')
    print(f"Total genes across patient samples: {len(df)}")
    df['neg_log10_qvalue'] = -np.log10(df['qvalue'].clip(lower=1e-300))
    df['neg_log10_qvalue'] = df['neg_log10_qvalue'].clip(lower=0.01, upper=100)
    df['significant'] = df['qvalue'] < Q_THRESHOLD

    # Re-rank per sample (biggest qvalue → rank 1)
    df_ranked = []
    for sample in df['sample'].unique():
        sdf = df[df['sample'] == sample].copy()
        # Sort qvalue descending (biggest first); use enrichment rank as tiebreaker
        # so rank=1 (lowest p-value) gets the highest plot_rank and is labeled
        sdf = sdf.sort_values(['qvalue', 'rank'], ascending=[False, False])
        sdf['plot_rank'] = range(1, len(sdf) + 1)
        df_ranked.append(sdf)
    df = pd.concat(df_ranked, ignore_index=True)

    # Order samples by number of genes (descending)
    gene_counts = df.groupby('sample').size()
    patients = sorted(df['sample'].unique(), key=lambda x: -gene_counts[x])
    samples_ordered = patients
    n_samples = len(samples_ordered)

    # ── Load metainfo ─────────────────────────────────────────────────────────
    meta = pd.read_csv(METAINFO_FILE, sep='\t')
    # Build case-insensitive lookup: lower(chordoma_id) → row
    meta_lookup = {row["Chordoma ID"].lower(): row for _, row in meta.iterrows()}

    # ── Figure layout with GridSpec ───────────────────────────────────────────
    n_heatmap_rows = len(HEATMAP_ROWS)
    fig = plt.figure(figsize=(n_samples * 0.8, 5))
    gs = gridspec.GridSpec(
        1 + n_heatmap_rows, n_samples,
        height_ratios=[5] + [0.2] * n_heatmap_rows,
        hspace=0.05,
        wspace=0.1,
    )

    # ── Dot plot (top row) ────────────────────────────────────────────────────
    patient_color = '#909cac'
    dot_size = 15
    dot_axes = []

    for idx, sample in enumerate(samples_ordered):
        ax = fig.add_subplot(gs[0, idx], sharey=dot_axes[0] if idx > 0 else None)
        dot_axes.append(ax)
        sdf = df[df['sample'] == sample]

        ax.scatter(sdf['plot_rank'], sdf['neg_log10_qvalue'],
                   c=patient_color, s=dot_size, alpha=0.6, edgecolors='none')

        # Label top gene
        top_gene = sdf.loc[sdf['plot_rank'].idxmax()]
        ax.annotate(top_gene['gene'],
                    xy=(top_gene['plot_rank'], top_gene['neg_log10_qvalue']),
                    xytext=(0, 25), textcoords='offset points',
                    fontsize=10, ha='center', va='bottom',
                    arrowprops=dict(arrowstyle='-', color='black', lw=0.8))

        ax.set_xticks([])
        ax.set_xlabel('')
        ax.axhline(y=-np.log10(0.05), color='red', linestyle='--',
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

    # ── Heatmap rows ──────────────────────────────────────────────────────────
    presection_cmap = mcolors.ListedColormap(['#efefef', '#e24b4a'])  # 0=No, 1=Yes
    presection_norm = mcolors.BoundaryNorm([0, 0.5, 1.5], presection_cmap.N)

    cmaps = [presection_cmap]
    norms = [presection_norm]

    heatmap_axes = [[None] * n_samples for _ in range(n_heatmap_rows)]

    for row_idx, (meta_col, row_label) in enumerate(HEATMAP_ROWS):
        for col_idx, sample in enumerate(samples_ordered):
            ax = fig.add_subplot(gs[1 + row_idx, col_idx])
            heatmap_axes[row_idx][col_idx] = ax

            meta_row = meta_lookup.get(sample.lower())
            if meta_row is not None:
                val = float(meta_row[meta_col])
            else:
                val = np.nan

            ax.pcolormesh([[val]], cmap=cmaps[row_idx], norm=norms[row_idx])

            # Sample name label below last heatmap row
            if row_idx == n_heatmap_rows - 1:
                ax.set_xlabel(sample, fontsize=11, fontweight='bold',
                              rotation=45, ha='right', labelpad=4)
            else:
                ax.set_xlabel('')

            # Row label on leftmost column
            if col_idx == 0:
                ax.set_ylabel(row_label, fontsize=11, rotation=0,
                              ha='right', va='center', labelpad=4)
            else:
                ax.set_ylabel('')

            ax.set_xticks([])
            ax.set_yticks([])
            for spine in ax.spines.values():
                spine.set_visible(False)

    # ── Legend ────────────────────────────────────────────────────────────────
    patient_patch = mpatches.Patch(color=patient_color, label='Patient')
    sig_line = Line2D([0], [0], color='red', linestyle='--', linewidth=0.8,
                      label='q = 0.05')

    fig.legend(handles=[patient_patch, sig_line],
               loc='upper right', bbox_to_anchor=(0.99, 0.99),
               fontsize=9, frameon=True, ncol=2)

    fig.suptitle('Gene Enrichment Ranked by q-value)',
                 fontsize=14, fontweight='bold', y=1.01)

    plt.savefig(f"{OUTPUT_PREFIX}.pdf", dpi=300, bbox_inches='tight')
    plt.savefig(f"{OUTPUT_PREFIX}.png", dpi=300, bbox_inches='tight')
    print(f"Saved: {OUTPUT_PREFIX}.pdf")
    print(f"Saved: {OUTPUT_PREFIX}.png")

    print(f"\nSamples plotted: {n_samples}")
    print(f"  Patients: {len(patients)}")
    print(f"Total genes: {len(df)}")
    print(f"Significant genes (q < 0.05): {df['significant'].sum()}")


if __name__ == '__main__':
    main()
