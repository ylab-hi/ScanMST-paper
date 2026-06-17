import argparse
import pandas as pd
import matplotlib.pyplot as plt
import os

import matplotlib
matplotlib.use('Agg')
from matplotlib import rcParams
# Set global font properties to Arial
rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": "Arial",
        "pdf.fonttype": 42,  # Embed fonts as Type 3 fonts for compatibility
        "ps.fonttype": 42,
        "text.usetex": False,
        "svg.fonttype": "none",
    }
)

parser = argparse.ArgumentParser(description='Plot tg_pair_category stacked bar chart.')
parser.add_argument('--input', default='all_cell_lines_combined.txt',
                    help='Combined input TSV with a "sample" column (default: all_patients_combined.txt)')
parser.add_argument('--output', default='tg_pair_category_stacked_barplot',
                    help='Output file base name without extension (default: tg_pair_category_stacked_barplot)')
args = parser.parse_args()

df = pd.read_csv(args.input, sep='\t')

# Categories to track
categories = ['Neo-Neo', 'Gene-Neo', 'Inter-Gene', 'Intra-Gene']

# Calculate per-sample percentages
results = {}
for sample_name, group in df.groupby('sample'):
    counts = group['tg_pair_category'].value_counts()
    total = counts.sum()
    results[sample_name] = {
        cat: (counts[cat] / total) * 100 if cat in counts.index else 0
        for cat in categories
    }

# Convert to DataFrame
results_df = pd.DataFrame(results).T

# Sort by Gene-Neo percentage
results_df = results_df.sort_values('Gene-Neo', ascending=True)

# Reorder columns for consistent stacking (Gene-Neo at bottom, then Neo-Neo, Inter-Gene, Intra-Gene)
stack_order = ['Gene-Neo', 'Neo-Neo', 'Inter-Gene', 'Intra-Gene']
results_df = results_df[stack_order]

print("Percentages by sample (patients only):")
print(results_df.round(2))

# Create stacked bar plot
fig, ax = plt.subplots(figsize=(12, 8))

# Colors for each category
colors = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728']

# Plot stacked bars
results_df.plot(kind='bar', stacked=True, ax=ax, color=colors, width=0.8)

# Customize plot
ax.set_xlabel('Sample', fontsize=12)
ax.set_ylabel('Percentage (%)', fontsize=12)
ax.set_ylim(0, 100)
title_label = os.path.splitext(os.path.basename(args.input))[0]
ax.set_title(f'Transcript segment link annotation distribution by sample ({title_label})', fontsize=14)
ax.legend(title='segment link annotation category', bbox_to_anchor=(1.02, 1), loc='upper left')

# Rotate x-axis labels for readability
plt.xticks(rotation=45, ha='right')

# Adjust layout
plt.tight_layout()

# Save figure
plt.savefig(f'{args.output}.pdf', dpi=300, bbox_inches='tight')
plt.savefig(f'{args.output}.png', dpi=300, bbox_inches='tight')

print(f"\nPlot saved as '{args.output}.pdf' and '{args.output}.png'")
