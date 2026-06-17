#!/usr/bin/env python3
"""
Read combined_adjacent_sv_with_mechanism_with_overlapping.txt, count breakpoint
overlapping categories per mechanism, and produce a stacked percentage barplot.
"""

import csv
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
from collections import defaultdict

# ── 1. Read and count ────────────────────────────────────────────────────────

file_path = "combined_adjacent_sv_with_mechanism_with_overlapping.txt"
mechanisms = ['readthrough', 'splicing']
overlapping_categories = ['within_intron', 'within_exon', 'within_intergenic']

counts = {m: defaultdict(int) for m in mechanisms}

with open(file_path, 'r') as f:
    reader = csv.DictReader(f, delimiter='\t')
    for row in reader:
        mechanism = row.get('mechanism', '').strip()
        if mechanism not in mechanisms:
            continue
        for field in ('breakpoint_source_overlapping', 'breakpoint_target_overlapping'):
            cat = row.get(field, '').strip()
            if cat in overlapping_categories:
                counts[mechanism][cat] += 1

# ── 2. Print summary ─────────────────────────────────────────────────────────

for mechanism in mechanisms:
    print(f"\n{'='*60}")
    print(f"Mechanism: {mechanism}")
    print(f"{'='*60}")
    print("\n--- Total Segments (source + target combined) ---")
    for cat in overlapping_categories:
        print(f"  {cat}: {counts[mechanism][cat]}")

print(f"\n{'='*60}")
print("SUMMARY TABLE")
print(f"{'='*60}")
print(f"\n{'Category':<25} {'readthrough':<15} {'splicing':<15}")
print("-" * 55)
for cat in overlapping_categories:
    print(f"{cat:<25} {counts['readthrough'][cat]:<15} {counts['splicing'][cat]:<15}")

# ── 3. Compute percentages ───────────────────────────────────────────────────

percentages = {}
for mechanism in mechanisms:
    total = sum(counts[mechanism].values())
    percentages[mechanism] = {
        cat: (counts[mechanism][cat] / total) * 100 for cat in overlapping_categories
    }

# ── 4. Plot ──────────────────────────────────────────────────────────────────

# Bar order: readthrough (left), splicing (right)  —  mirrors old jump-fuse / jump-splice order
category_labels = ['Intron', 'Exon', 'Intergenic']

colors = {
    'within_intron': '#6b8bc3',
    'within_exon': '#96a88f',
    'within_intergenic': '#d9a89f',
}

x_pos = np.arange(len(mechanisms))
width = 0.2

fig, ax = plt.subplots(figsize=(6, 6))

# Stack order: within_intergenic (bottom), within_intron (middle), within_exon (top)
p_intergenic = [percentages[m]['within_intergenic'] for m in mechanisms]
p_intron     = [percentages[m]['within_intron']     for m in mechanisms]
p_exon       = [percentages[m]['within_exon']       for m in mechanisms]

bars1 = ax.bar(x_pos, p_intergenic, width,
               label=category_labels[2], color=colors['within_intergenic'],
               edgecolor='black', linewidth=0.5)
bars2 = ax.bar(x_pos, p_intron, width, bottom=p_intergenic,
               label=category_labels[0], color=colors['within_intron'],
               edgecolor='black', linewidth=0.5)
bars3 = ax.bar(x_pos, p_exon, width,
               bottom=[p_intergenic[i] + p_intron[i] for i in range(len(mechanisms))],
               label=category_labels[1], color=colors['within_exon'],
               edgecolor='black', linewidth=0.5)

ax.set_ylabel('Percentage (%)', fontsize=12, fontweight='bold')
ax.set_title('Segment Distribution by Mechanism', fontsize=14, fontweight='bold', pad=20)
ax.set_xticks(x_pos)
ax.set_xticklabels(['Readthrough', 'Splicing'], fontsize=11, fontweight='bold')
ax.set_xlim(-0.2, 1.2)
ax.set_ylim(0, 100)
ax.set_yticks(np.arange(0, 101, 10))
ax.grid(axis='y', alpha=0.3, linestyle='--', linewidth=0.5)
ax.legend(loc='upper right', frameon=True, framealpha=0.9, fontsize=10)

# Percentage labels inside each segment
for i, mechanism in enumerate(mechanisms):
    y_pos = 0
    for cat in ('within_intergenic', 'within_intron', 'within_exon'):
        pct = percentages[mechanism][cat]
        if pct > 2:
            ax.text(i, y_pos + pct / 2, f'{pct:.1f}%',
                    ha='center', va='center', fontsize=9, fontweight='bold', color='white')
        y_pos += pct

plt.tight_layout()

output_pdf = 'segment_distribution_comparison.pdf'
plt.savefig(output_pdf, format='pdf', dpi=300, bbox_inches='tight')
print(f"\nFigure saved as: {output_pdf}")

output_png = 'segment_distribution_comparison.png'
plt.savefig(output_png, format='png', dpi=300, bbox_inches='tight')
print(f"Figure also saved as: {output_png}")

plt.close()
