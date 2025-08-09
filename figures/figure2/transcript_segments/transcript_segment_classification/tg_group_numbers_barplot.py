#!/usr/bin/env python
#-*- coding: utf-8 -*-
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
from matplotlib import rcParams
import seaborn as sns
import matplotlib.patches as patches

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

plt.rcParams['font.size'] = 12
sns.set_theme(font_scale=1.2, style="ticks", palette="muted", color_codes=True)

# Read the data
df = pd.read_csv('../data/combined_TGs.txt', sep='\t')

# Remove the header row if it accidentally got into the data
df = df[df['group'] != 'group']

# Define the order of supergroups
supergroup_order = [
    "Canonical segment",
    "Splice-variant segment",
    "Gene-fusion segment",
    "Neo-segment"
]

# Explicitly defined color palettes
color_palettes = {
    "Canonical segment": {
        "3prime_fragment": '#4292c6',        # Pale blue
        "5prime_fragment": '#6baed6',         # Lightest blue
        "internal_fragment": '#9ecae1',         # Lightest blue
        "alternative_end_transcript": '#c6dbef',         # Lightest blue
    },
    "Splice-variant segment": {
        "alternative_splice_site": '#41ab5d',# darker green
        "intron_retention": '#74c476',       # Light green
        "exon_skipping": '#a1d99b',          # Bright green
        "mutually_exclusive_exons": '#c7e9c0' # Pale green
    },
    "Gene-fusion segment": {
        "readthrough fusion": '#fd8d3c',                 # Deep purple
        "non_adjacent fusion": '#ffb380',                 # Deep purple
    },
    "Neo-segment": {
        "intergenic": '#6e778f',             # Deep orange
        "antisense": '#909cac',              # Very light orange
        "intronic": '#b4bfc7',              # Lightest orange
    }
}

# Aggregate the data
df_grouped = df.groupby(['supergroup', 'group']).size().reset_index(name='count')

# Create the figure and axes
fig, ax = plt.subplots(figsize=(12, 7))

# Create the grouped bar plot
current_x = 0
bar_width = 0.35  # Reduced bar width
bar_spacing = 0.1  # Added small space between bars
group_spacing = 0.5

# To track x positions for x-tick labels
x_tick_positions = []
x_tick_labels = []

# Iterate through supergroups in the specified order
for supergroup in supergroup_order:
    # Filter data for this supergroup
    supergroup_data = df_grouped[df_grouped['supergroup'] == supergroup]
    
    # Sort groups by count within the supergroup
    supergroup_data = supergroup_data.sort_values('count', ascending=False)
    
    # Plot bars for this supergroup
    for _, row in supergroup_data.iterrows():
        # Use the group color if defined, otherwise use a default color
        color = color_palettes[supergroup].get(row['group'], '#808080')  # Default to gray if not found
        
        ax.bar(current_x, row['count'], 
               width=bar_width, 
               color=color,
               edgecolor='none', 
               linewidth=0.5)
        
        # Store x-tick information
        x_tick_positions.append(current_x)
        x_tick_labels.append(row['group'])
        
        current_x += bar_width + bar_spacing
    
    # Add spacing between supergroups
    current_x += group_spacing

# Customize the plot
ax.set_yscale('log')
ax.set_xlabel('')
ax.set_ylabel('Number of Transcript Segments')
ax.set_title('Distribution of Transcript Segment Groups by Supergroup')

# Set x-ticks and labels
ax.set_xticks(x_tick_positions)
ax.set_xticklabels(x_tick_labels, rotation=45, ha='right')

plt.tight_layout()

# Save the figure
plt.savefig('tg_group_numbers_barplot.pdf', bbox_inches='tight')

# Print out the aggregated data
markdown_str = df_grouped.to_markdown(index=False, numalign="left", stralign="left")

# Save to a file
with open("tg_group_numbers.md", "w", encoding="utf-8") as f:
    f.write(markdown_str)
