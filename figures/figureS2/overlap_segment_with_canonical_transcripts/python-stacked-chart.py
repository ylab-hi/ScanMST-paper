import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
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



# Read the data from the file
def create_stacked_bar_chart(input_file, output_file, title):
    # Read the TSV file
    df = pd.read_csv(input_file, sep='\t')
    
    # Calculate total and percentages
    df['total'] = df['shared'] + df['not_shared']
    df['shared_percent'] = df['shared'] / df['total'] * 100
    df['not_shared_percent'] = df['not_shared'] / df['total'] * 100
    
    # Sort by not_shared percentage in descending order
    df = df.sort_values('not_shared_percent', ascending=False)
    
    # Create figure and axis
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 8), gridspec_kw={'width_ratios': [2, 1]})
    
    # Create the 100% stacked bar chart
    bars = ax1.barh(df['cell'], df['shared_percent'], color='#8884d8', label='Shared')
    ax1.barh(df['cell'], df['not_shared_percent'], left=df['shared_percent'], color='#82ca9d', label='Not Shared')
    
    # Customize the stacked bar chart
    ax1.set_title(f'{title}', fontsize=16, pad=20)
    ax1.set_xlabel('Percentage (%)', fontsize=12)
    ax1.set_xlim(0, 100)
    ax1.grid(axis='x', linestyle='--', alpha=0.7)
    ax1.legend(loc='lower center', bbox_to_anchor=(0.5, -0.15), ncol=2)
    
    # Add percentage and count labels on the bars
    for i, cell in enumerate(df['cell']):
        # Get values for the current cell line
        shared_percent = df.loc[df['cell'] == cell, 'shared_percent'].values[0]
        shared_count = df.loc[df['cell'] == cell, 'shared'].values[0]
        not_shared_percent = df.loc[df['cell'] == cell, 'not_shared_percent'].values[0]
        not_shared_count = df.loc[df['cell'] == cell, 'not_shared'].values[0]
        
        # Only add text if there's enough space (>5%)
        if shared_percent > 5:
            ax1.text(shared_percent/2, i, f"{shared_percent:.1f}% (n={int(shared_count)})",
                    va='center', ha='center', color='white', fontweight='bold', fontsize=12)
        
        if not_shared_percent > 5:
            ax1.text(shared_percent + not_shared_percent/2, i, f"{not_shared_percent:.1f}% (n={int(not_shared_count)})", 
                    va='center', ha='center', color='white', fontweight='bold', fontsize=12)
    
    # Create a table with the data
    # Hide the second axis plot and just use it for the table
    ax2.axis('off')
    table_data = [
        ['Cell Line', 'Shared', 'Not Shared', 'Total', 'Shared %', 'Not Shared %']
    ]
    
    for _, row in df.iterrows():
        table_data.append([
            row['cell'],
            int(row['shared']),
            int(row['not_shared']),
            int(row['total']),
            f"{row['shared_percent']:.1f}%",
            f"{row['not_shared_percent']:.1f}%"
        ])
    
    table = ax2.table(
        cellText=table_data,
        loc='center',
        cellLoc='center',
        colWidths=[0.15, 0.15, 0.15, 0.15, 0.15, 0.15]
    )
    
    # Style the table
    table.auto_set_font_size(False)
    table.set_fontsize(10)
    table.scale(1, 1.5)  # Adjust table size
    
    # Style the header row
    for j in range(len(table_data[0])):
        table[(0, j)].set_facecolor('#4472C4')
        table[(0, j)].set_text_props(color='white', fontweight='bold')
    
    # Apply alternating row colors
    for i in range(1, len(table_data)):
        for j in range(len(table_data[0])):
            if i % 2 == 0:
                table[(i, j)].set_facecolor('#D9E1F2')
            else:
                table[(i, j)].set_facecolor('#E9EDF4')
    
    plt.tight_layout()
    plt.subplots_adjust(bottom=0.2)  # Make room for the legend
    
    # Save the figure
    plt.savefig(f'{output_file}', dpi=300, bbox_inches='tight')
    
    # Show the plot
    plt.show()
    
    # Print data table for reference
    print("\nData Table:")
    print(df[['cell', 'shared', 'not_shared', 'total', 'shared_percent', 'not_shared_percent']])

# Example usage
if __name__ == "__main__":
    create_stacked_bar_chart('./splice_variant_segment/stats.txt', './splice_variant_segment/plot.pdf', 'Overlap of splice-variant segments from NCLTs with canonical transcripts')
    create_stacked_bar_chart('./gene_fusion_segment/stats.txt', './gene_fusion_segment/plot.pdf', 'Overlap of gene-fusion segments from NCLTs with canonical transcripts')
    create_stacked_bar_chart('./neo_segment/stats.txt', './neo_segment/plot.pdf', 'Overlap of neo-segments from NCLTs with canonical transcripts')
