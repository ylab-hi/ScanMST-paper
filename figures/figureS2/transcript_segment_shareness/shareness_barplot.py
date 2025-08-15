import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
import seaborn as sns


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

# Set the style for seaborn
#sns.set_theme(style="whitegrid")
#plt. rcParams['figure.figsize'] = (10, 6)
plt.rcParams['font.size'] = 12

sns.set_theme(font_scale=1.2, style="ticks", palette="muted", color_codes=True)

# Function to read the file and create the plot
def create_barplot_from_file(file_path):
    # Read the tab-separated file
    df = pd.read_csv(file_path, sep='\t')

    df['shareness'] = (df['number_of_cells'] / 6).round(4)
    
    # Create the figure and axis
    fig, ax = plt.subplots(figsize=(7, 6))
    
    # Create the bar plot
    bars = ax.bar(df['shareness'] * 100, df['tg_number'], width=6, color='steelblue', alpha=0.8)
    
    # Set y-axis to log scale
    ax.set_yscale('log')
    
    # Add labels and title
    ax.set_xlabel('Shareness (%)', fontsize=13)
    ax.set_ylabel('The number of transcript segments', fontsize=13)
    ax.set_title('', fontsize=14)
    
    # Set x-ticks to percentage values
    ax.set_xticks(df['shareness'] * 100)
    ax.set_xticklabels([f'{x * 100:.1f}%' for x in df['shareness']])
    
    # Add grid lines for the y-axis
    ax.yaxis.grid(True, linestyle='--', alpha=0.7)
    
    # Add value labels on top of each bar
    for bar in bars:
        height = bar.get_height()
        ax.text(bar.get_x() + bar.get_width()/2., height,
                f'{int(height)}',
                ha='center', va='bottom', fontsize=13)
    
    # Improve layout
    plt.tight_layout(pad=1.0)
    
    # Adjust x-axis to reduce extra space
    plt.margins(x=0.1)
    
    return fig

# Usage example
fig = create_barplot_from_file('shareness_count.txt')
plt.show()
# Save the figure to PDF
fig.savefig('tg_shareness_barplot.pdf', format='pdf', dpi=300, bbox_inches='tight')

# To use this code:
# 1. Save the file as shareness_count.txt in your working directory
# 2. Run this script to generate, display, and save the bar plot as PDF

"""
The plot shows the relationship between shareness and tg_number.
Key observations:
1. As the shareness increases, the tg_number decreases drastically
2. The y-axis uses a logarithmic scale due to the wide range of values
3. The highest tg_number (3994) corresponds to the lowest shareness
4. The lowest tg_number (1) corresponds to the highest shareness
"""
