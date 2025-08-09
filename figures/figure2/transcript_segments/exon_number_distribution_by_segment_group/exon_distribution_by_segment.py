import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
from matplotlib import rcParams
import seaborn as sns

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

# Define bins and labels
bins = [0, 1, 2, 3, 4, 5, 10, 15, 20, 49]
labels = ["1", "2", "3", "4", "5", "6-10", "11-15", "16-20", "21-49"]

# Read the data
df = pd.read_csv('../data/combined_TGs.txt', sep='\t')

# Create `exon_group` using the bins and labels
df['exon_group'] = pd.cut(df['exon_number'], bins=bins, labels=labels, right=True)

# Create pivot table to count elements by supergroup and exon_group
result_df = pd.pivot_table(df, index='exon_group', columns='supergroup', aggfunc='size', fill_value=0)

# Rename columns just before saving
result_df.columns = [
    'canonical' if 'Canonical segment' in col else
    'spliceVariant' if 'Splice-variant segment' in col else
    'geneFusion' if 'Gene-fusion segment' in col else
    'neoSegment' if 'Neo-segment' in col else
    col for col in result_df.columns
]

# Save the result to a TSV file
result_df.to_csv('default_exon_data.tsv', sep='\t')

# Optional: print the result for verification
print(result_df)
