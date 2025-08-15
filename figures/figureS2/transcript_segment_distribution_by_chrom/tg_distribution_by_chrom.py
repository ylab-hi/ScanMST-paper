#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Plotting utilities using pandas, seaborn, and matplotlib.
This script provides functions for creating common data visualizations.
"""

import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path
import os
import re
from collections import Counter
import csv
from collections import defaultdict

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

def extract_chromosome(unique_id):
    # Extract chromosome from the unique_id using regex
    match = re.search(r'chrom:(chr\w+)', unique_id)
    return match.group(1) if match else 'Unknown'

def count_unique_ids_by_chromosome_and_supergroup(filename):
    # Dictionary to store unique IDs for each chromosome and supergroup
    chrom_supergroup_unique_ids = defaultdict(lambda: defaultdict(set))
    
    # Read the file using csv
    with open(filename, 'r') as f:
        # Use csv reader with tab delimiter
        csv_reader = csv.DictReader(f, delimiter='\t')
        
        for row in csv_reader:
            # Extract chromosome from unique_id
            unique_id = row['unique_id']
            chrom = extract_chromosome(unique_id)
            supergroup = row['supergroup']
            
            # Add to set of unique IDs for this chromosome and supergroup
            chrom_supergroup_unique_ids[chrom][supergroup].add(unique_id)
    
    # Count unique IDs for each chromosome and supergroup
    chrom_supergroup_counts = {}
    for chrom, supergroups in chrom_supergroup_unique_ids.items():
        chrom_supergroup_counts[chrom] = {
            supergroup: len(unique_ids) 
            for supergroup, unique_ids in supergroups.items()
        }
    
    return chrom_supergroup_counts

# Process the file
filename = './data/combined_TGs.txt'
unique_id_counts = count_unique_ids_by_chromosome_and_supergroup(filename)

# Define the desired chromosome order
chrom_order = [f'chr{i}' for i in range(1, 23)] + ['chrX', 'chrY']

# Define the specific supergroups we want to track
target_supergroups = [
    'Canonical segment', 
    'Gene-fusion segment', 
    'Neo-segment', 
    'Splice-variant segment'
]

# Prepare output for writing to file
output_rows = []
output_rows.append(['Chrom'] + target_supergroups)

# Collect data for each chromosome
for chrom in chrom_order:
    if chrom in unique_id_counts:
        # Create a row with counts for each target supergroup
        row = [chrom]
        for supergroup in target_supergroups:
            # Get count, default to 0 if not present
            count = unique_id_counts[chrom].get(supergroup, 0)
            row.append(count)
        output_rows.append(row)

# Write to output file
output_filename = 'chrom_distribution.txt'
with open(output_filename, 'w', newline='') as f:
    # Use csv writer to handle potential special characters
    writer = csv.writer(f, delimiter='\t')
    writer.writerows(output_rows)

# Also print to console for immediate visibility
print(f"Results written to {output_filename}")
print("\nResults:")
for row in output_rows:
    print('\t'.join(map(str, row)))

