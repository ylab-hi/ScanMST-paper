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

import scipy.stats as stats

def perform_ttest_with_gene_fusion(data, value_col='segment_length', platform_col='supergroup'):
    """
    Perform independent t-tests comparing gene-fusion segment with other groups.
    
    Parameters:
    -----------
    data : pandas.DataFrame
        Input dataframe containing segment length data
    value_col : str, optional
        Column name for segment length values
    platform_col : str, optional
        Column name for segment groups
    
    Returns:
    --------
    dict
        Dictionary of t-test results for each group compared to gene-fusion segment
    """
    # Get gene-fusion segment data
    gene_fusion_data = data[data[platform_col] == 'Gene-fusion segment'][value_col]
    
    # Groups to compare against gene-fusion segment
    groups_to_compare = [
        'Canonical segment', 
        'Splice-variant segment', 
        'Neo-segment'
    ]
    
    # Store t-test results
    ttest_results = {}
    
    for group in groups_to_compare:
        # Get data for the current group
        group_data = data[data[platform_col] == group][value_col]
        
        # Perform independent t-test
        t_statistic, p_value = stats.ttest_ind(gene_fusion_data, group_data, alternative="greater")
        
        ttest_results[group] = {
            't_statistic': t_statistic,
            'p_value': p_value
        }
    
    return ttest_results


def load_data(file_path="data.txt"):
    """
    Load data from a tab-separated text file.
    
    Parameters:
    -----------
    file_path : str or Path
        Path to the tab-separated text file to load.
        
    Returns:
    --------
    pandas.DataFrame
        Loaded data from the tab-separated file.
    """
    return pd.read_csv(file_path, sep='\t')




def plot_distribution_plot(data, value_col='number', platform_col='platform', 
                            measurement_type_col='measurement', 
                            platforms=None, figsize=(12, 8), 
                            title='Read base quality',
                            ylabel='Q-score', 
                            save_path=None,
                            log_scale=False, rotation=0,
                            show_points=True):
    """
    Create a violin plot of distribution for specific platforms.
    
    Parameters:
    -----------
    data : pandas.DataFrame
        Data to plot with columns for sample number, platform, measurement type, and value.
        The data should already be filtered for the desired measurement type.
    value_col : str, optional
        Column name for the numeric values.
    platform_col : str, optional
        Column name for the platform information.
    measurement_type_col : str, optional
        Column name that contains the measurement type.
    platforms : list, optional
        List of platforms to include (default: ["IsoSeq", "ONT-directRNA", "ONT-directcDNA"]).
    figsize : tuple, optional
        Figure size as (width, height) in inches.
    title : str, optional
        Title for the plot.
    ylabel : str, optional
        Label for the y-axis.
    save_path : str, optional
        Path to save the figure (will save as PDF if not specified).
    log_scale : bool, optional
        Whether to use log scale for y-axis.
    rotation : int, optional
        Rotation angle for x-axis labels.
    show_points : bool, optional
        Whether to show individual data points.
    
    Returns:
    --------
    matplotlib.figure.Figure
        The created figure object.
    """
    # Set default platforms if not provided
    if platforms is None:
        platforms = ["PacBio-IsoSeq", "ONT-directRNA", "ONT-directcDNA"]
    
    # Filter data for specified platforms if needed
    if platforms:
        filtered_data = data[data[platform_col].isin(platforms)].copy()
    else:
        filtered_data = data.copy()
    
    if filtered_data.empty:
        raise ValueError(f"No data found for the specified platforms: {platforms}")
    
    # Define fixed color palette for platforms
    platform_colors = {
        "ONT-directRNA": "#4477AA",  # Blue
        "ONT-directcDNA": "#66CCEE",  # Light Blue
        "IsoSeq": "#EE6677",  # Red
        "PacBio-IsoSeq": "#EE6677"   # Red (same as IsoSeq)
    }
    
    # Calculate the averaged mean read length for each platform to determine order
    platform_means = filtered_data.groupby(platform_col)[value_col].mean().sort_values()
    
    # Reorder platforms based on median mean read length
    unique_platforms = platform_means.index.tolist()
    
    # Create figure and axes
    fig, ax = plt.subplots(figsize=figsize)
    
    # Create violin plot using seaborn
    sns.violinplot(
        x=platform_col, 
        y=value_col, 
        data=filtered_data[filtered_data[platform_col].isin(unique_platforms)],
        order=unique_platforms,
        palette=dict(zip(unique_platforms, [platform_colors.get(p, "#CCCCCC") for p in unique_platforms])),
        cut=0,  # Limit the violin plot to the range of observed data
        inner="box",  # Show inner boxplot
        ax=ax,
        fill=False,
    )
    
    
    # Set log scale if requested
    if log_scale:
        ax.set_yscale('log')
    
    # Customize the plot
    ax.set_title(title, fontsize=16)
    ax.set_xlabel('Platform', fontsize=16)
    ax.set_ylabel(ylabel, fontsize=14)
    
    # Rotate x-axis labels if needed
    plt.xticks(rotation=rotation)
    
    # Adjust layout
    plt.tight_layout()
    
    # Save the figure if a path is provided
    if save_path:
        # If no extension is provided, save as PDF
        if not os.path.splitext(save_path)[1]:
            save_path = f"{save_path}.pdf"
        
        # Create directory if it doesn't exist
        save_dir = os.path.dirname(save_path)
        if save_dir and not os.path.exists(save_dir):
            os.makedirs(save_dir)
            
        plt.savefig(save_path, bbox_inches='tight', facecolor="w", edgecolor="w")
        print(f"Figure saved to {save_path}")
    
    return fig


def plot_distribution_boxenplot(data, value_col='segment_length', platform_col='supergroup',
                            figsize=(12, 8),
                            title='Transcript segment length distribution',
                            ylabel='Transcript segment length', 
                            save_path=None,
                            log_scale=False, rotation=0,
                            box_width=0.4):
    """
    Create an enhanced boxplot of distribution for specific platforms.
    
    Parameters:
    -----------
    data : pandas.DataFrame
        Data to plot with columns for sample number, platform, measurement type, and value.
        The data should already be filtered for the desired measurement type.
    value_col : str, optional
        Column name for the numeric values.
    platform_col : str, optional
        Column name for the platform information.
    measurement_type_col : str, optional
        Column name that contains the measurement type.
    platforms : list, optional
        List of platforms to include (default: ["IsoSeq", "ONT-directRNA", "ONT-directcDNA"]).
    figsize : tuple, optional
        Figure size as (width, height) in inches.
    title : str, optional
        Title for the plot.
    ylabel : str, optional
        Label for the y-axis.
    save_path : str, optional
        Path to save the figure (will save as PDF if not specified).
    log_scale : bool, optional
        Whether to use log scale for y-axis.
    rotation : int, optional
        Rotation angle for x-axis labels.
    box_width : float, optional
        Width of the boxes in the plot (default: 0.5).
    
    Returns:
    --------
    matplotlib.figure.Figure
        The created figure object.
    """

    
    # Define fixed color palette for platforms
    platform_colors = {
        "Canonical segment": "#4292c6",
        "Splice-variant segment": "#41ab5d",
        "Gene-fusion segment": "#fd8d3c",
        "Neo-segment": "#6e778f"
    }
    
    
    # Reorder platforms based on median mean read length
    unique_platforms = ["Canonical segment", "Splice-variant segment", "Gene-fusion segment", "Neo-segment"]
    
    # Create figure and axes
    fig, ax = plt.subplots(figsize=figsize)
    
    # Create boxenplot using seaborn
    sns.boxenplot(
        x=platform_col,
        y=value_col,
        data=data,
        order=unique_platforms,
        palette=dict(zip(unique_platforms, [platform_colors.get(p, "#CCCCCC") for p in unique_platforms])),
        ax=ax,
        width=box_width,
    )
    
    # Set log scale if requested
    if log_scale:
        ax.set_yscale('log')
    
    # Customize the plot
    ax.set_title(title, fontsize=16)
    ax.set_xlabel('Transcript segment groups', fontsize=16)
    ax.set_ylabel(ylabel, fontsize=14)
    
    # Rotate x-axis labels if needed
    plt.xticks(rotation=rotation)
    
    # Adjust layout
    plt.tight_layout()
    
    # Save the figure if a path is provided
    if save_path:
        # If no extension is provided, save as PDF
        if not os.path.splitext(save_path)[1]:
            save_path = f"{save_path}.pdf"
        
        # Create directory if it doesn't exist
        save_dir = os.path.dirname(save_path)
        if save_dir and not os.path.exists(save_dir):
            os.makedirs(save_dir)
            
        plt.savefig(save_path, bbox_inches='tight', facecolor="w", edgecolor="w")
        print(f"Figure saved to {save_path}")
    
    return fig


if __name__ == "__main__":
    # Example usage
    print("Loading data...")
    data = load_data("./data/combined_TGs.txt")

    # Create plot
    plot_distribution_boxenplot(data, value_col='segment_length', platform_col='supergroup', 
                            figsize=(6, 4), 
                            title='Transcript segment length distribution',
                            ylabel='Transcript segment length', 
                            save_path="segment_length.pdf",
                            log_scale=False, rotation=0, box_width=0.4)

    # Perform t-tests
    print("\nT-test results comparing Gene-fusion segment with other groups:")
    ttest_results = perform_ttest_with_gene_fusion(data)
    
    for group, results in ttest_results.items():
        print(f"\nComparing Gene-fusion segment with {group}:")
        print(f"t-statistic: {results['t_statistic']:.4f}")
        print(f"p-value: {results['p_value']:.3e}")
        print("Significance: " + ("Statistically significant (p < 0.05)" if results['p_value'] < 0.05 else "Not statistically significant (p >= 0.05)"))

