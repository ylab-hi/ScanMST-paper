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


def plot_total_reads_boxplot(data, value_col='number', platform_col='platform', 
                            measurement_type_col='measurement', 
                            platforms=None, figsize=(12, 8), 
                            title='Throughput',
                            ylabel='Total reads number', 
                            save_path=None, show_points=True,
                            log_scale=False, rotation=45):
    """
    Create a boxplot of total reads number for specific platforms.
    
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
    show_points : bool, optional
        Whether to show individual data points.
    log_scale : bool, optional
        Whether to use log scale for y-axis.
    rotation : int, optional
        Rotation angle for x-axis labels.
    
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
    
    # Convert value column to numeric, coercing any non-numeric values to NaN
    filtered_data[value_col] = pd.to_numeric(filtered_data[value_col], errors='coerce')
    
    # Drop any rows with NaN values
    filtered_data = filtered_data.dropna(subset=[value_col])
    
    # Define fixed color palette for platforms
    platform_colors = {
        "ONT-directRNA": "#4477AA",  # Blue
        "ONT-directcDNA": "#66CCEE",  # Light Blue
        "IsoSeq": "#EE6677",  # Red
        "PacBio-IsoSeq": "#EE6677"   # Red (same as IsoSeq)
    }
    
    # Create a list of colors in the order of platforms in the data
    # This ensures the colors match the platforms in the plot
    unique_platforms = filtered_data[platform_col].unique()
    
    # Create figure and axes
    fig, ax = plt.subplots(figsize=figsize)
    
    # Create a custom boxplot instead of using seaborn's boxplot
    # This gives us more control over the colors of each element
    positions = range(len(unique_platforms))
    box_data = []
    
    for platform in unique_platforms:
        platform_data = filtered_data[filtered_data[platform_col] == platform][value_col]
        box_data.append(platform_data)
    
    # Create the boxplot with matplotlib
    bp = ax.boxplot(
        box_data,
        positions=positions,
        patch_artist=True,  # Required for fill color
        widths=0.4,
        showfliers=False if show_points else True,  # Hide outliers if showing individual points
    )
    
    # Customize the boxplot elements
    for i, platform in enumerate(unique_platforms):
        color = platform_colors.get(platform, "#CCCCCC")
        
        # Set the color for this specific platform's box elements
        plt.setp(bp['boxes'][i], color=color, linewidth=2)
        plt.setp([bp['whiskers'][2*i], bp['whiskers'][2*i+1]], color=color, linewidth=2)
        plt.setp([bp['caps'][2*i], bp['caps'][2*i+1]], color=color, linewidth=2)
        plt.setp(bp['medians'][i], color=color, linewidth=2)
        
        # Make the box fill transparent
        bp['boxes'][i].set(facecolor='none')  # Transparent fill
    
    # Add individual data points if requested
    if show_points:
        # Use the same color palette for stripplot
        for i, platform in enumerate(unique_platforms):
            platform_data = filtered_data[filtered_data[platform_col] == platform]
            sns.stripplot(
                x=[i] * len(platform_data),  # Use the position index
                y=value_col,
                data=platform_data,
                color=platform_colors.get(platform, "#CCCCCC"),
                size=8,
                alpha=0.8,
                jitter=True,
                ax=ax
            )
    
    # Set log scale if requested
    if log_scale:
        ax.set_yscale('log')
    
    # Customize the plot
    ax.set_title(title, fontsize=16)
    ax.set_xlabel('Platform', fontsize=16)
    ax.set_ylabel(ylabel, fontsize=14)
    
    # Set the x-tick labels to the platform names
    ax.set_xticks(positions)
    ax.set_xticklabels(unique_platforms, rotation=rotation)
    
    ## Add grid lines
    # ax.grid(axis='y', linestyle='--', alpha=0.7)
    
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


def plot_subtype_bar(data, link_col='Link', subtype_col='subtype', value_col='number', 
                     figsize=(6, 4), title='', 
                     ylabel='Number', save_path=None):
    """
    Create a bar plot of subtypes grouped by Link.
    
    Parameters:
    -----------
    data : pandas.DataFrame
        Data to plot with columns for Link, subtype, and number.
    link_col : str, optional
        Column name for the Link grouping.
    subtype_col : str, optional
        Column name for the subtypes.
    value_col : str, optional
        Column name for the numeric values.
    figsize : tuple, optional
        Figure size as (width, height) in inches.
    title : str, optional
        Title for the plot.
    ylabel : str, optional
        Label for the y-axis.
    save_path : str, optional
        Path to save the figure (will save as PDF if not specified).
    
    Returns:
    --------
    matplotlib.figure.Figure
        The created figure object.
    """
    # Create a color palette for Links
    link_colors = {
        "ICRL": "#e41a1c",
        "ICTL": "#ff7f00",  
        "ITPL": "#4943d8",  
        "ITTL": "#139bd4"   
    }
    
    # Group the data by Link and Subtype
    grouped_data = data.groupby([link_col, subtype_col])[value_col].sum().reset_index()
    
    # Create the figure and axes
    fig, ax = plt.subplots(figsize=figsize)
    
    # Create the grouped bar plot
    links = grouped_data[link_col].unique()
    subtypes = grouped_data[subtype_col].unique()
    
    # Set the width of each bar and the positions
    bar_width = 0.4
    index = np.arange(len(subtypes))
    
    test_list = []
    # Plot bars for each Link
    for i, link in enumerate(links):
        # Filter data for this link
        link_data = grouped_data[grouped_data[link_col] == link]
        
        # Ensure the order of subtypes matches the main index
        link_data = link_data.set_index(subtype_col).reindex(subtypes).reset_index()
        
        # Plot the bars without border
        ax.bar(index + i*bar_width, link_data[value_col], 
               bar_width, 
               label=link, 
               color=link_colors.get(link, '#CCCCCC'),
               edgecolor='none')  # Remove border
        test_list.append(index+i*bar_width)
    print(test_list)
    # Customize the plot
    ax.set_title(title, fontsize=16)
    ax.set_xlabel('Subtype', fontsize=14)
    ax.set_ylabel(ylabel, fontsize=14)
    
    # Set x-ticks in the center of the grouped bars

    ax.set_xticks(index + bar_width * (len(links) / 2 - 0.5)) #Corrected line
    print(index + bar_width * (len(links) / 2 - 0.5))
    ax.set_xticklabels(subtypes, rotation=0)
    
    # Add legend
    ax.legend(title='Link', loc='best')
    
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



def plot_subtype_bar(data, link_col='Link', subtype_col='subtype', value_col='number', 
                     figsize=(6, 4), title='', 
                     ylabel='Number', save_path=None):
    """
    Create a bar plot of subtypes grouped by Link.
    """
    link_colors = {
        "ICRL": "#ab444f",
        "ICTL": "#e3bc99",
        "ITPL": "#5da0c5",
        "ITTL": "#a1ece7"
    }
    grouped_data = data.groupby([link_col, subtype_col])[value_col].sum().reset_index()
    fig, ax = plt.subplots(figsize=figsize)
    links = grouped_data[link_col].unique()
    subtypes = grouped_data[subtype_col].unique()
    bar_width = 0.4
    index = np.arange(len(subtypes))

    for i, link in enumerate(links):
        link_data = grouped_data[grouped_data[link_col] == link]
        link_data = link_data.set_index(subtype_col).reindex(subtypes).reset_index()
        ax.bar(index + i * bar_width, link_data[value_col], bar_width, label=link, color=link_colors.get(link, '#CCCCCC'), edgecolor='none')

    # Corrected x-tick positioning
    ax.set_xticks(index + bar_width * (len(links) / 2 - 0.5))
    ax.set_xticklabels(subtypes, rotation=0)

    ax.set_title(title, fontsize=16)
    ax.set_xlabel('Subtype', fontsize=14)
    ax.set_ylabel(ylabel, fontsize=14)
    ax.legend(title='Link', loc='best')
    plt.tight_layout()

    if save_path:
        if not os.path.splitext(save_path)[1]:
            save_path = f"{save_path}.pdf"
        save_dir = os.path.dirname(save_path)
        if save_dir and not os.path.exists(save_dir):
            os.makedirs(save_dir)
        plt.savefig(save_path, bbox_inches='tight', facecolor="w", edgecolor="w")
        print(f"Figure saved to {save_path}")

    return fig
if __name__ == "__main__":
    # Example usage
    print("Loading data...")
    data = load_data("../data/segment_link.data.txt")
    
    # Create and save the bar plot
    plot_subtype_bar(data, save_path="link_barplot.pdf")
    
