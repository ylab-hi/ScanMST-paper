#!/usr/bin/env python
#-*- coding: utf-8 -*-
import pandas as pd
import numpy as np
import argparse
import matplotlib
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

plt.rcParams['font.size'] = 12
import seaborn as sns

sns.set_theme(font_scale=1.2, style="ticks", palette="muted", color_codes=True)



def prepare_data(bins, labels, input_file, column):
    # Define bins and labels
    #bins = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 30, 50, 100, 200, 800]
    #labels = ["1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "11-30", "31-50", "51-100", "101-200", "201-800"]

    # Create `path_group` using the bins and labels
    df = pd.read_csv(input_file, sep='\t')
    df['path_group'] = pd.cut(df['path_number'], bins=bins, labels=labels, right=True)

    # Calculate the count for each group
    df_aggregated = df.groupby('path_group').size().reset_index(name='count')

    # Display the first 5 rows
    print(df_aggregated.head(10).to_markdown(index=False, numalign="left", stralign="left"))

    # Print the column names and their data types
    print(df_aggregated.info())
    return df_aggregated


def moving_average(data, window_size):
    """
    Calculate moving average for smoothing.

    Args:
        data (array-like): Input data array
        window_size (int): Size of the moving window
    Returns:
        numpy.ndarray: Smoothed data array
    """
    weights = np.ones(window_size) / window_size
    return np.convolve(data, weights, mode='valid')


def hist_plot(df, category_order, xlabel, title, output_fig, window_size, bar_col="#9D9BDD", line_col="#E2721B"):

    # Define the explicit order for the categories
    #category_order = ["1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "11-30", "31-50", "51-100", "101-200", "201-800"]

    # Convert 'path_group' to a categorical type with the defined order
    df['path_group'] = pd.Categorical(df['path_group'], categories=category_order, ordered=True)

    # Create the figure and the axes
    fig, ax1 = plt.subplots(figsize=(8, 5))

    # Create the bar chart
    sns.barplot(x='path_group', y='count', data=df, ax=ax1, color=bar_col)

    # Apply moving average to the 'count' column
    df['smoothed_count'] = moving_average(df['count'], window_size)

    # Create the line plot
    sns.lineplot(x='path_group', y='smoothed_count', data=df, ax=ax1, marker='o', color=line_col, linewidth=3,
                markersize=9,  # Increased marker size
                markerfacecolor=line_col,  # Ensure marker color is orange
                markeredgecolor='none')

    # Set the labels
    ax1.set_xlabel(xlabel)
    ax1.set_ylabel('The Number of transcript segment graph')

    # Set the title
    ax1.set_title(title)

    sns.despine(top=True, right=True, left=False, bottom=False)

    # Rotate x-axis labels by 45 degrees
    ax1.tick_params(axis='x', rotation=45, labelbottom=True)
    plt.tight_layout() # Adjust layout to prevent labels from overlapping

    # Save the figure as a PDF file
    #fig.savefig('path_number_distribution.pdf', bbox_inches='tight', facecolor="w", edgecolor="w")
    fig.savefig(output_fig, bbox_inches='tight', facecolor="w", edgecolor="w")

if __name__ == "__main__":
    bins = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 30, 50, 100, 200, 800]
    labels = ["1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "11-30", "31-50", "51-100", "101-200", "201-800"]
    input_file = "./data/combined_TSG_stats.txt"
    df = prepare_data(bins, labels, input_file, "path_number")
    category_order = labels
    hist_plot(df, category_order, xlabel="Path number", title="The number of paths in transcript segment graphs", output_fig="path_number_distribution.pdf", window_size=1, bar_col="#c7e9c0", line_col="#fd8d3c")
    ####################################################################

    bins = [0, 2, 3, 4, 5, 6, 7, 8, 9, 10, 20, 30, 50, 100, 200, 600]
    labels = ["2", "3", "4", "5", "6", "7", "8", "9", "10", "11-20", "21-30", "31-50", "51-100", "101-200", "201-600"]
    input_file = "./data/combined_TSG_stats.txt"
    df = prepare_data(bins, labels, input_file, "node_num")
    category_order = labels
    hist_plot(df, category_order, xlabel="Segment number", title="The number of segments in transcript segment graphs", output_fig="node_number_distribution.pdf", window_size=1, bar_col="#c6dbef", line_col="#fd8d3c")
    #############################################################################
    bins = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 30, 50, 100, 200, 800]
    labels = ["1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "11-30", "31-50", "51-100", "101-200", "201-800"]
    input_file = "./data/combined_TSG_stats.txt"
    df = prepare_data(bins, labels, input_file, "graph_size")
    category_order = labels
    hist_plot(df, category_order, xlabel="Graph size", title="The number of edges in transcript segment graphs", output_fig="graph_size_distribution.pdf", window_size=1, bar_col="#6baed6", line_col="#fd8d3c")
