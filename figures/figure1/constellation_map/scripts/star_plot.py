#!/usr/bin/env python
# -*- coding: utf-8 -*-
import sys
import re
import os
import argparse
import pandas as pd
import numpy as np
import glob
import matplotlib

matplotlib.use("Agg")
from matplotlib import rcParams
import seaborn as sns
import matplotlib.pyplot as plt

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


def prepare_data(in_file, transcript_to_draw):
    data = pd.read_csv(in_file, sep="\t")
    return data[data["transcript"] == transcript_to_draw]


def star_plot_diff_loci(
    data, node_size=50, node_color="blue", line_width=1, out_figure_name="output.pdf"
):

    # Create figure and axis objects
    fig, ax = plt.subplots(figsize=(8, 6))

    # Create scatter plot using Seaborn
    sns.scatterplot(
        data=data, x="x", y="y", s=node_size, color=node_color, ax=ax, zorder=2
    )

    x = list(data["x"])
    y = list(data["y"])

    # Connect points with alternating solid and dashed lines
    for i in range(len(x) - 1):
        # Choose line style based on position (even/odd)
        linestyle = "-" if i % 2 == 0 else "--"
        # Draw line between consecutive points
        ax.plot(
            [x[i], x[i + 1]],
            [y[i], y[i + 1]],
            linestyle=linestyle,
            color=node_color,
            alpha=0.7,
            zorder=1,
            linewidth=line_width,
        )

    # Customize the plot
    ax.set_title("")
    ax.set_xlabel("Reference")
    ax.set_ylabel("Long Read")

    # Adjust layout
    plt.tight_layout()

    # Save the figure
    fig.savefig(f"{out_figure_name}", dpi=300, bbox_inches="tight")

    # Show the plot
    # plt.show()


def star_plot_same_loci(
    raw_data, node_size=50, node_color="blue", line_width=1, out_figure_name="output.pdf"
):
    """
    Creates a scatterplot with lines connecting points based on the given data.

    Args:
        data: A list of tuples, where each tuple represents a data point:
            (x, y, segment_id)

    Returns:
        None
    """
    data = [tuple(row[1:]) for row in raw_data.to_numpy()]

    fig, ax = plt.subplots(figsize=(8, 6))

    # Create a dictionary to store points for each segment_id
    segment_points = {}

    for x, y, segment_id in data:
        if segment_id not in segment_points:
            segment_points[segment_id] = []
        segment_points[segment_id].append((x, y))

    # Plot points and lines
    previous_segment_id = None
    for segment_id, points in segment_points.items():
        x_values = [p[0] for p in points]
        y_values = [p[1] for p in points]

        # Plot only the first and last points as dots
        ax.scatter(x_values[0], y_values[0], color=node_color, s=node_size, marker="o")
        ax.scatter(
            x_values[-1], y_values[-1], color=node_color, s=node_size, marker="o"
        )

        # Plot lines within the same segment_id with solid line
        ax.plot(x_values, y_values, color=node_color, linestyle="solid", alpha=0.7, linewidth=line_width)

        # Plot line between different segment_ids with dashed line
        if previous_segment_id is not None:
            prev_x_values = [p[0] for p in segment_points[previous_segment_id]]
            prev_y_values = [p[1] for p in segment_points[previous_segment_id]]
            ax.plot(
                [prev_x_values[-1], x_values[0]],
                [prev_y_values[-1], y_values[0]],
                color=node_color,
                alpha=0.7,
                linestyle="dashed",
                linewidth=line_width,
            )

        previous_segment_id = segment_id

    # Set plot labels and title
    ax.set_xlabel("Reference")
    ax.set_ylabel("Long Read")
    ax.set_title("")

    # Adjust layout
    plt.tight_layout()

    # Save the figure
    fig.savefig(f"{out_figure_name}", dpi=300, bbox_inches="tight")

    # plt.show()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="")
    parser.add_argument(
        "-i", "--input", action="store", dest="input", help="input file", required=True
    )
    parser.add_argument(
        "-t",
        "--transcript",
        action="store",
        dest="transcript",
        help="transcript name",
    )
    parser.add_argument(
        "-c",
        "--choice",
        action="store",
        dest="locus_choice",
        help="locus type (default: %(default)s)",
        choices=["diff", "same"],
        default="diff",
    )
    parser.add_argument(
        "-s",
        "--node_size",
        action="store",
        dest="node_size",
        help="node size (default: %(default)s)",
        type=int,
        default=50,
    )
    parser.add_argument(
        "-n",
        "--node_color",
        action="store",
        dest="node_color",
        help="node color (default: %(default)s)",
        default="black",
    )
    parser.add_argument(
        "-l",
        "--line_width",
        action="store",
        dest="line_width",
        type=int,
        help="line width (default: %(default)s)",
        default=1,
    )
    parser.add_argument(
        "-o",
        "--output",
        action="store",
        dest="output",
        help="output figure name (default: %(default)s)",
        default="output.pdf",
    )
    parser.add_argument("-v", "--version", action="version", version="%(prog)s 1.0")
    args = parser.parse_args()

    in_file = args.input
    transcript_to_draw = args.transcript
    output_name = args.output
    locus_choice = args.locus_choice
    node_size = args.node_size
    node_color = args.node_color
    line_width = args.line_width

    data = prepare_data(in_file, transcript_to_draw)
    if locus_choice == "diff":
        star_plot_diff_loci(data, node_size, node_color, line_width, output_name)
    elif locus_choice == "same":
        star_plot_same_loci(data, node_size, node_color, line_width, output_name)
