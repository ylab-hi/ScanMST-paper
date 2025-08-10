#!/usr/bin/env python
# -*- coding: utf-8 -*-
import pandas as pd
import numpy as np
import glob
import matplotlib

matplotlib.use("Agg")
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

plt.rcParams["font.size"] = 12
import seaborn as sns

sns.set_theme(font_scale=1.2, style="ticks", palette="muted", color_codes=True)


def group_hom_length(length):
    """
    Group homology lengths into specified ranges
    - Negative lengths from -10 to 0
    - Positive lengths from 1 to 5
    - 6 to 10 as one group
    - 11 to 30 as another group
    """
    if length < 0 and length >= -10:
        return str(length)
    elif 0 <= length <= 5:
        return str(length)
    elif 6 <= length <= 10:
        return "6-10"
    elif 11 <= length <= 30:
        return "11-30"
    else:
        return "Other"


def histplot(data, output_file):
    # Group the homology lengths
    data["hom_length_group"] = data["hom_length"].apply(group_hom_length)

    # Define explicit x-axis order
    x_order = (
        [str(x) for x in range(-10, 0)]
        + [str(x) for x in range(0, 6)]
        + ["6-10", "11-30"]
    )

    # Create a summary dataframe for plotting
    plot_data = (
        data.groupby(["link_seq_category", "hom_length_group"])
        .size()
        .reset_index(name="count")
    )

    # Ensure all x_order categories are present
    for cat in x_order:
        for link_cat in ["microhomology", "blunt_end", "microinsertion"]:
            if not (
                (plot_data["hom_length_group"] == cat)
                & (plot_data["link_seq_category"] == link_cat)
            ).any():
                plot_data = pd.concat(
                    [
                        plot_data,
                        pd.DataFrame(
                            {
                                "link_seq_category": [link_cat],
                                "hom_length_group": [cat],
                                "count": [0],
                            }
                        ),
                    ]
                )

    # Sort the plot data according to x_order
    plot_data["hom_length_group"] = pd.Categorical(
        plot_data["hom_length_group"], categories=x_order, ordered=True
    )
    plot_data = plot_data.sort_values("hom_length_group")

    fig, ax = plt.subplots(nrows=1, ncols=1, figsize=(10, 6))

    my_pal = ["#fc8d62", "#8da0cb", "#a6d854"]
    hue_order = ["microhomology", "blunt_end", "microinsertion"]

    # Plot using barplot with reduced width and space
    sns.barplot(
        data=plot_data,
        x="hom_length_group",
        y="count",
        hue="link_seq_category",
        palette=my_pal,
        ax=ax,
        hue_order=hue_order,
        width=0.9,  # Increase bar width
        dodge=0.5,
    )  # Reduce space between grouped bars

    ax.set(title="", ylabel="Number of links", xlabel="Number of bases in feature")
    ax.set_xticklabels(ax.get_xticklabels(), rotation=0, ha="right")
    ax.set_yscale("symlog")
    sns.despine(trim=True, left=False, ax=ax)

    fig.savefig(
        f"{output_file}", dpi=300, facecolor="w", edgecolor="w", bbox_inches="tight"
    )
    plt.close()


def data_preparation(src_data="../data/combined_adjacent_sv.txt"):
    data = pd.read_csv(src_data, sep="\t")

    # Create the hom_length column based on the conditions
    def calc_hom_length(row):
        if row["link_seq_category"] == "microhomology":
            return -len(str(row["hom_seq"]))
        elif row["link_seq_category"] == "microinsertion":
            return len(str(row["ins_seq"]))
        elif row["link_seq_category"] == "blunt_end":
            return 0
        else:
            return None

    data["hom_length"] = data.apply(calc_hom_length, axis=1)

    # Create a category column for coloring
    def calc_color_category(x):
        if x < 0:
            return "negative"
        elif x > 0:
            return "positive"
        else:
            return "zero"

    data["color_category"] = data["hom_length"].apply(calc_color_category)

    # Output the data to a file named "signature_length.txt"
    data.to_csv("signature_length.txt", sep="\t", index=False)


if __name__ == "__main__":
    data_preparation(src_data="combined_adjacent_sv.txt")
    data = pd.read_csv("signature_length.txt", sep="\t")

    histplot(data, "junction_signature_length_distribution.pdf")
