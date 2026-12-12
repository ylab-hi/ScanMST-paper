#!/usr/bin/env python
"""Figure S8e: split reads supporting fusion of each MST partner exon with the MET gene vs
with the neo-segment, per sample (horizontal paired bars; sample / gene / exon columns).

Usage: MET_Neo_barplot.py [MET_Neo_comparison.txt] [MET_Neo_barplot.pdf]
Input columns: sample ("<sample_id> (<GENE> exon<N>)"), MET, Neo. A PNG is written next to the PDF.
"""
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import rcParams
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator
import numpy as np
import pandas as pd

rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": "Arial",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "text.usetex": False,
        "svg.fonttype": "none",
    }
)

args = sys.argv[1:]
SRC = Path(args[0] if len(args) > 0 else "MET_Neo_comparison.txt")
OUT_PDF = Path(args[1] if len(args) > 1 else "MET_Neo_barplot.pdf")

NEO_COLOR = "#6E778F"
MET_COLOR = "#B85C00"
GENE_ORDER = ["MET", "CAPZA2", "ST7", "PTPRZ1"]
GENE_PALETTE = {
    "MET": "#5a9e7c",
    "CAPZA2": "#c0624a",
    "ST7": "#7b68b0",
    "PTPRZ1": "#c49a35",
}

HEADER_COLOR = "#444444"
SEPARATOR_COLOR = "#BBBBBB"
SPINE_LW = 0.5
TICK_LW = 0.5

FS_TICK = 6
FS_LABEL = 7
FS_AXIS = 7
FS_HEADER = 6
FS_TEXT = 6.5
FS_SAMPLE = 6

SAMPLE_RE = re.compile(r"^(?P<sample_id>\S+)\s+\((?P<gene>\w+)\s+exon(?P<exon>\d+)\)$")


def load() -> pd.DataFrame:
    df = pd.read_csv(SRC, sep="\t")
    df = df.dropna(subset=["sample"]).copy()
    df = df[df["sample"].astype(str).str.strip() != ""]
    parsed = df["sample"].str.extract(SAMPLE_RE)
    df["sample_id"] = parsed["sample_id"]
    df["gene"] = parsed["gene"]
    df["exon"] = parsed["exon"].astype(int)
    df["MET"] = df["MET"].astype(int)
    df["Neo"] = df["Neo"].astype(int)
    df["gene"] = pd.Categorical(df["gene"], categories=GENE_ORDER, ordered=True)
    df = df.sort_values(["gene", "exon", "sample_id"]).reset_index(drop=True)
    return df


def strip_axes(ax, n):
    ax.set_xlim(0, 1)
    ax.set_ylim(-0.5, n - 0.5)
    ax.invert_yaxis()
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)


def add_header(ax, text):
    ax.text(
        0.5,
        1.0,
        text,
        ha="center",
        va="bottom",
        transform=ax.transAxes,
        fontsize=FS_HEADER,
        color=HEADER_COLOR,
    )


def main() -> None:
    df = load()
    n = len(df)
    y = np.arange(n)
    bar_h = 0.42

    genes = df["gene"].tolist()
    group_boundaries = [i - 0.5 for i in range(1, n) if genes[i] != genes[i - 1]]

    fig = plt.figure(figsize=(5.0, 2.9))
    gs = GridSpec(
        1,
        4,
        width_ratios=[1.6, 0.55, 0.25, 6.0],
        wspace=0.08,
        figure=fig,
    )
    ax_label = fig.add_subplot(gs[0, 0])
    ax_gene = fig.add_subplot(gs[0, 1])
    ax_exon = fig.add_subplot(gs[0, 2])
    ax_bar = fig.add_subplot(gs[0, 3])

    for i, sid in enumerate(df["sample_id"]):
        ax_label.text(
            1.0,
            i,
            sid,
            ha="right",
            va="center",
            fontsize=FS_SAMPLE,
        )
    strip_axes(ax_label, n)

    for i, g in enumerate(df["gene"]):
        ax_gene.text(
            0.5,
            i,
            str(g),
            ha="center",
            va="center",
            fontsize=FS_TEXT,
            color=GENE_PALETTE[g],
            fontweight="bold",
        )
    strip_axes(ax_gene, n)

    for i, e in enumerate(df["exon"]):
        ax_exon.text(
            0.5,
            i,
            str(e),
            ha="center",
            va="center",
            fontsize=FS_TEXT,
            color="black",
            fontweight="bold",
        )
    strip_axes(ax_exon, n)

    add_header(ax_label, "Sample")
    add_header(ax_gene, "Gene")
    add_header(ax_exon, "Exon")

    header_axes = (ax_label, ax_gene, ax_exon)
    for ax in header_axes:
        for b in group_boundaries:
            ax.axhline(
                b,
                color=SEPARATOR_COLOR,
                linewidth=0.25,
                clip_on=False,
                zorder=0,
            )
        ax.axhline(
            -0.5,
            color=HEADER_COLOR,
            linewidth=0.4,
            clip_on=False,
            zorder=1,
        )

    ax_bar.barh(
        y - bar_h / 2,
        df["Neo"],
        height=bar_h,
        color=NEO_COLOR,
        label="Neo",
        edgecolor="none",
    )
    ax_bar.barh(
        y + bar_h / 2,
        df["MET"],
        height=bar_h,
        color=MET_COLOR,
        label="MET",
        edgecolor="none",
    )

    xmax = max(df["MET"].max(), df["Neo"].max())
    zero_w = xmax * 0.004
    for i, m in enumerate(df["MET"]):
        if m == 0:
            ax_bar.add_patch(
                plt.Rectangle(
                    (0, (i + bar_h / 2) - bar_h / 2),
                    zero_w,
                    bar_h,
                    color=MET_COLOR,
                    lw=0,
                )
            )
    for i, no in enumerate(df["Neo"]):
        if no == 0:
            ax_bar.add_patch(
                plt.Rectangle(
                    (0, (i - bar_h / 2) - bar_h / 2),
                    zero_w,
                    bar_h,
                    color=NEO_COLOR,
                    lw=0,
                )
            )

    ax_bar.set_ylim(-0.5, n - 0.5)
    ax_bar.invert_yaxis()
    ax_bar.set_xlim(0, xmax * 1.04)
    ax_bar.set_yticks([])
    ax_bar.tick_params(axis="y", length=0)
    ax_bar.xaxis.set_major_locator(MultipleLocator(10))
    ax_bar.xaxis.set_minor_locator(MultipleLocator(5))
    ax_bar.tick_params(axis="x", labelsize=FS_TICK, width=TICK_LW, length=2, direction="out")
    ax_bar.tick_params(axis="x", which="minor", width=TICK_LW, length=1, direction="out")
    ax_bar.spines["top"].set_visible(False)
    ax_bar.spines["right"].set_visible(False)
    ax_bar.spines["left"].set_linewidth(SPINE_LW)
    ax_bar.spines["bottom"].set_linewidth(SPINE_LW)
    ax_bar.set_xlabel("The number of split reads supporting fusion with", fontsize=FS_AXIS)

    handles = [
        Line2D([0], [0], marker="s", linestyle="None", markersize=5, color=NEO_COLOR, label="Neo-segment"),
        Line2D([0], [0], marker="s", linestyle="None", markersize=5, color=MET_COLOR, label="MET gene"),
    ]
    ax_bar.legend(
        handles=handles,
        loc="upper right",
        frameon=False,
        fontsize=FS_LABEL,
        handlelength=0.8,
        handletextpad=0.4,
        labelspacing=0.4,
        borderaxespad=0.6,
    )

    pdf = OUT_PDF
    png = OUT_PDF.with_suffix(".png")
    fig.savefig(png, dpi=300, bbox_inches="tight", pad_inches=0.02)
    fig.savefig(pdf, bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)
    print(f"wrote {png.name} and {pdf.name} ({n} samples)")


if __name__ == "__main__":
    main()
