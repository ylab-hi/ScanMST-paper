#!/usr/bin/env python
"""Gene MST count vs number of TSGs: ranked dotplot."""
import argparse
import sys

import matplotlib

matplotlib.use("Agg")
from matplotlib import rcParams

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
import matplotlib.pyplot as plt
import pandas as pd

COLOR = "steelblue"


def tsg_label(n):
    return f"{n} TSG" if n == 1 else f"{n} TSGs"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("-i", "--input", required=True, help="<sample>_gene_mst_tsg_counts.csv")
    ap.add_argument("-s", "--sample", required=True, help="sample label for titles")
    ap.add_argument("--dotplot", required=True)
    ap.add_argument("--dotplot-ymax", type=float, default=None,
                    help="fixed y-axis maximum for the ranked dotplot (default: auto)")
    a = ap.parse_args()

    df = pd.read_csv(a.input)
    if df.empty:
        raise SystemExit(f"{a.input}: no genes to plot")
    cats = sorted(df["tsg_count"].unique())
    # ranked dotplot, one panel per TSG category, shared y
    fig, axes = plt.subplots(1, len(cats), figsize=(max(4, 2 * len(cats)), 6), sharey=True, squeeze=False)
    for i, c in enumerate(cats):
        ax = axes[0][i]
        sub = df[df["tsg_count"] == c].sort_values("mst_count").copy()
        sub["rank"] = range(1, len(sub) + 1)
        ax.scatter(sub["rank"], sub["mst_count"], color=COLOR, s=40, alpha=0.6, edgecolors="none", zorder=2)
        top = sub.iloc[-1]
        ax.annotate(top["gene"], xy=(top["rank"], top["mst_count"]), xytext=(0, 22),
                    textcoords="offset points", fontsize=13, ha="center", va="bottom",
                    arrowprops=dict(arrowstyle="-", color="black", lw=0.8))
        n = len(sub)
        ax.set_xlabel(f"{tsg_label(c)}\n({n} gene{'' if n == 1 else 's'})", fontsize=16)
        ax.set_xticks([])
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["bottom"].set_linewidth(1.5)
        if i == 0:
            ax.set_ylabel("Number of MSTs", fontsize=18)
            ax.tick_params(axis="y", labelsize=16)
        else:
            ax.spines["left"].set_visible(False)
            ax.tick_params(axis="y", which="both", left=False, labelleft=False)
    if a.dotplot_ymax is not None:
        if a.dotplot_ymax < df["mst_count"].max():
            print(f"warning: --dotplot-ymax {a.dotplot_ymax} < max mst_count {df['mst_count'].max()}",
                  file=sys.stderr)
        axes[0][0].set_ylim(0, a.dotplot_ymax)
    else:
        axes[0][0].set_ylim(0, df["mst_count"].max() * 1.25 + 1)
    fig.supxlabel("Gene rank (by MST count)", fontsize=18)
    fig.suptitle(f"{a.sample}: Genes Ranked by MST Count", fontsize=20)
    plt.tight_layout()
    plt.savefig(a.dotplot, bbox_inches="tight")
    plt.close()


if __name__ == "__main__":
    main()
