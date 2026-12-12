#!/usr/bin/env python3
"""Figure S8a: per-peak ATAC-seq vs MET RNA-seq correlation across TCGA cohorts.
Multi-panel scatter plot, one panel per ATAC-seq peak near MET exons:
- x = ATAC peak intensity, y = MET RNA-seq normalized expression
- teal semi-transparent points, dark teal regression line, soft teal 95% CI band
- PCC + p-value annotation per panel

Usage: ATAC-seq_expression_correlation_plot.py [tcga_atac_rna_met_data.tsv] [ATAC-seq_correlations.pdf]
Input columns used: peak, cohort, atac, exp. A PNG is written next to the PDF.
"""
from __future__ import annotations
import sys
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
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
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import stats
from matplotlib.collections import PolyCollection

args = sys.argv[1:]
DATA = Path(args[0] if len(args) > 0 else "tcga_atac_rna_met_data.tsv")
OUT_PDF = Path(args[1] if len(args) > 1 else "ATAC-seq_correlations.pdf")
OUT_PNG = OUT_PDF.with_suffix(".png")

PEAK_ORDER = {
    "KIRP_60505":"chr7:116628870-116629371 (E1)",
    "KIRP_60508":"chr7:116630774-116631275 (E1)",
    "KIRP_60515":"chr7:116653144-116653645 (E2)",
    "KIRP_60547":"chr7:116687848-116688349 (E3)",
    "MESO_33446":"chr7:116691636-116692137 (E3)",
    "KIRP_60563":"chr7:116706524-116707025 (E4)",
    "KIRP_60573":"chr7:116716567-116717068 (E5)",
}

LINE_COLOR  = "#4A4A4A"   # gray-700 — neutral regression line
CI_COLOR    = "#9E9E9E"   # gray-500 — ribbon tinted to match line
CI_ALPHA    = 0.18        # very soft ribbon
POINT_ALPHA = 0.75
POINT_SIZE  = 14


def build_cohort_palette(cohorts: list[str]) -> dict[str, tuple]:
    """Stable cohort → RGBA mapping using tab20 + tab20b for >20 categories."""
    from matplotlib import colormaps
    colors = list(colormaps["tab20"].colors) + list(colormaps["tab20b"].colors)
    return {c: colors[i % len(colors)] for i, c in enumerate(cohorts)}


def annotate_corr(ax: plt.Axes, x: np.ndarray, y: np.ndarray) -> None:
    r, p = stats.pearsonr(x, y)
    if p < 1e-300:
        p_txt = "p<1e-300"
    elif p < 1e-4:
        p_txt = f"p={p:.2e}"
    else:
        p_txt = f"p={p:.3g}"
    ax.text(
        0.97,
        0.05,
        f"PCC={r:.2f}\n{p_txt}",
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=12,
        color="#2C2C2A",  # gray-900 — softer than pure black
    )


def plot_panel(
    ax: plt.Axes,
    df: pd.DataFrame,
    peak: str,
    title: str,
    cohort_palette: dict[str, tuple],
) -> None:
    sub = df[df["peak"] == peak].dropna(subset=["atac", "exp"])
    x = sub["atac"].to_numpy()
    y = sub["exp"].to_numpy()
    colors = [cohort_palette[c] for c in sub["cohort"]]

    sns.regplot(
        x=x,
        y=y,
        ax=ax,
        ci=95,
        scatter=False,
        line_kws={
            "color": LINE_COLOR,
            "linewidth": 1.8,
        },
    )

    # Recolor the CI ribbon (PolyCollection) before adding the scatter.
    for coll in ax.collections:
        if isinstance(coll, PolyCollection):
            coll.set_facecolor(CI_COLOR)
            coll.set_alpha(CI_ALPHA)
            coll.set_edgecolor("none")

    ax.scatter(
        x, y,
        s=POINT_SIZE,
        c=colors,
        alpha=POINT_ALPHA,
        edgecolor="none",
        rasterized=False,
        zorder=3,
    )

    annotate_corr(ax, x, y)
    ax.set_title(title, fontstyle="italic", fontweight="bold", fontsize=11)
    ax.set_xlabel("ATAC-seq peak intensity", labelpad=4, fontsize=13)
    ax.set_ylabel("MET normalized expression", labelpad=4, fontsize=13)
    ax.tick_params(
        axis="both", which="major",
        direction="out", length=3, width=0.8, labelsize=12,
    )


def main() -> None:
    sns.set_theme(style="ticks", context="paper")

    df = pd.read_csv(DATA, sep="\t")

    missing = [p for p in PEAK_ORDER if p not in set(df["peak"])]
    if missing:
        raise SystemExit(f"Peaks missing from data: {missing}")

    cohorts = sorted(df.loc[df["peak"].isin(PEAK_ORDER), "cohort"].dropna().unique())
    cohort_palette = build_cohort_palette(cohorts)

    n_rows = 2
    n_cols = int(np.ceil(len(PEAK_ORDER) / n_rows))

    fig, axes = plt.subplots(
        n_rows, n_cols,
        figsize=(3.0 * n_cols, 2.8 * n_rows),
        squeeze=False,
    )

    # Layout: row 0 → 3 plots + legend (col 3); row 1 → 4 plots.
    plot_slots = [(0, 0), (0, 1), (0, 2), (1, 0), (1, 1), (1, 2), (1, 3)]
    legend_slot = (0, 3)

    for (peak, title), (r, c) in zip(PEAK_ORDER.items(), plot_slots):
        plot_panel(axes[r][c], df, peak, title, cohort_palette)

    sns.despine(fig=fig)

    legend_handles = [
        plt.Line2D(
            [0], [0],
            marker="o", linestyle="",
            markerfacecolor=cohort_palette[c],
            markeredgecolor="none",
            markersize=7,
            label=c,
        )
        for c in cohorts
    ]
    ax_leg = axes[legend_slot[0]][legend_slot[1]]
    ax_leg.set_axis_off()
    ax_leg.legend(
        handles=legend_handles,
        title="TCGA cohort",
        loc="center",
        ncol=2,
        frameon=False,
        fontsize=10,
        title_fontsize=11,
        handletextpad=0.4,
        columnspacing=1.0,
        labelspacing=0.35,
    )

    fig.tight_layout()
    fig.savefig(OUT_PNG, dpi=300, bbox_inches="tight")
    fig.savefig(OUT_PDF, bbox_inches="tight")
    print(f"wrote {OUT_PNG}")
    print(f"wrote {OUT_PDF}")


if __name__ == "__main__":
    main()
