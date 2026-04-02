#!/usr/bin/env python3
"""
Generate Figure 1C: structural rescue beyond alignment.

This panel now shows both rescue modes referenced in the manuscript:
1. Alignment-dark rescue (no detectable human sequence hit)
2. Twilight-zone rescue (measurable human hit below 30% identity)

The plot is built directly from the refreshed rescue-space classification table.
Alignment-dark points are shown in a left-side "no sequence hit" strip, while
genes with measurable human hits retain their true DIAMOND percent identity on
the x-axis. Key manuscript examples such as BASP1 and TRIM14 are called out
explicitly.
"""

import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle


HOME_DIR = "/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation"
OUTPUT_DIR = f"{HOME_DIR}/RESULTS/figures"
RESCUE_CSV = f"{HOME_DIR}/RESULTS/tables/full_rescue_space_classification.csv"

THRESH_VERT = float(os.environ.get("THRESH_VERT", "0.9586894512176514"))
TWILIGHT_CUTOFF = 30.0
NO_HIT_XMIN = -8.0
NO_HIT_XMAX = -1.0


CATEGORY_COLORS = {
    "Alignment-supported": "#CFD6E6",
    "Low structure / unassigned": "#BFC7D5",
    "Alignment-dark rescue": "#B57281",
    "Twilight-zone rescue": "#D4918B",
}


HIGHLIGHTS = {
    "ENSPMAG00000001780": {
        "label": "BASP1\n(no human hit)",
        "xytext": (-8, 18),
    },
    "ENSPMAG00000004750": {
        "label": "TRIM14\n25.9% identity",
        "xytext": (42, -6),
    },
    "ENSPMAG00000000647": {
        "label": "IL27B",
        "xytext": (-60, -2),
    },
    "ENSPMAG00000006761": {
        "label": "GBP4",
        "xytext": (26, 34),
    },
}


def load_data():
    df = pd.read_csv(RESCUE_CSV).copy()
    df["human_score"] = pd.to_numeric(df["human_score"], errors="coerce")
    df["pident"] = pd.to_numeric(df["pident"], errors="coerce")
    df["has_seq_hit"] = df["has_seq_hit"].fillna(False).astype(bool)

    # Alignment-dark points have no measurable percent identity. Represent them
    # in a dedicated strip to the left of the sequence-identity axis.
    rng = np.random.default_rng(42)
    x = df["pident"].copy()
    dark_mask = ~df["has_seq_hit"]
    x.loc[dark_mask] = rng.uniform(NO_HIT_XMIN, NO_HIT_XMAX, dark_mask.sum())
    df["plot_x"] = x
    return df


def plot():
    df = load_data()
    fig, ax = plt.subplots(figsize=(14.0, 11.2))

    # Background regions
    dark_rect = Rectangle(
        (NO_HIT_XMIN, THRESH_VERT),
        NO_HIT_XMAX - NO_HIT_XMIN,
        1.0 - THRESH_VERT,
        facecolor=CATEGORY_COLORS["Alignment-dark rescue"],
        alpha=0.10,
        linewidth=0,
        zorder=0,
    )
    twilight_rect = Rectangle(
        (0, THRESH_VERT),
        TWILIGHT_CUTOFF,
        1.0 - THRESH_VERT,
        facecolor=CATEGORY_COLORS["Twilight-zone rescue"],
        alpha=0.10,
        linewidth=0,
        zorder=0,
    )
    ax.add_patch(dark_rect)
    ax.add_patch(twilight_rect)

    # Plot low-information background first.
    for category in ["Low structure / unassigned", "Alignment-supported"]:
        sub = df[df["rescue_class"] == category]
        ax.scatter(
            sub["plot_x"],
            sub["human_score"],
            s=16,
            c=CATEGORY_COLORS[category],
            alpha=0.30 if category == "Alignment-supported" else 0.20,
            edgecolors="none",
            rasterized=True,
            zorder=1,
        )

    # Plot rescue classes on top so the actual manuscript point cloud is visible.
    for category in ["Alignment-dark rescue", "Twilight-zone rescue"]:
        sub = df[df["rescue_class"] == category]
        ax.scatter(
            sub["plot_x"],
            sub["human_score"],
            s=24,
            c=CATEGORY_COLORS[category],
            alpha=0.55,
            edgecolors="none",
            rasterized=True,
            zorder=2,
        )

    # Threshold lines
    ax.axhline(
        THRESH_VERT,
        color="#6C8C72",
        linestyle=":",
        linewidth=2.5,
        alpha=0.9,
        zorder=3,
    )
    ax.axvline(
        0,
        color="#777777",
        linestyle="-",
        linewidth=1.2,
        alpha=0.6,
        zorder=3,
    )
    ax.axvline(
        TWILIGHT_CUTOFF,
        color="#8A7397",
        linestyle="--",
        linewidth=2.2,
        alpha=0.9,
        zorder=3,
    )

    # Region labels
    dark_n = int((df["rescue_class"] == "Alignment-dark rescue").sum())
    twilight_n = int((df["rescue_class"] == "Twilight-zone rescue").sum())
    dark_label_y = THRESH_VERT + (1.0 - THRESH_VERT) * 0.15
    ax.annotate(
        f"Alignment-dark\n{dark_n:,} genes",
        xy=((NO_HIT_XMIN + NO_HIT_XMAX) / 2, dark_label_y),
        xytext=(4.2, dark_label_y - 0.0015),
        textcoords="data",
        ha="center",
        va="center",
        fontsize=17.4,
        fontweight="bold",
        color=CATEGORY_COLORS["Alignment-dark rescue"],
        bbox=dict(boxstyle="round,pad=0.30", fc="white", ec=CATEGORY_COLORS["Alignment-dark rescue"], lw=2, alpha=0.95),
        arrowprops=dict(arrowstyle="-", color=CATEGORY_COLORS["Alignment-dark rescue"], lw=1.6),
        zorder=4,
    )
    ax.text(
        20.8,
        THRESH_VERT + (1.0 - THRESH_VERT) * 0.315,
        f"Twilight-zone\n{twilight_n:,} genes",
        ha="center",
        va="center",
        fontsize=17.4,
        fontweight="bold",
        color=CATEGORY_COLORS["Twilight-zone rescue"],
        bbox=dict(boxstyle="round,pad=0.30", fc="white", ec=CATEGORY_COLORS["Twilight-zone rescue"], lw=2, alpha=0.95),
        zorder=4,
    )

    # Highlight manuscript examples directly referenced in the text.
    for gene_id, cfg in HIGHLIGHTS.items():
        sub = df[df["gene_id"] == gene_id]
        if sub.empty:
            continue
        row = sub.iloc[0]
        color = CATEGORY_COLORS.get(row["rescue_class"], "#333333")
        ax.scatter(
            row["plot_x"],
            row["human_score"],
            s=275,
            c=color,
            edgecolors="#333333",
            linewidths=1.8,
            marker="*",
            zorder=6,
        )
        ax.annotate(
            cfg["label"],
            xy=(row["plot_x"], row["human_score"]),
            xytext=cfg["xytext"],
            textcoords="offset points",
            fontsize=17.0,
            fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.42", fc="white", ec=color, lw=1.6, alpha=0.96),
            arrowprops=dict(arrowstyle="->", color="#333333", lw=1.4),
            zorder=7,
        )

    # Axis cosmetics
    ax.set_xlim(NO_HIT_XMIN - 0.5, 100)
    ax.set_ylim(0.85, 1.0)
    ax.set_xlabel("Sequence identity to human (%)", fontsize=23.5, fontweight="bold")
    ax.set_ylabel("Structural similarity to human (ESM-2 cosine similarity)", fontsize=23.5, fontweight="bold")
    ax.set_title("Structural rescue remains visible after alignment fails", fontsize=25.5, fontweight="bold", pad=18)
    ax.grid(True, alpha=0.15, linestyle=":", linewidth=0.5)

    xticks = [NO_HIT_XMIN + (NO_HIT_XMAX - NO_HIT_XMIN) / 2, 0, 10, 20, 30, 50, 70, 100]
    xlabels = ["No\nhit", "0", "10", "20", "30", "50", "70", "100"]
    ax.set_xticks(xticks)
    ax.set_xticklabels(xlabels)
    ax.tick_params(axis="both", labelsize=18)

    legend_handles = [
        Line2D([0], [0], marker="o", color="w", label="Alignment-supported", markerfacecolor=CATEGORY_COLORS["Alignment-supported"], markersize=11, alpha=0.9),
        Line2D([0], [0], marker="o", color="w", label="Alignment-dark rescue", markerfacecolor=CATEGORY_COLORS["Alignment-dark rescue"], markersize=11, alpha=0.9),
        Line2D([0], [0], marker="o", color="w", label="Twilight-zone rescue", markerfacecolor=CATEGORY_COLORS["Twilight-zone rescue"], markersize=11, alpha=0.9),
        Line2D([0], [0], color="#6C8C72", lw=2.5, linestyle=":", label=f"Structural threshold ($S \\geq {THRESH_VERT:.4f}$)"),
        Line2D([0], [0], color="#8A7397", lw=2.2, linestyle="--", label="Twilight cutoff (30% identity)"),
    ]
    ax.legend(handles=legend_handles, loc="lower right", fontsize=17.0, framealpha=0.95)

    ax.text(
        0.015,
        0.015,
        "Built from the refreshed 31,286-gene structural catalog",
        transform=ax.transAxes,
        fontsize=14.8,
        color="#444444",
        bbox=dict(facecolor="white", alpha=0.85, edgecolor="none"),
    )

    plt.tight_layout()
    out_path = f"{OUTPUT_DIR}/fig1_panel_d_scatter.png"
    plt.savefig(out_path, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved {out_path}")

    print("\nCounts:")
    print(df["rescue_class"].value_counts().to_string())


if __name__ == "__main__":
    plot()
