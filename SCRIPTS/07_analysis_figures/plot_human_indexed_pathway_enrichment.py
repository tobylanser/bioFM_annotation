#!/usr/bin/env python3
"""Plot human-indexed cameraPR pathway enrichment previews.

Manuscript panels:
  Fig. 4C — human_indexed_reactome_delta_lamprey_vs_octopus.png (lamprey-minus-octopus axis)
  Fig. 4D — human_indexed_reactome_max_lamprey.png (maximum-lamprey axis)
  Supp Fig. S3A — human_indexed_gobp_delta_lamprey_vs_octopus.png (GO BP companion)
"""
from __future__ import annotations

import re
import textwrap
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd


BASE = Path("/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation")
TABLE_DIR = BASE / "RESULTS/tables"
FIG_DIR = BASE / "RESULTS/figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

REACTOME = TABLE_DIR / "human_indexed_cameraPR_REACTOME.csv"
GO_BP = TABLE_DIR / "human_indexed_cameraPR_GO_BP.csv"

PALETTE = {
    "Up": "#A44E3F",
    "Down": "#2D6F73",
}


def clean_label(pathway: str, width: int = 38) -> str:
    label = str(pathway)
    label = re.sub(r"^(REACTOME|GOBP)_", "", label)
    label = label.replace("_", " ").title()
    replacements = {
        "Gpcr": "GPCR",
        "Bcr": "BCR",
        "Fcgr": "FCGR",
        "Ifn": "IFN",
        "Mhc": "MHC",
        "Cd22": "CD22",
        "C4": "C4",
        "C2": "C2",
    }
    for old, new in replacements.items():
        label = label.replace(old, new)
    return textwrap.fill(label, width=width)


def select_terms(df: pd.DataFrame, statistic: str, top_n: int) -> pd.DataFrame:
    sub = df[df["Statistic"].eq(statistic)].copy()
    if sub.empty:
        raise SystemExit(f"No rows for statistic={statistic}")
    parts = []
    for direction in ("Down", "Up"):
        part = sub[sub["Direction"].eq(direction)].sort_values("FDR").head(top_n)
        parts.append(part)
    out = pd.concat(parts, ignore_index=True)
    out["log_fdr"] = -np.log10(out["FDR"].clip(lower=1e-300))
    out["signed_log_fdr"] = out["log_fdr"] * np.where(out["Direction"].eq("Up"), 1, -1)
    out["label"] = out["Pathway"].map(clean_label)
    return out.sort_values("signed_log_fdr")


def plot_lollipop(df: pd.DataFrame, statistic: str, title: str, out_png: Path, top_n: int = 15) -> None:
    plot_df = select_terms(df, statistic, top_n)
    fig_height = max(7.0, 0.36 * len(plot_df) + 2.2)
    fig, ax = plt.subplots(figsize=(11.5, fig_height))

    y = np.arange(len(plot_df))
    colors = plot_df["Direction"].map(PALETTE)
    sizes = 40 + 10 * np.sqrt(plot_df["NGenes"].clip(lower=1))
    ax.hlines(y, 0, plot_df["signed_log_fdr"], color="#B8B8B8", linewidth=1.4, alpha=0.75)
    ax.scatter(
        plot_df["signed_log_fdr"],
        y,
        s=sizes,
        c=colors,
        edgecolors="#2F2F2F",
        linewidths=0.55,
        zorder=3,
    )
    ax.axvline(0, color="#333333", linewidth=1.0)
    ax.set_yticks(y)
    ax.set_yticklabels(plot_df["label"], fontsize=9.5)
    ax.invert_yaxis()
    ax.set_xlabel("cameraPR direction and significance, signed -log10(FDR)", fontsize=11)
    ax.set_title(title, fontsize=13, fontweight="bold", pad=10)
    ax.grid(axis="x", alpha=0.25)

    handles = [
        Line2D([0], [0], marker="o", linestyle="", markerfacecolor=PALETTE["Down"],
               markeredgecolor="#2F2F2F", label="Down", markersize=8),
        Line2D([0], [0], marker="o", linestyle="", markerfacecolor=PALETTE["Up"],
               markeredgecolor="#2F2F2F", label="Up", markersize=8),
    ]
    ax.legend(handles=handles, loc="lower right", frameon=True)
    fig.subplots_adjust(left=0.38, right=0.985, top=0.93, bottom=0.09)
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    fig.savefig(out_png.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)
    print(f"saved {out_png}")


def plot_lollipop_with_inset(
    df: pd.DataFrame,
    statistic: str,
    companion_stat: str,
    title: str,
    out_png: Path,
    top_n: int = 15,
) -> None:
    """Lollipop for statistic with a scatter inset comparing statistic vs companion_stat."""
    plot_df = select_terms(df, statistic, top_n)

    fig_height = max(7.0, 0.36 * len(plot_df) + 2.2)
    fig, ax = plt.subplots(figsize=(11.5, fig_height))

    y = np.arange(len(plot_df))
    colors = plot_df["Direction"].map(PALETTE)
    sizes = 40 + 10 * np.sqrt(plot_df["NGenes"].clip(lower=1))
    ax.hlines(y, 0, plot_df["signed_log_fdr"], color="#B8B8B8", linewidth=1.4, alpha=0.75)
    ax.scatter(
        plot_df["signed_log_fdr"],
        y,
        s=sizes,
        c=colors,
        edgecolors="#2F2F2F",
        linewidths=0.55,
        zorder=3,
    )
    ax.axvline(0, color="#333333", linewidth=1.0)
    ax.set_yticks(y)
    ax.set_yticklabels(plot_df["label"], fontsize=9.5)
    ax.invert_yaxis()
    ax.set_xlabel("cameraPR direction and significance, signed -log10(FDR)", fontsize=11)
    ax.set_title(title, fontsize=13, fontweight="bold", pad=10)
    ax.grid(axis="x", alpha=0.25)

    handles = [
        Line2D([0], [0], marker="o", linestyle="", markerfacecolor=PALETTE["Down"],
               markeredgecolor="#2F2F2F", label="Down", markersize=8),
        Line2D([0], [0], marker="o", linestyle="", markerfacecolor=PALETTE["Up"],
               markeredgecolor="#2F2F2F", label="Up", markersize=8),
    ]
    ax.legend(handles=handles, loc="lower right", frameon=True)

    # Build companion data for inset scatter
    comp_df = select_terms(df, companion_stat, top_n)
    # Merge on Pathway to get both stats for each term
    main_vals = plot_df[["Pathway", "signed_log_fdr"]].rename(columns={"signed_log_fdr": "x_stat"})
    comp_vals = comp_df[["Pathway", "signed_log_fdr"]].rename(columns={"signed_log_fdr": "y_stat"})
    # Get all terms from either panel for context
    all_terms = df.copy()
    all_terms["log_fdr_all"] = -np.log10(all_terms["FDR"].clip(lower=1e-300))
    all_terms["signed_all"] = all_terms["log_fdr_all"] * np.where(all_terms["Direction"].eq("Up"), 1, -1)
    x_all = all_terms[all_terms["Statistic"].eq(statistic)].set_index("Pathway")["signed_all"]
    y_all = all_terms[all_terms["Statistic"].eq(companion_stat)].set_index("Pathway")["signed_all"]
    common_idx = x_all.index.intersection(y_all.index)
    scatter_df = pd.DataFrame({"x": x_all[common_idx], "y": y_all[common_idx]})

    # Mark top-N terms from each axis
    top_x = set(plot_df["Pathway"])
    top_y = set(comp_df["Pathway"])

    # Inset in upper-right of the lollipop axes
    inset = ax.inset_axes([0.70, 0.68, 0.28, 0.28])
    both_top = scatter_df.index.isin(top_x & top_y)
    only_x = scatter_df.index.isin(top_x - top_y)
    only_y = scatter_df.index.isin(top_y - top_x)
    neither = ~(both_top | only_x | only_y)

    inset.scatter(scatter_df.loc[neither, "x"], scatter_df.loc[neither, "y"],
                  s=6, c="#C8C8C8", linewidths=0, alpha=0.5, rasterized=True)
    inset.scatter(scatter_df.loc[only_x, "x"], scatter_df.loc[only_x, "y"],
                  s=20, c=PALETTE["Down"], linewidths=0.4, edgecolors="#2F2F2F",
                  label="This axis only", zorder=3)
    inset.scatter(scatter_df.loc[only_y, "x"], scatter_df.loc[only_y, "y"],
                  s=20, c="#888888", linewidths=0.4, edgecolors="#2F2F2F",
                  label="Companion only", zorder=3)
    inset.scatter(scatter_df.loc[both_top, "x"], scatter_df.loc[both_top, "y"],
                  s=30, c=PALETTE["Up"], linewidths=0.4, edgecolors="#2F2F2F",
                  label="Both top-N", zorder=4)
    stat_label = statistic.replace("_", " ")
    comp_label = companion_stat.replace("_", " ")
    inset.set_xlabel(f"max lamprey\n(-log10 FDR)", fontsize=7)
    inset.set_ylabel(f"delta vs octopus\n(-log10 FDR)", fontsize=7)
    inset.tick_params(labelsize=6)
    inset.axvline(0, color="#777777", linewidth=0.5)
    inset.axhline(0, color="#777777", linewidth=0.5)
    inset.set_title("Axis comparison", fontsize=7.5, fontweight="bold")
    inset.legend(fontsize=5.5, loc="upper left", frameon=True, handlelength=1)

    fig.subplots_adjust(left=0.38, right=0.985, top=0.93, bottom=0.09)
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    fig.savefig(out_png.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)
    print(f"saved {out_png}")


def main() -> None:
    if not REACTOME.exists():
        raise SystemExit(f"Missing {REACTOME}")
    reactome = pd.read_csv(REACTOME)
    go_bp = pd.read_csv(GO_BP) if GO_BP.exists() else None

    plot_lollipop(
        reactome,
        "delta_lamprey_vs_octopus",
        "Human-indexed Reactome enrichment: lamprey minus octopus similarity",
        FIG_DIR / "human_indexed_reactome_delta_lamprey_vs_octopus.png",
    )
    plot_lollipop_with_inset(
        reactome,
        "max_lamprey",
        "delta_lamprey_vs_octopus",
        "Human-indexed Reactome enrichment: maximum sea lamprey similarity",
        FIG_DIR / "human_indexed_reactome_max_lamprey.png",
    )
    if go_bp is not None:
        plot_lollipop(
            go_bp,
            "delta_lamprey_vs_octopus",
            "Human-indexed GO BP enrichment: lamprey minus octopus similarity",
            FIG_DIR / "human_indexed_gobp_delta_lamprey_vs_octopus.png",
        )


if __name__ == "__main__":
    main()
