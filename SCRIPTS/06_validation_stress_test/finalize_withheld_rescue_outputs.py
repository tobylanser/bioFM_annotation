#!/usr/bin/env python3
"""
Finalize manuscript-facing outputs from an already computed withheld-rescue summary.
This avoids recomputing FAISS search when only the reporting layer changes.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns


def save_axis_panel(fig, ax, out_png: Path, x_expand: float = 1.03, y_expand: float = 1.08) -> None:
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    bbox = ax.get_tightbbox(renderer).expanded(x_expand, y_expand)
    bbox = bbox.transformed(fig.dpi_scale_trans.inverted())
    fig.savefig(out_png, dpi=300, bbox_inches=bbox)


def tradeoff_label_offsets(
    tradeoff: pd.DataFrame,
) -> tuple[dict[int, float], dict[float, float], dict[int, float], dict[float, float]]:
    min_lengths = sorted(int(v) for v in tradeoff["min_aa_length"].unique())
    thresholds = sorted(float(v) for v in tradeoff["threshold"].unique())
    length_x = dict(zip(min_lengths, np.linspace(-0.0012, 0.0012, len(min_lengths))))
    threshold_x = dict(zip(thresholds, np.linspace(-0.0032, 0.0032, len(thresholds))))
    length_y = dict(zip(min_lengths, np.linspace(0.002, -0.002, len(min_lengths))))
    threshold_y = dict(zip(thresholds, np.linspace(0.0025, -0.0035, len(thresholds))))
    return length_x, threshold_x, length_y, threshold_y


def plot_tradeoff(df: pd.DataFrame, strict_row: pd.Series, out_png: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12.8, 4.8), gridspec_kw={"width_ratios": [1.15, 0.95]})

    tradeoff = df.copy()
    tradeoff["threshold_label"] = tradeoff["threshold"].map(lambda x: f"{x:.4g}")
    sns.scatterplot(
        data=tradeoff,
        x="added_model_hit_precision",
        y="withheld_gene_recall",
        hue="threshold_label",
        style="min_aa_length",
        s=110,
        palette="RdBu_r",
        ax=axes[0],
    )
    length_x, threshold_x, length_y, threshold_y = tradeoff_label_offsets(tradeoff)
    for _, row in tradeoff.sort_values(["min_aa_length", "threshold"]).iterrows():
        dx = length_x[int(row["min_aa_length"])] + threshold_x[float(row["threshold"])]
        dy = length_y[int(row["min_aa_length"])] + threshold_y[float(row["threshold"])]
        axes[0].text(
            row["added_model_hit_precision"] + dx,
            row["withheld_gene_recall"] + dy,
            f"{int(row['min_aa_length'])} aa",
            fontsize=8.5,
            fontweight="bold",
            alpha=0.85,
            ha="left" if dx >= 0 else "right",
            va="bottom" if dy >= 0 else "top",
        )
    axes[0].set_xlabel("Added-model hit precision")
    axes[0].set_ylabel("Withheld-gene recall")
    axes[0].set_title("Merged Rescue Precision-Recall Tradeoff", fontweight="bold")
    axes[0].grid(alpha=0.25)
    axes[0].legend(
        title="Threshold / min aa",
        frameon=True,
        fontsize=8,
        title_fontsize=9,
        loc="lower right",
        borderpad=0.6,
        handletextpad=0.6,
        labelspacing=0.4,
    )

    cov_df = pd.DataFrame(
        {
            "Reference": ["Reduced backbone", "Backbone + Evo2 rescue"],
            "Gene coverage": [strict_row["baseline_full_gene_coverage"], strict_row["merged_full_gene_coverage"]],
        }
    )
    sns.barplot(
        data=cov_df,
        x="Reference",
        y="Gene coverage",
        hue="Reference",
        dodge=False,
        palette={"Reduced backbone": "#bdbdbd", "Backbone + Evo2 rescue": "#b2182b"},
        ax=axes[1],
        legend=False,
    )
    axes[1].set_ylim(0, 1.0)
    axes[1].set_ylabel("Fraction of full truth genes represented")
    axes[1].set_xlabel("")
    axes[1].set_title(
        f"Strict setting: S >= {strict_row['threshold']:.4g}, aa >= {int(strict_row['min_aa_length'])}",
        fontweight="bold",
    )
    axes[1].grid(axis="y", alpha=0.25)
    for i, value in enumerate(cov_df["Gene coverage"]):
        axes[1].text(i, value + 0.02, f"{value:.3f}", ha="center", va="bottom", fontsize=9)

    plt.tight_layout()
    save_axis_panel(fig, axes[0], out_png.with_name(f"{out_png.stem}_scatter.png"))
    save_axis_panel(fig, axes[1], out_png.with_name(f"{out_png.stem}_bar.png"))
    plt.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close()


def plot_summary(raw_csv: Path, rescue_df: pd.DataFrame, strict_row: pd.Series, out_png: Path) -> None:
    raw = pd.read_csv(raw_csv)
    fig, axes = plt.subplots(1, 3, figsize=(15.2, 4.8), gridspec_kw={"width_ratios": [1.05, 1.2, 0.95]})

    raw_plot = raw.melt(
        id_vars=["Model"], value_vars=["Sensitivity", "Precision", "F1_Score"], var_name="Metric", value_name="Score"
    )
    sns.barplot(
        data=raw_plot,
        x="Metric",
        y="Score",
        hue="Model",
        palette={"BRAKER (Masked)": "#636363", "Evo2 (Masked)": "#b2182b"},
        ax=axes[0],
    )
    axes[0].set_title("Raw Exon-Level Benchmark", fontweight="bold")
    axes[0].set_ylim(0, 1.0)
    axes[0].set_ylabel("Score")
    axes[0].grid(axis="y", alpha=0.25)

    tradeoff = rescue_df.copy()
    tradeoff["threshold_label"] = tradeoff["threshold"].map(lambda x: f"{x:.4g}")
    sns.scatterplot(
        data=tradeoff,
        x="added_model_hit_precision",
        y="withheld_gene_recall",
        hue="threshold_label",
        style="min_aa_length",
        s=100,
        palette="RdBu_r",
        ax=axes[1],
    )
    axes[1].set_xlabel("Added-model hit precision")
    axes[1].set_ylabel("Withheld-gene recall")
    axes[1].set_title("Merged Rescue Tradeoff", fontweight="bold")
    axes[1].grid(alpha=0.25)
    axes[1].legend(
        title="Threshold / min aa",
        frameon=True,
        fontsize=7,
        title_fontsize=8,
        loc="lower right",
        borderpad=0.5,
        handletextpad=0.5,
        labelspacing=0.35,
    )

    cov_df = pd.DataFrame(
        {
            "Reference": ["Reduced backbone", "Backbone + Evo2 rescue"],
            "Gene coverage": [strict_row["baseline_full_gene_coverage"], strict_row["merged_full_gene_coverage"]],
        }
    )
    sns.barplot(
        data=cov_df,
        x="Reference",
        y="Gene coverage",
        hue="Reference",
        dodge=False,
        palette={"Reduced backbone": "#bdbdbd", "Backbone + Evo2 rescue": "#b2182b"},
        legend=False,
        ax=axes[2],
    )
    axes[2].set_title(
        f"Strict setting\nS >= {strict_row['threshold']:.4g}, aa >= {int(strict_row['min_aa_length'])}",
        fontweight="bold",
    )
    axes[2].set_ylim(0, 1.0)
    axes[2].set_ylabel("Fraction of full truth genes represented")
    axes[2].set_xlabel("")
    axes[2].grid(axis="y", alpha=0.25)
    for i, value in enumerate(cov_df["Gene coverage"]):
        axes[2].text(i, value + 0.02, f"{value:.3f}", ha="center", va="bottom", fontsize=9)

    for ax in axes:
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    plt.tight_layout()
    plt.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--rescue-summary-csv", required=True)
    parser.add_argument("--raw-genomic-csv", required=True)
    parser.add_argument("--strict-threshold", type=float, default=0.9745)
    parser.add_argument("--strict-min-aa", type=int, default=100)
    parser.add_argument("--strict-csv", required=True)
    parser.add_argument("--tradeoff-png", required=True)
    parser.add_argument("--summary-png", required=True)
    args = parser.parse_args()

    rescue = pd.read_csv(args.rescue_summary_csv)
    strict = rescue.loc[
        (rescue["threshold"] == args.strict_threshold) & (rescue["min_aa_length"] == args.strict_min_aa)
    ]
    if strict.empty:
        raise SystemExit(
            f"Strict setting not found: threshold={args.strict_threshold}, min_aa_length={args.strict_min_aa}"
        )
    strict_row = strict.iloc[0]
    strict_row.to_frame().T.to_csv(args.strict_csv, index=False)

    plot_tradeoff(rescue, strict_row, Path(args.tradeoff_png))
    plot_summary(Path(args.raw_genomic_csv), rescue, strict_row, Path(args.summary_png))

    print(strict_row.to_string())


if __name__ == "__main__":
    main()
