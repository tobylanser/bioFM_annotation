#!/usr/bin/env python3
"""
Generate a manuscript-facing summary figure for the masked zebrafish validation:
1. Raw caller-level genomic benchmark
2. Merged rescue precision-recall tradeoff
3. Strict merged-reference coverage gain
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--raw-genomic-csv", required=True)
    parser.add_argument("--rescue-summary-csv", required=True)
    parser.add_argument("--rescue-strict-csv", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    raw = pd.read_csv(args.raw_genomic_csv)
    rescue = pd.read_csv(args.rescue_summary_csv)
    strict = pd.read_csv(args.rescue_strict_csv).iloc[0]
    raw_order = [m for m in ["BRAKER (Masked)", "ANNEVO (Masked)", "Evo2 (Masked)"] if m in raw["Model"].tolist()]
    raw_palette = {
        "BRAKER (Masked)": "#636363",
        "ANNEVO (Masked)": "#2166ac",
        "Evo2 (Masked)": "#b2182b",
    }

    fig, axes = plt.subplots(1, 3, figsize=(15.2, 4.8), gridspec_kw={"width_ratios": [1.05, 1.2, 0.95]})

    raw_plot = raw.melt(
        id_vars=["Model"], value_vars=["Sensitivity", "Precision", "F1_Score"], var_name="Metric", value_name="Score"
    )
    sns.barplot(
        data=raw_plot,
        x="Metric",
        y="Score",
        hue="Model",
        hue_order=raw_order,
        palette=raw_palette,
        ax=axes[0],
    )
    axes[0].set_title("Raw Exon-Level Benchmark", fontweight="bold")
    axes[0].set_ylim(0, 1.0)
    axes[0].set_ylabel("Score")
    axes[0].grid(axis="y", alpha=0.25)

    rescue_plot = rescue.copy()
    rescue_plot["threshold_label"] = rescue_plot["threshold"].map(lambda x: f"{x:.4g}")
    sns.scatterplot(
        data=rescue_plot,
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
            "Gene coverage": [strict["baseline_full_gene_coverage"], strict["merged_full_gene_coverage"]],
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
        f"Strict setting\nS >= {strict['threshold']:.4g}, aa >= {int(strict['min_aa_length'])}",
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
    plt.savefig(Path(args.output), dpi=300, bbox_inches="tight")
    plt.close()


if __name__ == "__main__":
    main()
