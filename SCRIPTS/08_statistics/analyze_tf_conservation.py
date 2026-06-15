#!/usr/bin/env python3
"""
Genome-wide transcription factor conservation analysis for the lamprey project.

This uses the curated Lambert/Weirauch human TF compendium rather than GO terms,
then maps the TF symbols onto the RefSeq+Evo2 consensus orthology calls.
"""

from __future__ import annotations

import math
import os
from pathlib import Path
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

CONFIG_DIR = Path(__file__).resolve().parents[1] / "configs"
sys.path.insert(0, str(CONFIG_DIR))

from paths import PROJECT_HOME, PROJECT_SCRATCH, PROJECT_LAB

BASE_DIR = PROJECT_HOME
SCRATCH_DIR = PROJECT_SCRATCH / "final_annotation_refseq"
LAB_DIR = PROJECT_LAB / "final_annotation_refseq"

BASELINE_CSV = Path(os.environ.get("BASELINE_CSV", str(LAB_DIR / "refseq_consensus_annotation.csv")))
EVO2_CSV = Path(os.environ.get("EVO2_CSV", str(SCRATCH_DIR / "evo2_consensus_annotation_refseq_20260520_frozen.csv")))
TF_REF = BASE_DIR / "RESULTS" / "data" / "reference" / "lambert_human_tfs_v1.01.csv"

OUT_TABLE_DIR = BASE_DIR / "RESULTS" / "tables"
OUT_FIG_DIR = BASE_DIR / "RESULTS" / "figures"

THRESH_VERT = float(os.environ.get("THRESH_VERT", "0.9586894512176514"))
THRESH_BILAT = float(os.environ.get("THRESH_BILAT", "0.974533200263977"))

TF_URL = "https://humantfs.ccbr.utoronto.ca/download/v_1.01/DatabaseExtract_v_1.01.csv"


def ensure_tf_reference() -> Path:
    TF_REF.parent.mkdir(parents=True, exist_ok=True)
    if TF_REF.exists():
        return TF_REF
    import requests
    r = requests.get(TF_URL, timeout=60)
    r.raise_for_status()
    TF_REF.write_bytes(r.content)
    return TF_REF


def clean_symbol(value) -> str:
    if pd.isna(value):
        return ""
    return str(value).strip().upper()


def classify_origin(row: pd.Series) -> str:
    h = float(row.get("human_score", 0) or 0)
    z = float(row.get("zfish_score", 0) or 0)
    s = float(row.get("shark_score", 0) or 0)
    o = float(row.get("octopus_score", 0) or 0)
    if o > THRESH_BILAT:
        return "Bilaterian Core"
    if max(h, z, s) > THRESH_VERT and o < THRESH_BILAT:
        return "Vertebrate Innovation"
    if max(h, z, s) < THRESH_VERT:
        return "Lamprey-Specific"
    return "Unclassified"


def load_consensus() -> tuple[pd.DataFrame, pd.DataFrame]:
    ens = pd.read_csv(BASELINE_CSV).copy()
    evo = pd.read_csv(EVO2_CSV).copy()

    ens["dataset"] = "RefSeq baseline"
    evo["dataset"] = "Evo2"
    if "ensembl_id" in ens.columns:
        ens["id"] = ens["ensembl_id"].astype(str).str.split(".").str[0]
    elif "refseq_protein_id" in ens.columns:
        ens["id"] = ens["refseq_protein_id"].astype(str)
    elif "gene_id" in ens.columns:
        ens["id"] = ens["gene_id"].astype(str)
    else:
        raise ValueError(f"Baseline CSV has no recognizable ID column: {BASELINE_CSV}")
    evo["id"] = evo["braker_id"].astype(str)

    combined = pd.concat([ens, evo], ignore_index=True, sort=False)
    combined = combined[combined["final_name"].notna()].copy()
    combined["final_name"] = combined["final_name"].astype(str).str.strip()
    combined = combined[combined["final_name"] != ""]

    for col in ["human_score", "zfish_score", "shark_score", "octopus_score"]:
        combined[col] = pd.to_numeric(combined[col], errors="coerce")

    combined["vertebrate_mean"] = combined[["human_score", "zfish_score", "shark_score"]].mean(axis=1)
    combined["delta_vs_octopus"] = combined["vertebrate_mean"] - combined["octopus_score"]
    combined["origin"] = combined.apply(classify_origin, axis=1)

    dedup = (
        combined.sort_values(["confidence", "vertebrate_mean"], ascending=[True, False])
        .drop_duplicates(subset=["final_name"], keep="first")
        .copy()
    )
    return combined, dedup


def load_tf_reference() -> pd.DataFrame:
    tf_path = ensure_tf_reference()
    tf = pd.read_csv(tf_path).copy()
    tf = tf[tf["Is TF?"].astype(str).str.upper() == "YES"].copy()
    tf["symbol_key"] = tf["HGNC symbol"].map(clean_symbol)
    tf["dbd_family"] = tf["DBD"].fillna("Unassigned").astype(str).str.strip()
    tf = tf[["HGNC symbol", "symbol_key", "dbd_family", "TF assessment", "Binding mode", "Motif status"]].drop_duplicates("symbol_key")
    return tf


def attach_tf_metadata(df: pd.DataFrame, tf_ref: pd.DataFrame) -> pd.DataFrame:
    tf_keys = set(tf_ref["symbol_key"])
    out = df.copy()
    out["human_hit_key"] = out.get("human_hit", "").map(clean_symbol)
    out["final_name_key"] = out["final_name"].map(clean_symbol)
    out["tf_symbol_key"] = np.where(
        out["human_hit_key"].isin(tf_keys),
        out["human_hit_key"],
        np.where(out["final_name_key"].isin(tf_keys), out["final_name_key"], ""),
    )
    out = out[out["tf_symbol_key"] != ""].copy()
    out = out.merge(tf_ref, left_on="tf_symbol_key", right_on="symbol_key", how="left")
    return out


def summarize_family(tf_loci: pd.DataFrame, tf_groups: pd.DataFrame) -> pd.DataFrame:
    loci_counts = tf_loci.groupby("dbd_family")["id"].nunique().rename("n_loci")
    fam = (
        tf_groups.groupby("dbd_family", as_index=False)
        .agg(
            n_ortholog_groups=("final_name", "nunique"),
            median_vertebrate_mean=("vertebrate_mean", "median"),
            median_octopus_score=("octopus_score", "median"),
            median_delta_vs_octopus=("delta_vs_octopus", "median"),
            bilaterian_core_groups=("origin", lambda s: int((s == "Bilaterian Core").sum())),
            vertebrate_innovation_groups=("origin", lambda s: int((s == "Vertebrate Innovation").sum())),
            lamprey_specific_groups=("origin", lambda s: int((s == "Lamprey-Specific").sum())),
            innovation_fraction=("origin", lambda s: float((s == "Vertebrate Innovation").mean())),
        )
    )
    fam = fam.merge(loci_counts.reset_index(), on="dbd_family", how="left")
    fam["n_loci"] = fam["n_loci"].fillna(0).astype(int)
    fam = fam.sort_values(["median_delta_vs_octopus", "n_ortholog_groups"], ascending=[False, False])
    return fam


def plot_family_phylo_space(family_df: pd.DataFrame) -> None:
    plot_df = family_df[family_df["n_ortholog_groups"] >= 4].copy()
    if plot_df.empty:
        return

    plot_df = plot_df.sort_values("median_delta_vs_octopus", ascending=False).head(16)
    plot_df = plot_df.sort_values("median_delta_vs_octopus", ascending=True)

    fig, ax = plt.subplots(figsize=(8.9, 6.2))
    y = np.arange(len(plot_df))
    sizes = plot_df["n_ortholog_groups"] * 12 + 22

    ax.hlines(y, plot_df["median_octopus_score"], plot_df["median_vertebrate_mean"],
              color="#B0B0B0", linewidth=2.0, alpha=0.9)
    ax.scatter(
        plot_df["median_octopus_score"],
        y,
        s=sizes,
        color="#5B7C99",
        edgecolors="white",
        linewidths=0.8,
        zorder=3,
        label="Octopus median",
    )
    sc = ax.scatter(
        plot_df["median_vertebrate_mean"],
        y,
        s=sizes,
        c=plot_df["innovation_fraction"],
        cmap="RdBu_r",
        vmin=0,
        vmax=1,
        edgecolors="white",
        linewidths=0.8,
        zorder=4,
        label="Vertebrate median",
    )

    ax.set_yticks(y)
    ax.set_yticklabels(plot_df["dbd_family"], fontsize=9)
    ax.set_xlabel("Median ESM-2 similarity", fontsize=12, fontweight="bold")
    ax.set_title("Transcription Factor Family Branch Shifts", fontsize=15, fontweight="bold", pad=12)
    ax.grid(axis="x", alpha=0.25)
    ax.axvline(THRESH_BILAT, color="#7A6FA8", linestyle="--", linewidth=1.2, alpha=0.8)
    ax.axvline(THRESH_VERT, color="#B57281", linestyle=":", linewidth=1.2, alpha=0.8)
    ax.set_xlim(plot_df["median_octopus_score"].min() - 0.01, plot_df["median_vertebrate_mean"].max() + 0.02)

    for yi, delta in zip(y, plot_df["median_delta_vs_octopus"]):
        ax.text(ax.get_xlim()[1] - 0.0005, yi, f"Δ={delta:.3f}", ha="right", va="center", fontsize=8.2, color="#444444")

    cbar = fig.colorbar(sc, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label("Vertebrate-innovation fraction", fontsize=10)

    from matplotlib.lines import Line2D
    size_handles = [
        Line2D([0], [0], marker="o", color="white", markerfacecolor="#999999", markeredgecolor="#333333",
               markersize=math.sqrt((groups * 12 + 22) / math.pi), label=f"{groups} groups")
        for groups in [4, 10, 20]
    ]
    legend1 = ax.legend(handles=size_handles, title="Point size", loc="lower right", frameon=True)
    ax.add_artist(legend1)
    legend2 = ax.legend(loc="lower left", frameon=True)
    ax.add_artist(legend2)

    plt.tight_layout()
    plt.savefig(OUT_FIG_DIR / "suppfig_tf_family_branch_shift.png", dpi=300, bbox_inches="tight")
    plt.close()


def plot_top_tf_heatmap(tf_groups: pd.DataFrame) -> None:
    tf_groups = tf_groups.copy()
    tf_groups["group_type"] = np.where(tf_groups["origin"] == "Bilaterian Core", "Core", np.where(tf_groups["origin"] == "Vertebrate Innovation", "Innovation", "Other"))
    top_innov = tf_groups[tf_groups["origin"] == "Vertebrate Innovation"].sort_values("delta_vs_octopus", ascending=False).head(10)
    top_core = tf_groups[tf_groups["origin"] == "Bilaterian Core"].sort_values("octopus_score", ascending=False).head(10)
    plot_df = pd.concat([top_innov, top_core], ignore_index=True)
    if plot_df.empty:
        return

    heat = plot_df.set_index("final_name")[["octopus_score", "shark_score", "zfish_score", "human_score"]]
    heat = heat.rename(columns={
        "octopus_score": "Octopus",
        "shark_score": "Shark",
        "zfish_score": "Zebrafish",
        "human_score": "Human",
    })

    plt.figure(figsize=(6.8, max(5.6, len(heat) * 0.32)))
    sns.heatmap(heat, cmap="RdBu_r", vmin=0.90, vmax=1.0, linewidths=0.4, cbar_kws={"label": "ESM-2 similarity"})
    plt.title("Representative Conserved and Vertebrate-Biased TF Ortholog Groups", fontsize=14, fontweight="bold", pad=12)
    plt.xlabel("")
    plt.ylabel("")
    plt.tight_layout()
    plt.savefig(OUT_FIG_DIR / "suppfig_tf_top_gene_heatmap.png", dpi=300, bbox_inches="tight")
    plt.close()


def main() -> None:
    OUT_TABLE_DIR.mkdir(parents=True, exist_ok=True)
    OUT_FIG_DIR.mkdir(parents=True, exist_ok=True)

    tf_ref = load_tf_reference()
    all_loci, ortholog_groups = load_consensus()

    tf_loci = attach_tf_metadata(all_loci, tf_ref)
    tf_groups = attach_tf_metadata(ortholog_groups, tf_ref)

    family_df = summarize_family(tf_loci, tf_groups)

    tf_groups.to_csv(OUT_TABLE_DIR / "tf_conservation_per_ortholog_group.csv", index=False)
    family_df.to_csv(OUT_TABLE_DIR / "tf_family_branch_shift_summary.csv", index=False)

    top_innov = tf_groups[tf_groups["origin"] == "Vertebrate Innovation"].sort_values("delta_vs_octopus", ascending=False)
    top_core = tf_groups[tf_groups["origin"] == "Bilaterian Core"].sort_values("octopus_score", ascending=False)
    top_innov.to_csv(OUT_TABLE_DIR / "tf_top_vertebrate_biased.csv", index=False)
    top_core.to_csv(OUT_TABLE_DIR / "tf_top_bilaterian_core.csv", index=False)

    plot_family_phylo_space(family_df)
    plot_top_tf_heatmap(tf_groups)

    print(f"TF reference rows: {len(tf_ref):,}")
    print(f"TF ortholog groups: {len(tf_groups):,}")
    print(f"TF loci: {len(tf_loci):,}")
    print("Top TF families by median vertebrate-vs-octopus shift:")
    print(
        family_df[["dbd_family", "n_ortholog_groups", "n_loci", "median_delta_vs_octopus", "innovation_fraction"]]
        .head(12)
        .to_string(index=False)
    )


if __name__ == "__main__":
    main()
