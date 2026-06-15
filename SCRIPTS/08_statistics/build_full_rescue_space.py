#!/usr/bin/env python3
"""
Build a canonical alignment-vs-structure classification for the manuscript
structural catalog.

Classes:
  - Alignment-supported: measurable human sequence hit with pident >= 30 and
    strong structural similarity.
  - Twilight-zone rescue: measurable human sequence hit with pident < 30 and
    strong structural similarity.
  - Alignment-dark rescue: no measurable human sequence hit but strong
    structural similarity.
  - Low structure / unassigned: all remaining loci.

This uses the manuscript structural catalog universe:
  48,284 RefSeq loci (GCF_048934315.1) + 20,871 novel Evo2 loci = 69,155 total.

Frozen inputs (2026-05-20):
  BASELINE_CSV: final_annotation_refseq/evo2_consensus_annotation_refseq_20260520_frozen.csv
  EVO2_CSV:     final_annotation_refseq/evo2_consensus_annotation_refseq_20260520_frozen.csv
  SEQ_TSV:      RESULTS/data/diamond/lamprey_vs_human_seqid_refseq_frozen_20260520.tsv
"""

from pathlib import Path
import os
import sys
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

CONFIG_DIR = Path(__file__).resolve().parents[1] / "configs"
sys.path.insert(0, str(CONFIG_DIR))

from paths import PROJECT_HOME, PROJECT_SCRATCH, PROJECT_LAB

BASE = PROJECT_HOME
SCRATCH = PROJECT_SCRATCH / "final_annotation_refseq"
LAB = PROJECT_LAB / "final_annotation_refseq"

BASELINE_CSV = Path(
    os.environ.get(
        "BASELINE_CSV",
        str(LAB / "refseq_consensus_annotation.csv"),
    )
)
EVO2_CSV = Path(os.environ.get("EVO2_CSV", str(SCRATCH / "evo2_consensus_annotation_refseq_20260520_frozen.csv")))
SEQ_TSV = Path(
    os.environ.get(
        "SEQ_TSV",
        str(BASE / "RESULTS/data/diamond/lamprey_vs_human_seqid_refseq_frozen_20260520.tsv"),
    )
)

OUT_TABLE = BASE / "RESULTS/tables/full_rescue_space_classification.csv"
OUT_SUMMARY = BASE / "RESULTS/tables/full_rescue_space_summary.csv"
OUT_EXAMPLES = BASE / "RESULTS/tables/full_rescue_space_examples.csv"
OUT_FIG = BASE / "RESULTS/figures/full_rescue_space_summary.png"

THRESH_STRUCT = float(os.environ.get("THRESH_VERT", "0.9586894512176514"))
THRESH_SEQ = 30.0
MANUSCRIPT_NOVEL_EVO2 = 20871


def load_structural_catalog():
    df_base = pd.read_csv(BASELINE_CSV)
    if "ensembl_id" in df_base.columns:
        base_id_col = "ensembl_id"
    elif "refseq_protein_id" in df_base.columns:
        base_id_col = "refseq_protein_id"
    elif "gene_id" in df_base.columns:
        base_id_col = "gene_id"
    else:
        raise ValueError(
            f"Baseline CSV missing recognizable ID column: {BASELINE_CSV} "
            "(expected one of ensembl_id/refseq_protein_id/gene_id)"
        )
    df_base = df_base.rename(columns={base_id_col: "gene_id"})
    if "confidence" not in df_base.columns:
        df_base["confidence"] = "High"
    df_base["annotation_source"] = "Baseline"

    df_evo = pd.read_csv(EVO2_CSV)
    df_evo = df_evo[df_evo["confidence"] == "High"].rename(columns={"braker_id": "gene_id"})
    df_evo["annotation_source"] = "Evo2"

    ens_names = set(df_base["final_name"].dropna().astype(str).str.upper())
    df_evo_novel = df_evo[~df_evo["final_name"].astype(str).str.upper().isin(ens_names)].copy()

    # Preserve the manuscript structural catalog size.
    df_evo_novel["human_score"] = pd.to_numeric(df_evo_novel["human_score"], errors="coerce")
    df_evo_novel = df_evo_novel.sort_values("human_score", ascending=False).head(MANUSCRIPT_NOVEL_EVO2)

    keep_cols = ["gene_id", "final_name", "human_score", "annotation_source", "confidence"]
    combined = pd.concat([df_base[keep_cols], df_evo_novel[keep_cols]], ignore_index=True)
    combined["gene_id"] = combined["gene_id"].astype(str).str.split(".").str[0]
    combined["human_score"] = pd.to_numeric(combined["human_score"], errors="coerce")
    return combined


def load_sequence_hits():
    if not SEQ_TSV.exists():
        raise FileNotFoundError(f"Sequence identity table not found: {SEQ_TSV}")
    cols = [
        "gene_id", "human_gene", "pident", "length", "mismatch", "gapopen",
        "qstart", "qend", "sstart", "send", "evalue", "bitscore"
    ]
    df = pd.read_csv(SEQ_TSV, sep="\t", header=None, names=cols)
    df["gene_id"] = df["gene_id"].astype(str).str.split(".").str[0].str.strip()
    df = df.sort_values("bitscore", ascending=False).drop_duplicates("gene_id")
    return df


def classify(df):
    df = df.copy()
    df["has_seq_hit"] = df["pident"].notna()
    df["strong_structure"] = df["human_score"] > THRESH_STRUCT

    conditions = [
        df["strong_structure"] & df["has_seq_hit"] & (df["pident"] >= THRESH_SEQ),
        df["strong_structure"] & df["has_seq_hit"] & (df["pident"] < THRESH_SEQ),
        df["strong_structure"] & (~df["has_seq_hit"]),
    ]
    choices = [
        "Alignment-supported",
        "Twilight-zone rescue",
        "Alignment-dark rescue",
    ]
    df["rescue_class"] = np.select(conditions, choices, default="Low structure / unassigned")
    return df


def write_summary(df):
    summary = (
        df.groupby(["rescue_class", "annotation_source"], dropna=False)
        .size()
        .reset_index(name="count")
    )
    total = len(df)
    summary["fraction_of_catalog"] = summary["count"] / total

    class_order = [
        "Alignment-supported",
        "Twilight-zone rescue",
        "Alignment-dark rescue",
        "Low structure / unassigned",
    ]
    summary["rescue_class"] = pd.Categorical(summary["rescue_class"], class_order, ordered=True)
    summary = summary.sort_values(["rescue_class", "annotation_source"])
    summary.to_csv(OUT_SUMMARY, index=False)

    examples = df[df["rescue_class"].isin(["Twilight-zone rescue", "Alignment-dark rescue"])].copy()
    examples = examples.sort_values(["rescue_class", "human_score"], ascending=[True, False])
    examples = examples[["gene_id", "final_name", "annotation_source", "pident", "human_score", "rescue_class"]]
    examples.to_csv(OUT_EXAMPLES, index=False)

    return summary


def make_figure(summary):
    sns.set_theme(style="whitegrid")
    class_order = [
        "Alignment-supported",
        "Twilight-zone rescue",
        "Alignment-dark rescue",
        "Low structure / unassigned",
    ]
    plot = summary.copy()
    plot["rescue_class"] = pd.Categorical(plot["rescue_class"], class_order, ordered=True)
    pivot = plot.pivot(index="rescue_class", columns="annotation_source", values="count").fillna(0)
    pivot = pivot.reindex(class_order, fill_value=0)

    fig, axes = plt.subplots(1, 2, figsize=(12, 5), gridspec_kw={"width_ratios": [1.5, 1]})
    baseline_source = "Baseline" if "Baseline" in pivot.columns else "Ensembl"
    colors = {baseline_source: "#6B7FA8", "Evo2": "#C08974"}

    left = axes[0]
    bottom = np.zeros(len(pivot))
    for source in [baseline_source, "Evo2"]:
        vals = pivot[source].values if source in pivot.columns else np.zeros(len(pivot))
        left.barh(pivot.index, vals, left=bottom, color=colors[source], edgecolor="black", linewidth=0.8, label=source)
        bottom += vals
    left.set_xlabel("Gene count")
    left.set_title("Alignment vs. Structural Rescue Classes", fontweight="bold")
    left.legend(frameon=True, title=None, loc="lower right")

    for y, total in enumerate(bottom):
        left.text(total + 120, y, f"{int(total):,}", va="center", fontsize=10, fontweight="bold")

    right = axes[1]
    full_rescue = int(pivot.loc["Twilight-zone rescue"].sum() + pivot.loc["Alignment-dark rescue"].sum())
    strict = int(pivot.loc["Twilight-zone rescue"].sum())
    dark = int(pivot.loc["Alignment-dark rescue"].sum())
    supported = int(pivot.loc["Alignment-supported"].sum())

    right.bar(["Alignment-\nsupported", "Strict\ntwilight zone", "Alignment-dark\nrescue"], [supported, strict, dark],
              color=["#9FB3C8", "#8FB0D8", "#C08974"], edgecolor="black", linewidth=0.8)
    right.set_ylabel("Gene count")
    right.set_title("Full Rescue Space", fontweight="bold")
    right.text(1.0, max(supported, strict, dark) * 0.92,
               f"Full rescue space\n= {full_rescue:,} genes",
               ha="center", va="top",
               bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="black", alpha=0.9),
               fontsize=11, fontweight="bold")

    fig.suptitle(f"Structural rescue classification in the 69,155-locus RefSeq+Evo2 manuscript catalog (S >= {THRESH_STRUCT:.4f})",
                 fontsize=14, fontweight="bold", y=1.02)
    plt.tight_layout()
    fig.savefig(OUT_FIG, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main():
    OUT_TABLE.parent.mkdir(parents=True, exist_ok=True)
    OUT_FIG.parent.mkdir(parents=True, exist_ok=True)

    catalog = load_structural_catalog()
    seq = load_sequence_hits()
    df = catalog.merge(seq, on="gene_id", how="left")
    df = classify(df)
    df.to_csv(OUT_TABLE, index=False)
    summary = write_summary(df)
    make_figure(summary)

    class_counts = df["rescue_class"].value_counts()
    print(f"Catalog size: {len(df):,}")
    for label in ["Alignment-supported", "Twilight-zone rescue", "Alignment-dark rescue", "Low structure / unassigned"]:
        print(f"{label}: {int(class_counts.get(label, 0)):,}")
    print(f"Full rescue space: {int(class_counts.get('Twilight-zone rescue', 0) + class_counts.get('Alignment-dark rescue', 0)):,}")
    print(f"Wrote: {OUT_TABLE}")
    print(f"Wrote: {OUT_SUMMARY}")
    print(f"Wrote: {OUT_EXAMPLES}")
    print(f"Wrote: {OUT_FIG}")


if __name__ == "__main__":
    main()
