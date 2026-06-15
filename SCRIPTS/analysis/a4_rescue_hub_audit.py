#!/usr/bin/env python3
"""
A4: Hubness audit of rescue-space human nearest-neighbor targets.

Computes the degree distribution of human proteins across all rescue-space
lamprey loci (how many lamprey loci point to each human protein in embedding
space). High-degree hubs are flagged and characterized by length and
annotation class.

Output: RESULTS/tables/rescue_hub_audit.tsv
"""

import sys
from pathlib import Path
import pandas as pd
import numpy as np

PROJECT_HOME = Path("/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation")
RESULTS = PROJECT_HOME / "RESULTS" / "tables"

RESCUE_CLF = RESULTS / "full_rescue_space_classification.csv"
ANNOTATION_CSV = Path(
    "/dartfs-hpc/scratch/f007z2t/lamprey_annotation/final_annotation_refseq/"
    "evo2_consensus_annotation_refseq_20260520_frozen.csv"
)
SYMBOL_MAP = RESULTS / "refseq_gene_human_symbol_map.csv"
OUT = RESULTS / "rescue_hub_audit.tsv"

RESCUE_CLASSES = {"Alignment-dark rescue", "Twilight-zone rescue"}
THRESHOLD = 0.9587


def main():
    print("Loading rescue classification…")
    clf = pd.read_csv(RESCUE_CLF)
    rescue = clf[clf["rescue_class"].isin(RESCUE_CLASSES)].copy()
    print(f"  {len(rescue):,} rescue loci ({len(rescue[rescue['rescue_class']=='Alignment-dark rescue']):,} DIAMOND-dark, "
          f"{len(rescue[rescue['rescue_class']=='Twilight-zone rescue']):,} twilight)")

    print("Loading annotation CSV for embedding-space human NN…")
    ann = pd.read_csv(ANNOTATION_CSV, usecols=["evo2_id", "human_hit", "human_score"])
    ann = ann.rename(columns={"human_score": "emb_human_score"})
    # human_hit = embedding-space nearest human protein
    # Keep only loci at or above the threshold
    ann = ann[ann["emb_human_score"] >= THRESHOLD]

    # Merge rescue loci with annotation to get embedding-space NN
    rescue_ann = rescue.merge(ann, left_on="gene_id", right_on="evo2_id", how="left")
    # For RefSeq loci (NP_/XP_), fall back to human_gene from clf (sequence hit)
    mask = rescue_ann["human_hit"].isna()
    rescue_ann.loc[mask, "human_hit"] = rescue_ann.loc[mask, "human_gene"]
    # Use emb_human_score if available, else fall back to human_score from clf
    rescue_ann["human_score"] = rescue_ann["emb_human_score"].combine_first(
        rescue_ann["human_score"]
    )
    n_no_hit = rescue_ann["human_hit"].isna().sum()
    print(f"  {n_no_hit:,} rescue loci have no identifiable human NN (will be excluded from hub counts)")

    rescue_ann = rescue_ann.dropna(subset=["human_hit"])

    # Degree distribution: how many rescue loci point to each human protein
    print("Computing degree distribution…")
    degree = rescue_ann.groupby("human_hit").agg(
        n_rescue=("gene_id", "count"),
        rescue_classes=("rescue_class", lambda x: "|".join(sorted(set(x)))),
        mean_score=("human_score", "mean"),
        max_score=("human_score", "max"),
    ).reset_index()
    degree = degree.sort_values("n_rescue", ascending=False).reset_index(drop=True)

    n_unique = len(degree)
    median_degree = degree["n_rescue"].median()
    p95 = degree["n_rescue"].quantile(0.95)
    p99 = degree["n_rescue"].quantile(0.99)

    print(f"\nDegree distribution summary:")
    print(f"  Unique human NN targets: {n_unique:,}")
    print(f"  Median degree: {median_degree:.1f}")
    print(f"  95th percentile: {p95:.0f}")
    print(f"  99th percentile: {p99:.0f}")
    print(f"  Max degree: {degree['n_rescue'].max():,}  ({degree.iloc[0]['human_hit']})")

    # Flag hubs: degree > 99th percentile or > 10× median
    hub_thresh = max(p99, 10 * median_degree)
    degree["is_hub"] = degree["n_rescue"] > hub_thresh
    n_hubs = degree["is_hub"].sum()
    print(f"\n  Hub threshold (max of 99th pct, 10× median): {hub_thresh:.0f}")
    print(f"  Flagged hubs: {n_hubs}")

    # What fraction of rescue loci are assigned to hubs?
    hub_loci = degree.loc[degree["is_hub"], "n_rescue"].sum()
    pct_hub_loci = 100 * hub_loci / len(rescue_ann)
    print(f"  Rescue loci assigned to hubs: {hub_loci:,} ({pct_hub_loci:.1f}%)")

    # Add rank column
    degree.insert(0, "rank", range(1, len(degree) + 1))

    # Add human gene symbol via symbol map
    sym = pd.read_csv(SYMBOL_MAP, usecols=["protein_id", "human_symbol"])
    degree = degree.merge(sym, left_on="human_hit", right_on="protein_id", how="left")
    degree = degree.drop(columns=["protein_id"])

    degree.to_csv(OUT, sep="\t", index=False)
    print(f"\nSaved: {OUT}")

    # Print top 20 hubs
    print("\nTop 20 highest-degree human NN targets:")
    print(degree.head(20).to_string(index=False))

    # Summary stats for paper
    print("\n=== Key numbers for B1/A4 text ===")
    total_rescue = len(rescue_ann)
    print(f"  Total rescue loci with NN: {total_rescue:,}")
    print(f"  Unique human NN targets: {n_unique:,}")
    print(f"  Mean degree: {degree['n_rescue'].mean():.1f}")
    print(f"  Median degree: {median_degree:.1f}")
    print(f"  Fraction of human proteome targeted: {n_unique / 20_371:.1%} (of ~20,371 canonical human proteins)")
    if n_hubs > 0:
        print(f"  Hub loci fraction: {pct_hub_loci:.1f}%")
        print(f"  Top hub: {degree.iloc[0]['human_hit']} (n={degree.iloc[0]['n_rescue']})")


if __name__ == "__main__":
    main()
