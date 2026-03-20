#!/usr/bin/env python3
"""
Compare post-processed masked BRAKER and Evo2 protein catalogs to the
zebrafish truth proteome in ESM-2 space.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import faiss
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
import torch


DEFAULT_THRESHOLDS = [0.95, 0.9587, 0.9745, 0.99]


def load_embeddings(path: Path) -> tuple[list[str], np.ndarray]:
    data = torch.load(path, map_location="cpu", weights_only=True)
    ids = list(data.keys())
    vecs = np.array([data[k].numpy() if torch.is_tensor(data[k]) else data[k] for k in ids], dtype="float32")
    return ids, vecs


def l2_normalize(vecs: np.ndarray) -> np.ndarray:
    out = vecs.copy()
    faiss.normalize_L2(out)
    return out


def search(query_path: Path, truth_ids: list[str], truth_vecs: np.ndarray) -> pd.DataFrame:
    q_ids, q_vecs = load_embeddings(query_path)
    q_vecs = l2_normalize(q_vecs)
    index = faiss.IndexFlatIP(truth_vecs.shape[1])
    index.add(truth_vecs)
    dists, hits = index.search(q_vecs, 1)
    return pd.DataFrame({
        "query_id": q_ids,
        "truth_hit": [truth_ids[i] for i in hits[:, 0]],
        "top_cosine": dists[:, 0],
    })


def summarize(df: pd.DataFrame, label: str, thresholds: list[float]) -> dict[str, float]:
    row: dict[str, float] = {
        "model": label,
        "n_proteins": int(len(df)),
        "median_top_cosine": float(df["top_cosine"].median()),
        "mean_top_cosine": float(df["top_cosine"].mean()),
    }
    for thresh in thresholds:
        n = int((df["top_cosine"] >= thresh).sum())
        row[f"n_ge_{thresh}"] = n
        row[f"pct_ge_{thresh}"] = float(n / max(1, len(df)))
    return row


def plot(summary_df: pd.DataFrame, hits_df: pd.DataFrame, out_png: Path, thresholds: list[float]) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 4.8), gridspec_kw={"width_ratios": [1.1, 1.0]})
    order = [m for m in ["BRAKER (post-processed)", "ANNEVO (post-processed)", "Evo2 (post-processed)"] if m in summary_df["model"].tolist()]
    palette = {
        "BRAKER (post-processed)": "#636363",
        "ANNEVO (post-processed)": "#2166ac",
        "Evo2 (post-processed)": "#b2182b",
    }

    plot_rows = []
    for _, row in summary_df.iterrows():
        for t in thresholds:
            plot_rows.append({
                "Model": row["model"],
                "Threshold": f">= {t:.4g}",
                "Fraction": row[f"pct_ge_{t}"],
            })
    plot_df = pd.DataFrame(plot_rows)
    sns.barplot(data=plot_df, x="Threshold", y="Fraction", hue="Model", hue_order=order, palette=palette, ax=axes[0])
    axes[0].set_title("Structural Rescue After Post-processing", fontweight="bold")
    axes[0].set_ylim(0, 1.0)
    axes[0].set_ylabel("Fraction of predicted proteins")
    axes[0].grid(axis="y", alpha=0.3)

    sns.kdeplot(
        data=hits_df,
        x="top_cosine",
        hue="Model",
        hue_order=order,
        palette=palette,
        fill=True,
        common_norm=False,
        alpha=0.25,
        linewidth=2,
        ax=axes[1],
    )
    for t in thresholds[1:]:
        axes[1].axvline(t, linestyle="--", linewidth=1.0, color="#777777", alpha=0.7)
    axes[1].set_title("Top-hit Structural Similarity Distribution", fontweight="bold")
    axes[1].set_xlabel("Top zebrafish cosine similarity")
    axes[1].set_ylabel("Density")
    axes[1].grid(axis="x", alpha=0.2)

    plt.tight_layout()
    plt.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--truth-emb", required=True)
    parser.add_argument("--braker-emb", required=True)
    parser.add_argument("--evo2-emb", required=True)
    parser.add_argument("--annevo-emb")
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--thresholds", nargs="+", type=float, default=DEFAULT_THRESHOLDS)
    args = parser.parse_args()
    thresholds = sorted(set(float(t) for t in args.thresholds))

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    truth_ids, truth_vecs = load_embeddings(Path(args.truth_emb))
    truth_vecs = l2_normalize(truth_vecs)

    hit_tables = []

    braker_hits = search(Path(args.braker_emb), truth_ids, truth_vecs)
    braker_hits["Model"] = "BRAKER (post-processed)"
    braker_hits.to_csv(outdir / "braker_masked_structural_hits.csv", index=False)
    hit_tables.append(braker_hits)

    if args.annevo_emb:
        annevo_hits = search(Path(args.annevo_emb), truth_ids, truth_vecs)
        annevo_hits["Model"] = "ANNEVO (post-processed)"
        annevo_hits.to_csv(outdir / "annevo_masked_structural_hits.csv", index=False)
        hit_tables.append(annevo_hits)

    evo2_hits = search(Path(args.evo2_emb), truth_ids, truth_vecs)
    evo2_hits["Model"] = "Evo2 (post-processed)"
    evo2_hits.to_csv(outdir / "evo2_masked_structural_hits.csv", index=False)
    hit_tables.append(evo2_hits)

    summary_rows = [summarize(braker_hits, "BRAKER (post-processed)", thresholds)]
    if args.annevo_emb:
        summary_rows.append(summarize(annevo_hits, "ANNEVO (post-processed)", thresholds))
    summary_rows.append(summarize(evo2_hits, "Evo2 (post-processed)", thresholds))
    summary_df = pd.DataFrame(summary_rows)
    summary_df.to_csv(outdir / "masked_structural_recovery_summary.csv", index=False)

    combined = pd.concat(hit_tables, ignore_index=True)
    plot(summary_df, combined, outdir / "masked_postprocessed_structural_recovery.png", thresholds)

    print(summary_df.to_string(index=False))


if __name__ == "__main__":
    main()
