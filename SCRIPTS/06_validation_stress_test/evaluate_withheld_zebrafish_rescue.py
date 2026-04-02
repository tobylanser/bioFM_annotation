#!/usr/bin/env python3
"""
Evaluate the lamprey-style rescue benchmark on masked zebrafish:
  reduced Ensembl backbone + structurally filtered Evo2 additions.
"""

from __future__ import annotations

import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path

import faiss
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
import torch


DEFAULT_THRESHOLDS = [0.95, 0.9587, 0.9745, 0.99]
MIN_LENGTHS = [30, 50, 100]


def parse_attributes(attr: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for key, value in re.findall(r'([A-Za-z0-9_]+)\s+"([^"]+)"', attr):
        out[key] = value
    for field in attr.strip().split(";"):
        field = field.strip()
        if "=" in field:
            key, value = field.split("=", 1)
            out[key.strip()] = value.strip()
    return out


def parse_gtf_models(gtf_path: Path) -> dict[str, dict]:
    models: dict[str, dict] = {}
    with gtf_path.open() as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            feature = parts[2]
            attrs = parse_attributes(parts[8])
            gene_id = attrs.get("gene_id")
            if not gene_id:
                continue
            rec = models.setdefault(
                gene_id,
                {"seqid": parts[0], "strand": parts[6], "exons": [], "lines": [], "start": 10**18, "end": -1},
            )
            rec["lines"].append(line)
            rec["start"] = min(rec["start"], int(parts[3]))
            rec["end"] = max(rec["end"], int(parts[4]))
            if feature == "exon":
                rec["exons"].append((int(parts[3]), int(parts[4])))
    return models


def parse_manifest(manifest_csv: Path) -> tuple[set[str], set[str]]:
    withheld, backbone = set(), set()
    with manifest_csv.open() as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            if row["split"] == "withheld":
                withheld.add(row["gene_id"])
            else:
                backbone.add(row["gene_id"])
    return withheld, backbone


def load_lengths(fasta_path: Path) -> dict[str, int]:
    lengths: dict[str, int] = {}
    current = None
    seq = []
    with fasta_path.open() as handle:
        for line in handle:
            if line.startswith(">"):
                if current is not None:
                    lengths[current] = len("".join(seq))
                current = line[1:].strip().split()[0]
                seq = []
            else:
                seq.append(line.strip())
        if current is not None:
            lengths[current] = len("".join(seq))
    return lengths


def load_embeddings(path: Path) -> tuple[list[str], np.ndarray]:
    data = torch.load(path, map_location="cpu", weights_only=True)
    ids = list(data.keys())
    vecs = np.array([data[k].numpy() if torch.is_tensor(data[k]) else data[k] for k in ids], dtype="float32")
    return ids, vecs


def l2_normalize(vecs: np.ndarray) -> np.ndarray:
    out = vecs.copy()
    faiss.normalize_L2(out)
    return out


def compute_hits(query_emb: Path, truth_emb: Path) -> pd.DataFrame:
    truth_ids, truth_vecs = load_embeddings(truth_emb)
    truth_vecs = l2_normalize(truth_vecs)
    query_ids, query_vecs = load_embeddings(query_emb)
    query_vecs = l2_normalize(query_vecs)
    index = faiss.IndexFlatIP(truth_vecs.shape[1])
    index.add(truth_vecs)
    dists, hits = index.search(query_vecs, 1)
    return pd.DataFrame(
        {
            "query_id": query_ids,
            "truth_hit": [truth_ids[i] for i in hits[:, 0]],
            "top_cosine": dists[:, 0],
        }
    )


def overlap(a_start: int, a_end: int, b_start: int, b_end: int) -> bool:
    return max(a_start, b_start) <= min(a_end, b_end)


def build_span_index(models: dict[str, dict]) -> dict[str, list[tuple[int, int, str]]]:
    idx: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
    for gene_id, rec in models.items():
        idx[rec["seqid"]].append((rec["start"], rec["end"], gene_id))
    for seqid in idx:
        idx[seqid].sort()
    return idx


def overlaps_any(model: dict, index: dict[str, list[tuple[int, int, str]]]) -> bool:
    seqid = model["seqid"]
    if seqid not in index:
        return False
    for start, end, _gene_id in index[seqid]:
        if end < model["start"]:
            continue
        if start > model["end"]:
            break
        if overlap(start, end, model["start"], model["end"]):
            return True
    return False


def gene_level_rescue(selected: dict[str, dict], withheld_models: dict[str, dict]) -> tuple[int, int, set[str], dict[str, str]]:
    rescued = set()
    selected_hit_gene: dict[str, str] = {}
    withheld_idx = build_span_index(withheld_models)
    for add_id, rec in selected.items():
        seqid = rec["seqid"]
        if seqid not in withheld_idx:
            continue
        for start, end, gene_id in withheld_idx[seqid]:
            if end < rec["start"]:
                continue
            if start > rec["end"]:
                break
            if overlap(start, end, rec["start"], rec["end"]) and rec["strand"] == withheld_models[gene_id]["strand"]:
                rescued.add(gene_id)
                selected_hit_gene[add_id] = gene_id
    return len(rescued), len(withheld_models), rescued, selected_hit_gene


def exon_metrics(selected: dict[str, dict], withheld_models: dict[str, dict]) -> tuple[int, int, int]:
    pred = defaultdict(list)
    truth = defaultdict(list)
    for rec in selected.values():
        for start, end in rec["exons"]:
            pred[(rec["seqid"], rec["strand"])].append((start, end))
    for rec in withheld_models.values():
        for start, end in rec["exons"]:
            truth[(rec["seqid"], rec["strand"])].append((start, end))

    total_pred = sum(len(v) for v in pred.values())
    total_truth = sum(len(v) for v in truth.values())
    matched = 0
    for key, pred_exons in pred.items():
        truth_exons = truth.get(key, [])
        for p_start, p_end in pred_exons:
            if any(overlap(p_start, p_end, t_start, t_end) for t_start, t_end in truth_exons):
                matched += 1
    return matched, total_pred, total_truth


def precision_recall_f1(matched: int, total_pred: int, total_truth: int) -> tuple[float, float, float]:
    precision = matched / total_pred if total_pred else 0.0
    recall = matched / total_truth if total_truth else 0.0
    if precision + recall == 0:
        return precision, recall, 0.0
    return precision, recall, 2 * precision * recall / (precision + recall)


def write_gtf(backbone_gtf: Path, selected: dict[str, dict], out_gtf: Path) -> None:
    with backbone_gtf.open() as src, out_gtf.open("w") as out:
        for line in src:
            out.write(line)
        for gene_id in sorted(selected, key=lambda g: (selected[g]["seqid"], selected[g]["start"], g)):
            out.writelines(selected[gene_id]["lines"])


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


def plot_results(df: pd.DataFrame, best_row: pd.Series, out_png: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(13.4, 5.5), gridspec_kw={"width_ratios": [1.05, 1.0]})

    plot_df = df.copy()
    plot_df["threshold_label"] = plot_df["threshold"].astype(str)
    sns.lineplot(
        data=plot_df,
        x="threshold_label",
        y="withheld_gene_recall",
        hue="min_aa_length",
        marker="o",
        linewidth=2.7,
        palette="RdBu_r",
        ax=axes[0],
    )
    axes[0].set_ylim(0, max(0.02, plot_df["withheld_gene_recall"].max() * 1.15))
    axes[0].set_xlabel("Structural cosine threshold", fontsize=16.2, fontweight="bold")
    axes[0].set_ylabel("Withheld-gene rescue rate", fontsize=16.2, fontweight="bold")
    axes[0].set_title("Rescue Recall After Structural Filtering", fontsize=18.5, fontweight="bold")
    axes[0].tick_params(axis="both", labelsize=14.2)
    axes[0].grid(axis="y", alpha=0.25)
    leg0 = axes[0].legend_
    if leg0 is not None:
        leg0.set_title("Min aa length")
        leg0.get_title().set_fontsize(13.2)
        for text in leg0.get_texts():
            text.set_fontsize(12.8)

    cov_df = pd.DataFrame(
        {
            "Reference": ["Reduced backbone", "Backbone + Evo2 rescue"],
            "Gene coverage": [best_row["baseline_full_gene_coverage"], best_row["merged_full_gene_coverage"]],
        }
    )
    sns.barplot(data=cov_df, x="Reference", y="Gene coverage", palette=["#bdbdbd", "#b2182b"], ax=axes[1])
    axes[1].set_ylim(0, 1.0)
    axes[1].set_ylabel("Fraction of full truth genes represented", fontsize=16.0, fontweight="bold")
    axes[1].set_xlabel("")
    axes[1].set_title(
        f"Best merged rescue: S >= {best_row['threshold']}, aa >= {int(best_row['min_aa_length'])}",
        fontsize=18.0,
        fontweight="bold",
    )
    axes[1].tick_params(axis="x", labelsize=13.4, rotation=10)
    axes[1].tick_params(axis="y", labelsize=14.2)
    axes[1].grid(axis="y", alpha=0.25)
    for i, value in enumerate(cov_df["Gene coverage"]):
        axes[1].text(i, value + 0.02, f"{value:.3f}", ha="center", va="bottom", fontsize=12.4, fontweight="bold")

    plt.tight_layout()
    save_axis_panel(fig, axes[0], out_png.with_name(f"{out_png.stem}_curve.png"))
    save_axis_panel(fig, axes[1], out_png.with_name(f"{out_png.stem}_bar.png"))
    plt.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close()


def plot_tradeoff(df: pd.DataFrame, strict_row: pd.Series, out_png: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(13.8, 5.5), gridspec_kw={"width_ratios": [1.15, 0.95]})

    tradeoff = df.copy()
    tradeoff["threshold_label"] = tradeoff["threshold"].map(lambda x: f"{x:.4g}")
    sns.scatterplot(
        data=tradeoff,
        x="added_model_hit_precision",
        y="withheld_gene_recall",
        hue="threshold_label",
        style="min_aa_length",
        s=150,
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
            fontsize=10.8,
            fontweight="bold",
            alpha=0.85,
            ha="left" if dx >= 0 else "right",
            va="bottom" if dy >= 0 else "top",
        )
    axes[0].set_xlabel("Added-model hit precision", fontsize=16.2, fontweight="bold")
    axes[0].set_ylabel("Withheld-gene recall", fontsize=16.2, fontweight="bold")
    axes[0].set_title("Merged Rescue Precision-Recall Tradeoff", fontsize=18.5, fontweight="bold")
    axes[0].tick_params(axis="both", labelsize=14.2)
    axes[0].grid(alpha=0.25)
    leg = axes[0].legend(title="Threshold / min aa", frameon=True)
    if leg is not None:
        leg.get_title().set_fontsize(13.2)
        for text in leg.get_texts():
            text.set_fontsize(12.2)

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
    axes[1].set_ylabel("Fraction of full truth genes represented", fontsize=16.0, fontweight="bold")
    axes[1].set_xlabel("")
    axes[1].set_title(
        f"Strict setting: S >= {strict_row['threshold']:.4g}, aa >= {int(strict_row['min_aa_length'])}",
        fontsize=18.0,
        fontweight="bold",
    )
    axes[1].tick_params(axis="x", labelsize=13.4, rotation=10)
    axes[1].tick_params(axis="y", labelsize=14.2)
    axes[1].grid(axis="y", alpha=0.25)
    for i, value in enumerate(cov_df["Gene coverage"]):
        axes[1].text(i, value + 0.02, f"{value:.3f}", ha="center", va="bottom", fontsize=12.4, fontweight="bold")

    plt.tight_layout()
    save_axis_panel(fig, axes[0], out_png.with_name(f"{out_png.stem}_scatter.png"))
    save_axis_panel(fig, axes[1], out_png.with_name(f"{out_png.stem}_bar.png"))
    plt.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--backbone-gtf", required=True)
    parser.add_argument("--withheld-gtf", required=True)
    parser.add_argument("--withheld-manifest", required=True)
    parser.add_argument("--evo2-gtf", required=True)
    parser.add_argument("--evo2-proteins", required=True)
    parser.add_argument("--truth-emb", required=True)
    parser.add_argument("--evo2-emb", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--thresholds", nargs="+", type=float, default=DEFAULT_THRESHOLDS)
    parser.add_argument("--strict-threshold", type=float, default=0.9745)
    parser.add_argument("--strict-min-aa", type=int, default=100)
    args = parser.parse_args()
    thresholds = sorted(set(float(t) for t in args.thresholds))

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    backbone_models = parse_gtf_models(Path(args.backbone_gtf))
    withheld_models = parse_gtf_models(Path(args.withheld_gtf))
    evo2_models = parse_gtf_models(Path(args.evo2_gtf))
    withheld_ids, backbone_ids = parse_manifest(Path(args.withheld_manifest))
    evo2_lengths = load_lengths(Path(args.evo2_proteins))

    hits = compute_hits(Path(args.evo2_emb), Path(args.truth_emb))
    hits["protein_len"] = hits["query_id"].map(evo2_lengths).fillna(0).astype(int)
    hits.to_csv(outdir / "evo2_withheld_structural_hits.csv", index=False)

    backbone_idx = build_span_index(backbone_models)
    total_truth = len(backbone_ids) + len(withheld_ids)
    baseline_cov = len(backbone_ids) / max(1, total_truth)

    rows = []
    best_key = None
    best_score = -1.0
    best_selected: dict[str, dict] = {}
    best_rescued_set: set[str] = set()
    best_selected_hit_map: dict[str, str] = {}
    for min_len in MIN_LENGTHS:
        for thresh in thresholds:
            passing_ids = set(
                hits.loc[(hits["protein_len"] >= min_len) & (hits["top_cosine"] >= thresh), "query_id"].tolist()
            )
            selected = {}
            for gene_id, rec in evo2_models.items():
                tx_id = gene_id.replace("_G", "_T") if "_G" in gene_id else gene_id
                if tx_id not in passing_ids and gene_id not in passing_ids:
                    continue
                if overlaps_any(rec, backbone_idx):
                    continue
                selected[gene_id] = rec

            rescued_n, withheld_n, rescued_set, selected_hit_map = gene_level_rescue(selected, withheld_models)
            matched, total_pred, total_truth_exons = exon_metrics(selected, withheld_models)
            precision, recall, f1 = precision_recall_f1(matched, total_pred, total_truth_exons)
            add_precision = len(selected_hit_map) / max(1, len(selected))
            merged_cov = (len(backbone_ids) + rescued_n) / max(1, total_truth)
            row = {
                "threshold": thresh,
                "min_aa_length": min_len,
                "n_structurally_passing": len(passing_ids),
                "n_nonoverlap_additions": len(selected),
                "n_withheld_genes_rescued": rescued_n,
                "n_withheld_genes": withheld_n,
                "withheld_gene_recall": rescued_n / max(1, withheld_n),
                "added_model_hit_precision": add_precision,
                "matched_withheld_exons": matched,
                "n_added_exons": total_pred,
                "n_withheld_exons": total_truth_exons,
                "withheld_exon_precision": precision,
                "withheld_exon_recall": recall,
                "withheld_exon_f1": f1,
                "baseline_full_gene_coverage": baseline_cov,
                "merged_full_gene_coverage": merged_cov,
            }
            rows.append(row)

            score = row["withheld_gene_recall"] + row["added_model_hit_precision"] + row["withheld_exon_f1"]
            if score > best_score:
                best_score = score
                best_key = (thresh, min_len)
                best_selected = selected
                best_rescued_set = rescued_set
                best_selected_hit_map = selected_hit_map

    results = pd.DataFrame(rows).sort_values(["min_aa_length", "threshold"]).reset_index(drop=True)
    results.to_csv(outdir / "zebrafish_withheld_rescue_summary.csv", index=False)

    best_row = results.loc[
        (results["threshold"] == best_key[0]) & (results["min_aa_length"] == best_key[1])
    ].iloc[0]
    strict_match = results.loc[
        (results["threshold"] == args.strict_threshold) & (results["min_aa_length"] == args.strict_min_aa)
    ]
    if strict_match.empty:
        raise SystemExit(
            f"Strict setting not found in results: threshold={args.strict_threshold}, min_aa_length={args.strict_min_aa}"
        )
    strict_row = strict_match.iloc[0]
    write_gtf(Path(args.backbone_gtf), best_selected, outdir / "zebrafish_backbone_plus_evo2_rescue_best.gtf")
    best_row.to_frame().T.to_csv(outdir / "zebrafish_withheld_rescue_best.csv", index=False)
    strict_row.to_frame().T.to_csv(outdir / "zebrafish_withheld_rescue_strict.csv", index=False)
    pd.DataFrame({"gene_id": sorted(best_rescued_set)}).to_csv(
        outdir / "zebrafish_withheld_rescued_genes_best.csv", index=False
    )
    pd.DataFrame(
        {
            "evo2_gene_id": sorted(best_selected.keys()),
            "withheld_hit_gene_id": [best_selected_hit_map.get(gene_id, "") for gene_id in sorted(best_selected.keys())],
        }
    ).to_csv(outdir / "zebrafish_evo2_additions_best.csv", index=False)
    plot_results(results, best_row, outdir / "zebrafish_withheld_rescue_benchmark.png")
    plot_tradeoff(results, strict_row, outdir / "zebrafish_withheld_rescue_tradeoff.png")

    print(results.to_string(index=False))
    print("\nBest setting:")
    print(best_row.to_string())
    print("\nStrict manuscript setting:")
    print(strict_row.to_string())


if __name__ == "__main__":
    main()
