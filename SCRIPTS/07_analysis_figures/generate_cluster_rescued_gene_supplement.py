#!/usr/bin/env python3
"""
Cluster-level rescued-gene contribution supplement.

For each leiden_refseq_subset cluster (0-8) in the immune-subset h5ad,
identify top marker genes and classify by namespace:
  - RefSeq:  standard gene names / locus tags
  - Evo2:    Evo2_* prefix (rescued by foundation-model pipeline)
  - VLR:     VLRA_diversity, VLRB_diversity, VLRB (manually lifted)

Outputs:
  RESULTS/tables/supp_cluster_rescued_gene_contributions.tsv
  RESULTS/tables/supp_cluster_namespace_summary.tsv
  RESULTS/figures/supp_cluster_evo2_fraction.png
"""
from __future__ import annotations
import warnings
warnings.filterwarnings("ignore")
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import anndata as ad

BASE = Path("/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation")
H5AD = BASE / "RESULTS/data/refseq_plus_evo2_immune_subset_fig5_rbc_excluded.h5ad"
OUT_MARKERS = BASE / "RESULTS/tables/supp_cluster_rescued_gene_contributions.tsv"
OUT_SUMMARY = BASE / "RESULTS/tables/supp_cluster_namespace_summary.tsv"
OUT_FIG     = BASE / "RESULTS/figures/supp_cluster_evo2_fraction.png"
OUT_FIG.parent.mkdir(parents=True, exist_ok=True)

CLUSTER_COL = "leiden_refseq_subset"
TOP_N = 50           # top markers per cluster to classify
MIN_PVAL_ADJ = 0.10  # relaxed for small clusters

# Cluster identity labels (from fig5_cluster_identities.csv)
CLUSTER_LABELS = {
    "0": "Adaptive VLRB+ (large)",
    "1": "Adaptive VLRA+ / mixed",
    "2": "Innate-like / phagocyte",
    "3": "Lymphocyte progenitor",
    "4": "Innate-like (small)",
    "5": "Granulocyte-like",
    "6": "Rare adaptive",
    "7": "Transitional / cycling",
    "8": "Rare innate",
}


def classify_namespace(gene: str) -> str:
    if gene.startswith("Evo2_"):
        return "Evo2"
    if any(x in gene for x in ["VLRA_diversity", "VLRB_diversity", "VLRB"]):
        return "VLR"
    return "RefSeq"


def main() -> None:
    print(f"Loading {H5AD} ...", flush=True)
    adata = ad.read_h5ad(H5AD)
    print(f"  Shape: {adata.shape}", flush=True)

    # ── run Wilcoxon rank-genes per cluster ───────────────────────────────────
    try:
        import scanpy as sc
        sc.tl.rank_genes_groups(
            adata,
            groupby=CLUSTER_COL,
            method="wilcoxon",
            n_genes=TOP_N,
            pts=True,
            key_added="rank_genes_leiden_refseq_subset",
        )
        rgg_key = "rank_genes_leiden_refseq_subset"
        print("  rank_genes_groups done (Wilcoxon).", flush=True)
    except Exception as e:
        print(f"  scanpy unavailable ({e}); using mean-expression fallback.", flush=True)
        rgg_key = None

    clusters = sorted(adata.obs[CLUSTER_COL].unique(), key=lambda x: int(x))

    records = []
    if rgg_key is not None:
        import scanpy as sc
        for cl in clusters:
            grp = str(cl)
            names = adata.uns[rgg_key]["names"][grp]
            scores = adata.uns[rgg_key]["scores"][grp]
            logfc  = adata.uns[rgg_key]["logfoldchanges"][grp]
            pvals  = adata.uns[rgg_key]["pvals_adj"][grp]
            pts_fg = adata.uns[rgg_key].get("pts", {}).get(grp, np.full(len(names), np.nan))
            if hasattr(pts_fg, "__iter__") and not isinstance(pts_fg, np.ndarray):
                pts_fg = np.array(list(pts_fg))
            n_cells = int((adata.obs[CLUSTER_COL] == cl).sum())
            label   = CLUSTER_LABELS.get(grp, f"Cluster {grp}")
            for i, gene in enumerate(names):
                pv = float(pvals[i]) if i < len(pvals) else np.nan
                if pv > MIN_PVAL_ADJ:
                    continue
                lfc = float(logfc[i]) if i < len(logfc) else np.nan
                pt  = float(pts_fg[i]) if i < len(pts_fg) else np.nan
                records.append({
                    "cluster": grp,
                    "cluster_label": label,
                    "n_cells_in_cluster": n_cells,
                    "rank": i + 1,
                    "gene": gene,
                    "namespace": classify_namespace(gene),
                    "wilcoxon_score": float(scores[i]),
                    "log2fc": lfc,
                    "pval_adj": pv,
                    "pct_expressing_in_cluster": pt,
                })
    else:
        # Mean-expression fallback: no statistical test
        import scipy.sparse as sp
        X = adata.X
        if sp.issparse(X):
            X = X.toarray()
        genes = adata.var_names.tolist()
        for cl in clusters:
            grp = str(cl)
            mask = adata.obs[CLUSTER_COL] == cl
            n_cells = int(mask.sum())
            label = CLUSTER_LABELS.get(grp, f"Cluster {grp}")
            mu_in  = X[mask].mean(axis=0)
            mu_out = X[~mask].mean(axis=0)
            lfc    = mu_in - mu_out
            order  = np.argsort(lfc)[::-1][:TOP_N]
            for rank_i, gi in enumerate(order):
                gene = genes[gi]
                records.append({
                    "cluster": grp,
                    "cluster_label": label,
                    "n_cells_in_cluster": n_cells,
                    "rank": rank_i + 1,
                    "gene": gene,
                    "namespace": classify_namespace(gene),
                    "wilcoxon_score": np.nan,
                    "log2fc": float(lfc[gi]),
                    "pval_adj": np.nan,
                    "pct_expressing_in_cluster": float((X[mask, gi] > 0).mean()),
                })

    df = pd.DataFrame(records)
    df.to_csv(OUT_MARKERS, sep="\t", index=False)
    print(f"Saved marker table: {OUT_MARKERS}  ({len(df)} rows)", flush=True)

    # ── namespace summary per cluster ─────────────────────────────────────────
    summary_rows = []
    for cl in clusters:
        grp = str(cl)
        sub = df[df["cluster"] == grp]
        total = len(sub)
        ns_counts = sub["namespace"].value_counts().to_dict()
        n_cells = int((adata.obs[CLUSTER_COL] == cl).sum())
        label = CLUSTER_LABELS.get(grp, f"Cluster {grp}")
        row = {
            "cluster": grp,
            "cluster_label": label,
            "n_cells": n_cells,
            "n_markers_total": total,
            "n_markers_RefSeq": ns_counts.get("RefSeq", 0),
            "n_markers_Evo2": ns_counts.get("Evo2", 0),
            "n_markers_VLR": ns_counts.get("VLR", 0),
            "pct_Evo2": round(100 * ns_counts.get("Evo2", 0) / total, 1) if total else 0.0,
            "pct_VLR": round(100 * ns_counts.get("VLR", 0) / total, 1) if total else 0.0,
            "top5_Evo2_markers": "; ".join(sub[sub["namespace"] == "Evo2"]["gene"].head(5).tolist()),
            "top5_VLR_markers": "; ".join(sub[sub["namespace"] == "VLR"]["gene"].head(5).tolist()),
        }
        summary_rows.append(row)
    summ = pd.DataFrame(summary_rows)
    summ.to_csv(OUT_SUMMARY, sep="\t", index=False)
    print(f"Saved summary table: {OUT_SUMMARY}", flush=True)

    # ── figure: Evo2 fraction per cluster ─────────────────────────────────────
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(9, 4.5))
    xs = np.arange(len(clusters))
    evo2_pct = [summ[summ["cluster"] == str(cl)]["pct_Evo2"].iloc[0] for cl in clusters]
    vlr_pct  = [summ[summ["cluster"] == str(cl)]["pct_VLR"].iloc[0]  for cl in clusters]
    n_cells  = [summ[summ["cluster"] == str(cl)]["n_cells"].iloc[0]  for cl in clusters]

    bars_evo2 = ax.bar(xs, evo2_pct, color="#4878A0", alpha=0.85, label="Evo2-rescued markers")
    bars_vlr  = ax.bar(xs, vlr_pct, bottom=evo2_pct, color="#B05070", alpha=0.85, label="VLR markers")

    ax.set_xticks(xs)
    xlabels = [f"C{cl}\n{CLUSTER_LABELS.get(str(cl),'').split('/')[0].strip()[:16]}\n(n={nc})"
               for cl, nc in zip(clusters, n_cells)]
    ax.set_xticklabels(xlabels, fontsize=7.5)
    ax.set_ylabel("% of top markers from rescued namespace", fontsize=10)
    ax.set_ylim(0, max(max(evo2_pct), 5) * 1.4 + 2)
    ax.set_title(
        "Evo2 + VLR rescued-gene contributions to cluster markers\n"
        "(immune subset, leiden_refseq_subset, Wilcoxon top-50 per cluster)",
        fontsize=10, fontweight="bold"
    )
    ax.legend(fontsize=9, loc="upper right")
    ax.spines[["top", "right"]].set_visible(False)

    # annotate Evo2 pct
    for bar, pct in zip(bars_evo2, evo2_pct):
        if pct > 0:
            ax.text(bar.get_x() + bar.get_width()/2, pct + 0.3, f"{pct:.0f}%",
                    ha="center", va="bottom", fontsize=8, color="#4878A0")

    fig.tight_layout()
    fig.savefig(OUT_FIG, dpi=180, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved figure: {OUT_FIG}", flush=True)

    # ── print summary to stdout ────────────────────────────────────────────────
    print("\n=== Namespace summary by cluster ===")
    print(summ[["cluster", "cluster_label", "n_cells", "n_markers_total",
                "n_markers_Evo2", "pct_Evo2", "n_markers_VLR", "pct_VLR"]].to_string(index=False))

    # Overall rescued fraction across all clusters
    total_markers = df["namespace"].value_counts()
    print("\n=== Overall marker namespace breakdown ===")
    print(total_markers)


if __name__ == "__main__":
    main()
