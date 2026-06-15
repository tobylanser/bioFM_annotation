#!/usr/bin/env python3
"""
D2 — scRNA ablation: four-arm Harmony+Leiden comparison.

Tests whether including Evo2 genes changes cluster structure relative to
the RefSeq-only baseline, with a permuted-expression null to distinguish
Evo2-specific signal from feature-count artifact.

Arms:
  refseq_only:         16,140 genes  (no Evo2)
  refseq_null_permuted: 16,483 genes (RefSeq + 343 Evo2 genes with expression
                                      permuted across cells — exact A1 analog)
                        ← null: same genes, same marginal distributions, cell structure
                           destroyed. If this also splits clusters, the gain is a
                           feature-count or marginal-distribution artifact.
  refseq_evo2_floored: 16,483 genes  (RefSeq + 343 Evo2 genes with >=100 aa protein)
  refseq_evo2_full:    16,886 genes  (RefSeq + all 746 Evo2 genes)

Null logic (scRNA analog of A1 shuffled control):
  For each Evo2 gene, expression values are permuted across all cells (row shuffle).
  This preserves the gene-level mean, variance, and dropout rate — only the
  cell-type-specific covariance is destroyed. A non-HVG null is too weak: low-variance
  genes can never move a kNN-graph partition regardless, so real Evo2 genes beat it
  automatically without demonstrating signal specificity.

Positive-result criterion:
  Cluster count change alone is necessary but not sufficient. For a result to mean
  "Evo2 revealed new cell types," new clusters must carry Evo2 marker genes. The
  marker_gene_check() function checks this for every new cluster in evo2_floored
  vs. refseq_only. "evo2_driven" = Evo2 gene in top N_MARKER_STRICT markers.

For each arm: HVG(3000) -> PCA(50) -> Harmony(Batch) -> Leiden(r0.5/0.8/1.0).

Output:
  RESULTS/data/d2_ablation/d2_{arm}_harmony.h5ad
  RESULTS/tables/d2_ablation_cluster_comparison.tsv
  RESULTS/tables/d2_ablation_markers.tsv    — top markers for each cluster
  RESULTS/tables/d2_ablation_summary.txt
"""

import warnings
import random
from pathlib import Path
import numpy as np
import pandas as pd
import scanpy as sc
import harmonypy

warnings.filterwarnings("ignore")

SEED = 42
random.seed(SEED)
np.random.seed(SEED)

BASE      = Path("/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation")
H5AD_IN   = Path("/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/integration_refseq_evo2/RefSeq_Plus_Evo2_integrated.h5ad")
ORF_TABLE = BASE / "RESULTS/tables/evo2_orf_quality_metrics.tsv"
OUT_DIR   = BASE / "RESULTS/data/d2_ablation"
OUT_CMP   = BASE / "RESULTS/tables/d2_ablation_cluster_comparison.tsv"
OUT_MRK   = BASE / "RESULTS/tables/d2_ablation_markers.tsv"
OUT_SUM   = BASE / "RESULTS/tables/d2_ablation_summary.txt"

RESOLUTIONS    = [0.5, 0.8, 1.0]
DEFAULT_RES    = 0.8
N_HVG          = 3000
N_PCA          = 50
N_NEIGHBORS    = 15
HARMONY_NCLUST = 30
N_MARKER_GENES  = 20
N_MARKER_STRICT = 5   # Evo2 gene must appear in top-N to count as "evo2_driven"


def run_arm(adata_raw: sc.AnnData, label: str, out_h5ad: Path) -> pd.DataFrame:
    """Run Harmony+Leiden on a gene-subsetted h5ad; return per-resolution cluster counts."""
    print(f"\n{'='*60}")
    print(f"ARM: {label}  ({adata_raw.n_obs} cells x {adata_raw.n_vars} genes)")
    print('='*60)

    if out_h5ad.exists():
        print(f"  Already exists, loading: {out_h5ad}")
        adata = sc.read_h5ad(out_h5ad)
    else:
        adata = adata_raw.copy()
        sc.pp.filter_cells(adata, min_genes=200)
        sc.pp.filter_genes(adata, min_cells=3)
        print(f"  After QC: {adata.n_obs} cells, {adata.n_vars} genes")

        sc.pp.highly_variable_genes(adata, n_top_genes=N_HVG, batch_key="Batch")
        adata_hvg = adata[:, adata.var["highly_variable"]].copy()
        print(f"  HVGs: {adata_hvg.n_vars}")

        sc.tl.pca(adata_hvg, n_comps=N_PCA)

        print("  Running Harmony ...")
        ho = harmonypy.run_harmony(
            adata_hvg.obsm["X_pca"], adata_hvg.obs, vars_use=["Batch"],
            max_iter_harmony=20, max_iter_kmeans=30,
            theta=[2.0], lamb=[1.0], sigma=0.1, nclust=HARMONY_NCLUST,
        )
        Z = np.asarray(ho.Z_corr)
        if Z.shape[0] != adata_hvg.n_obs:
            Z = Z.T
        assert Z.shape == (adata_hvg.n_obs, N_PCA), f"Harmony shape mismatch: {Z.shape}"
        adata_hvg.obsm["X_pca_harmony"] = Z

        sc.pp.neighbors(adata_hvg, use_rep="X_pca_harmony", n_neighbors=N_NEIGHBORS)
        sc.tl.umap(adata_hvg, min_dist=0.1)

        for res in RESOLUTIONS:
            sc.tl.leiden(adata_hvg, resolution=res, key_added=f"leiden_r{res}")
            n_clusters = adata_hvg.obs[f"leiden_r{res}"].nunique()
            print(f"  Leiden r={res}: {n_clusters} clusters")

        adata.obsm["X_umap"]        = adata_hvg.obsm["X_umap"]
        adata.obsm["X_pca_harmony"] = adata_hvg.obsm["X_pca_harmony"]
        for res in RESOLUTIONS:
            adata.obs[f"leiden_r{res}"] = adata_hvg.obs[f"leiden_r{res}"].values
        adata.obs["leiden"] = adata.obs[f"leiden_r{DEFAULT_RES}"]

        out_h5ad.parent.mkdir(parents=True, exist_ok=True)
        adata.write(out_h5ad)
        print(f"  Written: {out_h5ad}")

    rows = []
    for res in RESOLUTIONS:
        key = f"leiden_r{res}"
        if key in adata.obs.columns:
            rows.append({"arm": label, "resolution": res,
                         "n_clusters": int(adata.obs[key].nunique()),
                         "n_cells": int(adata.n_obs)})
    return pd.DataFrame(rows)


def marker_gene_check(adata_ref: sc.AnnData, adata_test: sc.AnnData,
                      test_genes: list[str], test_label: str) -> pd.DataFrame:
    """
    For clusters that exist in adata_test but not adata_ref (at DEFAULT_RES),
    check whether any of test_genes appear among top markers.

    Returns a DataFrame with columns: cluster, n_cells, top_test_gene_markers,
    n_test_gene_markers, verdict (evo2_driven | artifact | unchanged).
    """
    res_key = f"leiden_r{DEFAULT_RES}"
    ref_clusters  = set(adata_ref.obs[res_key].unique())  if res_key in adata_ref.obs.columns  else set()
    test_clusters = set(adata_test.obs[res_key].unique()) if res_key in adata_test.obs.columns else set()
    new_clusters  = test_clusters - ref_clusters

    if not new_clusters:
        print(f"  No new clusters in {test_label} vs refseq_only at r={DEFAULT_RES}")
        return pd.DataFrame()

    print(f"  New clusters in {test_label}: {sorted(new_clusters)}")

    # Compute marker genes for the test arm
    adata_test_copy = adata_test.copy()
    sc.tl.rank_genes_groups(adata_test_copy, groupby=res_key, method="wilcoxon",
                            n_genes=N_MARKER_GENES)

    test_gene_set = set(test_genes)
    rows = []
    for cl in sorted(new_clusters):
        n_cells = int((adata_test.obs[res_key] == cl).sum())
        try:
            top_genes = list(adata_test_copy.uns["rank_genes_groups"]["names"][cl])
        except (KeyError, TypeError):
            top_genes = []
        top_strict = top_genes[:N_MARKER_STRICT]
        evo2_markers = [g for g in top_strict if g in test_gene_set]
        verdict = "evo2_driven" if evo2_markers else "no_test_gene_marker"
        rows.append({
            "arm":                 test_label,
            "cluster":             cl,
            "n_cells":             n_cells,
            "top_markers":         ",".join(top_genes[:10]),
            "test_gene_markers":   ",".join(evo2_markers),
            "n_test_gene_markers": len(evo2_markers),
            "verdict":             verdict,
        })
        print(f"    Cluster {cl} ({n_cells} cells): {verdict}  "
              f"evo2_markers={evo2_markers[:5]}")

    return pd.DataFrame(rows)


def build_permuted_null(adata: sc.AnnData, evo2_genes: list[str]) -> sc.AnnData:
    """
    Build a null AnnData where each Evo2 gene's expression is permuted across cells.

    Permutes within each gene (row shuffle), preserving mean, variance, and dropout
    rate per gene but destroying all cell-type-specific covariance. This is the
    exact scRNA analog of A1's shuffled-sequence null: same marginals, structure
    removed.

    The permuted genes are added to the non-Evo2 RefSeq subset under the same
    gene names (e.g., Evo2_G12345 -> Evo2_G12345_permuted so they don't collide
    with real Evo2 genes, but are treated as the same count in HVG selection).
    """
    import scipy.sparse as sp
    rng = np.random.default_rng(SEED)

    # Start from the full h5ad and extract only refseq genes
    all_genes = list(adata.var_names)
    refseq_genes = [g for g in all_genes if not g.startswith("Evo2_G")]
    evo2_in_adata = [g for g in evo2_genes if g in set(all_genes)]

    if not evo2_in_adata:
        print("  WARNING: no Evo2 genes found in h5ad for permutation null")
        return adata[:, refseq_genes].copy()

    # Build permuted expression matrix for Evo2 genes
    adata_refseq = adata[:, refseq_genes].copy()
    adata_evo2   = adata[:, evo2_in_adata].copy()

    X_evo2 = adata_evo2.X
    if sp.issparse(X_evo2):
        X_evo2 = X_evo2.toarray()
    X_permuted = X_evo2.copy()
    for j in range(X_evo2.shape[1]):
        perm = rng.permutation(X_evo2.shape[0])
        X_permuted[:, j] = X_evo2[perm, j]

    # Build a concatenated AnnData: refseq genes + permuted Evo2 genes
    X_combined = np.hstack([
        adata_refseq.X.toarray() if sp.issparse(adata_refseq.X) else adata_refseq.X,
        X_permuted,
    ])
    permuted_names = [f"{g}_perm" for g in evo2_in_adata]
    combined_names = refseq_genes + permuted_names
    adata_null = sc.AnnData(
        X=sp.csr_matrix(X_combined),
        obs=adata_refseq.obs.copy(),
        var=pd.DataFrame(index=combined_names),
    )
    print(f"  Permuted null: {len(evo2_in_adata)} Evo2 genes expression-permuted across "
          f"{adata.n_obs} cells (seed={SEED})")
    return adata_null


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    print("Loading full integrated h5ad ...")
    adata_full = sc.read_h5ad(H5AD_IN)
    print(f"  {adata_full.shape}")

    all_genes    = list(adata_full.var_names)
    evo2_all     = [g for g in all_genes if g.startswith("Evo2_G")]
    refseq_genes = [g for g in all_genes if not g.startswith("Evo2_G")]
    print(f"  RefSeq genes: {len(refseq_genes)}")
    print(f"  Evo2 genes (all): {len(evo2_all)}")

    # Identify >=100 aa Evo2 genes: Evo2_G{N} <-> Evo2_T{N}
    orf = pd.read_csv(ORF_TABLE, sep="\t")
    floor_protein_ids = set(orf[orf["length_aa"] >= 100]["gene_id"])
    evo2_floored = [g for g in evo2_all if g.replace("Evo2_G", "Evo2_T") in floor_protein_ids]
    print(f"  Evo2 genes >=100 aa: {len(evo2_floored)}/{len(evo2_all)}")

    comparison_rows = []
    marker_rows = []

    # ── Arm 1: RefSeq only ──────────────────────────────────────────────────────
    adata_arm1 = adata_full[:, refseq_genes].copy()
    rows = run_arm(adata_arm1, "refseq_only", OUT_DIR / "d2_refseq_only_harmony.h5ad")
    comparison_rows.append(rows)
    adata_ref = sc.read_h5ad(OUT_DIR / "d2_refseq_only_harmony.h5ad")

    # ── Arm 2: Permuted-expression null (exact A1 shuffled analog) ──────────────
    # Evo2 genes expression permuted across cells: same marginals, covariance destroyed.
    # If this arm also produces new clusters, the gain is feature-count / marginal artifact.
    adata_arm2 = build_permuted_null(adata_full, evo2_floored)
    perm_gene_names = [f"{g}_perm" for g in evo2_floored if g in set(adata_full.var_names)]
    rows = run_arm(adata_arm2, "refseq_null_permuted", OUT_DIR / "d2_refseq_null_harmony.h5ad")
    comparison_rows.append(rows)
    adata_null = sc.read_h5ad(OUT_DIR / "d2_refseq_null_harmony.h5ad")
    mrk = marker_gene_check(adata_ref, adata_null, perm_gene_names, "refseq_null_permuted")
    if len(mrk):
        marker_rows.append(mrk)

    # ── Arm 3: RefSeq + Evo2 floored (>=100 aa) ────────────────────────────────
    arm3_genes = refseq_genes + evo2_floored
    adata_arm3 = adata_full[:, arm3_genes].copy()
    rows = run_arm(adata_arm3, "refseq_evo2_floored", OUT_DIR / "d2_refseq_evo2_floored_harmony.h5ad")
    comparison_rows.append(rows)
    adata_floored = sc.read_h5ad(OUT_DIR / "d2_refseq_evo2_floored_harmony.h5ad")
    mrk = marker_gene_check(adata_ref, adata_floored, evo2_floored, "refseq_evo2_floored")
    if len(mrk):
        marker_rows.append(mrk)

    # ── Arm 4: Full (RefSeq + all Evo2) ────────────────────────────────────────
    rows = run_arm(adata_full, "refseq_evo2_full", OUT_DIR / "d2_refseq_evo2_full_harmony.h5ad")
    comparison_rows.append(rows)
    adata_full_loaded = sc.read_h5ad(OUT_DIR / "d2_refseq_evo2_full_harmony.h5ad")
    mrk = marker_gene_check(adata_ref, adata_full_loaded, evo2_all, "refseq_evo2_full")
    if len(mrk):
        marker_rows.append(mrk)

    # ── Write outputs ────────────────────────────────────────────────────────────
    cmp_df = pd.concat(comparison_rows, ignore_index=True)
    cmp_df.to_csv(OUT_CMP, sep="\t", index=False)
    print(f"\nCluster comparison written: {OUT_CMP}")

    if marker_rows:
        mrk_df = pd.concat(marker_rows, ignore_index=True)
        mrk_df.to_csv(OUT_MRK, sep="\t", index=False)
        print(f"Marker gene check written: {OUT_MRK}")

    # ── Summary ──────────────────────────────────────────────────────────────────
    arm_order = ["refseq_only", "refseq_null_permuted", "refseq_evo2_floored", "refseq_evo2_full"]
    lines = [
        "D2 scRNA ablation — four-arm cluster comparison",
        "=" * 60,
        f"Input: {H5AD_IN.name}  ({adata_full.n_obs} cells)",
        f"RefSeq genes: {len(refseq_genes)} | Evo2 all: {len(evo2_all)} | "
        f"Evo2 >=100 aa: {len(evo2_floored)}",
        f"Null: expression-permuted Evo2 genes (within-gene, across-cell shuffle, seed={SEED})",
        "",
        "Leiden cluster counts by arm and resolution:",
    ]
    pivot = cmp_df.pivot(index="arm", columns="resolution", values="n_clusters")
    for arm in arm_order:
        if arm in pivot.index:
            row = pivot.loc[arm]
            lines.append(f"  {arm:30s}  "
                         + "  ".join(f"r{r}={int(row[r])}" for r in RESOLUTIONS if r in row.index))
    lines += [
        "",
        "Decision logic:",
        "  null_permuted splits clusters:  marginal/feature-count artifact — Evo2 effect not signal",
        "  null_permuted stable, Evo2 splits: Evo2-specific — check marker gene verdicts below",
        "  Evo2 splits but no Evo2 markers in top-5: cluster gain may be indirect",
        f"  evo2_driven threshold: Evo2 gene in top {N_MARKER_STRICT} markers (wilcoxon)",
        "",
    ]
    if marker_rows:
        mrk_df = pd.concat(marker_rows, ignore_index=True)
        lines.append("New-cluster marker verdicts:")
        for _, r in mrk_df.iterrows():
            lines.append(f"  {r['arm']:30s} cluster={r['cluster']:>3}  "
                         f"n_cells={r['n_cells']:>4}  verdict={r['verdict']}")
    summary = "\n".join(lines)
    print("\n" + summary)
    OUT_SUM.write_text(summary + "\n")
    print(f"Summary written: {OUT_SUM}")


if __name__ == "__main__":
    main()
