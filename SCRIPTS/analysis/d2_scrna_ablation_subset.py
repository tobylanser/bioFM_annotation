#!/usr/bin/env python3
"""
D2 subset re-run — four-arm Harmony+Leiden comparison on the 2,377-cell curated subset.

This script reproduces the paper's Figure 5 scRNA baseline (leiden_refseq_subset=9 vs
leiden=7) under a controlled, matched-resolution pipeline.  The paper's original counts
came from separate runs stored in different leiden columns; this run uses a single pipeline
across all four arms at a common resolution sweep, so 9→7 consolidation can only be
attributed to Evo2 content, not to a resolution mismatch.

Input: refseq_plus_evo2_immune_subset_harmony.h5ad  (2,377 cells, WL-1/WL-2)
  This is the h5ad that produced the paper's figure.  X is already log-normalised
  (float32, range 0–8).  No re-normalisation is applied.

Arms:
  refseq_only:         13,252 non-Evo2 genes
  refseq_null_permuted: 13,252 + 273 Evo2 genes expression-permuted across cells
  refseq_evo2_floored: 13,252 + 130 Evo2_G genes where Evo2_G{N}->Evo2_T{N} is >=100 aa
                       (G->T numbering coincides for 50.2% of the 273 subset Evo2 genes;
                        floored arm is approximate — see caveat below)
  refseq_evo2_full:    13,252 + 273 Evo2 genes (all expressed in this subset)

Floored arm caveat:
  The subset uses Evo2_G* IDs (GTF-based annotation) while the ORF quality table uses
  Evo2_T* IDs.  A simple G->T substitution matches 137/273 (50.2%); of these, 130 have
  protein length >=100 aa.  The floored arm therefore includes only those 130 genes.
  Treat it as indicative, not definitive.

Null design:
  The permuted null permutes ALL 273 Evo2 genes (evo2_all), matching the full arm.
  This gives the strongest null — if even full permutation consolidates, the 9→7 is HVG
  dilution rather than Evo2 program.  On the full 35k-cell dataset, the null lost 2
  clusters (12->10) while the full arm gained 1 (12->13) — dilution was already visible.

Resolution sweep:
  [0.5, 0.7, 0.8, 0.9, 1.0, 1.2] — wider than the standard set to bracket the range
  where the paper's 7 (leiden column, r~0.7) and 9 (leiden_refseq_subset) appear.
  Read consolidation only at matched resolution across all four arms.

Decision logic — CONSOLIDATION direction:
  null consolidates as much as Evo2 full: dilution artifact (HVG count increase)
  null stable, Evo2 full consolidates: Evo2 program (covariance change)
  Neither consolidates: counts are robust (the headline may be resolution-driven)

Outputs:
  RESULTS/data/d2_ablation_subset/d2_subset_{arm}_harmony.h5ad
  RESULTS/tables/d2_subset_cluster_comparison.tsv
  RESULTS/tables/d2_subset_markers.tsv
  RESULTS/tables/d2_subset_summary.txt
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
H5AD_IN   = BASE / "RESULTS/data/refseq_plus_evo2_immune_subset_harmony.h5ad"
ORF_TABLE = BASE / "RESULTS/tables/evo2_orf_quality_metrics.tsv"
OUT_DIR   = BASE / "RESULTS/data/d2_ablation_subset"
OUT_CMP   = BASE / "RESULTS/tables/d2_subset_cluster_comparison.tsv"
OUT_MRK   = BASE / "RESULTS/tables/d2_subset_markers.tsv"
OUT_SUM   = BASE / "RESULTS/tables/d2_subset_summary.txt"

EVO2_GENE_PREFIX = "Evo2_G"
EVO2_T_PREFIX    = "Evo2_T"

RESOLUTIONS    = [0.5, 0.7, 0.8, 0.9, 1.0, 1.2]
DEFAULT_RES    = 0.8
N_HVG          = 3000
N_PCA          = 50
N_NEIGHBORS    = 15
HARMONY_NCLUST = 30
N_MARKER_GENES  = 20
N_MARKER_STRICT = 5


def run_arm(adata_raw: sc.AnnData, label: str, out_h5ad: Path) -> tuple:
    """Return (cluster_count_df, processed_adata)."""
    print(f"\n{'='*60}")
    print(f"ARM: {label}  ({adata_raw.n_obs} cells x {adata_raw.n_vars} genes)")
    print('='*60)

    adata = None
    if out_h5ad.exists():
        adata_cached = sc.read_h5ad(out_h5ad)
        missing = [f"leiden_r{r}" for r in RESOLUTIONS
                   if f"leiden_r{r}" not in adata_cached.obs.columns]
        if missing:
            print(f"  Cached h5ad missing leiden columns {missing}; re-running arm")
        else:
            print(f"  Already exists (complete), loading: {out_h5ad}")
            adata = adata_cached

    if adata is None:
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
    return pd.DataFrame(rows), adata


def marker_gene_check(adata_ref: sc.AnnData, adata_test: sc.AnnData,
                      test_genes: list[str], test_label: str) -> pd.DataFrame:
    res_key = f"leiden_r{DEFAULT_RES}"
    ref_clusters  = set(adata_ref.obs[res_key].unique())  if res_key in adata_ref.obs.columns  else set()
    test_clusters = set(adata_test.obs[res_key].unique()) if res_key in adata_test.obs.columns else set()
    new_clusters  = test_clusters - ref_clusters

    if not new_clusters:
        print(f"  No new clusters in {test_label} vs refseq_only at r={DEFAULT_RES}")
        return pd.DataFrame()

    print(f"  New clusters in {test_label}: {sorted(new_clusters)}")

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
    """Permute all Evo2 gene expression across cells — destroys covariance, preserves marginals."""
    import scipy.sparse as sp
    rng = np.random.default_rng(SEED)

    all_genes = list(adata.var_names)
    refseq_genes = [g for g in all_genes if not g.startswith(EVO2_GENE_PREFIX)]
    evo2_in_adata = [g for g in evo2_genes if g in set(all_genes)]

    if not evo2_in_adata:
        print("  WARNING: no Evo2 genes found in h5ad for permutation null")
        return adata[:, refseq_genes].copy()

    adata_refseq = adata[:, refseq_genes].copy()
    adata_evo2   = adata[:, evo2_in_adata].copy()

    X_evo2 = adata_evo2.X
    if sp.issparse(X_evo2):
        X_evo2 = X_evo2.toarray()
    X_permuted = X_evo2.copy()
    for j in range(X_evo2.shape[1]):
        perm = rng.permutation(X_evo2.shape[0])
        X_permuted[:, j] = X_evo2[perm, j]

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

    print("Loading subset h5ad ...")
    adata_full = sc.read_h5ad(H5AD_IN)
    print(f"  {adata_full.shape}  (X is log-normalised float32; no re-normalisation applied)")

    all_genes    = list(adata_full.var_names)
    evo2_all     = [g for g in all_genes if g.startswith(EVO2_GENE_PREFIX)]
    refseq_genes = [g for g in all_genes if not g.startswith(EVO2_GENE_PREFIX)]
    print(f"  RefSeq genes: {len(refseq_genes)}")
    print(f"  Evo2 genes (all): {len(evo2_all)}")

    # Floored arm: G->T numbering substitution, ~50% coverage
    orf = pd.read_csv(ORF_TABLE, sep="\t")
    for _col in ("gene_id", "length_aa"):
        assert _col in orf.columns, (
            f"ORF table missing expected column '{_col}'; found: {list(orf.columns)}"
        )
    floor_protein_ids = set(orf[orf["length_aa"] >= 100]["gene_id"])
    evo2_floored = [g for g in evo2_all if g.replace(EVO2_GENE_PREFIX, EVO2_T_PREFIX) in floor_protein_ids]
    print(f"  Evo2 genes >=100 aa (G->T matched): {len(evo2_floored)}/{len(evo2_all)} "
          f"({100*len(evo2_floored)/len(evo2_all) if evo2_all else 0:.1f}%)")
    print(f"  NOTE: floored arm uses G->T ID substitution; ~50% coverage. Treat as indicative.")

    comparison_rows = []
    marker_rows = []

    # ── Arm 1: RefSeq only ──────────────────────────────────────────────────────
    adata_arm1 = adata_full[:, refseq_genes].copy()
    rows, adata_ref = run_arm(adata_arm1, "refseq_only", OUT_DIR / "d2_subset_refseq_only_harmony.h5ad")
    comparison_rows.append(rows)

    # ── Arm 2: Permuted null — ALL 273 Evo2 genes permuted ─────────────────────
    # Permutes evo2_all (not evo2_floored) to match the full arm.
    # Reasoning: the main comparison is refseq_only vs evo2_full; the null should
    # match the full arm's gene count so any dilution effect is apples-to-apples.
    adata_arm2 = build_permuted_null(adata_full, evo2_all)
    perm_gene_names = [f"{g}_perm" for g in evo2_all if g in set(adata_full.var_names)]
    rows, adata_null = run_arm(adata_arm2, "refseq_null_permuted", OUT_DIR / "d2_subset_refseq_null_harmony.h5ad")
    comparison_rows.append(rows)
    mrk = marker_gene_check(adata_ref, adata_null, perm_gene_names, "refseq_null_permuted")
    if len(mrk):
        marker_rows.append(mrk)

    # ── Arm 3: RefSeq + Evo2 floored (G->T >=100 aa, ~50% coverage) ───────────
    arm3_genes = refseq_genes + evo2_floored
    adata_arm3 = adata_full[:, arm3_genes].copy()
    rows, adata_floored = run_arm(adata_arm3, "refseq_evo2_floored", OUT_DIR / "d2_subset_refseq_evo2_floored_harmony.h5ad")
    comparison_rows.append(rows)
    mrk = marker_gene_check(adata_ref, adata_floored, evo2_floored, "refseq_evo2_floored")
    if len(mrk):
        marker_rows.append(mrk)

    # ── Arm 4: Full (RefSeq + all 273 Evo2) ────────────────────────────────────
    rows, adata_full_loaded = run_arm(adata_full, "refseq_evo2_full", OUT_DIR / "d2_subset_refseq_evo2_full_harmony.h5ad")
    comparison_rows.append(rows)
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
        "D2 scRNA ablation — subset re-run (2,377 cells, matched-resolution)",
        "=" * 60,
        f"Input: {H5AD_IN.name}  ({adata_full.n_obs} cells)",
        f"RefSeq genes: {len(refseq_genes)} | Evo2 all: {len(evo2_all)} | "
        f"Evo2 G->T floored: {len(evo2_floored)} ({100*len(evo2_floored)/len(evo2_all) if evo2_all else 0:.1f}%)",
        f"Null: expression-permuted ALL {len(evo2_all)} Evo2 genes (within-gene, across-cell shuffle, seed={SEED})",
        "",
        "Paper baseline (pre-existing leiden columns in this h5ad, separate runs):",
        "  leiden_refseq_subset = 9  (RefSeq-only, resolution unknown)",
        "  leiden               = 7  (RefSeq+Evo2 union, r~0.7)",
        "  Direction: Evo2 CONSOLIDATES (9->7), not fragments.",
        "",
        "Controlled pipeline results (this run, matched resolution):",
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
        "Decision logic — CONSOLIDATION direction (fewer clusters = signal candidate):",
        "  null_permuted consolidates as much as evo2_full:",
        "    -> HVG dilution artifact (adding genes changes HVG pool regardless of content)",
        "  null_permuted stable, evo2_full consolidates:",
        "    -> Evo2-specific covariance change; check marker gene verdicts for new clusters",
        "  Neither arm consolidates vs refseq_only:",
        "    -> Paper headline (9->7) was resolution-driven, not gene-content-driven",
        f"  evo2_driven threshold: Evo2 gene in top {N_MARKER_STRICT} markers (wilcoxon)",
        "",
        "Preview from full 35k-cell run (d2_scrna_ablation.py, different input h5ad):",
        "  refseq_only r=1.0: 12 | null_permuted r=1.0: 10 | evo2_full r=1.0: 13",
        "  Null lost 2 clusters (12->10): HVG dilution was already visible on full dataset.",
        "",
    ]
    if marker_rows:
        mrk_df_out = pd.concat(marker_rows, ignore_index=True)
        lines.append("New-cluster marker verdicts (at DEFAULT_RES={})".format(DEFAULT_RES))
        for _, r in mrk_df_out.iterrows():
            lines.append(f"  {r['arm']:30s} cluster={r['cluster']:>3}  "
                         f"n_cells={r['n_cells']:>4}  verdict={r['verdict']}")
    summary = "\n".join(lines)
    print("\n" + summary)
    OUT_SUM.write_text(summary + "\n")
    print(f"Summary written: {OUT_SUM}")


if __name__ == "__main__":
    main()
