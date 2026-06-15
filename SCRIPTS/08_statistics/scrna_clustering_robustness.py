#!/usr/bin/env python3
"""
Statistical-rigor evidence for the Fig. 5 immune-subset clustering.

Produces a supplementary panel showing that the biological conclusions are not
artifacts of the dimensionality / resolution choices:
  (A) PCA variance scree with the geometric elbow marked (justifies PC selection).
  (B) Leiden cluster count vs resolution across PC counts (shows count drifts but
      stays in a narrow band), with a check that the T-like, B-like, and
      iron-handling states are recovered in EVERY (PC, resolution) combination.

Output: RESULTS/figures/scrna_benchmarking/clustering_robustness.png
        RESULTS/tables/scrna_clustering_robustness.csv
"""
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import scanpy as sc

warnings.filterwarnings("ignore")

BASE = Path("/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation")
H5AD = BASE / "RESULTS/data/refseq_plus_evo2_immune_subset_fig5_rbc_excluded.h5ad"
OUT_PNG = BASE / "RESULTS/figures/scrna_benchmarking/clustering_robustness.png"
OUT_CSV = BASE / "RESULTS/tables/scrna_clustering_robustness.csv"
OUT_PNG.parent.mkdir(parents=True, exist_ok=True)

PC_GRID = [10, 15, 20, 30, 50]
RES_GRID = [0.5, 0.8, 1.0]


def expr(a, g):
    x = a[:, g].X
    return np.asarray(x.todense()).ravel() if hasattr(x, "todense") else np.asarray(x).ravel()


def geom_elbow(vr):
    n = len(vr); x = np.arange(n); y = np.asarray(vr)
    x1, y1, x2, y2 = 0, y[0], n - 1, y[-1]
    d = np.abs((y2 - y1) * x - (x2 - x1) * y + x2 * y1 - y2 * x1) / np.hypot(y2 - y1, x2 - x1)
    return int(np.argmax(d)) + 1


def main():
    a = sc.read_h5ad(H5AD)
    rep = "X_pca_harmony" if "X_pca_harmony" in a.obsm else "X_pca"

    # scree from a fresh HVG->PCA (matches the analysis pipeline)
    sc.pp.highly_variable_genes(a, n_top_genes=3000, batch_key="Batch")
    ah = a[:, a.var["highly_variable"]].copy()
    sc.tl.pca(ah, n_comps=50)
    vr = ah.uns["pca"]["variance_ratio"]
    elbow = geom_elbow(vr)

    # markers for state recovery (independent of clustering)
    vlra = expr(a, "VLRA_diversity")
    vlrb = np.maximum(expr(a, "VLRB_diversity"), expr(a, "VLRB"))
    iron = expr(a, "FTH1") + expr(a, "MIF")

    rows = []
    for npc in PC_GRID:
        sc.pp.neighbors(a, use_rep=rep, n_pcs=npc, n_neighbors=15)
        for res in RES_GRID:
            sc.tl.leiden(a, resolution=res, key_added="_t", random_state=0)
            cl = a.obs["_t"].astype(str)
            t_ok = max((vlra[(cl == c).values] > 0).mean() for c in cl.unique()) > 0.5
            b_ok = max((vlrb[(cl == c).values] > 0).mean() for c in cl.unique()) > 0.5
            ivals = {c: iron[(cl == c).values].mean() for c in cl.unique()}
            fe_ok = (max(ivals.values()) - np.median(list(ivals.values()))) > 0.5
            rows.append({"n_pcs": npc, "resolution": res, "n_clusters": cl.nunique(),
                         "T_recovered": t_ok, "B_recovered": b_ok, "iron_recovered": fe_ok})
    df = pd.DataFrame(rows)
    df.to_csv(OUT_CSV, index=False)
    all_recovered = bool((df[["T_recovered", "B_recovered", "iron_recovered"]].all(axis=1)).all())

    # ---- figure ----
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6))
    ax = axes[0]
    ax.plot(np.arange(1, len(vr) + 1), vr, "o-", ms=3, color="#5B7C99")
    ax.axvline(elbow, color="#B57281", ls="--", lw=1.5, label=f"geometric elbow = {elbow} PCs")
    ax.set_xlabel("Principal component"); ax.set_ylabel("Variance ratio")
    ax.set_title("(A) PCA variance scree (immune subset)", fontweight="bold", loc="left")
    ax.legend(frameon=False, fontsize=9)

    ax = axes[1]
    for npc in PC_GRID:
        sub = df[df["n_pcs"] == npc]
        ax.plot(sub["resolution"], sub["n_clusters"], "o-", ms=4, label=f"{npc} PCs")
    ax.set_xlabel("Leiden resolution"); ax.set_ylabel("Number of clusters")
    rec = "all (PC, res) recover T-/B-like + iron states" if all_recovered else "SOME combos miss a state"
    ax.set_title(f"(B) Cluster count vs resolution\n{rec}", fontweight="bold", loc="left", fontsize=11)
    ax.legend(frameon=False, fontsize=8, title="PCs", ncol=2)
    fig.tight_layout()
    fig.savefig(OUT_PNG, dpi=300, bbox_inches="tight")
    plt.close(fig)

    print(f"scree elbow = {elbow} PCs; cum var @elbow = {np.cumsum(vr)[elbow-1]*100:.1f}%")
    print(f"cluster-count range across grid: {df['n_clusters'].min()}-{df['n_clusters'].max()}")
    print(f"T/B/iron states recovered in ALL {len(df)} (PC,resolution) combinations: {all_recovered}")
    print(f"[OK] wrote {OUT_PNG}\n[OK] wrote {OUT_CSV}")


if __name__ == "__main__":
    main()
