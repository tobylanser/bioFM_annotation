#!/usr/bin/env python3
"""
Doublet / ambient-RNA QC for the RefSeq+Evo2+VLR immune subset (Fig. 5 clustering).

Replaces the old union/Ensembl 4-cluster QC. Runs on the Harmony-integrated immune
subset actually shown in Fig. 5, grouped by the four annotated cell states, and uses
the directly measured VLR genes. Tests whether the iron-associated VLR-linked state
is a technical artifact (doublets / ambient) or a coherent co-expression state:

  1. UMI / gene-count per state; doublet ratio vs the lineage counterpart (~2x if doublets)
  2. Iron-marker (FTH1) distribution: uniform (ambient) vs state-enriched (genuine)
  3. Per-cell co-expression of the lineage VLR marker with iron/stress markers within
     the iron-associated state (doublets tend to anti-correlate / segregate)

Uses raw-derived obs QC metrics (total_counts, n_genes_by_counts) and log-normalized
marker expression. Scrublet is omitted: the subset h5ad carries no raw-count layer,
and the UMI-ratio + co-expression tests are the substantive doublet evidence here.
"""
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
import scanpy as sc

warnings.filterwarnings("ignore")

BASE = Path("/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation")
H5AD = BASE / "RESULTS/data/refseq_plus_evo2_immune_subset_fig5_rbc_excluded.h5ad"
OUT_PNG = BASE / "RESULTS/figures/scrna_benchmarking/doublet_ambient_qc.png"
OUT_PNG.parent.mkdir(parents=True, exist_ok=True)

STATE = {"0": "B-like", "1": "T-like", "2": "T-like", "3": "T-like",
         "4": "Oxidative iron-handling", "5": "Iron-associated VLR-linked", "6": "T-like"}
STATE_ORDER = ["T-like", "B-like", "Oxidative iron-handling", "Iron-associated VLR-linked"]
STATE_COLORS = {"T-like": "#5B7C99", "B-like": "#B57281",
                "Oxidative iron-handling": "#A57C5B", "Iron-associated VLR-linked": "#8C6B58"}
# iron state -> its adaptive lineage counterpart (doublet null compares against this)
COUNTERPART = {"Oxidative iron-handling": "T-like", "Iron-associated VLR-linked": "B-like"}


def expr(a, g):
    x = a[:, g].X
    return np.asarray(x.todense()).ravel() if hasattr(x, "todense") else np.asarray(x).ravel()


def main():
    a = sc.read_h5ad(H5AD)
    a.obs["state"] = a.obs["leiden"].astype(str).map(STATE)
    a.obs["umi_per_gene"] = a.obs["total_counts"] / np.maximum(a.obs["n_genes_by_counts"], 1)
    states = [s for s in STATE_ORDER if s in set(a.obs["state"])]
    print(f"Immune subset: {a.n_obs} cells; states: "
          f"{a.obs['state'].value_counts().reindex(states).to_dict()}")

    # ---- Check 1: UMI / genes per state + doublet ratios ----
    print("\n=== CHECK 1: depth per state + doublet ratio (vs lineage counterpart) ===")
    med = {}
    for s in states:
        m = (a.obs["state"] == s).values
        med[s] = float(np.median(a.obs["total_counts"][m]))
        print(f"  {s:32s} n={m.sum():4d}  median_UMI={med[s]:7.0f}  "
              f"median_genes={np.median(a.obs['n_genes_by_counts'][m]):5.0f}")
    verdict = {}
    for iron, base in COUNTERPART.items():
        if iron in med and base in med:
            r = med[iron] / med[base]
            mi = (a.obs["state"] == iron).values
            mb = (a.obs["state"] == base).values
            _, p = stats.mannwhitneyu(a.obs["total_counts"][mb], a.obs["total_counts"][mi],
                                      alternative="less")
            verdict[iron] = r
            print(f"  UMI ratio {iron} / {base} = {r:.2f}x (doublets expect ~2x); "
                  f"MWU base<iron p={p:.2e}")

    # ---- Check 2: iron marker FTH1 ambient vs genuine ----
    print("\n=== CHECK 2: FTH1 (iron) ambient vs state-enriched ===")
    fth1 = expr(a, "FTH1")
    for s in states:
        m = (a.obs["state"] == s).values
        print(f"  {s:32s} FTH1 mean={fth1[m].mean():.2f}  %expr={100*(fth1[m]>0).mean():.0f}")

    # ---- Check 3: within iron-VLR-linked, VLRB vs iron/stress co-expression ----
    print("\n=== CHECK 3: per-cell co-expression within iron states ===")
    corr = {}
    pairs = [("Iron-associated VLR-linked", "VLRB_diversity", "FTH1"),
             ("Iron-associated VLR-linked", "VLRB_diversity", "MIF"),
             ("Oxidative iron-handling", "VLRA_diversity", "FTH1")]
    for s, lin, iron in pairs:
        if s not in states:
            continue
        m = (a.obs["state"] == s).values
        v, w = expr(a, lin)[m], expr(a, iron)[m]
        r, p = stats.spearmanr(v, w)
        co = ((v > 0) & (w > 0)).mean() * 100
        corr[(s, lin, iron)] = r
        print(f"  {s}: {lin} vs {iron}  Spearman r={r:+.3f} (p={p:.1e}); co-expressing={co:.0f}%")

    # ---- Plot: 2x3 violins ----
    fig, axes = plt.subplots(2, 3, figsize=(16, 9))
    qc_metrics = [("total_counts", "Total UMI counts"),
                  ("n_genes_by_counts", "Genes detected"),
                  ("umi_per_gene", "UMI per detected gene")]
    marker_metrics = [("FTH1", "Iron marker (FTH1)"),
                      ("MIF", "Stress/iron marker (MIF)"),
                      ("VLRB_diversity", "B-like marker (VLRB)")]
    for ax, (col, title) in zip(axes[0], qc_metrics):
        data = [a.obs[col].values[(a.obs["state"] == s).values] for s in states]
        parts = ax.violinplot(data, showmedians=True, showextrema=False)
        for pc, s in zip(parts["bodies"], states):
            pc.set_facecolor(STATE_COLORS[s]); pc.set_alpha(0.75)
        ax.set_xticks(range(1, len(states) + 1)); ax.set_xticklabels(states, rotation=25, ha="right", fontsize=8)
        ax.set_title(title, fontweight="bold")
    for ax, (g, title) in zip(axes[1], marker_metrics):
        data = [expr(a, g)[(a.obs["state"] == s).values] for s in states]
        parts = ax.violinplot(data, showmedians=True, showextrema=False)
        for pc, s in zip(parts["bodies"], states):
            pc.set_facecolor(STATE_COLORS[s]); pc.set_alpha(0.75)
        ax.set_xticks(range(1, len(states) + 1)); ax.set_xticklabels(states, rotation=25, ha="right", fontsize=8)
        ax.set_title(title, fontweight="bold")
    fig.suptitle("Doublet / ambient-RNA QC — RefSeq+Evo2+VLR immune subset", fontsize=15, fontweight="bold")
    fig.tight_layout()
    fig.savefig(OUT_PNG, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"\n[OK] wrote {OUT_PNG}")

    print("\n=== VERDICT (for manuscript) ===")
    rr = [f"{k.split()[0].lower()}={v:.2f}x" for k, v in verdict.items()]
    print(f"  doublet UMI ratios (iron state / lineage counterpart): {', '.join(f'{v:.2f}x' for v in verdict.values())}")
    print(f"  |Spearman r| range (lineage vs iron/stress within iron states): "
          f"{min(abs(r) for r in corr.values()):.2f}-{max(abs(r) for r in corr.values()):.2f}")
    if all(v < 1.5 for v in verdict.values()):
        print("  -> UMI ratios < 1.5x: NOT consistent with doublets")


if __name__ == "__main__":
    main()
