#!/usr/bin/env python3
"""
Figure 5 panels (unified, post VLR-inclusive rebuild).

Manuscript panels (note: file prefix is fig5_* but manuscript figure is Fig. 6):
  Fig. 6A — fig5_wholeblood_overview.png
  Fig. 6B — fig5_immune_umap_clusters.png
  Fig. 6C — fig5_ref_comparison.png
  Fig. 6D — fig5_immune_vlr_umap.png
  Fig. 6E — fig5_immune_marker_dotplot.png
  Fig. 6F — fig5_immune_module_scores.png

UNIFIED CLUSTERING: every immune-subset panel uses the matched object's
`leiden_refseq_subset` on its own UMAP, and panel C compares the same barcode-
matched immune cells under a RefSeq-only gene set versus the full
RefSeq+Evo2+VLR gene set. The whole dataset (with RBCs) appears only in panel A.

CONSISTENT PALETTES: a single curated categorical palette is used for cluster IDs
and cell states across all panels (no default matplotlib/scanpy cycle); deliberate
sequential colormaps are used for expression/score panels.

Outputs (RESULTS/figures/):
  fig5_wholeblood_overview.png   (A) whole-blood UMAP by compartment
  fig5_immune_umap_clusters.png  (B) immune subset UMAP by cell state
  fig5_ref_comparison.png        (C) RefSeq-only versus RefSeq+Evo2+VLR gene-set comparison
  fig5_immune_vlr_umap.png       (D) direct VLR feature UMAPs (immune subset)
  fig5_immune_marker_dotplot.png (E) top markers + VLR per cluster
  fig5_immune_module_scores.png  (F) curated module-score heatmap
RESULTS/tables/fig5_immune_module_scores_by_cluster.csv
"""
from pathlib import Path
from functools import lru_cache
import json
import re
import textwrap
import warnings
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
import scanpy as sc

warnings.filterwarnings("ignore")

BASE = Path("/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation")
LAB = Path("/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation")
WHOLEBLOOD = LAB / "integration_refseq_evo2/RefSeq_Plus_Evo2_integrated.h5ad"
HARMONY = BASE / "RESULTS/data/refseq_plus_evo2_immune_subset_harmony.h5ad"
FIG5_SUBSET = BASE / "RESULTS/data/refseq_plus_evo2_immune_subset_fig5_rbc_excluded.h5ad"
UNION_FIG5 = BASE / "RESULTS/data/round4_global_subsets/union_immune_fig5_rbc_excluded.h5ad"
ENSEMBL_FIG5 = BASE / "RESULTS/data/round4_global_subsets/ensembl_immune_fig5_rbc_excluded.h5ad"
UNION = BASE / "RESULTS/data/round4_global_subsets/union_immune.h5ad"
ENSEMBL = BASE / "RESULTS/data/round4_global_subsets/ensembl_immune.h5ad"
FIG = BASE / "RESULTS/figures"; FIG.mkdir(parents=True, exist_ok=True)
TAB = BASE / "RESULTS/tables"; TAB.mkdir(parents=True, exist_ok=True)
MARKERS_JSON = TAB / "harmony_markers_summary.json"
REFSEQ_GTF = Path(
    "/dartfs-hpc/scratch/f007z2t/lamprey_annotation/"
    "final_annotation_refseq/refseq_plus_evo2_plus_vlr_20260521.gtf"
)

CLUSTER_KEY = "leiden_refseq_subset"
VLR = ["VLRA_diversity", "VLRB_diversity", "VLRB"]

HARMONY_CLUSTER_KEY = "leiden_refseq_subset"
HARMONY_STATE = {
    "0": "B-like lymphocyte",
    "1": "T-like lymphocyte",
    "2": "T-like lymphocyte",
    "3": "T-like lymphocyte",
    "4": "T-like lymphocyte",
    "5": "Oxidative iron-handling (T-like)",
    "6": "T-like lymphocyte",
    "7": "Iron-associated VLR-linked (B-like)",
    "8": "B-like lymphocyte",
}

# unified 9-cluster cell-state annotation (verified by VLR / FTH1 / MIF expression)
STATE = {"0": "B-like", "1": "T-like", "2": "T-like", "3": "T-like", "4": "T-like",
         "5": "Oxidative iron-handling", "6": "T-like",
         "7": "Iron-associated VLR-linked", "8": "B-like"}

# ---- canonical palettes (deliberate, not default cycles) ----
CLUSTER_COLORS = ["#6B7FA8", "#B57281", "#6FA8A8", "#5B7C99", "#A57C5B",
                  "#7B6C99", "#8B7C99", "#6B8C99", "#9B7C6B"]
STATE_COLORS = {"T-like": "#5B7C99", "B-like": "#B57281",
                "Oxidative iron-handling": "#A57C5B",
                "Iron-associated VLR-linked": "#7B6C99",
                "Erythroid / other": "#C9C9C9",
                "T-like (VLRA+)": "#5B7C99", "B-like (VLRB+)": "#B57281"}
HARMONY_STATE_COLORS = {
    "B-like lymphocyte": "#B57281",
    "T-like lymphocyte": "#5B7C99",
    "Oxidative iron-handling (T-like)": "#A57C5B",
    "Iron-associated VLR-linked (B-like)": "#8C6B58",
}
CMAP_FEATURE = "magma"
CMAP_DOT = "Reds"
CMAP_HEAT = "mako"
FIG5_DOTPLOT_FIGSIZE = (16.5, 10.4)

MODULES = {
    "T-like (VLRA)":     ["VLRA_diversity"],
    "B-like (VLRB)":     ["VLRB_diversity", "VLRB"],
    "Iron handling":     ["FTH1", "NCOA4"],
    "Oxidative/stress":  ["MIF", "SOD1", "SOD2", "CAT", "PRDX3", "SQSTM1"],
    "Innate/complement": ["NFKB1", "MYD88"],
}

plt.rcParams.update({"font.size": 12, "axes.titlesize": 14, "axes.labelsize": 12})

_ATTR_RE = re.compile(r'(\w+) "([^"]*)"')
SYMBOL_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.:-]{0,24}$")
VLR_LABELS = {
    "VLRA_diversity": "VLRA diversity",
    "VLRB_diversity": "VLRB diversity",
    "VLRB": "VLRB",
}


def looks_symbol_like(text):
    text = str(text).strip()
    if not text or " " in text:
        return False
    return bool(SYMBOL_RE.match(text))


def expr(a, g):
    x = a[:, g].X
    return np.asarray(x.todense()).ravel() if hasattr(x, "todense") else np.asarray(x).ravel()


def cat_palette_for(adata, key, color_map=None, ordered=None):
    """Return palette list aligned to the categorical order scanpy will use."""
    cats = list(adata.obs[key].cat.categories) if hasattr(adata.obs[key], "cat") else \
        sorted(adata.obs[key].astype(str).unique())
    if color_map:
        return [color_map[c] for c in cats]
    return [CLUSTER_COLORS[i % len(CLUSTER_COLORS)] for i, _ in enumerate(cats)]


@lru_cache(maxsize=1)
def load_refseq_gene_descriptions():
    """Parse gene-level descriptions from the RefSeq+Evo2+VLR GTF."""
    labels = {}
    if not REFSEQ_GTF.exists():
        return labels
    with REFSEQ_GTF.open() as fh:
        for line in fh:
            if "\tgene\t" not in line:
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            attrs = dict(_ATTR_RE.findall(parts[8]))
            gene_id = attrs.get("gene_id")
            if not gene_id:
                continue
            desc = attrs.get("description") or attrs.get("gene") or attrs.get("product")
            if not desc:
                continue
            desc = desc.strip()
            if desc.lower().startswith("uncharacterized "):
                continue
            labels[gene_id] = desc
    return labels


@lru_cache(maxsize=1)
def load_refseq_symbol_map():
    """gene_id -> human GN symbol from the RefSeq gene symbol map.

    For Fig. 5 scRNA panels, this is the only label-resolution namespace:
    it already folds in baseline RefSeq sequence mapping and structural-rescue
    names in the RefSeq ID space.
    """
    p = TAB / "refseq_gene_human_symbol_map.csv"
    if not p.exists():
        return {}
    df = pd.read_csv(p, usecols=["gene_id", "human_symbol"])
    df = df[df["human_symbol"].notna() & (df["human_symbol"].astype(str).str.len() > 0)]
    return dict(zip(df["gene_id"].astype(str), df["human_symbol"].astype(str)))


def pretty_gene_label(gene, compact=False):
    """Return a readable display label while preserving RefSeq scRNA provenance."""
    if gene in VLR_LABELS:
        return VLR_LABELS[gene]
    sym = load_refseq_symbol_map().get(gene)
    if sym and sym != gene and looks_symbol_like(sym):
        return sym if compact else "\n".join(textwrap.wrap(sym, width=20, break_long_words=False))
    if gene.startswith("LOC"):
        return gene if compact else "\n".join(textwrap.wrap(gene, width=20, break_long_words=False))
    if looks_symbol_like(gene):
        return gene if compact else "\n".join(textwrap.wrap(gene, width=20, break_long_words=False))
    return gene


def select_panel_e_genes(marker_summary, clusters, per_cluster=3):
    """Prefer symbol-like markers for the dotplot, falling back to LOCs only when needed."""
    selected = []
    symbol_map = load_refseq_symbol_map()
    for cl in clusters:
        genes = marker_summary.get(cl, [])
        preferred = [g for g in genes if (g in symbol_map) or (not g.startswith("LOC"))]
        fallback = [g for g in genes if g not in symbol_map and g.startswith("LOC")]
        chosen = preferred[:per_cluster]
        if len(chosen) < per_cluster:
            chosen.extend(fallback[: per_cluster - len(chosen)])
        selected.extend(chosen)
    genes = [g for g in dict.fromkeys(VLR + selected) if g in marker_summary.get("__var_names__", set())]
    return genes


def load_harmony_marker_genes():
    """Return top Harmony marker genes per cluster from the cached marker summary."""
    if not MARKERS_JSON.exists():
        return {}
    with MARKERS_JSON.open() as fh:
        marker_summary = json.load(fh)
    out = {
        cl: [g for g in data.get("refseq_genes", []) if g]
        for cl, data in marker_summary.items()
    }
    return out


@lru_cache(maxsize=1)
def load_marker_var_names():
    """Return the RefSeq immune subset gene universe used for the marker dotplot."""
    ad = sc.read_h5ad(FIG5_SUBSET)
    return set(map(str, ad.var_names))


def save_dotplot_with_labels(dp, out_path, genes):
    """Save a Scanpy dotplot with manual label overlays for readable gene names."""
    if dp.fig is None:
        dp.make_figure()
    fig = dp.fig
    if fig is None:
        raise RuntimeError("DotPlot figure was not initialized.")
    fig.set_size_inches(*FIG5_DOTPLOT_FIGSIZE, forward=True)
    ax = dp.ax_dict["mainplot_ax"]
    pos = ax.get_position()
    left_extra = 0.12
    right_extra = 0.10
    bottom_extra = 0.30
    ax.set_position([
        pos.x0 + left_extra,
        pos.y0 + bottom_extra,
        pos.width - left_extra - right_extra,
        pos.height - bottom_extra,
    ])

    tick_positions = ax.get_xticks()
    label_artists = []
    ax.set_xticklabels([])
    ax.tick_params(axis="x", bottom=True, top=False, labelbottom=False, labeltop=False, pad=8)
    for xpos, gene in zip(tick_positions, genes):
        label_artists.append(
            ax.text(
                xpos,
                -0.10,
                pretty_gene_label(gene, compact=True),
                transform=ax.get_xaxis_transform(),
                rotation=90,
                ha="center",
                va="top",
                fontsize=8.5,
                color="black",
                clip_on=False,
                linespacing=0.9,
            )
        )

    fig.canvas.draw()
    fig.savefig(out_path, dpi=300, bbox_inches="tight", bbox_extra_artists=label_artists)
    plt.close(fig)


# ---------- (A) whole-blood overview ----------
def panel_A():
    wb = sc.read_h5ad(WHOLEBLOOD)
    comp = pd.Series("Erythroid / other", index=wb.obs_names)
    for cl in wb.obs["leiden"].astype(str).unique():
        m = (wb.obs["leiden"].astype(str) == cl).values
        a = (expr(wb, "VLRA_diversity")[m] > 0).mean()
        b = max((expr(wb, "VLRB_diversity")[m] > 0).mean(), (expr(wb, "VLRB")[m] > 0).mean())
        if a > 0.4:
            comp[m] = "T-like (VLRA+)"
        elif b > 0.4:
            comp[m] = "B-like (VLRB+)"
    cats = ["Erythroid / other", "T-like (VLRA+)", "B-like (VLRB+)"]
    wb.obs["compartment"] = pd.Categorical(comp, categories=cats)
    fig = sc.pl.umap(wb, color="compartment", palette=[STATE_COLORS[c] for c in cats],
                     size=8, frameon=False, show=False, return_fig=True,
                     title=f"Whole blood ({wb.n_obs:,} cells)")
    fig.savefig(FIG / "fig5_wholeblood_overview.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"[A] {wb.obs['compartment'].value_counts().to_dict()}")


# ---------- (C) gene-set ablation in Harmony space ----------
# Both arms use the SAME Harmony pipeline as panel B: the RefSeq+Evo2+VLR arm
# reuses panel B's exact embedding, and the RefSeq-only arm re-runs the identical
# Harmony pipeline after dropping Evo2 and transferred VLR add-in features. This
# isolates the added-feature effect without conflating it with a different
# dimensionality-reduction method, so the full-gene-set arm of C is visually
# identical to panel B.
def _harmony_embed(ad):
    """Replicate harmony_integration_refseq.py exactly (HVG3000->PCA50->Harmony->UMAP->Leiden0.8)."""
    import harmonypy
    sc.pp.highly_variable_genes(ad, n_top_genes=3000, batch_key="Batch")
    adh = ad[:, ad.var["highly_variable"]].copy()
    sc.tl.pca(adh, n_comps=50)
    ho = harmonypy.run_harmony(
        adh.obsm["X_pca"], adh.obs, vars_use=["Batch"],
        max_iter_harmony=20, max_iter_kmeans=30,
        theta=[2.0], lamb=[1.0], sigma=0.1, nclust=30,
    )
    Z = np.asarray(ho.Z_corr)
    if Z.shape[0] != adh.n_obs:
        Z = Z.T
    adh.obsm["X_pca_harmony"] = Z
    sc.pp.neighbors(adh, use_rep="X_pca_harmony", n_neighbors=15)
    sc.tl.umap(adh, min_dist=0.1, random_state=0)
    sc.tl.leiden(adh, resolution=0.8, key_added="panel_c_cluster")
    adh.obs["panel_c_cluster"] = adh.obs["panel_c_cluster"].astype("category")
    return adh


def panel_C(harmony):
    # RefSeq+Evo2+VLR arm: reuse panel B's Harmony embedding (identical layout to B)
    refseq_evo2 = harmony
    refseq_evo2.obs["panel_c_cluster"] = refseq_evo2.obs[HARMONY_CLUSTER_KEY].astype("category")
    evo2_title = f"RefSeq+Evo2+VLR gene set\n({refseq_evo2.obs['panel_c_cluster'].nunique()} clusters)"
    # Pure-RefSeq arm: same Harmony pipeline after removing both Evo2 and
    # transferred VLR add-in features from the same barcode-matched matrix.
    matched = sc.read_h5ad(FIG5_SUBSET)
    var_names = matched.var_names.astype(str)
    keep = ~(var_names.str.startswith("Evo2_") | var_names.isin(VLR))
    pure_refseq = _harmony_embed(matched[:, keep].copy())
    pure_title = f"RefSeq-only gene set\n({pure_refseq.obs['panel_c_cluster'].nunique()} clusters)"

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.8))
    for ax, ad, title in [(axes[0], pure_refseq, pure_title), (axes[1], refseq_evo2, evo2_title)]:
        pal = cat_palette_for(ad, "panel_c_cluster")
        sc.pl.umap(ad, color="panel_c_cluster", palette=pal, size=18, frameon=False, ax=ax,
                   show=False, legend_loc=None, title=title)
    fig.tight_layout()
    fig.savefig(FIG / "fig5_ref_comparison.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("[C] gene-set ablation done (Harmony space; RefSeq+Evo2+VLR arm reuses panel B embedding)")


def main():
    panel_A()
    # Use the explicit RBC-excluded immune subset for all immune-panel views.
    harmony = sc.read_h5ad(FIG5_SUBSET)
    harmony.obs[HARMONY_CLUSTER_KEY] = harmony.obs[HARMONY_CLUSTER_KEY].astype(str)
    harmony_clusters = sorted(harmony.obs[HARMONY_CLUSTER_KEY].unique(), key=int)
    harmony_state_order = list(dict.fromkeys(HARMONY_STATE[c] for c in harmony_clusters))
    harmony.obs["cell_state"] = pd.Categorical(
        harmony.obs[HARMONY_CLUSTER_KEY].map(HARMONY_STATE),
        categories=harmony_state_order,
    )
    harmony.obs[HARMONY_CLUSTER_KEY] = pd.Categorical(
        harmony.obs[HARMONY_CLUSTER_KEY], categories=harmony_clusters
    )

    panel_C(harmony)

    # (B) immune subset UMAP by cell state
    fig = sc.pl.umap(harmony, color="cell_state",
                     palette=[HARMONY_STATE_COLORS[c] for c in harmony.obs["cell_state"].cat.categories],
                     size=22, frameon=False, show=False, return_fig=True,
                     title="Adaptive immune subset (2,377 cells)")
    fig.savefig(FIG / "fig5_immune_umap_clusters.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"[B] {harmony.obs['cell_state'].value_counts().to_dict()}")

    # (D) direct VLR feature UMAPs (immune subset)
    fig = sc.pl.umap(harmony, color=VLR, ncols=3, size=22, cmap=CMAP_FEATURE, frameon=False,
                     show=False, return_fig=True, wspace=0.25)
    fig.savefig(FIG / "fig5_immune_vlr_umap.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("[D] VLR feature UMAPs done")

    # (E) marker dotplot: top-3 markers per cluster + VLR, grouped by labeled cluster
    harmony.obs["cluster_label"] = (harmony.obs[HARMONY_CLUSTER_KEY].astype(str) + ": "
                                    + harmony.obs[HARMONY_CLUSTER_KEY].astype(str).map(HARMONY_STATE))
    harmony.obs["cluster_label"] = pd.Categorical(
        harmony.obs["cluster_label"], categories=[f"{c}: {HARMONY_STATE[c]}" for c in harmony_clusters])
    marker_summary = load_harmony_marker_genes()
    marker_summary["__var_names__"] = load_marker_var_names()
    genes = select_panel_e_genes(marker_summary, harmony_clusters, per_cluster=3)
    dp = sc.pl.dotplot(harmony, var_names=genes, groupby="cluster_label", standard_scale="var",
                       cmap=CMAP_DOT, show=False, return_fig=True,
                       title="Markers + VLR by immune cluster")
    save_dotplot_with_labels(dp, FIG / "fig5_immune_marker_dotplot.png", genes)
    print(f"[E] dotplot genes: {genes}")

    # (F) module-score heatmap
    used = {}
    for mod, gs in MODULES.items():
        present = [g for g in gs if g in harmony.var_names]
        if present:
            sc.tl.score_genes(harmony, gene_list=present, score_name=f"score_{mod}", use_raw=False)
            used[mod] = present
    score_cols = [f"score_{m}" for m in used]
    means = harmony.obs.groupby("cluster_label", observed=True)[score_cols].mean()
    means.columns = list(used.keys())
    means = means.reindex([f"{c}: {HARMONY_STATE[c]}" for c in harmony_clusters])
    means.to_csv(TAB / "fig5_immune_module_scores_by_cluster.csv")
    scaled = means.apply(lambda c: (c - c.min()) / (c.max() - c.min()) if c.max() > c.min() else c * 0)
    fig, ax = plt.subplots(figsize=(8.5, 4.4))
    sns.heatmap(scaled.T, cmap=CMAP_HEAT, annot=True, fmt=".2f", linewidths=0.5,
                cbar_kws={"label": "Normalized module score"}, ax=ax)
    ax.set_title("Curated module scores by immune cluster", fontweight="bold")
    ax.set_xlabel(""); ax.set_ylabel("")
    fig.tight_layout()
    fig.savefig(FIG / "fig5_immune_module_scores.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"[F] modules: { {k: v for k, v in used.items()} }")
    print("\nDONE")


if __name__ == "__main__":
    main()
