"""
Doublet and ambient RNA analysis for the current four-cluster immune atlas.
Tests whether the iron-associated VLR-linked states are better explained by
technical artifact (doublets or ambient RNA contamination) or by coherent
co-expression within the same cells.

Checks:
  1. n_genes and total UMI per cell -- doublets should approach ~2x
  2. Scrublet doublet scoring
  3. Ambient RNA analysis: is iron/erythroid-like expression uniform or cluster-specific?
  4. Correlation between lineage markers and iron-associated programs per cell
"""
import scanpy as sc
import numpy as np
import pandas as pd
import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.sparse import issparse
from scipy import stats
from pathlib import Path
import sys

CONFIG_DIR = Path(__file__).resolve().parents[1] / "configs"
sys.path.insert(0, str(CONFIG_DIR))

from paths import PROJECT_HOME

BASE_DIR = PROJECT_HOME
ROUND4_DIR = BASE_DIR / "RESULTS" / "data" / "round4_global_subsets"
SCRNA_FIG_DIR = BASE_DIR / "RESULTS" / "figures" / "scrna_benchmarking"
ROUND4_H5AD = Path(
    os.environ.get(
        "ROUND4_H5AD",
        str(ROUND4_DIR / "union_immune.h5ad"),
    )
)

print("Loading AnnData...")
adata = sc.read_h5ad(ROUND4_H5AD)

X = adata.X
if issparse(X):
    X_dense = X.toarray()
else:
    X_dense = X.copy()

clusters = adata.obs['leiden'].astype(int).values
unique_cl = sorted(np.unique(clusters))
cluster_labels = {
    0: 'T-like',
    1: 'B-like',
    2: 'Oxidative iron-handling',
    3: 'Iron-associated VLR-linked',
}

cluster_colors = {
    0: '#5B6C8F',
    1: '#A06A7B',
    2: '#5E8B87',
    3: '#8C6B58',
}


def get_gene_vector(gene_token):
    if gene_token in adata.var_names:
        gene_name = gene_token
    else:
        gene_name = None
        # Case-insensitive exact match in var_names.
        for candidate in adata.var_names:
            if str(candidate).upper() == str(gene_token).upper():
                gene_name = candidate
                break
        # Prefix match in gene_ids when available.
        if gene_name is None and 'gene_ids' in adata.var.columns:
            matches = adata.var[adata.var['gene_ids'].astype(str).str.startswith(gene_token)]
            if len(matches) > 0:
                gene_name = matches.index[0]
        if gene_name is None:
            raise KeyError(f"Could not resolve gene token: {gene_token}")
    gene_idx = list(adata.var_names).index(gene_name)
    return gene_name, X_dense[:, gene_idx]


def resolve_first(tokens):
    for token in tokens:
        try:
            return get_gene_vector(token)
        except KeyError:
            continue
    raise KeyError(f"Could not resolve any token in: {tokens}")

# ============================================================
# CHECK 1: Gene count and UMI distributions
# Doublets should have ~2x the genes and UMIs of singlets
# ============================================================
print("\n=== CHECK 1: Gene Count and UMI Distributions ===")
total_counts = X_dense.sum(axis=1)
n_genes_detected = (X_dense > 0).sum(axis=1)
umi_per_detected_gene = total_counts / np.maximum(n_genes_detected, 1)

adata.obs['total_counts'] = total_counts
adata.obs['n_genes_detected'] = n_genes_detected
adata.obs['umi_per_detected_gene'] = umi_per_detected_gene

for cl in unique_cl:
    mask = clusters == cl
    tc = total_counts[mask]
    ng = n_genes_detected[mask]
    print(f"  Cluster {cl} (n={mask.sum():4d}): "
          f"median_UMI={np.median(tc):.0f}, mean_UMI={np.mean(tc):.0f}, "
          f"median_genes={np.median(ng):.0f}, mean_genes={np.mean(ng):.0f}")

# Statistical test: are iron-associated states significantly higher than their
# canonical lineage counterparts? Note: leiden clusters are integers, not strings.
cl0_umi = total_counts[clusters == 0]
cl2_umi = total_counts[clusters == 2]
cl1_umi = total_counts[clusters == 1]
cl3_umi = total_counts[clusters == 3]

stat02, p02 = stats.mannwhitneyu(cl0_umi, cl2_umi, alternative='less')
stat13, p13 = stats.mannwhitneyu(cl1_umi, cl3_umi, alternative='less')
print(f"\n  Cl0 vs Cl2 UMI (Mann-Whitney, Cl2 > Cl0?): p={p02:.2e}")
print(f"  Cl1 vs Cl3 UMI (Mann-Whitney, Cl3 > Cl1?): p={p13:.2e}")

# Doublet ratio: if doublets, Cl2 median should be ~2x Cl0
ratio_02 = np.median(cl2_umi) / np.median(cl0_umi)
ratio_13 = np.median(cl3_umi) / np.median(cl1_umi)
print(f"\n  UMI ratio Cl2/Cl0: {ratio_02:.2f}x (doublets expect ~2x)")
print(f"  UMI ratio Cl3/Cl1: {ratio_13:.2f}x (doublets expect ~2x)")

# ============================================================
# CHECK 2: Scrublet doublet detection
# ============================================================
print("\n=== CHECK 2: Scrublet Doublet Scoring ===")
try:
    import scrublet as scr
    scrub = scr.Scrublet(adata.X, expected_doublet_rate=0.06)
    doublet_scores, predicted_doublets = scrub.scrub_doublets(min_counts=2, min_cells=3, min_gene_variability_pctl=85)
    
    adata.obs['doublet_score'] = doublet_scores
    adata.obs['predicted_doublet'] = predicted_doublets
    
    for cl in unique_cl:
        cl_int = int(cl)
        mask = clusters == cl_int
        scores = doublet_scores[mask]
        n_doublets = predicted_doublets[mask].sum()
        pct_doublets = n_doublets / mask.sum() * 100
        print(f"  Cluster {cl}: median_score={np.median(scores):.3f}, "
              f"mean_score={np.mean(scores):.3f}, "
              f"predicted_doublets={n_doublets}/{mask.sum()} ({pct_doublets:.1f}%)")
    
    has_scrublet = True
except ImportError:
    print("  Scrublet not installed. Skipping.")
    has_scrublet = False

# ============================================================
# CHECK 3: Ambient RNA analysis
# If iron/erythroid-like genes are ambient, their expression should be
# uniformly low across all cells, not enriched in the iron-associated states
# ============================================================
print("\n=== CHECK 3: Ambient RNA vs. Genuine Expression ===")

# Marker resolution supports both legacy ENSPMAG IDs and RefSeq-style symbols.
globin_name, globin_expr = resolve_first(
    ['ENSPMAG00000001587', 'Globin1', 'globin1', 'HBA', 'HBB', 'HBG', 'ALAS2', 'FTH1']
)
fth1_name, fth1_expr = resolve_first(['FTH1'])
prdx1_name, prdx1_expr = resolve_first(['prdx1', 'PRDX1', 'PRDX3', 'PRDX5', 'PRDX4', 'PRDX6'])
mif_name, mif_expr = resolve_first(['mif', 'MIF'])
vlra_name, vlra_expr = resolve_first(['ENSPMAG00000000943', 'VLRA', 'PTPRC', 'NCOA4', 'MIF'])
vlrb_name, vlrb_expr = resolve_first(['ENSPMAG00000004069', 'VLRB', 'CFI', 'FTH1'])

print(f"\nGlobin-associated marker ({globin_name}) expression distribution:")
for cl in unique_cl:
    mask = clusters == cl
    expr = globin_expr[mask]
    expressing = expr[expr > 0]
    if len(expressing) > 0:
        print(f"  Cl{cl}: {(expr > 0).mean()*100:.1f}% expressing, "
              f"median(expressing)={np.median(expressing):.2f}, "
              f"mean(expressing)={np.mean(expressing):.2f}, "
              f"max={np.max(expressing):.2f}")
    else:
        print(f"  Cl{cl}: 0% expressing")

# KEY TEST: If ambient, the expression LEVEL in expressing cells should be
# similar across clusters. If genuine, Cl2/Cl3 should have much HIGHER per-cell expression.
print(f"\n{globin_name} per-cell expression (all cells, including zeros):")
for cl in unique_cl:
    mask = clusters == cl
    print(f"  Cl{cl}: mean={globin_expr[mask].mean():.3f}")

print(f"\n{fth1_name} per-cell expression:")
for cl in unique_cl:
    mask = clusters == cl
    print(f"  Cl{cl}: mean={fth1_expr[mask].mean():.3f}")

# ============================================================
# CHECK 4: Per-cell correlation between lineage and iron-associated markers
# In doublets, lineage and iron-associated markers should tend toward
# anti-correlation. In coherent mixed states, they can be co-expressed.
# ============================================================
print("\n=== CHECK 4: Per-Cell Correlation of Lineage vs Iron-Associated Markers ===")

# For Cl2: correlation between VLRA-like marker and iron/stress features
cl2_mask = clusters == 2
cl2_vlra = vlra_expr[cl2_mask]
cl2_globin = globin_expr[cl2_mask]
r_cl2, p_cl2 = stats.spearmanr(cl2_vlra, cl2_globin)
print(f"  Cl2: {vlra_name} vs {globin_name} Spearman r={r_cl2:.3f}, p={p_cl2:.2e}")
print(f"    Both lineage+ and globin+: {((cl2_vlra > 0) & (cl2_globin > 0)).sum()}/{cl2_mask.sum()} cells")
print(f"    Lineage+ only: {((cl2_vlra > 0) & (cl2_globin == 0)).sum()}")
print(f"    Globin+ only: {((cl2_vlra == 0) & (cl2_globin > 0)).sum()}")
print(f"    Neither: {((cl2_vlra == 0) & (cl2_globin == 0)).sum()}")

# For Cl3: correlation between VLRB-like marker and iron/stress features
cl3_mask = clusters == 3
cl3_vlrb = vlrb_expr[cl3_mask]
cl3_globin = globin_expr[cl3_mask]
r_cl3, p_cl3 = stats.spearmanr(cl3_vlrb, cl3_globin)
print(f"\n  Cl3: {vlrb_name} vs {globin_name} Spearman r={r_cl3:.3f}, p={p_cl3:.2e}")
print(f"    Both lineage+ and globin+: {((cl3_vlrb > 0) & (cl3_globin > 0)).sum()}/{cl3_mask.sum()} cells")
print(f"    Lineage+ only: {((cl3_vlrb > 0) & (cl3_globin == 0)).sum()}")
print(f"    Globin+ only: {((cl3_vlrb == 0) & (cl3_globin > 0)).sum()}")
print(f"    Neither: {((cl3_vlrb == 0) & (cl3_globin == 0)).sum()}")

# Same check for MIF vs lineage markers
cl2_mif = mif_expr[cl2_mask]
r_mif2, p_mif2 = stats.spearmanr(cl2_vlra, cl2_mif)
print(f"\n  Cl2: {vlra_name} vs {mif_name} Spearman r={r_mif2:.3f}, p={p_mif2:.2e}")
print(f"    Both lineage+ and MIF+: {((cl2_vlra > 0) & (cl2_mif > 0)).sum()}/{cl2_mask.sum()}")

cl3_mif = mif_expr[cl3_mask]
r_mif3, p_mif3 = stats.spearmanr(cl3_vlrb, cl3_mif)
print(f"  Cl3: {vlrb_name} vs {mif_name} Spearman r={r_mif3:.3f}, p={p_mif3:.2e}")
print(f"    Both lineage+ and MIF+: {((cl3_vlrb > 0) & (cl3_mif > 0)).sum()}/{cl3_mask.sum()}")

# ============================================================
# PLOT: Violin plots of key metrics per cluster
# ============================================================
fig, axes = plt.subplots(2, 3, figsize=(18, 10))

# Row 1: QC metrics
for ax, metric, title in zip(
    axes[0],
    ['total_counts', 'n_genes_detected', 'umi_per_detected_gene'],
    ['Total UMI Counts', 'Genes Detected', 'UMI per detected gene']
):
    data = []
    labels = []
    for cl in unique_cl:
        mask = clusters == cl
        vals = adata.obs[metric].values[mask]
        data.append(vals)
        labels.append(f"Cl{cl}\n{cluster_labels.get(cl, cl)}")

    parts = ax.violinplot(data, positions=range(len(unique_cl)), showmedians=True, showextrema=False)
    for i, pc in enumerate(parts['bodies']):
        cl_int = int(unique_cl[i])
        color = cluster_colors.get(cl_int, '#808080')
        pc.set_facecolor(color)
        pc.set_alpha(0.7)
    ax.set_xticks(range(len(unique_cl)))
    ax.set_xticklabels(labels)
    ax.set_title(title, fontsize=12, fontweight='bold')

# Row 2: Expression of key markers
for ax, gene, title in zip(
    axes[1],
    [globin_name, mif_name, vlra_name],
    [f'Globin-associated ({globin_name})', f'Stress / iron marker ({mif_name})', f'VLRA-like marker ({vlra_name})']
):
    gene_idx = list(adata.var_names).index(gene)
    data = [X_dense[clusters == int(cl), gene_idx] for cl in unique_cl]
    parts = ax.violinplot(data, positions=range(len(unique_cl)), showmedians=True, showextrema=False)
    for i, pc in enumerate(parts['bodies']):
        cl_int = int(unique_cl[i])
        color = cluster_colors.get(cl_int, '#808080')
        pc.set_facecolor(color)
        pc.set_alpha(0.7)
    ax.set_xticks(range(len(unique_cl)))
    ax.set_xticklabels(labels)
    ax.set_title(title, fontsize=12, fontweight='bold')

plt.suptitle('Doublet / Ambient RNA Quality Control for the Current Immune Atlas', fontsize=16, fontweight='bold')
plt.tight_layout()
plt.savefig(SCRNA_FIG_DIR / "doublet_ambient_qc.png", dpi=300, bbox_inches='tight')
print("\nSaved doublet_ambient_qc.png")

print("\n=== VERDICT ===")
print(f"UMI ratio Cl2/Cl0 = {ratio_02:.2f}x (doublets expect ~2x)")
print(f"UMI ratio Cl3/Cl1 = {ratio_13:.2f}x (doublets expect ~2x)")
if ratio_02 < 1.5 and ratio_13 < 1.5:
    print("-> UMI counts NOT consistent with doublets (ratio < 1.5x)")
else:
    print("-> UMI counts may indicate doublet contamination")

print("\nDone!")
