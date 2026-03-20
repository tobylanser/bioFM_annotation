#!/usr/bin/env python3
import os
import sys
import scanpy as sc
import numpy as np
import pandas as pd
import warnings

warnings.filterwarnings("ignore")

CONFIG_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "configs"))
sys.path.insert(0, CONFIG_DIR)

from pathlib import Path

from paths import PROJECT_HOME, PROJECT_LAB

integration_dir = os.environ.get("INTEGRATION_DIR", "").strip()
if integration_dir:
    DEFAULT_BASE = Path(integration_dir)
else:
    candidates = sorted(PROJECT_LAB.glob("integration_global_*"))
    if not candidates:
        raise FileNotFoundError("No integration_global_* directories found under PROJECT_LAB")
    DEFAULT_BASE = candidates[-1]

BASE = str(DEFAULT_BASE)
OUT = str(PROJECT_HOME / "RESULTS" / "data" / "round4_global_subsets")
os.makedirs(OUT, exist_ok=True)
RANDOM_SEED = 0

UNION_H5AD = os.path.join(BASE, "union_global.h5ad")
ENSEMBL_H5AD = os.path.join(BASE, "ensembl_global.h5ad")


def isolate_immune_robust(adata, label=""):
    import scipy.sparse as sp
    import scanpy as sc

    # Identify largest cluster as RBC mass
    cluster_counts = adata.obs['leiden'].value_counts()
    rbc_cluster = cluster_counts.index[0]

    adata_immune = adata[adata.obs['leiden'] != rbc_cluster].copy()

    # Recompute basic processing on immune subset
    adata_immune.X = adata_immune.layers['counts'].copy() if 'counts' in adata_immune.layers else adata_immune.X.copy()
    sc.pp.normalize_total(adata_immune, target_sum=1e4)
    sc.pp.log1p(adata_immune)
    sc.pp.highly_variable_genes(adata_immune, n_top_genes=2000, flavor='seurat')
    sc.tl.pca(adata_immune, svd_solver='arpack')
    sc.pp.neighbors(adata_immune, n_neighbors=15, n_pcs=30)
    sc.tl.leiden(adata_immune, resolution=0.5, random_state=RANDOM_SEED)

    # RBC marker check using raw gene IDs if available.
    if 'gene_ids' in adata_immune.var:
        orig_names = adata_immune.var['gene_ids'].astype(str).copy()
        current_names = adata_immune.var_names.copy()
        adata_immune.var_names = orig_names
    elif 'original_id' in adata_immune.var:
        orig_names = adata_immune.var['original_id'].astype(str).copy()
        current_names = adata_immune.var_names.copy()
        adata_immune.var_names = orig_names
    else:
        current_names = None

    sc.tl.rank_genes_groups(adata_immune, 'leiden', method='wilcoxon')
    rbc_markers = [
        'ENSPMAG00000001587',
        'ENSPMAG00000007869',
        'HBD', 'HBA1', 'HBB', 'HBE1', 'HBZ', 'HBM', 'HBQ1', 'HBA2',
        'FTH1', 'FTL', 'FTH1-1', 'FTH1-2', 'FTL-1', 'FTL-2', 'FTL-3', 'FTL-4', 'FTL-5',
        'ALAS2', 'CA1', 'CA2', 'SLC4A1'
    ]
    rbc_markers = [m.upper() for m in rbc_markers]

    clusters_to_remove = []
    groups = adata_immune.uns['rank_genes_groups']['names'].dtype.names
    for group in groups:
        top_genes = list(adata_immune.uns['rank_genes_groups']['names'][group][:15])
        overlap = [g for g in top_genes if g in rbc_markers]
        if overlap:
            clusters_to_remove.append(group)

    # Restore var_names
    if current_names is not None:
        adata_immune.var_names = current_names

    if clusters_to_remove:
        adata_immune = adata_immune[~adata_immune.obs['leiden'].isin(clusters_to_remove)].copy()
        adata_immune.X = adata_immune.layers['counts'].copy() if 'counts' in adata_immune.layers else adata_immune.X.copy()
        sc.pp.normalize_total(adata_immune, target_sum=1e4)
        sc.pp.log1p(adata_immune)
        sc.pp.highly_variable_genes(adata_immune, n_top_genes=2000, flavor='seurat')
        sc.tl.pca(adata_immune, svd_solver='arpack')
        sc.pp.neighbors(adata_immune, n_neighbors=15, n_pcs=30)
        sc.tl.umap(adata_immune, min_dist=0.3, random_state=RANDOM_SEED)
        sc.tl.leiden(adata_immune, resolution=0.5, random_state=RANDOM_SEED)
    else:
        sc.tl.umap(adata_immune, min_dist=0.3, random_state=RANDOM_SEED)

    return adata_immune, rbc_cluster


def process(label, path):
    adata = sc.read_h5ad(path)
    adata_immune, rbc_cluster = isolate_immune_robust(adata, label)
    out = os.path.join(OUT, f"{label}_immune.h5ad")
    adata_immune.write(out)
    print(f"Saved {out} (RBC cluster removed: {rbc_cluster})")


if __name__ == '__main__':
    process('union', UNION_H5AD)
    process('ensembl', ENSEMBL_H5AD)
