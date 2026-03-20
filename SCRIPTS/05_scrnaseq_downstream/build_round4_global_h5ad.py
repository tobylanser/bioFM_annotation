#!/usr/bin/env python3
"""
Build global AnnData objects (Union and Ensembl) using the Round 4
"live" name atlas remapping logic. WL-1 and WL-2 only.
Outputs are written to the Frost lab directory.
"""
import os
import sys
import numpy as np
import pandas as pd
import scanpy as sc
import datetime
import warnings

warnings.filterwarnings("ignore")

CONFIG_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "configs"))
sys.path.insert(0, CONFIG_DIR)

from paths import PROJECT_LAB, PROJECT_SCRATCH

BASE_DIR = str(PROJECT_SCRATCH)
COUNTS_DIR = os.environ.get("COUNTS_DIR", os.path.join(BASE_DIR, "cellranger_counts"))
UNION_SUFFIX = os.environ.get("UNION_SUFFIX", "Ensembl_Plus_Evo2_cfgfix_20260316")
ENSEMBL_SUFFIX = os.environ.get("ENSEMBL_SUFFIX", "Ensembl")

OUT_BASE = str(PROJECT_LAB)
OUT_DIR = os.path.join(OUT_BASE, f"integration_global_{datetime.date.today().isoformat()}")
os.makedirs(OUT_DIR, exist_ok=True)

SAMPLES = ["WL-1", "WL-2"]
RANDOM_SEED = 0

UNION_FOLDER_MAP = {
    "WL-1": f"WL-1_{UNION_SUFFIX}",
    "WL-2": f"WL-2_{UNION_SUFFIX}",
}
ENSEMBL_FOLDER_MAP = {
    "WL-1": f"WL-1_{ENSEMBL_SUFFIX}",
    "WL-2": f"WL-2_{ENSEMBL_SUFFIX}",
}


def build_name_atlas():
    id_to_name = {}

    ensembl_esm_csv = os.path.join(BASE_DIR, "final_annotation/ensembl_consensus_annotation.csv")
    if os.path.exists(ensembl_esm_csv):
        df_ens = pd.read_csv(ensembl_esm_csv)
        for _, row in df_ens.iterrows():
            raw_id = str(row['ensembl_id'])
            clean_id = raw_id.split('.')[0]
            final_name = str(row.get('final_name', clean_id))
            confidence = str(row.get('confidence', ''))
            if confidence in {'High', 'Medium'} and final_name != 'nan' and 'Uncharacterized' not in final_name:
                id_to_name[clean_id] = final_name.upper()

    evo2_csv = os.environ.get(
        "EVO2_CSV",
        os.path.join(BASE_DIR, "final_annotation/evo2_consensus_annotation_cfgfix_20260316.csv"),
    )
    if os.path.exists(evo2_csv):
        df_evo = pd.read_csv(evo2_csv)
        for _, row in df_evo.iterrows():
            raw_id = str(row['braker_id'])
            final_name = str(row.get('final_name', raw_id))
            confidence = str(row.get('confidence', ''))
            if confidence in {'High', 'Medium'} and raw_id != final_name and final_name != 'nan' and 'Uncharacterized' not in final_name:
                id_to_name[raw_id] = final_name.upper()
                clean = raw_id.split('_T')[0].split('.t')[0]
                id_to_name[clean] = final_name.upper()

    print(f"Name atlas: {len(id_to_name)} mappings")
    return id_to_name


def cluster_and_preprocess(adata, label=""):
    print(f"\n=== Preprocessing: {label} ===")
    print(f"Input: {adata.n_obs} cells x {adata.n_vars} genes")

    sc.pp.filter_genes(adata, min_cells=3)

    # Adaptive cell filter
    import scipy.sparse as sp
    if sp.issparse(adata.X):
        genes_per_cell = np.diff(adata.X.tocsr().indptr)
    else:
        genes_per_cell = (adata.X > 0).sum(axis=1)
    genes_per_cell = np.array(genes_per_cell).flatten()
    p5 = int(np.percentile(genes_per_cell, 5))
    min_genes_threshold = max(p5, 20)
    sc.pp.filter_cells(adata, min_genes=min_genes_threshold)

    adata.layers['counts'] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    sc.pp.highly_variable_genes(adata, n_top_genes=min(2500, adata.n_vars - 1), flavor='seurat')
    sc.tl.pca(adata, svd_solver='arpack')
    sc.pp.neighbors(adata, n_neighbors=30, n_pcs=30)
    sc.tl.umap(adata, min_dist=0.4, random_state=RANDOM_SEED)
    sc.tl.leiden(adata, resolution=0.5, random_state=RANDOM_SEED)

    return adata


def build_union_object(id_to_name):
    adatas = []
    for sample in SAMPLES:
        folder = UNION_FOLDER_MAP[sample]
        h5 = os.path.join(COUNTS_DIR, folder, "outs", "filtered_feature_bc_matrix.h5")
        if not os.path.exists(h5):
            raise FileNotFoundError(f"Missing CellRanger output for {sample}: {h5}")
        ad = sc.read_10x_h5(h5)
        ad.var_names_make_unique()
        ad.obs['sample'] = sample
        ad.obs_names_make_unique()

        # Preserve raw feature IDs before remap.
        ad.var['original_symbol'] = ad.var_names.tolist()
        if 'gene_ids' in ad.var.columns:
            ad.var['original_id'] = ad.var['gene_ids'].astype(str).tolist()
        else:
            ad.var['original_id'] = ad.var_names.tolist()

        # Remap Ensembl/Evo2 IDs to symbols using name atlas
        clean_names = ad.var_names.str.replace(r'-\d+$', '', regex=True)
        new_names = []
        for cn, orig in zip(clean_names, ad.var_names):
            mapped = id_to_name.get(cn)
            new_names.append(str(mapped) if mapped else orig)
        ad.var_names = new_names
        ad.var_names_make_unique()

        # Store FAISS annotation (symbol) alongside original IDs
        faiss_annot = []
        for cn in clean_names:
            mapped = id_to_name.get(cn, '')
            faiss_annot.append(mapped)
        ad.var['faiss_annotation'] = faiss_annot

        adatas.append(ad)
        print(f"Loaded Union {sample}: {ad.n_obs} cells x {ad.n_vars} genes")

    adata = sc.concat(adatas, join='outer', merge='same')
    adata.var_names_make_unique()
    adata.obs_names_make_unique()
    return cluster_and_preprocess(adata, label="Ensembl+Evo2 (Union)")


def build_ensembl_object():
    adatas = []
    for sample in SAMPLES:
        folder = ENSEMBL_FOLDER_MAP[sample]
        h5 = os.path.join(COUNTS_DIR, folder, "outs", "filtered_feature_bc_matrix.h5")
        if not os.path.exists(h5):
            raise FileNotFoundError(f"Missing CellRanger output for {sample}: {h5}")
        ad = sc.read_10x_h5(h5)
        ad.var_names_make_unique()
        ad.obs['sample'] = sample
        ad.obs_names_make_unique()
        ad.var['original_symbol'] = ad.var_names.tolist()
        if 'gene_ids' in ad.var.columns:
            ad.var['original_id'] = ad.var['gene_ids'].astype(str).tolist()
        else:
            ad.var['original_id'] = ad.var_names.tolist()
        adatas.append(ad)
        print(f"Loaded Ensembl {sample}: {ad.n_obs} cells x {ad.n_vars} genes")

    adata = sc.concat(adatas, join='outer', merge='same')
    adata.var_names_make_unique()
    return cluster_and_preprocess(adata, label="Ensembl")


def main():
    id_to_name = build_name_atlas()

    ad_union = build_union_object(id_to_name)
    union_out = os.path.join(OUT_DIR, "union_global.h5ad")
    ad_union.write(union_out)
    print(f"Saved {union_out}")

    ad_ens = build_ensembl_object()
    ens_out = os.path.join(OUT_DIR, "ensembl_global.h5ad")
    ad_ens.write(ens_out)
    print(f"Saved {ens_out}")


if __name__ == "__main__":
    main()
