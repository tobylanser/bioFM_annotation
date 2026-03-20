#!/usr/bin/env python3
import os
import scanpy as sc
import numpy as np
import pandas as pd
import warnings
from pathlib import Path
import datetime
import sys

warnings.filterwarnings("ignore")

CONFIG_DIR = Path(__file__).resolve().parents[1] / "configs"
sys.path.insert(0, str(CONFIG_DIR))

from paths import PROJECT_LAB, PROJECT_SCRATCH

SCRATCH = PROJECT_SCRATCH
COUNT_DIR = SCRATCH / "cellranger_counts"

# Output to Frost lab directory
OUT_BASE = PROJECT_LAB
OUT_DIR = OUT_BASE / f"integration_global_{datetime.date.today().isoformat()}"
OUT_DIR.mkdir(parents=True, exist_ok=True)

SAMPLES = ["WL-1", "WL-2"]


def pick_union_path(sample):
    # Prefer Ensembl_Plus_Evo2 for latest control samples
    candidates = [
        f"{sample}_Ensembl_Plus_Evo2_cfgfix_20260316",
        f"{sample}_Ensembl_Plus_Evo2",
        f"{sample}_Union_v3",
        f"{sample}_Union",
    ]
    for c in candidates:
        p = COUNT_DIR / c / "outs" / "filtered_feature_bc_matrix.h5"
        if p.exists():
            return p
    return None


def pick_ensembl_path(sample):
    # Use baseline Ensembl (not Ensembl_Plus_Evo2)
    candidates = [f"{sample}_Ensembl"]
    for c in candidates:
        p = COUNT_DIR / c / "outs" / "filtered_feature_bc_matrix.h5"
        if p.exists():
            return p
    return None


def load_adata(sample, ref_name, h5_path):
    adata = sc.read_10x_h5(str(h5_path))
    adata.var_names_make_unique()
    adata.obs['Sample'] = sample
    adata.obs['Reference'] = ref_name
    sc.pp.calculate_qc_metrics(adata, inplace=True)
    return adata


def integrate(adatas, label):
    adata = sc.concat(adatas, label="Batch", keys=[a.obs['Sample'][0] for a in adatas])
    sc.pp.filter_cells(adata, min_genes=200)
    sc.pp.filter_genes(adata, min_cells=3)
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=2000, batch_key="Batch")
    sc.tl.pca(adata)

    # Harmony integration if available
    try:
        sc.external.pp.harmony_integrate(adata, 'Batch')
        rep = 'X_pca_harmony'
    except Exception:
        rep = 'X_pca'

    sc.pp.neighbors(adata, use_rep=rep)
    sc.tl.umap(adata)
    sc.tl.leiden(adata)

    out_path = OUT_DIR / f"{label}_integrated.h5ad"
    adata.write(out_path)
    return adata, out_path


def main():
    metrics = []

    # Union
    union_adatas = []
    for s in SAMPLES:
        p = pick_union_path(s)
        if p is None:
            print(f"[WARN] Union not found for {s}")
            continue
        print(f"Loading Union {s}: {p}")
        ad = load_adata(s, "Union", p)
        union_adatas.append(ad)
        metrics.append({
            'Sample': s,
            'Reference': 'Union',
            'Cells': ad.n_obs,
            'Median_Genes': float(np.median(ad.obs['n_genes_by_counts'])),
            'Total_Genes_Detected': int((ad.var['n_cells_by_counts'] > 0).sum()),
            'Input': str(p)
        })

    # Ensembl
    ens_adatas = []
    for s in SAMPLES:
        p = pick_ensembl_path(s)
        if p is None:
            print(f"[WARN] Ensembl not found for {s}")
            continue
        print(f"Loading Ensembl {s}: {p}")
        ad = load_adata(s, "Ensembl", p)
        ens_adatas.append(ad)
        metrics.append({
            'Sample': s,
            'Reference': 'Ensembl',
            'Cells': ad.n_obs,
            'Median_Genes': float(np.median(ad.obs['n_genes_by_counts'])),
            'Total_Genes_Detected': int((ad.var['n_cells_by_counts'] > 0).sum()),
            'Input': str(p)
        })

    if not union_adatas or not ens_adatas:
        raise RuntimeError("Missing Union or Ensembl inputs; cannot integrate.")

    print("Integrating Union...")
    _, union_out = integrate(union_adatas, "union")
    print(f"Saved {union_out}")

    print("Integrating Ensembl...")
    _, ens_out = integrate(ens_adatas, "ensembl")
    print(f"Saved {ens_out}")

    # Save metrics
    df = pd.DataFrame(metrics)
    df.to_csv(OUT_DIR / "integration_metrics.csv", index=False)
    print(f"Saved metrics to {OUT_DIR / 'integration_metrics.csv'}")


if __name__ == '__main__':
    main()
