import anndata as ad
import pandas as pd
import numpy as np
import os
import subprocess
from pathlib import Path
import sys

CONFIG_DIR = Path(__file__).resolve().parents[1] / "configs"
sys.path.insert(0, str(CONFIG_DIR))

from paths import PROJECT_HOME, PROJECT_SCRATCH

BASE_DIR = PROJECT_HOME
H5AD = BASE_DIR / "RESULTS" / "data" / "round4_global_subsets" / "union_immune.h5ad"
OUT_DIR = BASE_DIR / "RESULTS" / "figures" / "scrna_benchmarking"
OUT_DIR.mkdir(parents=True, exist_ok=True)

ENS_CSV = PROJECT_SCRATCH / "final_annotation" / "ensembl_consensus_annotation.csv"
EVO_CSV = PROJECT_SCRATCH / "final_annotation" / "evo2_consensus_annotation.csv"

R_LIB = BASE_DIR / "SCRIPTS" / "R_libs"


def build_mapping():
    ens = pd.read_csv(ENS_CSV)
    ens['ensembl_id_base'] = ens['ensembl_id'].astype(str).str.split('.').str[0]
    ens_map = dict(zip(ens['ensembl_id_base'], ens['human_hit']))

    evo = pd.read_csv(EVO_CSV)
    # Use braker_id (historical) and evo2_id (new) if present
    evo_ids = evo['braker_id'].astype(str)
    evo_map = dict(zip(evo_ids, evo['human_hit']))

    return ens_map, evo_map


def prepare_scores(adata, ens_map, evo_map):
    # Drop stale categorical levels so Scanpy does not keep obsolete cluster labels.
    if pd.api.types.is_categorical_dtype(adata.obs['leiden']):
        adata.obs['leiden'] = adata.obs['leiden'].cat.remove_unused_categories()
    else:
        adata.obs['leiden'] = adata.obs['leiden'].astype('category')

    rg = adata.uns.get('rank_genes_groups')
    current_clusters = sorted(adata.obs['leiden'].astype(str).unique())
    rg_clusters = [] if rg is None else list(rg['names'].dtype.names)
    if rg is None or sorted(rg_clusters) != current_clusters:
        import scanpy as sc
        sc.tl.rank_genes_groups(adata, 'leiden', method='wilcoxon', n_genes=50)
        rg = adata.uns.get('rank_genes_groups')

    clusters = rg['names'].dtype.names
    # Map var index to gene_ids (ENSPMAG / Evo2 IDs)
    gene_ids = adata.var['gene_ids']

    cluster_score_files = {}
    for cl in clusters:
        names = rg['names'][cl]
        scores = rg['scores'][cl]
        # Build mapping var_name -> human symbol
        rows = []
        for g, s in zip(names, scores):
            # g is var_name
            try:
                idx = adata.var_names.get_loc(g)
            except KeyError:
                continue
            gid = str(gene_ids.iloc[idx])
            human = None
            if gid.startswith('ENSPMAG'):
                human = ens_map.get(gid)
            elif gid.startswith('Evo2'):
                # Try direct and T/G swap
                human = evo_map.get(gid)
                if human is None and '_G' in gid:
                    human = evo_map.get(gid.replace('_G', '_T'))
            if human is None or pd.isna(human) or human == 'Unknown':
                continue
            rows.append((human, float(s)))

        if not rows:
            continue

        df = pd.DataFrame(rows, columns=['human_symbol', 'score'])
        # Aggregate duplicates by max score to avoid inflation
        df = df.groupby('human_symbol', as_index=False)['score'].max()
        out_path = OUT_DIR / f"cluster_scores_{cl}.csv"
        df.to_csv(out_path, index=False)
        cluster_score_files[cl] = out_path

    return cluster_score_files


def run_cameraPR(cluster_score_files):
    for old in OUT_DIR.glob('cluster_pathways_*.csv'):
        old.unlink()
    # Write an R script to run cameraPR for each cluster scores file
    score_files = {cl: str(p) for cl, p in cluster_score_files.items()}

    r_script = f"""
    lib_dir <- "{R_LIB}"
    .libPaths(c(lib_dir, .libPaths()))
    if (!requireNamespace('msigdbr', quietly=TRUE)) {{
        install.packages('msigdbr', lib=lib_dir, repos='https://cloud.r-project.org')
    }}
    if (!requireNamespace('limma', quietly=TRUE)) {{
        install.packages('limma', lib=lib_dir, repos='https://cloud.r-project.org')
    }}
    library(msigdbr)
    library(limma)
    library(dplyr)

    msig <- msigdbr(species='Homo sapiens', category='C2', subcategory='CP:REACTOME')
    gene_sets <- split(msig$gene_symbol, msig$gs_name)

    score_files <- list({', '.join([f'"{k}"="{v}"' for k, v in score_files.items()])})

    for (cl in names(score_files)) {{
        df <- read.csv(score_files[[cl]])
        scores <- df$score
        names(scores) <- df$human_symbol
        scores <- scores[!is.na(scores)]
        # Make indices
        idx <- ids2indices(gene_sets, names(scores))
        res <- cameraPR(scores, idx)
        res$Pathway <- rownames(res)
        res <- res[, c('Pathway','NGenes','Direction','PValue','FDR')]
        res$Cluster <- cl
        out <- file.path("{OUT_DIR}", paste0("cluster_pathways_", cl, ".csv"))
        write.csv(res, out, row.names=FALSE)
    }}
    """

    r_path = OUT_DIR / "run_cameraPR_clusters.R"
    with open(r_path, 'w') as f:
        f.write(r_script)

    result = subprocess.run(['Rscript', str(r_path)], capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(f"R cameraPR failed: {result.stderr[-500:]}")


def build_heatmap(expected_clusters=None):
    # Collect per-cluster pathway results
    dfs = []
    for p in OUT_DIR.glob('cluster_pathways_*.csv'):
        df = pd.read_csv(p)
        cl = p.stem.split('_')[-1]
        if expected_clusters is not None and cl not in expected_clusters:
            continue
        df['Cluster'] = cl
        dfs.append(df)
    if not dfs:
        raise RuntimeError('No cluster pathway results found')

    all_df = pd.concat(dfs, ignore_index=True)

    # Focus the main figure on enriched pathways with direct positive support.
    top = (
        all_df[all_df['Direction'] == 'Up']
        .sort_values('FDR')
        .groupby('Cluster')
        .head(4)
    )

    pathways = sorted(top['Pathway'].unique())
    clusters = sorted(all_df['Cluster'].unique())

    # Build positive -log10(FDR) matrix for a sequential white-to-blue heatmap.
    mat = pd.DataFrame(0.0, index=pathways, columns=clusters)
    for _, row in top.iterrows():
        val = -np.log10(max(row['FDR'], 1e-50))
        mat.loc[row['Pathway'], row['Cluster']] = val

    # Clean pathway names
    mat.index = mat.index.str.replace(r'^REACTOME_', '', regex=True).str.replace(r'\s*R-HSA-\d+\s*$', '', regex=True)

    # Plot heatmap
    import seaborn as sns
    import matplotlib.pyplot as plt

    plt.figure(figsize=(8, max(6, 0.35 * len(mat.index))))
    sns.heatmap(
        mat,
        cmap='Blues',
        vmin=0,
        linewidths=0.3,
        linecolor='#DDDDDD',
        cbar_kws={'label': '-log10(FDR)'}
    )
    plt.title('Reactome Pathway Enrichment by Immune Cluster', fontsize=12, fontweight='bold')
    plt.xlabel('Cluster')
    plt.ylabel('Pathway')
    out = OUT_DIR / 'fig4_panel_c_pathway_heatmap.png'
    plt.tight_layout()
    plt.savefig(out, dpi=300, bbox_inches='tight')
    print(f"Saved {out}")


def main():
    adata = ad.read_h5ad(H5AD)
    ens_map, evo_map = build_mapping()
    cluster_score_files = prepare_scores(adata, ens_map, evo_map)
    run_cameraPR(cluster_score_files)
    build_heatmap(expected_clusters=set(cluster_score_files))


if __name__ == '__main__':
    main()
