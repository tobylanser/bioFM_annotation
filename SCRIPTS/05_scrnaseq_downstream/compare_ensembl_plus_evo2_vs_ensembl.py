#!/usr/bin/env python3
"""
compare_ensembl_plus_evo2_vs_ensembl_round4.py
━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
Round 4 Comparative scRNA-seq analysis:
  Ensembl + Evo2 vs Ensembl (Both WL-1 and WL-2)

Goals:
  - Compare gene recovery between the new refined reference and Ensembl
  - Characterize cell types in whole blood (RBCs + immune cells)
  - Identify conserved functional gene modules uniquely recovered by each reference
  - Profile immune/blood markers using FAISS-assigned orthology labels
"""

import os
import sys
import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from collections import Counter
import shutil

CONFIG_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "configs"))
sys.path.insert(0, CONFIG_DIR)

from paths import PROJECT_HOME, PROJECT_SCRATCH

# ── Paths ─────────────────────────────────────────────────────────────────
BASE_DIR = str(PROJECT_SCRATCH)
COUNTS_DIR = os.environ.get("COUNTS_DIR", os.path.join(BASE_DIR, "cellranger_counts"))
OUTPUT_DIR = os.environ.get("OUTPUT_DIR", os.path.join(BASE_DIR, "final_annotation/round4_ensembl_plus_evo2_vs_ensembl"))
os.makedirs(OUTPUT_DIR, exist_ok=True)
RESULTS_COMPARE_DIR = os.path.join(
    str(PROJECT_HOME),
    "RESULTS",
    "figures",
    "scRNA_comparison",
    "ensembl_plus_evo2_vs_ensembl",
)
os.makedirs(RESULTS_COMPARE_DIR, exist_ok=True)

# Annotations
BRAKER_CSV = os.path.join(BASE_DIR, "final_annotation/braker_consensus_annotation.csv")
EVO2_CSV   = os.environ.get(
    "EVO2_CSV",
    os.path.join(BASE_DIR, "final_annotation/evo2_consensus_annotation_cfgfix_20260316.csv"),
)
FAISS_TSV  = os.path.join(BASE_DIR, "functional_annotation/evo2_novel_annotations_cosine.tsv")
UNION_SUFFIX = os.environ.get("UNION_SUFFIX", "Ensembl_Plus_Evo2_cfgfix_20260316")
ENSEMBL_SUFFIX = os.environ.get("ENSEMBL_SUFFIX", "Ensembl")

METADATA_CANDIDATES = [
    os.environ.get("METADATA_PATH", ""),
    str(PROJECT_HOME / "SClampreyscRNA_metadata.xlsx"),
    str(PROJECT_HOME / "local_cleanup_archive_20260313" / "loose_data" / "SClampreyscRNA_metadata.xlsx"),
]

SAMPLES = ["WL-1", "WL-2"]

# CellRanger folder mapping
UNION_FOLDER_MAP = {
    "WL-1": f"WL-1_{UNION_SUFFIX}",
    "WL-2": f"WL-2_{UNION_SUFFIX}",
}
ENSEMBL_FOLDER_MAP = {
    "WL-1": f"WL-1_{ENSEMBL_SUFFIX}",
    "WL-2": f"WL-2_{ENSEMBL_SUFFIX}",
}

sc.settings.figdir = OUTPUT_DIR

DARK_PASTEL_PALETTE = [
    '#5B6C8F',
    '#A06A7B',
    '#5E8B87',
    '#8C6B58',
    '#6F6A8F',
    '#7C8B5E',
]
RANDOM_SEED = 0


# ── Utilities ─────────────────────────────────────────────────────────────

def load_metadata():
    """Load sample metadata."""
    metadata_path = next((p for p in METADATA_CANDIDATES if p and os.path.exists(p)), None)
    if metadata_path is None:
        raise FileNotFoundError(
            "Could not locate SClampreyscRNA_metadata.xlsx in any expected path: "
            + ", ".join([p for p in METADATA_CANDIDATES if p])
        )
    print(f"Loading metadata from: {metadata_path}")
    meta_df = pd.read_excel(metadata_path, engine='openpyxl')
    meta_df['Clean_ID'] = meta_df['WL ID'].astype(str).str.replace('-GEX', '').str.strip()
    meta_df = meta_df.set_index('Clean_ID')
    return meta_df


def build_name_atlas():
    """
    Build unified gene name atlas from:
    1. ESM results for Ensembl (ENSPMAG -> Human symbol) from ensembl_consensus_annotation.csv
    2. ESM results for Evo2 (Evo2_Txx -> Human symbol) from evo2_consensus_annotation.csv
    """
    id_to_name = {}
    import os
    import pandas as pd
    
    # 1. Ensembl ESM Consensus
    ensembl_esm_csv = os.path.join(BASE_DIR, "final_annotation", "ensembl_consensus_annotation.csv")
    print("  Parsing ESM results for Ensembl names...")
    if os.path.exists(ensembl_esm_csv):
        df_ens = pd.read_csv(ensembl_esm_csv)
        for _, row in df_ens.iterrows():
            raw_id = str(row['ensembl_id']) # e.g. ENSPMAG00000000001.1
            clean_id = raw_id.split('.')[0] # e.g. ENSPMAG00000000001
            final_name = str(row.get('final_name', clean_id))
            confidence = str(row.get('confidence', ''))
            if confidence in {'High', 'Medium'} and final_name != 'nan' and 'Uncharacterized' not in final_name:
                id_to_name[clean_id] = final_name.upper()

    # 2. ESM results for Evo2
    print("  Parsing ESM results for Evo2 names...")
    evo2_csv = EVO2_CSV
    if os.path.exists(evo2_csv):
        df_evo = pd.read_csv(evo2_csv)
        for _, row in df_evo.iterrows():
            raw_id = str(row['braker_id'])
            final_name = str(row.get('final_name', raw_id))
            confidence = str(row.get('confidence', ''))
            if confidence in {'High', 'Medium'} and raw_id != final_name and final_name != 'nan' and 'Uncharacterized' not in final_name:
                 id_to_name[raw_id] = final_name.upper()
                 # clean id
                 clean = raw_id.split('_T')[0].split('.t')[0]
                 id_to_name[clean] = final_name.upper()

    print(f"  Name atlas: {len(id_to_name)} total mapping rules loaded.")
    return id_to_name


def cluster_and_preprocess(adata, label=""):
    """Standard preprocessing: filter, normalize, HVG, PCA, UMAP, Leiden."""
    print(f"\n{'='*60}")
    print(f"  Preprocessing: {label}")
    print(f"  Input: {adata.n_obs} cells × {adata.n_vars} genes")
    print(f"{'='*60}")

    # IMPORTANT: filter genes FIRST to remove the ~140k silent features,
    # otherwise the inflated feature space causes min_genes=200 to drop all cells
    sc.pp.filter_genes(adata, min_cells=3)
    print(f"  After gene filter (min_cells=3): {adata.n_obs} cells × {adata.n_vars} genes")

    # Adaptive cell filter: use the 5th percentile of genes/cell as threshold
    # This handles the difference between Ensembl (~500 genes/cell) and
    # Streaming (~50 genes/cell due to inflated feature space)
    import scipy.sparse as sp
    if sp.issparse(adata.X):
        genes_per_cell = np.diff(adata.X.tocsr().indptr)
    else:
        genes_per_cell = (adata.X > 0).sum(axis=1)
    genes_per_cell = np.array(genes_per_cell).flatten()
    p5 = int(np.percentile(genes_per_cell, 5))
    min_genes_threshold = max(p5, 20)  # At least 20 genes
    print(f"  Genes/cell stats — median: {np.median(genes_per_cell):.0f}, "
          f"p5: {p5}, using min_genes={min_genes_threshold}")
    sc.pp.filter_cells(adata, min_genes=min_genes_threshold)
    print(f"  After cell filter (min_genes={min_genes_threshold}): {adata.n_obs} cells × {adata.n_vars} genes")

    adata.layers['counts'] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    sc.pp.highly_variable_genes(adata, n_top_genes=min(2500, adata.n_vars - 1), flavor='seurat')
    sc.tl.pca(adata, svd_solver='arpack')
    sc.pp.neighbors(adata, n_neighbors=30, n_pcs=30)
    sc.tl.umap(adata, min_dist=0.4, random_state=RANDOM_SEED)
    sc.tl.leiden(adata, resolution=0.5, random_state=RANDOM_SEED)

    return adata




def isolate_immune_robust(adata, label=""):
    """
    Robust RBC removal:
    1. Remove largest global cluster (approx. RBCs).
    2. Re-cluster immune subset.
    3. Remove any clusters enriched for RBC markers (Globin/Ferritin), using original IDs to be robust to renaming.
    """
    import scipy.sparse as sp
    from anndata import AnnData
    import scanpy as sc
    
    cluster_counts = adata.obs['leiden'].value_counts()
    rbc_cluster = cluster_counts.index[0]
    rbc_count = cluster_counts.iloc[0]

    print(f"\n--- Immune Isolation ({label} - Step 1) ---")
    print(f"  Largest cluster: {rbc_cluster} ({rbc_count} cells) → removing as general RBC mass")
    adata_immune = adata[adata.obs['leiden'] != rbc_cluster].copy()

    adata_immune.X = adata_immune.layers['counts'].copy()
    sc.pp.normalize_total(adata_immune, target_sum=1e4)
    sc.pp.log1p(adata_immune)
    sc.pp.highly_variable_genes(adata_immune, n_top_genes=2000, flavor='seurat')
    sc.tl.pca(adata_immune, svd_solver='arpack')
    sc.pp.neighbors(adata_immune, n_neighbors=15, n_pcs=30)
    sc.tl.leiden(adata_immune, resolution=0.5, random_state=RANDOM_SEED)

    # Convert var_names temporarily to raw IDs for reliable marker identification.
    if 'gene_ids' in adata_immune.var:
        orig_names = adata_immune.var['gene_ids'].astype(str).copy()
        current_names = adata_immune.var_names.copy()
        adata_immune.var_names = orig_names
    elif 'original_id' in adata_immune.var:
        orig_names = adata_immune.var['original_id'].astype(str).copy()
        current_names = adata_immune.var_names.copy()
        adata_immune.var_names = orig_names

    sc.tl.rank_genes_groups(adata_immune, 'leiden', method='wilcoxon')
    rbc_markers = [
        'ENSPMAG00000001587',  # globin original
        'ENSPMAG00000007869',  # ferritin original
        'HBD', 'HBA1', 'HBB', 'HBE1', 'HBZ', 'HBM', 'HBQ1', 'HBA2',
        'FTH1', 'FTL', 'FTH1-1', 'FTH1-2', 'FTL-1', 'FTL-2', 'FTL-3', 'FTL-4', 'FTL-5',
        'ALAS2', 'CA1', 'CA2', 'SLC4A1'
    ]
    # Make them all uppercase to be safe
    rbc_markers = [m.upper() for m in rbc_markers]
    
    clusters_to_remove = []
    groups = adata_immune.uns['rank_genes_groups']['names'].dtype.names
    for group in groups:
        top_genes = list(adata_immune.uns['rank_genes_groups']['names'][group][:15])
        overlap = [g for g in top_genes if g in rbc_markers]
        if overlap:
            print(f"  ⚠ Cluster {group}: RBC markers ({overlap}) → REMOVING")
            clusters_to_remove.append(group)

    # Restore var_names
    if 'original_id' in adata_immune.var:
        adata_immune.var_names = current_names

    if clusters_to_remove:
        adata_immune = adata_immune[~adata_immune.obs['leiden'].isin(clusters_to_remove)].copy()
        print(f"  Removed {len(clusters_to_remove)} residual RBC clusters. Cells: {adata_immune.n_obs}")
        adata_immune.X = adata_immune.layers['counts'].copy()
        sc.pp.normalize_total(adata_immune, target_sum=1e4)
        sc.pp.log1p(adata_immune)
        sc.pp.filter_genes(adata_immune, min_cells=1)
        sc.pp.highly_variable_genes(adata_immune, n_top_genes=2000, flavor='seurat')
        sc.tl.pca(adata_immune, svd_solver='arpack')
        sc.pp.neighbors(adata_immune, n_neighbors=15, n_pcs=30)
        sc.tl.umap(adata_immune, min_dist=0.3, random_state=RANDOM_SEED)
        sc.tl.leiden(adata_immune, resolution=0.5, random_state=RANDOM_SEED)
    else:
        print("  No residual RBC clusters found.")
        sc.tl.umap(adata_immune, min_dist=0.3, random_state=RANDOM_SEED)

    return adata_immune, rbc_cluster





def run_deg(adata, label="", top_n=200):
    """Wilcoxon DEG analysis."""
    print(f"\n--- DEG Analysis ({label}) ---")
    sc.tl.rank_genes_groups(adata, 'leiden', method='wilcoxon', n_genes=top_n)
    result = adata.uns['rank_genes_groups']
    groups = result['names'].dtype.names

    rows = []
    for group in groups:
        for i in range(min(top_n, len(result['names'][group]))):
            rows.append({
                'Cluster': group,
                'Gene_ID': result['names'][group][i],
                'logfoldchange': result['logfoldchanges'][group][i],
                'pval_adj': result['pvals_adj'][group][i],
                'score': result['scores'][group][i],
            })
    df = pd.DataFrame(rows)
    print(f"  {df['Gene_ID'].nunique()} unique DEGs across {len(groups)} clusters")
    return df


# ══════════════════════════════════════════════════════════════════════════
#  Build AnnData Objects
# ══════════════════════════════════════════════════════════════════════════

def build_streaming_object(meta_df, id_to_name):
    """Load WL-1/WL-2 Union v1 Streaming CellRanger outputs."""
    print("\n" + "▓" * 60)
    print("  UNION v1 STREAMING (BRAKER + Evo2 Novel)")
    print("▓" * 60)

    adatas = []
    for sample in SAMPLES:
        folder = UNION_FOLDER_MAP[sample]
        h5 = os.path.join(COUNTS_DIR, folder, "outs", "filtered_feature_bc_matrix.h5")
        if not os.path.exists(h5):
            raise FileNotFoundError(
                f"FATAL: Missing CellRanger output for {sample}: {h5}\n"
                f"  Both arms MUST have the same samples for a fair comparison.\n"
                f"  Run CellRanger count for this sample before proceeding."
            )

        ad = sc.read_10x_h5(h5)
        ad.var_names_make_unique()
        ad.obs['sample'] = sample
        ad.var['original_symbol'] = ad.var_names.tolist()
        if 'gene_ids' in ad.var.columns:
            ad.var['original_id'] = ad.var['gene_ids'].astype(str).tolist()
        else:
            ad.var['original_id'] = ad.var_names.tolist()
        ad.obs_names_make_unique()

        if sample in meta_df.index:
            sample_meta = meta_df.loc[sample]
            sample_meta = sample_meta.iloc[0] if isinstance(sample_meta, pd.DataFrame) else sample_meta
            for col in meta_df.columns:
                ad.obs[col] = sample_meta[col]

        clean_names = ad.var_names.str.replace(r'-\d+$', '', regex=True)
        new_names = []
        for cn, orig in zip(clean_names, ad.var_names):
            mapped = id_to_name.get(cn)
            if mapped:
                new_names.append(str(mapped))
            else:
                new_names.append(orig)
        ad.var_names = new_names
        ad.var_names_make_unique()

        # Store FAISS annotation as metadata (not in var_names)
        faiss_annot = []
        for cn in clean_names:
            mapped = id_to_name.get(cn, '')
            faiss_annot.append(mapped)
        ad.var['faiss_annotation'] = faiss_annot

        adatas.append(ad)
        print(f"  ✓ Loaded {sample}: {ad.n_obs} cells × {ad.n_vars} genes")

    adata = sc.concat(adatas, join='outer', merge='same')
    adata.var_names_make_unique()
    adata.obs_names_make_unique()
    return cluster_and_preprocess(adata, label="Ensembl+Evo2")



def build_ensembl_object(meta_df):
    """Load WL-1/WL-2 Ensembl CellRanger outputs."""
    print("\n" + "▓" * 60)
    print("  ENSEMBL ANNOTATION")
    print("▓" * 60)

    adatas = []
    for sample in SAMPLES:
        folder = ENSEMBL_FOLDER_MAP[sample]
        h5 = os.path.join(COUNTS_DIR, folder, "outs", "filtered_feature_bc_matrix.h5")
        if not os.path.exists(h5):
            raise FileNotFoundError(
                f"FATAL: Missing CellRanger output for {sample}: {h5}\n"
                f"  Both arms MUST have the same samples for a fair comparison.\n"
                f"  Run CellRanger count for this sample before proceeding."
            )

        ad = sc.read_10x_h5(h5)
        ad.var_names_make_unique()
        ad.obs['sample'] = sample
        ad.var['original_symbol'] = ad.var_names.tolist()
        if 'gene_ids' in ad.var.columns:
            ad.var['original_id'] = ad.var['gene_ids'].astype(str).tolist()
        else:
            ad.var['original_id'] = ad.var_names.tolist()

        if sample in meta_df.index:
            sample_meta = meta_df.loc[sample]
            sample_meta = sample_meta.iloc[0] if isinstance(sample_meta, pd.DataFrame) else sample_meta
            for col in meta_df.columns:
                ad.obs[col] = sample_meta[col]

        adatas.append(ad)
        print(f"  ✓ Loaded {sample}: {ad.n_obs} cells × {ad.n_vars} genes")

    adata = sc.concat(adatas, join='outer', merge='same')
    adata.var_names_make_unique()
    return cluster_and_preprocess(adata, label="Ensembl")


# ══════════════════════════════════════════════════════════════════════════
#  Figures
# ══════════════════════════════════════════════════════════════════════════

def plot_side_by_side_umap(ad1, ad2, label1, label2, suffix="global"):
    """Side-by-side UMAP."""
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))
    n1 = len(sorted(ad1.obs['leiden'].astype(str).unique(), key=int))
    n2 = len(sorted(ad2.obs['leiden'].astype(str).unique(), key=int))
    sc.pl.umap(
        ad1, color='leiden', ax=axes[0], show=False, title=label1,
        palette=DARK_PASTEL_PALETTE[:n1], frameon=False
    )
    sc.pl.umap(
        ad2, color='leiden', ax=axes[1], show=False, title=label2,
        palette=DARK_PASTEL_PALETTE[:n2], frameon=False
    )
    plt.tight_layout()
    out = os.path.join(OUTPUT_DIR, f"umap_comparison_{suffix}.png")
    fig.savefig(out, dpi=150, bbox_inches='tight')
    shutil.copy2(out, os.path.join(RESULTS_COMPARE_DIR, os.path.basename(out)))
    plt.close(fig)
    print(f"  📊 {out}")


def plot_qc_comparison(ad1_g, ad2_g, ad1_i, ad2_i):
    """Bar charts comparing key QC metrics."""
    metrics = ['Total Cells', 'Genes (post-QC)', 'Immune Cells']
    streaming_vals = [ad1_g.n_obs, ad1_g.n_vars, ad1_i.n_obs]
    ensembl_vals   = [ad2_g.n_obs, ad2_g.n_vars, ad2_i.n_obs]

    fig, axes = plt.subplots(1, 3, figsize=(14, 5))
    for i, (m, sv, ev) in enumerate(zip(metrics, streaming_vals, ensembl_vals)):
        axes[i].bar(['Ensembl+Evo2', 'Ensembl'], [sv, ev],
                     color=['#4C72B0', '#DD8452'])
        axes[i].set_title(m, fontsize=13, fontweight='bold')
        axes[i].bar_label(axes[i].containers[0], fmt='%d')
    plt.suptitle("QC Comparison: Ensembl+Evo2 vs Ensembl", fontsize=14, fontweight='bold')
    plt.tight_layout()
    out = os.path.join(OUTPUT_DIR, "qc_comparison.png")
    fig.savefig(out, dpi=150, bbox_inches='tight')
    plt.close(fig)
    print(f"  📊 {out}")


def plot_cluster_composition(ad1, ad2, suffix="immune"):
    """Per-cluster cell count comparison."""
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    for ax, ad, title in [(axes[0], ad1, "Ensembl+Evo2"), (axes[1], ad2, "Ensembl")]:
        counts = ad.obs['leiden'].value_counts().sort_index()
        palette = DARK_PASTEL_PALETTE[:len(counts)]
        ax.bar(counts.index.astype(str), counts.values, color=palette)
        ax.set_title(f"{title} — {suffix.capitalize()}", fontweight='bold')
        ax.set_xlabel("Cluster")
        ax.set_ylabel("Cells")
        ax.bar_label(ax.containers[0], fmt='%d')
    plt.tight_layout()
    out = os.path.join(OUTPUT_DIR, f"cluster_composition_{suffix}.png")
    fig.savefig(out, dpi=150, bbox_inches='tight')
    plt.close(fig)
    print(f"  📊 {out}")


def analyze_shared_genes(ad_stream, ad_ensembl):
    """Analyze gene overlap and unique recovery between references."""
    print("\n" + "="*60)
    print("  GENE OVERLAP ANALYSIS")
    print("="*60)

    # We use original_id to correctly count regardless of mapped human names
    stream_genes = set(ad_stream.var_names)
    ensembl_genes = set(ad_ensembl.var_names)
    stream_enspmag = {g for g in ad_stream.var['original_id'] if str(g).startswith('ENSPMAG')}
    ensembl_enspmag = {g for g in ad_ensembl.var['original_id'] if str(g).startswith('ENSPMAG')}

    shared = stream_enspmag & ensembl_enspmag
    stream_only = stream_enspmag - ensembl_enspmag
    ensembl_only = ensembl_enspmag - stream_enspmag

    stream_braker = {g for g in ad_stream.var['original_id'] if not str(g).startswith('ENSPMAG') and not str(g).startswith('Evo2_')}
    stream_evo2_unnamed = {g for g in ad_stream.var['original_id'] if str(g).startswith('Evo2_')}

    print(f"  Ensembl+Evo2 total genes:     {len(stream_genes)}")
    print(f"    → ENSPMAG-mapped:        {len(stream_enspmag)}")
    print(f"    → BRAKER-named:          {len(stream_braker)}")
    print(f"    → Evo2 (unmapped):       {len(stream_evo2_unnamed)}")
    print(f"  Ensembl total genes:       {len(ensembl_genes)}")
    print(f"    → ENSPMAG IDs:           {len(ensembl_enspmag)}")
    print(f"  Shared ENSPMAG genes:      {len(shared)}")
    print(f"  Ensembl+Evo2-only ENSPMAG:    {len(stream_only)}")
    print(f"  Ensembl-only ENSPMAG:      {len(ensembl_only)}")

    # Venn-style bar plot
    fig, ax = plt.subplots(figsize=(10, 5))
    categories = ['Shared\nENSPMAG', 'Ensembl+Evo2-only\nENSPMAG', 'Ensembl-only\nENSPMAG',
                  'BRAKER\n(named)', 'Evo2\n(novel)']
    values = [len(shared), len(stream_only), len(ensembl_only),
              len(stream_braker), len(stream_evo2_unnamed)]
    colors = ['#2ecc71', '#3498db', '#e67e22', '#9b59b6', '#e74c3c']
    bars = ax.bar(categories, values, color=colors, edgecolor='white', linewidth=1.5)
    ax.bar_label(bars, fmt='%d', fontsize=11, fontweight='bold')
    ax.set_ylabel("Number of Genes", fontsize=12)
    ax.set_title("Gene Recovery: Ensembl+Evo2 vs Ensembl", fontsize=14, fontweight='bold')
    plt.tight_layout()
    out = os.path.join(OUTPUT_DIR, "gene_overlap_barplot.png")
    fig.savefig(out, dpi=150, bbox_inches='tight')
    plt.close(fig)
    print(f"  📊 {out}")

    return {
        'shared': shared, 'stream_only': stream_only, 'ensembl_only': ensembl_only,
        'stream_braker': stream_braker, 'stream_evo2': stream_evo2_unnamed
    }


def analyze_functional_categories(ad_stream_immune, ad_ensembl_immune, df_stream_markers, df_ensembl_markers):
    """
    Profile functional gene categories in each reference's immune DEGs.
    Focus on blood/immune biology keywords from the gene names.
    Now specifically splits out the Ensembl vs Evo2/BRAKER origins.
    """
    print("\n" + "="*60)
    print("  FUNCTIONAL GENE CATEGORY ANALYSIS")
    print("="*60)

    # Define functional gene categories relevant to whole blood
    functional_keywords = {
        'Adaptive / VLR': ['VLRA', 'VLRB', 'VLRC', 'vlr'],
        'Immunoglobulin': ['Ig', 'immunoglobulin', 'LRRNT'],
        'Complement': ['complement', 'C3', 'C1q', 'CFB', 'CFH', 'C4'],
        'Cytokine/Chemokine': ['interleukin', 'IL-', 'chemokine', 'CCL', 'CXCL', 'TNF', 'IFN'],
        'Toll-like / Innate': ['TLR', 'toll', 'NOD', 'NLRP', 'caspase', 'CASP'],
        'Transcription Factor': ['GATA', 'RUNX', 'PAX', 'IRF', 'NFKB', 'FOS', 'JUN', 'SOX', 'HOX'],
        'CD Markers': ['CD45', 'ptprc', 'CD3', 'CD4', 'CD8', 'CD19', 'CD34', 'CD83', 'CD22'],
    }

    # Helper to check origin
    ensembl_df = pd.read_csv(os.path.join(BASE_DIR, "final_annotation", "ensembl_consensus_annotation.csv"))
    evo2_df = pd.read_csv(os.path.join(BASE_DIR, "final_annotation", "evo2_consensus_annotation.csv"))
    
    ens_genes = set(ensembl_df['final_name'].dropna().str.upper())
    ens_ids = set(ensembl_df['ensembl_id'].dropna())
    
    evo_genes = set(evo2_df['final_name'].dropna().str.upper())
    evo_ids = set(evo2_df['braker_id'].dropna())
    
    results = {}
    
    # Analyze the Ensembl+Evo2 markers since they contain everything
    all_genes = df_stream_markers['Gene_ID'].unique()
    all_original = df_stream_markers['original_id'].unique() if 'original_id' in df_stream_markers.columns else []
    
    cat_to_source = {cat: {'Ensembl (Standard)': 0, 'Ensembl (ESM Rescued)': 0, 'BRAKER (Ab Initio)': 0, 'Evo2 (Novel)': 0} for cat in functional_keywords}

    for idx, row in df_stream_markers.iterrows():
        gene = row['Gene_ID']
        orig_id = row.get('original_id', gene)
        
        gene_str = str(gene).lower()
        matched_cat = None
        for cat, keywords in functional_keywords.items():
            for kw in keywords:
                if kw.lower() in gene_str:
                    matched_cat = cat
                    break
            if matched_cat:
                break
                
        if matched_cat:
            # Determine source
            source = 'Ensembl (Standard)'
            if str(orig_id).startswith('ENSPMAG'):
                # Check if it was purely structural rescue (no BLAST hit in Ensembl)
                match = ensembl_df[ensembl_df['ensembl_id'] == orig_id]
                if len(match) > 0 and pd.isna(match.iloc[0].get('human_hit')):
                    source = 'Ensembl (ESM Rescued)'
            elif str(orig_id).startswith('Evo2_'):
                source = 'Evo2 (Novel)'
            else:
                source = 'BRAKER (Ab Initio)'
                
            cat_to_source[matched_cat][source] += 1

    # Plot
    fig, ax = plt.subplots(figsize=(10, 6))
    
    cats = list(functional_keywords.keys())
    sources = ['Ensembl (Standard)', 'Ensembl (ESM Rescued)', 'BRAKER (Ab Initio)', 'Evo2 (Novel)']
    colors = ['#6B7FA8', '#C08974', '#7FA884', '#B57281'] # Dark pastels
    
    bottoms = np.zeros(len(cats))
    
    for i, source in enumerate(sources):
        values = [cat_to_source[cat][source] for cat in cats]
        ax.bar(cats, values, bottom=bottoms, label=source, color=colors[i], edgecolor='#333333', linewidth=1)
        bottoms += np.array(values)
        
    ax.set_xticklabels(cats, rotation=45, ha='right', fontsize=11)
    ax.set_ylabel("Number of Marker Genes", fontsize=12, fontweight='bold')
    ax.set_title("Functional Marker Origins in scRNA-seq", fontsize=14, fontweight='bold', pad=15)
    ax.legend(frameon=True, title="Annotation Source")
    ax.grid(axis='y', alpha=0.3)
    
    plt.tight_layout()
    out = os.path.join(OUTPUT_DIR, "functional_categories.png")
    fig.savefig(out, dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f"  📊 {out}")

    return cat_to_source


def plot_marker_dotplots(ad_stream_immune, ad_ensembl_immune):
    """Generate dotplots for known immune markers in both references."""
    print("\n--- Plotting Immune Marker DotPlots ---")

    # Ensembl markers (known IDs)
    ensembl_markers = {
        'T-like (VLRA)': [
            'ENSPMAG00000000943',  # VLRA diversity
            'ENSPMAG00000008102',  # regulator G protein
            'ENSPMAG00000001235',  # hck
        ],
        'B-like (VLRB/Ig)': [
            'ENSPMAG00000004069',  # VLRB
            'ENSPMAG00000009977',  # VLRB diversity
            'ENSPMAG00000004433',  # Ig domain
        ],
        'Pan-Immune': [
            'ENSPMAG00000003196',  # ptprc (CD45)
            'ENSPMAG00000009547',  # ptprc
        ],
        'RBC Check': [
            'ENSPMAG00000001587',  # globin 1
            'ENSPMAG00000007869',  # ferritin 1
        ],
    }

    # Plot for Ensembl
    valid = {}
    for cat, genes in ensembl_markers.items():
        v = [g for g in genes if g in ad_ensembl_immune.var_names]
        if v:
            valid[cat] = v
    if valid:
        sc.pl.dotplot(ad_ensembl_immune, var_names=valid, groupby='leiden',
                      standard_scale='var', dendrogram=True, cmap='Reds', show=False)
        out = os.path.join(OUTPUT_DIR, "ensembl_marker_dotplot.png")
        plt.savefig(out, dpi=150, bbox_inches='tight')
        plt.close()
        print(f"  📊 {out}")

    # Plot for Streaming — use the same ENSPMAG IDs (many Evo2 genes mapped to these)
    valid_stream = {}
    for cat, genes in ensembl_markers.items():
        v = [g for g in genes if g in ad_stream_immune.var_names]
        if v:
            valid_stream[cat] = v
    if valid_stream:
        sc.pl.dotplot(ad_stream_immune, var_names=valid_stream, groupby='leiden',
                      standard_scale='var', dendrogram=True, cmap='Blues', show=False)
        out = os.path.join(OUTPUT_DIR, "ensembl_plus_evo2_marker_dotplot.png")
        plt.savefig(out, dpi=150, bbox_inches='tight')
        plt.close()
        print(f"  📊 {out}")
    else:
        print("  ⚠ No shared ENSPMAG markers found in Streaming var_names for dotplot")


def analyze_novel_evo2_expression(ad_stream_immune, df_stream_markers):
    """
    Check which novel Evo2 features (via FAISS-mapped ENSPMAG IDs) appear
    in the top immune cell DEGs. This tells us if the new models are
    functionally relevant.
    """
    print("\n" + "="*60)
    print("  NOVEL Evo2 FEATURES IN IMMUNE DEGs")
    print("="*60)

    # Check which DEG genes came from novel Evo2 models
    deg_genes = set(df_stream_markers['Gene_ID'].values)
    novel_in_degs = set()
    import pandas as pd
    for g in deg_genes:
        if g in ad_stream_immune.var_names:
            orig = ad_stream_immune.var.loc[g, 'original_id']
            if isinstance(orig, pd.Series): orig = orig.iloc[0]
            if str(orig).startswith('Evo2_'):
                novel_in_degs.add(g)

    print(f"  Ensembl+Evo2 immune DEGs: {len(deg_genes)}")
    print(f"  Novel Evo2 features in DEGs: {len(novel_in_degs)}")

    if novel_in_degs:
        # Get details
        novel_deg_details = df_stream_markers[df_stream_markers['Gene_ID'].isin(novel_in_degs)].copy()
        novel_deg_details = novel_deg_details.sort_values('score', ascending=False)
        print(f"\n  Top 20 Novel Evo2 DEGs:")
        print(novel_deg_details.head(20).to_string(index=False))

        # Save
        out_csv = os.path.join(OUTPUT_DIR, "novel_evo2_immune_degs.csv")
        novel_deg_details.to_csv(out_csv, index=False)
        print(f"  📁 {out_csv}")

    return novel_in_degs


# ══════════════════════════════════════════════════════════════════════════
#  MAIN
# ══════════════════════════════════════════════════════════════════════════
def main():
    print("━" * 60)
    print("  Round 4: Ensembl+Evo2 vs Ensembl")
    print("  Samples: WL-1, WL-2 (whole blood controls)")
    print("━" * 60)

    # ── Setup ──
    meta_df = load_metadata()
    id_to_name = build_name_atlas()

    # ── Build Global Objects ──
    adata_stream_global = build_streaming_object(meta_df, id_to_name)
    adata_ensembl_global = build_ensembl_object(meta_df)

    # ── Global UMAPs ──
    plot_side_by_side_umap(adata_stream_global, adata_ensembl_global,
                           "Ensembl+Evo2", "Ensembl", suffix="global")

    # ── Gene Overlap Analysis ──
    gene_overlap = analyze_shared_genes(adata_stream_global, adata_ensembl_global)

    # ── Isolate Immune Cells ──
    adata_stream_immune, stream_rbc = isolate_immune_robust(adata_stream_global, label="Ensembl+Evo2")
    adata_ensembl_immune, ensembl_rbc = isolate_immune_robust(adata_ensembl_global, label="Ensembl")

    # ── Immune UMAPs ──
    plot_side_by_side_umap(adata_stream_immune, adata_ensembl_immune,
                           "Ensembl+Evo2 Immune", "Ensembl Immune", suffix="immune")

    # ── QC Comparison ──
    plot_qc_comparison(adata_stream_global, adata_ensembl_global,
                       adata_stream_immune, adata_ensembl_immune)

    # ── Cluster Composition ──
    plot_cluster_composition(adata_stream_immune, adata_ensembl_immune, suffix="immune")

    # ── DEG Analysis ──
    df_stream_markers = run_deg(adata_stream_immune, label="Ensembl+Evo2", top_n=200)
    df_ensembl_markers = run_deg(adata_ensembl_immune, label="Ensembl", top_n=200)

    # ── Marker DotPlots ──
    plot_marker_dotplots(adata_stream_immune, adata_ensembl_immune)

    # ── Functional Category Analysis ──
    func_results = analyze_functional_categories(
        adata_stream_immune, adata_ensembl_immune,
        df_stream_markers, df_ensembl_markers
    )

    # ── Novel Evo2 Features in Immune DEGs ──
    novel_degs = analyze_novel_evo2_expression(adata_stream_immune, df_stream_markers)

    # ── Save Marker Tables ──
    df_stream_markers.to_csv(os.path.join(OUTPUT_DIR, "ensembl_plus_evo2_immune_markers.csv"), index=False)
    df_ensembl_markers.to_csv(os.path.join(OUTPUT_DIR, "ensembl_immune_markers.csv"), index=False)

    # ── Summary Statistics ──
    summary = {
        'Metric': [
            'Total cells (global)',
            'Total genes (global, post-QC)',
            'RBC cluster removed',
            'Immune cells',
            'Immune Leiden clusters',
            'Unique DEG genes (top 50/cluster)',
            'Novel Evo2 features in DEGs',
        ],
        'Streaming_v1': [
            adata_stream_global.n_obs,
            adata_stream_global.n_vars,
            stream_rbc,
            adata_stream_immune.n_obs,
            adata_stream_immune.obs['leiden'].nunique(),
            df_stream_markers['Gene_ID'].nunique(),
            len(novel_degs),
        ],
        'Ensembl': [
            adata_ensembl_global.n_obs,
            adata_ensembl_global.n_vars,
            ensembl_rbc,
            adata_ensembl_immune.n_obs,
            adata_ensembl_immune.obs['leiden'].nunique(),
            df_ensembl_markers['Gene_ID'].nunique(),
            'N/A',
        ],
    }
    df_summary = pd.DataFrame(summary)
    summary_csv = os.path.join(OUTPUT_DIR, "comparison_summary.csv")
    df_summary.to_csv(summary_csv, index=False)
    print(f"\n  📁 Summary: {summary_csv}")
    print(f"\n{df_summary.to_string(index=False)}")

    # ── Save H5AD Objects ──
    adata_stream_immune.write(os.path.join(OUTPUT_DIR, "ensembl_plus_evo2_immune.h5ad"))
    adata_ensembl_immune.write(os.path.join(OUTPUT_DIR, "ensembl_immune.h5ad"))
    print(f"\n  💾 Saved AnnData objects to {OUTPUT_DIR}/")

    print("\n" + "━" * 60)
    print("  ✅ Round 4 Comparison Complete!")
    print("━" * 60)


if __name__ == '__main__':
    main()
