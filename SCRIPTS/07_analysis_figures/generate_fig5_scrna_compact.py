import scanpy as sc
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path
import sys

CONFIG_DIR = Path(__file__).resolve().parents[1] / "configs"
sys.path.insert(0, str(CONFIG_DIR))

from paths import PROJECT_HOME

BASE_DIR = PROJECT_HOME
H5AD = BASE_DIR / "RESULTS" / "data" / "ensembl_plus_evo2_vs_ensembl" / "ensembl_plus_evo2_immune.h5ad"
OUT_DIR = BASE_DIR / "RESULTS" / "figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)
OUT_PATH = OUT_DIR / "fig4_scrna_seq_validation.png"

# Palette
CLUSTER_PALETTE = {
    '0': '#6B7FA8',  # T-like
    '1': '#B57281',  # B-like
    '2': '#6FA8A8',  # Transitional L/M
    '3': '#5B7C99',  # T-like (alt shade)
    '4': '#6FA8A8',  # Transitional L/M
}

CLUSTER_LABELS = {
    '0': 'C0 T-like',
    '1': 'C1 B-like',
    '2': 'C2 Trans L/M',
    '3': 'C3 T-like',
    '4': 'C4 Trans L/M',
}

PHAGO_MARKERS = ['mif', 'CFI', 'NCOA4', 'prdx1', 'FTH1', 'FTL-3', 'FTL-4']


def get_top_markers(adata, n=5):
    if 'rank_genes_groups' not in adata.uns:
        return []
    rg = adata.uns['rank_genes_groups']
    clusters = rg['names'].dtype.names
    top = []
    for cl in clusters:
        names = list(rg['names'][cl][:n])
        top.extend(names)
    # de-duplicate while preserving order
    seen = set()
    ordered = []
    for g in top:
        if g not in seen:
            ordered.append(g)
            seen.add(g)
    return ordered


def plot_fig():
    print("Loading", H5AD)
    adata = sc.read(H5AD)

    if 'leiden' not in adata.obs:
        raise RuntimeError("leiden clustering not found in adata.obs")

    # Ensure categorical ordering
    adata.obs['leiden'] = adata.obs['leiden'].astype(str)
    adata.obs['cluster_label'] = adata.obs['leiden'].map(CLUSTER_LABELS)
    adata.obs['cluster_label'] = pd.Categorical(
        adata.obs['cluster_label'],
        categories=[CLUSTER_LABELS[str(i)] for i in sorted(map(int, adata.obs['leiden'].unique()))],
        ordered=True
    )

    fig = plt.figure(figsize=(18, 12))
    gs = fig.add_gridspec(2, 2, hspace=0.35, wspace=0.3)

    # Panel A: UMAP with labels
    ax_umap = fig.add_subplot(gs[0, 0])
    sc.pl.umap(
        adata,
        color='leiden',
        palette=[CLUSTER_PALETTE[c] for c in sorted(adata.obs['leiden'].unique())],
        ax=ax_umap,
        show=False,
        frameon=False,
        title='A: Immune Subclusters'
    )

    # Add centroid labels
    if 'X_umap' in adata.obsm:
        umap = adata.obsm['X_umap']
        for cl in sorted(adata.obs['leiden'].unique()):
            mask = adata.obs['leiden'] == cl
            if mask.sum() == 0:
                continue
            cx, cy = umap[mask].mean(axis=0)
            ax_umap.text(
                cx, cy, CLUSTER_LABELS.get(cl, cl),
                fontsize=9, weight='bold', color='#222222',
                ha='center', va='center',
                bbox=dict(boxstyle='round,pad=0.2', fc='white', ec='#333333', alpha=0.8)
            )

    # Panel B: Top markers dotplot
    ax_dot = fig.add_subplot(gs[0, 1])
    top_markers = get_top_markers(adata, n=5)
    top_markers = [m for m in top_markers if m in adata.var_names]
    if top_markers:
        sc.pl.dotplot(
            adata,
            var_names=top_markers,
            groupby='leiden',
            swap_axes=True,
            standard_scale='var',
            show=False,
            ax=ax_dot,
            color_map='RdBu_r'
        )
        ax_dot.set_title('B: Top Markers per Cluster', loc='left', fontsize=12, fontweight='bold')
    else:
        ax_dot.axis('off')
        ax_dot.text(0.5, 0.5, 'Top markers unavailable', ha='center', va='center')

    # Panel C: Discovery source per cluster (Ensembl vs Evo2)
    ax_bar = fig.add_subplot(gs[1, 0])
    gene_ids = adata.var['gene_ids'].astype(str)
    is_ensembl = gene_ids.str.startswith('ENSPMAG')
    source = np.where(is_ensembl, 'Ensembl', 'Evo2')
    adata.var['source'] = source

    rows = []
    for cl in sorted(adata.obs['leiden'].unique()):
        idx = adata.obs['leiden'] == cl
        X = adata[idx].X
        mean_exp = np.asarray(X.mean(axis=0)).ravel()
        expressed = mean_exp > 0.05
        src_counts = pd.Series(adata.var['source'][expressed]).value_counts()
        total = src_counts.sum() if src_counts.sum() > 0 else 1
        for s in ['Ensembl', 'Evo2']:
            rows.append({
                'cluster': cl,
                'source': s,
                'pct': 100 * (src_counts.get(s, 0) / total)
            })

    bar_df = pd.DataFrame(rows)
    sns.barplot(
        data=bar_df,
        x='cluster', y='pct', hue='source',
        palette={'Ensembl': '#6B7FA8', 'Evo2': '#B57281'},
        ax=ax_bar
    )
    ax_bar.set_title('C: Expressed Genes by Source', loc='left', fontsize=12, fontweight='bold')
    ax_bar.set_xlabel('Cluster')
    ax_bar.set_ylabel('% of Expressed Genes')
    ax_bar.legend(title='', frameon=True, loc='upper right')
    ax_bar.grid(axis='y', alpha=0.3)

    # Panel D: Phagocytic / iron-recycling markers
    ax_ph = fig.add_subplot(gs[1, 1])
    markers = [m for m in PHAGO_MARKERS if m in adata.var_names]
    if markers:
        sc.pl.dotplot(
            adata,
            var_names=markers,
            groupby='leiden',
            swap_axes=True,
            standard_scale='var',
            show=False,
            ax=ax_ph,
            color_map='magma_r'
        )
        ax_ph.set_title('D: Phagocytic / Iron-Recycling Markers', loc='left', fontsize=12, fontweight='bold')
    else:
        ax_ph.axis('off')
        ax_ph.text(0.5, 0.5, 'Markers unavailable', ha='center', va='center')

    plt.tight_layout()
    plt.savefig(OUT_PATH, dpi=300, bbox_inches='tight')
    print("Saved", OUT_PATH)


if __name__ == '__main__':
    plot_fig()
