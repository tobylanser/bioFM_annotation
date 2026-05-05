"""
Quantify how much cluster interpretation depends on the rescue layer.

Outputs:
  - annotation_source_per_cluster.png
  - rescued_marker_burden.png
  - curated_module_scores.png
  - functional_validation_summary.png
  - cluster_marker_annotation_sources.csv
  - rescued_marker_burden_by_cluster.csv
  - curated_module_scores_by_cluster.csv
"""
import scanpy as sc
import pandas as pd
import numpy as np
import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
from PIL import Image
from pathlib import Path
import sys

CONFIG_DIR = Path(__file__).resolve().parents[1] / "configs"
sys.path.insert(0, str(CONFIG_DIR))

from paths import PROJECT_HOME

plt.rcParams.update({
    'font.size': 14,
    'axes.titlesize': 17,
    'axes.labelsize': 15,
    'xtick.labelsize': 14,
    'ytick.labelsize': 14,
    'legend.fontsize': 13,
})

BASE_DIR = PROJECT_HOME
ADATA_PATH = Path(
    os.environ.get(
        "ROUND4_H5AD",
        str(BASE_DIR / "RESULTS" / "data" / "round4_global_subsets" / "union_immune.h5ad"),
    )
)
OUTDIR = BASE_DIR / "RESULTS" / "figures" / "scrna_benchmarking"
TABLE_DIR = BASE_DIR / "RESULTS" / "tables"
N_TOP = 25

CELL_TYPE_MAP = {
    '0': 'T-like (VLRA-associated)',
    '1': 'B-like (VLRB-associated)',
    '2': 'Oxidative iron-handling',
    '3': 'Iron-associated VLR-linked',
    '4': 'Iron-associated B-like',
}

SOURCE_ORDER = [
    'Named by Ensembl',
    'ESM-2 Rescued',
    'Anonymous (ENSPMAG)',
    'Novel Evo2 Model',
]

SOURCE_COLORS = {
    'Named by Ensembl': '#5B6C8F',
    'ESM-2 Rescued': '#5E8B87',
    'Anonymous (ENSPMAG)': '#8E8E93',
    'Novel Evo2 Model': '#A07A5A',
}
CELL_TYPE_PALETTE = ['#5B6C8F', '#A06A7B', '#6FA8A8', '#5E8B87', '#8C6B58']
FIG5_DOTPLOT_FIGSIZE = (15.6, 8.2)


def pad_png_to_canvas(path, target_size):
    with Image.open(path) as im:
        if im.size == target_size:
            return
        padded = Image.new("RGB", target_size, "white")
        content = im.convert("RGB")
        x = max(0, (target_size[0] - content.width) // 2)
        y = max(0, (target_size[1] - content.height) // 2)
        padded.paste(content, (x, y))
        padded.save(path)


def _is_accession_like(value):
    if pd.isna(value):
        return True
    token = str(value).strip()
    if token == "" or token.lower() == "nan":
        return True
    return token.startswith("ENSPMAG") or token.startswith("Evo2_")


def classify_gene(var_name, var_row):
    gene_name = str(var_name)
    gene_id = str(var_row.get("gene_ids", var_name))
    original_symbol = var_row.get("original_symbol", "")
    original_id = var_row.get("original_id", gene_id)

    if gene_name.startswith("Evo2_") or gene_id.startswith("Evo2_") or str(original_id).startswith("Evo2_"):
        return "Novel Evo2 Model"

    if pd.isna(original_symbol):
        original_symbol_token = ""
    else:
        original_symbol_token = str(original_symbol).strip()
    original_symbol_missing = original_symbol_token == "" or original_symbol_token.lower() == "nan"
    original_symbol_is_anonymous = (
        original_symbol_missing
        or original_symbol_token.startswith("ENSPMAG")
        or original_symbol_token.startswith("Evo2_")
    )
    original_is_anonymous = original_symbol_is_anonymous
    if original_symbol_missing:
        original_is_anonymous = _is_accession_like(original_id)
    current_is_anonymous = _is_accession_like(gene_name)

    if gene_id.startswith("ENSPMAG"):
        if original_is_anonymous and not current_is_anonymous:
            return "ESM-2 Rescued"
        if original_is_anonymous and current_is_anonymous:
            return "Anonymous (ENSPMAG)"
    return "Named by Ensembl"


def resolve_gene(adata, token):
    if token in adata.var_names:
        return token
    if 'gene_ids' in adata.var.columns:
        matches = adata.var[adata.var['gene_ids'].astype(str).str.startswith(token)]
        if len(matches) > 0:
            return matches.index[0]
    return None


def build_curated_modules(adata):
    requested = {
        'T-like identity': [
            'PTPRC',
            'ENSPMAG00000000943',  # VLRA-associated rescued marker
            'ENSPMAG00000008102',  # RGS8-2
            'ENSPMAG00000001235',  # LYN
        ],
        'B-like identity': [
            'ENSPMAG00000004069',  # VLRB-associated rescued marker
            'ENSPMAG00000009977',  # VLRB-diversity-associated marker
            'ENSPMAG00000004433',  # IGSF6-2
            'ENSPMAG00000010309',  # LRRNT-associated rescued marker
        ],
        'Iron handling': ['NCOA4', 'FTH1', 'FTL-1', 'FTL-3', 'FTL-4'],
        'Complement / innate': ['CFI', 'C1QB', 'C1R', 'TLR4', 'TLR3-2'],
        'Stress response': ['mif', 'prdx1', 'prdx5', 'hspa5', 'hsp90aa1.2'],
    }
    modules = {}
    for module, genes in requested.items():
        resolved = []
        for gene in genes:
            var_name = resolve_gene(adata, gene)
            if var_name is not None and var_name not in resolved:
                resolved.append(var_name)
        if len(resolved) >= 2:
            modules[module] = resolved
    return modules


def main():
    print("Loading Hybrid immune AnnData...")
    adata = sc.read_h5ad(ADATA_PATH)
    OUTDIR.mkdir(parents=True, exist_ok=True)
    TABLE_DIR.mkdir(parents=True, exist_ok=True)

    adata.var['annotation_source'] = [
        classify_gene(name, adata.var.loc[name]) for name in adata.var_names
    ]
    adata.obs['cell_type'] = adata.obs['leiden'].map(CELL_TYPE_MAP)

    print("Running rank_genes_groups...")
    sc.tl.rank_genes_groups(adata, groupby='leiden', method='wilcoxon', n_genes=50)

    cluster_labels = sorted(adata.obs['leiden'].unique(), key=int)
    records = []
    for cl in cluster_labels:
        names = adata.uns['rank_genes_groups']['names'][cl][:N_TOP]
        pvals = adata.uns['rank_genes_groups']['pvals_adj'][cl][:N_TOP]
        scores = adata.uns['rank_genes_groups']['scores'][cl][:N_TOP]
        for gene, pval, score in zip(names, pvals, scores):
            records.append({
                'cluster': cl,
                'cell_type': CELL_TYPE_MAP[cl],
                'gene': gene,
                'score': score,
                'pval_adj': pval,
                'annotation_source': adata.var.loc[gene, 'annotation_source'],
            })
    marker_df = pd.DataFrame(records)
    marker_df.to_csv(OUTDIR / "cluster_marker_annotation_sources.csv", index=False)

    pivot = marker_df.groupby(['cluster', 'annotation_source']).size().unstack(fill_value=0)
    for src in SOURCE_ORDER:
        if src not in pivot.columns:
            pivot[src] = 0
    pivot = pivot[SOURCE_ORDER]

    # Supplementary-style provenance plot
    fig, ax = plt.subplots(figsize=(10.4, 6.2))
    x = np.arange(len(cluster_labels))
    bottom = np.zeros(len(cluster_labels))
    present_sources = [src for src in SOURCE_ORDER if pivot[src].sum() > 0]
    for src in present_sources:
        vals = pivot[src].values
        ax.bar(
            x, vals, bottom=bottom, color=SOURCE_COLORS[src], width=0.65,
            edgecolor='white', linewidth=0.5, label=src
        )
        bottom += vals
    ax.set_xticks(x)
    ax.set_xticklabels([CELL_TYPE_MAP[cl] for cl in cluster_labels], rotation=15, ha='right')
    ax.set_ylabel(f"Top {N_TOP} markers")
    ax.set_title("Annotation support for cluster-defining markers")
    ax.legend(framealpha=0.95, fontsize=10.5)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    plt.tight_layout()
    plt.savefig(OUTDIR / "annotation_source_per_cluster.png", dpi=300, bbox_inches='tight')
    plt.close(fig)

    burden_df = pd.DataFrame({
        'cluster': cluster_labels,
        'cell_type': [CELL_TYPE_MAP[cl] for cl in cluster_labels],
        'rescued_markers': [int(pivot.loc[cl, 'ESM-2 Rescued']) for cl in cluster_labels],
        'anonymous_markers': [int(pivot.loc[cl, 'Anonymous (ENSPMAG)']) for cl in cluster_labels],
        'top_markers': N_TOP,
    })
    burden_df['rescued_pct'] = 100 * burden_df['rescued_markers'] / burden_df['top_markers']
    burden_df['rescue_or_anonymous_pct'] = 100 * (
        burden_df['rescued_markers'] + burden_df['anonymous_markers']
    ) / burden_df['top_markers']
    burden_df.to_csv(OUTDIR / "rescued_marker_burden_by_cluster.csv", index=False)
    cluster_palette = CELL_TYPE_PALETTE[:len(burden_df)]

    fig, ax = plt.subplots(figsize=(9.0, 5.6))
    sns.barplot(
        data=burden_df,
        x='cell_type',
        y='rescued_pct',
        hue='cell_type',
        palette=cluster_palette,
        dodge=False,
        legend=False,
        ax=ax,
    )
    for i, row in burden_df.iterrows():
        ax.text(i, row['rescued_pct'] + 1.2, f"{int(row['rescued_markers'])}/{N_TOP}",
                ha='center', va='bottom', fontsize=12, fontweight='bold')
    ax.set_ylim(0, max(55, burden_df['rescued_pct'].max() + 8))
    ax.set_ylabel(f"ESM-2 rescued markers among top {N_TOP} (%)")
    ax.set_xlabel("")
    ax.set_title("Rescued-marker burden by immune cluster", fontsize=15.5, fontweight='bold')
    ax.tick_params(axis='x', rotation=15, labelsize=13)
    ax.tick_params(axis='y', labelsize=13)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    plt.tight_layout()
    plt.savefig(OUTDIR / "rescued_marker_burden.png", dpi=300, bbox_inches='tight')
    plt.close(fig)

    modules = build_curated_modules(adata)
    module_gene_records = []
    for module, genes in modules.items():
        for gene in genes:
            module_gene_records.append({'module': module, 'gene': gene})
        sc.tl.score_genes(adata, gene_list=genes, score_name=f"{module}_score", use_raw=False)

    module_gene_df = pd.DataFrame(module_gene_records)
    module_gene_df.to_csv(OUTDIR / "curated_module_gene_membership.csv", index=False)
    module_gene_df.to_csv(TABLE_DIR / "supplementary_table_s4_curated_module_gene_membership.csv", index=False)

    module_summary = (
        module_gene_df.groupby("module", sort=False)["gene"]
        .apply(lambda genes: ", ".join(genes))
        .reset_index(name="genes")
    )
    module_summary["n_genes"] = module_summary["genes"].str.count(",") + 1
    module_summary.to_csv(TABLE_DIR / "supplementary_table_s4_curated_module_gene_sets.csv", index=False)

    module_cols = [f"{module}_score" for module in modules]
    module_scores = adata.obs[['leiden', 'cell_type'] + module_cols].copy()
    module_means = module_scores.groupby(
        ['leiden', 'cell_type'], sort=False, observed=True
    )[module_cols].mean()
    module_means.columns = list(modules.keys())
    module_means = module_means.reset_index()
    module_means.to_csv(OUTDIR / "curated_module_scores_by_cluster.csv", index=False)

    heatmap_df = module_means.sort_values('leiden').set_index('cell_type')[list(modules.keys())]
    heatmap_scaled = heatmap_df.apply(
        lambda col: (col - col.min()) / (col.max() - col.min()) if col.max() > col.min() else col * 0,
        axis=0
    )

    fig, ax = plt.subplots(figsize=FIG5_DOTPLOT_FIGSIZE)
    hm = sns.heatmap(
        heatmap_scaled,
        cmap='Blues',
        vmin=0,
        vmax=1,
        linewidths=0.5,
        linecolor='white',
        cbar_kws={'label': 'Relative module score'},
        ax=ax,
    )
    ax.set_title("Compact curated functional modules", fontsize=19.0, fontweight='bold')
    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.tick_params(axis='x', rotation=20, labelsize=16)
    ax.tick_params(axis='y', rotation=0, labelsize=16)
    cbar = hm.collections[0].colorbar
    cbar.ax.tick_params(labelsize=15)
    cbar.set_label('Relative module score', size=16)
    plt.tight_layout()
    plt.savefig(OUTDIR / "curated_module_scores.png", dpi=300)
    plt.close(fig)

    dotplot_path = OUTDIR / "celltype_annotation_dotplot.png"
    module_score_path = OUTDIR / "curated_module_scores.png"
    if dotplot_path.exists():
        with Image.open(dotplot_path) as dotplot_im:
            pad_png_to_canvas(module_score_path, dotplot_im.size)
            print(f"Padded {module_score_path} to match {dotplot_path}: {dotplot_im.size}")

    fig, axes = plt.subplots(1, 2, figsize=(17.8, 6.8), gridspec_kw={'width_ratios': [0.9, 1.55]})

    sns.barplot(
        data=burden_df,
        x='cell_type',
        y='rescued_pct',
        hue='cell_type',
        palette=cluster_palette,
        dodge=False,
        legend=False,
        ax=axes[0],
    )
    for i, row in burden_df.iterrows():
        axes[0].text(i, row['rescued_pct'] + 1.0, f"{int(row['rescued_markers'])}/{N_TOP}",
                     ha='center', va='bottom', fontsize=12.5, fontweight='bold')
    axes[0].set_ylim(0, max(55, burden_df['rescued_pct'].max() + 8))
    axes[0].set_ylabel(f"Rescued markers (%)", fontsize=14.5)
    axes[0].set_xlabel("")
    axes[0].set_title("Annotation dependence", fontsize=16.5, fontweight='bold')
    axes[0].tick_params(axis='x', rotation=20, labelsize=13)
    axes[0].tick_params(axis='y', labelsize=13)
    axes[0].spines['top'].set_visible(False)
    axes[0].spines['right'].set_visible(False)

    sns.heatmap(
        heatmap_scaled,
        cmap='Blues',
        vmin=0,
        vmax=1,
        linewidths=0.5,
        linecolor='white',
        cbar_kws={'shrink': 0.95, 'label': 'Relative module score'},
        ax=axes[1],
    )
    axes[1].set_title("Curated modules", fontsize=16.5, fontweight='bold')
    axes[1].set_xlabel("")
    axes[1].set_ylabel("")
    axes[1].tick_params(axis='x', rotation=20, labelsize=13)
    axes[1].tick_params(axis='y', rotation=0, labelsize=13)

    plt.tight_layout()
    plt.savefig(OUTDIR / "functional_validation_summary.png", dpi=300, bbox_inches='tight')
    plt.close(fig)

    print("Saved annotation provenance, burden, module, and combined summary figures.")
    print(burden_df[['cell_type', 'rescued_markers', 'rescued_pct']])
    print("Modules used:")
    for module, genes in modules.items():
        print(f"  {module}: {', '.join(genes)}")


if __name__ == "__main__":
    main()
