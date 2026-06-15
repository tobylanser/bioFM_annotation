"""
Final cell type annotation emphasizing marker programs rather than untested cell behavior.
Doublet/ambient analysis supports these as genuine mixed-function immune states.
"""
import scanpy as sc
import pandas as pd
import numpy as np
import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from pathlib import Path
import shutil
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
RESULTS_DIR = BASE_DIR / "RESULTS"
SCRNA_FIG_DIR = RESULTS_DIR / "figures" / "scrna_benchmarking"
ROUND4_H5AD = Path(
    os.environ.get(
        "ROUND4_H5AD",
        "/dartfs-hpc/scratch/f007z2t/lamprey_annotation/final_annotation/round4_ensembl_plus_evo2_vs_ensembl/ensembl_plus_evo2_immune.h5ad",
    )
)

print("Loading AnnData...")
adata = sc.read_h5ad(ROUND4_H5AD)


def resolve_token(token):
    if token in adata.var_names:
        return token
    if 'gene_ids' in adata.var.columns:
        matches = adata.var[adata.var['gene_ids'].astype(str).str.startswith(token)]
        if len(matches) > 0:
            return matches.index[0]
    for candidate in adata.var_names:
        if str(candidate).upper() == str(token).upper():
            return candidate
    return None

# === FINAL CELL TYPE ASSIGNMENTS ===
cell_type_map = {
    '0': 'T-like (VLRA-associated)',
    '1': 'B-like (VLRB-associated)',
    '2': 'Oxidative iron-handling',
    '3': 'Iron-associated VLR-linked',
    '4': 'Iron-associated B-like\n(VLRB⁺/MIF⁺)',
}
# Short labels for dot plot y-axis
short_map = {
    '0': 'T-like',
    '1': 'B-like',
    '2': 'Oxidative iron-handling',
    '3': 'Iron-associated VLR-linked',
    '4': 'Iron-associated B-like',
}
dotplot_row_map = {
    '0': 'Cl0  T-like',
    '1': 'Cl1  B-like',
    '2': 'Cl2  Oxidative iron-handling',
    '3': 'Cl3  Iron-associated VLR-linked',
    '4': 'Cl4  Iron-associated B-like',
}

adata.obs['cell_type'] = adata.obs['leiden'].map(cell_type_map)

# Map user ENSPMAG markers to var_names
enspmag_markers = {
    'ENSPMAG00000003196': ('PTPRC', 'Pan-leukocyte'),
    'ENSPMAG00000000943': ('VLRA div.', 'T-like'),
    'ENSPMAG00000008102': ('Reg. G prot.', 'T-like'),
    'ENSPMAG00000001235': ('HCK', 'T-like'),
    'ENSPMAG00000004069': ('VLRB', 'B-like'),
    'ENSPMAG00000009977': ('VLRB div.', 'B-like'),
    'ENSPMAG00000004433': ('Ig domain', 'B-like'),
    'ENSPMAG00000010309': ('LRRNT', 'B-like'),
    'ENSPMAG00000001587': ('Globin 1', 'Erythroid'),
    'ENSPMAG00000007869': ('Ferritin 1', 'Erythroid'),
}

var_lookup = {}
for enspmag, (display, group) in enspmag_markers.items():
    resolved = resolve_token(enspmag)
    if resolved is not None:
        var_lookup[resolved] = (display, group)


def _dot_size_to_area(dp, values):
    values = np.asarray(values, dtype=float)
    if dp.dot_min != 0 or dp.dot_max != 1:
        dot_range = dp.dot_max - dp.dot_min
        scaled = (values - dp.dot_min) / dot_range
    else:
        scaled = values
    scaled = np.clip(scaled, 0, 1)
    return scaled ** dp.size_exponent * (dp.largest_dot - dp.smallest_dot) + dp.smallest_dot


FIG5_DOTPLOT_FIGSIZE = (15.6, 8.2)


def save_dotplot_with_vertical_legends(dp, out_path, colorbar_title, size_title, show_group_labels=True):
    dp.legend(show=False)
    dp.get_axes()

    fig = dp.fig
    fig.set_size_inches(*FIG5_DOTPLOT_FIGSIZE, forward=True)
    ax = dp.ax_dict["mainplot_ax"]
    pos = ax.get_position()
    gene_labels = [label.get_text() for label in ax.get_xticklabels()]
    tick_positions = ax.get_xticks()
    bottom_extra = 0.13
    left_extra = 0.18
    right_extra = 0.10
    ax.set_position([
        pos.x0 + left_extra,
        pos.y0 + bottom_extra,
        pos.width - left_extra - right_extra,
        pos.height - bottom_extra,
    ])

    ax.set_xticks(tick_positions)
    ax.set_xticklabels([])
    ax.tick_params(axis='x', bottom=True, top=False, labelbottom=False, labeltop=False, pad=8)
    gene_label_artists = []
    for xpos, label in zip(tick_positions, gene_labels):
        gene_label_artists.append(
            ax.text(
                xpos,
                -0.08,
                label,
                transform=ax.get_xaxis_transform(),
                rotation=45,
                ha='right',
                va='top',
                fontsize=17,
                color='black',
                clip_on=False,
            )
        )
    ax.tick_params(axis='y', labelsize=18)
    for label in ax.get_yticklabels():
        label.set_rotation(0)
        label.set_ha('right')
        label.set_va('center')
    if "gene_group_ax" in dp.ax_dict:
        top_ax = dp.ax_dict["gene_group_ax"]
        top_pos = top_ax.get_position()
        top_ax.set_position([
            top_pos.x0 + left_extra,
            top_pos.y0 + bottom_extra,
            top_pos.width - left_extra - right_extra,
            top_pos.height,
        ])
        if show_group_labels:
            top_ax.tick_params(axis='x', labelsize=16, rotation=45)
            for label in top_ax.get_xticklabels():
                label.set_rotation(45)
                label.set_ha('left')
                label.set_va('bottom')
        else:
            top_ax.set_xticklabels([])
            top_ax.tick_params(axis='x', length=0, labelbottom=False, labeltop=False)
            for text in top_ax.texts:
                text.set_visible(False)

    # Vertical colorbar at right edge
    pos = ax.get_position()
    color_values = dp.dot_color_df.to_numpy().astype(float)
    norm = Normalize(vmin=np.nanmin(color_values), vmax=np.nanmax(color_values))
    cax = fig.add_axes([pos.x1 + 0.042, pos.y0 + 0.18 * pos.height, 0.014, 0.62 * pos.height])
    cbar = fig.colorbar(ScalarMappable(norm=norm, cmap=dp.cmap), cax=cax, orientation='vertical')
    cbar.ax.tick_params(labelsize=15)
    cbar.ax.set_title(colorbar_title, fontsize=15, pad=8)

    # Vertical dot-size legend
    sax = fig.add_axes([pos.x1 + 0.108, pos.y0 + 0.18 * pos.height, 0.075, 0.62 * pos.height])
    legend_levels = np.array([0.25, 0.50, 0.75, 1.00])
    legend_sizes = _dot_size_to_area(dp, legend_levels)
    yvals = np.linspace(0.15, 0.85, len(legend_levels))
    sax.scatter(np.repeat(0.38, len(legend_levels)), yvals, s=legend_sizes, color='gray',
                edgecolor='black', linewidth=0.4, zorder=5)
    for y, level in zip(yvals, legend_levels):
        sax.text(0.88, y, f"{int(level * 100)}%", va='center', ha='left', fontsize=15)
    sax.set_xlim(0, 1.65)
    sax.set_ylim(0, 1)
    sax.axis('off')
    sax.set_title(size_title, fontsize=15, pad=8)

    fig.canvas.draw()
    fig.savefig(out_path, dpi=300, bbox_extra_artists=gene_label_artists)
    print(f"Saved {out_path}")
    plt.close(fig)

umap = adata.obsm['X_umap']
umap_xpad = (umap[:, 0].max() - umap[:, 0].min()) * 0.03
umap_ypad = (umap[:, 1].max() - umap[:, 1].min()) * 0.03
clusters = adata.obs['leiden'].values

# ===== FIGURE A: Side-by-side UMAP =====
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 7))

cluster_colors = {'0': '#5B6C8F', '1': '#A06A7B', '2': '#6FA8A8', '3': '#5E8B87', '4': '#8C6B58'}
for cl in sorted(np.unique(clusters), key=int):
    mask = clusters == cl
    n = mask.sum()
    ax1.scatter(umap[mask, 0], umap[mask, 1], c=cluster_colors[cl], 
               s=8, alpha=0.6, label=f'Cluster {cl} (n={n})', rasterized=True)
ax1.legend(fontsize=10, markerscale=3, framealpha=0.9)
ax1.set_title('A) Leiden Clusters', fontsize=14, fontweight='bold')
ax1.set_xticks([]); ax1.set_yticks([])
ax1.set_xlabel('UMAP1'); ax1.set_ylabel('UMAP2')

ct_colors = {
    'T-like (VLRA-associated)': '#5B6C8F',
    'B-like (VLRB-associated)': '#A06A7B',
    'Oxidative iron-handling': '#6FA8A8',
    'Iron-associated VLR-linked': '#5E8B87',
    'Iron-associated B-like\n(VLRB⁺/MIF⁺)': '#8C6B58',
}
for ct, color in ct_colors.items():
    mask = adata.obs['cell_type'] == ct
    if mask.sum() > 0:
        n = mask.sum()
        label = ct.replace('\n', ' ')
        ax2.scatter(umap[mask, 0], umap[mask, 1], c=color, s=8, alpha=0.6, 
                   label=f'{label} (n={n})', rasterized=True)
ax2.legend(fontsize=9, markerscale=3, framealpha=0.9, loc='best')
ax2.set_title('B) Cell Type Annotation', fontsize=14, fontweight='bold')
ax2.set_xticks([]); ax2.set_yticks([])
ax2.set_xlabel('UMAP1'); ax2.set_ylabel('UMAP2')

plt.suptitle('Lamprey Whole Blood scRNA-seq — Immune Cell Type Identification', fontsize=15, fontweight='bold')
plt.tight_layout()
plt.savefig(SCRNA_FIG_DIR / "umap_clusters_and_celltypes.png", dpi=300, bbox_inches='tight')
print("Saved umap_clusters_and_celltypes.png")
plt.close()

# ===== FIGURE A1: Main-manuscript immune atlas panel =====
fig, ax = plt.subplots(figsize=(6.2, 5.6))
for ct, color in ct_colors.items():
    mask = adata.obs['cell_type'] == ct
    if mask.sum() > 0:
        ax.scatter(
            umap[mask, 0], umap[mask, 1],
            c=color, s=9, alpha=0.7, label=ct.replace('\n', ' '), rasterized=True
        )

for cl in sorted(np.unique(clusters), key=int):
    mask = clusters == cl
    if mask.sum() > 0:
        cx, cy = umap[mask].mean(axis=0)
        ax.text(
            cx, cy, short_map[cl],
            fontsize=9, fontweight='bold', color='#222222',
            ha='center', va='center'
        )

ax.set_xticks([])
ax.set_yticks([])
ax.set_xlabel('UMAP1')
ax.set_ylabel('UMAP2')
ax.legend(fontsize=8, framealpha=0.9, loc='best', markerscale=2)
for spine in ax.spines.values():
    spine.set_visible(False)
plt.tight_layout()
plt.savefig(RESULTS_DIR / "figures" / "fig4_panel_a_umap.png", dpi=300, bbox_inches='tight')
plt.savefig(RESULTS_DIR / "figures" / "fig5_panel_a_umap.png", dpi=300, bbox_inches='tight')
print("Saved fig4_panel_a_umap.png and fig5_panel_a_umap.png")
plt.close()

# ===== FIGURE B: Annotation Marker Dot Plot =====
marker_groups = {
    'Pan-\nleukocyte': [],
    'T-like': [],
    'B-like': [],
    'Iron-\nassociated': [],
    'Myeloid': ['CEBPE', 'MYO1G', 'mif'],
}

for var_name, (display, group) in var_lookup.items():
    if group == 'Pan-leukocyte':
        marker_groups['Pan-\nleukocyte'].append(var_name)
    elif group == 'T-like':
        marker_groups['T-like'].append(var_name)
    elif group == 'B-like':
        marker_groups['B-like'].append(var_name)
    elif group == 'Erythroid':
        marker_groups['Iron-\nassociated'].append(var_name)

# Add CFI and NCOA4 to the iron-associated group
for g in ['CFI', 'NCOA4', 'prdx1']:
    if g in adata.var_names:
        marker_groups['Iron-\nassociated'].append(g)

# Filter to existing genes
for group in marker_groups:
    marker_groups[group] = [g for g in marker_groups[group] if g in adata.var_names]

adata.obs['cluster_label'] = adata.obs['leiden'].map(dotplot_row_map)

dp = sc.pl.dotplot(
    adata,
    var_names=marker_groups,
    groupby='cluster_label',
    standard_scale='var',
    show=False,
    return_fig=True,
    figsize=FIG5_DOTPLOT_FIGSIZE,
)
dp.style(cmap='Blues', largest_dot=285, smallest_dot=18, dot_edge_color='black', dot_edge_lw=0.25)
save_dotplot_with_vertical_legends(
    dp,
    SCRNA_FIG_DIR / "celltype_annotation_dotplot.png",
    "Mean\nexpression",
    "Cells\nexpressing",
    show_group_labels=False,
)

# ===== FIGURE B2: Iron-recycling marker Dot Plot =====
iron_markers = {
    'Lymphoid identity': [g for g in ['PTPRC', 'VLRA', 'VLRB', 'LRRNT'] if g in adata.var_names],
    'Iron recycling': [g for g in ['mif', 'CFI', 'NCOA4', 'prdx1', 'FTH1', 'FTL-3', 'FTL-4'] if g in adata.var_names],
    'Erythroid': [g for g in ['Globin1', 'globin1', 'HBB', 'HBA'] if g in adata.var_names],
}
iron_markers = {k: v for k, v in iron_markers.items() if v}

if iron_markers:
    dp_iron = sc.pl.dotplot(
        adata,
        var_names=iron_markers,
        groupby='cluster_label',
        standard_scale='var',
        show=False,
        return_fig=True,
        figsize=(11.0, 7.6),
    )
    dp_iron.style(cmap='Blues', largest_dot=250, smallest_dot=14, dot_edge_color='black', dot_edge_lw=0.25)
    save_dotplot_with_vertical_legends(
        dp_iron,
        RESULTS_DIR / "figures" / "fig4_panel_d_iron_recycling_markers.png",
        "Mean\nexpression",
        "Cells\nexpressing"
    )
    shutil.copy2(
        RESULTS_DIR / "figures" / "fig4_panel_d_iron_recycling_markers.png",
        RESULTS_DIR / "figures" / "fig5_panel_d_iron_recycling_markers.png",
    )

# ===== FIGURE C: VLR/LRR-associated feature UMAPs =====
vlr_lrr_markers = []
for gene_id, display in [
    ('ENSPMAG00000000943', 'VLRA-associated'),
    ('ENSPMAG00000004069', 'VLRB-associated'),
    ('ENSPMAG00000009977', 'VLRB-diversity-associated'),
    ('ENSPMAG00000010309', 'LRRNT-associated'),
]:
    var_name = resolve_token(gene_id)
    if var_name is not None:
        n_cells = adata.var.loc[var_name, 'n_cells'] if 'n_cells' in adata.var.columns else 4
        if n_cells > 3:
            vlr_lrr_markers.append((var_name, display, gene_id))

if len(vlr_lrr_markers) == 0:
    fallback = []
    for gene, display in [
        ('MIF', 'MIF-associated'),
        ('CFI', 'CFI-associated'),
        ('NCOA4', 'NCOA4-associated'),
        ('FTH1', 'FTH1-associated'),
    ]:
        var_name = resolve_token(gene)
        if var_name is not None:
            fallback.append((var_name, display, gene))
    vlr_lrr_markers = fallback

if len(vlr_lrr_markers) == 0:
    fig, ax = plt.subplots(figsize=(6.8, 5.4))
    ax.scatter(umap[:, 0], umap[:, 1], c='lightgray', s=4, alpha=0.4, rasterized=True)
    ax.set_title('No configured marker features resolved in this reference', fontsize=12, fontweight='bold')
    ax.set_xticks([]); ax.set_yticks([])
    plt.tight_layout()
    plt.savefig(SCRNA_FIG_DIR / "celltype_marker_features.png", dpi=300, bbox_inches='tight')
    print("Saved celltype_marker_features.png (fallback no-marker panel)")
    plt.close()
    print("\nDone!")
    sys.exit(0)

fig, axes = plt.subplots(1, len(vlr_lrr_markers), figsize=(5.4 * len(vlr_lrr_markers), 5.3))
if len(vlr_lrr_markers) == 1:
    axes = [axes]

from scipy.sparse import issparse
X = adata.X
if issparse(X):
    X = X.toarray()

for i, (gene, display, gene_id) in enumerate(vlr_lrr_markers):
    ax = axes[i]
    gene_idx = list(adata.var_names).index(gene)
    expr = X[:, gene_idx]
    
    ax.scatter(umap[:, 0], umap[:, 1], c='lightgray', s=4, alpha=0.3, rasterized=True)
    mask = expr > 0
    if mask.sum() > 0:
        sc_plot = ax.scatter(
            umap[mask, 0], umap[mask, 1], c=expr[mask],
            cmap='Blues', s=12, alpha=0.8, vmin=0, rasterized=True
        )
        cbar = plt.colorbar(sc_plot, ax=ax, shrink=0.72)
        cbar.ax.tick_params(labelsize=12)
    
    n_cells = int(mask.sum())
    pct = mask.mean() * 100
    ax.set_title(
        f"{display}\n{gene}\n{n_cells} cells ({pct:.1f}%)",
        fontsize=12,
        fontweight='bold'
    )
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_xlim(umap[:, 0].min() - umap_xpad, umap[:, 0].max() + umap_xpad)
    ax.set_ylim(umap[:, 1].min() - umap_ypad, umap[:, 1].max() + umap_ypad)

plt.suptitle('VLR/LRR-associated rescued markers across the immune UMAP', fontsize=16, fontweight='bold', y=1.02)
plt.tight_layout()
plt.savefig(SCRNA_FIG_DIR / "celltype_marker_features.png", dpi=300, bbox_inches='tight')
print("Saved celltype_marker_features.png")
plt.close()

print("\nDone!")
