"""
Beautify all manuscript figures with darker pastel color scheme
and improved typography for publication quality
"""
import matplotlib.pyplot as plt
import matplotlib as mpl
import seaborn as sns
import pandas as pd
import numpy as np
import textwrap
import os
from pathlib import Path

# ============================================================================
# DARKER PASTEL COLOR PALETTE - Sophisticated, muted tones
# ============================================================================
DARK_PASTELS = {
    'slate_blue': '#6B7FA8',      # Cool blue-grey (Ensembl baseline)
    'dusty_rose': '#B57281',      # Muted rose (Evo2 predictions)
    'sage_green': '#7FA884',      # Soft green (BRAKER/Vertebrate)
    'mauve': '#9B7FA8',           # Purple-grey (Bilaterian)
    'terracotta': '#C08974',      # Warm clay (Combined/Gnathostome)
    'steel_blue': '#5B7C99',      # Deep blue (Structural data)
    'muted_coral': '#D4918B',     # Soft coral (Conserved/Up)
    'muted_teal': '#6FA8A8',      # Soft teal (Divergent/Down)
    'warm_grey': '#8B8680',       # Neutral grey
    'soft_amber': '#C9A66B',      # Muted gold
}

# Sequential palette for heatmaps (light to dark)
HEATMAP_PASTEL = ['#E8EAF6', '#C5CAE9', '#9FA8DA', '#7986CB', '#5C6BC0', '#3F51B5']

# Diverging palette (cool to warm)
DIVERGING_PASTEL = ['#6FA8A8', '#9BB8B8', '#C5CAC9', '#D4C5C4', '#D4A39A', '#D4918B']

# ============================================================================
# GLOBAL MATPLOTLIB STYLING
# ============================================================================
def set_publication_style():
    """Set publication-quality matplotlib parameters"""
    plt.style.use('seaborn-v0_8-whitegrid')

    mpl.rcParams.update({
        # Figure
        'figure.facecolor': 'white',
        'figure.dpi': 300,
        'savefig.dpi': 300,
        'savefig.bbox': 'tight',
        'savefig.pad_inches': 0.1,

        # Font
        'font.family': 'sans-serif',
        'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
        'font.size': 11,
        'axes.labelsize': 12,
        'axes.titlesize': 14,
        'axes.titleweight': 'bold',
        'xtick.labelsize': 10,
        'ytick.labelsize': 10,
        'legend.fontsize': 10,
        'legend.title_fontsize': 11,

        # Axes
        'axes.linewidth': 1.2,
        'axes.edgecolor': '#333333',
        'axes.labelcolor': '#333333',
        'axes.titlecolor': '#333333',
        'axes.grid': True,
        'axes.axisbelow': True,
        'grid.alpha': 0.3,
        'grid.linewidth': 0.8,
        'grid.color': '#CCCCCC',

        # Ticks
        'xtick.major.width': 1.2,
        'ytick.major.width': 1.2,
        'xtick.color': '#333333',
        'ytick.color': '#333333',

        # Legend
        'legend.frameon': True,
        'legend.framealpha': 0.9,
        'legend.edgecolor': '#CCCCCC',
        'legend.fancybox': True,
    })

# ============================================================================
# DATA PATHS
# ============================================================================
BASE_DIR = Path("/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation")
DATA_DIR = Path("/dartfs-hpc/scratch/f007z2t/lamprey_annotation/final_annotation")
OUT_DIR = BASE_DIR / "RESULTS" / "figures"

ENSEMBL_CSV = DATA_DIR / "ensembl_consensus_annotation.csv"
EVO2_CSV = Path(os.environ.get("EVO2_CSV", str(DATA_DIR / "evo2_consensus_annotation_cfgfix_20260316.csv")))
PATHWAY_CSV = Path(os.environ.get("PATHWAY_CSV", str(BASE_DIR / "RESULTS" / "tables" / "pathway_conservation_results.csv")))
FULL_RESCUE_CSV = BASE_DIR / "RESULTS" / "tables" / "full_rescue_space_classification.csv"

THRESH_VERT = float(os.environ.get("THRESH_VERT", "0.9586894512176514"))
THRESH_BILAT = float(os.environ.get("THRESH_BILAT", "0.974533200263977"))


def load_combined_reference(deduplicate=True):
    """Load the Ensembl and Evo2 consensus tables.

    By default this collapses multiple loci onto one named ortholog group.
    Set ``deduplicate=False`` to retain all annotated loci.
    """
    df_ens = pd.read_csv(ENSEMBL_CSV).copy()
    df_evo = pd.read_csv(EVO2_CSV).copy()

    if 'ensembl_id' in df_ens.columns:
        df_ens['ensembl_id'] = df_ens['ensembl_id'].astype(str).str.split('.').str[0]
        df_ens['id'] = df_ens['ensembl_id']
    if 'braker_id' in df_evo.columns:
        df_evo['id'] = df_evo['braker_id']

    combined = pd.concat([df_ens, df_evo], ignore_index=True, sort=False)
    for col in ['human_score', 'zfish_score', 'shark_score', 'octopus_score']:
        combined[col] = pd.to_numeric(combined[col], errors='coerce')
    combined['vertebrate_mean'] = combined[['human_score', 'zfish_score', 'shark_score']].mean(axis=1)
    combined['delta_vs_octopus'] = combined['vertebrate_mean'] - combined['octopus_score']
    combined = combined[combined['final_name'].notna()].copy()
    combined['final_name'] = combined['final_name'].astype(str).str.strip()
    combined = combined[combined['final_name'] != '']
    if deduplicate:
        combined = combined.sort_values(['confidence', 'vertebrate_mean'], ascending=[True, False])
        combined = combined.drop_duplicates(subset=['final_name'], keep='first')
    return combined


def classify_origin(row):
    h = float(row.get('human_score', 0) or 0)
    z = float(row.get('zfish_score', 0) or 0)
    s = float(row.get('shark_score', 0) or 0)
    o = float(row.get('octopus_score', 0) or 0)
    if o > THRESH_BILAT:
        return 'Bilaterian Core'
    if max(h, z, s) > THRESH_VERT and o < THRESH_BILAT:
        return 'Vertebrate Innovation'
    if max(h, z, s) < THRESH_VERT:
        return 'Lamprey-Specific'
    return 'Unclassified'


def clean_pathway_label(name, width=None):
    label = str(name)
    label = label.replace('REACTOME_', '')
    label = label.split(' R-')[0]
    label = label.replace('_', ' ').strip().title()
    if width is not None:
        label = textwrap.fill(label, width=width)
    return label


IMMUNE_PATHWAY_PATTERN = (
    r'Immune|Interferon|Toll|B cell|TCR|Dectin|Interleukin|Cytokine|Complement|Fc|'
    r'Antigen|CD28|Neutrophil|MHC|Leukocyte|Lymphocyte|Macrophage|Immunoglob'
)


def distribute_label_positions(values, min_sep=0.006, lower=0.84, upper=1.0):
    """Greedy 1D label repulsion for small numbers of y positions."""
    adjusted = list(values)
    if not adjusted:
        return adjusted
    order = np.argsort(adjusted)
    adjusted = np.array(adjusted, dtype=float)
    for idx in range(1, len(order)):
        prev = order[idx - 1]
        cur = order[idx]
        if adjusted[cur] - adjusted[prev] < min_sep:
            adjusted[cur] = adjusted[prev] + min_sep
    if adjusted.max() > upper:
        adjusted -= (adjusted.max() - upper)
    if adjusted.min() < lower:
        adjusted += (lower - adjusted.min())
    return adjusted.tolist()

# ============================================================================
# FIGURE 1B: Gene Discovery Bar Chart
# ============================================================================
def beautify_fig1b():
    """Gene discovery across annotation methods - stacked composition emphasis"""
    print("Generating beautified Figure 1B...")

    fig, ax = plt.subplots(figsize=(8, 6))

    # Core counts for the frozen manuscript structural catalog.
    if FULL_RESCUE_CSV.exists():
        counts = pd.read_csv(FULL_RESCUE_CSV)['annotation_source'].value_counts()
        ensembl = int(counts.get('Ensembl', 0))
        evo2_novel = int(counts.get('Evo2', 0))
    else:
        ensembl = 10415
        evo2_novel = 20871
    combined = ensembl + evo2_novel

    x = ['Ensembl\nBaseline', 'Combined\nReference']
    # Baseline bar
    ax.bar(x[0], ensembl, color=DARK_PASTELS['slate_blue'],
           edgecolor='#333333', linewidth=1.5, alpha=0.9, label='Ensembl')
    # Stacked bar: Ensembl + Evo2 novel
    ax.bar(x[1], ensembl, color=DARK_PASTELS['slate_blue'],
           edgecolor='#333333', linewidth=1.5, alpha=0.9)
    ax.bar(x[1], evo2_novel, bottom=ensembl, color=DARK_PASTELS['dusty_rose'],
           edgecolor='#333333', linewidth=1.5, alpha=0.9, label='Evo2 novel')

    # Value labels
    ax.text(0, ensembl + 500, f'{ensembl:,}', ha='center', va='bottom',
            fontsize=12, fontweight='bold', color='#333333')
    ax.text(1, combined + 500, f'{combined:,}', ha='center', va='bottom',
            fontsize=12, fontweight='bold', color='#333333')
    ax.text(1, ensembl + evo2_novel/2, f'+{evo2_novel:,}', ha='center',
            va='center', fontsize=11, fontweight='bold', color='#333333')

    ax.set_ylabel('Protein-Coding Gene Models', fontsize=13, fontweight='bold')
    ax.set_title('Structural Catalog Composition', fontsize=15, fontweight='bold', pad=15)
    ax.set_ylim(0, max(36000, int(combined * 1.15)))
    ax.grid(axis='y', alpha=0.3)
    ax.set_axisbelow(True)
    ax.legend(loc='upper left', frameon=True)

    plt.tight_layout()
    plt.savefig(OUT_DIR / "fig1_panel_b_counts.png", dpi=300, bbox_inches='tight')
    print(f"Saved: {OUT_DIR / 'fig1_panel_b_counts.png'}")
    plt.close()

# ============================================================================
# FIGURE 1C: Structure Distribution
# ============================================================================
def beautify_fig1c():
    """ESM-2 score distributions - darker pastels"""
    print("Generating beautified Figure 1C...")

    df_ens = pd.read_csv(ENSEMBL_CSV)
    df_evo = pd.read_csv(EVO2_CSV)

    ens_scores = pd.to_numeric(df_ens['human_score'], errors='coerce').dropna()
    evo_scores = pd.to_numeric(df_evo['human_score'], errors='coerce').dropna()

    fig, ax = plt.subplots(1, 1, figsize=(7.8, 5.1))

    ax.hist(
        ens_scores,
        bins=50,
        color=DARK_PASTELS['slate_blue'],
        alpha=0.68,
        label=f'Ensembl (n={len(ens_scores):,})',
        edgecolor='#333333',
        linewidth=0.45,
    )
    ax.hist(
        evo_scores,
        bins=50,
        color=DARK_PASTELS['dusty_rose'],
        alpha=0.58,
        label=f'Evo2 (n={len(evo_scores):,})',
        edgecolor='#333333',
        linewidth=0.45,
    )
    ax.axvline(
        THRESH_VERT,
        color='#333333',
        linestyle='--',
        linewidth=2,
        label=f'Vertebrate floor ({THRESH_VERT:.4f})',
        alpha=0.82,
    )

    above_floor_n = int((evo_scores >= THRESH_VERT).sum())
    above_floor_frac = above_floor_n / len(evo_scores) if len(evo_scores) else 0.0
    ymax = ax.get_ylim()[1]
    ax.text(
        0.965,
        ymax * 0.80,
        f'{above_floor_frac*100:.1f}% >= vertebrate floor\n({above_floor_n:,} / {len(evo_scores):,})',
        fontsize=9.6,
        ha='left',
        va='top',
        bbox=dict(boxstyle='round,pad=0.35', facecolor='white', alpha=0.86, edgecolor='#777777'),
    )

    ax.set_xlabel('ESM-2 cosine similarity to Human', fontsize=12, fontweight='bold')
    ax.set_ylabel('Count', fontsize=12, fontweight='bold')
    ax.set_title('Structural Score Distribution: Ensembl vs Evo2', fontsize=13, fontweight='bold')
    ax.legend(loc='upper left', frameon=True, fontsize=9)
    ax.set_xlim(0.70, 1.01)
    ax.grid(True, alpha=0.28)
    plt.tight_layout()
    plt.savefig(OUT_DIR / "fig1_panel_c_structure.png", dpi=300, bbox_inches='tight')
    print(f"Saved: {OUT_DIR / 'fig1_panel_c_structure.png'}")
    plt.close()

# ============================================================================
# FIGURE 2A: Evolutionary Stratification
# ============================================================================
def beautify_fig2a():
    """Evolutionary stratification with both ortholog-group and locus counts."""
    print("Generating beautified Figure 2A...")

    groups = load_combined_reference(deduplicate=True)
    loci = load_combined_reference(deduplicate=False)
    groups['origin'] = groups.apply(classify_origin, axis=1)
    loci['origin'] = loci.apply(classify_origin, axis=1)
    group_counts = groups['origin'].value_counts()
    locus_counts = loci['origin'].value_counts()

    # Darker pastel colors
    origin_colors = {
        'Bilaterian Core': DARK_PASTELS['mauve'],
        'Vertebrate Innovation': DARK_PASTELS['sage_green'],
        'Lamprey-Specific': DARK_PASTELS['steel_blue'],
        'Unclassified': DARK_PASTELS['warm_grey']
    }

    fig, ax = plt.subplots(figsize=(10, 6.3))
    order = ['Bilaterian Core', 'Vertebrate Innovation', 'Lamprey-Specific', 'Unclassified']
    items = [o for o in order if group_counts.get(o, 0) > 0 or locus_counts.get(o, 0) > 0]
    x = np.arange(len(items))
    width = 0.34

    group_bars = ax.bar(
        x - width/2,
        [group_counts.get(o, 0) for o in items],
        width,
        color=[origin_colors[o] for o in items],
        edgecolor='#333333',
        linewidth=1.3,
        alpha=0.95,
        label='Unique ortholog groups',
    )
    locus_bars = ax.bar(
        x + width/2,
        [locus_counts.get(o, 0) for o in items],
        width,
        color=[origin_colors[o] for o in items],
        edgecolor='#333333',
        linewidth=1.3,
        alpha=0.35,
        hatch='//',
        label='Annotated loci',
    )

    for bar in group_bars:
        h = bar.get_height()
        ax.text(bar.get_x() + bar.get_width()/2, h + 350,
                f'{int(h):,}', ha='center', va='bottom',
                fontsize=11, fontweight='bold', color='#333333')
    for bar in locus_bars:
        h = bar.get_height()
        ax.text(bar.get_x() + bar.get_width()/2, h + 350,
                f'{int(h):,}', ha='center', va='bottom',
                fontsize=10, color='#444444')

    total_groups = int(sum(group_counts.get(o, 0) for o in items))
    total_loci = int(sum(locus_counts.get(o, 0) for o in items))
    ax.set_ylabel("Count", fontsize=13, fontweight='bold')
    ax.set_title(
        f"Evolutionary Stratification of Structural Orthology Calls",
        fontsize=15,
        fontweight='bold',
        pad=15,
    )
    ax.text(
        0.02,
        1.01,
        f"Collapsed view: {total_groups:,} unique ortholog groups supported by {total_loci:,} annotated loci",
        transform=ax.transAxes,
        fontsize=9.3,
        color='#555555',
    )
    ax.set_ylim(0, max([locus_counts.get(o, 0) for o in items]) * 1.17)
    ax.set_xticks(x)
    ax.set_xticklabels(items, rotation=15, ha='right')
    ax.grid(axis='y', alpha=0.3)
    ax.legend(frameon=True, loc='upper right')
    plt.tight_layout()
    plt.savefig(OUT_DIR / "fig2_panel_a_stratification.png", dpi=300, bbox_inches='tight')
    print(f"Saved: {OUT_DIR / 'fig2_panel_a_stratification.png'}")
    plt.close()

# ============================================================================
# FIGURE 2B: Phylogenetic Structural Space
# ============================================================================
def beautify_fig2b():
    """Phylogenetic structural-space plot using vertebrate vs octopus anchors."""
    print("Generating beautified Figure 2B...")

    combined = load_combined_reference()
    combined['origin'] = combined.apply(classify_origin, axis=1)
    plot_df = combined.dropna(subset=['vertebrate_mean', 'octopus_score']).copy()
    label_source_df = plot_df.copy()

    # Keep plotting fast and readable while preserving overall density.
    if len(plot_df) > 12000:
        plot_df = plot_df.sample(12000, random_state=7)

    origin_colors = {
        'Bilaterian Core': DARK_PASTELS['mauve'],
        'Vertebrate Innovation': DARK_PASTELS['sage_green'],
        'Lamprey-Specific': DARK_PASTELS['steel_blue'],
        'Unclassified': DARK_PASTELS['warm_grey'],
    }

    fig, ax = plt.subplots(figsize=(8.4, 6.2))

    for origin in ['Bilaterian Core', 'Vertebrate Innovation', 'Lamprey-Specific', 'Unclassified']:
        sub = plot_df[plot_df['origin'] == origin]
        if len(sub) == 0:
            continue
        ax.scatter(
            sub['octopus_score'],
            sub['vertebrate_mean'],
            s=11 if origin != 'Unclassified' else 7,
            c=origin_colors[origin],
            alpha=0.34 if origin != 'Unclassified' else 0.20,
            linewidths=0,
            rasterized=True,
            label=origin,
        )

    # Thresholds define the phylogenetic quadrants.
    ax.axvline(THRESH_BILAT, color=DARK_PASTELS['mauve'], linestyle='--', linewidth=1.8, alpha=0.9)
    ax.axhline(THRESH_VERT, color=DARK_PASTELS['dusty_rose'], linestyle='--', linewidth=1.8, alpha=0.9)

    # Label representative exemplars from three themes central to the manuscript:
    # bilaterian-conserved but biologically meaningful genes, vertebrate
    # developmental regulators, and vertebrate-biased immune genes.
    label_groups = [
        {
            'regex': r'^(RPL37A|TLR3|SOX10|ZIC3|ZIC4)$',
            'subset': label_source_df[label_source_df['origin'] == 'Bilaterian Core'],
            'n': 5,
        },
        {
            'regex': r'^(WNT9A|POU5F2|FOSL1)$',
            'subset': label_source_df[label_source_df['origin'] == 'Vertebrate Innovation'],
            'n': 3,
        },
        {
            'regex': r'^(NFATC4|IRAK2|STAT4|IL36RN)$',
            'subset': label_source_df[label_source_df['origin'] == 'Vertebrate Innovation'],
            'n': 4,
        },
    ]
    label_rows = []
    seen = set()
    for group in label_groups:
        subset = group['subset']
        candidates = subset[subset['final_name'].astype(str).str.upper().str.match(group['regex'], na=False)]
        candidates = candidates.sort_values(['vertebrate_mean', 'octopus_score'], ascending=[False, True]).head(group['n'])
        for _, row in candidates.iterrows():
            if row['final_name'] in seen:
                continue
            label_rows.append(row)
            seen.add(row['final_name'])

    label_rows = sorted(label_rows, key=lambda r: r['vertebrate_mean'])
    label_y = distribute_label_positions([float(r['vertebrate_mean']) for r in label_rows], min_sep=0.0055, lower=0.906, upper=0.998)
    for row, y_lab in zip(label_rows, label_y):
        x = float(row['octopus_score'])
        y = float(row['vertebrate_mean'])
        name = str(row['final_name'])
        ax.scatter([x], [y], s=46, c='#222222', edgecolors='white', linewidths=0.6, zorder=6)
        ax.plot([x, x + 0.008], [y, y_lab], color='#444444', linewidth=0.7, alpha=0.7, zorder=6)
        ax.text(
            x + 0.009,
            y_lab,
            name,
            fontsize=8.4,
            fontweight='bold',
            color='#222222',
            bbox=dict(boxstyle='round,pad=0.18', facecolor='white', edgecolor='none', alpha=0.82),
            zorder=7,
        )

    region_bbox = dict(boxstyle='round,pad=0.18', facecolor='white', edgecolor='none', alpha=0.72)
    ax.text(0.989, 1.0045, 'Bilaterian core', ha='center', va='top',
            fontsize=9, fontweight='bold', color=DARK_PASTELS['mauve'], bbox=region_bbox)
    ax.text(0.938, 0.994, 'Vertebrate-biased', ha='center', va='top',
            fontsize=9, fontweight='bold', color=DARK_PASTELS['sage_green'], bbox=region_bbox)
    ax.text(0.927, 0.935, 'Diverged / ambiguous', ha='center', va='center',
            fontsize=9, fontweight='bold', color=DARK_PASTELS['steel_blue'], bbox=region_bbox)

    # Cladogram inset: Octopus outgroup, Lamprey query lineage, then Shark and
    # the bony-vertebrate split between Zebrafish and Human.
    inset = ax.inset_axes([0.04, 0.67, 0.34, 0.27])
    inset.axis('off')
    # trunk and branch points
    inset.plot([0.08, 0.08], [0.14, 0.84], color='#333333', linewidth=1.4)
    inset.plot([0.08, 0.26], [0.18, 0.18], color='#333333', linewidth=1.4)  # Octopus
    inset.plot([0.08, 0.26], [0.68, 0.68], color='#333333', linewidth=1.4)  # remaining vertebrates
    inset.plot([0.26, 0.26], [0.46, 0.68], color='#333333', linewidth=1.4)  # cyclostome/gnathostome split
    inset.plot([0.26, 0.42], [0.46, 0.46], color='#333333', linewidth=1.4)  # Lamprey tip
    inset.plot([0.26, 0.48], [0.62, 0.62], color='#333333', linewidth=1.4)  # gnathostome stem
    inset.plot([0.48, 0.48], [0.40, 0.62], color='#333333', linewidth=1.4)
    inset.plot([0.48, 0.68], [0.56, 0.56], color='#333333', linewidth=1.4)  # Shark
    inset.plot([0.48, 0.68], [0.40, 0.40], color='#333333', linewidth=1.4)  # bony vertebrates
    inset.plot([0.68, 0.68], [0.30, 0.50], color='#333333', linewidth=1.4)
    inset.plot([0.68, 0.88], [0.50, 0.50], color='#333333', linewidth=1.4)  # Zebrafish
    inset.plot([0.68, 0.88], [0.30, 0.30], color='#333333', linewidth=1.4)  # Human

    tip_points = [
        ('Octopus', 0.26, 0.18, DARK_PASTELS['steel_blue']),
        ('Lamprey', 0.42, 0.46, '#444444'),
        ('Shark', 0.68, 0.56, DARK_PASTELS['sage_green']),
        ('Zebrafish', 0.88, 0.50, DARK_PASTELS['soft_amber']),
        ('Human', 0.88, 0.30, DARK_PASTELS['dusty_rose']),
    ]
    for label, tx, ty, color in tip_points:
        inset.scatter([tx], [ty], s=28, color=color, edgecolors='#333333', linewidths=0.5, zorder=3)
        if label == 'Lamprey':
            inset.text(tx, ty - 0.060, label, fontsize=8.1, va='top', ha='center')
        else:
            inset.text(tx + 0.03, ty, label, fontsize=8.1, va='center')
    inset.text(0.03, 0.90, 'Phylogenetic anchors', fontsize=8.6, fontweight='bold')
    inset.text(0.54, 0.75, 'Gnathostomes', fontsize=7.5, color='#555555')
    inset.text(0.02, 0.05, 'Outgroup', fontsize=7.4, color='#555555')

    ax.set_title("Phylogenetic Structural Space of Lamprey Genes", fontsize=15, fontweight='bold', pad=12)
    ax.set_xlabel("Octopus structural similarity\n(invertebrate anchor)", fontsize=12, fontweight='bold')
    ax.set_ylabel("Mean vertebrate structural similarity\n(Human, Zebrafish, Shark)", fontsize=12, fontweight='bold')
    ax.set_xlim(0.82, 1.005)
    ax.set_ylim(0.90, 1.005)
    from matplotlib.lines import Line2D
    legend_handles = [
        Line2D([0], [0], marker='o', color='white', markerfacecolor=origin_colors['Bilaterian Core'],
               markeredgecolor='#333333', markersize=7.5, label='Bilaterian core'),
        Line2D([0], [0], marker='o', color='white', markerfacecolor=origin_colors['Vertebrate Innovation'],
               markeredgecolor='#333333', markersize=7.5, label='Vertebrate innovation'),
        Line2D([0], [0], marker='o', color='white', markerfacecolor=origin_colors['Lamprey-Specific'],
               markeredgecolor='#333333', markersize=7.5, label='Lamprey-specific'),
        Line2D([0], [0], marker='o', color='white', markerfacecolor=origin_colors['Unclassified'],
               markeredgecolor='#333333', markersize=7.5, label='Unclassified'),
    ]
    ax.legend(
        handles=legend_handles,
        loc='lower right',
        frameon=True,
        fontsize=9.2,
        title='Point color',
        title_fontsize=9.5,
        facecolor='white',
        edgecolor='#BBBBBB',
        framealpha=0.98,
    )
    ax.grid(True, alpha=0.25)
    plt.tight_layout()
    plt.savefig(OUT_DIR / "fig2_panel_b_phylo_space.png", dpi=300, bbox_inches='tight')
    print(f"Saved: {OUT_DIR / 'fig2_panel_b_phylo_space.png'}")
    plt.close()

# ============================================================================
# FIGURE 2C: Pathway Conservation
# ============================================================================
def beautify_fig2c():
    """Main-text immune-focused pathway enrichment lollipop."""
    print("Generating beautified Figure 2C...")

    if not PATHWAY_CSV.exists():
        print(f"  SKIPPED - {PATHWAY_CSV} not found")
        return

    df = pd.read_csv(PATHWAY_CSV)
    if 'Database' in df.columns:
        df = df[df['Database'] == 'Reactome']
    if 'Pathway' not in df.columns:
        print("  SKIPPED - pathway table missing Pathway column")
        return

    df = df[df['Pathway'].str.contains(IMMUNE_PATHWAY_PATTERN, case=False, na=False)].copy()
    if df.empty:
        print("  SKIPPED - no immune-related pathways matched")
        return

    top_up = df[df['Direction'] == 'Up'].sort_values('FDR').head(10).copy()
    top_down = df[df['Direction'] == 'Down'].sort_values('FDR').head(10).copy()
    plot_data = pd.concat([top_down, top_up])

    plot_data['LogFDR'] = -np.log10(plot_data['FDR'].clip(lower=1e-50))
    plot_data['SignedLogFDR'] = plot_data['LogFDR'] * np.where(plot_data['Direction'] == 'Up', 1, -1)
    plot_data = plot_data.sort_values('SignedLogFDR')

    # Shorten and wrap pathway names for print-scale readability.
    plot_data['Pathway_Short'] = plot_data['Pathway'].str.replace(r'^REACTOME_', '', regex=True)
    plot_data['Pathway_Short'] = plot_data['Pathway_Short'].str.replace(r'\\s*R-HSA-\\d+\\s*$', '', regex=True).str.strip()
    plot_data['Pathway_Short'] = plot_data['Pathway_Short'].str.replace('_', ' ')
    plot_data['Pathway_Short'] = plot_data['Pathway_Short'].apply(lambda x: textwrap.fill(x.title(), width=34))

    fig, ax = plt.subplots(figsize=(9.2, 8.2))
    y_pos = np.arange(len(plot_data))

    # Lollipop stems
    ax.hlines(y=y_pos, xmin=0, xmax=plot_data['SignedLogFDR'],
              color=DARK_PASTELS['warm_grey'], alpha=0.4, linewidth=1.5)

    colors = [DARK_PASTELS['muted_coral'] if d == 'Up' else DARK_PASTELS['muted_teal']
              for d in plot_data['Direction']]
    sizes = plot_data['NGenes'].clip(upper=200) * 2.5
    ax.scatter(plot_data['SignedLogFDR'], y_pos, c=colors, s=sizes,
               zorder=5, alpha=0.85, edgecolors='#333333', linewidth=0.5)

    ax.set_yticks(y_pos)
    ax.set_yticklabels(plot_data['Pathway_Short'], fontsize=9)
    ax.set_xlabel("← Divergent (Down)   |   Conserved (Up) →\n-log10(FDR)",
                  fontsize=12, fontweight='bold')
    ax.set_title("Immune-Related Reactome Pathway Conservation in Lamprey", fontsize=15, fontweight='bold', pad=15)
    ax.axvline(0, color='#333333', linestyle='-', linewidth=1.2, alpha=0.6)
    ax.grid(axis='x', alpha=0.3)
    ax.text(0.02, 1.01, "Top 10 immune pathways per direction", transform=ax.transAxes,
            fontsize=9, color='#555555')

    from matplotlib.lines import Line2D
    legend_elements = [
        Line2D([0], [0], marker='o', color='w', markerfacecolor=DARK_PASTELS['muted_coral'],
               markersize=10, label='Conserved (Up)', markeredgecolor='#333333'),
        Line2D([0], [0], marker='o', color='w', markerfacecolor=DARK_PASTELS['muted_teal'],
               markersize=10, label='Divergent (Down)', markeredgecolor='#333333'),
    ]
    ax.legend(handles=legend_elements, loc='upper left', bbox_to_anchor=(1.02, 1), frameon=True)

    plt.tight_layout()
    plt.savefig(OUT_DIR / "fig2_panel_c_pathways.png", dpi=300, bbox_inches='tight')
    print(f"Saved: {OUT_DIR / 'fig2_panel_c_pathways.png'}")
    plt.close()


def beautify_suppfig_overall_pathways():
    """Broad pathway landscape moved to the supplement."""
    print("Generating supplementary overall pathway lollipop...")

    if not PATHWAY_CSV.exists():
        print(f"  SKIPPED - {PATHWAY_CSV} not found")
        return

    df = pd.read_csv(PATHWAY_CSV)
    if 'Database' in df.columns:
        df = df[df['Database'] == 'Reactome']
    if 'Pathway' not in df.columns:
        print("  SKIPPED - pathway table missing Pathway column")
        return

    top_up = df[df['Direction'] == 'Up'].sort_values('FDR').head(10).copy()
    top_down = df[df['Direction'] == 'Down'].sort_values('FDR').head(10).copy()
    plot_data = pd.concat([top_down, top_up], ignore_index=True)
    plot_data['LogFDR'] = -np.log10(plot_data['FDR'].clip(lower=1e-50))
    plot_data['SignedLogFDR'] = plot_data['LogFDR'] * np.where(plot_data['Direction'] == 'Up', 1, -1)
    plot_data = plot_data.sort_values('SignedLogFDR')
    plot_data['Pathway_Short'] = plot_data['Pathway'].apply(lambda x: clean_pathway_label(x, width=34))

    fig, ax = plt.subplots(figsize=(9.2, 8.2))
    y_pos = np.arange(len(plot_data))

    ax.hlines(
        y=y_pos,
        xmin=0,
        xmax=plot_data['SignedLogFDR'],
        color=DARK_PASTELS['warm_grey'],
        alpha=0.4,
        linewidth=1.5,
    )

    colors = [
        DARK_PASTELS['muted_coral'] if d == 'Up' else DARK_PASTELS['muted_teal']
        for d in plot_data['Direction']
    ]
    sizes = plot_data['NGenes'].clip(upper=200) * 2.5
    ax.scatter(
        plot_data['SignedLogFDR'],
        y_pos,
        c=colors,
        s=sizes,
        zorder=5,
        alpha=0.85,
        edgecolors='#333333',
        linewidth=0.5,
    )

    ax.set_yticks(y_pos)
    ax.set_yticklabels(plot_data['Pathway_Short'], fontsize=9)
    ax.set_xlabel("← Divergent (Down)   |   Conserved (Up) →\n-log10(FDR)", fontsize=12, fontweight='bold')
    ax.set_title('Reactome Pathway Conservation in Lamprey', fontsize=15, fontweight='bold', pad=15)
    ax.axvline(0, color='#333333', linestyle='-', linewidth=1.2, alpha=0.6)
    ax.grid(axis='x', alpha=0.3)
    ax.text(0.02, 1.01, "Top 10 pathways per direction", transform=ax.transAxes,
            fontsize=9, color='#555555')

    from matplotlib.lines import Line2D
    legend_elements = [
        Line2D([0], [0], marker='o', color='w', markerfacecolor=DARK_PASTELS['muted_coral'],
               markersize=10, label='Conserved (Up)', markeredgecolor='#333333'),
        Line2D([0], [0], marker='o', color='w', markerfacecolor=DARK_PASTELS['muted_teal'],
               markersize=10, label='Divergent (Down)', markeredgecolor='#333333'),
    ]
    ax.legend(handles=legend_elements, loc='upper left', bbox_to_anchor=(1.02, 1), frameon=True)

    plt.tight_layout()
    plt.savefig(OUT_DIR / "suppfig_overall_pathway_lollipop.png", dpi=300, bbox_inches='tight')
    print(f"Saved: {OUT_DIR / 'suppfig_overall_pathway_lollipop.png'}")
    plt.close()

# ============================================================================
# FIGURE 2D: Lamprey Expansions and Contractions
# ============================================================================
def beautify_fig2d():
    """Immune family expansion panel grounded in the supplementary family table."""
    print("Generating beautified Figure 2D...")
    family_csv = BASE_DIR / "RESULTS" / "tables" / "supplementary_table3_gene_family_expansion.csv"
    if not family_csv.exists():
        print(f"  SKIPPED - {family_csv} not found")
        return

    df = pd.read_csv(family_csv).copy()
    df['FoldNumeric'] = df['Fold_Increase'].astype(str).str.replace('x', '', regex=False).astype(float)
    df = df.sort_values(['FoldNumeric', 'Combined_Total_Count'], ascending=[True, True])
    df['Label'] = df['Gene_Family'].apply(lambda x: textwrap.fill(x.replace(' & ', ' + '), width=26))

    fig, ax = plt.subplots(figsize=(9.8, 5.9))
    y = np.arange(len(df))

    ax.barh(
        y,
        df['Ensembl_Baseline_Count'],
        color=DARK_PASTELS['slate_blue'],
        edgecolor='#333333',
        linewidth=1.0,
        label='Ensembl baseline',
    )
    ax.barh(
        y,
        df['Evo2_Novel_Rescued'],
        left=df['Ensembl_Baseline_Count'],
        color=DARK_PASTELS['dusty_rose'],
        edgecolor='#333333',
        linewidth=1.0,
        label='Evo2 novel rescued',
    )

    for yi, (_, row) in enumerate(df.iterrows()):
        total = int(row['Combined_Total_Count'])
        ax.text(total + max(df['Combined_Total_Count']) * 0.015, yi, f"{row['Fold_Increase']}",
                va='center', fontsize=9.6, fontweight='bold', color='#333333')
        if int(row['Evo2_Novel_Rescued']) > 0:
            ax.text(
                int(row['Ensembl_Baseline_Count']) + int(row['Evo2_Novel_Rescued']) / 2,
                yi,
                f"+{int(row['Evo2_Novel_Rescued']):,}",
                ha='center',
                va='center',
                fontsize=8.8,
                color='white',
                fontweight='bold',
            )

    ax.set_yticks(y)
    ax.set_yticklabels(df['Label'], fontsize=10)
    ax.set_xlabel('Family size in the Ensembl + Evo2 structural catalog', fontsize=12, fontweight='bold')
    ax.set_title('Immune Family Expansion After Structural Rescue', fontsize=15, fontweight='bold', pad=12)
    ax.text(0.02, 1.01, 'Right-side labels show fold increase relative to Ensembl baseline',
            transform=ax.transAxes, fontsize=9, color='#555555')
    ax.grid(axis='x', alpha=0.25)
    ax.legend(frameon=True, loc='lower right')

    plt.tight_layout()
    plt.savefig(OUT_DIR / "fig2_panel_d_immune_family_expansion.png", dpi=300, bbox_inches='tight')
    print(f"Saved: {OUT_DIR / 'fig2_panel_d_immune_family_expansion.png'}")
    plt.close()

# ============================================================================
# FIGURE 2E: Gene Family Conservation
# ============================================================================
def beautify_fig2e():
    print("Generating beautified Figure 2E...")
    # Using existing data or recreating a summarized barplot 
    # Let's read the family expansion table if it exists
    family_csv = BASE_DIR / "RESULTS" / "tables" / "supplementary_table3_gene_family_expansion.csv"
    if not family_csv.exists():
        print("  SKIPPED - Family expansion CSV not found")
        return
        
    df = pd.read_csv(family_csv)
    
    fig, ax = plt.subplots(figsize=(8, 6))
    
    # Plot baseline vs novel
    x = np.arange(len(df))
    width = 0.35
    
    ax.bar(x - width/2, df['Ensembl_Baseline_Count'], width, 
           label='Ensembl Baseline', color=DARK_PASTELS['slate_blue'],
           edgecolor='#333333', linewidth=1)
    ax.bar(x + width/2, df['Evo2_Novel_Rescued'], width, 
           label='Evo2 Novel Rescued', color=DARK_PASTELS['terracotta'],
           edgecolor='#333333', linewidth=1)
           
    ax.set_ylabel('Number of Genes', fontsize=12, fontweight='bold')
    ax.set_title('Gene Family Expansion in Immune Compartment', fontsize=14, fontweight='bold', pad=15)
    ax.set_xticks(x)
    
    # Shorten names for display
    short_names = []
    for name in df['Gene_Family']:
        if '(' in name:
            short_names.append(name.split('(')[0].strip())
        else:
            short_names.append(name)
            
    ax.set_xticklabels(short_names, rotation=45, ha='right', fontsize=11)
    ax.legend(frameon=True)
    ax.grid(axis='y', alpha=0.3)
    
    # Log scale if max is very high
    if df['Combined_Total_Count'].max() > 500:
        ax.set_yscale('log')
        ax.set_ylabel('Number of Genes (Log Scale)', fontsize=12, fontweight='bold')
        
    plt.tight_layout()
    plt.savefig(OUT_DIR / "fig2_panel_e_genefamily.png", dpi=300, bbox_inches='tight')
    print(f"Saved: {OUT_DIR / 'fig2_panel_e_genefamily.png'}")
    plt.close()

# ============================================================================
# FIGURE 3A: Representative Pathway Trajectories
# ============================================================================
def beautify_fig3a():
    """Representative pathway trajectories across the phylogenetic anchors."""
    print("Generating beautified Figure 3A...")

    pathway_scores_file = BASE_DIR / "RESULTS" / "tables" / "pathway_level_conservation_scores.csv"
    if not pathway_scores_file.exists():
        print(f"  SKIPPED - {pathway_scores_file} not found")
        return

    df = pd.read_csv(pathway_scores_file)
    for col in ['human_score', 'zfish_score', 'shark_score', 'octopus_score']:
        df[col] = pd.to_numeric(df[col], errors='coerce')

    curated = {
        'Bilaterian Core': [
            ('Cell Cycle R-HSA-1640170', 'Cell Cycle'),
            ('DNA Methylation R-HSA-5334118', 'DNA Methylation'),
            ('Metabolism Of RNA R-HSA-8953854', 'RNA Metabolism'),
        ],
        'Immune Shift': [
            ('Toll Like Receptor 3 (TLR3) Cascade R-HSA-168164', 'TLR3 Cascade'),
            ('Interferon Gamma Signaling R-HSA-877300', 'Interferon Gamma'),
            ('CD28 Dependent Vav1 Pathway R-HSA-389359', 'CD28-VAV1'),
        ],
        'Receptor / Sensory Divergence': [
            ('Tachykinin Receptors Bind Tachykinins R-HSA-380095', 'Tachykinin Receptors'),
            ('P2Y Receptors R-HSA-417957', 'P2Y Receptors'),
            ('LGI-ADAM Interactions R-HSA-5682910', 'LGI-ADAM'),
        ],
    }

    category_colors = {
        'Bilaterian Core': ['#7A6FA8', '#9B7FA8', '#B29BC5'],
        'Immune Shift': ['#7FA884', '#5B7C99', '#B57281'],
        'Receptor / Sensory Divergence': ['#C08974', '#D4918B', '#6FA8A8'],
    }

    x = np.arange(4)
    species = ['Octopus', 'Shark', 'Zebrafish', 'Human']
    fig, axes = plt.subplots(1, 3, figsize=(16.2, 4.9), sharey=True, gridspec_kw={'wspace': 0.18})

    for ax, (category, names) in zip(axes, curated.items()):
        palette = category_colors[category]
        end_rows = []
        for idx, (pathway, display_label) in enumerate(names):
            row = df[df['pathways'] == pathway]
            if row.empty:
                continue
            row = row.iloc[0]
            scores = [
                row['octopus_score'],
                row['shark_score'],
                row['zfish_score'],
                row['human_score'],
            ]
            ax.plot(
                x,
                scores,
                marker='o',
                markersize=5,
                linewidth=2.2,
                color=palette[idx % len(palette)],
                alpha=0.95,
            )
            end_rows.append((scores[-1], display_label, palette[idx % len(palette)]))

        end_rows = sorted(end_rows, key=lambda item: item[0])
        raw_ys = [item[0] for item in end_rows]
        if raw_ys:
            label_span = max(0.038, (max(raw_ys) - min(raw_ys)) + 0.022)
            center = float(np.mean(raw_ys))
            lower = max(0.855, center - label_span / 2)
            upper = min(0.992, center + label_span / 2)
            if upper - lower < 0.024:
                upper = min(0.992, lower + 0.024)
            adjusted_ys = np.linspace(lower, upper, len(raw_ys)).tolist()
        else:
            adjusted_ys = []
        for (raw_y, label, color), label_y in zip(end_rows, adjusted_ys):
            ax.plot([3.0, 3.16], [raw_y, label_y], color=color, linewidth=0.8, alpha=0.75, clip_on=False)
            ax.text(
                3.20,
                label_y,
                label,
                fontsize=8.2,
                va='center',
                ha='left',
                color=color,
                fontweight='bold',
                clip_on=False,
            )
        ax.set_title(category, fontsize=12, fontweight='bold')
        ax.set_xticks(x)
        ax.set_xticklabels(species, rotation=45, ha='right')
        ax.grid(axis='y', alpha=0.25)
        ax.axhline(THRESH_VERT, color='#999999', linestyle='--', linewidth=1.0, alpha=0.7)
        ax.set_xlim(-0.15, 3.95)

    axes[0].set_ylabel('Median ESM-2 similarity', fontsize=12, fontweight='bold')
    axes[0].set_ylim(0.84, 1.005)
    fig.suptitle('Representative Phylogenetic Trajectories of Lamprey Pathways',
                 fontsize=15, fontweight='bold', y=1.02)
    fig.text(0.5, -0.01, 'Reference species ordered from invertebrate outgroup to vertebrate anchors',
             ha='center', fontsize=10, color='#555555')
    plt.subplots_adjust(left=0.06, right=0.995, top=0.82, bottom=0.22, wspace=0.18)
    plt.savefig(OUT_DIR / "fig3_panel_a_pathway_trajectories.png", dpi=300, bbox_inches='tight')
    print(f"Saved: {OUT_DIR / 'fig3_panel_a_pathway_trajectories.png'}")
    plt.close()


# ============================================================================
# FIGURE 3B: Immune Pathway Branch Shift
# ============================================================================
def beautify_fig3b():
    """Dumbbell plot of vertebrate-vs-octopus shifts for immune pathways."""
    print("Generating beautified Figure 3B...")

    pathway_scores_file = BASE_DIR / "RESULTS" / "tables" / "pathway_level_conservation_scores.csv"
    if not pathway_scores_file.exists():
        print(f"  SKIPPED - {pathway_scores_file} not found")
        return

    df = pd.read_csv(pathway_scores_file)
    for col in ['human_score', 'zfish_score', 'shark_score', 'octopus_score']:
        df[col] = pd.to_numeric(df[col], errors='coerce')
    df['vertebrate_mean'] = df[['human_score', 'zfish_score', 'shark_score']].mean(axis=1)
    df['delta_vs_octopus'] = df['vertebrate_mean'] - df['octopus_score']

    immune_mask = df['pathways'].str.contains(
        'Immune|Interferon|Toll|B cell|TCR|Dectin|Interleukin|Cytokine|Complement|Fc|Antigen|CD28|Neutrophil',
        case=False,
        na=False,
    )
    plot_df = df[immune_mask].copy()
    plot_df = plot_df.sort_values('delta_vs_octopus', ascending=False).head(12)
    plot_df = plot_df.sort_values('delta_vs_octopus', ascending=True)

    fig, ax = plt.subplots(figsize=(8.8, 5.8))
    y = np.arange(len(plot_df))
    sizes = plot_df['n_genes'].clip(lower=1, upper=140) * 4.0 + 18

    ax.hlines(y, plot_df['octopus_score'], plot_df['vertebrate_mean'],
              color='#A9A9A9', linewidth=2.2, alpha=0.8)
    ax.scatter(plot_df['octopus_score'], y, s=sizes, color=DARK_PASTELS['steel_blue'],
               edgecolors='white', linewidths=0.8, label='Octopus', zorder=3)
    ax.scatter(plot_df['vertebrate_mean'], y, s=sizes, color=DARK_PASTELS['dusty_rose'],
               edgecolors='white', linewidths=0.8, label='Mean vertebrate', zorder=4)

    labels = [clean_pathway_label(name, width=30) for name in plot_df['pathways']]
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=9)
    ax.set_xlabel('Median ESM-2 similarity', fontsize=12, fontweight='bold')
    ax.set_title('Immune Pathway Branch Shifts Relative to the Octopus Outgroup',
                 fontsize=15, fontweight='bold', pad=12)
    ax.grid(axis='x', alpha=0.25)
    ax.set_xlim(plot_df['octopus_score'].min() - 0.01, plot_df['vertebrate_mean'].max() + 0.015)

    for yi, delta in zip(y, plot_df['delta_vs_octopus']):
        ax.text(ax.get_xlim()[1] - 0.0005, yi, f'Δ={delta:.3f}', ha='right', va='center',
                fontsize=8.5, color='#444444')

    ax.legend(loc='lower right', frameon=True)
    plt.tight_layout()
    plt.savefig(OUT_DIR / "fig3_panel_b_immune_branch_shift.png", dpi=300, bbox_inches='tight')
    print(f"Saved: {OUT_DIR / 'fig3_panel_b_immune_branch_shift.png'}")
    plt.close()


def beautify_fig3b_lamprey_genes():
    """Supplementary lamprey immune-gene branch shifts using deduplicated ortholog groups."""
    print("Generating supplementary lamprey immune-gene branch shifts...")

    combined = load_combined_reference()
    plot_df = combined.dropna(subset=['vertebrate_mean', 'octopus_score', 'final_name']).copy()
    plot_df['delta_vs_octopus'] = plot_df['vertebrate_mean'] - plot_df['octopus_score']

    immune_gene_mask = plot_df['final_name'].astype(str).str.upper().str.match(
        r'^(IRAK2|STAT4|NFATC4|IL36RN|TLR3|JAK3|CFI|NCOA4|OPTN|IL12B|RELB|NFKB1|NFKB2)$',
        na=False,
    )
    gene_df = plot_df[immune_gene_mask].copy()
    gene_df = gene_df.sort_values('delta_vs_octopus', ascending=False).head(10)
    gene_df = gene_df.sort_values('delta_vs_octopus', ascending=True)

    if gene_df.empty:
        print("  SKIPPED - no qualifying immune-linked ortholog groups found")
        return

    fig, ax = plt.subplots(figsize=(7.8, 4.8))
    y = np.arange(len(gene_df))

    ax.hlines(y, gene_df['octopus_score'], gene_df['vertebrate_mean'],
              color='#A9A9A9', linewidth=2.0, alpha=0.8)
    ax.scatter(gene_df['octopus_score'], y, s=78, color=DARK_PASTELS['steel_blue'],
               edgecolors='white', linewidths=0.8, label='Octopus', zorder=3)
    ax.scatter(gene_df['vertebrate_mean'], y, s=78, color=DARK_PASTELS['dusty_rose'],
               edgecolors='white', linewidths=0.8, label='Mean vertebrate', zorder=4)

    ax.set_yticks(y)
    ax.set_yticklabels(gene_df['final_name'], fontsize=9.5)
    ax.set_xlabel('Median ESM-2 similarity', fontsize=12, fontweight='bold')
    ax.set_title('Lamprey Immune-Linked Gene Branch Shifts', fontsize=14, fontweight='bold', pad=12)
    ax.grid(axis='x', alpha=0.25)
    ax.set_xlim(gene_df['octopus_score'].min() - 0.01, gene_df['vertebrate_mean'].max() + 0.015)

    for yi, delta in zip(y, gene_df['delta_vs_octopus']):
        ax.text(ax.get_xlim()[1] - 0.0005, yi, f'Δ={delta:.3f}', ha='right', va='center',
                fontsize=8.5, color='#444444')

    ax.legend(loc='lower right', frameon=True)
    plt.tight_layout()
    plt.savefig(OUT_DIR / "suppfig_lamprey_immune_gene_branch_shift.png", dpi=300, bbox_inches='tight')
    print(f"Saved: {OUT_DIR / 'suppfig_lamprey_immune_gene_branch_shift.png'}")
    plt.close()

# ============================================================================
# MAIN EXECUTION
# ============================================================================
if __name__ == "__main__":
    set_publication_style()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    print("=" * 70)
    print("BEAUTIFYING ALL FIGURES WITH DARKER PASTEL PALETTE")
    print("=" * 70)

    beautify_fig1b()
    beautify_fig1c()
    beautify_fig2a()
    beautify_fig2b()
    beautify_fig2c()
    beautify_suppfig_overall_pathways()
    beautify_fig2d()
    beautify_fig3a()
    beautify_fig3b()
    beautify_fig3b_lamprey_genes()

    print("\n" + "=" * 70)
    print("BEAUTIFICATION COMPLETE!")
    print("=" * 70)
