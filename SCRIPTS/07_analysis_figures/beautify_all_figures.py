"""
Beautify all manuscript figures with darker pastel color scheme
and improved typography for publication quality.

Manuscript panels produced (file-prefix → manuscript figure):
  Fig. 1A  — fig1_elephant_shark_raw_exon_recovery.png   (or via SLURM step)
  Fig. 2A  — fig1_panel_b_counts.png
  Fig. 2B  — fig1_panel_c_structure.png
  Fig. 2C  — fig1_panel_d_scatter.png  (also generates generate_fig2c_with_driver_genes.py companion)
  Fig. 3A  — fig2_panel_a_stratification.png
  Fig. 3B  — fig2_panel_b_phylo_space.png
  Fig. 3D  — fig2_panel_d_immune_family_expansion.png
  Supp S7  — suppfig_immune_family_expansion_full.png
  Fig. 4A  — fig3_panel_a_core_trajectories.png
  Fig. 4B  — fig3_panel_b_immune_shift_trajectories.png
"""
import matplotlib.pyplot as plt
import matplotlib as mpl
import matplotlib.patheffects as pe
from matplotlib.patches import FancyBboxPatch
import seaborn as sns
import pandas as pd
import numpy as np
import textwrap
import re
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
        'savefig.pad_inches': 0.01,

        # Font
        'font.family': 'sans-serif',
        'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
        'font.size': 14,
        'axes.labelsize': 16,
        'axes.titlesize': 18,
        'axes.titleweight': 'bold',
        'xtick.labelsize': 14,
        'ytick.labelsize': 14,
        'legend.fontsize': 13,
        'legend.title_fontsize': 14,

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
LAB_DIR = Path("/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation")
DATA_DIR = Path("/dartfs-hpc/scratch/f007z2t/lamprey_annotation/final_annotation_refseq")
OUT_DIR = BASE_DIR / "RESULTS" / "figures"

BASELINE_CSV = Path(
    os.environ.get(
        "BASELINE_CSV",
        str(LAB_DIR / "final_annotation_refseq" / "refseq_consensus_annotation.csv"),
    )
)
EVO2_CSV = Path(os.environ.get("EVO2_CSV", str(DATA_DIR / "evo2_consensus_annotation_refseq_20260520_frozen.csv")))
PATHWAY_CSV = Path(os.environ.get("PATHWAY_CSV", str(BASE_DIR / "RESULTS" / "tables" / "pathway_conservation_results.csv")))
FULL_RESCUE_CSV = BASE_DIR / "RESULTS" / "tables" / "full_rescue_space_classification.csv"
BASELINE_LABEL = os.environ.get("BASELINE_LABEL", "RefSeq baseline")

THRESH_VERT = float(os.environ.get("THRESH_VERT", "0.9586894512176514"))
THRESH_BILAT = float(os.environ.get("THRESH_BILAT", "0.974533200263977"))


def load_combined_reference(deduplicate=True):
    """Load the baseline and Evo2 consensus tables.

    By default this collapses multiple loci onto one named ortholog group.
    Set ``deduplicate=False`` to retain all annotated loci.
    """
    df_ens = pd.read_csv(BASELINE_CSV).copy()
    df_evo = pd.read_csv(EVO2_CSV).copy()

    baseline_id_col = None
    for candidate in ['ensembl_id', 'refseq_protein_id', 'gene_id', 'braker_id', 'evo2_id']:
        if candidate in df_ens.columns:
            baseline_id_col = candidate
            break
    if baseline_id_col is not None:
        df_ens[baseline_id_col] = df_ens[baseline_id_col].astype(str).str.split('.').str[0]
        df_ens['id'] = df_ens[baseline_id_col]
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


def clean_pathway_label(name, width=None, replacements=None):
    label = str(name)
    label = label.replace('REACTOME_', '')
    label = label.split(' R-')[0]
    label = label.replace('_', ' ').strip().title()
    if replacements:
        for source, target in replacements.items():
            label = label.replace(source, target)
    if width is not None:
        label = textwrap.fill(label, width=width)
    return label


IMMUNE_PATHWAY_PATTERN = (
    r'Immune|Interferon|Toll|B cell|TCR|Dectin|Interleukin|Cytokine|Complement|Fc|'
    r'Antigen|CD28|Neutrophil|MHC|Leukocyte|Lymphocyte|Macrophage|Immunoglob'
)


IMMUNE_PATHWAY_LABEL_ALIASES = {
    'REACTOME_CLEC7A_DECTIN_1_SIGNALING': 'Dectin-1 label\n(PSMC3/SEM1)',
    'REACTOME_CROSS_PRESENTATION_OF_SOLUBLE_EXOGENOUS_ANTIGENS_ENDOSOMES':
        'Cross-presentation label\n(PSMC3/SEM1)',
    'REACTOME_DECTIN_1_MEDIATED_NONCANONICAL_NF_KB_SIGNALING':
        'Dectin-1 noncanonical\nlabel (PSMC3/SEM1)',
    'REACTOME_DOWNSTREAM_TCR_SIGNALING': 'TCR label\n(PSMC3/SEM1)',
    'REACTOME_TCR_SIGNALING': 'TCR signaling label\n(PSMC3/SEM1)',
    'REACTOME_FC_EPSILON_RECEPTOR_FCERI_SIGNALING': 'FcERI label\n(PSMC3/SEM1)',
    'REACTOME_FCERI_MEDIATED_NF_KB_ACTIVATION': 'FcERI-NF-kB label\n(PSMC3/SEM1)',
    'REACTOME_DOWNSTREAM_SIGNALING_EVENTS_OF_B_CELL_RECEPTOR_BCR':
        'BCR label\n(PSMC3/SEM1)',
    'REACTOME_INTERLEUKIN_1_SIGNALING': 'IL-1 label\n(PSMC3/SEM1)',
    'REACTOME_INTERLEUKIN_1_FAMILY_SIGNALING': 'IL-1 family label\n(PSMC3/SEM1/PTPN6)',
    'REACTOME_DECTIN_2_FAMILY': 'Dectin-2 family\n(MUC-like hits)',
    'REACTOME_NEUTROPHIL_DEGRANULATION': 'Neutrophil\ndegranulation',
    'REACTOME_INTERFERON_SIGNALING': 'IFN signaling\n(IFI44L/PTPN6)',
    'REACTOME_INTERLEUKIN_4_AND_INTERLEUKIN_13_SIGNALING': 'IL-4 / IL-13\n(MCL1/MUC1)',
    'REACTOME_ANTIGEN_ACTIVATES_B_CELL_RECEPTOR_BCR_LEADING_TO_GENERATION_OF_SECOND_MESSENGERS':
        'BCR 2nd messengers\n(single-gene label)',
    'REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION': 'Ag processing /\ncross-presentation',
    'REACTOME_CLASS_I_MHC_MEDIATED_ANTIGEN_PROCESSING_PRESENTATION':
        'Ag processing /\nMHC-I label',
}

def immune_pathway_display_label(name, width=None):
    if name in IMMUNE_PATHWAY_LABEL_ALIASES:
        return IMMUNE_PATHWAY_LABEL_ALIASES[name]
    pathway_replacements = {
        'Interleukin': 'IL',
        'Interferon': 'IFN',
        'Signaling': 'Sig.',
        'Dependent': 'Dep.',
        'Mediated': 'Med.',
        'Antigen Presentation': 'Ag Presentation',
        'Cross Presentation': 'Cross-presentation',
        'Immune System': 'Immune',
    }
    return clean_pathway_label(name, width=width, replacements=pathway_replacements)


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

    fig, ax = plt.subplots(figsize=(8.6, 6.4))

    # Core counts for the frozen manuscript structural catalog.
    if FULL_RESCUE_CSV.exists():
        counts = pd.read_csv(FULL_RESCUE_CSV)['annotation_source'].value_counts()
        ensembl = int(counts.get('Baseline', counts.get('Ensembl', 0)))
        evo2_novel = int(counts.get('Evo2', 0))
    else:
        ensembl = 10415
        evo2_novel = 20871
    combined = ensembl + evo2_novel

    x = [f'{BASELINE_LABEL}\n', 'Combined\nReference']
    # Baseline bar
    ax.bar(x[0], ensembl, color=DARK_PASTELS['slate_blue'],
           edgecolor='#333333', linewidth=1.5, alpha=0.9, label=BASELINE_LABEL)
    # Stacked bar: baseline + Evo2 novel
    ax.bar(x[1], ensembl, color=DARK_PASTELS['slate_blue'],
           edgecolor='#333333', linewidth=1.5, alpha=0.9)
    ax.bar(x[1], evo2_novel, bottom=ensembl, color=DARK_PASTELS['dusty_rose'],
           edgecolor='#333333', linewidth=1.5, alpha=0.9, label='Evo2 novel')

    # Value labels
    ax.text(0, ensembl + 500, f'{ensembl:,}', ha='center', va='bottom',
            fontsize=15.2, fontweight='bold', color='#333333')
    ax.text(1, combined + 500, f'{combined:,}', ha='center', va='bottom',
            fontsize=15.2, fontweight='bold', color='#333333')
    ax.text(1, ensembl + evo2_novel/2, f'+{evo2_novel:,}', ha='center',
            va='center', fontsize=14.0, fontweight='bold', color='#333333')

    ax.set_ylabel('Protein-Coding Gene Models', fontsize=16.5, fontweight='bold')
    ax.set_ylim(0, max(36000, int(combined * 1.15)))
    ax.grid(axis='y', alpha=0.3)
    ax.set_axisbelow(True)
    ax.tick_params(axis='both', labelsize=14.8)
    ax.legend(loc='upper left', frameon=True, fontsize=13.8)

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

    if not BASELINE_CSV.exists() or not EVO2_CSV.exists():
        print(f"  SKIPPED - missing baseline or Evo2 score file: {BASELINE_CSV} / {EVO2_CSV}")
        return

    df_ens = pd.read_csv(BASELINE_CSV)
    df_evo = pd.read_csv(EVO2_CSV)

    ens_scores = pd.to_numeric(df_ens['human_score'], errors='coerce').dropna()
    evo_scores = pd.to_numeric(df_evo['human_score'], errors='coerce').dropna()

    fig, ax = plt.subplots(1, 1, figsize=(8.5, 5.8))

    ax.hist(
        ens_scores,
        bins=50,
        color=DARK_PASTELS['slate_blue'],
        alpha=0.68,
        label=f'{BASELINE_LABEL} (n={len(ens_scores):,})',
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
        fontsize=12.8,
        ha='left',
        va='top',
        bbox=dict(boxstyle='round,pad=0.35', facecolor='white', alpha=0.86, edgecolor='#777777'),
    )

    ax.set_xlabel('ESM-2 cosine similarity to Human', fontsize=16.0, fontweight='bold')
    ax.set_ylabel('Count', fontsize=16.0, fontweight='bold')
    ax.set_title(f'Structural Score Distribution: {BASELINE_LABEL} vs Evo2', fontsize=18.0, fontweight='bold')
    ax.tick_params(axis='both', labelsize=14.2)
    ax.legend(loc='upper left', frameon=True, fontsize=12.8)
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

    if not BASELINE_CSV.exists() or not EVO2_CSV.exists():
        print(f"  SKIPPED - missing baseline or Evo2 reference file: {BASELINE_CSV} / {EVO2_CSV}")
        return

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

    fig, ax = plt.subplots(figsize=(10.8, 6.9))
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
                fontsize=14.4, fontweight='bold', color='#333333')
    for bar in locus_bars:
        h = bar.get_height()
        ax.text(bar.get_x() + bar.get_width()/2, h + 350,
                f'{int(h):,}', ha='center', va='bottom',
                fontsize=13.2, color='#444444')

    total_groups = int(sum(group_counts.get(o, 0) for o in items))
    total_loci = int(sum(locus_counts.get(o, 0) for o in items))
    ax.set_ylabel("Count", fontsize=16.5, fontweight='bold')
    ax.set_title(
        f"Evolutionary Stratification of Structural Orthology Calls",
        fontsize=19.0,
        fontweight='bold',
        pad=30,
    )
    ax.text(
        0.02,
        1.03,
        f"Collapsed view: {total_groups:,} unique ortholog groups supported by {total_loci:,} annotated loci",
        transform=ax.transAxes,
        fontsize=12.6,
        color='#555555',
        va='bottom',
    )
    ax.set_ylim(0, max([locus_counts.get(o, 0) for o in items]) * 1.17)
    ax.set_xticks(x)
    ax.set_xticklabels(items, rotation=15, ha='right', fontsize=14.2)
    ax.tick_params(axis='y', labelsize=14.2)
    ax.grid(axis='y', alpha=0.3)
    ax.legend(frameon=True, loc='upper right', fontsize=13.4)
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

    if not BASELINE_CSV.exists() or not EVO2_CSV.exists():
        print(f"  SKIPPED - missing baseline or Evo2 reference file: {BASELINE_CSV} / {EVO2_CSV}")
        return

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

    fig, ax = plt.subplots(figsize=(9.6, 7.0))

    for origin in ['Bilaterian Core', 'Vertebrate Innovation', 'Lamprey-Specific', 'Unclassified']:
        sub = plot_df[plot_df['origin'] == origin]
        if len(sub) == 0:
            continue
        ax.scatter(
            sub['octopus_score'],
            sub['vertebrate_mean'],
            s=10,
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
    # bilaterian-conserved immune/development anchors, vertebrate developmental
    # regulators, and vertebrate-biased exemplars.
    label_groups = [
        {
            # Updated curated set (legacy note: this panel was previously called
            # "Fig 3B" in interim planning docs).
            'regex': r'^(TLR3|SOX10|FYN|TLR4|NFKB1|FOXP3|RUNX1)$',
            'subset': label_source_df[label_source_df['origin'] == 'Bilaterian Core'],
            'n': 7,
        },
        {
            'regex': r'^(WNT9A|POU5F2|FOSL1)$',
            'subset': label_source_df[label_source_df['origin'] == 'Vertebrate Innovation'],
            'n': 3,
        },
        {
            'regex': r'^(NFATC4|IRAK2|STAT4)$',
            'subset': label_source_df[label_source_df['origin'] == 'Vertebrate Innovation'],
            'n': 3,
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
            fontsize=10.8,
            fontweight='bold',
            color='#222222',
            bbox=dict(boxstyle='round,pad=0.18', facecolor='white', edgecolor='none', alpha=0.82),
            zorder=7,
        )

    region_bbox = dict(boxstyle='round,pad=0.18', facecolor='white', edgecolor='none', alpha=0.72)
    ax.text(0.989, 1.0045, 'Bilaterian core', ha='center', va='top',
            fontsize=11.5, fontweight='bold', color=DARK_PASTELS['mauve'], bbox=region_bbox)
    ax.text(0.938, 0.994, 'Vertebrate-biased', ha='center', va='top',
            fontsize=11.5, fontweight='bold', color=DARK_PASTELS['sage_green'], bbox=region_bbox)
    ax.text(0.927, 0.935, 'Diverged / ambiguous', ha='center', va='center',
            fontsize=11.5, fontweight='bold', color=DARK_PASTELS['steel_blue'], bbox=region_bbox)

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
            inset.text(tx, ty - 0.060, "Sea lamprey", fontsize=12.8, va='top', ha='center')
        else:
            inset.text(tx + 0.03, ty, label, fontsize=12.8, va='center')
    inset.text(0.03, 0.90, 'Phylogenetic anchors', fontsize=13.5, fontweight='bold')
    inset.text(0.54, 0.75, 'Gnathostomes', fontsize=11.6, color='#555555')
    inset.text(0.02, 0.05, 'Outgroup', fontsize=11.4, color='#555555')

    ax.set_title("Phylogenetic Structural Space of Sea Lamprey Genes", fontsize=20.0, fontweight='bold', pad=12)
    ax.set_xlabel("Octopus structural similarity\n(invertebrate anchor)", fontsize=17.0, fontweight='bold')
    ax.set_ylabel("Mean vertebrate structural similarity\n(Human, Zebrafish, Shark)", fontsize=17.0, fontweight='bold')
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
        fontsize=14.0,
        title='Point color',
        title_fontsize=14.2,
        facecolor='white',
        edgecolor='#BBBBBB',
        framealpha=0.98,
    )
    ax.tick_params(axis='both', labelsize=14.4)
    ax.grid(True, alpha=0.25)
    plt.tight_layout()
    plt.savefig(OUT_DIR / "fig2_panel_b_phylo_space.png", dpi=300, bbox_inches='tight')
    print(f"Saved: {OUT_DIR / 'fig2_panel_b_phylo_space.png'}")
    plt.close()

    from PIL import Image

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

    pair_paths = [
        OUT_DIR / "fig2_panel_a_stratification.png",
        OUT_DIR / "fig2_panel_b_phylo_space.png",
    ]
    pair_sizes = []
    for path in pair_paths:
        with Image.open(path) as im:
            pair_sizes.append(im.size)
    target_size = (max(w for w, _ in pair_sizes), max(h for _, h in pair_sizes))
    for path in pair_paths:
        pad_png_to_canvas(path, target_size)
        print(f"Padded to common canvas: {path} -> {target_size}")

# ============================================================================
# FIGURE 2C: Pathway Conservation
# ============================================================================
def beautify_fig2c():
    """Immune pathway panel collapsed by shared lamprey driver modules."""
    print("Generating beautified Figure 2C...")

    pathway_csv = BASE_DIR / "RESULTS" / "tables" / "pathway_conservation_results.csv"
    label_table = BASE_DIR / "RESULTS" / "tables" / "pathway_label_replacements.tsv"
    if not pathway_csv.exists():
        print(f"  SKIPPED - {pathway_csv} not found")
        return
    if not label_table.exists():
        print(f"  SKIPPED - {label_table} not found")
        return

    df_pathway = pd.read_csv(pathway_csv)
    df_labels = pd.read_csv(label_table, sep='\t')
    if df_pathway.empty or df_labels.empty:
        print("  SKIPPED - pathway label replacement table is empty")
        return

    def clean_key(value):
        text = str(value).upper()
        text = text.replace('REACTOME_', '').replace('KEGG_', '').replace('GOBP_', '')
        text = re.sub(r'\s+R-HSA-\d+$', '', text)
        text = re.sub(r'[^A-Z0-9]+', '', text)
        return text

    label_lookup = df_labels.copy()
    label_lookup['path_key'] = label_lookup['original_label'].map(clean_key)
    label_lookup = label_lookup[['path_key', 'short_label', 'driver_genes', 'notes']].drop_duplicates('path_key')

    df_pathway = df_pathway.copy()
    df_pathway['path_key'] = df_pathway['Pathway'].map(clean_key)
    df_pathway = df_pathway.merge(label_lookup, on='path_key', how='left')

    top_up = df_pathway[df_pathway['Direction'] == 'Up'].sort_values('FDR').head(15).copy()
    top_down = df_pathway[df_pathway['Direction'] == 'Down'].sort_values('FDR').head(15).copy()
    grouped = pd.concat([top_down, top_up], ignore_index=True)
    grouped['module_title'] = grouped['short_label'].fillna(
        grouped['Pathway'].str.replace('REACTOME_', '', regex=False).str.replace('_', ' ', regex=False).str.title()
    )

    def format_driver_text(gene_string):
        genes = [g.strip() for g in str(gene_string).replace(',', ';').split(';') if g.strip()]
        if not genes:
            return textwrap.fill('drivers: N/A', width=27)
        return textwrap.fill('drivers: ' + ', '.join(genes[:5]), width=27)

    if 'driver_genes' not in grouped.columns:
        grouped['driver_genes'] = ''
    grouped['driver_text'] = grouped['driver_genes'].map(format_driver_text)
    grouped['n_labels'] = grouped['driver_genes'].fillna('').apply(
        lambda s: len([g for g in str(s).replace(',', ';').split(';') if g.strip()])
    )
    grouped['log_fdr'] = -np.log10(grouped['FDR'].clip(lower=1e-50))

    fig = plt.figure(figsize=(14.0, 8.6))
    outer = fig.add_gridspec(1, 2, wspace=0.18)
    side_specs = [
        ('Divergent-side modules', outer[0], DARK_PASTELS['muted_teal']),
        ('Conserved-side modules', outer[1], DARK_PASTELS['muted_coral']),
    ]

    for subtitle, slot, color in side_specs:
        inner = slot.subgridspec(1, 2, width_ratios=[2.55, 1.15], wspace=0.03)
        label_ax = fig.add_subplot(inner[0])
        bar_ax = fig.add_subplot(inner[1], sharey=label_ax)

        if 'Divergent' in subtitle:
            sub = grouped[grouped['Direction'] == 'Down'].copy()
        else:
            sub = grouped[grouped['Direction'] == 'Up'].copy()
        sub = sub.sort_values('log_fdr', ascending=False).reset_index(drop=True)
        y = np.arange(len(sub))
        sizes = 210 + sub['n_labels'] * 115
        max_x = max(sub['log_fdr'].max() * 1.20, 2.0)

        label_ax.set_title(subtitle, fontsize=19.4, fontweight='bold', pad=18, color='#333333')
        label_ax.set_xlim(0, 1)
        label_ax.set_ylim(-0.55, len(sub) - 0.45)
        label_ax.invert_yaxis()
        label_ax.axis('off')

        bar_ax.set_xlim(0, max_x)
        bar_ax.set_ylim(-0.55, len(sub) - 0.45)
        bar_ax.invert_yaxis()
        bar_ax.grid(axis='x', alpha=0.22)
        bar_ax.tick_params(axis='x', labelsize=13.8)
        bar_ax.tick_params(axis='y', left=False, labelleft=False)
        bar_ax.set_xlabel('-log10(best FDR)', fontsize=15.6, fontweight='bold')
        bar_ax.spines['left'].set_visible(False)

        for yi, row in sub.iterrows():
            card = FancyBboxPatch(
                (0.02, yi - 0.33),
                0.94,
                0.66,
                boxstyle='round,pad=0.02,rounding_size=0.045',
                linewidth=1.1,
                edgecolor='#B7B7B7',
                facecolor=mpl.colors.to_rgba(color, 0.14),
                transform=label_ax.get_yaxis_transform(),
                clip_on=False,
            )
            label_ax.add_patch(card)
            label_ax.text(
                0.055,
                yi - 0.14,
                row['module_title'],
                transform=label_ax.get_yaxis_transform(),
                va='center',
                ha='left',
                fontsize=15.8,
                fontweight='bold',
                color='#333333',
            )
            label_ax.text(
                0.055,
                yi + 0.08,
                row['driver_text'],
                transform=label_ax.get_yaxis_transform(),
                va='center',
                ha='left',
                fontsize=12.4,
                color='#555555',
                linespacing=1.15,
            )
            label_ax.text(
                0.935,
                yi - 0.14,
                f"{int(row['n_labels'])} gene" + ('' if int(row['n_labels']) == 1 else 's'),
                transform=label_ax.get_yaxis_transform(),
                va='center',
                ha='right',
                fontsize=11.8,
                color='#333333',
                bbox=dict(
                    boxstyle='round,pad=0.22',
                    facecolor='white',
                    edgecolor='#B7B7B7',
                    linewidth=0.9,
                ),
            )

        bar_ax.hlines(y, 0, sub['log_fdr'], color=color, alpha=0.55, linewidth=4.6)
        bar_ax.scatter(sub['log_fdr'], y, s=sizes, color=color, edgecolors='#333333', linewidths=0.9, zorder=3)

        for yi, row in sub.iterrows():
            label = f"{row['log_fdr']:.1f}"
            bar_ax.text(
                row['log_fdr'],
                yi - 0.28,
                label,
                va='bottom',
                ha='center',
                fontsize=12.4,
                color='#222222',
                fontweight='bold',
                zorder=4,
            )

    fig.subplots_adjust(left=0.04, right=0.985, top=0.90, bottom=0.10)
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
    """Main-text Fig 3D: collapsed single-Complement Evo2 rescue bar.

    Under the current RefSeq-baseline + structural-rescue symbol resolution,
    Complement is the only immune family with measurable Evo2-rescue signal.
    Showing the previous six-family layout misrepresents that breadth, so the
    main-text panel is collapsed to the one family with real signal. The full
    family table (including the flat families) is rendered separately for the
    supplement by ``beautify_fig2d_supplement``.
    """
    print("Generating beautified Figure 3D (collapsed Complement bar)...")
    family_csv = BASE_DIR / "RESULTS" / "tables" / "supplementary_table3_gene_family_expansion.csv"
    if not family_csv.exists():
        print(f"  SKIPPED - {family_csv} not found")
        return

    df = pd.read_csv(family_csv).copy()
    df['FoldNumeric'] = df['Fold_Increase'].astype(str).str.replace('x', '', regex=False).astype(float)

    comp = df[df['Gene_Family'].str.startswith('Complement')]
    if comp.empty:
        print("  SKIPPED - no Complement row in family table")
        return
    row = comp.iloc[0]
    baseline = int(row['Ensembl_Baseline_Count'])
    rescued = int(row['Evo2_Novel_Rescued'])
    total = baseline + rescued
    fold = row['Fold_Increase']
    family_label = row['Gene_Family']

    fig, ax = plt.subplots(figsize=(10.5, 3.0))
    y = [0]
    ax.barh(y, [baseline],
            color=DARK_PASTELS['slate_blue'], edgecolor='#333333', linewidth=1.0,
            label=BASELINE_LABEL)
    ax.barh(y, [rescued], left=[baseline],
            color=DARK_PASTELS['dusty_rose'], edgecolor='#333333', linewidth=1.0,
            label='Evo2 novel rescued')

    ax.text(baseline + rescued / 2, 0, f'+{rescued}',
            ha='center', va='center', fontsize=15, color='white', fontweight='bold')
    ax.text(total + total * 0.02, 0, f'{fold}',
            ha='left', va='center', fontsize=16, fontweight='bold', color='#333333')

    ax.set_yticks(y)
    ax.set_yticklabels([family_label], fontsize=14)
    ax.set_xlabel(f'Family size in the {BASELINE_LABEL} + Evo2 structural catalog',
                  fontsize=13, fontweight='bold')
    ax.set_title('Complement Family: Evo2 Rescue Above the RefSeq Baseline',
                 fontsize=15.5, fontweight='bold', pad=14)
    ax.grid(axis='x', alpha=0.25)
    ax.set_xlim(0, total * 1.18)
    ax.set_ylim(-0.6, 0.6)
    ax.legend(frameon=True, loc='lower right', fontsize=11)

    fig.subplots_adjust(left=0.22, right=0.97, top=0.78, bottom=0.30)
    out_path = OUT_DIR / "fig2_panel_d_immune_family_expansion.png"
    plt.savefig(out_path, dpi=300, bbox_inches='tight')
    print(f"Saved: {out_path}")
    plt.close()

    beautify_fig2d_supplement(df)


def beautify_fig2d_supplement(df=None):
    """Supplement: full immune family expansion table including flat families."""
    print("Generating supplementary full family expansion panel...")
    if df is None:
        family_csv = BASE_DIR / "RESULTS" / "tables" / "supplementary_table3_gene_family_expansion.csv"
        if not family_csv.exists():
            print(f"  SKIPPED - {family_csv} not found")
            return
        df = pd.read_csv(family_csv).copy()
        df['FoldNumeric'] = df['Fold_Increase'].astype(str).str.replace('x', '', regex=False).astype(float)
    df = df.sort_values(['FoldNumeric', 'Combined_Total_Count'], ascending=[True, True])
    df['Label'] = df['Gene_Family'].apply(lambda x: textwrap.fill(x.replace(' & ', ' + '), width=26))

    fig, ax = plt.subplots(figsize=(14.0, 8.0))
    y = np.arange(len(df))
    max_total = float(df['Combined_Total_Count'].max()) if len(df) else 1.0
    x_margin = max(12.0, max_total * 0.08)

    ax.barh(y, df['Ensembl_Baseline_Count'],
            color=DARK_PASTELS['slate_blue'], edgecolor='#333333', linewidth=1.0,
            label=BASELINE_LABEL)
    evo2_has_signal = bool((df['Evo2_Novel_Rescued'] > 0).any())
    ax.barh(y, df['Evo2_Novel_Rescued'], left=df['Ensembl_Baseline_Count'],
            color=DARK_PASTELS['dusty_rose'], edgecolor='#333333', linewidth=1.0,
            label='Evo2 novel rescued' if evo2_has_signal else '_nolegend_')

    for yi, (_, row) in enumerate(df.iterrows()):
        total = int(row['Combined_Total_Count'])
        ax.text(total + max_total * 0.012, yi, f"{row['Fold_Increase']}",
                va='center', fontsize=13.5, fontweight='bold', color='#333333')
        if int(row['Evo2_Novel_Rescued']) > 0:
            ax.text(int(row['Ensembl_Baseline_Count']) + int(row['Evo2_Novel_Rescued']) / 2,
                    yi, f"+{int(row['Evo2_Novel_Rescued']):,}",
                    ha='center', va='center', fontsize=12, color='white', fontweight='bold')

    ax.set_yticks(y)
    ax.set_yticklabels(df['Label'], fontsize=13.5)
    ax.set_xlabel(f'Family size in the {BASELINE_LABEL} + Evo2 structural catalog',
                  fontsize=14.5, fontweight='bold')
    ax.set_title('Immune Family Expansion: Full Family Table', fontsize=17, fontweight='bold', pad=20)
    ax.text(0.02, 1.015, f'Right-side labels show fold increase relative to {BASELINE_LABEL}',
            transform=ax.transAxes, fontsize=12.5, color='#555555', va='bottom')
    ax.grid(axis='x', alpha=0.25)
    ax.tick_params(axis='x', labelsize=12.5)
    ax.legend(frameon=True, loc='lower right', fontsize=11.5)
    ax.set_xlim(0, max_total + x_margin)

    fig.subplots_adjust(left=0.23, right=0.985, top=0.86, bottom=0.11)
    out_path = OUT_DIR / "suppfig_immune_family_expansion_full.png"
    plt.savefig(out_path, dpi=300, bbox_inches='tight')
    print(f"Saved: {out_path}")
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
           label=BASELINE_LABEL, color=DARK_PASTELS['slate_blue'],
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
    df['vertebrate_mean'] = df[['human_score', 'zfish_score', 'shark_score']].mean(axis=1)
    df['vert_vs_octopus'] = df['vertebrate_mean'] - df['octopus_score']

    def short_pathway_label(value, width=44):
        label = str(value).replace('REACTOME_', '').replace('_', ' ')
        label = re.sub(r'\s+R-HSA-\d+\s*$', '', label)
        label = re.sub(r'\s+', ' ', label).strip()
        label = label.title()
        label = label.replace('Nf Kb', 'NF-kB').replace('Mhc', 'MHC')
        label = label.replace('Tcr', 'TCR').replace('Bcr', 'BCR')
        label = label.replace('Ifn', 'IFN').replace('Cd28', 'CD28')
        return textwrap.shorten(label, width=width, placeholder='…')

    def keyword_mask(series, keywords):
        pattern = re.compile('|'.join(re.escape(k) for k in keywords), flags=re.IGNORECASE)
        return series.astype(str).str.contains(pattern, na=False)

    category_specs = {
        'Bilaterian Core': {
            'manual': [
                ('Mitotic Prophase', 'Mitotic Prophase'),
                ('Synthesis of dolichyl-phosphate', 'Dolichyl-P synthesis'),
                ('G2/M DNA replication checkpoint', 'G2/M replication checkpoint'),
                ('SLBP Dependent Processing of Replication-Dependent Histone Pre-mRNAs', 'SLBP-dependent pre-mRNA processing'),
                ('Cohesin Loading onto Chromatin', 'Cohesin loading'),
                ('DNA replication initiation', 'DNA replication initiation'),
                ('Mitochondrial mRNA modification', 'Mitochondrial mRNA modification'),
                ('NFE2L2 regulating TCA cycle genes', 'NFE2L2 -> TCA genes'),
                ('Eukaryotic Translation Termination', 'Translation termination'),
                ('Activation of the mRNA upon binding of the cap-binding complex and eIFs, and subsequent binding to 43S', 'mRNA cap-dependent activation'),
                ('Chromatin modifications during the maternal to zygotic transition (MZT)', 'Chromatin / MZT'),
                ('DNA methylation', 'DNA methylation'),
                ('Degradation of GLI2 by the proteasome', 'Proteasome GLI2 degradation'),
                ('E2F-enabled inhibition of pre-replication complex formation', 'Pre-replication complex inhibition'),
                ('Inhibition of replication initiation of damaged DNA by RB1/E2F1', 'RB1/E2F1 damaged-DNA replication'),
            ],
            'keywords': [
                'cell cycle', 'dna methylation', 'rna metabolism', 'transcription',
                'translation', 'mitochond', 'glycolysis', 'ubiquitin', 'proteasome',
                'chromatin', 'splicing', 'dna repair', 'mitotic', 'replication',
                'nuclear envelope', 'protein import', 'rna processing', 'tca cycle',
            ],
            'sort_cols': ['octopus_score', 'vertebrate_mean', 'human_score'],
            'ascending': [False, False, False],
            'n_keep': 10,
            'title': 'Bilaterian Core',
            'subtitle': 'Deeply conserved housekeeping pathways',
            'threshold': lambda sub: sub['octopus_score'].fillna(0) >= 0.94,
        },
        'Immune Shift': {
            'keywords': [
                'immune', 'interleukin', 'cytokine', 'chemokine', 'complement',
                'antigen', 'mhc', 't cell', 'b cell', 'tcr', 'bcr', 'toll', 'tlr',
                'interferon', 'antiviral', 'leukocyte', 'lymphocyte', 'macrophage',
                'neutrophil', 'nk', 'fc', 'immunoglob', 'il-', 'v(d)j', 'nf-kb',
                'mapk', 'cd28',
            ],
            'sort_cols': ['vert_vs_octopus', 'human_score', 'zfish_score'],
            'ascending': [False, False, False],
            'n_keep': 10,
            'title': 'Immune Shift',
            'subtitle': 'Vertebrate-biased immune pathways',
            'threshold': lambda sub: sub['vert_vs_octopus'].fillna(-999) > 0.003,
        },
        'Receptor / Sensory Divergence': {
            'keywords': [
                'receptor', 'tachykinin', 'p2y', 'lgi', 'adam', 'sensory',
                'olfactory', 'taste', 'light', 'photon', 'auditory', 'gaba',
            ],
            'sort_cols': ['vert_vs_octopus', 'octopus_score', 'human_score'],
            'ascending': [False, False, False],
            'n_keep': 15,
            'title': 'Receptor / Sensory Divergence',
            'subtitle': 'Divergent receptor and sensory pathways',
            'threshold': lambda sub: pd.Series([True] * len(sub), index=sub.index),
        },
    }

    from matplotlib import cm
    _BASE20 = list(cm.get_cmap('tab20').colors)
    _EXTRA = [(0.55, 0.55, 0.6), (0.45, 0.75, 0.45), (0.85, 0.55, 0.7), (0.62, 0.58, 0.8)]
    LINE_PALETTE = _BASE20 + _EXTRA

    def select_category(df_in, spec):
        if 'manual' in spec:
            rows = []
            for pathway, label in spec['manual']:
                row = df_in[df_in['pathways'] == pathway]
                if row.empty:
                    continue
                row = row.iloc[0].copy()
                row['label'] = label
                rows.append(row)
            if not rows:
                return pd.DataFrame()
            sub = pd.DataFrame(rows).reset_index(drop=True)
            return sub

        sub = df_in[keyword_mask(df_in['pathways'], spec['keywords'])].copy()
        if sub.empty:
            return sub
        sub = sub[spec['threshold'](sub)].copy()
        if sub.empty:
            return sub
        sub = sub.sort_values(spec['sort_cols'], ascending=spec['ascending']).drop_duplicates('pathways').head(spec['n_keep'])
        sub = sub.reset_index(drop=True)
        sub['label'] = sub['pathways'].map(short_pathway_label)
        return sub

    selected = {category: select_category(df, spec) for category, spec in category_specs.items()}

    species = ['Octopus', 'Shark', 'Zebrafish', 'Human']
    species_cols = ['octopus_score', 'shark_score', 'zfish_score', 'human_score']
    xs = np.arange(len(species))

    def draw_single_category(ax, category, sub, add_ylabel=False):
        if sub.empty:
            ax.text(0.5, 0.5, f'No data for {category}', ha='center', va='center',
                    transform=ax.transAxes, fontsize=11, color='#888')
            ax.set_axis_off()
            return

        sub = sub.copy().reset_index(drop=True)
        vals = sub[species_cols].to_numpy(dtype=float)
        finite = vals[np.isfinite(vals)]
        ymin = max(0.84, float(finite.min()) - 0.005)
        ymax = min(1.0, float(finite.max()) + 0.005)
        ax.set_xlim(-0.12, 3.78)
        ax.set_ylim(ymin, ymax)
        ax.grid(axis='y', alpha=0.22)
        ax.spines['right'].set_visible(False)

        label_entries = []
        for i, row in sub.iterrows():
            ys = [row[col] for col in species_cols]
            color = LINE_PALETTE[i % len(LINE_PALETTE)]
            ax.plot(xs, ys, color=color, linewidth=2.0, marker='o', markersize=4.6,
                    alpha=0.88, zorder=2)
            label_entries.append({'y': ys[-1], 'label': row['label'], 'color': color})

        label_entries.sort(key=lambda item: item['y'])
        min_sep = max((ymax - ymin) * 0.026, 0.00115)
        placed = []
        cursor = ymin + 0.0007
        for item in label_entries:
            y_lab = max(item['y'], cursor)
            placed.append({**item, 'y_lab': y_lab})
            cursor = y_lab + min_sep
        overflow = placed[-1]['y_lab'] - (ymax - 0.001)
        if overflow > 0:
            for item in placed:
                item['y_lab'] -= overflow

        x_tail = 3.12
        x_text = 3.22
        for item in placed:
            ax.plot([3.0, x_tail], [item['y'], item['y_lab']], color=item['color'],
                    linewidth=0.95, alpha=0.72, clip_on=False)
            ax.text(
                x_text,
                item['y_lab'],
                item['label'],
                ha='left',
                va='center',
                fontsize=9.5,
                color=item['color'],
                clip_on=False,
            )

        ax.set_xticks(xs)
        ax.set_xticklabels(species, rotation=35, ha='right', fontsize=11.5)
        ax.set_title(category_specs[category]['title'], fontsize=15, fontweight='bold', pad=10)
        if add_ylabel:
            ax.set_ylabel('ESM-2 similarity', fontsize=12, fontweight='bold')
        else:
            ax.set_ylabel('')

    fig, axes = plt.subplots(1, 3, figsize=(24.0, 10.8), sharey=False, gridspec_kw={'wspace': 0.34})
    for ax, category in zip(axes, category_specs.keys()):
        draw_single_category(ax, category, selected[category], add_ylabel=ax is axes[0])

    fig.suptitle('Representative Phylogenetic Trajectories of Lamprey Pathways',
                 fontsize=18.5, fontweight='bold', y=1.02)
    plt.subplots_adjust(left=0.06, right=0.985, top=0.86, bottom=0.12, wspace=0.34)
    plt.savefig(OUT_DIR / "fig3_panel_a_pathway_trajectories.png", dpi=300, bbox_inches='tight')
    print(f"Saved: {OUT_DIR / 'fig3_panel_a_pathway_trajectories.png'}")
    plt.close()

    single_outputs = [
        ('Bilaterian Core', OUT_DIR / "fig3_panel_a_core_trajectories.png"),
        ('Immune Shift', OUT_DIR / "fig3_panel_b_immune_shift_trajectories.png"),
        ('Receptor / Sensory Divergence', OUT_DIR / "fig3_panel_c_receptor_divergence_trajectories.png"),
    ]
    saved_paths = []
    for category, out_path in single_outputs:
        sub = selected[category]
        fig, ax = plt.subplots(figsize=(9.4, max(5.8, 0.38 * max(len(sub), 1) + 2.0)))
        draw_single_category(ax, category, sub, add_ylabel=True)
        plt.subplots_adjust(left=0.11, right=0.84, top=0.88, bottom=0.16)
        plt.savefig(out_path, dpi=300, bbox_inches='tight')
        print(f"Saved: {out_path}")
        plt.close()
        saved_paths.append(out_path)

    from PIL import Image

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

    pair_sizes = []
    for path in saved_paths[:2]:
        with Image.open(path) as im:
            pair_sizes.append(im.size)
    target_size = (max(w for w, _ in pair_sizes), max(h for _, h in pair_sizes))
    for path in saved_paths[:2]:
        pad_png_to_canvas(path, target_size)
        print(f"Padded to common canvas: {path} -> {target_size}")


# ============================================================================
# FIGURE 3D: Immune Directional Landscape
# ============================================================================
def beautify_fig3b():
    """Directional immune-pathway landscape used for manuscript Figure 3D."""
    print("Generating beautified Figure 3D immune directional landscape...")

    import sys
    script_dir = Path(__file__).resolve().parent
    if str(script_dir) not in sys.path:
        sys.path.insert(0, str(script_dir))

    from mockup_immune_directional_landscape import save_directional_landscape

    save_directional_landscape(
        OUT_DIR / "fig3_panel_d_immune_directional_landscape.png",
        OUT_DIR / "fig3_panel_d_immune_directional_landscape.pdf",
        png_aliases=[
            OUT_DIR / "fig3_panel_c_immune_directional_landscape.png",
            OUT_DIR / "fig3_panel_d_immune_branch_shift.png",
            OUT_DIR / "fig3_panel_b_immune_branch_shift.png",
        ],
        top_n=15,
        split_out={
            "divergent": OUT_DIR / "fig3_panel_c_immune_directional_divergent.png",
            "conserved": OUT_DIR / "fig3_panel_d_immune_directional_conserved.png",
        },
    )


def beautify_fig3b_lamprey_genes():
    """Supplementary lamprey immune-gene branch shifts using deduplicated ortholog groups."""
    print("Generating supplementary lamprey immune-gene branch shifts...")

    shortlist_csv = BASE_DIR / "RESULTS" / "tables" / "fig3b_vertebrate_biased_immune_genes.csv"
    if shortlist_csv.exists():
        plot_df = pd.read_csv(shortlist_csv).copy()
        plot_df['final_name'] = plot_df['gene'].astype(str)
        plot_df['vertebrate_mean'] = pd.to_numeric(plot_df['vert_score'], errors='coerce')
        plot_df['octopus_score'] = pd.to_numeric(plot_df['octopus_score'], errors='coerce')
        plot_df = plot_df.dropna(subset=['vertebrate_mean', 'octopus_score', 'final_name']).copy()
        plot_df['delta_vs_octopus'] = plot_df['vertebrate_mean'] - plot_df['octopus_score']
    else:
        evo2_frozen = Path(
            "/dartfs-hpc/scratch/f007z2t/lamprey_annotation/final_annotation_refseq/"
            "evo2_consensus_annotation_refseq_20260520_frozen.csv"
        )
        source_csv = evo2_frozen if evo2_frozen.exists() else EVO2_CSV
        if not source_csv.exists():
            print(f"  SKIPPED - {source_csv} not found")
            return

        plot_df = pd.read_csv(source_csv).copy()
        for col in ['human_score', 'zfish_score', 'shark_score', 'octopus_score']:
            if col in plot_df.columns:
                plot_df[col] = pd.to_numeric(plot_df[col], errors='coerce')
        plot_df['vertebrate_mean'] = plot_df[['human_score', 'zfish_score', 'shark_score']].mean(axis=1)
        plot_df = plot_df.dropna(subset=['vertebrate_mean', 'octopus_score', 'final_name']).copy()
        plot_df['delta_vs_octopus'] = plot_df['vertebrate_mean'] - plot_df['octopus_score']

    # Curated manuscript set: keep TLR3/SOX10 and broaden the immune-biased
    # vertebrate labels to include signaling, NF-kB, TLR, antigen-processing,
    # and developmental immune regulators.
    immune_gene_mask = plot_df['final_name'].astype(str).str.upper().str.match(
        r'^(TLR3|SOX10|FYN|TLR4|NFKB1|FOXP3|RUNX1|TRIM14|'
        r'MAPK14|MAPK13|MAPK8|PSMB7|PSMB8|EBF1|PAX5|PAX6|'
        r'TRAF7|TRAF2|IRAK2|NFKBIA|NFKBIB|LYN|BTK|HCK|'
        r'C1QTNF3|C1QTNF2|C1QBP|RUNX1T1|ZFTRAF1|METAP1|METAP2|WFIKKN1|WFIKKN2)$',
        na=False,
    )
    gene_df = plot_df[immune_gene_mask].copy()
    gene_df = gene_df.sort_values('delta_vs_octopus', ascending=False).head(12)
    gene_df = gene_df.sort_values('delta_vs_octopus', ascending=True)

    if gene_df.empty:
        print("  SKIPPED - no qualifying immune-linked ortholog groups found")
        return

    fig, ax = plt.subplots(figsize=(8.6, max(5.0, 0.48 * len(gene_df) + 1.8)))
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
