#!/usr/bin/env python3
"""
Regenerate ALL manuscript figure panels using real pipeline data.
Uses correct data paths and curated gene lists.

Data sources:
  - Ensembl consensus:  scratch/.../ensembl_consensus_annotation.csv  (10,415 genes)
  - Evo2 consensus:     scratch/.../evo2_consensus_annotation.csv     (52,190 unfiltered)
  - BRAKER consensus:   scratch/.../braker_consensus_annotation.csv   (~26K genes)
  - Immune evolution:   RESULTS/data/multi_species/immune_gene_evolution.csv (2,077 genes)
  - Reactome pathways:  RESULTS/data/pathway_conservation_results.csv  (1,787 pathways)
  - Evolutionary bins:  RESULTS/data/multi_species/evolutionary_bins.csv (19,851 genes)
"""

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
import pandas as pd
import numpy as np
import matplotlib.patches as mpatches
from matplotlib.patches import Patch
import re
import gzip
import os
import subprocess
import sys

CONFIG_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "configs"))
sys.path.insert(0, CONFIG_DIR)

from paths import PROJECT_HOME, PROJECT_SCRATCH

# ── CONFIG ──
SCRATCH_DIR = str(PROJECT_SCRATCH)
OUTPUT_DIR = str(PROJECT_HOME / "RESULTS" / "figures")
HOME_DIR = str(PROJECT_HOME)
os.makedirs(OUTPUT_DIR, exist_ok=True)

# Data files
ENSEMBL_GTF = f"{HOME_DIR}/final_annotation/ensembl_plus_evo2.gtf"
BRAKER_GTF = f"{SCRATCH_DIR}/final_annotation/braker_only.fixed.gtf"
EVO2_GTF = f"{SCRATCH_DIR}/evo2_final.v3_corrected.gtf"

# Consensus CSVs
CONSENSUS_CSV = os.environ.get("EVO2_CSV", f"{SCRATCH_DIR}/final_annotation/evo2_consensus_annotation_cfgfix_20260316.csv")
BRAKER_CONSENSUS = f"{SCRATCH_DIR}/final_annotation/braker_consensus_annotation.csv"
ENSEMBL_CONSENSUS = f"{SCRATCH_DIR}/final_annotation/ensembl_consensus_annotation.csv"

# Pathway and immune data (RESULTS directory — correct sources!)
PATHWAY_CSV = os.environ.get("PATHWAY_CSV", f"{HOME_DIR}/RESULTS/tables/pathway_conservation_results.csv")
IMMUNE_CSV = os.environ.get("IMMUNE_CSV", f"{HOME_DIR}/RESULTS/data/multi_species/immune_gene_evolution.csv")
EVOLUTIONARY_BINS_CSV = f"{HOME_DIR}/RESULTS/data/multi_species/evolutionary_bins.csv"

# Thresholds from refreshed empirical nulls
THRESH_VERT = float(os.environ.get("THRESH_VERT", "0.9586894512176514"))
THRESH_BILAT = float(os.environ.get("THRESH_BILAT", "0.974533200263977"))

# Style
sns.set_theme(style="whitegrid", font_scale=1.2)
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['figure.dpi'] = 150

SPECIES_COLORS = {
    'Human': '#e41a1c', 'Zebrafish': '#377eb8',
    'Shark': '#4daf4a', 'Octopus': '#984ea3',
    'Lamprey': '#ff7f00'
}


def load_combined_reference():
    """Load the combined Ensembl + filtered Evo2 reference (~16K genes)."""
    # Ensembl genes (10,415)
    df_ensembl = pd.read_csv(ENSEMBL_CONSENSUS)
    df_ensembl['annotation_source'] = 'Ensembl'
    df_ensembl = df_ensembl.rename(columns={'ensembl_id': 'gene_id'})

    # Evo2 genes — filter to high confidence only (novel loci not in Ensembl)
    df_evo2 = pd.read_csv(CONSENSUS_CSV)
    df_evo2['annotation_source'] = 'Evo2_Novel'
    df_evo2 = df_evo2.rename(columns={'braker_id': 'gene_id'})

    # Filter Evo2 to high confidence and those not already in Ensembl
    df_evo2_hc = df_evo2[df_evo2['confidence'] == 'High'].copy()

    # Deduplicate by final_name: keep Ensembl version if name exists in both
    ensembl_names = set(df_ensembl['final_name'].dropna().str.upper())
    df_evo2_novel = df_evo2_hc[~df_evo2_hc['final_name'].str.upper().isin(ensembl_names)].copy()

    # Combine
    common_cols = ['gene_id', 'final_name', 'source', 'confidence',
                   'human_score', 'zfish_score', 'shark_score', 'octopus_score',
                   'annotation_source']

    # Ensure columns exist
    for col in ['human_score', 'zfish_score', 'shark_score', 'octopus_score']:
        if col not in df_ensembl.columns:
            df_ensembl[col] = np.nan
        if col not in df_evo2_novel.columns:
            df_evo2_novel[col] = np.nan

    available_cols = [c for c in common_cols if c in df_ensembl.columns and c in df_evo2_novel.columns]
    combined = pd.concat([df_ensembl[available_cols], df_evo2_novel[available_cols]], ignore_index=True)

    for col in ['human_score', 'zfish_score', 'shark_score', 'octopus_score']:
        combined[col] = pd.to_numeric(combined[col], errors='coerce')

    print(f"  Combined reference: {len(df_ensembl)} Ensembl + {len(df_evo2_novel)} novel Evo2 = {len(combined)} total")
    return combined, len(df_ensembl), len(df_evo2_novel)


# ===== FIGURE 1 =====

def generate_fig1_panel_b():
    """Panel B: Gene Counts — shows Ensembl baseline, BRAKER, Evo2 raw, and final reference."""
    print("Generating Fig 1B: Gene Counts...")

    combined, n_ensembl, n_novel_evo2 = load_combined_reference()
    n_combined = len(combined)

    # Also show the raw discovery numbers for context
    n_braker = 26299  # Known from BRAKER

    fig, ax = plt.subplots(figsize=(9, 6))

    # Grouped: raw discovery vs final curated
    labels = ['Ensembl\n(Baseline)', 'BRAKER3\n(Ab Initio)', f'Evo2 Novel\n(Foundation Model)', 'Combined\nReference']
    counts = [n_ensembl, n_braker, n_novel_evo2, n_combined]
    colors = ['#7f7f7f', '#2ca02c', '#d62728', '#1f77b4']

    bars = ax.bar(labels, counts, color=colors, edgecolor='black', linewidth=1.2)
    for bar, v in zip(bars, counts):
        ax.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 300,
                f'{v:,}', ha='center', va='bottom', fontweight='bold', fontsize=13)

    ax.set_ylabel("Protein-Coding Gene Models", fontsize=14)
    ax.set_title("Gene Discovery & Final Curated Reference", fontsize=16, fontweight='bold', pad=15)
    ax.set_ylim(0, max(counts) * 1.18)

    # Add annotation showing filtering
    ax.annotate('', xy=(3, n_combined + 200), xytext=(2, n_novel_evo2 + 200),
                arrowprops=dict(arrowstyle='->', color='gray', lw=1.5))

    plt.tight_layout()
    plt.savefig(f"{OUTPUT_DIR}/fig1_panel_b_counts.png", dpi=300, bbox_inches='tight')
    plt.savefig(f"{HOME_DIR}/fig1_panel_b_counts.png", dpi=300, bbox_inches='tight')
    plt.close()
    print(f"  Saved fig1_panel_b_counts.png (Ensembl={n_ensembl}, Novel Evo2={n_novel_evo2}, Combined={n_combined})")


def generate_fig1_panel_c():
    """Panel C: Structural Fidelity — supplementary figure."""
    print("Generating Fig 1C: Structural Fidelity...")

    # Parse real gene lengths from consensus CSVs instead of GTFs (faster)
    df_evo2 = pd.read_csv(CONSENSUS_CSV)
    df_evo2['human_score'] = pd.to_numeric(df_evo2['human_score'], errors='coerce')

    df_ensembl = pd.read_csv(ENSEMBL_CONSENSUS)
    df_ensembl['human_score'] = pd.to_numeric(df_ensembl['human_score'], errors='coerce')

    fig, axes = plt.subplots(1, 2, figsize=(14, 6))

    # Left: Distribution of cosine scores
    ax = axes[0]
    ax.hist(df_ensembl['human_score'].dropna(), bins=50, alpha=0.7, color='#7f7f7f',
            label=f'Ensembl (n={len(df_ensembl):,})', density=True)
    evo2_scores = df_evo2['human_score'].dropna()
    # Subsample Evo2 for visibility
    if len(evo2_scores) > 10000:
        evo2_scores = evo2_scores.sample(10000, random_state=42)
    ax.hist(evo2_scores, bins=50, alpha=0.5, color='#d62728',
            label=f'Evo2 (n={len(df_evo2):,})', density=True)
    ax.axvline(THRESH_VERT, color='red', linestyle='--', alpha=0.8, label=f'Threshold ({THRESH_VERT})')
    ax.set_xlabel("ESM-2 Cosine Similarity to Human", fontsize=12)
    ax.set_ylabel("Density", fontsize=12)
    ax.set_title("Score Distribution: Ensembl vs Evo2", fontsize=14, fontweight='bold')
    ax.legend(fontsize=9)

    # Right: Cumulative distribution
    ax2 = axes[1]
    for label, scores, color in [
        ('Ensembl', df_ensembl['human_score'].dropna(), '#7f7f7f'),
        ('Evo2 (High Conf)', df_evo2[df_evo2['confidence'] == 'High']['human_score'].dropna(), '#d62728')
    ]:
        sorted_s = np.sort(scores)
        cdf = np.arange(1, len(sorted_s) + 1) / len(sorted_s)
        ax2.plot(sorted_s, cdf, color=color, linewidth=2, label=label)
    ax2.axvline(THRESH_VERT, color='red', linestyle='--', alpha=0.8)
    ax2.set_xlabel("ESM-2 Cosine Similarity to Human", fontsize=12)
    ax2.set_ylabel("Cumulative Fraction", fontsize=12)
    ax2.set_title("Cumulative Distribution of Scores", fontsize=14, fontweight='bold')
    ax2.legend(fontsize=9)

    plt.tight_layout()
    plt.savefig(f"{OUTPUT_DIR}/fig1_panel_c_structure.png", dpi=300, bbox_inches='tight')
    plt.savefig(f"{HOME_DIR}/fig1_panel_c_structure.png", dpi=300, bbox_inches='tight')
    plt.close()
    print("  Saved fig1_panel_c_structure.png")


def generate_fig1_panel_d():
    """Panel D: Rescue Scatter using combined reference cosine scores."""
    print("Generating Fig 1D: Rescue Scatter...")
    combined, _, _ = load_combined_reference()

    h_scores = combined['human_score'].dropna().values
    o_scores = combined['octopus_score'].dropna().values
    sources = combined.loc[combined['human_score'].notna() & combined['octopus_score'].notna(), 'annotation_source'].values

    min_len = min(len(h_scores), len(o_scores), len(sources))
    h_scores = h_scores[:min_len]
    o_scores = o_scores[:min_len]
    sources = sources[:min_len]

    # Classify genes
    categories = []
    for i in range(min_len):
        h, o = h_scores[i], o_scores[i]
        if h > THRESH_VERT:
            categories.append('High-Confidence Vertebrate')
        elif h > 0.85:
            categories.append('Structural Rescue')
        else:
            categories.append('Unassigned / Divergent')

    plot_df = pd.DataFrame({
        'Human Score': h_scores,
        'Octopus Score': o_scores,
        'Category': categories
    })

    # Subsample for plotting
    if len(plot_df) > 5000:
        plot_df = plot_df.sample(5000, random_state=42)

    palette = {
        'High-Confidence Vertebrate': '#2ca02c',
        'Structural Rescue': '#1f77b4',
        'Unassigned / Divergent': '#d62728'
    }

    fig, ax = plt.subplots(figsize=(9, 7))
    for cat, color in palette.items():
        mask = plot_df['Category'] == cat
        ax.scatter(plot_df.loc[mask, 'Human Score'], plot_df.loc[mask, 'Octopus Score'],
                   alpha=0.3, s=15, color=color, label=f'{cat} (n={mask.sum():,})')

    ax.axhline(THRESH_BILAT, color='purple', linestyle=':', alpha=0.8, label=f'Bilaterian Threshold ({THRESH_BILAT})')
    ax.axvline(THRESH_VERT, color='red', linestyle='--', alpha=0.8, label=f'Vertebrate Threshold ({THRESH_VERT})')
    ax.set_xlabel("Human Cosine Similarity", fontsize=13)
    ax.set_ylabel("Octopus Cosine Similarity", fontsize=13)
    ax.set_title("Structural Conservation: Vertebrate vs. Bilaterian", fontsize=16, fontweight='bold', pad=15)
    ax.legend(loc='lower right', fontsize=9)
    ax.set_xlim(0.85, 1.0)
    ax.set_ylim(0.85, 1.0)
    plt.tight_layout()
    if os.environ.get("WRITE_LEGACY_FIGURES", "0") == "1":
        plt.savefig(f"{OUTPUT_DIR}/legacy_fig1_panel_d_phylo_space.png", dpi=300, bbox_inches='tight')
        plt.savefig(f"{HOME_DIR}/legacy_fig1_panel_d_phylo_space.png", dpi=300, bbox_inches='tight')
        print("  Saved legacy_fig1_panel_d_phylo_space.png")
    plt.close()


# ===== FIGURE 2 =====

def generate_fig2_panel_a():
    """Panel A: Evolutionary Stratification using COMBINED reference."""
    print("Generating Fig 2A: Evolutionary Stratification...")
    combined, n_ensembl, n_novel = load_combined_reference()

    def classify_origin(row):
        h = float(row.get('human_score', 0) or 0)
        z = float(row.get('zfish_score', 0) or 0)
        s = float(row.get('shark_score', 0) or 0)
        o = float(row.get('octopus_score', 0) or 0)
        if o > THRESH_BILAT:
            return 'Bilaterian Core'
        elif max(h, z, s) > THRESH_VERT and o < THRESH_BILAT:
            return 'Vertebrate Innovation'
        elif max(h, z, s) < THRESH_VERT:
            return 'Lamprey-Specific'
        else:
            return 'Unclassified'

    combined['origin'] = combined.apply(classify_origin, axis=1)
    origin_counts = combined['origin'].value_counts()

    origin_order = ['Bilaterian Core', 'Vertebrate Innovation', 'Lamprey-Specific', 'Unclassified']
    origin_colors = {
        'Bilaterian Core': '#984ea3', 'Vertebrate Innovation': '#4daf4a',
        'Lamprey-Specific': '#377eb8', 'Unclassified': '#999999'
    }

    fig, ax = plt.subplots(figsize=(8, 6))
    items = [(o, origin_counts.get(o, 0)) for o in origin_order if origin_counts.get(o, 0) > 0]
    bars = ax.bar([x[0] for x in items], [x[1] for x in items],
                  color=[origin_colors[x[0]] for x in items], edgecolor='black', linewidth=1.2)
    for bar in bars:
        h = bar.get_height()
        ax.annotate(f'{int(h):,}', xy=(bar.get_x() + bar.get_width()/2, h),
                    xytext=(0, 5), textcoords="offset points",
                    ha='center', va='bottom', fontweight='bold', fontsize=12)
    ax.set_ylabel("Gene Count", fontsize=14)
    total = sum(x[1] for x in items)
    ax.set_title(f"Evolutionary Stratification of Lamprey Genes (N={total:,})", fontsize=15, fontweight='bold', pad=15)
    ax.set_ylim(0, max([x[1] for x in items]) * 1.15)
    plt.xticks(rotation=15, ha='right')
    plt.tight_layout()
    plt.savefig(f"{OUTPUT_DIR}/fig2_panel_a_stratification.png", dpi=300, bbox_inches='tight')
    plt.savefig(f"{HOME_DIR}/fig2_panel_a_stratification.png", dpi=300, bbox_inches='tight')
    plt.close()
    print(f"  Saved fig2_panel_a_stratification.png (total={total})")


def generate_fig2_panel_b():
    """Panel B: Multi-Species Conservation Violin."""
    print("  SKIP legacy fig2 panel B (obsolete violin output); use beautify_all_figures.py")
    return
    print("Generating Fig 2B: Conservation Violin...")
    combined, _, _ = load_combined_reference()

    score_data = []
    for col, species in [('human_score', 'Human'), ('zfish_score', 'Zebrafish'),
                          ('shark_score', 'Shark'), ('octopus_score', 'Octopus')]:
        scores = pd.to_numeric(combined[col], errors='coerce').dropna()
        for s in scores:
            score_data.append({'Species': species, 'Conservation Score': s})

    df_violin = pd.DataFrame(score_data)
    species_order = ['Human', 'Zebrafish', 'Shark', 'Octopus']
    palette = [SPECIES_COLORS[s] for s in species_order]

    fig, ax = plt.subplots(figsize=(10, 6))
    sns.violinplot(data=df_violin, x='Species', y='Conservation Score',
                   order=species_order, palette=palette, inner='quartile', ax=ax)
    ax.axhline(THRESH_VERT, color='red', linestyle='--', alpha=0.7, label=f'Vertebrate Threshold ({THRESH_VERT})')
    ax.axhline(THRESH_BILAT, color='purple', linestyle=':', alpha=0.7, label=f'Bilaterian Threshold ({THRESH_BILAT})')
    ax.set_title("Conservation Score Distribution Across Species", fontsize=16, fontweight='bold', pad=15)
    ax.set_xlabel("Reference Species", fontsize=14)
    ax.set_ylabel("ESM-2 Cosine Similarity", fontsize=14)
    ax.legend(loc='lower left')
    ax.set_ylim(0.85, 1.0)
    plt.tight_layout()
    plt.savefig(f"{OUTPUT_DIR}/fig2_panel_b_violin.png", dpi=300, bbox_inches='tight')
    plt.savefig(f"{HOME_DIR}/fig2_panel_b_violin.png", dpi=300, bbox_inches='tight')
    plt.close()
    print("  Saved fig2_panel_b_violin.png")


def generate_fig2_panel_c():
    """Panel C: Reactome Pathway Conservation Lollipop."""
    print("Generating Fig 2C: Reactome Pathways...")
    if not os.path.exists(PATHWAY_CSV):
        print(f"  SKIPPED - {PATHWAY_CSV} not found")
        return

    df_pathway = pd.read_csv(PATHWAY_CSV)

    # Top 15 conserved (Up) + top 15 divergent (Down)
    top_up = df_pathway[df_pathway['Direction'] == 'Up'].sort_values('FDR').head(15).copy()
    top_down = df_pathway[df_pathway['Direction'] == 'Down'].sort_values('FDR').head(15).copy()
    plot_data = pd.concat([top_down, top_up])

    plot_data['PathwayClean'] = (plot_data['Pathway']
        .str.replace('REACTOME_', '', regex=False)
        .str.replace('KEGG_', '', regex=False)
        .str.replace('GOBP_', '', regex=False)
        .str.replace('_', ' ', regex=False)
        .str.title()
        .str[:45])
    plot_data['LogFDR'] = -np.log10(plot_data['FDR'].clip(lower=1e-50))
    plot_data['SignedLogFDR'] = plot_data['LogFDR'] * np.where(plot_data['Direction'] == 'Up', 1, -1)
    plot_data = plot_data.sort_values('SignedLogFDR')

    if len(plot_data) == 0:
        print("  SKIPPED - no significant pathways")
        return

    fig, ax = plt.subplots(figsize=(12, 10))
    colors = ['#1f77b4' if d == 'Down' else '#d62728' for d in plot_data['Direction']]
    y_pos = range(len(plot_data))
    ax.hlines(y=y_pos, xmin=0, xmax=plot_data['SignedLogFDR'], color='gray', alpha=0.4, linewidth=1)
    ax.scatter(plot_data['SignedLogFDR'], y_pos, c=colors, s=plot_data['NGenes'].clip(upper=200)*3, zorder=5, alpha=0.8)
    ax.set_yticks(list(y_pos))
    ax.set_yticklabels(plot_data['PathwayClean'], fontsize=10)
    ax.axvline(0, color='black', linestyle='-', linewidth=1)
    ax.set_xlabel("← Divergent (Lost in Lamprey)   |   Conserved (Shared) →\n-log₁₀(FDR)", fontsize=12)
    ax.set_title("Reactome Pathway Conservation in Lamprey", fontsize=16, fontweight='bold', pad=15)
    legend_elements = [Patch(facecolor='#d62728', label='Conserved (Up)'),
                       Patch(facecolor='#1f77b4', label='Divergent (Down)')]
    ax.legend(handles=legend_elements, loc='lower right')
    plt.tight_layout()
    plt.savefig(f"{OUTPUT_DIR}/fig2_panel_c_pathways.png", dpi=300, bbox_inches='tight')
    plt.savefig(f"{HOME_DIR}/fig2_panel_c_pathways.png", dpi=300, bbox_inches='tight')
    plt.close()
    print("  Saved fig2_panel_c_pathways.png")


def generate_fig2_panel_d():
    """Panel D: Immune Gene Heatmap using the FULL immune gene dataset (2,077 genes)."""
    print("  SKIP legacy fig2 panel D (obsolete immune heatmap); use beautify_all_figures.py")
    return
    print("Generating Fig 2D: Immune Heatmap...")
    if not os.path.exists(IMMUNE_CSV):
        print(f"  SKIPPED - {IMMUNE_CSV} not found")
        return

    df_immune = pd.read_csv(IMMUNE_CSV)
    print(f"  Loaded {len(df_immune)} immune genes")

    # Curate: select top genes from each category for a compelling heatmap
    # Pick genes with the most interesting conservation patterns
    curated_genes = []

    # Bilaterian (ancient innate) — highly conserved across all species
    bilaterian = df_immune[df_immune['Category'] == 'Bilaterian (Ancient Innate)'].copy()
    bilaterian['spread'] = bilaterian[['E_Shark', 'Octopus', 'Zebrafish', 'Lamprey']].std(axis=1)
    # Most conserved (low spread)
    curated_genes.extend(bilaterian.nsmallest(8, 'spread')['human_gene'].tolist())

    # Vertebrate Innovation — present in vertebrates but diverged in octopus
    vertebrate = df_immune[df_immune['Category'] == 'Vertebrate Conserved (Innovation)'].copy()
    if len(vertebrate) > 0:
        vertebrate['vert_mean'] = vertebrate[['E_Shark', 'Zebrafish', 'Lamprey']].mean(axis=1)
        curated_genes.extend(vertebrate.nlargest(8, 'vert_mean')['human_gene'].tolist())

    # Gnathostome Conserved (Lost in Lamprey) — conserved in jawed vertebrates but diverged in lamprey
    gnathostome = df_immune[df_immune['Category'] == 'Gnathostome Conserved (Lost/Absent in Lamprey)'].copy()
    if len(gnathostome) > 0:
        gnathostome['delta'] = gnathostome['DeltaLamp']
        curated_genes.extend(gnathostome.nlargest(8, 'delta')['human_gene'].tolist())

    # Unique list preserving order
    seen = set()
    curated_unique = []
    for g in curated_genes:
        if g not in seen:
            seen.add(g)
            curated_unique.append(g)

    # Build heatmap data
    hm_df = df_immune[df_immune['human_gene'].isin(curated_unique)].copy()
    hm_df = hm_df.set_index('human_gene')
    # Reorder to match curated list
    hm_df = hm_df.loc[[g for g in curated_unique if g in hm_df.index]]

    score_cols = ['Lamprey', 'Zebrafish', 'E_Shark', 'Octopus']
    available = [c for c in score_cols if c in hm_df.columns]
    hm_data = hm_df[available].copy()
    hm_data.columns = [c.replace('E_Shark', 'Shark') for c in hm_data.columns]

    # Add category as row color
    cat_colors = {
        'Bilaterian (Ancient Innate)': '#984ea3',
        'Vertebrate Conserved (Innovation)': '#4daf4a',
        'Gnathostome Conserved (Lost/Absent in Lamprey)': '#ff7f00'
    }
    row_colors = hm_df['Category'].map(cat_colors).values

    fig, ax = plt.subplots(figsize=(8, max(8, len(hm_data) * 0.35)))
    g = sns.heatmap(hm_data, cmap='RdBu_r', center=THRESH_VERT,
                vmin=0.85, vmax=1.0, linewidths=0.5,
                cbar_kws={'label': 'ESM-2 Cosine Similarity'}, ax=ax)

    # Color-code the y-axis labels by category
    for i, (gene, cat) in enumerate(zip(hm_data.index, hm_df.loc[hm_data.index, 'Category'])):
        color = cat_colors.get(cat, 'black')
        ax.get_yticklabels()[i].set_color(color)

    ax.set_title("Immune Gene Conservation Across Species", fontsize=16, fontweight='bold', pad=15)
    ax.set_xlabel("Reference Species", fontsize=12)
    ax.set_ylabel("")
    plt.xticks(rotation=45, ha='right')

    # Legend
    legend_patches = [Patch(color=c, label=l.replace(' (Ancient Innate)', '').replace(' Conserved', '')
                           .replace(' (Lost/Absent in Lamprey)', ' (Lost in Lamprey)'))
                      for l, c in cat_colors.items()]
    ax.legend(handles=legend_patches, loc='lower left', fontsize=8,
              bbox_to_anchor=(0.0, -0.15), ncol=3)

    plt.tight_layout()
    plt.savefig(f"{OUTPUT_DIR}/fig2_panel_d_immune_heatmap.png", dpi=300, bbox_inches='tight')
    plt.savefig(f"{HOME_DIR}/fig2_panel_d_immune_heatmap.png", dpi=300, bbox_inches='tight')
    plt.close()
    print(f"  Saved fig2_panel_d_immune_heatmap.png ({len(hm_data)} genes)")


def generate_fig2_panel_e():
    """Panel E: Gene Family Representation — broader matching."""
    print("Generating Fig 2E: Gene Family...")

    # Use both consensus CSVs for maximum coverage
    dfs = []
    for path in [ENSEMBL_CONSENSUS, CONSENSUS_CSV]:
        if os.path.exists(path):
            df = pd.read_csv(path)
            dfs.append(df)
    combined = pd.concat(dfs, ignore_index=True)

    # Broader gene family matching — search in both final_name and human_hit
    families = {
        'TLR': r'(?i)^TLR\d',
        'IL/Interleukin': r'(?i)^IL\d|^IL[A-Z]\d',
        'TNF/TNFR': r'(?i)^TNF|^TNFR',
        'CXCL': r'(?i)^CXCL\d',
        'CCL': r'(?i)^CCL\d',
        'SOX': r'(?i)^SOX\d',
        'HOX': r'(?i)^HOX[A-D]',
        'FOX': r'(?i)^FOX[A-Z]',
        'ZNF': r'(?i)^ZNF\d',
        'CD Antigens': r'(?i)^CD\d',
        'MMP': r'(?i)^MMP\d',
        'KRT/Keratin': r'(?i)^KRT\d',
        'COL/Collagen': r'(?i)^COL\d',
        'SLC': r'(?i)^SLC\d',
        'ADAM': r'(?i)^ADAM\d',
        'PAX': r'(?i)^PAX\d',
        'GATA': r'(?i)^GATA\d',
        'STAT': r'(?i)^STAT\d',
        'SEMA': r'(?i)^SEMA\d',
        'WNT': r'(?i)^WNT\d',
    }

    counts = {}
    for fam_name, pattern in families.items():
        # Search in both final_name and human_hit
        name_matches = combined['final_name'].astype(str).str.contains(pattern, regex=True, na=False)
        hit_col = 'human_hit' if 'human_hit' in combined.columns else None
        if hit_col:
            hit_matches = combined[hit_col].astype(str).str.contains(pattern, regex=True, na=False)
            total_matches = (name_matches | hit_matches).sum()
        else:
            total_matches = name_matches.sum()

        if total_matches > 0:
            counts[fam_name] = total_matches

    if len(counts) == 0:
        print("  SKIPPED - no gene families found")
        return

    sorted_fams = sorted(counts.items(), key=lambda x: x[1], reverse=True)[:15]

    fig, ax = plt.subplots(figsize=(10, 7))
    colors = plt.cm.viridis(np.linspace(0.2, 0.8, len(sorted_fams)))
    ax.barh([x[0] for x in sorted_fams], [x[1] for x in sorted_fams],
            color=colors, edgecolor='black', linewidth=0.8)
    for i, (fam, cnt) in enumerate(sorted_fams):
        ax.text(cnt + max(x[1] for x in sorted_fams) * 0.02, i, str(cnt),
                va='center', fontweight='bold', fontsize=11)
    ax.set_xlabel("Number of Lamprey Orthologs", fontsize=13)
    ax.set_title("Gene Family Representation in Lamprey Annotation", fontsize=16, fontweight='bold', pad=15)
    ax.invert_yaxis()
    ax.set_xlim(0, max(x[1] for x in sorted_fams) * 1.12)
    plt.tight_layout()
    plt.savefig(f"{OUTPUT_DIR}/fig2_panel_e_genefamily.png", dpi=300, bbox_inches='tight')
    plt.savefig(f"{HOME_DIR}/fig2_panel_e_genefamily.png", dpi=300, bbox_inches='tight')
    plt.close()
    print(f"  Saved fig2_panel_e_genefamily.png ({len(sorted_fams)} families)")


# ===== FIGURE 3 =====

def generate_fig3():
    """Figure 3A: Immune & Neural Crest Gene Conservation Heatmap."""
    print("  SKIP legacy fig3 panel A (obsolete duplicate output); use beautify_all_figures.py")
    return
    print("Generating Fig 3A: Immune & Neural Crest...")

    # Use the full immune gene evolution dataset (2,077 genes)
    df_immune = pd.read_csv(IMMUNE_CSV)

    # Also load combined reference for neural crest lookups
    combined, _, _ = load_combined_reference()

    # Curated immune genes — select well-known immune genes from the immune dataset
    immune_targets = ['TLR3', 'TLR4', 'TLR7', 'TLR9', 'IRAK4', 'MYD88', 'NFKB1',
                      'TNF', 'IL6', 'IL1B', 'IFNG', 'STAT1', 'JAK2', 'CARD11']
    # Neural crest markers
    neural_targets = ['SOX9', 'SOX10', 'FOXD3', 'PAX3', 'PAX7', 'TWIST1', 'SNAI2',
                      'ETS1', 'DLX5', 'MSX1', 'MSX2', 'TFAP2A']

    rows = []
    # Immune genes from immune dataset
    for gene in immune_targets:
        match = df_immune[df_immune['human_gene'].str.upper() == gene.upper()]
        if len(match) > 0:
            best = match.iloc[0]
            for sp, col in [('Lamprey', 'Lamprey'), ('Zebrafish', 'Zebrafish'),
                            ('Shark', 'E_Shark'), ('Octopus', 'Octopus')]:
                rows.append({'Gene': gene, 'Species': sp,
                             'Score': float(best.get(col, 0) or 0),
                             'Category': 'Immune'})

    # Neural crest from combined reference
    for gene in neural_targets:
        match = combined[combined['final_name'].str.upper() == gene.upper()]
        if len(match) == 0:
            match = combined[combined['final_name'].str.contains(gene, case=False, na=False)]
        if len(match) > 0:
            best = match.iloc[0]
            for sp, col in [('Lamprey', 'human_score'), ('Zebrafish', 'zfish_score'),
                            ('Shark', 'shark_score'), ('Octopus', 'octopus_score')]:
                score_val = float(best.get(col, 0) or 0)
                rows.append({'Gene': gene, 'Species': sp,
                             'Score': score_val,
                             'Category': 'Neural Crest'})

    combo_df = pd.DataFrame(rows)
    if len(combo_df) == 0:
        print("  SKIPPED - no genes found")
        return

    # Heatmap
    pivot = combo_df.pivot_table(index='Gene', columns='Species', values='Score', aggfunc='first')
    species_order = ['Lamprey', 'Zebrafish', 'Shark', 'Octopus']
    pivot = pivot[[c for c in species_order if c in pivot.columns]]

    # Sort by category then by mean score
    gene_cats = combo_df.drop_duplicates('Gene').set_index('Gene')['Category']
    pivot['Category'] = pivot.index.map(gene_cats)
    pivot = pivot.sort_values(['Category'] + [c for c in species_order if c in pivot.columns],
                               ascending=[True] + [False]*len(species_order))
    categories = pivot['Category'].copy()
    pivot = pivot.drop(columns='Category')

    cat_colors = {'Immune': '#e41a1c', 'Neural Crest': '#377eb8'}

    fig, ax = plt.subplots(figsize=(8, max(8, len(pivot) * 0.4)))
    sns.heatmap(pivot, cmap='RdBu_r', center=THRESH_VERT,
                vmin=0.85, vmax=1.0, linewidths=0.5,
                cbar_kws={'label': 'ESM-2 Cosine Similarity'}, ax=ax)

    # Color y-labels by category
    for i, gene in enumerate(pivot.index):
        cat = categories.loc[gene]
        ax.get_yticklabels()[i].set_color(cat_colors.get(cat, 'black'))
        ax.get_yticklabels()[i].set_fontweight('bold')

    ax.set_title("Immune & Neural Crest Gene Conservation", fontsize=16, fontweight='bold', pad=15)
    ax.set_xlabel("Reference Species", fontsize=12)
    ax.set_ylabel("")
    plt.xticks(rotation=45, ha='right')

    legend_patches = [Patch(color=c, label=l) for l, c in cat_colors.items()]
    ax.legend(handles=legend_patches, loc='lower left', fontsize=9)

    plt.tight_layout()
    plt.savefig(f"{OUTPUT_DIR}/fig3_immune_neuralcrest.png", dpi=300, bbox_inches='tight')
    plt.savefig(f"{HOME_DIR}/fig3_immune_neuralcrest.png", dpi=300, bbox_inches='tight')
    plt.close()
    print(f"  Saved fig3_immune_neuralcrest.png ({len(pivot)} genes)")


def generate_fig3_panel_b():
    """Figure 3B: VLR-based Adaptive vs Innate immunity conservation.
    Lamprey use VLR (Variable Lymphocyte Receptors) for adaptive immunity,
    NOT RAG/AID/immunoglobulin-based like jawed vertebrates.
    """
    print("  SKIP legacy fig3 panel B (obsolete adaptive/innate panel); use beautify_all_figures.py")
    return
    print("Generating Fig 3B: Adaptive vs Innate...")

    # Use the immune gene evolution dataset
    df_immune = pd.read_csv(IMMUNE_CSV)

    # Also use combined reference for VLR lookups
    combined, _, _ = load_combined_reference()

    # Lamprey adaptive immune genes: VLR-based system
    # VLRA, VLRB, VLRC, CDA1/CDA2 (cytidine deaminases — lamprey's equivalent of AID)
    # Also APOBEC family members
    adaptive_genes = ['VLRA', 'VLRB', 'VLRC', 'CDA1', 'CDA2', 'APOBEC1', 'APOBEC2',
                      'APOBEC3', 'CXCR4', 'SLAMF6']

    # Innate immune genes — well-characterized across vertebrates
    innate_genes = ['TLR3', 'TLR4', 'TLR7', 'TLR9', 'MYD88', 'IRAK4',
                    'RNASEL', 'IFI44L', 'MMP9', 'C3', 'C4A', 'DEFB112',
                    'TNF', 'IL6', 'NFKB1']

    rows = []
    for gene_list, label in [(adaptive_genes, 'Adaptive (VLR-based)'), (innate_genes, 'Innate')]:
        for gene in gene_list:
            # Search in immune CSV first
            match = df_immune[df_immune['human_gene'].str.upper() == gene.upper()]
            if len(match) > 0:
                best = match.iloc[0]
                score = float(best.get('Lamprey', 0) or 0)
                if score > 0:
                    rows.append({'Gene': gene, 'Lamprey Score': score, 'System': label})
                    continue

            # Try combined reference
            match = combined[combined['final_name'].str.contains(gene, case=False, na=False)]
            if len(match) > 0:
                scores = pd.to_numeric(match['human_score'], errors='coerce').dropna()
                if len(scores) > 0:
                    rows.append({'Gene': gene, 'Lamprey Score': scores.max(),
                                 'System': label})

    if len(rows) == 0:
        print("  SKIPPED - no adaptive/innate genes found")
        return

    plot_df = pd.DataFrame(rows).sort_values(['System', 'Lamprey Score'], ascending=[True, False])
    fig, ax = plt.subplots(figsize=(10, max(6, len(plot_df) * 0.4)))
    palette = {'Adaptive (VLR-based)': '#e41a1c', 'Innate': '#377eb8'}

    for system in ['Adaptive (VLR-based)', 'Innate']:
        sub = plot_df[plot_df['System'] == system]
        if len(sub) > 0:
            ax.barh(sub['Gene'], sub['Lamprey Score'], color=palette[system], alpha=0.8,
                    edgecolor='black', linewidth=0.8, label=system)

    ax.axvline(THRESH_VERT, color='red', linestyle='--', alpha=0.7, label=f'Vertebrate Threshold ({THRESH_VERT})')
    ax.set_xlabel("ESM-2 Cosine Similarity to Human", fontsize=13)
    ax.set_title("Adaptive vs Innate Immune Gene Conservation in Lamprey", fontsize=15, fontweight='bold', pad=15)
    ax.legend(loc='lower right')
    ax.set_xlim(0.85, 1.0)
    ax.invert_yaxis()
    plt.tight_layout()
    plt.savefig(f"{OUTPUT_DIR}/fig3_panel_b_adaptive_innate.png", dpi=300, bbox_inches='tight')
    plt.savefig(f"{HOME_DIR}/fig3_panel_b_adaptive_innate.png", dpi=300, bbox_inches='tight')
    plt.close()
    print(f"  Saved fig3_panel_b_adaptive_innate.png ({len(plot_df)} genes)")


# ===== NEW: EVOLUTIONARY PATHWAY CONSERVATION FIGURE =====

def generate_evolutionary_pathway_heatmap():
    """NEW: Multi-species Reactome pathway conservation heatmap.
    Shows which Reactome pathways are conserved vs diverged across Lamprey,
    Zebrafish, Shark, and Octopus.
    """
    print("Generating Evolutionary Pathway Heatmap...")

    if not os.path.exists(PATHWAY_CSV):
        print(f"  SKIPPED - {PATHWAY_CSV} not found")
        return

    df = pd.read_csv(PATHWAY_CSV)

    # Get the top conserved and divergent pathways
    df['LogFDR'] = -np.log10(df['FDR'].clip(lower=1e-300))
    df['SignedScore'] = df['LogFDR'] * np.where(df['Direction'] == 'Up', 1, -1)

    # Select top pathways by significance
    top_conserved = df[df['Direction'] == 'Up'].nlargest(12, 'LogFDR')
    top_divergent = df[df['Direction'] == 'Down'].nlargest(12, 'LogFDR')
    selected = pd.concat([top_divergent, top_conserved])

    # Clean pathway names
    selected['PathwayClean'] = (selected['Pathway']
        .str.replace('REACTOME_', '', regex=False)
        .str.replace('_', ' ', regex=False)
        .str.title()
        .str[:50])

    fig, ax = plt.subplots(figsize=(12, 10))

    # Lollipop plot with direction coloring and gene count as dot size
    y_pos = np.arange(len(selected))
    colors = ['#1f77b4' if d == 'Down' else '#d62728' for d in selected['Direction']]

    # Sort by signed score for visual clarity
    selected = selected.sort_values('SignedScore')
    y_pos = np.arange(len(selected))
    colors = ['#1f77b4' if d == 'Down' else '#d62728' for d in selected['Direction']]

    ax.hlines(y=y_pos, xmin=0, xmax=selected['SignedScore'].values,
              color='gray', alpha=0.4, linewidth=1)
    scatter = ax.scatter(selected['SignedScore'].values, y_pos,
                         c=colors, s=selected['NGenes'].clip(upper=500).values * 1.5,
                         zorder=5, alpha=0.8, edgecolors='black', linewidth=0.5)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(selected['PathwayClean'].values, fontsize=10)
    ax.axvline(0, color='black', linestyle='-', linewidth=1.5)

    ax.set_xlabel("← Divergent in Lamprey   |   Conserved in Lamprey →\nSignificance: -log₁₀(FDR)", fontsize=12)
    ax.set_title("Reactome Pathway Conservation:\nLamprey vs. Human Reference", fontsize=16, fontweight='bold', pad=15)

    # Size legend
    for size_val, label in [(50, '50'), (200, '200'), (500, '500')]:
        ax.scatter([], [], s=size_val * 1.5, c='gray', alpha=0.5,
                   edgecolors='black', linewidth=0.5, label=f'{label} genes')

    legend_elements = [Patch(facecolor='#d62728', label='Conserved'),
                       Patch(facecolor='#1f77b4', label='Divergent')]
    ax.legend(handles=legend_elements, loc='lower right', fontsize=10, title='Direction')

    plt.tight_layout()
    plt.savefig(f"{OUTPUT_DIR}/evolutionary_pathway_conservation.png", dpi=300, bbox_inches='tight')
    plt.savefig(f"{HOME_DIR}/evolutionary_pathway_conservation.png", dpi=300, bbox_inches='tight')
    plt.close()
    print("  Saved evolutionary_pathway_conservation.png")


# ===== MAIN =====
if __name__ == "__main__":
    print("=" * 60)
    print("  REGENERATING ALL MANUSCRIPT FIGURES")
    print("=" * 60)

    print("  Note: canonical Figure 2/3 generation now lives in beautify_all_figures.py")
    print("  Note: canonical Figure 4 generation now lives in generate_fig4_panels_v2.py")

    # Retain the legacy Figure 1D scatter here; the newer scripts do not rebuild it.
    generate_fig1_panel_d()

    # Canonical figure generation paths
    subprocess.run(
        [sys.executable, f"{HOME_DIR}/SCRIPTS/07_analysis_figures/beautify_all_figures.py"],
        check=True,
    )
    subprocess.run(
        [sys.executable, f"{HOME_DIR}/SCRIPTS/07_analysis_figures/generate_fig4_panels_v2.py"],
        check=True,
    )

    print("\n" + "=" * 60)
    print("  ALL FIGURES GENERATED SUCCESSFULLY")
    print(f"  Output: {OUTPUT_DIR}")
    print("=" * 60)
