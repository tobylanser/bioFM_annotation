#!/usr/bin/env python3
"""
Generate an improved Figure 1A: The Twilight Zone Rescue Plot

This shows the core insight: ESM-2 structural embeddings penetrate the
sequence identity twilight zone to rescue genes invisible to BLAST.

Instead of Human vs Octopus (confusing), we show:
- X-axis: Mean vertebrate structural conservation (avg of Human, Zebrafish, Shark)
- Y-axis: Invertebrate structural conservation (Octopus)
- The DIAGONAL shows genes conserved across ALL bilaterians (housekeeping)
- ABOVE diagonal shows vertebrate innovations (high vert, low invert)
"""

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
import pandas as pd
import numpy as np
import os
import sys

# ── CONFIG ──
CONFIG_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "configs"))
sys.path.insert(0, CONFIG_DIR)

from paths import PROJECT_HOME, PROJECT_SCRATCH

SCRATCH_DIR = str(PROJECT_SCRATCH)
HOME_DIR = str(PROJECT_HOME)
OUTPUT_DIR = f"{HOME_DIR}/figures"

# Data
ENSEMBL_CSV = f"{SCRATCH_DIR}/final_annotation/ensembl_consensus_annotation.csv"
EVO2_CSV = os.environ.get("EVO2_CSV", f"{SCRATCH_DIR}/final_annotation/evo2_consensus_annotation_cfgfix_20260316.csv")

# Thresholds
THRESH_VERT = float(os.environ.get("THRESH_VERT", "0.9586894512176514"))
THRESH_BILAT = float(os.environ.get("THRESH_BILAT", "0.974533200263977"))

# Curated genes to highlight (rescued developmental genes mentioned in manuscript)
HIGHLIGHT_GENES = {
    'SOX10': {'category': 'Neural Crest', 'color': '#e74c3c'},
    'SOX9': {'category': 'Neural Crest', 'color': '#e74c3c'},
    'FOXP1': {'category': 'Neural Crest', 'color': '#e74c3c'},
    'FOXO3': {'category': 'Transcription', 'color': '#3498db'},
    'HOXA11': {'category': 'Hox Cluster', 'color': '#9b59b6'},
    'HOXB3': {'category': 'Hox Cluster', 'color': '#9b59b6'},
    'ZIC2': {'category': 'Neural Crest', 'color': '#e74c3c'},
    'IL12B': {'category': 'Immune', 'color': '#e67e22'},
    'TNFAIP8L3': {'category': 'Immune', 'color': '#e67e22'},
    'PTPRC': {'category': 'Immune', 'color': '#e67e22'},
}


def load_combined_data():
    """Load and combine Ensembl + Evo2 data."""
    # Ensembl
    df_ens = pd.read_csv(ENSEMBL_CSV)
    df_ens['source'] = 'Ensembl'
    df_ens = df_ens.rename(columns={'ensembl_id': 'gene_id'})

    # Evo2 (high confidence only)
    df_evo = pd.read_csv(EVO2_CSV)
    df_evo['source'] = 'Evo2'
    df_evo = df_evo.rename(columns={'braker_id': 'gene_id'})
    df_evo_hc = df_evo[df_evo['confidence'] == 'High'].copy()

    # Deduplicate: prefer Ensembl if gene name exists in both
    ensembl_names = set(df_ens['final_name'].dropna().str.upper())
    df_evo_novel = df_evo_hc[~df_evo_hc['final_name'].str.upper().isin(ensembl_names)].copy()

    # Combine
    combined = pd.concat([df_ens, df_evo_novel], ignore_index=True)

    # Convert scores to numeric
    for col in ['human_score', 'zfish_score', 'shark_score', 'octopus_score']:
        combined[col] = pd.to_numeric(combined[col], errors='coerce')

    return combined


def compute_mean_vertebrate_score(row):
    """Average of Human, Zebrafish, Shark scores."""
    scores = [row.get('human_score', np.nan),
              row.get('zfish_score', np.nan),
              row.get('shark_score', np.nan)]
    valid = [s for s in scores if not pd.isna(s)]
    return np.mean(valid) if valid else np.nan


def classify_gene(vert_score, invert_score):
    """Classify genes into meaningful categories."""
    if pd.isna(vert_score) or pd.isna(invert_score):
        return 'Unassigned'

    # Bilaterian core: conserved everywhere
    if vert_score > THRESH_VERT and invert_score > THRESH_BILAT:
        return 'Bilaterian Core\n(Ancient Housekeeping)'

    # Vertebrate innovation: high vert, low invert
    elif vert_score > THRESH_VERT and invert_score < THRESH_BILAT:
        return 'Vertebrate Innovation\n(Rescued by ESM-2)'

    # Moderate rescue: above noise but not high confidence
    elif vert_score > 0.90 and vert_score < THRESH_VERT:
        return 'Moderate Conservation'

    # Divergent/novel
    else:
        return 'Lamprey-Specific / Divergent'


def main():
    print("Loading data...")
    df = load_combined_data()

    print(f"Total genes: {len(df):,}")

    # Compute mean vertebrate score
    df['vertebrate_mean'] = df.apply(compute_mean_vertebrate_score, axis=1)

    # Filter to genes with both scores
    df_plot = df.dropna(subset=['vertebrate_mean', 'octopus_score']).copy()
    print(f"Genes with both scores: {len(df_plot):,}")

    # Classify
    df_plot['category'] = df_plot.apply(
        lambda row: classify_gene(row['vertebrate_mean'], row['octopus_score']),
        axis=1
    )

    # Identify highlighted genes
    df_plot['is_highlight'] = df_plot['final_name'].isin(HIGHLIGHT_GENES.keys())

    # ── PLOT ──
    fig, ax = plt.subplots(figsize=(11, 9))

    # Color palette
    palette = {
        'Bilaterian Core\n(Ancient Housekeeping)': '#95a5a6',  # Gray
        'Vertebrate Innovation\n(Rescued by ESM-2)': '#e74c3c',  # Red - THE KEY CATEGORY
        'Moderate Conservation': '#3498db',  # Blue
        'Lamprey-Specific / Divergent': '#f39c12',  # Orange
        'Unassigned': '#ecf0f1'  # Light gray
    }

    # Plot non-highlighted genes first (background)
    for cat in palette.keys():
        subset = df_plot[(df_plot['category'] == cat) & (~df_plot['is_highlight'])]
        if len(subset) > 0:
            # Smart subsampling: always keep vertebrate innovations, subsample others
            if cat == 'Vertebrate Innovation\n(Rescued by ESM-2)':
                plot_subset = subset  # Keep all rescued genes
            elif len(subset) > 2000:
                plot_subset = subset.sample(2000, random_state=42)
            else:
                plot_subset = subset

            ax.scatter(plot_subset['vertebrate_mean'],
                      plot_subset['octopus_score'],
                      c=palette[cat],
                      s=12,
                      alpha=0.4,
                      edgecolors='none',
                      label=f'{cat} ({len(subset):,})',
                      rasterized=True)

    # Highlight specific genes with labels (keep only best scoring paralog)
    highlight_subset = df_plot[df_plot['is_highlight']].copy()

    # Deduplicate paralogs: keep only highest vertebrate score per gene name
    highlight_subset = highlight_subset.sort_values('vertebrate_mean', ascending=False)
    highlight_subset = highlight_subset.drop_duplicates(subset=['final_name'], keep='first')

    for _, gene in highlight_subset.iterrows():
        name = gene['final_name']
        if name in HIGHLIGHT_GENES:
            gene_info = HIGHLIGHT_GENES[name]
            ax.scatter(gene['vertebrate_mean'], gene['octopus_score'],
                      c=gene_info['color'], s=150, alpha=0.9,
                      edgecolors='black', linewidths=1.5,
                      marker='*', zorder=10)

            # Label with gene name
            ax.annotate(name,
                       xy=(gene['vertebrate_mean'], gene['octopus_score']),
                       xytext=(8, 8), textcoords='offset points',
                       fontsize=9, fontweight='bold',
                       bbox=dict(boxstyle='round,pad=0.3', fc=gene_info['color'],
                                alpha=0.7, edgecolor='black', linewidth=0.8),
                       arrowprops=dict(arrowstyle='->', lw=1, color='black'),
                       zorder=11)

    # Add threshold lines
    ax.axvline(THRESH_VERT, color='red', linestyle='--', linewidth=2,
               alpha=0.7, label=f'Vertebrate Threshold ({THRESH_VERT})', zorder=5)
    ax.axhline(THRESH_BILAT, color='purple', linestyle=':', linewidth=2,
               alpha=0.7, label=f'Bilaterian Threshold ({THRESH_BILAT})', zorder=5)

    # Add diagonal reference (where vert = invert)
    diag_line = np.linspace(0.85, 1.0, 100)
    ax.plot(diag_line, diag_line, 'k--', alpha=0.3, linewidth=1.5,
            label='Equal Conservation', zorder=4)

    # Shade the "rescue zone" (high vert, low invert)
    from matplotlib.patches import Rectangle
    rescue_zone = Rectangle((THRESH_VERT, 0.85), 1.0 - THRESH_VERT,
                            THRESH_BILAT - 0.85,
                            linewidth=0, edgecolor=None,
                            facecolor='red', alpha=0.08, zorder=1)
    ax.add_patch(rescue_zone)
    ax.text(0.978, 0.91, 'RESCUE\nZONE', fontsize=11, fontweight='bold',
            color='red', alpha=0.5, ha='center', va='center',
            bbox=dict(boxstyle='round,pad=0.5', fc='white',
                     edgecolor='red', linewidth=2, alpha=0.3))

    # Labels and styling
    ax.set_xlabel('Mean Vertebrate Structural Conservation\n(Human + Zebrafish + Shark ESM-2 Similarity)',
                  fontsize=14, fontweight='bold')
    ax.set_ylabel('Invertebrate Structural Conservation\n(Octopus ESM-2 Similarity)',
                  fontsize=14, fontweight='bold')
    ax.set_title('Breaking the Twilight Zone: Structural Embeddings Rescue Divergent Genes',
                 fontsize=17, fontweight='bold', pad=20)

    ax.set_xlim(0.85, 1.0)
    ax.set_ylim(0.85, 1.0)
    ax.grid(True, alpha=0.2, linestyle=':', linewidth=0.5)

    # Legend outside plot
    ax.legend(loc='upper left', fontsize=9, framealpha=0.95,
             edgecolor='black', fancybox=True, shadow=True)

    plt.tight_layout()

    # Save
    out_path = f"{OUTPUT_DIR}/fig1_panel_a_twilight_zone.png"
    plt.savefig(out_path, dpi=300, bbox_inches='tight', facecolor='white')
    print(f"\n✓ Saved: {out_path}")

    # Stats summary
    print("\n=== CATEGORY COUNTS ===")
    for cat in df_plot['category'].value_counts().index:
        count = (df_plot['category'] == cat).sum()
        pct = 100 * count / len(df_plot)
        print(f"  {cat:45s}: {count:6,} ({pct:5.1f}%)")

    # Rescued genes detail
    rescued = df_plot[df_plot['category'] == 'Vertebrate Innovation\n(Rescued by ESM-2)']
    print(f"\n=== VERTEBRATE INNOVATIONS (RESCUED) ===")
    print(f"  Total rescued: {len(rescued):,}")
    print(f"  From Evo2: {(rescued['source'] == 'Evo2').sum():,}")
    print(f"  From Ensembl: {(rescued['source'] == 'Ensembl').sum():,}")

    plt.close()


if __name__ == '__main__':
    main()
