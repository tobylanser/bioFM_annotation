#!/usr/bin/env python3
"""
Generate the TRUE Figure 1A: Breaking the Twilight Zone

Shows REAL sequence identity (from DIAMOND BLASTP) vs. structural similarity (from ESM-2).
This demonstrates the strict twilight-zone subset: genes with measured
DIAMOND hits below 30% sequence identity but >96% structural similarity.
"""

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
import pandas as pd
import numpy as np

# Config
SCRATCH_DIR = "/dartfs-hpc/scratch/f007z2t/lamprey_annotation"
HOME_DIR = "/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation"
OUTPUT_DIR = f"{HOME_DIR}/RESULTS/figures"

# Input files
DIAMOND_RESULTS = f"{HOME_DIR}/RESULTS/data/diamond/lamprey_vs_human_seqid_current.tsv"
ENSEMBL_CSV = f"{SCRATCH_DIR}/final_annotation/ensembl_consensus_annotation.csv"
EVO2_CSV = f"{SCRATCH_DIR}/final_annotation/evo2_consensus_annotation.csv"

# Thresholds
TWILIGHT_ZONE = 30  # % sequence identity threshold
STRUCT_THRESH = 0.96  # ESM-2 cosine similarity threshold

# Highlight genes
HIGHLIGHT_GENES = ['DTX3L', 'FAM200A', 'OPTN', 'KDM6B', 'IL12B', 'JAK2']


def load_diamond_results():
    """Parse DIAMOND output: lamprey_gene → best_human_match → percent_identity."""
    # DIAMOND output format: qseqid sseqid pident ...
    df = pd.read_csv(DIAMOND_RESULTS, sep='\t', header=None,
                    names=['lamprey_gene', 'human_gene', 'pident', 'length', 'mismatch',
                          'gapopen', 'qstart', 'qend', 'sstart', 'send', 'evalue', 'bitscore'])

    # Keep best hit per lamprey gene (highest bitscore)
    df = df.sort_values('bitscore', ascending=False)
    df = df.drop_duplicates(subset=['lamprey_gene'], keep='first')

    return df[['lamprey_gene', 'human_gene', 'pident', 'bitscore']]


def load_esm2_scores():
    """Load ESM-2 structural similarity scores."""
    # Ensembl
    df_ens = pd.read_csv(ENSEMBL_CSV)
    df_ens = df_ens.rename(columns={'ensembl_id': 'gene_id'})
    df_ens['source'] = 'Ensembl'

    # Evo2 (high confidence only)
    df_evo = pd.read_csv(EVO2_CSV)
    df_evo = df_evo[df_evo['confidence'] == 'High']
    df_evo = df_evo.rename(columns={'braker_id': 'gene_id'})
    df_evo['source'] = 'Evo2'

    # Deduplicate by name
    ensembl_names = set(df_ens['final_name'].dropna().str.upper())
    df_evo_novel = df_evo[~df_evo['final_name'].str.upper().isin(ensembl_names)]

    # Combine
    df = pd.concat([df_ens, df_evo_novel], ignore_index=True)

    # Convert scores
    df['human_score'] = pd.to_numeric(df['human_score'], errors='coerce')

    return df[['gene_id', 'final_name', 'human_score', 'source']]


def main():
    print("Loading DIAMOND results...")
    df_diamond = load_diamond_results()
    print(f"  {len(df_diamond):,} genes with DIAMOND hits")

    print("\nLoading ESM-2 scores...")
    df_esm2 = load_esm2_scores()
    print(f"  {len(df_esm2):,} genes with ESM-2 scores")

    # Standardize IDs before merge (remove any trailing .1 version suffixes)
    df_diamond['lamprey_gene'] = df_diamond['lamprey_gene'].astype(str).apply(lambda x: x.split('.')[0])
    df_esm2['gene_id'] = df_esm2['gene_id'].astype(str).apply(lambda x: x.split('.')[0])

    # Strict twilight-zone panel: keep only genes with actual DIAMOND hits.
    df = df_diamond.merge(df_esm2, left_on='lamprey_gene', right_on='gene_id', how='inner')
    print(f"\n  {len(df):,} genes with both DIAMOND and ESM-2 scores")

    # Classify into categories
    def classify(row):
        seq_id = row['pident']
        struct = row['human_score']

        if seq_id < TWILIGHT_ZONE and struct > STRUCT_THRESH:
            return 'Rescue Cloud\n(Twilight Zone Breakthrough)'
        elif seq_id >= TWILIGHT_ZONE and struct > STRUCT_THRESH:
            return 'High Sequence + Structure\n(Traditional BLAST)'
        elif seq_id < TWILIGHT_ZONE and struct <= STRUCT_THRESH:
            return 'Low Sequence + Structure\n(Truly Divergent)'
        else:
            return 'Moderate Conservation'

    df['category'] = df.apply(classify, axis=1)

    # Mark highlighted genes
    df['is_highlight'] = df['final_name'].isin(HIGHLIGHT_GENES)

    # ── PLOT ──
    fig, ax = plt.subplots(figsize=(12, 10))

    # Darker pastel palette
    palette = {
        'Ensembl': '#6B7FA8',  # Slate blue (darker pastel)
        'Evo2': '#C08974'      # Terracotta (darker pastel rose/orange)
    }

    df_bg = df[~df['is_highlight']]
    n_sample = 10000
    if len(df_bg) > n_sample:
        df_plot = df_bg.sample(n_sample, random_state=42)
    else:
        df_plot = df_bg

    # Density contours (all data) to show true distribution
    try:
        sns.kdeplot(data=df_bg, x='pident', y='human_score',
                    fill=False, levels=8, ax=ax, color='black', alpha=0.4, zorder=2, linewidths=1.2)
    except Exception as e:
        print(f"Warning: KDE plot failed: {e}")

    # Plot background points
    for source in palette.keys():
        subset = df_plot[df_plot['source'] == source]
        ax.scatter(subset['pident'],
                   subset['human_score'],
                   c=palette[source],
                   s=15,
                   alpha=0.6,
                   edgecolors='none',
                   label=f'{source} ({len(df[df["source"]==source]):,})',
                   rasterized=True,
                   zorder=3)

    # Highlight specific genes (darker pastel burgundy)
    highlight_df = df[df['is_highlight']].drop_duplicates(subset=['final_name'])
    for _, gene in highlight_df.iterrows():
        ax.scatter(gene['pident'], gene['human_score'],
                  c='#B57281', s=200, alpha=0.95,  # Dusty rose
                  edgecolors='#333333', linewidths=2,
                  marker='*', zorder=10)

        # Label
        ax.annotate(gene['final_name'],
                   xy=(gene['pident'], gene['human_score']),
                   xytext=(10, 10), textcoords='offset points',
                   fontsize=9, fontweight='bold',
                   bbox=dict(boxstyle='round,pad=0.4', fc='#B57281',  # Dusty rose
                            alpha=0.8, edgecolor='#333333', linewidth=1),
                   arrowprops=dict(arrowstyle='->', lw=1.5, color='#333333'),
                   zorder=11)

    # Add threshold lines (darker pastel colors)
    ax.axvline(TWILIGHT_ZONE, color='#9B7FA8', linestyle='--', linewidth=2.5,
               alpha=0.8, label=f'BLAST Detection Threshold (<{TWILIGHT_ZONE}%)', zorder=5)  # Mauve
    ax.axhline(STRUCT_THRESH, color='#7FA884', linestyle=':', linewidth=2.5,
               alpha=0.8, label=f'Structural Threshold (S > {STRUCT_THRESH})', zorder=5)  # Sage green

    # Shade the rescue zone (darker pastel coral)
    from matplotlib.patches import Rectangle
    rescue_box = Rectangle((0, STRUCT_THRESH), TWILIGHT_ZONE, 1.0 - STRUCT_THRESH,
                           linewidth=0, facecolor='#D4918B', alpha=0.15, zorder=1)  # Muted coral
    ax.add_patch(rescue_box)

    # Calculate exact rescue count for annotation
    rescue_count = len(df[(df['pident'] < TWILIGHT_ZONE) & (df['human_score'] > STRUCT_THRESH)])
    total_count = len(df)

    ax.text(TWILIGHT_ZONE/2, STRUCT_THRESH + (1.0 - STRUCT_THRESH)/2,
            f'Rescue Cloud\n{rescue_count:,} genes', fontsize=14, fontweight='bold',
            color='#B57281', alpha=0.95, ha='center', va='center',  # Dusty rose
            bbox=dict(boxstyle='round,pad=0.6', fc='white',
                     edgecolor='#B57281', linewidth=3, alpha=0.9), zorder=6)

    if total_count > n_sample:
        ax.text(0.02, 0.02, f"Showing {n_sample:,} random sample of {total_count:,} genes with measurable DIAMOND hits",
                transform=ax.transAxes, fontsize=10, fontstyle='italic',
                bbox=dict(facecolor='white', alpha=0.8, edgecolor='none'))

    # Labels
    ax.set_xlabel('Sequence Identity to Human (%)\n(DIAMOND BLASTP)', fontsize=15, fontweight='bold')
    ax.set_ylabel('Structural Similarity to Human\n(ESM-2 Cosine Similarity)', fontsize=15, fontweight='bold')
    ax.set_title('Strict Twilight Zone: Measurable Sequence Divergence with Preserved Structure',
                 fontsize=18, fontweight='bold', pad=20)

    ax.set_xlim(0, 100)
    ax.set_ylim(0.85, 1.0)
    ax.grid(True, alpha=0.2, linestyle=':', linewidth=0.5)

    ax.legend(loc='lower right', fontsize=10, framealpha=0.95,
             edgecolor='black', fancybox=True, shadow=True)

    plt.tight_layout()

    # Save
    out_path = f"{OUTPUT_DIR}/fig1_panel_d_scatter.png"
    plt.savefig(out_path, dpi=300, bbox_inches='tight', facecolor='white')
    print(f"\n✓ Saved: {out_path}")

    # Stats
    print("\n=== CATEGORY COUNTS ===")
    for cat in df['category'].value_counts().index:
        count = (df['category'] == cat).sum()
        pct = 100 * count / len(df)
        print(f"  {cat:50s}: {count:6,} ({pct:5.1f}%)")

    # Rescue zone details
    rescue = df[df['category'].str.contains('Rescue')]
    print(f"\n=== RESCUE ZONE (HIGH STRUCTURE, LOW SEQUENCE) ===")
    print(f"  Total rescued: {len(rescue):,}")
    print(f"  From Evo2: {(rescue['source'] == 'Evo2').sum():,}")
    print(f"  From Ensembl: {(rescue['source'] == 'Ensembl').sum():,}")
    print(f"  Mean sequence identity: {rescue['pident'].mean():.1f}%")
    print(f"  Mean structural similarity: {rescue['human_score'].mean():.4f}")

    plt.close()


if __name__ == '__main__':
    main()
