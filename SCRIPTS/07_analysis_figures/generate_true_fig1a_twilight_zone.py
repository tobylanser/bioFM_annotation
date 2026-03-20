#!/usr/bin/env python3
"""
Generate the TRUE Figure 1A: Breaking the Twilight Zone

Shows REAL sequence identity (from DIAMOND BLASTP) vs. structural similarity (from ESM-2).
This demonstrates the strict twilight-zone subset: genes with measured
DIAMOND hits below 30% sequence identity but >96% structural similarity.
"""

import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
import pandas as pd
import numpy as np
import re

# Config
SCRATCH_DIR = "/dartfs-hpc/scratch/f007z2t/lamprey_annotation"
HOME_DIR = "/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation"
OUTPUT_DIR = f"{HOME_DIR}/RESULTS/figures"

# Input files
DIAMOND_RESULTS = f"{HOME_DIR}/RESULTS/data/diamond/lamprey_vs_human_seqid_current.tsv"
ENSEMBL_CSV = os.environ.get(
    "ENSEMBL_CSV",
    f"{SCRATCH_DIR}/final_annotation/ensembl_consensus_annotation.csv",
)
EVO2_CSV = os.environ.get(
    "EVO2_CSV",
    f"{SCRATCH_DIR}/final_annotation/evo2_consensus_annotation_cfgfix_20260316.csv",
)

# Thresholds
TWILIGHT_ZONE = 30  # % sequence identity threshold
STRUCT_THRESH = float(os.environ.get("THRESH_VERT", "0.9586894512176514"))

# Preferred labels for the current strict twilight-zone subset. These come
# from a manual scan of the 207 measurable low-identity cases in the refreshed
# rescue cloud, favoring interpretable immune/developmental examples whose
# humanized names remain stable even when the best-scoring vertebrate hit is
# a shark or zebrafish accession.
PREFERRED_HIGHLIGHTS = ['OPTN', 'KDM6B', 'TRIM14', 'JAK2', 'IL12B', 'NOG']


def is_symbol_like(name):
    """Keep labels to compact gene-like symbols rather than accessions."""
    if pd.isna(name):
        return False
    name = str(name).strip()
    if not name or name.startswith(('tr|', 'sp|', 'A0A', 'LOC')):
        return False
    return bool(re.match(r'^[A-Z0-9][A-Z0-9-]{1,14}$', name))


def choose_label_text(row):
    """Prefer a cleaned semantic human-hit symbol over accession-like names."""
    human_hit = str(row.get('human_hit', '')).strip()
    if is_symbol_like(human_hit):
        return human_hit
    final_name = str(row.get('final_name', '')).strip()
    if is_symbol_like(final_name):
        return final_name
    return ''


def select_highlight_genes(df, max_labels=6):
    """Choose a small set of current rescue-cloud examples to annotate."""
    rescue = df[(df['pident'] < TWILIGHT_ZONE) & (df['human_score'] > STRUCT_THRESH)].copy()
    rescue['label_text'] = rescue.apply(choose_label_text, axis=1)
    rescue = rescue[rescue['label_text'] != ''].copy()
    rescue = rescue.sort_values(['human_score', 'pident', 'bitscore'], ascending=[False, True, False])
    rescue = rescue.drop_duplicates(subset=['label_text'], keep='first')
    if rescue.empty:
        return []

    selected = []
    available = set(rescue['label_text'])
    for gene in PREFERRED_HIGHLIGHTS:
        if gene in available:
            selected.append(gene)
        if len(selected) >= max_labels:
            return selected

    # Prefer current readable symbols over large blocks of zinc-finger aliases.
    fallback = rescue.copy()
    fallback['label_penalty'] = fallback['label_text'].str.startswith(('ZNF', 'ZBTB')).astype(int)
    fallback = fallback.sort_values(
        ['label_penalty', 'human_score', 'pident', 'bitscore'],
        ascending=[True, False, True, False],
    )
    for gene in fallback['label_text']:
        if gene not in selected:
            selected.append(gene)
        if len(selected) >= max_labels:
            break
    return selected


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

    return df[['gene_id', 'final_name', 'human_hit', 'human_score', 'source']]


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
    df['label_text'] = df.apply(choose_label_text, axis=1)

    # Mark highlighted genes using the current strict rescue subset.
    highlight_genes = select_highlight_genes(df)
    df['is_highlight'] = df['label_text'].isin(highlight_genes)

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
    highlight_df = df[df['is_highlight']].drop_duplicates(subset=['label_text'])
    label_offsets = [(10, 10), (12, -12), (-14, 12), (-14, -14), (14, 18), (-18, 16)]
    for idx, (_, gene) in enumerate(highlight_df.iterrows()):
        ax.scatter(gene['pident'], gene['human_score'],
                  c='#B57281', s=200, alpha=0.95,  # Dusty rose
                  edgecolors='#333333', linewidths=2,
                  marker='*', zorder=10)

        # Label
        dx, dy = label_offsets[idx % len(label_offsets)]
        ax.annotate(gene['label_text'],
                   xy=(gene['pident'], gene['human_score']),
                   xytext=(dx, dy), textcoords='offset points',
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
    if highlight_genes:
        print(f"  Labeled examples: {', '.join(highlight_genes)}")
    else:
        print("  Labeled examples: none selected")

    plt.close()


if __name__ == '__main__':
    main()
