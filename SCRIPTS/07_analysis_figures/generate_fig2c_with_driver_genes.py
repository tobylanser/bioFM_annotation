#!/usr/bin/env python3
"""
Generate immune driver module panel with shared driver gene labels.

Manuscript panel: Fig. 3C — fig2_panel_c_pathways_with_drivers.png
(file prefix fig2_panel_c; manuscript figure is Fig. 3, not Fig. 2)
Enhanced version annotates lollipop with top driver genes per pathway module.
"""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns
import pandas as pd
import numpy as np
from pathlib import Path
import os
import re

BASE_DIR = Path("/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation")
PATHWAY_CSV = BASE_DIR / "RESULTS" / "tables" / "pathway_conservation_results.csv"
LABEL_REPLACEMENTS_CSV = BASE_DIR / "RESULTS" / "tables" / "pathway_label_replacements.tsv"
OUTPUT_DIR = BASE_DIR / "RESULTS" / "figures"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)


def clean_pathway_key(value):
    text = str(value).upper()
    text = text.replace('REACTOME_', '').replace('KEGG_', '').replace('GOBP_', '')
    text = re.sub(r'\s+R-HSA-\d+$', '', text)
    text = re.sub(r'[^A-Z0-9]+', '', text)
    return text

# Load pathway data
if not PATHWAY_CSV.exists():
    print(f"ERROR: {PATHWAY_CSV} not found")
    exit(1)

df_pathway = pd.read_csv(PATHWAY_CSV)

label_lookup = {}
driver_lookup = {}
if LABEL_REPLACEMENTS_CSV.exists():
    df_labels = pd.read_csv(LABEL_REPLACEMENTS_CSV, sep='\t')
    if "original_label" in df_labels.columns:
        df_labels["path_key"] = df_labels["original_label"].map(clean_pathway_key)
        for _, row in df_labels.iterrows():
            key = row.get("path_key", "")
            if not key:
                continue
            label_lookup[key] = str(row.get("short_label", "")).strip() or str(row.get("original_label", "")).strip()
            drivers = str(row.get("driver_genes", "")).strip()
            if drivers:
                driver_lookup[key] = drivers

print("=" * 80)
print("GENERATE FIGURE 2C: IMMUNE DRIVER MODULES WITH GENE LABELS")
print("=" * 80 + "\n")

print(f"Loaded {len(df_pathway):,} pathway records\n")

if label_lookup:
    df_pathway = df_pathway[df_pathway['Pathway'].map(clean_pathway_key).isin(label_lookup)].copy()

# Select top 15 total by signed log FDR (keeps the Down entry prominent)
df_pathway = df_pathway.copy()
df_pathway['LogFDR_tmp'] = -np.log10(df_pathway['FDR'].clip(lower=1e-50))
df_pathway['SignedLogFDR_tmp'] = df_pathway['LogFDR_tmp'] * np.where(df_pathway['Direction'] == 'Up', 1, -1)
df_pathway['AbsLogFDR_tmp'] = df_pathway['SignedLogFDR_tmp'].abs()
plot_data = df_pathway.nlargest(15, 'AbsLogFDR_tmp').copy()
n_up = (plot_data['Direction'] == 'Up').sum()
n_down = (plot_data['Direction'] == 'Down').sum()

print(f"Selected {n_down} divergent + {n_up} conserved = {len(plot_data)} pathways (top 15 by |signed log FDR|)\n")

# Clean pathway names
plot_data = plot_data.copy()
def short_pathway_label(pathway):
    key = clean_pathway_key(pathway)
    if key in label_lookup:
        return label_lookup[key]
    return (str(pathway)
        .replace('REACTOME_', '')
        .replace('KEGG_', '')
        .replace('GOBP_', '')
        .replace('_', ' ')
        .title()[:40])

plot_data['PathwayClean'] = plot_data['Pathway'].apply(short_pathway_label)

# Calculate signed log FDR for plotting
plot_data['LogFDR'] = -np.log10(plot_data['FDR'].clip(lower=1e-50))
plot_data['SignedLogFDR'] = plot_data['LogFDR'] * np.where(plot_data['Direction'] == 'Up', 1, -1)
plot_data = plot_data.sort_values('SignedLogFDR').reset_index(drop=True)

# Try to extract shared driver genes from the most informative available source.
# Show up to 5 driver genes per pathway.  Prefer the curated replacement table,
# which is now the source of truth for short labels and driver-gene strings.
GENES_PER_PATHWAY = 5
if 'Genes' in plot_data.columns:
    plot_data['TopGenes'] = plot_data['Genes'].fillna('').apply(
        lambda x: ', '.join(str(x).split(',')[:GENES_PER_PATHWAY]) if str(x) != '' else 'N/A'
    )
else:
    def lookup_driver_genes(pathway):
        key = clean_pathway_key(pathway)
        mapped = driver_lookup.get(key, 'N/A')
        if mapped == 'N/A':
            return mapped
        genes = [g.strip() for g in str(mapped).replace(',', ';').split(';') if g.strip()]
        return ', '.join(genes[:GENES_PER_PATHWAY])

    plot_data['TopGenes'] = plot_data['Pathway'].apply(lookup_driver_genes)

print("Sample pathways with drivers:")
for idx, row in plot_data.head(3).iterrows():
    print(f"  {row['PathwayClean']}: {row['TopGenes']}")

# Create figure — 15 cards at 0.5 inch per row + margins
fig_width = 16
fig_height = max(9, 0.55 * len(plot_data) + 3.5)
fig, ax = plt.subplots(figsize=(fig_width, fig_height))

colors = ['#1f77b4' if d == 'Down' else '#d62728' for d in plot_data['Direction']]
y_pos = np.arange(len(plot_data))

# Lollipop lines
ax.hlines(y=y_pos, xmin=0, xmax=plot_data['SignedLogFDR'],
          color='gray', alpha=0.4, linewidth=1.5)

# Scatter dots (sized by NGenes if available)
sizes = plot_data['NGenes'].clip(upper=200) * 3 if 'NGenes' in plot_data.columns else 100
ax.scatter(plot_data['SignedLogFDR'], y_pos, c=colors, s=sizes,
           zorder=5, alpha=0.85, edgecolors='#333333', linewidth=0.5)

# Add pathway labels on left
ax.set_yticks(list(y_pos))
ax.set_yticklabels(plot_data['PathwayClean'], fontsize=11)

# Add gene labels (small text) near the dots
for i, (pos, (idx, row)) in enumerate(zip(y_pos, plot_data.iterrows())):
    genes_text = row['TopGenes']
    if genes_text != 'N/A' and len(str(genes_text)) > 0:
        # Position text slightly to the right of the dot
        x_offset = np.sign(row['SignedLogFDR']) * 0.12 + row['SignedLogFDR']
        ax.text(x_offset, pos, genes_text, fontsize=7, va='center',
                bbox=dict(boxstyle='round,pad=0.3', facecolor='white', alpha=0.7, edgecolor='none'))

# Styling
ax.axvline(0, color='#333333', linestyle='-', linewidth=1.2, alpha=0.6)
ax.set_xlabel("← Divergent (Lost in Lamprey)   |   Conserved (Shared) →\n-log₁₀(FDR)",
              fontsize=12, fontweight='bold')
ax.set_title("Immune Reactome Modules: Lamprey vs Vertebrates",
             fontsize=14, fontweight='bold', pad=15)

# Legend
legend_elements = [
    mpatches.Patch(facecolor='#d62728', label='Conserved (Up)'),
    mpatches.Patch(facecolor='#1f77b4', label='Divergent (Down)')
]
ax.legend(handles=legend_elements, loc='lower right', fontsize=11, frameon=True)

ax.grid(axis='x', alpha=0.3)

plt.tight_layout()

# Save
out_path = OUTPUT_DIR / "fig2_panel_c_pathways_with_drivers.png"
plt.savefig(out_path, dpi=300, bbox_inches='tight')
plt.close()

print(f"\n✓ Saved {out_path.name}")
print("\nFigure 2C generation complete")
