#!/usr/bin/env python3
"""
Generate Figure 2E: Functional Domain Conservation Heatmap
Shows conservation of key functional families across species.
"""
import matplotlib.pyplot as plt
import matplotlib as mpl
import seaborn as sns
import pandas as pd
import numpy as np
import os
from pathlib import Path
import sys

# Config
CONFIG_DIR = Path(__file__).resolve().parents[1] / "configs"
sys.path.insert(0, str(CONFIG_DIR))

from paths import PROJECT_HOME, PROJECT_SCRATCH

BASE_DIR = PROJECT_HOME
DATA_DIR = PROJECT_SCRATCH / "final_annotation"
OUT_DIR = BASE_DIR / "RESULTS" / "figures"
ENSEMBL_CSV = DATA_DIR / "ensembl_consensus_annotation.csv"
EVO2_CSV = DATA_DIR / "evo2_consensus_annotation.csv"

def generate_2e():
    print("Generating Fig 2E: Domain Heatmap...")
    df_ens = pd.read_csv(ENSEMBL_CSV)
    df_evo = pd.read_csv(EVO2_CSV)
    df = pd.concat([df_ens, df_evo], ignore_index=True).drop_duplicates('final_name')
    
    gene_families = {
        'Immunoglobulin': ['IG', 'IGSF'],
        'Complement': ['C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'C7', 'C8', 'C9', 'CFB', 'CFH', 'CFI'],
        'Toll-like Receptors': ['TLR'],
        'Chemokines': ['CCL', 'CXCL', 'CX3CL', 'CCR', 'CXCR'],
        'Interleukins': ['IL'],
        'HOX/SOX factors': ['HOX', 'SOX'],
        'Neural Markers': ['SNAI', 'TWIST', 'FOXD3', 'PAX3'],
        'Major Histocompatibility': ['HLA', 'B2M', 'TAP']
    }
    
    cols = ['human_score', 'zfish_score', 'shark_score', 'octopus_score']
    names = ['Human', 'Zebrafish', 'Shark', 'Octopus']
    matrix = []
    y_labels = []

    for family, keys in gene_families.items():
        mask = df['final_name'].str.contains('|'.join(keys), case=False, na=False)
        fam_df = df[mask]
        row = []
        for c in cols:
            row.append((fam_df[c].astype(float) > 0.96).sum())
        matrix.append(row)
        y_labels.append(f"{family}\n(n={len(fam_df)})")

    matrix = np.array(matrix)
    fig, ax = plt.subplots(figsize=(8, 10))
    sns.heatmap(matrix, annot=True, fmt='d', cmap='YlOrRd', ax=ax,
                xticklabels=names, yticklabels=y_labels, cbar_kws={'label': 'N genes (ESM-2 > 0.96)'})
    
    ax.set_title('E: Domain Conservation Across Species', loc='left', fontsize=16)
    plt.xticks(rotation=45, ha='right')
    plt.tight_layout()
    plt.savefig(OUT_DIR / "fig2_panel_e_domain_heatmap.png", dpi=300, bbox_inches='tight')
    plt.close()
    print("Saved Fig 2E.")

if __name__ == "__main__":
    os.makedirs(OUT_DIR, exist_ok=True)
    generate_2e()
