import pandas as pd
import numpy as np
import re
import matplotlib.pyplot as plt
from pathlib import Path
import sys

CONFIG_DIR = Path(__file__).resolve().parents[1] / "configs"
sys.path.insert(0, str(CONFIG_DIR))

from paths import PROJECT_HOME

BASE_DIR = PROJECT_HOME
IN_PATH = BASE_DIR / "RESULTS" / "tables" / "pathway_conservation_results.csv"
OUT_DIR = BASE_DIR / "RESULTS" / "figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)
OUT_PATH = OUT_DIR / "fig3_immune_pathways.png"

DARK_PASTELS = {
    'muted_coral': '#D4918B',
    'muted_teal': '#6FA8A8',
    'warm_grey': '#8B8680',
}

KEYWORDS = [
    'immune', 'interleukin', 'cytokine', 'chemokine', 'complement', 'antigen', 'mhc',
    't cell', 'b cell', 'tcr', 'bcr', 'toll', 'tlr', 'interferon', 'antiviral',
    'leukocyte', 'lymphocyte', 'macrophage', 'neutrophil', 'nk', 'fc',
    'immunoglob', 'il-', 'v(d)j'
]

pattern = re.compile('|'.join([re.escape(k) for k in KEYWORDS]), re.IGNORECASE)


def clean_name(s):
    return re.sub(r"\s*R-HSA-\d+\s*$", "", s).strip()


def main():
    if not IN_PATH.exists():
        raise SystemExit(f"Missing {IN_PATH}")

    df = pd.read_csv(IN_PATH)
    if 'Pathway' not in df.columns:
        raise SystemExit("Expected Pathway column in pathway_conservation_results.csv")

    immune = df[df['Pathway'].str.contains(pattern, na=False)].copy()
    if immune.empty:
        raise SystemExit("No immune pathways found with keyword filter")

    # Take top 10 Up and top 10 Down by FDR within immune subset
    top_up = immune[immune['Direction'] == 'Up'].sort_values('FDR').head(10)
    top_down = immune[immune['Direction'] == 'Down'].sort_values('FDR').head(10)
    plot_data = pd.concat([top_down, top_up])

    plot_data['LogFDR'] = -np.log10(plot_data['FDR'].clip(lower=1e-50))
    plot_data['SignedLogFDR'] = plot_data['LogFDR'] * np.where(plot_data['Direction'] == 'Up', 1, -1)
    plot_data = plot_data.sort_values('SignedLogFDR')
    plot_data['Pathway_Short'] = plot_data['Pathway'].apply(clean_name).str.slice(0, 55)

    fig, ax = plt.subplots(figsize=(9, 7))
    y_pos = np.arange(len(plot_data))

    ax.hlines(y=y_pos, xmin=0, xmax=plot_data['SignedLogFDR'],
              color=DARK_PASTELS['warm_grey'], alpha=0.4, linewidth=1.5)

    colors = [DARK_PASTELS['muted_coral'] if d == 'Up' else DARK_PASTELS['muted_teal']
              for d in plot_data['Direction']]
    sizes = plot_data['NGenes'].clip(upper=200) * 2.5
    ax.scatter(plot_data['SignedLogFDR'], y_pos, c=colors, s=sizes,
               zorder=5, alpha=0.85, edgecolors='#333333', linewidth=0.5)

    ax.set_yticks(y_pos)
    ax.set_yticklabels(plot_data['Pathway_Short'], fontsize=9)
    ax.set_xlabel("← Divergent (Down)   |   Conserved (Up) →\n-log₁₀(FDR)",
                  fontsize=11, fontweight='bold')
    ax.set_title("Immune-Related Reactome Enrichment (cameraPR)",
                 fontsize=13, fontweight='bold', pad=12)
    ax.axvline(0, color='#333333', linestyle='-', linewidth=1.2, alpha=0.6)
    ax.grid(axis='x', alpha=0.3)

    from matplotlib.lines import Line2D
    legend_elements = [
        Line2D([0], [0], marker='o', color='w', markerfacecolor=DARK_PASTELS['muted_coral'],
               markersize=9, label='Conserved (Up)', markeredgecolor='#333333'),
        Line2D([0], [0], marker='o', color='w', markerfacecolor=DARK_PASTELS['muted_teal'],
               markersize=9, label='Divergent (Down)', markeredgecolor='#333333')
    ]
    ax.legend(handles=legend_elements, loc='upper left', bbox_to_anchor=(1.02, 1), frameon=True)

    plt.tight_layout()
    plt.savefig(OUT_PATH, dpi=300, bbox_inches='tight')
    print(f"Saved {OUT_PATH}")

if __name__ == '__main__':
    main()
