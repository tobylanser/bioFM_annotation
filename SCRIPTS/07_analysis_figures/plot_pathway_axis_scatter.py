#!/usr/bin/env python3
"""
Scatter plot connecting the two cameraPR ranking axes for Fig. 4 C/D.

X-axis: signed -log10(FDR) for delta_lamprey_vs_octopus
Y-axis: signed -log10(FDR) for max_lamprey
Labels: top 8 pathways from each axis that are Up (vertebrate-biased / high absolute lamprey)
Output: RESULTS/figures/suppfig_s10_pathway_axis_scatter.png
"""

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = Path(__file__).resolve().parents[2]
REACTOME_CSV = BASE / "RESULTS/tables/human_indexed_cameraPR_REACTOME.csv"
OUT = BASE / "RESULTS/figures/suppfig_s10_pathway_axis_scatter.png"

LABEL_REPLACEMENTS = {
    "REACTOME_OLFACTORY_SIGNALING_PATHWAY": "Olfactory signaling",
    "REACTOME_CLASS_A_1_RHODOPSIN_LIKE_RECEPTORS": "Rhodopsin-like GPCRs",
    "REACTOME_GPCR_LIGAND_BINDING": "GPCR ligand binding",
    "REACTOME_PEPTIDE_LIGAND_BINDING_RECEPTORS": "Peptide-ligand binding receptors",
    "REACTOME_FCERI_MEDIATED_NF_KB_ACTIVATION": "FcERI-NFkB activation",
    "REACTOME_FC_EPSILON_RECEPTOR_FCERI_SIGNALING": "FcERI signaling",
    "REACTOME_COMPLEMENT_CASCADE": "Complement cascade",
    "REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION": "Antigen cross-presentation",
    "REACTOME_INNATE_IMMUNE_SYSTEM": "Innate immune system",
    "REACTOME_NEUTROPHIL_DEGRANULATION": "Neutrophil degranulation",
    "REACTOME_INTERFERON_GAMMA_SIGNALING": "Interferon-gamma signaling",
    "REACTOME_INTERLEUKIN_INTERLEUKIN_RECEPTOR_SHC_SIGNALING": "IL receptor SHC signaling",
    "REACTOME_DECTIN_1_MEDIATED_NONCANONICAL_NF_KB_SIGNALING": "Dectin-1 noncanonical NFkB",
    "REACTOME_CLEC7A_DECTIN_1_SIGNALING": "Dectin-1 signaling",
    "REACTOME_FC_RECEPTOR_SIGNALING_PATHWAY": "Fc receptor signaling",
    "REACTOME_MHC_CLASS_II_ANTIGEN_PRESENTATION": "MHC class II presentation",
    "REACTOME_CD28_DEPENDENT_SIGNALING": "CD28-dependent signaling",
}

def short_label(pathway: str) -> str:
    if pathway in LABEL_REPLACEMENTS:
        return LABEL_REPLACEMENTS[pathway]
    s = pathway.replace("REACTOME_", "").replace("_", " ").lower()
    words = s.split()
    return " ".join(words[:5]).capitalize()


def signed_log10(fdr: float, direction: str) -> float:
    sign = 1.0 if direction == "Up" else -1.0
    return sign * -np.log10(max(fdr, 1e-300))


def main() -> None:
    df = pd.read_csv(REACTOME_CSV)

    delta = df[df["Statistic"] == "delta_lamprey_vs_octopus"][
        ["Pathway", "FDR", "Direction"]
    ].rename(columns={"FDR": "fdr_delta", "Direction": "dir_delta"})

    maxl = df[df["Statistic"] == "max_lamprey"][
        ["Pathway", "FDR", "Direction"]
    ].rename(columns={"FDR": "fdr_max", "Direction": "dir_max"})

    merged = delta.merge(maxl, on="Pathway")
    merged["x"] = merged.apply(lambda r: signed_log10(r.fdr_delta, r.dir_delta), axis=1)
    merged["y"] = merged.apply(lambda r: signed_log10(r.fdr_max, r.dir_max), axis=1)
    merged["label"] = merged["Pathway"].map(short_label)

    # immune pathways to highlight (Up in delta AND Up in max)
    top_delta = merged[merged["dir_delta"] == "Up"].nlargest(8, "x")
    top_max   = merged[merged["dir_max"] == "Up"].nlargest(8, "y")
    to_label  = pd.concat([top_delta, top_max]).drop_duplicates("Pathway")

    fig, ax = plt.subplots(figsize=(7.5, 7.0))

    # Background points
    ax.scatter(merged["x"], merged["y"], s=12, color="#BBBBBB", alpha=0.4, linewidths=0)

    # Highlighted labeled points
    ax.scatter(to_label["x"], to_label["y"], s=40, color="#C86060", alpha=0.85, linewidths=0, zorder=5)

    # Labels with minimal overlap
    for _, row in to_label.iterrows():
        ax.annotate(
            row["label"],
            xy=(row["x"], row["y"]),
            xytext=(5, 2),
            textcoords="offset points",
            fontsize=7,
            color="#333333",
        )

    # Reference lines
    ax.axhline(0, color="#888888", linewidth=0.8, linestyle="--")
    ax.axvline(0, color="#888888", linewidth=0.8, linestyle="--")

    ax.set_xlabel(
        r"Signed $-\log_{10}(\mathrm{FDR})$, $\Delta S$ axis (lamprey $-$ octopus)",
        fontsize=10,
    )
    ax.set_ylabel(
        r"Signed $-\log_{10}(\mathrm{FDR})$, max-lamprey axis",
        fontsize=10,
    )
    ax.set_title(
        "Two complementary Reactome ranking axes\n"
        r"Top-right: high lamprey similarity AND vertebrate-biased ($\Delta S > 0$, max-lamprey Up)",
        fontsize=10,
        pad=10,
    )

    # Quadrant annotations
    xlim = ax.get_xlim(); ylim = ax.get_ylim()
    ax.text(0.97, 0.97, "High max-lamprey\nand vertebrate-biased",
            ha="right", va="top", fontsize=8, color="#555555",
            transform=ax.transAxes)
    ax.text(0.03, 0.97, "High max-lamprey\nbut outgroup-biased",
            ha="left", va="top", fontsize=8, color="#555555",
            transform=ax.transAxes)
    ax.text(0.97, 0.03, "Low max-lamprey\nbut vertebrate-biased",
            ha="right", va="bottom", fontsize=8, color="#555555",
            transform=ax.transAxes)

    ax.grid(alpha=0.15)
    plt.tight_layout()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {OUT}")


if __name__ == "__main__":
    main()
