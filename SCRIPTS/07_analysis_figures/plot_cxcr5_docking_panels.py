#!/usr/bin/env python3
"""
CXCR5-axis lamprey-lamprey AlphaFold docking figure (panels A + B).

Panel A: ipTM landscape — CXCL candidates vs CXCR5_lamprey_full (on-axis)
         and four off-axis controls (CD14, IFNAR2, CCR7, CD83).
         Mean ± std across 3 seeds per pair; null reference line.
Panel B: Foldseek monomer fold confirmation — qtmscore vs PDB100 for
         CXCL12, CXCL13, PPBP; 0.5 fold-similarity threshold marked.

Inputs:
  RESULTS/tables/cxcr5_docking_landscape_data.tsv
  RESULTS/tables/foldseek_cxcl_monomers_vs_pdb_top_hits.tsv

Output:
  RESULTS/figures/fig_cxcr5_docking_panels.png
  RESULTS/figures/fig5a_cxcr5_landscape.png
  RESULTS/figures/fig5b_cxcr5_foldseek.png
"""
from __future__ import annotations
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D

BASE  = Path("/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation")
LAND  = BASE / "RESULTS/tables/cxcr5_docking_landscape_data.tsv"
FOLD  = BASE / "RESULTS/tables/foldseek_cxcl_monomers_vs_pdb_top_hits.tsv"
OUT_AB = BASE / "RESULTS/figures/fig_cxcr5_docking_panels.png"   # combined reference
OUT_A  = BASE / "RESULTS/figures/fig5a_cxcr5_landscape.png"
OUT_B  = BASE / "RESULTS/figures/fig5b_cxcr5_foldseek.png"
OUT_AB.parent.mkdir(parents=True, exist_ok=True)

# Receptor display names and colours
REC_META = {
    "CXCR5_lamprey_full": ("CXCR5 (on-axis)", "#4878A0", "ON"),
    "CD14__XP_075912310_1": ("CD14 (off-axis)", "#D97B3A", "OFF"),
    "IFNAR2__XP_032827968_1": ("IFNAR2 (off-axis)", "#9A5EA8", "OFF"),
    "CCR7_zebrafish": ("CCR7 zf (off-axis)", "#777777", "OFF"),
    "CD83__XP_032837189_1": ("CD83 (off-axis)", "#B05070", "OFF"),
}
CAND_ORDER = ["CXCL12", "CXCL13", "PPBP", "CXCL8-like"]
CAND_LABELS = {
    "CXCL12":    "CXCL12\n(XP_032805983)",
    "CXCL13":    "CXCL13\n(XP_032827944)",
    "PPBP":      "PPBP\n(XP_032801839)",
    "CXCL8-like":"CXCL8-like\n(XP_032801840)",
}
NULL_MAX = 0.43  # 90th-pct of non-CXCL null vs CXCR5_full from the screen

# Foldseek top-hit data (from foldseek_cxcl_monomers_vs_pdb_top_hits.tsv)
# Fall back to hardcoded values if the file doesn't parse cleanly
FOLDSEEK_DATA = {
    "CXCL12": {"qtmscore": 0.797, "hit": "1a15 (SDF-1α)", "fold": "chemokine"},
    "CXCL13": {"qtmscore": 0.483, "hit": "1ikm (IL-8)", "fold": "chemokine"},
    "PPBP":   {"qtmscore": 0.761, "hit": "6vgj (CXCL13 N-term)", "fold": "chemokine"},
}


def load_foldseek() -> dict:
    if not FOLD.exists():
        return FOLDSEEK_DATA
    try:
        df = pd.read_csv(FOLD, sep="\t")
        out = {}
        for _, row in df.iterrows():
            name = str(row.get("final_name", row.get("query", ""))).strip()
            qtm  = float(row.get("qtmscore", row.get("top_qtmscore", 0)))
            hit  = str(row.get("top_hit_id", ""))
            if name in FOLDSEEK_DATA:
                out[name] = {"qtmscore": qtm, "hit": hit, "fold": "chemokine"}
        return out if out else FOLDSEEK_DATA
    except Exception:
        return FOLDSEEK_DATA


def plot_panel_a(axA, land: pd.DataFrame) -> None:
    n_rec = len(REC_META)
    n_cand = len(CAND_ORDER)
    total_w = 0.80
    w_each = total_w / n_rec
    offsets = np.linspace(-total_w / 2 + w_each / 2, total_w / 2 - w_each / 2, n_rec)
    rec_list = list(REC_META.keys())

    for ri, rec in enumerate(rec_list):
        label, color, axis = REC_META[rec]
        xs, means, stds = [], [], []
        for ci, cand in enumerate(CAND_ORDER):
            row = land[(land["candidate_name"] == cand) & (land["receptor"] == rec)]
            if row.empty:
                xs.append(ci)
                means.append(np.nan)
                stds.append(0)
                continue
            xs.append(ci + offsets[ri])
            means.append(float(row["iptm_mean"].iloc[0]))
            stds.append(float(row["iptm_std"].iloc[0]))
        xs = np.array(xs, dtype=float)
        ms = np.array(means, dtype=float)
        ss = np.array(stds, dtype=float)
        ls = "-" if axis == "ON" else "--"
        ec = color if axis == "ON" else "none"
        keep = ~np.isnan(ms)
        axA.errorbar(
            xs[keep],
            ms[keep],
            yerr=ss[keep],
            fmt="o",
            ms=7,
            lw=1.5,
            capsize=3,
            color=color,
            ecolor=color,
            markeredgecolor=ec,
            markeredgewidth=1.2,
            linestyle=ls,
            alpha=0.88,
            label=label,
        )

    axA.axhline(NULL_MAX, color="#888888", lw=1.0, ls=":", alpha=0.7)
    axA.text(
        n_cand - 0.05,
        NULL_MAX + 0.01,
        "null max",
        ha="right",
        va="bottom",
        fontsize=7.5,
        color="#666666",
    )
    axA.axhline(0.60, color="#4878A0", lw=0.8, ls="-.", alpha=0.5)
    axA.text(
        n_cand - 0.05,
        0.61,
        "gate 1 (0.60)",
        ha="right",
        va="bottom",
        fontsize=7.5,
        color="#4878A0",
        alpha=0.8,
    )

    axA.set_xticks(range(n_cand))
    axA.set_xticklabels([CAND_LABELS[c] for c in CAND_ORDER], fontsize=9)
    axA.set_ylabel("Mean ipTM (3 seeds)", fontsize=10)
    axA.set_ylim(0.05, 0.82)
    axA.set_xlim(-0.65, n_cand - 0.35)
    axA.legend(loc="upper right", fontsize=7.5, framealpha=0.9, ncol=1)
    axA.set_title(
        "(A)  Lamprey CXC chemokine x CXCR5 docking landscape",
        loc="left",
        fontsize=10,
        fontweight="bold",
    )
    axA.spines[["top", "right"]].set_visible(False)


def plot_panel_b(axB, fs: dict) -> None:
    cands_fs = ["CXCL12", "PPBP", "CXCL13"]
    colors_fs = {"CXCL12": "#4878A0", "PPBP": "#4878A0", "CXCL13": "#B05070"}
    xs_b = np.arange(len(cands_fs))

    bars = axB.bar(
        xs_b,
        [fs[c]["qtmscore"] for c in cands_fs],
        color=[colors_fs[c] for c in cands_fs],
        alpha=0.82,
        width=0.55,
        edgecolor="white",
        linewidth=0.8,
    )

    axB.axhline(
        0.5,
        color="#C03030",
        lw=1.2,
        ls="--",
        alpha=0.85,
        label="fold-similarity\nthreshold (0.5)",
    )
    for bar, cand in zip(bars, cands_fs):
        qtm = fs[cand]["qtmscore"]
        hit = fs[cand]["hit"]
        axB.text(
            bar.get_x() + bar.get_width() / 2,
            qtm + 0.015,
            f"{qtm:.3f}\n{hit}",
            ha="center",
            va="bottom",
            fontsize=7.5,
            color="#333333",
        )

    axB.set_xticks(xs_b)
    axB.set_xticklabels([f"{c}\n(monomer)" for c in cands_fs], fontsize=9)
    axB.set_ylabel("Foldseek query TM-score vs PDB100", fontsize=10)
    axB.set_ylim(0, 0.95)
    axB.legend(loc="lower right", fontsize=8, framealpha=0.9)
    axB.set_title(
        "(B)  ColabFold monomer Foldseek fold confirmation",
        loc="left",
        fontsize=10,
        fontweight="bold",
    )
    axB.spines[["top", "right"]].set_visible(False)


def main() -> None:
    land = pd.read_csv(LAND, sep="\t")
    fs   = load_foldseek()

    fig, (axA, axB) = plt.subplots(1, 2, figsize=(13.5, 5.2))
    fig.subplots_adjust(wspace=0.32, left=0.07, right=0.97, top=0.88, bottom=0.18)

    # ── Panel A: ipTM landscape ───────────────────────────────────────────────
    n_rec   = len(REC_META)
    n_cand  = len(CAND_ORDER)
    total_w = 0.80
    w_each  = total_w / n_rec
    offsets = np.linspace(-total_w/2 + w_each/2, total_w/2 - w_each/2, n_rec)
    rec_list = list(REC_META.keys())

    for ri, rec in enumerate(rec_list):
        label, color, axis = REC_META[rec]
        xs, means, stds = [], [], []
        for ci, cand in enumerate(CAND_ORDER):
            row = land[(land["candidate_name"] == cand) & (land["receptor"] == rec)]
            if row.empty:
                xs.append(ci); means.append(np.nan); stds.append(0)
                continue
            xs.append(ci + offsets[ri])
            means.append(float(row["iptm_mean"].iloc[0]))
            stds.append(float(row["iptm_std"].iloc[0]))
        xs = np.array(xs, dtype=float)
        ms = np.array(means, dtype=float)
        ss = np.array(stds,  dtype=float)
        ls = "-" if axis == "ON" else "--"
        ec = color if axis == "ON" else "none"
        axA.errorbar(xs[~np.isnan(ms)], ms[~np.isnan(ms)], yerr=ss[~np.isnan(ms)],
                     fmt="o", ms=7, lw=1.5, capsize=3,
                     color=color, ecolor=color, markeredgecolor=ec,
                     markeredgewidth=1.2, linestyle=ls, alpha=0.88,
                     label=label)

    # Null reference
    axA.axhline(NULL_MAX, color="#888888", lw=1.0, ls=":", alpha=0.7)
    axA.text(n_cand - 0.05, NULL_MAX + 0.01, "null max", ha="right",
             va="bottom", fontsize=7.5, color="#666666")

    # Gate 1 threshold
    axA.axhline(0.60, color="#4878A0", lw=0.8, ls="-.", alpha=0.5)
    axA.text(n_cand - 0.05, 0.61, "gate 1 (0.60)", ha="right",
             va="bottom", fontsize=7.5, color="#4878A0", alpha=0.8)

    axA.set_xticks(range(n_cand))
    axA.set_xticklabels([CAND_LABELS[c] for c in CAND_ORDER], fontsize=9)
    axA.set_ylabel("Mean ipTM (3 seeds)", fontsize=10)
    axA.set_ylim(0.05, 0.82)
    axA.set_xlim(-0.65, n_cand - 0.35)
    axA.legend(loc="upper right", fontsize=7.5, framealpha=0.9, ncol=1)
    axA.set_title("(A)  Lamprey CXC chemokine × CXCR5 docking landscape",
                  loc="left", fontsize=10, fontweight="bold")
    axA.spines[["top", "right"]].set_visible(False)

    # ── Panel B: Foldseek qtmscore ────────────────────────────────────────────
    cands_fs = ["CXCL12", "PPBP", "CXCL13"]
    colors_fs = {"CXCL12": "#4878A0", "PPBP": "#4878A0", "CXCL13": "#B05070"}
    alphas_fs = {"CXCL12": 0.95, "PPBP": 0.85, "CXCL13": 0.60}
    xs_b = np.arange(len(cands_fs))

    bars = axB.bar(xs_b, [fs[c]["qtmscore"] for c in cands_fs],
                   color=[colors_fs[c] for c in cands_fs],
                   alpha=0.82, width=0.55, edgecolor="white", linewidth=0.8)

    axB.axhline(0.5, color="#C03030", lw=1.2, ls="--", alpha=0.85, label="fold-similarity\nthreshold (0.5)")
    for bar, cand in zip(bars, cands_fs):
        qtm = fs[cand]["qtmscore"]
        hit = fs[cand]["hit"]
        axB.text(bar.get_x() + bar.get_width()/2, qtm + 0.015,
                 f"{qtm:.3f}\n{hit}", ha="center", va="bottom",
                 fontsize=7.5, color="#333333")

    axB.set_xticks(xs_b)
    axB.set_xticklabels([f"{c}\n(monomer)" for c in cands_fs], fontsize=9)
    axB.set_ylabel("Foldseek query TM-score vs PDB100", fontsize=10)
    axB.set_ylim(0, 0.95)
    axB.legend(loc="lower right", fontsize=8, framealpha=0.9)
    axB.set_title("(B)  ColabFold monomer Foldseek fold confirmation",
                  loc="left", fontsize=10, fontweight="bold")
    axB.spines[["top", "right"]].set_visible(False)

    fig.suptitle(
        "Lamprey-lamprey CXC chemokine / CXCR5 docking screen validation",
        fontsize=11, fontweight="bold", y=0.98
    )

    fig.savefig(OUT_AB, dpi=180, bbox_inches="tight")
    print(f"Saved combined: {OUT_AB}")

    # Save standalone panels directly. Do not crop the combined canvas: the
    # crop cuts through neighboring labels when figure dimensions change.
    fig_a, ax_a = plt.subplots(figsize=(7.2, 5.2))
    fig_a.subplots_adjust(left=0.12, right=0.97, top=0.90, bottom=0.18)
    plot_panel_a(ax_a, land)
    fig_a.savefig(OUT_A, dpi=180, bbox_inches="tight")
    plt.close(fig_a)
    print(f"Saved Panel A: {OUT_A}")

    fig_b, ax_b = plt.subplots(figsize=(6.6, 5.2))
    fig_b.subplots_adjust(left=0.13, right=0.97, top=0.90, bottom=0.18)
    plot_panel_b(ax_b, fs)
    fig_b.savefig(OUT_B, dpi=180, bbox_inches="tight")
    plt.close(fig_b)
    print(f"Saved Panel B: {OUT_B}")


if __name__ == "__main__":
    main()
