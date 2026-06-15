#!/usr/bin/env python3
"""
IL4R cytokine-axis AlphaFold docking figure (panels A + B).

Manuscript panel: Fig. 5A — fig_il4r_docking_panels.png (combined docking landscape + D1 contact).

Built from the existing seed-aware 3-seed rerun summaries (no new runs):
  - Panel A: ipTM landscape per ligand x receptor (IL4R_human on-axis vs CD83 off-axis).
            Mean +/- std across 3 seeds per pair; null-max reference lines per receptor
            (IL4R null=0.36, CD83 null=0.42). Bold borders mark promoted IL4R hits.
  - Panel B: D1 contact pattern on IL4R for the 6 promoted hits.
            Binary heatmap (rows = hits, cols = key IL4R residues); residues that overlap
            the canonical IL4 (1IAR) interface are framed.

Inputs (all from temp_il4r_review_20260519/):
  - 3seed_stability_summary.tsv     (per-pair seed-level ipTM stability + class)
  - interface_1iar_overlap.tsv       (per-hit D1 contact residues + intersection w/ 1IAR)
  - ranked_candidates_shortlist_constructs.tsv (defines the "promoted" hit set)

Output: RESULTS/figures/fig_il4r_docking_panels.png
"""
from __future__ import annotations
from pathlib import Path
import re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

BASE = Path("/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation")
REVIEW = BASE / "temp_il4r_review_20260519"
OUT = BASE / "RESULTS/figures/fig_il4r_docking_panels.png"
OUT.parent.mkdir(parents=True, exist_ok=True)

# canonical IL4 contact residues on IL4R-D1 from 1IAR (consensus set highlighted in the case-study text)
CANONICAL_IL4_CONTACT = {39, 41, 42, 43, 67, 68, 69, 70, 71, 72, 127}
# null thresholds per receptor (receptor-specific null maxes used in the manuscript)
NULL_MAX = {"IL4R_human": 0.36, "CD83__XP_032837189_1": 0.42}

# palette consistent with Fig. 5 (custom muted set, not default cycles)
COLOR_IL4R   = "#5B7C99"   # on-axis IL4R
COLOR_CD83   = "#B57281"   # off-axis CD83
COLOR_CANON  = "#A57C5B"   # canonical IL4 contacts
COLOR_OTHER  = "#7B6C99"   # other D1 contacts
NULL_COLOR   = "#888888"


def short_label(name: str) -> str:
    """Compress the long candidate_id into a readable two-line label."""
    return name.replace(".__", "\n__").replace("__", "\n")


def main():
    stab = pd.read_csv(REVIEW / "3seed_stability_summary.tsv", sep="\t")
    intf = pd.read_csv(REVIEW / "interface_1iar_overlap.tsv", sep="\t")
    short = pd.read_csv(REVIEW / "ranked_candidates_shortlist_constructs.tsv", sep="\t")

    promoted = set(short["candidate_id"])
    ligand_order = (
        stab[stab["receptor"] == "IL4R_human"]
        .sort_values(["on_axis", "iptm_mean"], ascending=[False, False])["ligand"].tolist()
    )

    fig = plt.figure(figsize=(15.5, 6.0))
    gsA = fig.add_gridspec(1, 2, width_ratios=[1.35, 1.0], wspace=0.30)
    axA = fig.add_subplot(gsA[0, 0])
    axB = fig.add_subplot(gsA[0, 1])

    # ----------------- Panel A: ipTM landscape (mean +/- std) -----------------
    x = np.arange(len(ligand_order))
    width = 0.36
    for offset, recep, color in [(-width/2, "IL4R_human", COLOR_IL4R),
                                  (+width/2, "CD83__XP_032837189_1", COLOR_CD83)]:
        for i, lig in enumerate(ligand_order):
            row = stab[(stab["ligand"] == lig) & (stab["receptor"] == recep)]
            if row.empty:
                continue
            m, s = float(row["iptm_mean"].iloc[0]), float(row["iptm_std"].iloc[0])
            edge = "black" if (recep == "IL4R_human" and lig in promoted) else color
            lw = 1.4 if (recep == "IL4R_human" and lig in promoted) else 0.5
            axA.bar(i + offset, m, width=width, yerr=s, capsize=2.5,
                    color=color, edgecolor=edge, linewidth=lw, alpha=0.92,
                    error_kw={"ecolor": "#333", "linewidth": 0.9})
    # null reference lines
    axA.axhline(NULL_MAX["IL4R_human"], ls="--", lw=1.1, color=NULL_COLOR,
                label=f"IL4R null max ({NULL_MAX['IL4R_human']:.2f})")
    axA.axhline(NULL_MAX["CD83__XP_032837189_1"], ls=":", lw=1.1, color=NULL_COLOR,
                label=f"CD83 null max ({NULL_MAX['CD83__XP_032837189_1']:.2f})")
    # legend handles for the two receptors
    h_il4r = plt.Rectangle((0, 0), 1, 1, facecolor=COLOR_IL4R, edgecolor="black", linewidth=1.4)
    h_cd83 = plt.Rectangle((0, 0), 1, 1, facecolor=COLOR_CD83, edgecolor=COLOR_CD83, linewidth=0.5)
    leg1 = axA.legend([h_il4r, h_cd83], ["IL4R_human (on-axis; bold = promoted)", "CD83 (off-axis)"],
                      frameon=False, fontsize=9, loc="upper right")
    axA.add_artist(leg1)
    axA.legend(frameon=False, fontsize=8, loc="upper left")  # null lines

    axA.set_xticks(x)
    axA.set_xticklabels([short_label(l) for l in ligand_order], rotation=45, ha="right", fontsize=8)
    axA.set_ylabel("ipTM (mean $\\pm$ s.d., 3 seeds)")
    axA.set_ylim(0, max(0.85, stab["iptm_mean"].max() + 0.1))
    axA.set_title("(A) AlphaFold-Multimer ipTM: on-axis IL4R vs off-axis CD83",
                  fontweight="bold", loc="left", fontsize=11)
    for sp in ("top", "right"): axA.spines[sp].set_visible(False)

    # ----------------- Panel B: D1 contact heatmap on the 6 promoted hits -----------------
    # restrict to IL4R hits in the shortlist; build pair lookup -> contact residues
    intf_il4r = intf[intf["pair"].str.endswith("vs_IL4R_human")].copy()
    intf_il4r["candidate_id"] = intf_il4r["pair"].str.replace("_vs_IL4R_human", "", regex=False)
    intf_il4r = intf_il4r[intf_il4r["candidate_id"].isin(promoted)]
    # order rows by the shortlist construct_rank
    rank = dict(zip(short["candidate_id"], short["construct_rank"]))
    intf_il4r["__rank"] = intf_il4r["candidate_id"].map(rank)
    intf_il4r = intf_il4r.sort_values("__rank")

    # column residue universe: union of contacts across the 6 hits + the canonical set
    res_sets = []
    for cs in intf_il4r["contact_residues"]:
        res_sets.append({int(r) for r in str(cs).split(",") if r.strip().isdigit()})
    all_res = sorted(set().union(*res_sets) | CANONICAL_IL4_CONTACT)

    # binary contact matrix
    M = np.zeros((len(intf_il4r), len(all_res)), dtype=int)
    for i, cs in enumerate(intf_il4r["contact_residues"]):
        s = {int(r) for r in str(cs).split(",") if r.strip().isdigit()}
        for j, r in enumerate(all_res):
            M[i, j] = 1 if r in s else 0

    # color cells: 0 = blank, 1 = contact (color depends on canonical membership)
    rgb = np.ones((len(intf_il4r), len(all_res), 3))
    for i in range(M.shape[0]):
        for j, r in enumerate(all_res):
            if M[i, j] == 1:
                rgb[i, j] = matplotlib.colors.to_rgb(COLOR_CANON if r in CANONICAL_IL4_CONTACT else COLOR_OTHER)
    axB.imshow(rgb, aspect="auto", interpolation="nearest")
    # frame canonical columns
    for j, r in enumerate(all_res):
        if r in CANONICAL_IL4_CONTACT:
            axB.add_patch(Rectangle((j - 0.5, -0.5), 1, len(intf_il4r), fill=False,
                                    edgecolor=COLOR_CANON, lw=0.6, alpha=0.45))
    axB.set_xticks(range(len(all_res)))
    axB.set_xticklabels([str(r) for r in all_res], rotation=90, fontsize=7)
    axB.set_yticks(range(len(intf_il4r)))
    axB.set_yticklabels(intf_il4r["candidate_id"].tolist(), fontsize=8)
    axB.set_xlabel("IL4R residue position")
    axB.set_title("(B) D1 contact pattern on IL4R (boxed columns = canonical IL4 contacts, 1IAR)",
                  fontweight="bold", loc="left", fontsize=11)
    # legend swatches
    h_canon = plt.Rectangle((0, 0), 1, 1, facecolor=COLOR_CANON)
    h_other = plt.Rectangle((0, 0), 1, 1, facecolor=COLOR_OTHER)
    axB.legend([h_canon, h_other], ["Contact on canonical residue", "Contact off canonical"],
               loc="upper right", frameon=False, fontsize=8, bbox_to_anchor=(1.0, -0.18))

    fig.suptitle("AlphaFold-Multimer screen of the lamprey IL4R-axis case study (3 seeds per pair)",
                 fontweight="bold", fontsize=12, y=0.995)
    fig.savefig(OUT, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"[OK] wrote {OUT}")
    print(f"  promoted IL4R hits in panel B: {intf_il4r['candidate_id'].tolist()}")
    print(f"  residue columns: {len(all_res)} (canonical={len([r for r in all_res if r in CANONICAL_IL4_CONTACT])})")


if __name__ == "__main__":
    main()
