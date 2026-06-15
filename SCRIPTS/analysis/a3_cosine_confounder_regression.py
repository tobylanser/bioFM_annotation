#!/usr/bin/env python3
"""
A3: Confounder regression for ESM-2 cosine similarity.

Tests whether cosine similarity (S) in rescue space is driven by confounding
sequence features rather than fold-level signal:
    S ~ length + low_complexity_fraction + tm_fraction + aa_pc1

If R² is low (< 0.05), confounders explain little of S's variance — the
threshold is capturing something beyond composition.

Confounders:
  length              — truncated sequence length (max 1022 aa)
  lc_fraction         — low-complexity fraction (Shannon entropy < 2.0
                        in a 15-aa sliding window; reflects sequence bias)
  tm_fraction         — transmembrane helix proxy (Kyte-Doolittle window 19,
                        mean KD > 1.6; reflects hydrophobic bias)
  aa_pc1              — first principal component of 20-dim AA composition;
                        captures dominant amino-acid usage variation

Uses numpy OLS (no sklearn needed): numpy lstsq + R² = 1 - SS_res/SS_tot.

Requires: esm2_env (numpy, pandas, biopython)
Run: conda run -n esm2_env env PYTHONNOUSERSITE=1 python3 a3_cosine_confounder_regression.py

Output: RESULTS/tables/cosine_confounder_regression.tsv
"""

import math
from pathlib import Path
import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis

# ── PATHS ──────────────────────────────────────────────────────────────────
PROJECT_HOME = Path("/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation")
PROJECT_SCRATCH = Path("/dartfs-hpc/scratch/f007z2t/lamprey_annotation")
RESULTS = PROJECT_HOME / "RESULTS" / "tables"

RESCUE_CLF = RESULTS / "full_rescue_space_classification.csv"
ANNOTATION_CSV = Path(
    "/dartfs-hpc/scratch/f007z2t/lamprey_annotation/final_annotation_refseq/"
    "evo2_consensus_annotation_refseq_20260520_frozen.csv"
)
EVO2_FASTA = PROJECT_SCRATCH / "functional_annotation" / "evo2_refresh_refseq_20260323" / "evo2_novel_proteins.fa"
OUT = RESULTS / "cosine_confounder_regression.tsv"

RESCUE_CLASSES = {"Alignment-dark rescue", "Twilight-zone rescue"}
MAX_SEQ_LEN = 1022
LC_WINDOW = 15
LC_ENTROPY_THRESH = 2.0    # bits; max for 20 aa = log2(20) ≈ 4.32
TM_WINDOW = 19
TM_KD_THRESH = 1.6         # mean Kyte-Doolittle in window → predicted TM helix

# Kyte-Doolittle hydrophobicity scale
KD = {
    "I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5,
    "M": 1.9, "A": 1.8, "G": -0.4, "T": -0.7, "S": -0.8,
    "W": -0.9, "Y": -1.3, "P": -1.6, "H": -3.2, "E": -3.5,
    "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5,
}
AA20 = sorted("ACDEFGHIKLMNPQRSTVWY")


def shannon_entropy(seq: str) -> float:
    counts = {}
    for aa in seq:
        counts[aa] = counts.get(aa, 0) + 1
    n = len(seq)
    return -sum((c / n) * math.log2(c / n) for c in counts.values() if c > 0)


def lc_fraction(seq: str, window: int = LC_WINDOW, thresh: float = LC_ENTROPY_THRESH) -> float:
    if len(seq) < window:
        return float(shannon_entropy(seq) < thresh)
    lc_mask = np.zeros(len(seq), dtype=bool)
    for i in range(len(seq) - window + 1):
        w = seq[i:i + window]
        if shannon_entropy(w) < thresh:
            lc_mask[i:i + window] = True
    return lc_mask.mean()


def tm_fraction(seq: str, window: int = TM_WINDOW, thresh: float = TM_KD_THRESH) -> float:
    if len(seq) < window:
        kd_vals = [KD.get(aa, 0.0) for aa in seq]
        return float(np.mean(kd_vals) > thresh)
    kd_vals = np.array([KD.get(aa, 0.0) for aa in seq])
    tm_mask = np.zeros(len(seq), dtype=bool)
    for i in range(len(seq) - window + 1):
        if kd_vals[i:i + window].mean() > thresh:
            tm_mask[i:i + window] = True
    return tm_mask.mean()


def aa_composition(seq: str) -> np.ndarray:
    n = len(seq)
    if n == 0:
        return np.zeros(len(AA20))
    counts = {aa: 0 for aa in AA20}
    for aa in seq:
        if aa in counts:
            counts[aa] += 1
    return np.array([counts[aa] / n for aa in AA20])


def ols_r2(X: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, float]:
    """OLS with intercept; return coefficients and R²."""
    X_int = np.column_stack([np.ones(len(y)), X])
    coef, _, _, _ = np.linalg.lstsq(X_int, y, rcond=None)
    y_hat = X_int @ coef
    ss_res = ((y - y_hat) ** 2).sum()
    ss_tot = ((y - y.mean()) ** 2).sum()
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0
    return coef, r2


def main():
    # ── 1. Load rescue loci and S scores ────────────────────────────────────
    print("Loading rescue classification…")
    clf = pd.read_csv(RESCUE_CLF)
    rescue = clf[clf["rescue_class"].isin(RESCUE_CLASSES)].copy()
    rescue_ids = set(rescue["gene_id"].tolist())
    print(f"  {len(rescue_ids):,} rescue loci")

    print("Loading annotation CSV…")
    ann = pd.read_csv(ANNOTATION_CSV, usecols=["evo2_id", "human_score"])
    ann = ann.rename(columns={"human_score": "emb_score"})
    ann = ann[ann["evo2_id"].isin(rescue_ids)]
    rescue = rescue.merge(ann, left_on="gene_id", right_on="evo2_id", how="left")
    n_missing = rescue["emb_score"].isna().sum()
    print(f"  {n_missing:,} rescue loci missing S score (excluded)")
    rescue = rescue.dropna(subset=["emb_score"])

    # ── 2. Load sequences ────────────────────────────────────────────────────
    print(f"Loading Evo2 FASTA sequences ({EVO2_FASTA})…")
    seqs_by_id: dict[str, str] = {}
    for rec in SeqIO.parse(EVO2_FASTA, "fasta"):
        gid = rec.id.split()[0]
        if gid in rescue_ids:
            seqs_by_id[gid] = str(rec.seq)[:MAX_SEQ_LEN]
    print(f"  Loaded {len(seqs_by_id):,} sequences")

    # ── 3. Compute per-locus features ────────────────────────────────────────
    print("Computing per-locus sequence features…")
    rows = []
    compositions = []
    for _, row in rescue.iterrows():
        gid = row["gene_id"]
        seq = seqs_by_id.get(gid, "")
        if not seq:
            continue
        seq_clean = seq.replace("*", "").replace("X", "A")  # strip stops, mask X
        rows.append({
            "gene_id": gid,
            "rescue_class": row["rescue_class"],
            "s_score": float(row["emb_score"]),
            "seq_len": len(seq_clean),
            "lc_fraction": lc_fraction(seq_clean),
            "tm_fraction": tm_fraction(seq_clean),
        })
        compositions.append(aa_composition(seq_clean))
        if len(rows) % 2000 == 0:
            print(f"  {len(rows):,} / {len(rescue):,}…")

    df = pd.DataFrame(rows)
    comp_mat = np.vstack(compositions)

    # ── 4. AA composition PCA (numpy SVD) ────────────────────────────────────
    print("Computing AA composition PC1 via SVD…")
    comp_centered = comp_mat - comp_mat.mean(axis=0)
    U, s_vals, Vt = np.linalg.svd(comp_centered, full_matrices=False)
    pc1_scores = U[:, 0] * s_vals[0]
    pc1_loading = Vt[0]
    df["aa_pc1"] = pc1_scores
    pct_var = (s_vals[0] ** 2) / (s_vals ** 2).sum() * 100
    print(f"  PC1 explains {pct_var:.1f}% of AA composition variance")

    # ── 5. OLS regression ────────────────────────────────────────────────────
    y = df["s_score"].values
    feature_names = ["seq_len", "lc_fraction", "tm_fraction", "aa_pc1"]
    X_full = df[feature_names].values

    # Standardise predictors (not required for OLS but helps compare betas)
    X_std = (X_full - X_full.mean(axis=0)) / (X_full.std(axis=0) + 1e-12)

    print("\n=== Confounder Regression Results ===")
    coef_full, r2_full = ols_r2(X_std, y)
    print(f"Full model R² (all 4 confounders): {r2_full:.4f}")
    print("Coefficients (standardised):")
    for name, c in zip(["intercept"] + feature_names, coef_full):
        print(f"  {name}: {c:.6f}")

    univariate = {}
    for i, name in enumerate(feature_names):
        _, r2_uni = ols_r2(X_std[:, i:i+1], y)
        print(f"Univariate R² — {name}: {r2_uni:.4f}")
        univariate[name] = r2_uni

    # ── 6. Save per-locus table ──────────────────────────────────────────────
    df.to_csv(OUT, sep="\t", index=False)
    print(f"\nSaved: {OUT}")

    # Summary statistics for paper text
    print("\n=== Key numbers for paper ===")
    print(f"  N loci: {len(df):,}")
    print(f"  S mean ± SD: {y.mean():.4f} ± {y.std():.4f}")
    print(f"  S range: {y.min():.4f}–{y.max():.4f}")
    print(f"  Full-model R² = {r2_full:.4f} — confounders explain {100*r2_full:.1f}% of S variance")
    if r2_full < 0.05:
        print("  → R² < 0.05: confounders do not drive the threshold signal")
    elif r2_full < 0.10:
        print("  → R² 0.05–0.10: moderate confounder contribution; report with caveat")
    else:
        print("  → R² > 0.10: substantial confounder contribution; reviewer concern is valid")


if __name__ == "__main__":
    main()
