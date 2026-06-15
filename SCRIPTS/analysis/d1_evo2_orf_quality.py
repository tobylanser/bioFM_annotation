#!/usr/bin/env python3
"""
D1: ORF quality metrics for the 20,871 Evo2-only catalog additions.

Computes per-locus:
  length_aa         — protein length (aa)
  has_met_start     — starts with Met (canonical ORF start)
  has_internal_stop — internal stop codon present (truncated / mis-translated)
  lc_fraction       — low-complexity fraction (Shannon entropy < 2.0 in 15-aa windows)
  rescue_class      — from full_rescue_space_classification.csv

RepeatMasker overlap not available; CPC2/CPAT not installed — lc_fraction
serves as a composition-complexity proxy.

Output: RESULTS/tables/evo2_orf_quality_metrics.tsv  (per-locus)
Also prints summary statistics for paper text.

Requires: esm2_env (biopython, pandas, numpy)
Run: conda run -n esm2_env env PYTHONNOUSERSITE=1 python3 d1_evo2_orf_quality.py
"""

import math
from pathlib import Path
import numpy as np
import pandas as pd
from Bio import SeqIO

PROJECT_HOME = Path("/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation")
PROJECT_SCRATCH = Path("/dartfs-hpc/scratch/f007z2t/lamprey_annotation")
RESULTS = PROJECT_HOME / "RESULTS" / "tables"

RESCUE_CLF = RESULTS / "full_rescue_space_classification.csv"
EVO2_FASTA = PROJECT_SCRATCH / "functional_annotation" / "evo2_refresh_refseq_20260323" / "evo2_novel_proteins.fa"
OUT = RESULTS / "evo2_orf_quality_metrics.tsv"

LC_WINDOW = 15
LC_ENTROPY_THRESH = 2.0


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
        if shannon_entropy(seq[i:i + window]) < thresh:
            lc_mask[i:i + window] = True
    return float(lc_mask.mean())


def main():
    # ── 1. Identify the 20,871 Evo2-only catalog additions ────────────────
    clf = pd.read_csv(RESCUE_CLF)
    evo2_rows = clf[clf["gene_id"].str.startswith("Evo2_")].copy()
    print(f"Evo2-only catalog additions: {len(evo2_rows):,}")
    print("By rescue_class:")
    print(evo2_rows["rescue_class"].value_counts().to_string())
    evo2_ids = set(evo2_rows["gene_id"].tolist())

    # ── 2. Compute per-locus metrics from FASTA ────────────────────────────
    print("\nComputing per-locus ORF quality metrics…")
    records = []
    for rec in SeqIO.parse(EVO2_FASTA, "fasta"):
        gid = rec.id.split()[0]
        if gid not in evo2_ids:
            continue
        seq = str(rec.seq)
        seq_body = seq.rstrip("*")  # strip terminal stop if present
        records.append({
            "gene_id": gid,
            "length_aa": len(seq_body),
            "has_met_start": seq_body.startswith("M"),
            "has_internal_stop": "*" in seq_body,
            "lc_fraction": lc_fraction(seq_body),
        })

    df = pd.DataFrame(records)
    df = df.merge(evo2_rows[["gene_id", "rescue_class"]], on="gene_id", how="left")
    df.to_csv(OUT, sep="\t", index=False)
    print(f"Saved: {OUT}")

    # ── 3. Summary stats for paper ────────────────────────────────────────
    n = len(df)
    lens = df["length_aa"].values
    print("\n=== D1 Summary — Evo2-only catalog additions (N={:,}) ===".format(n))
    print(f"Length distribution:")
    for pct in [5, 25, 50, 75, 95]:
        print(f"  p{pct}: {np.percentile(lens, pct):.0f} aa")
    print(f"  max: {lens.max()} aa")
    print(f"\nCanonical start (Met): {df['has_met_start'].sum():,}/{n} ({100*df['has_met_start'].mean():.1f}%)")
    print(f"Premature stop: {df['has_internal_stop'].sum():,}/{n} ({100*df['has_internal_stop'].mean():.1f}%)")
    print(f"\nLength thresholds:")
    for thresh in [50, 100, 200]:
        above = (lens >= thresh).sum()
        print(f"  >= {thresh} aa: {above:,}/{n} ({100*above/n:.1f}%)")
    print(f"\nLow-complexity (lc_fraction):")
    print(f"  Mean: {df['lc_fraction'].mean():.3f}")
    print(f"  Fraction with lc > 0.5: {(df['lc_fraction'] > 0.5).sum():,}/{n} ({100*(df['lc_fraction']>0.5).mean():.1f}%)")
    print(f"\nBy rescue class:")
    for cls, grp in df.groupby("rescue_class"):
        g_lens = grp["length_aa"].values
        print(f"  {cls} (N={len(grp):,}): median={np.median(g_lens):.0f}, p95={np.percentile(g_lens,95):.0f}")


if __name__ == "__main__":
    main()
