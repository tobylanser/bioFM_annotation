#!/usr/bin/env python3
"""
A1 calibration — prepare inputs for ColabFold structure prediction.

Builds three groups:
  rescue:      6,639 non-hub ≥100 aa Evo2 rescue loci (the test set)
               Filter chain: 20,434 rescue → ≥100 aa → 7,033 (S-bin boundary population)
               → exclude is_hub==True (394 loci) → 6,639.
               Hub loci excluded because hubness inflates S scores by construction.
               S-bin boundaries remain pre-registered from 7,033.
  shuffled:    N_CTRL shuffled versions of rescue sequences (negative control)
  diamond_pos: N_CTRL RefSeq Baseline loci, pident ≤ PIDENT_CEILING%, length ≥ 100 (positive ceiling)

Outputs (all under OUT_ROOT):
  manifests/rescue_manifest.tsv      — gene_id, group, s_score, length_aa
  manifests/diamond_manifest.tsv
  manifests/shuffled_manifest.tsv
  manifests/batch_index.tsv          — batch_id, gene_id, group (one row per locus)
  inputs/batch_{NNN}.fasta           — FASTA for each SBATCH array task
  sequences/rescue.fasta
  sequences/diamond_pos.fasta
  sequences/shuffled.fasta

Usage:
  python3 a1_prepare_inputs.py [--out-root DIR] [--n-ctrl INT] [--batch-size INT] [--seed INT]
"""

import argparse
import random
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq

# ── Constants matching a1_verdict.py ─────────────────────────────────────────
PIDENT_CEILING = 42.2   # bottom quartile of confirmed pident distribution
N_CTRL_DEFAULT = 500    # per control group
BATCH_SIZE_DEFAULT = 50
SEED_DEFAULT = 42

# ── Data paths ────────────────────────────────────────────────────────────────
RBH_TABLE  = Path("/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/RESULTS/tables/rescue_rbh_check.tsv")
ORF_TABLE  = Path("/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/RESULTS/tables/evo2_orf_quality_metrics.tsv")
CLASS_TABLE = Path("/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/RESULTS/tables/full_rescue_space_classification.csv")
EVO2_FASTA  = Path("/dartfs-hpc/scratch/f007z2t/lamprey_annotation/functional_annotation/evo2_refresh_refseq_20260323/evo2_novel_proteins.fa")
REFSEQ_FASTA = Path("/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/refseq/GCF_048934315.1_RS_2025_08/refseq_proteins.fa")


def load_rescue_set(rng):
    """Return DataFrame of 6,639 non-hub ≥100 aa Evo2 rescue loci."""
    rbh = pd.read_csv(RBH_TABLE, sep="\t")
    orf = pd.read_csv(ORF_TABLE, sep="\t")
    merged = rbh.merge(orf[["gene_id", "length_aa"]], on="gene_id", how="inner")
    rescue = merged[(merged["is_hub"] == False) & (merged["length_aa"] >= 100)].copy()
    print(f"  rescue: {len(rescue)} loci (non-hub, ≥100 aa)")
    return rescue[["gene_id", "emb_human_score", "length_aa"]].rename(columns={"emb_human_score": "s_score"})


def load_diamond_pool():
    """Return DataFrame of RefSeq Baseline candidates at bottom pident."""
    cls = pd.read_csv(CLASS_TABLE)
    pool = cls[
        (cls["rescue_class"] == "Alignment-supported") &
        (cls["annotation_source"] == "Baseline") &
        (cls["length"] >= 100) &
        (cls["pident"].notna()) &
        (cls["pident"] <= PIDENT_CEILING)
    ].copy()
    print(f"  diamond_pos pool: {len(pool)} candidates (Baseline, pident≤{PIDENT_CEILING}%, length≥100)")
    return pool[["gene_id", "pident", "length"]].rename(columns={"length": "length_aa"})


def fasta_index(fasta_path: Path) -> dict:
    print(f"  Indexing {fasta_path.name} ...")
    return SeqIO.to_dict(SeqIO.parse(fasta_path, "fasta"))


def shuffle_seq(seq_str: str, rng) -> str:
    chars = list(seq_str)
    rng.shuffle(chars)
    return "".join(chars)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-root", default="/dartfs-hpc/scratch/f007z2t/lamprey_annotation/a1_calibration")
    ap.add_argument("--n-ctrl", type=int, default=N_CTRL_DEFAULT)
    ap.add_argument("--batch-size", type=int, default=BATCH_SIZE_DEFAULT)
    ap.add_argument("--seed", type=int, default=SEED_DEFAULT)
    args = ap.parse_args()

    out_root   = Path(args.out_root)
    manifests  = out_root / "manifests"
    inputs_dir = out_root / "inputs"
    seqs_dir   = out_root / "sequences"
    for d in (manifests, inputs_dir, seqs_dir):
        d.mkdir(parents=True, exist_ok=True)

    rng = random.Random(args.seed)
    rng_np = np.random.default_rng(args.seed)

    print("\n=== Loading tables ===")
    rescue_df    = load_rescue_set(rng)
    diamond_pool = load_diamond_pool()

    print("\n=== Indexing FASTAs ===")
    evo2_idx   = fasta_index(EVO2_FASTA)
    refseq_idx = fasta_index(REFSEQ_FASTA)

    # ── Build rescue set ─────────────────────────────────────────────────────
    print("\n=== Building rescue sequences ===")
    rescue_records = []
    rescue_rows    = []
    missing = 0
    for _, row in rescue_df.iterrows():
        gid = row["gene_id"]
        if gid not in evo2_idx:
            missing += 1
            continue
        rec = evo2_idx[gid]
        rescue_records.append(SeqRecord(Seq(str(rec.seq)), id=gid, description=""))
        rescue_rows.append({"gene_id": gid, "group": "rescue",
                            "s_score": row["s_score"], "length_aa": row["length_aa"]})
    if missing:
        print(f"  WARNING: {missing} rescue gene_ids not found in Evo2 FASTA (skipped)")
    print(f"  rescue sequences: {len(rescue_records)}")
    SeqIO.write(rescue_records, seqs_dir / "rescue.fasta", "fasta")

    # ── Build shuffled set ───────────────────────────────────────────────────
    print(f"\n=== Building shuffled sequences (n={args.n_ctrl}) ===")
    shuffle_source = [r for r in rescue_rows]
    rng.shuffle(shuffle_source)
    shuffle_source = shuffle_source[: args.n_ctrl]
    shuffled_records = []
    shuffled_rows    = []
    for row in shuffle_source:
        gid   = row["gene_id"]
        rec   = evo2_idx[gid]
        shuf  = shuffle_seq(str(rec.seq), rng)
        new_id = f"{gid}_shuffled"
        shuffled_records.append(SeqRecord(Seq(shuf), id=new_id, description=""))
        shuffled_rows.append({"gene_id": new_id, "group": "shuffled",
                              "s_score": float("nan"), "length_aa": len(shuf)})
    print(f"  shuffled sequences: {len(shuffled_records)}")
    SeqIO.write(shuffled_records, seqs_dir / "shuffled.fasta", "fasta")

    # ── Build diamond_pos set (length-stratified to match rescue) ─────────────
    print(f"\n=== Building diamond_pos sequences (n={args.n_ctrl}, length-stratified) ===")
    rescue_lengths = np.array([r["length_aa"] for r in rescue_rows])
    q25, q50, q75  = (np.percentile(rescue_lengths, p) for p in (25, 50, 75))
    length_bins    = [(100, q25), (q25, q50), (q50, q75), (q75, rescue_lengths.max() * 10)]
    per_stratum    = args.n_ctrl // len(length_bins)  # 125 each for n_ctrl=500
    strata_samples = []
    for lo, hi in length_bins:
        stratum = diamond_pool[(diamond_pool["length_aa"] >= lo) & (diamond_pool["length_aa"] < hi)]
        n_take  = min(per_stratum, len(stratum))
        idxs    = rng_np.choice(len(stratum), size=n_take, replace=False)
        strata_samples.append(stratum.iloc[idxs])
        print(f"  stratum [{lo:.0f}–{hi:.0f} aa): pool={len(stratum)}, sampled={n_take}")
    diamond_sample = pd.concat(strata_samples, ignore_index=True)
    print(f"  diamond_pos total sampled: {len(diamond_sample)}")
    diamond_records = []
    diamond_rows    = []
    missing_d = 0
    for _, row in diamond_sample.iterrows():
        gid = row["gene_id"]
        # RefSeq FASTA header format: >{accession}.X description
        # gene_id in CLASS_TABLE may lack the version suffix
        rec = refseq_idx.get(gid)
        if rec is None:
            # try with .1 suffix
            rec = refseq_idx.get(gid + ".1")
        if rec is None:
            # try matching by prefix (handles version number variation)
            matches = [k for k in refseq_idx if k.startswith(gid.split(".")[0])]
            rec = refseq_idx.get(matches[0]) if matches else None
        if rec is None:
            missing_d += 1
            continue
        diamond_records.append(SeqRecord(Seq(str(rec.seq)), id=rec.id, description=""))
        diamond_rows.append({"gene_id": rec.id, "group": "diamond_pos",
                             "s_score": float("nan"), "length_aa": len(rec.seq)})
    if missing_d:
        print(f"  WARNING: {missing_d} diamond gene_ids not found in RefSeq FASTA (skipped)")
    print(f"  diamond_pos sequences: {len(diamond_records)}")
    SeqIO.write(diamond_records, seqs_dir / "diamond_pos.fasta", "fasta")

    # ── Write manifests ───────────────────────────────────────────────────────
    rescue_mf  = pd.DataFrame(rescue_rows)
    shuffled_mf = pd.DataFrame(shuffled_rows)
    diamond_mf  = pd.DataFrame(diamond_rows)
    rescue_mf.to_csv(manifests / "rescue_manifest.tsv", sep="\t", index=False)
    shuffled_mf.to_csv(manifests / "shuffled_manifest.tsv", sep="\t", index=False)
    diamond_mf.to_csv(manifests / "diamond_manifest.tsv", sep="\t", index=False)

    # ── Build batch index ─────────────────────────────────────────────────────
    print("\n=== Batching for SBATCH array ===")
    all_rows = (
        [{"gene_id": r["gene_id"], "group": "rescue",      "fasta": str(seqs_dir / "rescue.fasta")}    for r in rescue_rows] +
        [{"gene_id": r["gene_id"], "group": "shuffled",    "fasta": str(seqs_dir / "shuffled.fasta")}  for r in shuffled_rows] +
        [{"gene_id": r["gene_id"], "group": "diamond_pos", "fasta": str(seqs_dir / "diamond_pos.fasta")} for r in diamond_rows]
    )
    batch_rows = []
    batch_size = args.batch_size
    for batch_id, start in enumerate(range(0, len(all_rows), batch_size), start=1):
        chunk = all_rows[start: start + batch_size]
        # collect records for this batch
        batch_records = []
        for entry in chunk:
            src_fasta = entry["fasta"]
            gid = entry["gene_id"]
            # load from the already-written per-group FASTAs
            pass
        batch_rows.extend([{"batch_id": batch_id, "gene_id": r["gene_id"], "group": r["group"]} for r in chunk])

    # Write per-batch FASTAs
    # Build a combined lookup from all three written FASTAs
    all_seqs = {}
    for fa in (seqs_dir / "rescue.fasta", seqs_dir / "shuffled.fasta", seqs_dir / "diamond_pos.fasta"):
        all_seqs.update(SeqIO.to_dict(SeqIO.parse(fa, "fasta")))

    n_batches = 0
    for batch_id, start in enumerate(range(0, len(all_rows), batch_size), start=1):
        chunk = all_rows[start: start + batch_size]
        records = [all_seqs[r["gene_id"]] for r in chunk if r["gene_id"] in all_seqs]
        out_fa = inputs_dir / f"batch_{batch_id:04d}.fasta"
        SeqIO.write(records, out_fa, "fasta")
        n_batches = batch_id

    batch_index = pd.DataFrame(batch_rows)
    batch_index.to_csv(manifests / "batch_index.tsv", sep="\t", index=False)

    print(f"  Total loci: {len(all_rows)}")
    print(f"  Batches: {n_batches} (batch size={batch_size})")

    # ── pLDDT/length histogram check reminder ─────────────────────────────────
    rescue_lengths = np.array([r["length_aa"] for r in rescue_rows])
    diamond_lengths = np.array([r["length_aa"] for r in diamond_rows])
    print("\n=== Length distribution check (rescue vs diamond_pos) ===")
    for label, arr in [("rescue", rescue_lengths), ("diamond_pos", diamond_lengths)]:
        print(f"  {label}: n={len(arr)} median={np.median(arr):.0f} "
              f"p25={np.percentile(arr,25):.0f} p75={np.percentile(arr,75):.0f} "
              f"max={arr.max():.0f}")
    print("  NOTE: verify pLDDT histogram overlap AFTER ColabFold completes.")
    print("  If diamond_pos lengths are systematically longer than rescue, resample to match.")

    print(f"\n=== Done ===")
    print(f"  Output root: {out_root}")
    print(f"  Submit with: sbatch --array=1-{n_batches} SCRIPTS/launchers/submit_a1_colabfold.sh")


if __name__ == "__main__":
    main()
