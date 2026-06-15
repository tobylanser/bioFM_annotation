#!/usr/bin/env python3
"""
Prepare protein sequences for the alignment-dark Foldseek catalog run.

Reads the 50-locus jackhmmer dark sample, extracts their sequences from
evo2_novel_proteins.fa, filters to >=50 aa, and writes:
  - One FASTA per locus to OUTDIR/inputs/  (for SLURM array)
  - A manifest TSV: task_id, gene_id, final_name, esm2_score, length

Usage:
  python prep_alignment_dark_foldseek_seqs.py

Outputs:
  /dartfs-hpc/scratch/f007z2t/lamprey_annotation/alignment_dark_foldseek/inputs/
  /dartfs-hpc/scratch/f007z2t/lamprey_annotation/alignment_dark_foldseek/manifest.tsv
"""
from pathlib import Path
import pandas as pd, sys

SAMPLE_IDS  = Path("/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/RESULTS/tables/jackhmmer_dark_sample_ids.csv")
JACK_SUMM   = Path("/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/RESULTS/tables/jackhmmer_dark_sample_summary.tsv")
EVO2_FA     = Path("/dartfs-hpc/scratch/f007z2t/lamprey_annotation/functional_annotation/evo2_refresh_refseq_20260323/evo2_novel_proteins.fa")
OUTROOT     = Path("/dartfs-hpc/scratch/f007z2t/lamprey_annotation/alignment_dark_foldseek")
INPUT_DIR   = OUTROOT / "inputs"
MANIFEST    = OUTROOT / "manifest.tsv"
MIN_LEN     = 50
MAX_LEN     = 1022  # ESM-2 effective limit; ColabFold handles longer but slowly

INPUT_DIR.mkdir(parents=True, exist_ok=True)

# ── Load sample IDs and jackhmmer outcome ────────────────────────────────────
ids_df  = pd.read_csv(SAMPLE_IDS)
jack_df = pd.read_csv(JACK_SUMM, sep="\t")
meta = ids_df.merge(jack_df[["gene_id", "esm2_score", "jackhmmer_status", "final_name"]], on="gene_id", how="left")
print(f"Loaded {len(meta)} dark sample loci")

gene_ids = set(meta["gene_id"].tolist())

# ── Extract sequences from evo2_novel_proteins.fa ────────────────────────────
print(f"Scanning {EVO2_FA} ...")
seqs = {}
current_id, current_seq = None, []
with open(EVO2_FA) as fh:
    for line in fh:
        line = line.rstrip("\n")
        if line.startswith(">"):
            if current_id and current_id in gene_ids:
                seqs[current_id] = "".join(current_seq)
            current_id = line[1:].split()[0]
            current_seq = []
        else:
            current_seq.append(line.strip())
    if current_id and current_id in gene_ids:
        seqs[current_id] = "".join(current_seq)

print(f"Extracted {len(seqs)}/{len(gene_ids)} sequences")

# ── Filter by length ─────────────────────────────────────────────────────────
rows = []
for _, r in meta.iterrows():
    gene_id = r["gene_id"]
    seq = seqs.get(gene_id, "")
    l = len(seq)
    if l < MIN_LEN:
        print(f"  SKIP {gene_id}: len={l} < {MIN_LEN}")
        continue
    if l > MAX_LEN:
        print(f"  TRUNCATING {gene_id}: len={l} -> {MAX_LEN} aa (ColabFold limit)")
        seq = seq[:MAX_LEN]
    rows.append({
        "gene_id":       gene_id,
        "final_name":    r.get("final_name", ""),
        "esm2_score":    r.get("esm2_score", ""),
        "jackhmmer_status": r.get("jackhmmer_status", ""),
        "seq_length":    l,
        "seq":           seq,
    })

print(f"Passing filter (>= {MIN_LEN} aa): {len(rows)}")

# ── Write per-locus FASTA and manifest ───────────────────────────────────────
manifest_rows = []
for task_id, row in enumerate(rows, start=1):
    gene_id  = row["gene_id"]
    safe_id  = gene_id.replace("/", "_")
    out_fa   = INPUT_DIR / f"task_{task_id:03d}__{safe_id}.fasta"
    with open(out_fa, "w") as f:
        f.write(f">{gene_id}\n{row['seq']}\n")
    manifest_rows.append({
        "task_id":          task_id,
        "gene_id":          gene_id,
        "safe_id":          safe_id,
        "final_name":       row["final_name"],
        "esm2_score":       row["esm2_score"],
        "jackhmmer_status": row["jackhmmer_status"],
        "seq_length":       row["seq_length"],
        "fasta_path":       str(out_fa),
    })

manifest_df = pd.DataFrame(manifest_rows)
manifest_df.to_csv(MANIFEST, sep="\t", index=False)
print(f"Manifest written: {MANIFEST}")
print(f"Total SLURM array tasks: 1-{len(manifest_rows)}")
print("\nLength distribution:")
lens = manifest_df["seq_length"].tolist()
for lo, hi in [(50,100),(100,200),(200,300),(300,500),(500,1022)]:
    n = sum(1 for l in lens if lo <= l < hi)
    if n: print(f"  {lo}-{hi} aa: {n}")
