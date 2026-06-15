#!/bin/bash
#
# B2 — Full-scale jackhmmer sweep (7,033 Evo2 + 4,363 RefSeq dark) vs human proteome.
#
# Prerequisites:
#   python3 SCRIPTS/analysis/b2_prepare_inputs.py   (builds batch FASTAs)
#
# Submit:
#   N=$(ls /dartfs-hpc/scratch/f007z2t/lamprey_annotation/jackhmmer_b2/batches/b2_*.fasta | wc -l)
#   sbatch --array=1-${N} SCRIPTS/launchers/submit_b2_jackhmmer.sh
#
# Stratification note: aggregate recall is inflated by TE loci (RT/INT/GAG folds hit
# trivially). Submit submit_b2_tesorter.sh to extend TEsorter coverage to hubs + RefSeq
# dark; b2_collate_jackhmmer.py merges TE status for stratified reporting.
#
#SBATCH --job-name=b2_jackhmmer
#SBATCH --account=free
#SBATCH --partition=standard
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/jackhmmer_b2/logs/%A_%a.out
#SBATCH --error=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/jackhmmer_b2/logs/%A_%a.err

set -euo pipefail

JACKHMMER=/dartfs-hpc/admin/opt/common/bioinformatics/hmmer/3.4/bin/jackhmmer
PYTHON_BIN="${PYTHON_BIN:-/optnfs/common/miniconda3/bin/python3}"
# Multi-species DB: jackhmmer builds its profile against human+zebrafish+elephant_shark+octopus
# (~250k sequences) for sensitivity, then b2_collate_jackhmmer.py scores recall as
# human-only hits (_HUMAN accessions). Searching human-only would make jackhmmer ≈ DIAMOND
# for divergent queries; multi-species profile building is what grants extra sensitivity.
DB=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/jackhmmer_b2/b2_jackhmmer_db.fasta
B2_ROOT=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/jackhmmer_b2
BATCH_FASTA="${B2_ROOT}/batches/b2_$(printf '%04d' ${SLURM_ARRAY_TASK_ID}).fasta"
RESULTS_DIR="${B2_ROOT}/results"
LOGS="${B2_ROOT}/logs"

mkdir -p "${RESULTS_DIR}" "${LOGS}"
cd "${B2_ROOT}"

echo "============================================"
echo "B2 jackhmmer — batch ${SLURM_ARRAY_TASK_ID}"
echo "Started: $(date)"
echo "============================================"
echo "Python: ${PYTHON_BIN}"

if [ ! -f "${BATCH_FASTA}" ]; then
    echo "ERROR: batch FASTA not found: ${BATCH_FASTA}" >&2
    exit 1
fi

N_SEQS=$(grep -c '^>' "${BATCH_FASTA}")
echo "Sequences in batch: ${N_SEQS}"

# Run jackhmmer on each sequence in the batch
# Variables are injected into the heredoc via unquoted <<PY
"${PYTHON_BIN}" - <<PY
import subprocess, os, tempfile, sys
from pathlib import Path
from Bio import SeqIO

jackhmmer   = "${JACKHMMER}"
db          = "${DB}"
batch_fasta = Path("${BATCH_FASTA}")
results_dir = Path("${RESULTS_DIR}")
cpus        = "${SLURM_CPUS_PER_TASK}"

records = list(SeqIO.parse(batch_fasta, "fasta"))
print(f"  Processing {len(records)} sequences", flush=True)

n_done = n_skip = n_fail = 0
for rec in records:
    gid      = rec.id
    out_file = results_dir / f"{gid}.tblout"

    if out_file.exists() and out_file.stat().st_size > 0:
        print(f"  SKIP (exists): {gid}", flush=True)
        n_skip += 1
        continue

    with tempfile.NamedTemporaryFile(suffix=".fasta", delete=False, mode="w") as tf:
        tf.write(f">{rec.id}\n{str(rec.seq)}\n")
        tmp_fa = tf.name

    try:
        cmd = [jackhmmer,
               "--cpu", cpus,
               "-N", "3",
               "--tblout", str(out_file),
               "--noali",
               "-E", "0.01",
               tmp_fa, db]
        result = subprocess.run(
            cmd, capture_output=True, text=True, timeout=1800
        )
        if result.returncode != 0:
            print(f"  FAILED {gid}: {result.stderr[:200]}", file=sys.stderr, flush=True)
            n_fail += 1
        else:
            nhits = sum(1 for ln in open(out_file) if not ln.startswith("#"))
            print(f"  DONE {gid} nhits={nhits}", flush=True)
            n_done += 1
    finally:
        os.unlink(tmp_fa)

print(f"\nBatch summary: done={n_done} skip={n_skip} fail={n_fail}", flush=True)
PY

echo "============================================"
echo "Batch ${SLURM_ARRAY_TASK_ID} done: $(date)"
echo "============================================"
