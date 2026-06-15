#!/bin/bash
#
# A1 calibration — ColabFold structure prediction array.
#
# Prerequisites:
#   python3 SCRIPTS/analysis/a1_prepare_inputs.py   (builds batches)
#
# Submit:
#   N=$(ls /dartfs-hpc/scratch/f007z2t/lamprey_annotation/a1_calibration/inputs/batch_*.fasta | wc -l)
#   sbatch --array=1-${N} SCRIPTS/launchers/submit_a1_colabfold.sh
#
#SBATCH --job-name=a1_colabfold
#SBATCH --account=free
#SBATCH --partition=gpu_preempt
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/a1_calibration/logs/cf_%A_%a.out
#SBATCH --error=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/a1_calibration/logs/cf_%A_%a.err

set -euo pipefail

A1_ROOT="/dartfs-hpc/scratch/f007z2t/lamprey_annotation/a1_calibration"
CF_ROOT="/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/chemokine_discovery/localcolabfold/localcolabfold"
CF_BIN="${CF_ROOT}/colabfold-conda/bin/colabfold_batch"

BATCH_FASTA="${A1_ROOT}/inputs/batch_$(printf '%04d' ${SLURM_ARRAY_TASK_ID}).fasta"
CF_OUT="${A1_ROOT}/colabfold_outputs/batch_$(printf '%04d' ${SLURM_ARRAY_TASK_ID})"
LOGS="${A1_ROOT}/logs"

mkdir -p "${CF_OUT}" "${LOGS}"

echo "============================================"
echo "A1 ColabFold — task ${SLURM_ARRAY_TASK_ID}"
echo "Started: $(date)"
echo "============================================"

if [ ! -f "${BATCH_FASTA}" ]; then
    echo "ERROR: batch FASTA not found: ${BATCH_FASTA}" >&2
    exit 1
fi

N_SEQS=$(grep -c '^>' "${BATCH_FASTA}")
echo "Sequences in batch: ${N_SEQS}"

# Resume: skip sequences that already have a rank-001 PDB output
# ColabFold handles this natively — it writes a log and skips existing results
# if the output dir already has the files.

export PATH="${CF_ROOT}/colabfold-conda/bin:${PATH}"
export LD_LIBRARY_PATH="${CF_ROOT}/colabfold-conda/lib:${LD_LIBRARY_PATH:-}"
export LD_PRELOAD="${CF_ROOT}/colabfold-conda/lib/libstdc++.so.6"

if [ ! -x "${CF_BIN}" ]; then
    echo "ERROR: colabfold_batch not found at ${CF_BIN}" >&2
    exit 1
fi

echo "Running ColabFold (single-sequence, 1 recycle, 1 model)..."
"${CF_BIN}" \
    "${BATCH_FASTA}" \
    "${CF_OUT}" \
    --msa-mode single_sequence \
    --num-recycle 1 \
    --num-models 1 \
    --num-seeds 1 \
    --model-type alphafold2_ptm

echo "============================================"
echo "A1 ColabFold task ${SLURM_ARRAY_TASK_ID} done"
echo "Output: ${CF_OUT}"
echo "Finished: $(date)"
echo "============================================"
