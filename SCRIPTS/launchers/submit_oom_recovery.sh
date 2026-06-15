#!/bin/bash
#
# A1 calibration — OOM recovery on H200.
#
# Re-folds sequences that OOM'd on L40S during the main array (8804898).
# Targets H200 (141 GB VRAM) and uses trunk chunk_size=64 for further
# memory reduction. Outputs land in esmfold_outputs/ alongside main results.
#
# Submit:
#   N=$(ls /dartfs-hpc/scratch/f007z2t/lamprey_annotation/a1_calibration/oom_recovery/inputs/oom_batch_*.fasta | wc -l)
#   sbatch --array=1-${N} SCRIPTS/launchers/submit_oom_recovery.sh
#
# OOM loci are length-correlated with S score (longer → higher S), so they
# concentrate in Q3/Q4. Recovering them keeps f_top unbiased.
#
#SBATCH --job-name=a1_oom_h200
#SBATCH --account=free
#SBATCH --partition=gpu_preempt
#SBATCH --gres=gpu:h200:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=80G
#SBATCH --time=02:00:00
#SBATCH --output=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/a1_calibration/logs/oom_%A_%a.out
#SBATCH --error=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/a1_calibration/logs/oom_%A_%a.err

set -euo pipefail

A1_ROOT="/dartfs-hpc/scratch/f007z2t/lamprey_annotation/a1_calibration"
ENV_PYTHON="/dartfs-hpc/rc/lab/F/FrostH/f007z2t/conda_envs/esm2_env/bin/python3"
WORKER="/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/SCRIPTS/analysis/run_a1_esmfold.py"

BATCH_FASTA="${A1_ROOT}/oom_recovery/inputs/oom_batch_$(printf '%03d' ${SLURM_ARRAY_TASK_ID}).fasta"
# Output goes to the SAME esmfold_outputs/ tree — collate script finds them automatically
ESM_OUT="${A1_ROOT}/esmfold_outputs/oom_recovery_$(printf '%03d' ${SLURM_ARRAY_TASK_ID})"

mkdir -p "${ESM_OUT}"

echo "============================================"
echo "A1 OOM recovery (H200) — task ${SLURM_ARRAY_TASK_ID}"
echo "Started: $(date)"
echo "GPU: $(nvidia-smi --query-gpu=name,memory.total --format=csv,noheader 2>/dev/null || echo unknown)"
echo "============================================"

if [ ! -f "${BATCH_FASTA}" ]; then
    echo "ERROR: OOM batch FASTA not found: ${BATCH_FASTA}" >&2
    exit 1
fi

N_SEQS=$(grep -c '^>' "${BATCH_FASTA}")
echo "Sequences in batch: ${N_SEQS}"

export PYTHONNOUSERSITE=1
export HF_HOME="${A1_ROOT}/../../hf_cache"
export HF_HOME="/dartfs-hpc/scratch/f007z2t/lamprey_annotation/hf_cache"
export TOKENIZERS_PARALLELISM=false

"${ENV_PYTHON}" "${WORKER}" \
    --fasta    "${BATCH_FASTA}" \
    --out-dir  "${ESM_OUT}" \
    --chunk-size 64

echo "============================================"
echo "A1 OOM recovery task ${SLURM_ARRAY_TASK_ID} done"
echo "Output: ${ESM_OUT}"
echo "Finished: $(date)"
echo "============================================"
