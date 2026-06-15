#!/bin/bash
#
# A1 calibration — ESMFold structure prediction array.
#
# Replaces submit_a1_colabfold.sh. Uses HuggingFace EsmForProteinFolding
# (facebook/esmfold_v1) which carries ESM-2 evolutionary context without an MSA,
# avoiding the MSA-depth confound that makes AF2-single-sequence uninformative.
#
# Prerequisites:
#   python3 SCRIPTS/analysis/a1_prepare_inputs.py   (inputs already built)
#   Model pre-downloaded to HF_CACHE (done on login node)
#
# Submit:
#   N=$(ls /dartfs-hpc/scratch/f007z2t/lamprey_annotation/a1_calibration/inputs/batch_*.fasta | wc -l)
#   sbatch --array=1-${N} SCRIPTS/launchers/submit_a1_esmfold.sh
#
#SBATCH --job-name=a1_esmfold
#SBATCH --account=free
#SBATCH --partition=gpu_preempt
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/a1_calibration/logs/esm_%A_%a.out
#SBATCH --error=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/a1_calibration/logs/esm_%A_%a.err

set -euo pipefail

A1_ROOT="/dartfs-hpc/scratch/f007z2t/lamprey_annotation/a1_calibration"
ENV_PYTHON="/dartfs-hpc/rc/lab/F/FrostH/f007z2t/conda_envs/esm2_env/bin/python3"
WORKER="/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/SCRIPTS/analysis/run_a1_esmfold.py"

BATCH_FASTA="${A1_ROOT}/inputs/batch_$(printf '%04d' ${SLURM_ARRAY_TASK_ID}).fasta"
ESM_OUT="${A1_ROOT}/esmfold_outputs/batch_$(printf '%04d' ${SLURM_ARRAY_TASK_ID})"
LOGS="${A1_ROOT}/logs"

mkdir -p "${ESM_OUT}" "${LOGS}"

echo "============================================"
echo "A1 ESMFold — task ${SLURM_ARRAY_TASK_ID}"
echo "Started: $(date)"
echo "GPU: $(nvidia-smi --query-gpu=name,memory.total --format=csv,noheader 2>/dev/null || echo unknown)"
echo "============================================"

if [ ! -f "${BATCH_FASTA}" ]; then
    echo "ERROR: batch FASTA not found: ${BATCH_FASTA}" >&2
    exit 1
fi

N_SEQS=$(grep -c '^>' "${BATCH_FASTA}")
echo "Sequences in batch: ${N_SEQS}"

# Suppress ~/.local/lib/python3.10 — use only the conda env's packages
export PYTHONNOUSERSITE=1
export HF_HOME="/dartfs-hpc/scratch/f007z2t/lamprey_annotation/hf_cache"
export TRANSFORMERS_CACHE="/dartfs-hpc/scratch/f007z2t/lamprey_annotation/hf_cache"
# Avoid tokenizer parallelism warnings
export TOKENIZERS_PARALLELISM=false

"${ENV_PYTHON}" "${WORKER}" \
    --fasta  "${BATCH_FASTA}" \
    --out-dir "${ESM_OUT}"

echo "============================================"
echo "A1 ESMFold task ${SLURM_ARRAY_TASK_ID} done"
echo "Output: ${ESM_OUT}"
echo "Finished: $(date)"
echo "============================================"
