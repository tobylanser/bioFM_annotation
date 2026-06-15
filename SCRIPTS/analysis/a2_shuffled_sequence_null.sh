#!/bin/bash
#SBATCH --job-name=a2_shuffled_null
#SBATCH --output=/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/SCRIPTS/logs/a2_shuffled_null_%j.log
#SBATCH --error=/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/SCRIPTS/logs/a2_shuffled_null_%j.err
#SBATCH --time=02:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=4
#SBATCH --partition=gpu_preempt
#SBATCH --gres=gpu:v100:1

set -euo pipefail

PROJECT_HOME=/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation
LOG_DIR="${PROJECT_HOME}/SCRIPTS/logs"
mkdir -p "${LOG_DIR}"

echo "Job ${SLURM_JOB_ID} starting on $(hostname) at $(date)"
echo "A2: Shuffled-sequence null for ESM-2 cosine similarity validation"

source /optnfs/common/miniconda3/etc/profile.d/conda.sh
conda activate esm2_env

env PYTHONNOUSERSITE=1 python3 \
    "${PROJECT_HOME}/SCRIPTS/analysis/a2_shuffled_sequence_null.py" \
    --n-sample 500 \
    --n-shuffles 5 \
    --seed 42

echo "Done at $(date)"
