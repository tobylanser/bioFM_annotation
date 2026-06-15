#!/bin/bash
#SBATCH --job-name=a3_confounder
#SBATCH --output=/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/SCRIPTS/logs/a3_confounder_%j.log
#SBATCH --error=/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/SCRIPTS/logs/a3_confounder_%j.err
#SBATCH --time=00:30:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=4
#SBATCH --partition=standard

set -euo pipefail

PROJECT_HOME=/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation
LOG_DIR="${PROJECT_HOME}/SCRIPTS/logs"
mkdir -p "${LOG_DIR}"

echo "Job ${SLURM_JOB_ID} starting on $(hostname) at $(date)"
echo "A3: Confounder regression for ESM-2 cosine similarity"

source /optnfs/common/miniconda3/etc/profile.d/conda.sh
conda activate esm2_env

env PYTHONNOUSERSITE=1 python3 \
    "${PROJECT_HOME}/SCRIPTS/analysis/a3_cosine_confounder_regression.py"

echo "Done at $(date)"
