#!/bin/bash
#SBATCH --job-name=a5_rbh_check
#SBATCH --output=/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/SCRIPTS/logs/a5_rbh_check_%j.log
#SBATCH --error=/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/SCRIPTS/logs/a5_rbh_check_%j.err
#SBATCH --time=01:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=4
#SBATCH --partition=standard

set -euo pipefail

PROJECT_HOME=/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation
LOG_DIR="${PROJECT_HOME}/SCRIPTS/logs"
mkdir -p "${LOG_DIR}"

echo "Job ${SLURM_JOB_ID} starting on $(hostname) at $(date)"
echo "A5: Reciprocal best hit in ESM-2 embedding space"

source /optnfs/common/miniconda3/etc/profile.d/conda.sh
conda activate esm2_env

env PYTHONNOUSERSITE=1 python3 \
    "${PROJECT_HOME}/SCRIPTS/analysis/a5_rescue_rbh_check.py"

echo "Done at $(date)"
