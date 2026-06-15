#!/bin/bash
#
# D2 subset re-run — four-arm ablation on the 2,377-cell curated subset h5ad.
#
# Tests the paper's 9 vs 7 headline (leiden_refseq_subset=9 vs leiden=7) under
# a single controlled pipeline at matched resolution sweep [0.5, 0.7, 0.8, 0.9, 1.0, 1.2].
# Decision: read consolidation only at matched r; compare against permuted-null arm.
#
# Submit:
#   sbatch SCRIPTS/launchers/submit_d2_subset.sh
#
#SBATCH --job-name=d2_subset
#SBATCH --account=free
#SBATCH --partition=standard
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/jackhmmer_b2/logs/d2_subset_%j.out
#SBATCH --error=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/jackhmmer_b2/logs/d2_subset_%j.err

set -euo pipefail

VENV=/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/.venv_scrna
SCRIPT=/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/SCRIPTS/analysis/d2_scrna_ablation_subset.py
LOGDIR=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/jackhmmer_b2/logs

mkdir -p "${LOGDIR}"

echo "=== D2 subset ablation started: $(date) ==="
echo "Script: ${SCRIPT}"
echo "Threads: ${SLURM_CPUS_PER_TASK}"

if [ ! -x "${VENV}/bin/python3" ]; then
    echo "ERROR: venv not found at ${VENV}" >&2
    exit 1
fi

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK}"

"${VENV}/bin/python3" "${SCRIPT}"

echo "=== D2 subset done: $(date) ==="
