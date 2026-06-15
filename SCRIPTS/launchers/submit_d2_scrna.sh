#!/bin/bash
#
# D2 — scRNA three-arm ablation launcher.
#
# Runs d2_scrna_ablation.py under the project venv (Python + scanpy/harmonypy).
# Three arms: refseq_only, refseq_evo2_floored (>=100 aa), refseq_evo2_full.
# Each arm re-runs HVG->PCA->Harmony->Leiden; results written to d2_ablation/.
#
# Submit:
#   sbatch SCRIPTS/launchers/submit_d2_scrna.sh
#
#SBATCH --job-name=d2_scrna
#SBATCH --account=free
#SBATCH --partition=standard
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --output=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/jackhmmer_b2/logs/d2_scrna_%j.out
#SBATCH --error=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/jackhmmer_b2/logs/d2_scrna_%j.err

set -euo pipefail

VENV=/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/.venv_scrna
SCRIPT=/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/SCRIPTS/analysis/d2_scrna_ablation.py
LOGDIR=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/jackhmmer_b2/logs

mkdir -p "${LOGDIR}"

echo "=== D2 scRNA ablation started: $(date) ==="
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

echo "=== D2 done: $(date) ==="
