#!/bin/bash
#SBATCH --job-name=braker_faiss
#SBATCH --output=braker_faiss_%j.log
#SBATCH --account=free
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=2:00:00

if [[ -n "${SLURM_SUBMIT_DIR:-}" ]]; then
    PROJECT_ROOT="${PROJECT_ROOT:-${SLURM_SUBMIT_DIR}}"
else
    PROJECT_ROOT="${PROJECT_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
fi
source "${PROJECT_ROOT}/SCRIPTS/configs/lamprey_paths.sh"

SEMANTIC_ENV="${SEMANTIC_ENV:-esm2_env}"

if [ -f "$HOME/.conda/etc/profile.d/conda.sh" ]; then
    source "$HOME/.conda/etc/profile.d/conda.sh"
elif [ -f "$HOME/miniconda3/etc/profile.d/conda.sh" ]; then
    source "$HOME/miniconda3/etc/profile.d/conda.sh"
elif [ -f "${MINICONDA_PROFILE}" ]; then
    source "${MINICONDA_PROFILE}"
else
    echo "conda.sh not found" >&2
    exit 1
fi

conda activate "${SEMANTIC_ENV}"

python "${PROJECT_HOME}/SCRIPTS/02_braker_pipeline/04_annotate_braker_orthology.py"
