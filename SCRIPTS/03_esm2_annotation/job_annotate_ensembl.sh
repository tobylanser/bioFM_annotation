#!/bin/bash
#SBATCH --job-name=anno_ensembl
#SBATCH --account=free
#SBATCH --partition=standard
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --output=%j_anno_ensembl.log

# ────────────────────────────────────────────────────────────────
# Step 106: Annotate Ensembl proteins via FAISS ortholog search
# Run AFTER step105 (ESM-2 embeddings) completes.
# ────────────────────────────────────────────────────────────────

echo "Started: $(date)"

if [[ -n "${SLURM_SUBMIT_DIR:-}" ]]; then
    PROJECT_ROOT="${PROJECT_ROOT:-${SLURM_SUBMIT_DIR}}"
else
    PROJECT_ROOT="${PROJECT_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
fi
source "${PROJECT_ROOT}/SCRIPTS/configs/lamprey_paths.sh"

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

conda activate esm2_env

python3 "${PROJECT_ROOT}/SCRIPTS/03_esm2_annotation/step106_annotate_ensembl_orthology.py"

EXIT_CODE=$?
echo "Finished: $(date)"
echo "Exit code: $EXIT_CODE"
exit $EXIT_CODE
