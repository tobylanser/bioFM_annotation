#!/bin/bash
#SBATCH --job-name=evo2_consensus_faiss
#SBATCH --account=free
#SBATCH --partition=standard
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=6:00:00
#SBATCH --output=/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/SCRIPTS/logs/evo2_consensus_faiss_%j.log

set -euo pipefail

if [[ -n "${PROJECT_HOME:-}" && -f "${PROJECT_HOME}/SCRIPTS/configs/lamprey_paths.sh" ]]; then
  source "${PROJECT_HOME}/SCRIPTS/configs/lamprey_paths.sh"
elif [[ -n "${SLURM_SUBMIT_DIR:-}" && -f "${SLURM_SUBMIT_DIR}/SCRIPTS/configs/lamprey_paths.sh" ]]; then
  source "${SLURM_SUBMIT_DIR}/SCRIPTS/configs/lamprey_paths.sh"
else
  source /dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/SCRIPTS/configs/lamprey_paths.sh
fi

# Activate conda env with faiss
if [ -f "$HOME/.conda/etc/profile.d/conda.sh" ]; then
  source "$HOME/.conda/etc/profile.d/conda.sh"
elif [ -f "$HOME/miniconda3/etc/profile.d/conda.sh" ]; then
  source "$HOME/miniconda3/etc/profile.d/conda.sh"
elif [ -f "$HOME/anaconda3/etc/profile.d/conda.sh" ]; then
  source "$HOME/anaconda3/etc/profile.d/conda.sh"
elif [ -f "${MINICONDA_PROFILE}" ]; then
  source "${MINICONDA_PROFILE}"
else
  echo "conda.sh not found" >&2
  exit 1
fi

conda activate esm2_env

# Default to the frozen RefSeq baseline embeddings; legacy HUMAN_EMB can still
# be overridden explicitly if a one-off comparison needs it.
export HUMAN_EMB="${HUMAN_EMB:-${PROJECT_SCRATCH}/esm2_results/refseq_baseline_embeddings.pt}"

python "${PROJECT_HOME}/SCRIPTS/07_analysis_figures/regenerate_evo2_consensus.py"
