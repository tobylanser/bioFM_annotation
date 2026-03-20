#!/bin/bash
#SBATCH --job-name=regen_consensus
#SBATCH --output=/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/SCRIPTS/logs/regen_consensus_%j.log
#SBATCH --error=/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/SCRIPTS/logs/regen_consensus_%j.log
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=02:00:00

set -euo pipefail

if [[ -n "${PROJECT_HOME:-}" && -f "${PROJECT_HOME}/SCRIPTS/configs/lamprey_paths.sh" ]]; then
  source "${PROJECT_HOME}/SCRIPTS/configs/lamprey_paths.sh"
elif [[ -n "${SLURM_SUBMIT_DIR:-}" && -f "${SLURM_SUBMIT_DIR}/SCRIPTS/configs/lamprey_paths.sh" ]]; then
  source "${SLURM_SUBMIT_DIR}/SCRIPTS/configs/lamprey_paths.sh"
else
  source /dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/SCRIPTS/configs/lamprey_paths.sh
fi

echo "=== Regenerating Evo2 Consensus Annotation ==="
echo "Date: $(date)"
echo "Host: $(hostname)"

# Activate conda environment with torch + faiss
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

cd "${PROJECT_HOME}"

# Step 1: Regenerate evo2_consensus_annotation.csv
echo ""
echo "=== Step 1: Multi-species FAISS annotation ==="
python3 SCRIPTS/07_analysis_figures/regenerate_evo2_consensus.py

# Step 2: Regenerate pathway_conservation_results.csv and immune_gene_evolution.csv
echo ""
echo "=== Step 2: Derived data tables ==="
python3 SCRIPTS/07_analysis_figures/regenerate_derived_data.py

# Step 3: Regenerate all figures
echo ""
echo "=== Step 3: Figure regeneration ==="
python3 SCRIPTS/07_analysis_figures/regenerate_all_figures.py

echo ""
echo "=== All done ==="
echo "Date: $(date)"
