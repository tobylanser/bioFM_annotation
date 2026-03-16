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

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../configs/lamprey_paths.sh"

echo "=== Regenerating Evo2 Consensus Annotation ==="
echo "Date: $(date)"
echo "Host: $(hostname)"

# Activate conda environment with torch + faiss
source "${MINICONDA_PROFILE}"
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
