#!/bin/bash
#SBATCH --job-name=evo2_prep_novel
#SBATCH --output=/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/SCRIPTS/logs/evo2_prep_novel_%j.log
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=2:00:00

set -euo pipefail

if [[ -n "${PROJECT_HOME:-}" && -f "${PROJECT_HOME}/SCRIPTS/configs/lamprey_paths.sh" ]]; then
  source "${PROJECT_HOME}/SCRIPTS/configs/lamprey_paths.sh"
elif [[ -n "${SLURM_SUBMIT_DIR:-}" && -f "${SLURM_SUBMIT_DIR}/SCRIPTS/configs/lamprey_paths.sh" ]]; then
  source "${SLURM_SUBMIT_DIR}/SCRIPTS/configs/lamprey_paths.sh"
else
  source /dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/SCRIPTS/configs/lamprey_paths.sh
fi

GTF_FILE="${GTF_FILE:-$PROJECT_LAB/functional_annotation/evo2_novel_only.gtf}"
GENOME_FASTA="${GENOME_FASTA:-$PROJECT_HOME/RESULTS/final_annotation/ensembl_plus_evo2.fasta}"
OUTPUT_DIR="${OUTPUT_DIR:-$PROJECT_SCRATCH/functional_annotation}"

export GTF_FILE
export GENOME_FASTA
export OUTPUT_DIR

# Load modules
module load bedtools/2.31.1
module load samtools/1.17

# Activate environment for Biopython
# We know esm2_env has torch/np, let's check if it has biopython
eval "$(conda shell.bash hook)"
conda activate esm2_env

# If Biopython is missing, we might need to install it or use another env
# Let's check first
python -c "import Bio" 2>/dev/null || pip install biopython

# Run extraction
# `which gffread` returns nonzero on many nodes; do not let that trip `set -e`
GFFREAD_PATH="$(command -v gffread || true)"
if [ -z "$GFFREAD_PATH" ]; then
    GFFREAD_PATH="/dartfs-hpc/rc/home/t/f007z2t/bin/gffread"
fi

# Export path for the python script to pick it up
export GFFREAD_PATH

python "${PROJECT_HOME}/SCRIPTS/06_validation_stress_test/extract_evo2_proteins.py"
