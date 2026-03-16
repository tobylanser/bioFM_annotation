#!/bin/bash
#SBATCH --job-name=evo2_prep_novel
#SBATCH --output=/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/SCRIPTS/logs/evo2_prep_novel_%j.log
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=2:00:00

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
# Since gffread isn't in modules, let's try to find it or use a fallback
# Actually, I'll search for gffread one more time in common paths
GFFREAD_PATH=$(which gffread 2>/dev/null)
if [ -z "$GFFREAD_PATH" ]; then
    # Search in user bin or project utils
    GFFREAD_PATH="/dartfs-hpc/rc/home/t/f007z2t/bin/gffread"
fi

# Export path for the python script to pick it up
export GFFREAD_PATH

python /dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/SCRIPTS/06_validation_stress_test/extract_evo2_proteins.py
