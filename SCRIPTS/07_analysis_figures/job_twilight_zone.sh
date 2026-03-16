#!/bin/bash
#SBATCH --job-name=twilight_zone
#SBATCH --output=/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/SCRIPTS/logs/twilight_zone_%j.log
#SBATCH --error=/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/SCRIPTS/logs/twilight_zone_%j.log
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=01:00:00

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../configs/lamprey_paths.sh"

echo "=== Generating True Figure 1A (Twilight Zone / Rescue Cloud) ==="
echo "Date: $(date)"

source "${MINICONDA_PROFILE}"
conda activate esm2_env

cd "${PROJECT_HOME}"
python3 SCRIPTS/07_analysis_figures/generate_true_fig1a_twilight_zone.py

echo "=== Done ==="
echo "Date: $(date)"
