#!/bin/bash
#SBATCH --job-name=round4_comp
#SBATCH --output=/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/SCRIPTS/logs/round4_comp_%j.log
#SBATCH --error=/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/SCRIPTS/logs/round4_comp_%j.log
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=04:00:00

set -euo pipefail

PROJECT_HOME_DEFAULT="/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation"
if [ -f "${PROJECT_HOME_DEFAULT}/SCRIPTS/configs/lamprey_paths.sh" ]; then
  source "${PROJECT_HOME_DEFAULT}/SCRIPTS/configs/lamprey_paths.sh"
else
  SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
  source "${SCRIPT_DIR}/../configs/lamprey_paths.sh"
fi

echo "=== Starting Round 4 Comparative Analysis ==="
echo "Date: $(date)"

source "${MINICONDA_PROFILE}"
conda activate esm2_env

cd "${PROJECT_HOME}/SCRIPTS/05_scrnaseq_downstream"
python3 compare_ensembl_plus_evo2_vs_ensembl.py

echo "=== Done ==="
echo "Date: $(date)"
