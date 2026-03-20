#!/bin/bash
#SBATCH --job-name=round4_global_h5ad
#SBATCH --account=free
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --output=/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/SCRIPTS/logs/round4_global_h5ad_%j.log

set -euo pipefail

PROJECT_HOME_DEFAULT="/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation"
if [ -f "${PROJECT_HOME_DEFAULT}/SCRIPTS/configs/lamprey_paths.sh" ]; then
  source "${PROJECT_HOME_DEFAULT}/SCRIPTS/configs/lamprey_paths.sh"
else
  SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
  source "${SCRIPT_DIR}/../configs/lamprey_paths.sh"
fi

if [ -f "${MINICONDA_PROFILE}" ]; then
  source "${MINICONDA_PROFILE}"
else
  echo "conda.sh not found" >&2
  exit 1
fi

conda activate esm2_env

python "${PROJECT_HOME}/SCRIPTS/05_scrnaseq_downstream/build_round4_global_h5ad.py"
