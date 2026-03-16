#!/bin/bash
#SBATCH --job-name=subset_immune_global
#SBATCH --account=free
#SBATCH --partition=gpuq
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=6:00:00
#SBATCH --output=/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/SCRIPTS/logs/subset_immune_global_%j.log

set -euo pipefail

if [ -f "/optnfs/common/miniconda3/etc/profile.d/conda.sh" ]; then
  source "/optnfs/common/miniconda3/etc/profile.d/conda.sh"
else
  echo "conda.sh not found" >&2
  exit 1
fi

conda activate esm2_env

python /dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/SCRIPTS/05_scrnaseq_downstream/subset_immune_from_global.py
