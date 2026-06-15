#!/usr/bin/env bash
#SBATCH --job-name=human_pathways
#SBATCH --partition=gpu_preempt
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --gres=gpu:1
#SBATCH --output=/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/SCRIPTS/logs/human_indexed_pathways_%j.log
#SBATCH --error=/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/SCRIPTS/logs/human_indexed_pathways_%j.err

set -euo pipefail

BASE=/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation
cd "${BASE}"

mkdir -p "${BASE}/SCRIPTS/logs" "${BASE}/RESULTS/tables"

if command -v conda >/dev/null 2>&1; then
  # shellcheck disable=SC1091
  source "$(conda info --base)/etc/profile.d/conda.sh"
  conda activate esm2_env
fi

python -u SCRIPTS/08_statistics/build_human_indexed_similarity_stats.py \
  --top-k 5 \
  --device auto \
  --batch-size 512 \
  --out RESULTS/tables/human_indexed_similarity_stats.csv

Rscript SCRIPTS/08_statistics/run_human_indexed_cameraPR.R \
  --base="${BASE}" \
  --stats="${BASE}/RESULTS/tables/human_indexed_similarity_stats.csv" \
  --out-prefix="${BASE}/RESULTS/tables/human_indexed_cameraPR" \
  --min-genes=15 \
  --max-genes=500
