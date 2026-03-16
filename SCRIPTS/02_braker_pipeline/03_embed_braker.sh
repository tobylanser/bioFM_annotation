#!/bin/bash
#SBATCH --job-name=braker_esm2
#SBATCH --output=braker_esm2_%j.log
#SBATCH --account=free
#SBATCH --partition=h200_preemptable
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --gres=gpu:1
#SBATCH --mem=32G
#SBATCH --time=4:00:00

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../configs/lamprey_paths.sh"

source ~/.bashrc
conda activate annotation_env

python "${PROJECT_HOME}/SCRIPTS/02_braker_pipeline/03_run_esm2_braker.py"
