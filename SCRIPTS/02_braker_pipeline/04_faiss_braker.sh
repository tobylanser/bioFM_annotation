#!/bin/bash
#SBATCH --job-name=braker_faiss
#SBATCH --output=braker_faiss_%j.log
#SBATCH --account=free
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=2:00:00

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../configs/lamprey_paths.sh"

source ~/.bashrc
conda activate annotation_env

python "${PROJECT_HOME}/SCRIPTS/02_braker_pipeline/04_annotate_braker_orthology.py"
