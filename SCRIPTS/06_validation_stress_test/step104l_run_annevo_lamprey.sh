#!/bin/bash
#SBATCH --job-name=annevo_lamprey
#SBATCH --partition=gpuq
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/validation_stress_test/logs/annevo_lamprey_%j.log

set -euo pipefail
source /etc/bashrc
source ~/.bashrc

if [[ -n "${SLURM_SUBMIT_DIR:-}" ]]; then
  SCRIPT_DIR="${SLURM_SUBMIT_DIR}"
else
  SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
fi
PROJECT_HOME="${PROJECT_HOME:-$(cd "${SCRIPT_DIR}/../.." && pwd)}"
source "${PROJECT_HOME}/SCRIPTS/configs/lamprey_paths.sh"

ANNEVO_DIR="${ANNEVO_DIR:-${PROJECT_HOME}/external/ANNEVO}"
MODEL_PATH="${ANNEVO_MODEL_PATH:-${ANNEVO_DIR}/ANNEVO_model/ANNEVO_Vertebrate_other.pt}"
GENOME_FASTA="${ANNEVO_GENOME_FASTA:-${PROJECT_SCRATCH}/genome.clean.fasta}"
OUT_DIR="${ANNEVO_OUT_DIR:-${PROJECT_SCRATCH}/annevo_lamprey}"
OUT_GFF="${OUT_DIR}/annevo_lamprey.gff"
TMP_DIR="${ANNEVO_TMP_DIR:-${PROJECT_SCRATCH}/tmp/annevo_lamprey_${SLURM_JOB_ID:-manual}}"
PYTHON_BIN="${ANNEVO_PYTHON:-python}"

mkdir -p "${OUT_DIR}" "${TMP_DIR}"

echo "ANNEVO_DIR=${ANNEVO_DIR}"
echo "MODEL_PATH=${MODEL_PATH}"
echo "GENOME_FASTA=${GENOME_FASTA}"
echo "OUT_GFF=${OUT_GFF}"
echo "TMP_DIR=${TMP_DIR}"

"${PYTHON_BIN}" "${ANNEVO_DIR}/annotation.py" \
  --genome "${GENOME_FASTA}" \
  --model "${MODEL_PATH}" \
  --output "${OUT_GFF}" \
  --working_dir "${TMP_DIR}"

echo "ANNEVO lamprey inference complete: ${OUT_GFF}"
