#!/bin/bash
#SBATCH --job-name=annevo_zf_masked
#SBATCH --partition=gpuq
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=24:00:00
#SBATCH --output=/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/validation_stress_test/logs/annevo_zf_masked_%j.log

set -euo pipefail

if [[ -n "${PROJECT_HOME:-}" ]]; then
  PROJECT_HOME="${PROJECT_HOME}"
elif [[ -n "${SLURM_SUBMIT_DIR:-}" && -f "${SLURM_SUBMIT_DIR}/SCRIPTS/configs/lamprey_paths.sh" ]]; then
  PROJECT_HOME="${SLURM_SUBMIT_DIR}"
else
  SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
  PROJECT_HOME="$(cd "${SCRIPT_DIR}/../.." && pwd)"
fi
source "${PROJECT_HOME}/SCRIPTS/configs/lamprey_paths.sh"

ANNEVO_DIR="${ANNEVO_DIR:-${PROJECT_HOME}/external/ANNEVO}"
ANNEVO_PYTHON="${ANNEVO_PYTHON:-python}"
VAL_DIR="${ANNEVO_VAL_DIR:-${PROJECT_LAB}/validation_stress_test}"
GENOME_FASTA="${ANNEVO_GENOME_FASTA:-${VAL_DIR}/Danio_rerio.GRCz11.dna_rm.toplevel.fa}"
MODEL_PATH="${ANNEVO_MODEL_PATH:-${ANNEVO_DIR}/ANNEVO_model/ANNEVO_Vertebrate_other.pt}"
OUT_DIR="${ANNEVO_OUT_DIR:-${VAL_DIR}/annevo_masked}"
OUT_GFF="${OUT_DIR}/annevo_masked.gff"
TMP_DIR="${ANNEVO_TMP_DIR:-${PROJECT_SCRATCH}/tmp/annevo_masked_${SLURM_JOB_ID:-manual}}"
BATCH_SIZE="${ANNEVO_BATCH_SIZE:-8}"
THREADS="${ANNEVO_THREADS:-16}"

mkdir -p "${OUT_DIR}" "${TMP_DIR}"

echo "ANNEVO_DIR=${ANNEVO_DIR}"
echo "MODEL_PATH=${MODEL_PATH}"
echo "GENOME_FASTA=${GENOME_FASTA}"
echo "OUT_GFF=${OUT_GFF}"
echo "TMP_DIR=${TMP_DIR}"

"${ANNEVO_PYTHON}" "${ANNEVO_DIR}/annotation.py" \
  --genome "${GENOME_FASTA}" \
  --model_path "${MODEL_PATH}" \
  --output "${OUT_GFF}" \
  --threads "${THREADS}" \
  --batch_size "${BATCH_SIZE}" \
  --tmp_path "${TMP_DIR}"

echo "ANNEVO masked zebrafish annotation complete: ${OUT_GFF}"
