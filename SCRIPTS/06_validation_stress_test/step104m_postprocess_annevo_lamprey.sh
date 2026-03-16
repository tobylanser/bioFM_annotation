#!/bin/bash
#SBATCH --job-name=annevo_lamprey_post
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/validation_stress_test/logs/annevo_lamprey_post_%j.log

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

PYTHON_BIN="${ANNEVO_POST_PYTHON:-python}"
GENOME_FASTA="${ANNEVO_GENOME_FASTA:-${PROJECT_SCRATCH}/genome.clean.fasta}"
ANNEVO_GFF="${ANNEVO_GFF:-${PROJECT_SCRATCH}/annevo_lamprey/annevo_lamprey.gff}"
POST_DIR="${ANNEVO_POST_DIR:-${PROJECT_SCRATCH}/annevo_lamprey_postprocessed}"

mkdir -p "${POST_DIR}"

"${PYTHON_BIN}" "${PROJECT_HOME}/SCRIPTS/06_validation_stress_test/postprocess_annevo_predictions.py" \
  --genome "${GENOME_FASTA}" \
  --annevo "${ANNEVO_GFF}" \
  --outdir "${POST_DIR}" \
  --prefix annevo_lamprey \
  --label "ANNEVO lamprey (post-processed)"

echo "ANNEVO lamprey post-processing complete: ${POST_DIR}"
