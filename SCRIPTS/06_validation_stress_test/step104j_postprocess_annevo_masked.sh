#!/bin/bash
#SBATCH --job-name=annevo_post_masked
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --output=/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/validation_stress_test/logs/annevo_post_masked_%j.log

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
VAL_DIR="${ANNEVO_VAL_DIR:-${PROJECT_LAB}/validation_stress_test}"
GENOME_FASTA="${ANNEVO_GENOME_FASTA:-${VAL_DIR}/Danio_rerio.GRCz11.dna_rm.toplevel.fa}"
ANNEVO_GFF="${ANNEVO_GFF:-${VAL_DIR}/annevo_masked/annevo_masked.gff}"
POST_DIR="${ANNEVO_POST_DIR:-${VAL_DIR}/annevo_masked_postprocessed}"
TRUTH_GTF="${ANNEVO_TRUTH_GTF:-${VAL_DIR}/Danio_rerio.GRCz11.113.gtf}"
BRAKER_POST="${ANNEVO_BRAKER_POST:-${VAL_DIR}/masked_postprocessed/braker_masked_postprocessed.gtf}"
EVO2_POST="${ANNEVO_EVO2_POST:-${VAL_DIR}/masked_postprocessed/evo2_masked_postprocessed.gtf}"

mkdir -p "${POST_DIR}"

echo "=== Step 1: post-process ANNEVO GFF into transcript/protein catalogs ==="
"${PYTHON_BIN}" "${PROJECT_HOME}/SCRIPTS/06_validation_stress_test/postprocess_annevo_predictions.py" \
  --genome "${GENOME_FASTA}" \
  --annevo "${ANNEVO_GFF}" \
  --outdir "${POST_DIR}"

echo "=== Step 2: compare genomic recovery against existing BRAKER and Evo2 postprocessed sets ==="
"${PYTHON_BIN}" "${PROJECT_HOME}/SCRIPTS/06_validation_stress_test/compare_postprocessed_masked_genomic_plus_annevo.py" \
  --truth "${TRUTH_GTF}" \
  --braker "${BRAKER_POST}" \
  --evo2-post "${EVO2_POST}" \
  --annevo-post "${POST_DIR}/annevo_masked.gtf" \
  --output "${POST_DIR}"

echo "ANNEVO post-processing and genomic comparison complete: ${POST_DIR}"
