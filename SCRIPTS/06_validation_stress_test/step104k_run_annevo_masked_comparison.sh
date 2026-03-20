#!/bin/bash
#SBATCH --job-name=annevo_masked_cmp
#SBATCH --partition=gpuq
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=08:00:00
#SBATCH --output=/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/validation_stress_test/logs/annevo_masked_cmp_%j.log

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

if [ -f "${MINICONDA_PROFILE}" ]; then
  source "${MINICONDA_PROFILE}"
else
  echo "conda.sh not found" >&2
  exit 1
fi
conda activate esm2_env

VAL_DIR="${PROJECT_LAB}/validation_stress_test"
RUN_TAG="${RUN_TAG:-cfgfix_20260316}"
WITHHELD_DIR="${WITHHELD_DIR:-${VAL_DIR}/withheld_rescue_benchmark_${RUN_TAG}}"
POST_DIR="${POST_DIR:-${VAL_DIR}/masked_postprocessed_${RUN_TAG}}"
ANNEVO_POST_DIR="${ANNEVO_POST_DIR:-${VAL_DIR}/annevo_masked_postprocessed}"
ANNEVO_CMP_DIR="${ANNEVO_CMP_DIR:-${VAL_DIR}/annevo_masked_comparison_${RUN_TAG}}"

TRUTH_GTF="${TRUTH_GTF:-${VAL_DIR}/Danio_rerio.GRCz11.113.gtf}"
TRUTH_EMB="${TRUTH_EMB:-${PROJECT_SCRATCH}/esm2_results/new_species/zebrafish_UP000000437_embeddings.pt}"
BRAKER_RAW_GTF="${BRAKER_RAW_GTF:-${VAL_DIR}/full_genome/braker_out_masked/braker/augustus.hints.gtf}"
EVO2_RAW_GFF="${EVO2_RAW_GFF:-${VAL_DIR}/lamprey_evo2_masked_merged_${RUN_TAG}.gff3}"
BRAKER_FASTA="${BRAKER_FASTA:-${POST_DIR}/braker_masked.proteins.fa}"
EVO2_FASTA="${EVO2_FASTA:-${POST_DIR}/evo2_masked.proteins.fa}"
ANNEVO_GFF="${ANNEVO_GFF:-${VAL_DIR}/annevo_masked/annevo_masked.gff}"
ANNEVO_FASTA="${ANNEVO_FASTA:-${ANNEVO_POST_DIR}/annevo_masked.proteins.fa}"
BRAKER_EMB="${BRAKER_EMB:-${ANNEVO_CMP_DIR}/braker_masked_embeddings.pt}"
EVO2_EMB="${EVO2_EMB:-${WITHHELD_DIR}/evo2_masked_embeddings.pt}"
ANNEVO_EMB="${ANNEVO_EMB:-${ANNEVO_POST_DIR}/annevo_masked_embeddings.pt}"

mkdir -p "${ANNEVO_CMP_DIR}" "${PROJECT_HOME}/RESULTS/tables" "${PROJECT_HOME}/RESULTS/figures"

python "${PROJECT_HOME}/SCRIPTS/06_validation_stress_test/step104d_compare_masked_zebrafish.py" \
  --truth "${TRUTH_GTF}" \
  --braker "${BRAKER_RAW_GTF}" \
  --evo2 "${EVO2_RAW_GFF}" \
  --annevo "${ANNEVO_GFF}" \
  --output "${ANNEVO_CMP_DIR}"

if [[ ! -s "${BRAKER_EMB}" ]]; then
  python "${PROJECT_HOME}/SCRIPTS/06_validation_stress_test/embed_fasta_esm2.py" \
    --fasta "${BRAKER_FASTA}" \
    --output "${BRAKER_EMB}" \
    --batch-size 64
else
  echo "Reusing existing BRAKER embeddings: ${BRAKER_EMB}"
fi

if [[ ! -s "${EVO2_EMB}" ]]; then
  python "${PROJECT_HOME}/SCRIPTS/06_validation_stress_test/embed_fasta_esm2.py" \
    --fasta "${EVO2_FASTA}" \
    --output "${EVO2_EMB}" \
    --batch-size 64
else
  echo "Reusing existing Evo2 embeddings: ${EVO2_EMB}"
fi

if [[ ! -s "${ANNEVO_EMB}" ]]; then
  python "${PROJECT_HOME}/SCRIPTS/06_validation_stress_test/embed_fasta_esm2.py" \
    --fasta "${ANNEVO_FASTA}" \
    --output "${ANNEVO_EMB}" \
    --batch-size 64
else
  echo "Reusing existing ANNEVO embeddings: ${ANNEVO_EMB}"
fi

python "${PROJECT_HOME}/SCRIPTS/06_validation_stress_test/compare_masked_structural_recovery.py" \
  --truth-emb "${TRUTH_EMB}" \
  --braker-emb "${BRAKER_EMB}" \
  --annevo-emb "${ANNEVO_EMB}" \
  --evo2-emb "${EVO2_EMB}" \
  --outdir "${ANNEVO_CMP_DIR}"

python "${PROJECT_HOME}/SCRIPTS/06_validation_stress_test/generate_masked_benchmark_figure.py" \
  --raw-genomic-csv "${ANNEVO_CMP_DIR}/masked_stress_test_metrics.csv" \
  --rescue-summary-csv "${WITHHELD_DIR}/zebrafish_withheld_rescue_summary.csv" \
  --rescue-strict-csv "${WITHHELD_DIR}/zebrafish_withheld_rescue_strict.csv" \
  --output "${ANNEVO_CMP_DIR}/fig4_zebrafish_validation_summary_plus_annevo.png"

cp "${ANNEVO_CMP_DIR}/masked_stress_test_metrics.csv" "${PROJECT_HOME}/RESULTS/tables/masked_stress_test_metrics_plus_annevo.csv"
cp "${ANNEVO_CMP_DIR}/masked_postprocessed_structural_recovery.png" "${PROJECT_HOME}/RESULTS/figures/masked_postprocessed_structural_recovery_plus_annevo.png"
cp "${ANNEVO_CMP_DIR}/masked_structural_recovery_summary.csv" "${PROJECT_HOME}/RESULTS/tables/masked_structural_recovery_summary_plus_annevo.csv"
cp "${ANNEVO_CMP_DIR}/fig4_zebrafish_validation_summary_plus_annevo.png" "${PROJECT_HOME}/RESULTS/figures/fig4_zebrafish_validation_summary_plus_annevo.png"

echo "ANNEVO masked comparison complete."
