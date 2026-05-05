#!/bin/bash
#SBATCH --job-name=zf_withheld_rescue
#SBATCH --partition=gpuq
#SBATCH --gres=gpu:1
#SBATCH --mem=64G
#SBATCH --cpus-per-task=8
#SBATCH --time=24:00:00
#SBATCH --output=/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/validation_stress_test/logs/zf_withheld_rescue_%j.log

set -euo pipefail

PROJECT_HOME_DEFAULT="/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation"
source "${PROJECT_HOME_DEFAULT}/SCRIPTS/configs/lamprey_paths.sh"

if [ -f "${MINICONDA_PROFILE}" ]; then
  source "${MINICONDA_PROFILE}"
else
  echo "conda.sh not found" >&2
  exit 1
fi

conda activate esm2_env

# Keep the embedding stage robust even if esm2_env is missing Biopython on a
# given node image.
python -c "import Bio" 2>/dev/null || python -m pip install biopython

LAB_DIR="${PROJECT_HOME}"
VAL_DIR="${VAL_DIR:-${PROJECT_LAB}/validation_stress_test}"
RUN_TAG="${RUN_TAG:-cfgfix_20260316}"
WITHHELD_DIR="${WITHHELD_DIR:-${VAL_DIR}/withheld_rescue_benchmark_${RUN_TAG}}"
STRICT_THRESHOLD="${STRICT_THRESHOLD:-0.9745}"
STRICT_MIN_AA="${STRICT_MIN_AA:-100}"
THRESHOLDS="${THRESHOLDS:-0.95 0.9587 0.9745 0.99}"
OUTPUT_PREFIX="${OUTPUT_PREFIX:-zebrafish}"
COPY_TO_RESULTS="${COPY_TO_RESULTS:-1}"
mkdir -p "${WITHHELD_DIR}"

TRUTH_GTF="${TRUTH_GTF:-${VAL_DIR}/Danio_rerio.GRCz11.113.gtf}"
POST_DIR="${POST_DIR:-${VAL_DIR}/masked_postprocessed_${RUN_TAG}}"
# step104f/postprocess_masked_predictions.py writes evo2_masked.gtf
EVO2_GTF="${EVO2_GTF:-${POST_DIR}/evo2_masked.gtf}"
EVO2_FASTA="${EVO2_FASTA:-${POST_DIR}/evo2_masked.proteins.fa}"
EVO2_EMB="${EVO2_EMB:-${WITHHELD_DIR}/evo2_masked_embeddings.pt}"
TRUTH_EMB="${TRUTH_EMB:-/dartfs-hpc/scratch/f007z2t/lamprey_annotation/esm2_results/new_species/zebrafish_UP000000437_embeddings.pt}"
PREPARE_SCRIPT="${PREPARE_SCRIPT:-${LAB_DIR}/SCRIPTS/06_validation_stress_test/prepare_withheld_reference.py}"
EVALUATE_SCRIPT="${EVALUATE_SCRIPT:-${LAB_DIR}/SCRIPTS/06_validation_stress_test/evaluate_withheld_reference_rescue.py}"

python "${PREPARE_SCRIPT}" \
  --gtf "${TRUTH_GTF}" \
  --outdir "${WITHHELD_DIR}" \
  --withhold-fraction 0.10 \
  --biotype protein_coding \
  --prefix "${OUTPUT_PREFIX}"

python "${LAB_DIR}/SCRIPTS/06_validation_stress_test/embed_fasta_esm2.py" \
  --fasta "${EVO2_FASTA}" \
  --output "${EVO2_EMB}" \
  --batch-size 64

python "${EVALUATE_SCRIPT}" \
  --backbone-gtf "${WITHHELD_DIR}/${OUTPUT_PREFIX}_backbone_reduced.gtf" \
  --withheld-gtf "${WITHHELD_DIR}/${OUTPUT_PREFIX}_withheld_truth.gtf" \
  --withheld-manifest "${WITHHELD_DIR}/${OUTPUT_PREFIX}_withheld_manifest.csv" \
  --evo2-gtf "${EVO2_GTF}" \
  --evo2-proteins "${EVO2_FASTA}" \
  --truth-emb "${TRUTH_EMB}" \
  --evo2-emb "${EVO2_EMB}" \
  --thresholds ${THRESHOLDS} \
  --strict-threshold "${STRICT_THRESHOLD}" \
  --strict-min-aa "${STRICT_MIN_AA}" \
  --outdir "${WITHHELD_DIR}" \
  --prefix "${OUTPUT_PREFIX}"

python "${LAB_DIR}/SCRIPTS/06_validation_stress_test/generate_masked_benchmark_figure.py" \
  --raw-genomic-csv "${RAW_METRICS_CSV:-${VAL_DIR}/masked_stress_test_results_${RUN_TAG}/masked_stress_test_metrics.csv}" \
  --rescue-summary-csv "${WITHHELD_DIR}/${OUTPUT_PREFIX}_withheld_rescue_summary.csv" \
  --rescue-strict-csv "${WITHHELD_DIR}/${OUTPUT_PREFIX}_withheld_rescue_strict.csv" \
  --output "${WITHHELD_DIR}/fig4_${OUTPUT_PREFIX}_validation_summary.png"

if [[ "${COPY_TO_RESULTS}" == "1" ]]; then
  mkdir -p "${LAB_DIR}/RESULTS/tables" "${LAB_DIR}/RESULTS/figures"
  cp "${WITHHELD_DIR}/${OUTPUT_PREFIX}_withheld_split_summary.csv" "${LAB_DIR}/RESULTS/tables/"
  cp "${WITHHELD_DIR}/${OUTPUT_PREFIX}_withheld_rescue_summary.csv" "${LAB_DIR}/RESULTS/tables/"
  cp "${WITHHELD_DIR}/${OUTPUT_PREFIX}_withheld_rescue_best.csv" "${LAB_DIR}/RESULTS/tables/"
  cp "${WITHHELD_DIR}/${OUTPUT_PREFIX}_withheld_rescue_strict.csv" "${LAB_DIR}/RESULTS/tables/"
  cp "${WITHHELD_DIR}/${OUTPUT_PREFIX}_withheld_rescue_benchmark.png" "${LAB_DIR}/RESULTS/figures/"
  cp "${WITHHELD_DIR}/${OUTPUT_PREFIX}_withheld_rescue_tradeoff.png" "${LAB_DIR}/RESULTS/figures/"
  cp "${WITHHELD_DIR}/fig4_${OUTPUT_PREFIX}_validation_summary.png" "${LAB_DIR}/RESULTS/figures/"
fi

echo "Withheld rescue benchmark complete."
