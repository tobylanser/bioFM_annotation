#!/bin/bash
# Producer script for manuscript Fig. 1 panels B and C and Supplementary Figs. S1 and S2.
#
# Manuscript figure panels produced by this chain:
#   Fig. 1B  <- fig1_elephant_shark_raw_exon_recovery.png
#              (raw exon-level fragmentation benchmark: BRAKER2 vs Evo2 sensitivity/precision/F1)
#   Fig. 1C  <- fig1_elephant_shark_withheld_rescue_curve.png
#              (withheld-gene rescue recall across structural threshold + min-length grid)
#   Supp S1  <- fig1_elephant_shark_withheld_rescue_tradeoff_bar.png (panel A)
#               fig1_elephant_shark_withheld_rescue_benchmark_bar.png (panel B)
#              (full-truth coverage bars for strict and best-merged settings)
#   Supp S2  <- fig1_elephant_shark_withheld_tradeoff_scatter.png
#              (precision-recall tradeoff scatter across the full rescue grid)
#
# Chain steps submitted:
#   step104c_run_evo2_streaming_zebrafish_masked.sh  (Evo2 on masked shark genome, GPU array)
#   step104c_run_braker_zebrafish_masked.sh          (BRAKER2 on masked shark genome)
#   step104d_run_masked_comparison.sh               (raw exon comparison -> Fig. 1B source data)
#   step104f_run_postprocessed_masked_benchmark.sh  (post-processing + embedding)
#   step104h_run_withheld_rescue_benchmark.sh       (withheld-gene rescue -> Fig. 1C, S1, S2)
#
# Prerequisites:
#   step100c_fetch_elephant_shark.sh  (genome FASTA + truth GTF)
#   Truth embeddings at ${TRUTH_EMB}
#   Human protein evidence FASTA at ${PROTEINS}
#
# If rerunning a fresh chain, unset REUSE_BRAKER_JOB_ID.
# To reuse a completed BRAKER run, export REUSE_BRAKER_JOB_ID=<job_id> before calling this script.
set -euo pipefail

PROJECT_HOME_DEFAULT="/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation"
source "${PROJECT_HOME_DEFAULT}/SCRIPTS/configs/lamprey_paths.sh"

RUN_TAG="${RUN_TAG:-elephant_shark_20260414}"
BASE_DIR="${BASE_DIR:-${PROJECT_LAB}/validation_stress_test/elephant_shark}"
FULL_GENOME_DIR="${FULL_GENOME_DIR:-${BASE_DIR}/full_genome}"
POST_DIR="${POST_DIR:-${BASE_DIR}/masked_postprocessed_${RUN_TAG}}"
WITHHELD_DIR="${WITHHELD_DIR:-${BASE_DIR}/withheld_rescue_benchmark_${RUN_TAG}}"
RAW_METRICS_CSV="${RAW_METRICS_CSV:-${BASE_DIR}/masked_stress_test_results_${RUN_TAG}/masked_stress_test_metrics.csv}"
REUSE_BRAKER_JOB_ID="${REUSE_BRAKER_JOB_ID:-}"
EVO2_PARTITION="${EVO2_PARTITION:-gpu_preempt}"
EVO2_TIME="${EVO2_TIME:-08:00:00}"
EVO2_ARRAY="${EVO2_ARRAY:-0-7%4}"
EVO2_GRES="${EVO2_GRES:-gpu:1}"
EVO2_REQUEUE="${EVO2_REQUEUE:-1}"
GPU_ACCOUNT="${GPU_ACCOUNT:-frostlab}"
GPU_QOS="${GPU_QOS:-normal}"
POST_PARTITION="${POST_PARTITION:-gpuq}"
POST_TIME="${POST_TIME:-16:00:00}"
POST_GRES="${POST_GRES:-gpu:1}"
WITHHELD_PARTITION="${WITHHELD_PARTITION:-gpuq}"
WITHHELD_TIME="${WITHHELD_TIME:-24:00:00}"
WITHHELD_GRES="${WITHHELD_GRES:-gpu:1}"

GENOME_FASTA="${GENOME_FASTA:-${BASE_DIR}/Callorhinchus_milii.Callorhinchus_milii-6.1.3.dna_rm.toplevel.fa}"
TRUTH_GTF="${TRUTH_GTF:-${BASE_DIR}/Callorhinchus_milii.Callorhinchus_milii-6.1.3.113.gtf}"
TRUTH_GTF_URL="${TRUTH_GTF_URL:-https://ftp.ensembl.org/pub/release-113/gtf/callorhinchus_milii/Callorhinchus_milii.Callorhinchus_milii-6.1.3.113.gtf.gz}"
TRUTH_EMB="${TRUTH_EMB:-${PROJECT_SCRATCH}/esm2_results/new_species/elephant_shark_UP000314986_embeddings.pt}"
PROTEINS="${PROTEINS:-${PROJECT_LAB}/validation_stress_test/human_reference/human_proteome.fasta}"

BRAKER_GTF="${BRAKER_GTF:-${FULL_GENOME_DIR}/braker_out_masked/braker/Augustus/augustus.hints.gtf}"
EVO2_SHARDS_DIR="${EVO2_SHARDS_DIR:-${BASE_DIR}/evo2_streaming_results_masked_${RUN_TAG}}"
EVO2_MERGED_GFF="${EVO2_MERGED_GFF:-${BASE_DIR}/lamprey_evo2_masked_merged_${RUN_TAG}.gff3}"
EVO2_GTF="${EVO2_GTF:-${POST_DIR}/evo2_masked.gtf}"
EVO2_FASTA="${EVO2_FASTA:-${POST_DIR}/evo2_masked.proteins.fa}"
EVO2_EMB="${EVO2_EMB:-${WITHHELD_DIR}/evo2_masked_embeddings.pt}"

mkdir -p "${BASE_DIR}" "${FULL_GENOME_DIR}" "${BASE_DIR}/logs"

if [[ ! -f "${GENOME_FASTA}" || ! -f "${TRUTH_GTF}" ]]; then
  echo "Missing elephant shark assets in ${BASE_DIR}. Run step100c_fetch_elephant_shark.sh first."
  exit 1
fi

if [[ ! -f "${PROTEINS}" ]]; then
  echo "Missing benchmark protein evidence FASTA: ${PROTEINS}"
  echo "Populate it first, or set PROTEINS to a different protein evidence file."
  exit 1
fi

if [[ ! -f "${TRUTH_EMB}" ]]; then
  echo "Missing elephant shark truth embeddings: ${TRUTH_EMB}"
  exit 1
fi

echo "Submitting elephant shark masked refresh chain with RUN_TAG=${RUN_TAG}"

evo_job=$(sbatch --parsable \
  --partition="${EVO2_PARTITION}" \
  --time="${EVO2_TIME}" \
  --array="${EVO2_ARRAY}" \
  --gres="${EVO2_GRES}" \
  $( [[ "${EVO2_REQUEUE}" == "1" ]] && echo --requeue ) \
  --export=ALL,BASE_DIR="${BASE_DIR}",FULL_GENOME_DIR="${FULL_GENOME_DIR}",RUN_TAG="${RUN_TAG}",GENOME_FASTA="${GENOME_FASTA}",OUTPUT_DIR="${EVO2_SHARDS_DIR}" \
  "${PROJECT_HOME}/SCRIPTS/06_validation_stress_test/step104c_run_evo2_streaming_zebrafish_masked.sh")

if [[ -n "${REUSE_BRAKER_JOB_ID}" ]]; then
  braker_job="${REUSE_BRAKER_JOB_ID}"
  echo "Reusing existing BRAKER job: ${braker_job}"
else
  braker_job=$(sbatch --parsable \
    --export=ALL,BASE_DIR="${BASE_DIR}",FULL_GENOME_DIR="${FULL_GENOME_DIR}",GENOME="${GENOME_FASTA}",PROTEINS="${PROTEINS}",OUTPUT_DIR="${FULL_GENOME_DIR}/braker_out_masked" \
    "${PROJECT_HOME}/SCRIPTS/06_validation_stress_test/step104c_run_braker_zebrafish_masked.sh")
fi

raw_cmp_job=$(sbatch --parsable --dependency=afterok:${evo_job}:${braker_job} \
  --export=ALL,BASE_DIR="${BASE_DIR}",FULL_GENOME_DIR="${FULL_GENOME_DIR}",RUN_TAG="${RUN_TAG}",TRUTH_GTF="${TRUTH_GTF}",TRUTH_GTF_URL="${TRUTH_GTF_URL}",BRAKER_GTF="${BRAKER_GTF}",EVO2_SHARDS_DIR="${EVO2_SHARDS_DIR}",EVO2_MERGED_GFF="${EVO2_MERGED_GFF}",OUTPUT_DIR="${BASE_DIR}/masked_stress_test_results_${RUN_TAG}" \
  "${PROJECT_HOME}/SCRIPTS/06_validation_stress_test/step104d_run_masked_comparison.sh")

post_job=$(sbatch --parsable --dependency=afterok:${raw_cmp_job} \
  --account="${GPU_ACCOUNT}" \
  --qos="${GPU_QOS}" \
  --partition="${POST_PARTITION}" \
  --time="${POST_TIME}" \
  --gres="${POST_GRES}" \
  --export=ALL,VAL_DIR="${BASE_DIR}",RUN_TAG="${RUN_TAG}",POST_DIR="${POST_DIR}",GENOME="${GENOME_FASTA}",BRAKER_GTF="${BRAKER_GTF}",EVO2_GFF="${EVO2_MERGED_GFF}",TRUTH_EMB="${TRUTH_EMB}" \
  "${PROJECT_HOME}/SCRIPTS/06_validation_stress_test/step104f_run_postprocessed_masked_benchmark.sh")

withheld_job=$(sbatch --parsable --dependency=afterok:${post_job} \
  --account="${GPU_ACCOUNT}" \
  --qos="${GPU_QOS}" \
  --partition="${WITHHELD_PARTITION}" \
  --time="${WITHHELD_TIME}" \
  --gres="${WITHHELD_GRES}" \
  --export=ALL,VAL_DIR="${BASE_DIR}",RUN_TAG="${RUN_TAG}",WITHHELD_DIR="${WITHHELD_DIR}",POST_DIR="${POST_DIR}",TRUTH_GTF="${TRUTH_GTF}",TRUTH_EMB="${TRUTH_EMB}",EVO2_GTF="${EVO2_GTF}",EVO2_FASTA="${EVO2_FASTA}",EVO2_EMB="${EVO2_EMB}",RAW_METRICS_CSV="${RAW_METRICS_CSV}",OUTPUT_PREFIX="elephant_shark",COPY_TO_RESULTS="0" \
  "${PROJECT_HOME}/SCRIPTS/06_validation_stress_test/step104h_run_withheld_rescue_benchmark.sh")

echo "Submitted jobs:"
echo "  Evo2 masked raw array: ${evo_job}"
echo "  BRAKER masked run: ${braker_job}"
echo "  Raw masked comparison: ${raw_cmp_job}"
echo "  Postprocessed masked benchmark: ${post_job}"
echo "  Withheld rescue benchmark: ${withheld_job}"
