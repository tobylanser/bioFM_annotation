#!/bin/bash
#SBATCH --job-name=zf_withheld_rescue
#SBATCH --partition=gpuq
#SBATCH --gres=gpu:1
#SBATCH --mem=64G
#SBATCH --cpus-per-task=8
#SBATCH --time=24:00:00
#SBATCH --output=/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/validation_stress_test/logs/zf_withheld_rescue_%j.log

set -eo pipefail
source /etc/bashrc
source ~/.bashrc
conda activate esm2_env

LAB_DIR="/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation"
VAL_DIR="/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/validation_stress_test"
WITHHELD_DIR="${VAL_DIR}/withheld_rescue_benchmark"
mkdir -p "${WITHHELD_DIR}"

TRUTH_GTF="${VAL_DIR}/Danio_rerio.GRCz11.113.gtf"
EVO2_GTF="${VAL_DIR}/masked_postprocessed/evo2_masked_postprocessed.gtf"
EVO2_FASTA="${VAL_DIR}/masked_postprocessed/evo2_masked.proteins.fa"
EVO2_EMB="${WITHHELD_DIR}/evo2_masked_embeddings.pt"
TRUTH_EMB="/dartfs-hpc/scratch/f007z2t/lamprey_annotation/esm2_results/new_species/zebrafish_UP000000437_embeddings.pt"

python "${LAB_DIR}/SCRIPTS/06_validation_stress_test/prepare_withheld_zebrafish_reference.py" \
  --gtf "${TRUTH_GTF}" \
  --outdir "${WITHHELD_DIR}" \
  --withhold-fraction 0.10 \
  --biotype protein_coding

python "${LAB_DIR}/SCRIPTS/06_validation_stress_test/embed_fasta_esm2.py" \
  --fasta "${EVO2_FASTA}" \
  --output "${EVO2_EMB}" \
  --batch-size 64

python "${LAB_DIR}/SCRIPTS/06_validation_stress_test/evaluate_withheld_zebrafish_rescue.py" \
  --backbone-gtf "${WITHHELD_DIR}/zebrafish_backbone_reduced.gtf" \
  --withheld-gtf "${WITHHELD_DIR}/zebrafish_withheld_truth.gtf" \
  --withheld-manifest "${WITHHELD_DIR}/zebrafish_withheld_manifest.csv" \
  --evo2-gtf "${EVO2_GTF}" \
  --evo2-proteins "${EVO2_FASTA}" \
  --truth-emb "${TRUTH_EMB}" \
  --evo2-emb "${EVO2_EMB}" \
  --strict-threshold 0.9751 \
  --strict-min-aa 100 \
  --outdir "${WITHHELD_DIR}"

python "${LAB_DIR}/SCRIPTS/06_validation_stress_test/generate_masked_benchmark_figure.py" \
  --raw-genomic-csv "${VAL_DIR}/masked_stress_test_results/masked_stress_test_metrics.csv" \
  --rescue-summary-csv "${WITHHELD_DIR}/zebrafish_withheld_rescue_summary.csv" \
  --rescue-strict-csv "${WITHHELD_DIR}/zebrafish_withheld_rescue_strict.csv" \
  --output "${WITHHELD_DIR}/fig4_zebrafish_validation_summary.png"

mkdir -p "${LAB_DIR}/RESULTS/tables" "${LAB_DIR}/RESULTS/figures"
cp "${WITHHELD_DIR}/zebrafish_withheld_split_summary.csv" "${LAB_DIR}/RESULTS/tables/"
cp "${WITHHELD_DIR}/zebrafish_withheld_rescue_summary.csv" "${LAB_DIR}/RESULTS/tables/"
cp "${WITHHELD_DIR}/zebrafish_withheld_rescue_best.csv" "${LAB_DIR}/RESULTS/tables/"
cp "${WITHHELD_DIR}/zebrafish_withheld_rescue_strict.csv" "${LAB_DIR}/RESULTS/tables/"
cp "${WITHHELD_DIR}/zebrafish_withheld_rescue_benchmark.png" "${LAB_DIR}/RESULTS/figures/"
cp "${WITHHELD_DIR}/zebrafish_withheld_rescue_tradeoff.png" "${LAB_DIR}/RESULTS/figures/"
cp "${WITHHELD_DIR}/fig4_zebrafish_validation_summary.png" "${LAB_DIR}/RESULTS/figures/"

echo "Withheld rescue benchmark complete."
