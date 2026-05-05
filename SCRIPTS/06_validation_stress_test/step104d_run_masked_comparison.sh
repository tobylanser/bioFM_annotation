#!/bin/bash
#SBATCH --job-name=masked_compare
#SBATCH --output=/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/validation_stress_test/logs/masked_compare_%j.log
#SBATCH --error=/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/validation_stress_test/logs/masked_compare_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32GB
#SBATCH --time=4:00:00
#SBATCH --partition=standard

set -euo pipefail

echo "Starting masked benchmark pipeline comparison"

PROJECT_HOME_DEFAULT="/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation"
source "${PROJECT_HOME_DEFAULT}/SCRIPTS/configs/lamprey_paths.sh"

BASE_DIR="${BASE_DIR:-${PROJECT_LAB}/validation_stress_test}"
FULL_GENOME_DIR="${FULL_GENOME_DIR:-${BASE_DIR}/full_genome}"
RUN_TAG="${RUN_TAG:-cfgfix_20260316}"
TRUTH_GTF_URL="${TRUTH_GTF_URL:-http://ftp.ensembl.org/pub/release-113/gtf/danio_rerio/Danio_rerio.GRCz11.113.gtf.gz}"
COMPARE_SCRIPT="${COMPARE_SCRIPT:-${PROJECT_HOME}/SCRIPTS/06_validation_stress_test/step104d_compare_masked_zebrafish.py}"

TRUTH_GTF="${TRUTH_GTF:-${BASE_DIR}/Danio_rerio.GRCz11.113.gtf}"
BRAKER_GTF="${BRAKER_GTF:-${FULL_GENOME_DIR}/braker_out_masked/braker/augustus.hints.gtf}"

EVO2_SHARDS_DIR="${EVO2_SHARDS_DIR:-${BASE_DIR}/evo2_streaming_results_masked_${RUN_TAG}}"
EVO2_MERGED_GFF="${EVO2_MERGED_GFF:-${BASE_DIR}/lamprey_evo2_masked_merged_${RUN_TAG}.gff3}"

OUTPUT_DIR="${OUTPUT_DIR:-${BASE_DIR}/masked_stress_test_results_${RUN_TAG}}"

# 1. Fetch Ground Truth GTF if missing
if [ ! -f "$TRUTH_GTF" ]; then
    echo "Ground Truth GTF missing! Downloading..."
    cd "$BASE_DIR"
    wget -qO- "$TRUTH_GTF_URL" | gunzip > "$(basename "$TRUTH_GTF")"
    echo "Downloaded Ground Truth GTF."
fi

# 2. Merge Evo2 Shards
echo "Merging Masked Evo2 GFF3 shards..."
if ls ${EVO2_SHARDS_DIR}/*_evo2.gff3 1> /dev/null 2>&1; then
    echo "##gff-version 3" > $EVO2_MERGED_GFF
    cat ${EVO2_SHARDS_DIR}/*_evo2.gff3 | grep -v "^##" >> $EVO2_MERGED_GFF
    echo "Merged $(ls -1 ${EVO2_SHARDS_DIR}/*_evo2.gff3 | wc -l) contig gff3s."
else
    echo "ERROR: Masked Evo2 GFF3 shards not found in $EVO2_SHARDS_DIR! Check if the Evo2 job completed."
    exit 1
fi

# 3. Check BRAKER Result
if [ ! -f "$BRAKER_GTF" ]; then
    echo "ERROR: Masked BRAKER GTF not found at $BRAKER_GTF!"
    exit 1
fi

# 4. Run Python Comparison
echo "Executing Python Structural Comparison..."

# Use native HPC python mapping
export PYTHONPATH="${PROJECT_LAB}/evo2_user_libs_v2/lib/python3.10/site-packages"

python "${COMPARE_SCRIPT}" \
    --truth "$TRUTH_GTF" \
    --braker "$BRAKER_GTF" \
    --evo2 "$EVO2_MERGED_GFF" \
    --output "$OUTPUT_DIR"

echo "Masked comparison finished. Results available in $OUTPUT_DIR"
