#!/bin/bash
#SBATCH --job-name=count_v2
#SBATCH --output=/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/SCRIPTS/logs/count_v2_%A_%a.log
#SBATCH --time=24:00:00
#SBATCH --mem=128G
#SBATCH --cpus-per-task=16
#SBATCH --partition=standard
#SBATCH --array=1-2

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../configs/lamprey_paths.sh"

# Config
SCRATCH_DIR="${PROJECT_SCRATCH}"
CR_BIN="${CELLRANGER_BIN}"
REF_NAME="${REF_NAME:-Lamprey_Ensembl_Plus_Evo2}"
OUT_SUFFIX="${OUT_SUFFIX:-Ensembl_Plus_Evo2}"
CHEMISTRY="${CHEMISTRY:-}"

# Reference: v2 Structural (BRAKER + High-Confidence Evo2)
REF_DIR="${REF_DIR:-${SCRATCH_DIR}/cellranger_references/${REF_NAME}}"

# Output
OUT_ROOT="${SCRATCH_DIR}/cellranger_counts"
mkdir -p "$OUT_ROOT"
cd "$OUT_ROOT"

# Only WL-1 and WL-2 (controls)
SAMPLES=(
    "WL-1_GENX"
    "WL-2_GNEX"
)

# Get current sample
SAMPLE_DIR="${SAMPLES[$((SLURM_ARRAY_TASK_ID - 1))]}"
SAMPLE_PREFIX=$(echo "$SAMPLE_DIR" | cut -d'_' -f1)

# Find FASTQ subdirectory
FASTQ_SUBDIR=$(ls -d "${SCRATCH_DIR}/scRNA_fastqs/${SAMPLE_DIR}/"*/ 2>/dev/null | head -1)

if [ -z "$FASTQ_SUBDIR" ]; then
    echo "Error: No FASTQ subdirectory found for ${SAMPLE_DIR}"
    exit 1
fi

# Output ID
ID="${SAMPLE_PREFIX}_${OUT_SUFFIX}"

# Clean up previous run if exists
if [ -d "$ID" ]; then
    echo "Removing previous run: $ID"
    rm -rf "$ID"
fi

echo "=== Running Cell Ranger Count (v2 Structural) ==="
echo "Sample: ${SAMPLE_PREFIX}"
echo "FASTQ Dir: ${FASTQ_SUBDIR}"
echo "Reference: ${REF_DIR}"
echo "Output ID: ${ID}"
if [ -n "$CHEMISTRY" ]; then
    echo "Chemistry: ${CHEMISTRY}"
else
    echo "Chemistry: autodetect"
fi

CR_COUNT_ARGS=(
    --id="$ID"
    --transcriptome="$REF_DIR"
    --fastqs="$FASTQ_SUBDIR"
    --sample="bamtofastq"
    --create-bam=true
    --localcores=16
    --localmem=120
)

if [ -n "$CHEMISTRY" ]; then
    CR_COUNT_ARGS+=(--chemistry="$CHEMISTRY")
fi

"$CR_BIN" count "${CR_COUNT_ARGS[@]}"

echo "Done: ${SAMPLE_PREFIX}"
