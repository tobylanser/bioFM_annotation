#!/bin/bash
#SBATCH --job-name=evo2_zf_masked
#SBATCH --mail-type=ALL
#SBATCH --mail-user=toby.b.lanser.gr@dartmouth.edu
#SBATCH --account=free
#SBATCH --partition=gpuq
#SBATCH --gres=gpu:1           # Request 1 GPU per task
#SBATCH --array=0-7%2          # Run 8 shards but limit concurrency to 2 tasks
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=48:00:00
#SBATCH --output=/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/validation_stress_test/logs/evo2_stream_masked_%A_%a.log

set -euo pipefail

source /dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/SCRIPTS/configs/lamprey_paths.sh

# --- CONFIGURATION ---
BASE_DIR="${BASE_DIR:-$PROJECT_LAB/validation_stress_test}"
FULL_GENOME_DIR="${FULL_GENOME_DIR:-$BASE_DIR/full_genome}"
RUN_TAG="${RUN_TAG:-cfgfix_20260316}"
# Point to masked genome
GENOME_FASTA="${GENOME_FASTA:-$BASE_DIR/Danio_rerio.GRCz11.dna_rm.toplevel.fa}"
OUTPUT_DIR="${OUTPUT_DIR:-$BASE_DIR/evo2_streaming_results_masked_${RUN_TAG}}"
NUM_SHARDS="${NUM_SHARDS:-8}"
CONTIG_LIST_DIR="${CONTIG_LIST_DIR:-}"
CONTIG_LIST="${CONTIG_LIST:-}"

mkdir -p "$OUTPUT_DIR"
mkdir -p "$BASE_DIR/logs"

EVO2_MODEL_PATH="${EVO2_MODEL_PATH:-$PROJECT_LAB/evo2_fixed_model}"
HF_CACHE_DIR="${HF_CACHE_DIR:-$PROJECT_LAB/hf_cache}"

EVO2_SCRIPT_DIR="${PROJECT_HOME}/SCRIPTS/06_validation_stress_test"
STREAM_SCRIPT="$EVO2_SCRIPT_DIR/stream_evo2_l40s.py"

CONTAINER="${PYTORCH_SIF}"
USER_LIBS="${USER_LIBS:-$PROJECT_LAB/evo2_user_libs_v2/lib/python3.10/site-packages}"
DEPS_DIR="$FULL_GENOME_DIR/deps" 

if [[ ! -f "$GENOME_FASTA" ]]; then
    echo "Missing masked zebrafish genome FASTA: $GENOME_FASTA"
    exit 1
fi

if [[ -z "$CONTIG_LIST" && -n "$CONTIG_LIST_DIR" ]]; then
    candidate_list="${CONTIG_LIST_DIR}/batch_${SLURM_ARRAY_TASK_ID}.txt"
    if [[ -f "$candidate_list" ]]; then
        CONTIG_LIST="$candidate_list"
    fi
fi

stream_args=(
    --fasta "$GENOME_FASTA"
    --model-path "$EVO2_MODEL_PATH"
    --output-dir "$OUTPUT_DIR"
)

if [[ -n "$CONTIG_LIST" ]]; then
    if [[ ! -f "$CONTIG_LIST" ]]; then
        echo "Missing contig list: $CONTIG_LIST"
        exit 1
    fi
    echo "Contig-list resume mode: $CONTIG_LIST"
    stream_args+=(--contig-list "$CONTIG_LIST")
else
    stream_args+=(--shard-id "$SLURM_ARRAY_TASK_ID" --num-shards "$NUM_SHARDS")
fi

# --- EXECUTION ---
echo "Starting Evo2 Streaming Job on MASKED GENOME (Task ID: $SLURM_ARRAY_TASK_ID)..."
echo "Genome: $GENOME_FASTA"
echo "Output dir: $OUTPUT_DIR"

CONTAINER_TMP="$FULL_GENOME_DIR/tmp/stream_masked_$SLURM_ARRAY_TASK_ID"
mkdir -p "$CONTAINER_TMP"

singularity exec --nv --cleanenv \
    --env PYTHONNOUSERSITE=1 \
    --env PYTHONPATH="$USER_LIBS" \
    --env HF_HOME=$HF_CACHE_DIR \
    -B /dartfs-hpc/rc/lab \
    -B /dartfs-hpc/rc/home/t/f007z2t \
    -B /dartfs-hpc/scratch/f007z2t \
    -B "$CONTAINER_TMP:/tmp" \
    "$CONTAINER" python -u "$STREAM_SCRIPT" \
    "${stream_args[@]}"

echo "Streaming Job Complete."
