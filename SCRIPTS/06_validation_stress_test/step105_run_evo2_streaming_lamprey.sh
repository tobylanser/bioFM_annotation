#!/bin/bash
#SBATCH --job-name=evo2_stream_lamprey
#SBATCH --mail-type=ALL
#SBATCH --mail-user=toby.b.lanser.gr@dartmouth.edu
#SBATCH --account=free
#SBATCH --partition=gpuq
#SBATCH --gres=gpu:1           # Request 1 GPU per task
#SBATCH --array=0-31           # Run 32 tasks (indices 0 to 31) - SHARDING
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/validation_stress_test/logs/evo2_stream_lamprey_%A_%a.log

# --- CONFIGURATION ---
BASE_DIR="/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/validation_stress_test"
GENOME_FASTA="/dartfs-hpc/scratch/f007z2t/lamprey_annotation/genome.fasta"
OUTPUT_DIR="$BASE_DIR/evo2_streaming_lamprey"

# Ensure output directory exists (safe for parallel)
mkdir -p "$OUTPUT_DIR"
mkdir -p "$BASE_DIR/logs"

# Use fixed model path
EVO2_MODEL_PATH="/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/evo2_fixed_model"
HF_CACHE_DIR="/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/hf_cache"

# Script Locations
EVO2_SCRIPT_DIR="/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/SCRIPTS/06_validation_stress_test"
STREAM_SCRIPT="$EVO2_SCRIPT_DIR/stream_evo2_l40s.py"

# Container & Env
CONTAINER="/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/containers/pytorch_24.09.sif"
USER_LIBS="/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/evo2_user_libs_v2/lib/python3.10/site-packages"

# --- EXECUTION ---
echo "Starting Evo2 Streaming Job for Lamprey (Task ID: $SLURM_ARRAY_TASK_ID)..."

# Create temp dir for container
CONTAINER_TMP="/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/validation_stress_test/tmp/stream_lamprey_$SLURM_ARRAY_TASK_ID"
mkdir -p $CONTAINER_TMP

# Run Python via Singularity
# We use the Lamprey phylo-tag explicitly
singularity exec --nv --cleanenv \
    --env PYTHONNOUSERSITE=1 \
    --env PYTHONPATH="$USER_LIBS" \
    --env HF_HOME=$HF_CACHE_DIR \
    -B /dartfs-hpc/scratch/f007z2t \
    -B /dartfs-hpc/rc/home/t/f007z2t \
    -B $CONTAINER_TMP:/tmp \
    $CONTAINER python -u $STREAM_SCRIPT \
    --fasta $GENOME_FASTA \
    --model-path $EVO2_MODEL_PATH \
    --output-dir $OUTPUT_DIR \
    --shard-id $SLURM_ARRAY_TASK_ID \
    --num-shards 32 \
    --threshold 0.5 \
    --phylo-tag "|D__ANIMALIA;P__CHORDATA;C__HYPEROARTIA;O__PETROMYZONTIFORMES;F__PETROMYZONTIDAE;G__PETROMYZON;S__PETROMYZON MARINUS|"

echo "Streaming Job Complete."
