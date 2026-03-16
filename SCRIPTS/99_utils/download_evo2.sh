#!/bin/bash
# Script to download Evo2 model checkpoint
# Saves to /dartfs-hpc/scratch/f007z2t/lamprey_annotation/evo2_checkpoint
# Uses huggingface-cli for efficient download

CHECKPOINT_DIR="/dartfs-hpc/scratch/f007z2t/lamprey_annotation/evo2_checkpoint"
MODEL_ID="schmojo/evo2-7b-8k-2T-v2" # Based on local_evo2 script config
CONTAINER="/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/containers/pytorch_24.09.sif"

mkdir -p $CHECKPOINT_DIR

echo "Downloading Evo2 model ($MODEL_ID) to $CHECKPOINT_DIR..."

singularity exec --cleanenv \
    -B /dartfs-hpc/scratch/f007z2t \
    --env HF_HOME="/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/hf_cache" \
    $CONTAINER python -c "from huggingface_hub import snapshot_download; snapshot_download(repo_id='$MODEL_ID', local_dir='$CHECKPOINT_DIR', local_dir_use_symlinks=False, resume_download=True)"


if [ -f "$CHECKPOINT_DIR/config.json" ]; then
    echo "Download complete."
    ls -lh $CHECKPOINT_DIR
else
    echo "Download failed."
    exit 1
fi
