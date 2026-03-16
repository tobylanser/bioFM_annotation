#!/bin/bash
#SBATCH --job-name=evo2_drain_fast
#SBATCH --mail-type=ALL
#SBATCH --mail-user=toby.b.lanser.gr@dartmouth.edu
#SBATCH --account=free
#SBATCH --partition=gpuq
# #SBATCH --nodelist=l40sx8
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16     # High CPU count for parallel workers
#SBATCH --mem=120G             # High RAM
#SBATCH --time=12:00:00
#SBATCH --output=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/drain_fast_%j.log

# --- CONFIGURATION ---
SCRATCH_DIR="/dartfs-hpc/scratch/f007z2t/lamprey_annotation"
EMBED_DIR="$SCRATCH_DIR/genome_embeddings"
HF_CACHE_DIR="$SCRATCH_DIR/hf_cache"
CONTAINER_IMAGE="/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/containers/pytorch_24.09.sif"

# --- FORCE CPU MODE ---
export CUDA_VISIBLE_DEVICES=""

# --- CREATE HELPER SCRIPT ---
HELPER_SCRIPT="$SCRATCH_DIR/cleanup_worker.sh"

cat << 'EOF' > $HELPER_SCRIPT
#!/bin/bash
contig=$1
EMBED_DIR="/dartfs-hpc/scratch/f007z2t/lamprey_annotation/genome_embeddings"
GFF_FILE="${contig}_evo2_exon_annotations.gff3"

if [ -f "$GFF_FILE" ] && [ -s "$GFF_FILE" ]; then
    if ls $EMBED_DIR/fwd/${contig}_*.npy 1> /dev/null 2>&1; then
        rm -f $EMBED_DIR/fwd/${contig}_*.npy
        rm -f $EMBED_DIR/rev/${contig}_*.npy
        echo "CLEANED: $contig (Late cleanup)"
    else
        echo "SKIP: $contig (Done & Clean)"
    fi
else
    # Run python script (Will default to CPU because CUDA_VISIBLE_DEVICES is empty)
    if python probe_embeddings.py "$contig" > /dev/null 2>&1; then
        if [ -s "$GFF_FILE" ]; then
            rm -f $EMBED_DIR/fwd/${contig}_*.npy
            rm -f $EMBED_DIR/rev/${contig}_*.npy
            echo "DONE: $contig"
        else
            echo "ERROR: $contig (Script finished but GFF empty)"
        fi
    else
        echo "FAIL: $contig (Python script error)"
    fi
fi
EOF

chmod +x $HELPER_SCRIPT

# --- EXECUTION ---
echo "Starting PARALLEL Drain on GPU Node (Forced CPU Mode)..."

singularity exec --nv --cleanenv \
    -B $SCRATCH_DIR \
    --env HF_HOME=$HF_CACHE_DIR \
    $CONTAINER_IMAGE bash -c "
    
    cd $SCRATCH_DIR
    
    echo 'Scanning backlog...'
    ls $EMBED_DIR/fwd/*.npy | xargs -n 1 basename | sed -E 's/_start_[0-9]+_end_[0-9]+_fwd.npy//' | sort | uniq > backlog_contigs.txt
    
    TOTAL=\$(wc -l < backlog_contigs.txt)
    echo \"Found \$TOTAL contigs waiting in the backlog.\"
    
    cat backlog_contigs.txt | xargs -P 16 -I {} bash cleanup_worker.sh {}
"

echo "Drain Complete."