#!/bin/bash
#SBATCH --job-name=braker_lamprey
#SBATCH --account=frostlab
#SBATCH --mail-type=ALL
#SBATCH --mail-user=toby.b.lanser.gr@dartmouth.edu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=48:00:00
#SBATCH --output=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/braker_%j.log

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../configs/lamprey_paths.sh"

# --- CONFIGURATION ---
SCRATCH_DIR="${PROJECT_SCRATCH}"

GENOME="$SCRATCH_DIR/genome.clean.fasta" 
# BAM="$SCRATCH_DIR/star_results/pseudo_bulk_Aligned.sortedByCoord.out.bam"
PROTEINS="$SCRATCH_DIR/proteins.clean.fasta"

CONTAINER="${BRAKER_SIF}"
OUTPUT_DIR="$SCRATCH_DIR/braker_out"
AUGUSTUS_CONFIG_DIR="$SCRATCH_DIR/augustus_config"

# --- WORKSPACE SETUP ---
cd $SCRATCH_DIR
source ~/.bashrc

# 1. Safety Checks
if [ ! -f "$GENOME" ]; then echo "ERROR: Genome not found at $GENOME"; exit 1; fi
if [ ! -f "$PROTEINS" ]; then echo "ERROR: Protein file not found at $PROTEINS"; exit 1; fi

# 2. GeneMark Key Setup
if [ -f ~/.gm_key ]; then
    cp ~/.gm_key $SCRATCH_DIR/.gm_key
    echo "Copied GeneMark key to scratch."
fi

# 3. AUGUSTUS CONFIG SETUP
if [ ! -d "$AUGUSTUS_CONFIG_DIR" ] || [ -z "$(ls -A $AUGUSTUS_CONFIG_DIR)" ]; then
    echo "Creating writable Augustus config..."
    mkdir -p $AUGUSTUS_CONFIG_DIR
    
    CONFIG_SOURCE=$(singularity exec $CONTAINER find / -type d -name "config" 2>/dev/null | grep "Augustus" | head -n 1)
    
    if [ -n "$CONFIG_SOURCE" ]; then
        singularity exec -B $SCRATCH_DIR $CONTAINER bash -c "cp -r $CONFIG_SOURCE/* $AUGUSTUS_CONFIG_DIR/"
        chmod -R 755 $AUGUSTUS_CONFIG_DIR
    else
        echo "CRITICAL ERROR: Could not find Augustus config directory."
        exit 1
    fi
fi

# 4. Create Output Directory
mkdir -p $OUTPUT_DIR
cd $OUTPUT_DIR

# --- EXECUTION ---
echo "Starting BRAKER (Protein Mode / BRAKER2)..."
echo "Genome: $GENOME"
echo "Proteins: $PROTEINS"
date

# NOTE: The --bam flag is REMOVED to enable protein-only training.
singularity exec --cleanenv \
    -B $SCRATCH_DIR \
    -B $SCRATCH_DIR:$HOME \
    --env AUGUSTUS_CONFIG_PATH=$AUGUSTUS_CONFIG_DIR \
    $CONTAINER braker.pl --genome=$GENOME \
          --prot_seq=$PROTEINS \
          --softmasking \
          --threads 16

echo "BRAKER finished."
date
