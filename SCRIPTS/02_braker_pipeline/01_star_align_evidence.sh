#!/bin/bash
#SBATCH --job-name=star_pool_auto
#SBATCH --account=frostlab
#SBATCH --mail-type=ALL
#SBATCH --mail-user=toby.b.lanser.gr@dartmouth.edu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/star_%j.log

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../configs/lamprey_paths.sh"

# --- CONFIGURATION ---
PROJ_DIR="${PROJECT_SCRATCH}"
GENOME_FASTA="$PROJ_DIR/genome.fasta.masked"

# The folder where your scattered folders (WL-1, WL-2...) live
RAW_DATA_ROOT="${RAW_BAM_ROOT}"
# The target output file for the "Big Cat" merge
POOLED_FASTQ="$PROJ_DIR/all_samples_pooled.fastq.gz"

# OUTPUTS
OUT_DIR="$PROJ_DIR/star_results"
mkdir -p $OUT_DIR

# --- WORKSPACE SETUP ---
source ~/.bashrc
conda activate star_env

# --- STEP 1: THE "BIG CAT" MERGE ---
# We check if the pooled file exists. If not, we create it.
if [ -f "$POOLED_FASTQ" ]; then
    echo "Pooled FASTQ found. Skipping merge."
else
    echo "Pooled FASTQ not found. Merging all mapped/unmapped/unassigned files..."
    echo "Looking in: $RAW_DATA_ROOT"
    
    # Find all .fastq files, cat them together, and gzip them on the fly
    # This captures mapped, unmapped, and unassigned reads
    find $RAW_DATA_ROOT -name "*.fastq" -exec cat {} + | gzip > $POOLED_FASTQ
    
    echo "Merge complete. Size of pooled file:"
    ls -lh $POOLED_FASTQ
fi

# --- STEP 2: STAR INDEXING ---
INDEX_DIR="$PROJ_DIR/star_index"
if [ ! -d "$INDEX_DIR" ]; then
    echo "Building Genome Index..."
    mkdir -p $INDEX_DIR
    STAR --runMode genomeGenerate \
         --genomeDir $INDEX_DIR \
         --genomeFastaFiles $GENOME_FASTA \
         --runThreadN 8 \
         --genomeSAindexNbases 13
else
    echo "Index found."
fi

# --- STEP 3: ALIGNMENT ---
cd $OUT_DIR
echo "Running Alignment on Pooled Data..."

STAR --genomeDir $INDEX_DIR \
     --readFilesIn $POOLED_FASTQ \
     --readFilesCommand zcat \
     --runThreadN 8 \
     --outFileNamePrefix pseudo_bulk_ \
     --outSAMtype BAM SortedByCoordinate \
     --outSAMstrandField intronMotif \
     --twopassMode Basic \
     --alignSJoverhangMin 8 \
     --alignSJDBoverhangMin 1 \
     --limitBAMsortRAM 50000000000

echo "STAR Done. BAM created at: $OUT_DIR/pseudo_bulk_Aligned.sortedByCoord.out.bam"
