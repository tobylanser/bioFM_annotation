#!/bin/bash
#SBATCH --job-name=mkref_v2
#SBATCH --output=/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/SCRIPTS/logs/mkref_v2_%j.log
#SBATCH --time=4:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=16
#SBATCH --partition=standard

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../configs/lamprey_paths.sh"

# Config
SCRATCH_DIR="${PROJECT_SCRATCH}"
CR_BIN="${CELLRANGER_BIN}"
REF_NAME="${REF_NAME:-Lamprey_Ensembl_Plus_Evo2}"

# Input: ENSEMBL + FILTERED EVO2 (Ensembl UTR backbone for 10x 5' capture + 3,184 novel Evo2 rescues)
FASTA="${FASTA:-${SCRATCH_DIR}/genome.clean.fasta}"
GTF="${GTF:-${SCRATCH_DIR}/final_annotation/ensembl_plus_evo2.gtf}"

# Output
REF_DIR="${REF_DIR:-${SCRATCH_DIR}/cellranger_references}"
mkdir -p "$REF_DIR"
cd "$REF_DIR"

# Verify inputs
if [ ! -f "$GTF" ]; then
    echo "ERROR: GTF not found at $GTF"
    exit 1
fi
if [ ! -f "$FASTA" ]; then
    echo "ERROR: FASTA not found at $FASTA"
    exit 1
fi

# Clean up previous run if exists
if [ -d "$REF_NAME" ]; then
    echo "Removing existing reference..."
    rm -rf "$REF_NAME"
fi

echo "=== Building Cell Ranger Reference (v2 Structural) ==="
echo "Genome: $REF_NAME"
echo "Fasta: $FASTA"
echo "GTF: $GTF"
echo "GTF lines: $(wc -l < $GTF)"

"$CR_BIN" mkref \
    --genome="$REF_NAME" \
    --fasta="$FASTA" \
    --genes="$GTF" \
    --memgb=60 \
    --nthreads=16

echo "Done: $(date)"
