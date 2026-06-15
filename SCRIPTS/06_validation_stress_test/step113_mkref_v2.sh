#!/bin/bash
#SBATCH --job-name=mkref_v2
#SBATCH --output=/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/SCRIPTS/logs/mkref_v2_%j.log
#SBATCH --time=4:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=16
#SBATCH --partition=standard

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [[ -n "${PROJECT_HOME:-}" && -f "${PROJECT_HOME}/SCRIPTS/configs/lamprey_paths.sh" ]]; then
    source "${PROJECT_HOME}/SCRIPTS/configs/lamprey_paths.sh"
elif [[ -n "${SLURM_SUBMIT_DIR:-}" && -f "${SLURM_SUBMIT_DIR}/SCRIPTS/configs/lamprey_paths.sh" ]]; then
    source "${SLURM_SUBMIT_DIR}/SCRIPTS/configs/lamprey_paths.sh"
else
    source /dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/SCRIPTS/configs/lamprey_paths.sh
fi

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

# Use absolute paths to avoid SLURM temp directory issues
REF_DIR_ABS="$(cd "$REF_DIR" && pwd)"
MKREF_OUTPUT="${REF_DIR_ABS}/mkref_${REF_NAME}"
REFERENCE_OUTPUT="${REF_DIR_ABS}/${REF_NAME}"

# Verify inputs
if [ ! -f "$GTF" ]; then
    echo "ERROR: GTF not found at $GTF"
    exit 1
fi
if [ ! -f "$FASTA" ]; then
    echo "ERROR: FASTA not found at $FASTA"
    exit 1
fi

# Clean up previous run if exists. Cell Ranger creates both a Martian
# pipestance named mkref_<genome> and the usable reference named <genome>.
if [ -d "$MKREF_OUTPUT" ]; then
    echo "Removing existing mkref pipestance..."
    rm -rf "$MKREF_OUTPUT"
fi
if [ -e "$REFERENCE_OUTPUT" ] || [ -L "$REFERENCE_OUTPUT" ]; then
    echo "Removing existing Cell Ranger reference..."
    rm -rf "$REFERENCE_OUTPUT"
fi

echo "=== Building Cell Ranger Reference (v2 Structural) ==="
echo "Genome: $REF_NAME"
echo "Fasta: $FASTA"
echo "GTF: $GTF"
echo "GTF lines: $(wc -l < $GTF)"
echo "Output directory: $REF_DIR_ABS"

cd "$REF_DIR_ABS"

"$CR_BIN" mkref \
    --genome="$REF_NAME" \
    --fasta="$FASTA" \
    --genes="$GTF" \
    --memgb=60 \
    --nthreads=16

if [ -L "$REFERENCE_OUTPUT" ]; then
    echo "ERROR: Cell Ranger reference path is a symlink, expected a real reference directory: $REFERENCE_OUTPUT"
    exit 1
fi

if [ ! -f "${REFERENCE_OUTPUT}/reference.json" ] || \
   [ ! -f "${REFERENCE_OUTPUT}/genes/genes.gtf.gz" ] || \
   [ ! -f "${REFERENCE_OUTPUT}/star/Genome" ]; then
    echo "ERROR: Cell Ranger mkref finished but usable reference files are missing."
    echo "Expected reference directory: ${REFERENCE_OUTPUT}"
    echo "Martian pipestance directory: ${MKREF_OUTPUT}"
    echo "Reference directory contents:"
    find "$REFERENCE_OUTPUT" -maxdepth 2 -type f 2>/dev/null | sort || true
    echo "Pipestance directory contents:"
    find "$MKREF_OUTPUT" -maxdepth 3 -type f 2>/dev/null | sort || true
    exit 1
fi

echo "Validated Cell Ranger reference: ${REFERENCE_OUTPUT}"
echo "Done: $(date)"
