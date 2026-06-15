#!/bin/bash
#
# A1 calibration — Foldseek vs PDB100 for all ESMFold outputs.
#
# Prerequisites:
#   submit_a1_esmfold.sh array must complete first.
#
# Submit:
#   sbatch SCRIPTS/launchers/submit_a1_foldseek.sh
#
# The script:
#   1. Collects all rank-001 PDB files from esmfold_outputs/
#   2. Builds a Foldseek query database
#   3. Runs easy-search vs PDB100 (qtmscore ≥ 0.5 = same fold)
#   4. Saves raw TSV to a1_calibration/foldseek/foldseek_raw.tsv
#
#SBATCH --job-name=a1_foldseek
#SBATCH --account=free
#SBATCH --partition=standard
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --output=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/a1_calibration/logs/foldseek_%j.out
#SBATCH --error=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/a1_calibration/logs/foldseek_%j.err

set -euo pipefail

A1_ROOT="/dartfs-hpc/scratch/f007z2t/lamprey_annotation/a1_calibration"
PDB_DB="/dartfs-hpc/scratch/f007z2t/lamprey_annotation/foldseek_il4r/db/pdb"
FS_OUT="${A1_ROOT}/foldseek"
RAW_TSV="${FS_OUT}/foldseek_raw.tsv"
QUERY_DB="${FS_OUT}/query_db"
TMP_DIR="${FS_OUT}/tmp"

mkdir -p "${FS_OUT}" "${TMP_DIR}"

echo "============================================"
echo "A1 Foldseek vs PDB100"
echo "Started: $(date)"
echo "============================================"

if [ ! -f "${PDB_DB}" ]; then
    echo "ERROR: PDB100 database not found at ${PDB_DB}" >&2
    exit 1
fi

# Collect rank-001 PDB files from all batch output dirs into a flat staging dir
# (avoids ARG_MAX limit when passing thousands of paths to foldseek createdb)
PDB_STAGING="${FS_OUT}/pdb_staging"
mkdir -p "${PDB_STAGING}"

echo "Staging rank-001 PDB files..."
find "${A1_ROOT}/esmfold_outputs" -type f -name "*rank_001*.pdb" \
    -exec cp {} "${PDB_STAGING}/" \;

N_PDBS=$(ls "${PDB_STAGING}"/*.pdb 2>/dev/null | wc -l)
echo "Staged ${N_PDBS} rank-001 PDB files"

if [ "${N_PDBS}" -eq 0 ]; then
    echo "ERROR: no PDB files found. Run submit_a1_esmfold.sh first." >&2
    exit 1
fi

# Build query database from staged PDB directory
echo "Building Foldseek query database..."
conda run -n foldseek_env foldseek createdb \
    "${PDB_STAGING}" \
    "${QUERY_DB}" \
    --threads "${SLURM_CPUS_PER_TASK}"

# Run Foldseek easy-search vs PDB100
echo "Running Foldseek easy-search vs PDB100..."
conda run -n foldseek_env foldseek easy-search \
    "${QUERY_DB}" \
    "${PDB_DB}" \
    "${RAW_TSV}" \
    "${TMP_DIR}" \
    --threads "${SLURM_CPUS_PER_TASK}" \
    --format-output "query,target,evalue,gapopen,pident,nident,qlen,tlen,alnlen,bits,lddt,qtmscore,ttmscore" \
    -e 0.001

echo "Raw results: ${RAW_TSV}"
N_HITS=$(wc -l < "${RAW_TSV}" 2>/dev/null || echo 0)
echo "Total Foldseek hits: ${N_HITS}"

echo "============================================"
echo "A1 Foldseek done: $(date)"
echo "Next: python3 SCRIPTS/analysis/a1_collate_results.py --pdb-root esmfold_outputs"
echo "============================================"
