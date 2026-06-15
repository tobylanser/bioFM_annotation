#!/bin/bash
#
# TE characterization of A1 rescue set via TEsorter (RExDB-metazoa HMMs).
#
# Runs three scans:
#   1. rescue_high_plddt.faa  — 313 high-pLDDT loci (quick, ~minutes)
#   2. rescue_all.faa         — 6,639 full rescue set (~1-2h)
#   3. assigned_refs_refseq.faa — 13 assigned reference XP_ proteins
#
# TEsorter with -st prot -db rexdb-metazoa scans protein sequences against
# RExDB metazoan TE HMM profiles (RT, INT/RVE, GAG, TIR, etc.) and outputs
# per-sequence domain hits and classification.
#
# Output structure:
#   te_scan/{prefix}.cls.tsv  — per-sequence TE domain classification
#   te_scan/{prefix}.dom.tsv  — per-domain HMM hits
#
#SBATCH --job-name=te_scan
#SBATCH --account=free
#SBATCH --partition=standard
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=03:00:00
#SBATCH --output=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/a1_calibration/logs/te_scan_%j.out
#SBATCH --error=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/a1_calibration/logs/te_scan_%j.err

set -euo pipefail

TE_DIR="/dartfs-hpc/scratch/f007z2t/lamprey_annotation/a1_calibration/te_scan"
CONDA_ENV="lamprey_masking"

echo "=== TE scan started: $(date) ==="
echo "TEsorter version:"
conda run -n ${CONDA_ENV} TEsorter --version 2>/dev/null || true

cd "${TE_DIR}"

# 1. High-pLDDT subset (fastest — run first for a quick answer)
echo ""
echo "=== Scan 1: rescue_high_plddt.faa (313 sequences) ==="
conda run -n ${CONDA_ENV} TEsorter \
    rescue_high_plddt.faa \
    -st prot \
    -db rexdb-metazoa \
    -p ${SLURM_CPUS_PER_TASK} \
    -pre high_plddt \
    -tmp tmp_high \
    2>&1

echo ""
echo "=== Scan 2: assigned_refs_refseq.faa (13 sequences) ==="
conda run -n ${CONDA_ENV} TEsorter \
    assigned_refs_refseq.faa \
    -st prot \
    -db rexdb-metazoa \
    -p ${SLURM_CPUS_PER_TASK} \
    -pre assigned_refs \
    -tmp tmp_assigned \
    2>&1

echo ""
echo "=== Scan 3: rescue_all.faa (6,639 sequences) ==="
conda run -n ${CONDA_ENV} TEsorter \
    rescue_all.faa \
    -st prot \
    -db rexdb-metazoa \
    -p ${SLURM_CPUS_PER_TASK} \
    -pre rescue_all \
    -tmp tmp_all \
    2>&1

echo ""
echo "=== TE scan done: $(date) ==="
echo "Outputs in: ${TE_DIR}"
ls -lh ${TE_DIR}/*.cls.tsv ${TE_DIR}/*.dom.tsv 2>/dev/null || ls -lh ${TE_DIR}/high_plddt* ${TE_DIR}/assigned_refs* ${TE_DIR}/rescue_all* 2>/dev/null
