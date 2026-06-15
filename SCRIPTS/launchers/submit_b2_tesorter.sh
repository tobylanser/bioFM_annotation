#!/bin/bash
#
# B2 TEsorter extension — extends TE characterization to:
#   1. Hub Evo2 loci (394, >=100 aa): b2_hub_evo2.faa
#   2. RefSeq Alignment-dark rescue (4,363): b2_refseq_dark.faa
#
# Both FASTAs are built by b2_prepare_inputs.py.
# Existing scans: rescue_all (6,639 non-hub Evo2), high_plddt (313), assigned_refs (13).
# This job fills the remaining gaps needed for full B2 TE stratification.
#
# Prerequisites:
#   python3 SCRIPTS/analysis/b2_prepare_inputs.py   (builds b2_hub_evo2.faa and b2_refseq_dark.faa)
#
# Submit:
#   sbatch SCRIPTS/launchers/submit_b2_tesorter.sh
#
#SBATCH --job-name=b2_tesorter
#SBATCH --account=free
#SBATCH --partition=standard
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/jackhmmer_b2/logs/b2_te_%j.out
#SBATCH --error=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/jackhmmer_b2/logs/b2_te_%j.err

set -euo pipefail

B2_ROOT=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/jackhmmer_b2
TE_OUT=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/jackhmmer_b2/te_scan
CONDA_ENV="lamprey_masking"

mkdir -p "${TE_OUT}"
cd "${TE_OUT}"

echo "=== B2 TEsorter extension started: $(date) ==="
echo "Output dir: ${TE_OUT}"

# Symlink input FASTAs into working directory
for fa in b2_hub_evo2.faa b2_refseq_dark.faa; do
    if [ ! -f "${TE_OUT}/${fa}" ]; then
        ln -s "${B2_ROOT}/${fa}" "${TE_OUT}/${fa}"
    fi
done

echo ""
echo "=== Scan 1: Hub Evo2 (394 sequences) ==="
conda run -n "${CONDA_ENV}" TEsorter \
    b2_hub_evo2.faa \
    -st prot \
    -db rexdb-metazoa \
    -p "${SLURM_CPUS_PER_TASK}" \
    -pre hub_evo2 \
    -tmp tmp_hub \
    2>&1

echo ""
echo "=== Scan 2: RefSeq dark (4,363 sequences) ==="
conda run -n "${CONDA_ENV}" TEsorter \
    b2_refseq_dark.faa \
    -st prot \
    -db rexdb-metazoa \
    -p "${SLURM_CPUS_PER_TASK}" \
    -pre refseq_dark \
    -tmp tmp_refseq \
    2>&1

echo ""
echo "=== B2 TEsorter done: $(date) ==="
echo "Outputs:"
ls -lh "${TE_OUT}"/*.cls.tsv "${TE_OUT}"/*.dom.tsv 2>/dev/null || \
    ls -lh "${TE_OUT}"/hub_evo2* "${TE_OUT}"/refseq_dark* 2>/dev/null
