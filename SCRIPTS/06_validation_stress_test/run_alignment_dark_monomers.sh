#!/bin/bash
# ColabFold monomer structure prediction for the alignment-dark Foldseek catalog.
#
# Runs ColabFold on 38 alignment-dark Evo2 loci (jackhmmer dark sample,
# sequences >= 50 aa, truncated at 1022 aa for very long ORFs).
# Outputs one PDB per locus for downstream Foldseek vs PDB100.
#
# Manuscript connection:
#   Section S8.7 jackhmmer baseline shows 70% of alignment-dark loci remain
#   dark after sequence search. This run asks the complementary fold question:
#   what fraction have a detectable structural fold in PDB100?
#
# Prerequisites:
#   Run prep_alignment_dark_foldseek_seqs.py first to generate:
#     /dartfs-hpc/scratch/f007z2t/lamprey_annotation/alignment_dark_foldseek/inputs/
#     /dartfs-hpc/scratch/f007z2t/lamprey_annotation/alignment_dark_foldseek/manifest.tsv
#
# Usage:
#   sbatch --array=1-38 run_alignment_dark_monomers.sh
#
#SBATCH --job-name=dark_mono
#SBATCH --partition=gpu_preempt
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/alignment_dark_foldseek/logs/dark_mono_%A_%a.out
#SBATCH --error=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/alignment_dark_foldseek/logs/dark_mono_%A_%a.err

set -euo pipefail

echo "========================================"
echo "Alignment-dark ColabFold monomer"
echo "Array task: ${SLURM_ARRAY_TASK_ID}"
echo "Started: $(date)"
echo "========================================"

OUTROOT="/dartfs-hpc/scratch/f007z2t/lamprey_annotation/alignment_dark_foldseek"
MANIFEST="${OUTROOT}/manifest.tsv"
INPUT_DIR="${OUTROOT}/inputs"
RESULTS_DIR="${OUTROOT}/pdb_outputs"
COLABFOLD_BASE="/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/chemokine_discovery/localcolabfold/localcolabfold"
COLABFOLD_BIN="${COLABFOLD_BASE}/colabfold-conda/bin"
COLABFOLD_LIB="${COLABFOLD_BASE}/colabfold-conda/lib"

mkdir -p "${RESULTS_DIR}" "${OUTROOT}/logs"

export LD_LIBRARY_PATH="${COLABFOLD_LIB}:${LD_LIBRARY_PATH:-}"

if [ ! -f "${COLABFOLD_BIN}/colabfold_batch" ]; then
    echo "ERROR: colabfold_batch not found at ${COLABFOLD_BIN}" >&2
    exit 1
fi

# ── Resolve task → gene_id and fasta ─────────────────────────────────────────
TASK="${SLURM_ARRAY_TASK_ID}"
FASTA_PATH=$(awk -F'\t' -v t="${TASK}" 'NR>1 && $1==t {print $8}' "${MANIFEST}")
GENE_ID=$(awk -F'\t' -v t="${TASK}" 'NR>1 && $1==t {print $2}' "${MANIFEST}")
SAFE_ID=$(awk -F'\t' -v t="${TASK}" 'NR>1 && $1==t {print $3}' "${MANIFEST}")
FINAL_NAME=$(awk -F'\t' -v t="${TASK}" 'NR>1 && $1==t {print $4}' "${MANIFEST}")

if [ -z "${FASTA_PATH}" ]; then
    echo "ERROR: task ${TASK} not found in manifest" >&2
    exit 1
fi

echo "Gene ID: ${GENE_ID}"
echo "Final name: ${FINAL_NAME}"
echo "FASTA: ${FASTA_PATH}"

WORKDIR="${OUTROOT}/work/${SAFE_ID}"
mkdir -p "${WORKDIR}"

# ── ColabFold monomer prediction ──────────────────────────────────────────────
echo "Running ColabFold monomer..."
"${COLABFOLD_BIN}/colabfold_batch" \
    "${FASTA_PATH}" \
    "${WORKDIR}" \
    --num-recycle 3 \
    --num-models 1 \
    --model-type alphafold2_ptm \
    --use-gpu-relax

# ── Copy best PDB to pdb_outputs/ ────────────────────────────────────────────
shopt -s nullglob
ranked_pdbs=("${WORKDIR}"/*_relaxed_rank_001*.pdb "${WORKDIR}"/*_unrelaxed_rank_001*.pdb)
shopt -u nullglob
if [ "${#ranked_pdbs[@]}" -gt 0 ]; then
    BEST_PDB="${ranked_pdbs[0]}"
    DEST="${RESULTS_DIR}/${SAFE_ID}__monomer_rank1.pdb"
    cp "${BEST_PDB}" "${DEST}"
    echo "Copied best PDB: ${DEST}"
else
    echo "WARNING: no rank_001 PDB found in ${WORKDIR}" >&2
fi

# ── Extract pLDDT ─────────────────────────────────────────────────────────────
shopt -s nullglob
score_jsons=("${WORKDIR}"/*_scores_rank_001*.json)
shopt -u nullglob
if [ "${#score_jsons[@]}" -gt 0 ]; then
    python3 - <<PYEOF
import json; from pathlib import Path
s = json.loads(Path("${score_jsons[0]}").read_text())
plddt = s.get("plddt", [])
if isinstance(plddt, list) and plddt:
    print(f"mean pLDDT: {sum(plddt)/len(plddt):.1f}  ptm: {s.get('ptm','NA'):.3f}")
PYEOF
fi

echo "========================================"
echo "Done: $(date)"
echo "========================================"
