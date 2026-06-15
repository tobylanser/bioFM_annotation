#!/bin/bash
# Monomer structure prediction for 4 CXCL endogenous candidates.
# Produces standalone PDB files for Foldseek fold-assignment validation.
#
# Manuscript connection:
#   flagship_rescue_validation.tsv rows for CXCL12/CXCL13/PPBP/IL17B
#   currently say "no standalone structure; ESMFold prediction pending".
#   This job fills that gap using ColabFold in monomer mode.
#   Results feed into a subsequent Foldseek run to assign fold class.
#
# Candidates (one SLURM array task per candidate):
#   Task 1: XP_032805983.1__core  -- CXCL12 lamprey candidate (66 aa mature)
#   Task 2: XP_032827944.2__full  -- CXCL13 lamprey candidate (123 aa full)
#   Task 3: XP_032801839.1__core  -- PPBP lamprey candidate (77 aa mature)
#   Task 4: XP_032830734.2__extended -- IL17B calibration control (164 aa)
#
# Usage:
#   sbatch --array=1-4 run_cxcl_monomer_structures.sh
#
#SBATCH --job-name=cxcl_mono_fold
#SBATCH --partition=gpu_preempt
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=01:30:00
#SBATCH --output=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/cxcl_monomer_structures/cxcl_mono_%A_%a.out
#SBATCH --error=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/cxcl_monomer_structures/cxcl_mono_%A_%a.err

set -euo pipefail

echo "========================================"
echo "CXCL monomer structure prediction"
echo "Array task: ${SLURM_ARRAY_TASK_ID}"
echo "Started: $(date)"
echo "========================================"

BASE="/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/chemokine_discovery"
COLABFOLD_BIN="${BASE}/localcolabfold/localcolabfold/colabfold-conda/bin"
COLABFOLD_LIB="${BASE}/localcolabfold/localcolabfold/colabfold-conda/lib"
CANDIDATE_FASTA="${BASE}/data/candidates/v3_structure_tranche_refseq_constructs.faa"
OUTROOT="/dartfs-hpc/scratch/f007z2t/lamprey_annotation/cxcl_monomer_structures"
RESULTS_DIR="/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/RESULTS/sequences"

export LD_LIBRARY_PATH="${COLABFOLD_LIB}:${LD_LIBRARY_PATH:-}"

if [ ! -f "${COLABFOLD_BIN}/colabfold_batch" ]; then
    echo "ERROR: colabfold_batch not found at ${COLABFOLD_BIN}/colabfold_batch" >&2
    exit 1
fi

# Map array task to candidate construct
case "${SLURM_ARRAY_TASK_ID}" in
    1) CONSTRUCT_ID="XP_032805983.1__core" ; DISPLAY_NAME="CXCL12_lamprey_candidate" ;;
    2) CONSTRUCT_ID="XP_032827944.2__full" ; DISPLAY_NAME="CXCL13_lamprey_candidate" ;;
    3) CONSTRUCT_ID="XP_032801839.1__core" ; DISPLAY_NAME="PPBP_lamprey_candidate" ;;
    4) CONSTRUCT_ID="XP_032830734.2__extended" ; DISPLAY_NAME="IL17B_calibration_control" ;;
    *) echo "ERROR: unexpected array task ${SLURM_ARRAY_TASK_ID}" >&2; exit 1 ;;
esac

echo "Construct: ${CONSTRUCT_ID}"
echo "Display name: ${DISPLAY_NAME}"

WORKDIR="${OUTROOT}/${CONSTRUCT_ID}"
mkdir -p "${WORKDIR}"

# Extract single sequence from the construct FASTA
python3 - <<PYEOF
from pathlib import Path

construct_id = "${CONSTRUCT_ID}"
fasta_in = Path("${CANDIDATE_FASTA}")
fasta_out = Path("${WORKDIR}/input.fasta")

found = False
seq_lines = []
in_target = False
with open(fasta_in) as fh:
    for line in fh:
        line = line.rstrip("\n")
        if line.startswith(">"):
            if in_target:
                break
            hdr_id = line[1:].split()[0]
            if hdr_id == construct_id:
                in_target = True
        elif in_target:
            seq_lines.append(line.strip())

if not seq_lines:
    raise SystemExit(f"ERROR: construct {construct_id} not found in {fasta_in}")

with open(fasta_out, "w") as out:
    out.write(f">{construct_id}\n")
    out.write("".join(seq_lines) + "\n")
print(f"Wrote {fasta_out}: {len(''.join(seq_lines))} aa")
PYEOF

echo "Running ColabFold monomer prediction..."
"${COLABFOLD_BIN}/colabfold_batch" \
    "${WORKDIR}/input.fasta" \
    "${WORKDIR}" \
    --num-recycle 3 \
    --num-models 1 \
    --model-type alphafold2_ptm \
    --use-gpu-relax

# Copy best-ranked PDB to RESULTS/sequences for Foldseek.
# ColabFold may skip relaxation, so do not use `ls relaxed missing + unrelaxed`
# under `set -euo pipefail`; that reports a false failure when one glob is absent.
mkdir -p "${RESULTS_DIR}"
BEST_PDB=""
shopt -s nullglob
ranked_pdbs=("${WORKDIR}"/*_relaxed_rank_001*.pdb "${WORKDIR}"/*_unrelaxed_rank_001*.pdb)
shopt -u nullglob
if [ "${#ranked_pdbs[@]}" -gt 0 ]; then
    BEST_PDB="${ranked_pdbs[0]}"
fi
if [ -z "${BEST_PDB}" ]; then
    echo "WARNING: no rank_001 PDB found in ${WORKDIR}" >&2
else
    DEST="${RESULTS_DIR}/${CONSTRUCT_ID}__monomer_chain_A.pdb"
    cp "${BEST_PDB}" "${DEST}"
    echo "Copied best PDB to ${DEST}"
fi

# Extract pLDDT from scores JSON
SCORES_JSON=""
shopt -s nullglob
score_jsons=("${WORKDIR}"/*_scores_rank_001*.json)
shopt -u nullglob
if [ "${#score_jsons[@]}" -gt 0 ]; then
    SCORES_JSON="${score_jsons[0]}"
fi
if [ -n "${SCORES_JSON}" ]; then
    python3 - <<PYEOF2
import json
from pathlib import Path
s = json.loads(Path("${SCORES_JSON}").read_text())
plddt = s.get("plddt", [])
if isinstance(plddt, list) and plddt:
    mean_plddt = sum(plddt) / len(plddt)
else:
    mean_plddt = s.get("plddt", "NA")
print(f"mean pLDDT: {mean_plddt:.1f}" if isinstance(mean_plddt, float) else f"pLDDT: {mean_plddt}")
PYEOF2
fi

echo "========================================"
echo "Done: $(date)"
echo "========================================"
