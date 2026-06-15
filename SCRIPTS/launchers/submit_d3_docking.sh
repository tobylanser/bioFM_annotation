#!/bin/bash
#
# D3 — CXCR5 docking seed expansion: 21 tasks (20 pairs + 1 positive control).
#
# Pairs 1-20: 4 candidates x 5 receptors at 10 seeds each.
# Task 21: positive control — human CXCL12 + human CXCR4 (PDB 3OE0; known complex).
#          This calibrates ColabFold multimer against a ground-truth structure and
#          verifies the pipeline produces interpretable iPTM for a true binder.
#
# Two-stage strategy:
#   Stage 1: submit --array=1-21 (all pairs + pos ctrl at 10 seeds)
#   Stage 2: after results, re-submit borderline pairs (CXCL12/CD14 and others
#             where on-axis/off-axis delta < 0.25) at 25 seeds:
#             sbatch --array=<ids> ... (with N_SEEDS=25 override)
#
# P-value: empirical, computed by d3_collate_docking.py after Stage 1 completes.
#   Null = off-axis iPTM distribution for the same candidate.
#   Test = on-axis iPTM distribution.
#   Statistic: Mann-Whitney U (one-tailed, on-axis > off-axis).
#   Gate: p < 0.10 AND on-axis mean > 0.50 AND delta_mean > 0.15.
#
# ColabFold: alphafold2_multimer_v3, --num-recycle 3, --num-seeds 10.
#
# Submit:
#   sbatch --array=1-21 SCRIPTS/launchers/submit_d3_docking.sh
#
#SBATCH --job-name=d3_docking
#SBATCH --account=free
#SBATCH --partition=gpu_preempt
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=04:00:00
#SBATCH --output=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/cxcr5_docking_d3/logs/%A_%a.out
#SBATCH --error=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/cxcr5_docking_d3/logs/%A_%a.err

set -euo pipefail

CHEMOKINE_BASE="/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/chemokine_discovery"
CF_ROOT="${CHEMOKINE_BASE}/localcolabfold/localcolabfold"
CF_BIN="${CF_ROOT}/colabfold-conda/bin/colabfold_batch"
CAND_FASTA="${CHEMOKINE_BASE}/data/candidates/v3_structure_tranche_refseq_constructs.faa"
OUTROOT="/dartfs-hpc/scratch/f007z2t/lamprey_annotation/cxcr5_docking_d3"
N_SEEDS="${D3_N_SEEDS:-10}"   # override: D3_N_SEEDS=25 sbatch --array=<borderline> ...

mkdir -p "${OUTROOT}/logs"

export PATH="${CF_ROOT}/colabfold-conda/bin:${PATH}"
export LD_LIBRARY_PATH="${CF_ROOT}/colabfold-conda/lib:${LD_LIBRARY_PATH:-}"
export LD_PRELOAD="${CF_ROOT}/colabfold-conda/lib/libstdc++.so.6"

if [ ! -x "${CF_BIN}" ]; then
    echo "ERROR: colabfold_batch not found: ${CF_BIN}" >&2
    exit 1
fi

declare -A RECEPTOR_FASTA
RECEPTOR_FASTA["CXCR5_lamprey_full"]="${CHEMOKINE_BASE}/data/bait/lamprey_CXCR5_full.fasta"
RECEPTOR_FASTA["CD14__XP_075912310_1"]="${CHEMOKINE_BASE}/data/bait/generated_receptors/CD14__XP_075912310_1.fasta"
RECEPTOR_FASTA["IFNAR2__XP_032827968_1"]="${CHEMOKINE_BASE}/data/bait/generated_receptors/IFNAR2__XP_032827968_1.fasta"
RECEPTOR_FASTA["CCR7_zebrafish"]="${CHEMOKINE_BASE}/data/bait/zebrafish_CCR7_ECD.fasta"
RECEPTOR_FASTA["CD83__XP_032837189_1"]="${CHEMOKINE_BASE}/data/bait/generated_receptors/CD83__XP_032837189_1.fasta"

declare -A CAND_DISPLAY
CAND_DISPLAY["XP_032805983.1__core"]="CXCL12"
CAND_DISPLAY["XP_032827944.2__full"]="CXCL13"
CAND_DISPLAY["XP_032801839.1__core"]="PPBP"
CAND_DISPLAY["XP_032801840.1__full"]="CXCL8-like"

CAND_KEYS=("XP_032805983.1__core" "XP_032827944.2__full" "XP_032801839.1__core" "XP_032801840.1__full")
REC_KEYS=("CXCR5_lamprey_full" "CD14__XP_075912310_1" "IFNAR2__XP_032827968_1" "CCR7_zebrafish" "CD83__XP_032837189_1")

echo "============================================"
echo "D3 docking — task ${SLURM_ARRAY_TASK_ID} / N_SEEDS=${N_SEEDS}"
echo "Started: $(date)"
echo "============================================"

# ── Task 21: positive control ────────────────────────────────────────────────
if [ "${SLURM_ARRAY_TASK_ID}" -eq 21 ]; then
    echo "POSITIVE CONTROL: human CXCL12 (P10145, aa24-93 mature) + human CXCR4 (P61073)"
    echo "Ground truth: PDB 3OE0 (CXCL12/CXCR4 crystal complex)"
    PAIR_LABEL="pos_ctrl__hCXCL12_vs_hCXCR4"
    WORKDIR="${OUTROOT}/${PAIR_LABEL}"
    mkdir -p "${WORKDIR}"

    # Human CXCL12 mature + human CXCR4 full-length sequences (UniProt P10145 / P61073)
    # Written inline — no external FASTA dependency for this control
    python3 - <<PYEOF
from pathlib import Path

workdir = Path("${WORKDIR}")
pair_label = "${PAIR_LABEL}"

# Human CXCL12 alpha mature chain (P10145, aa24-93): canonical chemokine fold benchmark
hCXCL12 = ("KPVSLSYRCPCRFFESHVARANVKHLKILNTPNCALQIVARLKNNNRQVCIDPKLKWIQEYLEKALNK")
# Human CXCR4 (P61073, full 352 aa GPCR)
hCXCR4 = (
    "MEGISIYTSDNYTEEMGSGDYDSMKEPCFREENANFNKIFLPTIYSIIFLTGIVGNGLVILVMGYQKKLR"
    "SMTDKYRLHLSVADLLFVITLPFWAVDAVANWYFGNFLCKAVHVIYTVNLYSSVLILAFISLDRYLAIVH"
    "ATNSQRPRKLLAEKVVYVGVWIPALLLTIPDFIFANVSEADDRYICDRFYPNDLWVVVFQFQHIMVGLIL"
    "PGIVILSCYCIIISKLSHSKGHQKRKALKTTVILILAFFACWLPYYIGISIDSFILLEIIKQGCEFENTV"
    "HKWISITEALAFFHCCLNPILYAFLGAKFKTSAQHALTSVSRGSSLKILSKGKRGGHSSVSTESESSSFH"
    "SS"
)
combined = f"{hCXCL12}:{hCXCR4}"
out = workdir / "multimer_input.fasta"
out.write_text(f">{pair_label}\n{combined}\n")
print(f"Wrote pos ctrl FASTA: {out}")
print(f"  hCXCL12 mature: {len(hCXCL12)} aa")
print(f"  hCXCR4 full:    {len(hCXCR4)} aa")
PYEOF

    "${CF_BIN}" \
        "${WORKDIR}/multimer_input.fasta" \
        "${WORKDIR}" \
        --num-recycle 3 \
        --num-models 1 \
        --num-seeds "${N_SEEDS}" \
        --model-type alphafold2_multimer_v3 \
        --use-gpu-relax

    python3 - <<PYEOF
import json, glob, statistics, sys
from pathlib import Path

workdir = Path("${WORKDIR}")
scores_files = [f for f in sorted(workdir.glob("*.json")) if "_scores_rank_" in f.name]
iptm_vals = []
for sf in scores_files:
    try:
        d = json.loads(Path(sf).read_text())
        v = d.get("iptm", d.get("iptm+ptm"))
        if v is not None:
            iptm_vals.append(float(v))
    except Exception as e:
        print(f"  WARNING {sf}: {e}", file=sys.stderr)
if iptm_vals:
    print(f"\nPos ctrl (hCXCL12/hCXCR4) iPTM: mean={statistics.mean(iptm_vals):.3f}  "
          f"best={max(iptm_vals):.3f}  n={len(iptm_vals)}")
    print("Expected: ~0.60-0.75 for a true chemokine-GPCR complex in ColabFold multimer v3.")
    print("If iPTM <0.50, ColabFold is not correctly calling this known true binder —")
    print("  all on-axis iPTM values should be interpreted with extreme caution.")
    summary = workdir / "d3_iptm_summary.tsv"
    summary.write_text(
        "candidate_key\tcandidate_name\treceptor\tiptm_mean\tiptm_std\tiptm_best\tn_seeds\n"
        f"pos_ctrl__hCXCL12\thCXCL12_mature\thCXCR4_full\t"
        f"{statistics.mean(iptm_vals):.4f}\t"
        f"{(statistics.stdev(iptm_vals) if len(iptm_vals)>1 else 0.0):.4f}\t"
        f"{max(iptm_vals):.4f}\t{len(iptm_vals)}\n"
    )
else:
    print("WARNING: no iPTM scores extracted from pos ctrl")
PYEOF
    echo "Positive control done: $(date)"
    exit 0
fi

# ── Tasks 1-20: candidate × receptor pairs ───────────────────────────────────
TASK_IDX=$((SLURM_ARRAY_TASK_ID - 1))
CAND_IDX=$((TASK_IDX / ${#REC_KEYS[@]}))
REC_IDX=$((TASK_IDX  % ${#REC_KEYS[@]}))
CAND_ID="${CAND_KEYS[$CAND_IDX]}"
REC_ID="${REC_KEYS[$REC_IDX]}"
CAND_NAME="${CAND_DISPLAY[$CAND_ID]}"

echo "Candidate: ${CAND_ID} (${CAND_NAME})"
echo "Receptor:  ${REC_ID}"

REC_FA="${RECEPTOR_FASTA[$REC_ID]}"
if [ ! -f "${REC_FA}" ]; then
    echo "ERROR: receptor FASTA missing: ${REC_FA}" >&2
    exit 1
fi

PAIR_LABEL="${CAND_ID}_vs_${REC_ID}"
WORKDIR="${OUTROOT}/${PAIR_LABEL}"
mkdir -p "${WORKDIR}"

python3 - <<PY
from pathlib import Path
from Bio import SeqIO

cand_id    = "${CAND_ID}"
cand_fa    = Path("${CAND_FASTA}")
rec_fa     = Path("${REC_FA}")
out_fa     = Path("${WORKDIR}/multimer_input.fasta")
pair_label = "${PAIR_LABEL}"

cand_seq = None
for rec in SeqIO.parse(cand_fa, "fasta"):
    if rec.id == cand_id:
        cand_seq = str(rec.seq)
        break
if cand_seq is None:
    raise ValueError(f"Candidate {cand_id!r} not found in {cand_fa}")

rec_seqs = list(SeqIO.parse(rec_fa, "fasta"))
if not rec_seqs:
    raise ValueError(f"Empty receptor FASTA: {rec_fa}")
rec_seq = str(rec_seqs[0].seq)

combined = f"{cand_seq}:{rec_seq}"
out_fa.write_text(f">{pair_label}\n{combined}\n")
print(f"Wrote multimer FASTA: {out_fa}  candidate={len(cand_seq)} aa  receptor={len(rec_seq)} aa")
PY

echo "Running ColabFold multimer (${N_SEEDS} seeds) ..."
"${CF_BIN}" \
    "${WORKDIR}/multimer_input.fasta" \
    "${WORKDIR}" \
    --num-recycle 3 \
    --num-models 1 \
    --num-seeds "${N_SEEDS}" \
    --model-type alphafold2_multimer_v3 \
    --use-gpu-relax

python3 - <<PY
import json, glob, statistics, sys
from pathlib import Path

workdir    = Path("${WORKDIR}")
pair       = "${PAIR_LABEL}"
cand_name  = "${CAND_NAME}"
rec_id     = "${REC_ID}"

scores_files = [f for f in sorted(workdir.glob("*.json")) if "_scores_rank_" in f.name]
iptm_vals = []
for sf in scores_files:
    try:
        data = json.loads(Path(sf).read_text())
        v = data.get("iptm", data.get("iptm+ptm"))
        if v is not None:
            iptm_vals.append(float(v))
    except Exception as e:
        print(f"  WARNING {sf}: {e}")

if not iptm_vals:
    print(f"WARNING: no iPTM scores in {workdir}")
    sys.exit(0)

mu  = statistics.mean(iptm_vals)
std = statistics.stdev(iptm_vals) if len(iptm_vals) > 1 else 0.0
print(f"\nD3 iPTM  {cand_name} vs {rec_id}: mean={mu:.4f} std={std:.4f} "
      f"best={max(iptm_vals):.4f} n={len(iptm_vals)}")

summary_file = workdir / "d3_iptm_summary.tsv"
summary_file.write_text(
    "candidate_key\tcandidate_name\treceptor\tiptm_mean\tiptm_std\tiptm_best\tn_seeds\n"
    f"{pair.split('_vs_')[0]}\t{cand_name}\t{rec_id}\t"
    f"{mu:.4f}\t{std:.4f}\t{max(iptm_vals):.4f}\t{len(iptm_vals)}\n"
)
PY

echo "D3 task ${SLURM_ARRAY_TASK_ID} done: $(date)"
