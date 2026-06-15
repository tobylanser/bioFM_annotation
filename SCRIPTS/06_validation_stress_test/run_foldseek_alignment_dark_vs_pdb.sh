#!/bin/bash
# Foldseek search: alignment-dark Evo2 monomer structures vs PDB100.
#
# Prerequisite: run_alignment_dark_monomers.sh must complete first.
# Uses the cached PDB100 database from the IL4R/CXCL Foldseek runs.
#
# Manuscript connection:
#   Section S8.7 (jackhmmer baseline): 70% of alignment-dark loci are still-dark
#   after sequence search. This run asks: do any still-dark loci have a detectable
#   structural fold in PDB100? Fold detection without sequence detection would
#   support the structure-as-proxy-for-function hypothesis in the rescue pipeline.
#
# Usage:
#   sbatch run_foldseek_alignment_dark_vs_pdb.sh
#
#SBATCH --job-name=dark_foldseek
#SBATCH --partition=standard
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/alignment_dark_foldseek/logs/foldseek_%j.out
#SBATCH --error=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/alignment_dark_foldseek/logs/foldseek_%j.err

set -euo pipefail

OUTROOT="/dartfs-hpc/scratch/f007z2t/lamprey_annotation/alignment_dark_foldseek"
MANIFEST="${OUTROOT}/manifest.tsv"
PDB_DIR="${OUTROOT}/pdb_outputs"
PDB_DB="/dartfs-hpc/scratch/f007z2t/lamprey_annotation/foldseek_il4r/db/pdb"
RESULTS_RAW="${OUTROOT}/results/foldseek_raw_results.tsv"
RESULTS_DIR="/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/RESULTS/tables"
SUMMARY="${RESULTS_DIR}/foldseek_alignment_dark_vs_pdb_top_hits.tsv"
CATALOG="${RESULTS_DIR}/foldseek_alignment_dark_vs_pdb_catalog.tsv"

mkdir -p "${OUTROOT}/results" "${OUTROOT}/logs" "${RESULTS_DIR}"

if [ ! -f "${PDB_DB}" ]; then
    echo "ERROR: PDB100 database not found at ${PDB_DB}" >&2
    echo "Expected from earlier IL4R/CXCL Foldseek runs." >&2
    exit 1
fi

# ── Verify PDB inputs ─────────────────────────────────────────────────────────
n_pdbs=$(ls "${PDB_DIR}"/*.pdb 2>/dev/null | wc -l)
echo "Found ${n_pdbs} PDB files in ${PDB_DIR}"
if [ "${n_pdbs}" -eq 0 ]; then
    echo "ERROR: no PDB files found. Run run_alignment_dark_monomers.sh first." >&2
    exit 1
fi

# ── Build query database ──────────────────────────────────────────────────────
echo "Building alignment-dark query database..."
conda run -n foldseek_env foldseek createdb \
    "${PDB_DIR}"/*.pdb \
    "${OUTROOT}/results/dark_queries" \
    --threads "${SLURM_CPUS_PER_TASK}"

# ── Foldseek easy-search vs PDB100 ───────────────────────────────────────────
echo "Running Foldseek search vs PDB100..."
conda run -n foldseek_env foldseek easy-search \
    "${OUTROOT}/results/dark_queries" \
    "${PDB_DB}" \
    "${RESULTS_RAW}" \
    "${OUTROOT}/results/tmp" \
    --threads "${SLURM_CPUS_PER_TASK}" \
    --format-output "query,target,evalue,gapopen,pident,nident,qlen,tlen,alnlen,bits,lddt,qtmscore,ttmscore" \
    -e 0.001

echo "Foldseek search complete. Parsing results..."

# ── Parse and summarize results ───────────────────────────────────────────────
python3 - <<'PYEOF'
from pathlib import Path
import pandas as pd, numpy as np

MANIFEST   = Path("/dartfs-hpc/scratch/f007z2t/lamprey_annotation/alignment_dark_foldseek/manifest.tsv")
RESULTS_RAW = Path("/dartfs-hpc/scratch/f007z2t/lamprey_annotation/alignment_dark_foldseek/results/foldseek_raw_results.tsv")
RESULTS_DIR = Path("/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/RESULTS/tables")
SUMMARY     = RESULTS_DIR / "foldseek_alignment_dark_vs_pdb_top_hits.tsv"
CATALOG     = RESULTS_DIR / "foldseek_alignment_dark_vs_pdb_catalog.tsv"

manifest = pd.read_csv(MANIFEST, sep="\t")

cols = ["query","target","evalue","gapopen","pident","nident","qlen","tlen","alnlen","bits","lddt","qtmscore","ttmscore"]
if not RESULTS_RAW.exists() or RESULTS_RAW.stat().st_size == 0:
    print("WARNING: No Foldseek hits found in output.")
    # Write empty catalog
    catalog_rows = []
    for _, r in manifest.iterrows():
        catalog_rows.append({
            "task_id": r["task_id"], "gene_id": r["gene_id"],
            "final_name": r["final_name"], "esm2_score": r["esm2_score"],
            "jackhmmer_status": r["jackhmmer_status"], "seq_length": r["seq_length"],
            "top_hit": None, "qtmscore": 0.0, "ttmscore": 0.0, "pident": 0.0,
            "fold_detected": False, "fold_class": "no_hit",
        })
    pd.DataFrame(catalog_rows).to_csv(CATALOG, sep="\t", index=False)
    raise SystemExit(0)

df = pd.read_csv(RESULTS_RAW, sep="\t", names=cols)

# Build safe_id → gene_id mapping (query file = safe_id__monomer_rank1.pdb)
manifest["safe_id_key"] = manifest["safe_id"].apply(lambda x: x + "__monomer_rank1")
id_map = dict(zip(manifest["safe_id_key"], manifest["gene_id"]))
final_map = dict(zip(manifest["safe_id_key"], manifest["final_name"]))
status_map = dict(zip(manifest["safe_id_key"], manifest["jackhmmer_status"]))
score_map  = dict(zip(manifest["safe_id_key"], manifest["esm2_score"]))
len_map    = dict(zip(manifest["safe_id_key"], manifest["seq_length"]))
tid_map    = dict(zip(manifest["safe_id_key"], manifest["task_id"]))

df["query_key"] = df["query"].apply(lambda q: Path(q).stem)
df["gene_id"]   = df["query_key"].map(id_map)

# Top hit per query
top = df.sort_values(["query","qtmscore","bits"], ascending=[True,False,False]).groupby("query").first().reset_index()

# Catalog: one row per locus (including those with no hits)
catalog_rows = []
for _, r in manifest.iterrows():
    qkey = r["safe_id"] + "__monomer_rank1"
    row_top = top[top["query_key"] == qkey]
    if not row_top.empty:
        t = row_top.iloc[0]
        qtm = float(t["qtmscore"])
        catalog_rows.append({
            "task_id": r["task_id"], "gene_id": r["gene_id"],
            "final_name": r["final_name"], "esm2_score": r["esm2_score"],
            "jackhmmer_status": r["jackhmmer_status"], "seq_length": r["seq_length"],
            "top_hit": t["target"], "qtmscore": round(qtm, 4),
            "ttmscore": round(float(t["ttmscore"]), 4),
            "pident": round(float(t["pident"]), 1),
            "evalue": t["evalue"], "lddt": round(float(t["lddt"]), 3),
            "fold_detected": qtm >= 0.5,
            "fold_class": "chemokine_or_known" if qtm >= 0.5 else ("weak_hit" if qtm >= 0.3 else "no_fold"),
        })
    else:
        catalog_rows.append({
            "task_id": r["task_id"], "gene_id": r["gene_id"],
            "final_name": r["final_name"], "esm2_score": r["esm2_score"],
            "jackhmmer_status": r["jackhmmer_status"], "seq_length": r["seq_length"],
            "top_hit": None, "qtmscore": 0.0, "ttmscore": 0.0, "pident": 0.0,
            "evalue": None, "lddt": None,
            "fold_detected": False, "fold_class": "no_hit",
        })

cat_df = pd.DataFrame(catalog_rows)
cat_df.to_csv(CATALOG, sep="\t", index=False)
print(f"Catalog written: {CATALOG}  ({len(cat_df)} rows)")

# Summary table
top_hits = cat_df[cat_df["qtmscore"] > 0].sort_values("qtmscore", ascending=False).head(20)
top_hits.to_csv(SUMMARY, sep="\t", index=False)

# Print stats
n_total  = len(cat_df)
n_fold   = int(cat_df["fold_detected"].sum())
n_weak   = int((cat_df["qtmscore"] >= 0.3).sum()) - n_fold
n_none   = n_total - n_fold - n_weak
print(f"\n=== Fold-detection summary (n={n_total} loci) ===")
print(f"  Fold detected (qtmscore >= 0.5): {n_fold}/{n_total} ({100*n_fold/n_total:.1f}%)")
print(f"  Weak hit (0.3-0.5):              {n_weak}/{n_total} ({100*n_weak/n_total:.1f}%)")
print(f"  No fold (< 0.3 or no hit):       {n_none}/{n_total} ({100*n_none/n_total:.1f}%)")
if n_fold > 0:
    print(f"\nTop fold hits (qtmscore >= 0.5):")
    print(cat_df[cat_df["fold_detected"]][["gene_id","final_name","qtmscore","top_hit","pident"]].to_string(index=False))
PYEOF

echo "========================================"
echo "Foldseek alignment-dark catalog complete: $(date)"
echo "========================================"
