#!/bin/bash
#SBATCH --job-name=foldseek_cxcl
#SBATCH --output=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/foldseek_cxcl/foldseek_%j.out
#SBATCH --error=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/foldseek_cxcl/foldseek_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=01:30:00
#SBATCH --partition=standard

# Foldseek search: CXCL endogenous-candidate monomer structures vs PDB.
# Uses the PDB database cached by the IL4R Foldseek run.

set -euo pipefail

WORKDIR=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/foldseek_cxcl
PDB_DB=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/foldseek_il4r/db/pdb
QUERY_DIR=/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/RESULTS/sequences
OUTDIR=/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/RESULTS/tables

mkdir -p "$WORKDIR/db" "$WORKDIR/tmp" "$OUTDIR"

if [ ! -f "${PDB_DB}" ]; then
  echo "ERROR: cached Foldseek PDB database not found at ${PDB_DB}" >&2
  echo "Run SCRIPTS/06_validation_stress_test/run_foldseek_il4r_vs_pdb.sh first or download the database." >&2
  exit 1
fi

queries=(
  "${QUERY_DIR}/XP_032805983.1__core__monomer_chain_A.pdb"
  "${QUERY_DIR}/XP_032827944.2__full__monomer_chain_A.pdb"
  "${QUERY_DIR}/XP_032801839.1__core__monomer_chain_A.pdb"
  "${QUERY_DIR}/XP_032830734.2__extended__monomer_chain_A.pdb"
)

for q in "${queries[@]}"; do
  if [ ! -s "$q" ]; then
    echo "ERROR: missing query PDB: $q" >&2
    exit 1
  fi
done

echo "Building CXCL monomer query database..."
conda run -n foldseek_env foldseek createdb \
  "${queries[@]}" \
  "$WORKDIR/db/cxcl_monomer_queries" \
  --threads "$SLURM_CPUS_PER_TASK" 2>&1

echo "Running Foldseek against cached PDB database..."
conda run -n foldseek_env foldseek easy-search \
  "$WORKDIR/db/cxcl_monomer_queries" \
  "$PDB_DB" \
  "$OUTDIR/foldseek_cxcl_monomers_vs_pdb_results.tsv" \
  "$WORKDIR/tmp" \
  --threads "$SLURM_CPUS_PER_TASK" \
  --format-output "query,target,evalue,gapopen,pident,nident,qlen,tlen,alnlen,bits,lddt,qtmscore,ttmscore" \
  -e 0.001 2>&1

python3 - <<'PY'
from pathlib import Path
import pandas as pd

result = Path("/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/RESULTS/tables/foldseek_cxcl_monomers_vs_pdb_results.tsv")
summary = Path("/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/RESULTS/tables/foldseek_cxcl_monomers_vs_pdb_top_hits.tsv")
cols = ["query", "target", "evalue", "gapopen", "pident", "nident", "qlen", "tlen", "alnlen", "bits", "lddt", "qtmscore", "ttmscore"]
if not result.exists() or result.stat().st_size == 0:
    raise SystemExit(f"ERROR: no Foldseek hits written to {result}")
df = pd.read_csv(result, sep="\t", names=cols, comment="#")
top = df.sort_values(["query", "qtmscore", "bits"], ascending=[True, False, False]).groupby("query").head(5)
top.to_csv(summary, sep="\t", index=False)
print(f"Total hits: {len(df)}")
print(f"Top-hit summary: {summary}")
print(top[["query", "target", "qtmscore", "ttmscore", "pident", "evalue"]].to_string(index=False))
PY

echo "Foldseek CXCL monomer search completed."
