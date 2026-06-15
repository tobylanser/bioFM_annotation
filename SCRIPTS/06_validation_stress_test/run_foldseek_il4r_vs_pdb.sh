#!/bin/bash
#SBATCH --job-name=foldseek_il4r
#SBATCH --output=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/foldseek_il4r/foldseek_%j.out
#SBATCH --error=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/foldseek_il4r/foldseek_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=03:00:00
#SBATCH --partition=standard

# Foldseek search: lamprey IL4R-axis ligand chain A structures vs PDB100
# Purpose: find nearest structural neighbors for the promoted IL4R-axis hits
# to confirm or refute the "C1q/TNF-like beta-jellyroll" fold claim.
# Outputs: foldseek_il4r_vs_pdb_results.tsv (query, target, TM-score, etc.)

FOLDSEEK=$(conda run -n foldseek_env which foldseek)
WORKDIR=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/foldseek_il4r
QUERY_DIR=/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/RESULTS/sequences
OUTDIR=/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/RESULTS/tables

mkdir -p "$WORKDIR/db" "$WORKDIR/tmp"

# Download PDB100 prebuilt database (compressed structure DB)
echo "Downloading PDB100 foldseek database..."
conda run -n foldseek_env foldseek databases \
  PDB "$WORKDIR/db/pdb" "$WORKDIR/tmp" \
  --threads $SLURM_CPUS_PER_TASK 2>&1

if [ ! -f "$WORKDIR/db/pdb" ]; then
  echo "ERROR: PDB database download failed" >&2
  exit 1
fi

# Create query database from lamprey chain A PDBs
echo "Building query database from lamprey chain A structures..."
conda run -n foldseek_env foldseek createdb \
  "$QUERY_DIR/XP_075910612.1__full_chain_A.pdb" \
  "$QUERY_DIR/XP_075910610.1__mature_chain_A.pdb" \
  "$QUERY_DIR/XP_075910613.1__full_chain_A.pdb" \
  "$WORKDIR/db/lamprey_il4r_queries" \
  --threads $SLURM_CPUS_PER_TASK 2>&1

# Run foldseek easy-search
echo "Running foldseek easy-search..."
conda run -n foldseek_env foldseek easy-search \
  "$WORKDIR/db/lamprey_il4r_queries" \
  "$WORKDIR/db/pdb" \
  "$OUTDIR/foldseek_il4r_vs_pdb_results.tsv" \
  "$WORKDIR/tmp" \
  --threads $SLURM_CPUS_PER_TASK \
  --format-output "query,target,evalue,gapopen,pident,nident,qlen,tlen,alnlen,bits,lddt,qtmscore,ttmscore" \
  -e 0.001 2>&1

echo "Foldseek search completed. Results at $OUTDIR/foldseek_il4r_vs_pdb_results.tsv"

# Summarize top hits per query
python3 - <<'PY'
import pandas as pd, os
f = '/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/RESULTS/tables/foldseek_il4r_vs_pdb_results.tsv'
if not os.path.exists(f):
    print("No results file found")
    exit(1)
cols = ['query','target','evalue','gapopen','pident','nident','qlen','tlen','alnlen','bits','lddt','qtmscore','ttmscore']
df = pd.read_csv(f, sep='\t', names=cols, comment='#')
print(f"Total hits: {len(df)}")
print("\nTop hits per query (by qtmscore):")
top = df.sort_values('qtmscore', ascending=False).groupby('query').head(3)
print(top[['query','target','qtmscore','ttmscore','pident','evalue']].to_string(index=False))
PY
