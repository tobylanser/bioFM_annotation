#!/bin/bash
#SBATCH --job-name=diamond_seqid
#SBATCH --account=free
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/logs/diamond_seqid_%j.log

# Get real sequence identities for Figure 1A
# This will show the TRUE twilight zone: <30% sequence identity but >96% structural similarity

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../configs/lamprey_paths.sh"

HOME_DIR="${PROJECT_HOME}"
SCRATCH_DIR="${PROJECT_SCRATCH}"
OUTPUT_DIR="$HOME_DIR/RESULTS/data"

mkdir -p $OUTPUT_DIR/diamond
mkdir -p $HOME_DIR/logs

cd $SCRATCH_DIR

# ── STEP 1: Extract lamprey protein sequences ──
echo "=== Extracting lamprey proteins ==="
date

python3 << 'EOF'
import pandas as pd
import os

SCRATCH = os.environ["PROJECT_SCRATCH"]
HOME = os.environ["PROJECT_HOME"]
COMBINED_FASTA = f"{HOME}/RESULTS/final_annotation/ensembl_plus_evo2.fasta"

print(f"Reading {COMBINED_FASTA}...")

# Load consensus CSVs to get the EXACT IDs to keep
df_ens = pd.read_csv(f"{SCRATCH}/final_annotation/ensembl_consensus_annotation.csv")
df_evo = pd.read_csv(f"{SCRATCH}/final_annotation/evo2_consensus_annotation.csv")
df_evo_hc = df_evo[df_evo['confidence'] == 'High']

ensembl_names = set(df_ens['final_name'].dropna().str.upper())
df_evo_novel = df_evo_hc[~df_evo_hc['final_name'].str.upper().isin(ensembl_names)]

valid_ids = set(df_ens['ensembl_id'].dropna()).union(set(df_evo_novel['braker_id'].dropna()))

print(f"Valid Ensembl IDs: {len(df_ens)}")
print(f"Valid Evo2 Novel IDs: {len(df_evo_novel)}")
print(f"Total target sequences: {len(valid_ids)}")

out_fasta = f"{HOME}/lamprey_combined_proteins.fasta"
kept = 0
with open(COMBINED_FASTA, 'r') as fin, open(out_fasta, 'w') as fout:
    write_flag = False
    for line in fin:
        if line.startswith(">"):
            seq_id = line[1:].split()[0]
            if seq_id in valid_ids:
                write_flag = True
                fout.write(line)
                kept += 1
            else:
                write_flag = False
        elif write_flag:
            fout.write(line)

print(f"Successfully extracted {kept} sequences to {out_fasta}")
EOF

echo ""
echo "=== Checking DIAMOND ==="

# Try loading DIAMOND module
if command -v module &> /dev/null; then
    module load diamond 2>/dev/null || echo "No DIAMOND module, will try system install"
fi

# Check if DIAMOND is available
if ! command -v diamond &> /dev/null; then
    echo "Installing DIAMOND locally..."
    cd $HOME_DIR
    wget https://github.com/bbuchfink/diamond/releases/download/v2.1.9/diamond-linux64.tar.gz
    tar xzf diamond-linux64.tar.gz
    export PATH=$HOME_DIR:$PATH
fi

diamond version

# ── STEP 2: Build DIAMOND database from human proteome ──
echo ""
echo "=== Building DIAMOND database ==="
date

HUMAN_FASTA="${PROJECT_LAB}/validation_stress_test/human_reference/human_proteome.fasta"
DIAMOND_DB="$OUTPUT_DIR/diamond/human_proteome.dmnd"

diamond makedb \
    --in $HUMAN_FASTA \
    --db $DIAMOND_DB \
    --threads 4

echo "✓ Database created: $DIAMOND_DB"

# ── STEP 3: Run DIAMOND BLASTP ──
echo ""
echo "=== Running DIAMOND BLASTP ==="
date

LAMPREY_FASTA="$HOME_DIR/lamprey_combined_proteins.fasta"
DIAMOND_OUT="$OUTPUT_DIR/diamond/lamprey_vs_human_seqid.tsv"

diamond blastp \
    --query $LAMPREY_FASTA \
    --db $DIAMOND_DB \
    --out $DIAMOND_OUT \
    --outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore \
    --max-target-seqs 1 \
    --evalue 1e-3 \
    --threads 4 \
    --sensitive

echo "✓ DIAMOND complete: $DIAMOND_OUT"
echo ""
wc -l $DIAMOND_OUT

echo ""
echo "=== Preview results ==="
head -10 $DIAMOND_OUT

date
echo "✓ All done!"
