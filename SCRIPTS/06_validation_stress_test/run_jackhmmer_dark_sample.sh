#!/bin/bash
#SBATCH --job-name=jackhmmer_dark
#SBATCH --output=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/jackhmmer_dark/logs/%A_%a.out
#SBATCH --error=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/jackhmmer_dark/logs/%A_%a.err
#SBATCH --array=0-49
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --partition=standard

# jackhmmer profile-search on 50 representative alignment-dark Evo2 loci
# vs human proteome (UP000005640_9606, ~20k reviewed sequences)
# Purpose: characterize how many alignment-dark ESM2-rescued loci remain
# undetectable under iterative profile-based sequence search.
# Used for: flagship_profile_search_baseline.tsv / supplementary sequence-baseline

JACKHMMER=/dartfs-hpc/admin/opt/common/bioinformatics/hmmer/3.4/bin/jackhmmer
DB=/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/esm2_results/new_species/human_UP000005640.fasta
QUERY_FASTA=/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/RESULTS/sequences/alignment_dark_sample_50.fasta
OUTDIR=/dartfs-hpc/scratch/f007z2t/lamprey_annotation/jackhmmer_dark
SAMPLE_CSV=/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/RESULTS/tables/jackhmmer_dark_sample_ids.csv

mkdir -p "${OUTDIR}/results" "${OUTDIR}/logs"

# Get gene_id for this array task
GENE_ID=$(awk -F',' -v idx=$((SLURM_ARRAY_TASK_ID + 1)) 'NR==(idx+1){print $1}' "$SAMPLE_CSV")
if [ -z "$GENE_ID" ]; then
  echo "No gene_id for task $SLURM_ARRAY_TASK_ID" >&2
  exit 1
fi

echo "Task $SLURM_ARRAY_TASK_ID: $GENE_ID"

# Extract single sequence from combined FASTA
TMPFASTA=$(mktemp /tmp/jhmr_XXXXXX.fasta)
python3 - <<PY
fasta = "$QUERY_FASTA"
gid = "$GENE_ID"
out = "$TMPFASTA"
found = False
seq_lines = []
with open(fasta) as f:
    for line in f:
        if line.startswith('>'):
            if found:
                break
            found = (line.split()[0][1:] == gid)
            if found:
                seq_lines.append(line)
        elif found:
            seq_lines.append(line)
with open(out, 'w') as o:
    o.writelines(seq_lines)
PY

OUTFILE="${OUTDIR}/results/${GENE_ID}.tblout"

$JACKHMMER \
  --cpu $SLURM_CPUS_PER_TASK \
  -N 3 \
  --tblout "$OUTFILE" \
  --noali \
  -E 0.01 \
  "$TMPFASTA" \
  "$DB" > "${OUTDIR}/results/${GENE_ID}.stdout" 2>&1

STATUS=$?
rm -f "$TMPFASTA"

if [ $STATUS -eq 0 ]; then
  NHITS=$(grep -v "^#" "$OUTFILE" | awk '{print $1}' | sort -u | wc -l)
  echo "DONE $GENE_ID nhits=$NHITS"
else
  echo "FAILED $GENE_ID exit=$STATUS" >&2
fi
