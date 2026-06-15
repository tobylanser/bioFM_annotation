#!/bin/bash
#SBATCH --job-name=esm2_novel_evo2
#SBATCH --partition=gpuq
#SBATCH --gres=gpu:l40s:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/SCRIPTS/logs/%j_esm2_novel_evo2.log

# ────────────────────────────────────────────────────────────────
# Step 110: Embed Novel Evo2 Proteins with ESM-2 650M
# ────────────────────────────────────────────────────────────────

set -euo pipefail

if [[ -n "${PROJECT_HOME:-}" && -f "${PROJECT_HOME}/SCRIPTS/configs/lamprey_paths.sh" ]]; then
  source "${PROJECT_HOME}/SCRIPTS/configs/lamprey_paths.sh"
elif [[ -n "${SLURM_SUBMIT_DIR:-}" && -f "${SLURM_SUBMIT_DIR}/SCRIPTS/configs/lamprey_paths.sh" ]]; then
  source "${SLURM_SUBMIT_DIR}/SCRIPTS/configs/lamprey_paths.sh"
else
  source /dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/SCRIPTS/configs/lamprey_paths.sh
fi

SCRATCH_DIR="${PROJECT_SCRATCH}"
PROTEIN_FASTA="${PROTEIN_FASTA:-${SCRATCH_DIR}/functional_annotation/evo2_novel_proteins.fa}"
OUTPUT_PT="${OUTPUT_PT:-${SCRATCH_DIR}/functional_annotation/evo2_novel_embeddings.pt}"

export PROTEIN_FASTA
export OUTPUT_PT

mkdir -p "$(dirname "$OUTPUT_PT")"

if [ -f "$HOME/.conda/etc/profile.d/conda.sh" ]; then
  source "$HOME/.conda/etc/profile.d/conda.sh"
elif [ -f "$HOME/miniconda3/etc/profile.d/conda.sh" ]; then
  source "$HOME/miniconda3/etc/profile.d/conda.sh"
elif [ -f "$HOME/anaconda3/etc/profile.d/conda.sh" ]; then
  source "$HOME/anaconda3/etc/profile.d/conda.sh"
elif [ -f "${MINICONDA_PROFILE}" ]; then
  source "${MINICONDA_PROFILE}"
else
  echo "conda.sh not found" >&2
  exit 1
fi

conda activate esm2_env

# Inference Logic (Adapted from Step 105)
python3 << 'PYEOF'
import torch
import esm
import os
from Bio import SeqIO
from tqdm import tqdm

PROTEIN_FASTA = os.environ.get("PROTEIN_FASTA", "/dartfs-hpc/scratch/f007z2t/lamprey_annotation/functional_annotation/evo2_novel_proteins.fa")
OUTPUT_PT = os.environ.get("OUTPUT_PT", "/dartfs-hpc/scratch/f007z2t/lamprey_annotation/functional_annotation/evo2_novel_embeddings.pt")

def main():
    # Load model
    print("Loading ESM-2 650M...")
    model, alphabet = esm.pretrained.esm2_t33_650M_UR50D()
    batch_converter = alphabet.get_batch_converter()
    model.eval()
    
    device = "cuda" if torch.cuda.is_available() else "cpu"
    print(f"Using device: {device}")
    model = model.to(device)

    # Load existing results for resume capability
    embedding_dict = {}
    if os.path.exists(OUTPUT_PT):
        print(f"Loading partial results from {OUTPUT_PT}...")
        try:
            embedding_dict = torch.load(OUTPUT_PT, map_location='cpu')
            print(f"Loaded {len(embedding_dict)} existing embeddings.")
        except Exception as e:
            print(f"WARNING: Could not load existing file ({e}); starting fresh.")

    # Load sequences
    # For Evo2 novel models, IDs are already unique transcript names
    sequences = []
    truncated = 0
    raw_lengths = []
    input_count = 0
    had_stops = 0
    had_ambiguous = 0

    for record in SeqIO.parse(PROTEIN_FASTA, "fasta"):
        input_count += 1
        raw_seq = str(record.seq)

        if '*' in raw_seq:
            had_stops += 1
        if 'X' in raw_seq:
            had_ambiguous += 1

        cleaned = raw_seq.replace('*', '').replace('X', '')
        raw_lengths.append(len(cleaned))
        if len(cleaned) > 1022:
            truncated += 1
        seq = cleaned[:1022]
        if len(seq) >= 10 and record.id not in embedding_dict:
            sequences.append((record.id, seq))
    
    print(f"Total novel proteins: {len(sequences) + len(embedding_dict)}")
    print(f"Already embedded: {len(embedding_dict)}")
    print(f"Remaining: {len(sequences)}")
    if raw_lengths:
        print(f"Raw protein length range: {min(raw_lengths)}-{max(raw_lengths)} aa")
        print(f"Proteins truncated to 1022 aa: {truncated}")
    if had_stops > 0:
        print(f"WARNING: {had_stops} proteins contain stop codons (*) - may indicate truncated ORFs")
    if had_ambiguous > 0:
        print(f"WARNING: {had_ambiguous} proteins contain ambiguous residues (X) - check upstream translation quality")
    
    if input_count == 0:
        raise SystemExit(f"ERROR: No protein sequences found in {PROTEIN_FASTA}.")

    if not sequences:
        if embedding_dict:
            print("All done!")
            return
        raise SystemExit(
            "ERROR: No sequences were eligible for embedding after cleanup/length filtering. "
            "Check the upstream protein FASTA and GTF/genome inputs."
        )

    # Inference
    batch_size = 16 # Increased for L40S VRAM
    
    with torch.no_grad():
        for i in tqdm(range(0, len(sequences), batch_size), desc="Embedding"):
            batch = sequences[i:i+batch_size]
            ids, strs, toks = batch_converter(batch)
            toks = toks.to(device)
            
            out = model(toks, repr_layers=[33], return_contacts=False)
            rep = out["representations"][33]
            
            for j, (tx_id, seq) in enumerate(batch):
                emb = rep[j, 1:len(seq)+1].mean(0).cpu()
                embedding_dict[tx_id] = emb
            
            # Periodic save
            if i % 1000 == 0 and i > 0:
                torch.save(embedding_dict, OUTPUT_PT)
                print(f"  Checkpoint: {len(embedding_dict)} embeddings saved")

    # Final save
    torch.save(embedding_dict, OUTPUT_PT)
    print(f"\n✅ Saved {len(embedding_dict)} novel gene embeddings to {OUTPUT_PT}")

if __name__ == "__main__":
    main()
PYEOF

echo "Done: $(date)"
