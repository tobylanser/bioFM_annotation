#!/bin/bash
#SBATCH --job-name=esm2_ensembl
#SBATCH --account=free
#SBATCH --partition=gpuq
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=%j_esm2_ensembl.log

# ────────────────────────────────────────────────────────────────
# Step 105: Embed Ensembl Lamprey Proteins with ESM-2 650M
#
# Pipeline:
#   1. Download Ensembl P. marinus protein FASTA (if not present)
#   2. Run ESM-2 inference → per-protein embeddings
#   3. Consolidate into single .pt file
# ────────────────────────────────────────────────────────────────

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../configs/lamprey_paths.sh"

SCRATCH_DIR="${PROJECT_SCRATCH}"
ENSEMBL_DIR="${SCRATCH_DIR}/esm2_results/ensembl_lamprey"
PROTEIN_FASTA="${ENSEMBL_DIR}/Petromyzon_marinus.Pmarinus_7.0.pep.all.fa"
OUTPUT_PT="${SCRATCH_DIR}/esm2_results/ensembl_lamprey_embeddings.pt"

mkdir -p "$ENSEMBL_DIR"

source ~/.bashrc
conda activate esm2_env

# ── Step 1: Download Ensembl protein FASTA ──
if [ ! -f "$PROTEIN_FASTA" ]; then
    echo "=== Downloading Ensembl P. marinus proteins ==="
    wget -O "${PROTEIN_FASTA}.gz" \
        "https://ftp.ensembl.org/pub/release-113/fasta/petromyzon_marinus/pep/Petromyzon_marinus.Pmarinus_7.0.pep.all.fa.gz"
    
    if [ $? -ne 0 ]; then
        echo "ERROR: Download failed. Trying alternate URL..."
        wget -O "${PROTEIN_FASTA}.gz" \
            "https://ftp.ensembl.org/pub/release-112/fasta/petromyzon_marinus/pep/Petromyzon_marinus.Pmarinus_7.0.pep.all.fa.gz"
    fi
    
    gunzip "${PROTEIN_FASTA}.gz"
    echo "Downloaded: $(grep -c '^>' "$PROTEIN_FASTA") proteins"
else
    echo "Protein FASTA already exists: $(grep -c '^>' "$PROTEIN_FASTA") proteins"
fi

# ── Step 2 & 3: Run ESM-2 inference + consolidate ──
python3 << 'PYEOF'
import torch
import esm
import os
from Bio import SeqIO
from tqdm import tqdm

PROTEIN_FASTA = os.environ.get("PROTEIN_FASTA",
    "${PROTEIN_FASTA}")
OUTPUT_PT = os.environ.get("OUTPUT_PT",
    "${OUTPUT_PT}")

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
        except:
            print("Could not load existing file, starting fresh.")

    # Load sequences
    # Use gene_id (ENSPMAG) as key, not transcript_id
    # Ensembl FASTA headers: >ENSPMAP... gene:ENSPMAG... gene_symbol:...
    # We want ONE embedding per gene → use the LONGEST transcript
    import re
    gene_seqs = {}  # gene_id → (transcript_id, sequence)
    
    for record in SeqIO.parse(PROTEIN_FASTA, "fasta"):
        # Extract gene ID from header
        gene_match = re.search(r'gene:(\S+)', record.description)
        if gene_match:
            gene_id = gene_match.group(1)
        else:
            gene_id = record.id  # fallback
        
        seq = str(record.seq).replace('*', '').replace('X', '')[:1022]
        if len(seq) < 10:
            continue
        
        # Keep longest transcript per gene
        if gene_id not in gene_seqs or len(seq) > len(gene_seqs[gene_id][1]):
            gene_seqs[gene_id] = (record.id, seq)
    
    # Filter already-done genes
    data = [(gid, info[1]) for gid, info in gene_seqs.items() 
            if gid not in embedding_dict]
    
    print(f"Total genes: {len(gene_seqs)}")
    print(f"Already embedded: {len(embedding_dict)}")
    print(f"Remaining: {len(data)}")
    
    if not data:
        print("All done!")
        return

    # Inference
    batch_size = 10
    
    with torch.no_grad():
        for i in tqdm(range(0, len(data), batch_size), desc="Embedding"):
            batch = data[i:i+batch_size]
            ids, strs, toks = batch_converter(batch)
            toks = toks.to(device)
            
            out = model(toks, repr_layers=[33], return_contacts=False)
            rep = out["representations"][33]
            
            for j, (gid, seq) in enumerate(batch):
                emb = rep[j, 1:len(seq)+1].mean(0).cpu()
                embedding_dict[gid] = emb
            
            # Periodic save
            if i % 500 == 0 and i > 0:
                torch.save(embedding_dict, OUTPUT_PT)
                print(f"  Checkpoint: {len(embedding_dict)} embeddings saved")

    # Final save
    torch.save(embedding_dict, OUTPUT_PT)
    print(f"\n✅ Saved {len(embedding_dict)} gene embeddings to {OUTPUT_PT}")

if __name__ == "__main__":
    main()
PYEOF

echo "Done: $(date)"
