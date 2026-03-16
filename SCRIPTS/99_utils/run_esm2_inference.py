import torch
import esm
import sys
import os
from Bio import SeqIO

def main():
    fasta_file = "evo2_proteins.fasta"
    output_dir = "embeddings"
    os.makedirs(output_dir, exist_ok=True)

    # LOAD MODEL (650M is the sweet spot for single-GPU inference)
    print("Loading ESM-2 650M Model...")
    model, alphabet = esm.pretrained.esm2_t33_650M_UR50D()
    batch_converter = alphabet.get_batch_converter()
    
    device = "cuda" if torch.cuda.is_available() else "cpu"
    print(f"Using device: {device}")
    model = model.to(device)
    model.eval()  # Disable dropout for deterministic results

    # PREPARE DATA
    # Load all sequences
    data = []
    for record in SeqIO.parse(fasta_file, "fasta"):
        # Truncate to 1022 to fit in context window (1024 max)
        seq = str(record.seq)[:1022]
        data.append((record.id, seq))

    print(f"Processing {len(data)} proteins...")
    
    # BATCH INFERENCE
    batch_size = 10  # Adjust based on VRAM (10 fits easily on A100/L40S)
    
    with torch.no_grad():
        for i in range(0, len(data), batch_size):
            batch_labels, batch_strs, batch_tokens = batch_converter(data[i:i+batch_size])
            batch_tokens = batch_tokens.to(device)

            # Run Model
            # repr_layers=[33] extracts the final layer (embedding)
            results = model(batch_tokens, repr_layers=[33], return_contacts=False)
            token_representations = results["representations"][33]

            # Save per-protein embeddings (Mean Pooling)
            for j, (_, seq) in enumerate(data[i:i+batch_size]):
                # seq_len includes start/end tokens, so slice [1 : len+1]
                # Then take MEAN to get a single vector per protein
                embedding = token_representations[j, 1 : len(seq) + 1].mean(0).cpu()
                
                gene_id = batch_labels[j]
                torch.save(embedding, f"{output_dir}/{gene_id}.pt")
            
            if i % 100 == 0:
                print(f"Processed {i}/{len(data)}...")

    print("Inference Complete.")

if __name__ == "__main__":
    main()
