import torch
import esm
import sys
import os
from pathlib import Path
from Bio import SeqIO

CONFIG_DIR = Path(__file__).resolve().parents[1] / "configs"
sys.path.insert(0, str(CONFIG_DIR))

from paths import PROJECT_SCRATCH

def main():
    # CONFIG
    fasta_file = PROJECT_SCRATCH / "braker_out" / "braker" / "braker.aa"
    output_dir = PROJECT_SCRATCH / "esm2_results" / "braker_embeddings"
    os.makedirs(output_dir, exist_ok=True)

    # LOAD MODEL
    print("Loading ESM-2 650M Model...")
    model, alphabet = esm.pretrained.esm2_t33_650M_UR50D()
    batch_converter = alphabet.get_batch_converter()
    
    device = "cuda" if torch.cuda.is_available() else "cpu"
    print(f"Using device: {device}")
    model = model.to(device)
    model.eval()

    # LOAD DATA
    print(f"Reading {fasta_file}...")
    data = []
    for record in SeqIO.parse(fasta_file, "fasta"):
        # Truncate to 1022 & remove stops
        seq = str(record.seq).replace('*', '')[:1022]
        # Clean ID? BRAKER IDs "g1.t1" are fine.
        data.append((record.id, seq))

    print(f"Processing {len(data)} proteins...")
    
    # BATCH INFERENCE
    batch_size = 10 
    
    with torch.no_grad():
        for i in range(0, len(data), batch_size):
            batch_data = data[i:i+batch_size]
            batch_labels, batch_strs, batch_tokens = batch_converter(batch_data)
            batch_tokens = batch_tokens.to(device)

            # Check if all in batch exist to skip inference
            skip_batch = True
            for lbl, _ in batch_data:
                if not os.path.exists(f"{output_dir}/{lbl}.pt"):
                    skip_batch = False
                    break
            
            if skip_batch:
                if i % 1000 == 0: print(f"Skipping batch starting at {i} (already done)")
                continue

            results = model(batch_tokens, repr_layers=[33], return_contacts=False)
            token_representations = results["representations"][33]

            for j, (lbl, seq) in enumerate(batch_data):
                # Mean pooling (slice off start/end tokens)
                embedding = token_representations[j, 1 : len(seq) + 1].mean(0).cpu()
                
                # Save
                torch.save(embedding, output_dir / f"{lbl}.pt")
            
            if i % 100 == 0:
                print(f"Processed {i}/{len(data)}...")

    print("Inference Complete.")

if __name__ == "__main__":
    main()
