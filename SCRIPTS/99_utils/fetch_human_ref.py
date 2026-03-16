import torch
import esm
import sys
import os
import re
import argparse
from Bio import SeqIO

def get_gene_name(header):
    match = re.search(r'GN=([A-Za-z0-9-]+)', header)
    if match: return match.group(1)
    parts = header.split('|')
    if len(parts) >= 3: return parts[2].split('_')[0]
    return "UNKNOWN"

def main():
    fasta_file = sys.argv[1]
    final_path = sys.argv[2]
    ckpt_path = sys.argv[3]

    # 1. LOAD CHECKPOINT IF EXISTS
    human_embeddings = {}
    processed_ids = set()
    
    if os.path.exists(ckpt_path):
        print(f"Resuming from checkpoint: {ckpt_path}")
        human_embeddings = torch.load(ckpt_path)
        processed_ids = set(human_embeddings.keys())
        print(f"Loaded {len(human_embeddings)} proteins already done.")
    else:
        print("No checkpoint found. Starting from scratch.")

    # 2. LOAD DATA
    print("Parsing Fasta...")
    all_data = []
    for record in SeqIO.parse(fasta_file, "fasta"):
        gene_name = get_gene_name(record.description)
        if gene_name in processed_ids: continue
        
        seq = str(record.seq)
        if len(seq) > 4094: continue
        all_data.append((gene_name, seq))

    print(f"Remaining sequences to process: {len(all_data)}")
    if len(all_data) == 0:
        print("All sequences finished! Saving final.")
        torch.save(human_embeddings, final_path)
        return

    # 3. LOAD MODEL (OFFLINE MODE)
    print("Loading Model from local cache...")
    model_path = os.path.expanduser("~/.cache/torch/hub/checkpoints/esm2_t33_650M_UR50D.pt")
    
    if not os.path.exists(model_path):
        raise FileNotFoundError(f"Model file not found. Run download on login node first.")

    # Fix for PyTorch 2.6+ Security
    torch.serialization.add_safe_globals([argparse.Namespace])

    model, alphabet = esm.pretrained.load_model_and_alphabet_local(model_path)
    
    # --- RESTORED LINE ---
    batch_converter = alphabet.get_batch_converter()
    # ---------------------

    device = "cuda" if torch.cuda.is_available() else "cpu"
    print(f"Using device: {device}")
    if device == "cpu":
        print("WARNING: GPU not detected! This will be very slow.")
        
    model = model.to(device)
    model.eval()

    # 4. INFERENCE LOOP
    batch_size = 1
    save_interval = 2000 
    
    with torch.no_grad():
        for i in range(0, len(all_data), batch_size):
            batch = all_data[i:i+batch_size]
            batch_labels, batch_strs, batch_tokens = batch_converter(batch)
            batch_tokens = batch_tokens.to(device)

            if batch_tokens.shape[1] > 4096:
                batch_tokens = batch_tokens[:, :4096]

            results = model(batch_tokens, repr_layers=[33], return_contacts=False)
            token_representations = results["representations"][33]

            for j, (gene_id, seq) in enumerate(batch):
                valid_len = min(len(seq), token_representations.shape[1] - 2)
                embedding = token_representations[j, 1 : valid_len + 1].mean(0).cpu()
                human_embeddings[gene_id] = embedding
            
            # CHECKPOINT SAVE
            if i > 0 and i % save_interval == 0:
                print(f"Checkpointing at {i}/{len(all_data)}...")
                torch.save(human_embeddings, ckpt_path)

    # 5. FINAL SAVE
    print(f"Finished. Saving final dictionary to {final_path}")
    torch.save(human_embeddings, final_path)

if __name__ == "__main__":
    main()
