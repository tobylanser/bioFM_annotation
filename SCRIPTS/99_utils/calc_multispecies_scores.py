import torch
import numpy as np
import faiss
import os
import glob
import pandas as pd
import sys

CONFIG_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "configs"))
sys.path.insert(0, CONFIG_DIR)

from paths import PROJECT_HOME, PROJECT_SCRATCH

# --- CONFIGURATION ---
BASE_DIR = str(PROJECT_HOME)
SCRATCH_DIR = str(PROJECT_SCRATCH)

# Input Embeddings
HUMAN_EMB_PATH = os.path.join(SCRATCH_DIR, "esm2_results/human_proteome_embeddings.pt")
# Directory containing {species_name}_embeddings.pt
NEW_SPECIES_DIR = os.path.join(SCRATCH_DIR, "esm2_results/new_species")

OUTPUT_DIR = os.path.join(BASE_DIR, "RESULTS_FINAL/final_annotation/multi_species")
DIM = 1280

def load_embeddings_pt(path):
    print(f"Loading {path}...")
    if not os.path.exists(path):
        raise FileNotFoundError(f"{path} not found.")
    
    data_dict = torch.load(path)
    names = list(data_dict.keys())
    # Stack tensors
    # Some might be on GPU or CPU, ensure numpy float32
    matrix = torch.stack([data_dict[n] for n in names]).cpu().numpy().astype('float32')
    return names, matrix

def calc_max_similarity(query_matrix, target_matrix):
    # Normalize
    faiss.normalize_L2(query_matrix)
    faiss.normalize_L2(target_matrix)
    
    # Build Index
    index = faiss.IndexFlatIP(DIM)
    index.add(target_matrix)
    
    # Search k=1
    D, I = index.search(query_matrix, 1)
    return D.flatten()

def main():
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    
    # 1. Load Human (Query)
    # We use Human as the anchor to compare everything against.
    human_names, human_matrix = load_embeddings_pt(HUMAN_EMB_PATH)
    print(f"Loaded {len(human_names)} Human proteins.")
    
    # Create DataFrame with Human Genes
    df = pd.DataFrame({'human_gene': human_names})
    
    # 2. Iterate over new species
    species_files = glob.glob(os.path.join(NEW_SPECIES_DIR, "*_embeddings.pt"))
    if not species_files:
        print(f"No embeddings found in {NEW_SPECIES_DIR}")
        return

    # To be efficient, we need to reload human matrix copy each time 
    # OR simpler: just re-normalize inside the function (it modifies in place).
    # Since we normalize inside the function, we should pass a COPY or reload to avoid double normalization issues if we cared about original magnitude.
    # L2 Norm is idempotent if done correctly, but let's be safe.
    # Actually, IndexFlatIP expects normalized vectors for Cosine Similarity.
    # Once normalized, they stay normalized.
    
    # Let's normalize Human ONCE here.
    faiss.normalize_L2(human_matrix)
    
    for sp_file in species_files:
        species_name = os.path.basename(sp_file).replace('_embeddings.pt', '')
        print(f"Processing {species_name}...")
        
        try:
            _, sp_matrix = load_embeddings_pt(sp_file)
            scores = calc_max_similarity(human_matrix, sp_matrix)
            
            # Add to DataFrame
            df[f'score_{species_name}'] = scores
            
        except Exception as e:
            print(f"Error processing {species_name}: {e}")
            
    # 3. Save
    out_file = os.path.join(OUTPUT_DIR, "multispecies_conservation_scores.csv")
    df.to_csv(out_file, index=False)
    print(f"Saved scores to {out_file}")
    
if __name__ == "__main__":
    main()
