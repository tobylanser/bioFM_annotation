import torch
import os
import glob
from tqdm import tqdm
import sys

CONFIG_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "configs"))
sys.path.insert(0, CONFIG_DIR)

from paths import PROJECT_SCRATCH

# CONFIG
INPUT_DIR = str(PROJECT_SCRATCH / "embeddings_evo2_v3")
OUTPUT_FILE = str(PROJECT_SCRATCH / "esm2_results" / "evo2_embeddings_v3_consolidated.pt")

def main():
    print(f"Consolidating embeddings from {INPUT_DIR}...")
    
    files = glob.glob(os.path.join(INPUT_DIR, "*.pt"))
    print(f"Found {len(files)} files.")
    
    master_dict = {}
    
    for f in tqdm(files):
        try:
            # Each file contains {"label": ..., "mean_representation": tensor}
            data = torch.load(f)
            lbl = data["label"]
            emb = data["mean_representation"].clone().cpu() # Ensure CPU
            master_dict[lbl] = emb
        except Exception as e:
            print(f"Error loading {f}: {e}")
            
    print(f"Loaded {len(master_dict)} embeddings.")
    print(f"Saving to {OUTPUT_FILE}...")
    torch.save(master_dict, OUTPUT_FILE)
    print("Done.")

if __name__ == "__main__":
    main()
