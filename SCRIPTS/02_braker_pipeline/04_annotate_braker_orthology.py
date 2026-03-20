import torch
import numpy as np
import faiss
import os
import glob
import csv
import sys
from pathlib import Path
from tqdm import tqdm

CONFIG_DIR = Path(__file__).resolve().parents[1] / "configs"
sys.path.insert(0, str(CONFIG_DIR))

from paths import PROJECT_SCRATCH
from display_names import choose_display_name

# --- CONFIG ---
SCRATCH_DIR = PROJECT_SCRATCH
HUMAN_EMB = SCRATCH_DIR / "esm2_results" / "human_proteome_embeddings.pt"
ZFISH_EMB = SCRATCH_DIR / "esm2_results" / "new_species" / "zebrafish_UP000000437_embeddings.pt"
SHARK_EMB = SCRATCH_DIR / "esm2_results" / "new_species" / "elephant_shark_UP000314986_embeddings.pt"
OCT_EMB = SCRATCH_DIR / "esm2_results" / "new_species" / "octopus_sinensis_UP000515154_embeddings.pt"

# INPUT: BRAKER EMBEDDINGS (Single Files)
BRAKER_EMB_DIR = SCRATCH_DIR / "esm2_results" / "braker_embeddings"

OUTPUT_DIR = SCRATCH_DIR / "final_annotation"

DIM = 1280
THRESH_VERT = float(os.environ.get("THRESH_VERT", "0.9586894512176514"))
THRESH_MED = 0.85
AMBIG_MARGIN = 0.005

def load_embeddings_pt_consolidated(path):
    print(f"Loading {path}...")
    data_dict = torch.load(path, map_location=torch.device('cpu'))
    names = list(data_dict.keys())
    example = data_dict[names[0]]
    if isinstance(example, torch.Tensor):
         matrix = torch.stack([data_dict[n] for n in names]).float().cpu().numpy()
    else:
         matrix = np.stack([data_dict[n] for n in names]).astype('float32')
    return names, matrix

def load_braker_embeddings():
    print(f"Loading BRAKER embeddings from {BRAKER_EMB_DIR}...")
    files = glob.glob(str(BRAKER_EMB_DIR / "*.pt"))
    names = []
    vectors = []
    
    for f in tqdm(files):
        name = os.path.basename(f).replace(".pt", "")
        emb = torch.load(f, map_location='cpu')
        names.append(name)
        vectors.append(emb.numpy())
        
    matrix = np.stack(vectors).astype('float32')
    return names, matrix

def get_best_match(query_matrix, target_matrix, target_names):
    # Normalize
    faiss.normalize_L2(query_matrix)
    faiss.normalize_L2(target_matrix)
    
    index = faiss.IndexFlatIP(DIM)
    index.add(target_matrix)
    
    # Search
    D, I = index.search(query_matrix, 1)
    
    best_names = [target_names[i] for i in I.flatten()]
    best_scores = D.flatten()
    return best_names, best_scores


def choose_best_vertebrate(h_gene, h_score, z_gene, z_score, s_gene, s_score):
    candidates = [
        ("Human", h_gene, h_score),
        ("Zebrafish", z_gene, z_score),
        ("Shark", s_gene, s_score),
    ]
    candidates.sort(key=lambda item: item[2], reverse=True)
    best_source, best_gene, best_score = candidates[0]
    second_score = candidates[1][2]
    return best_source, best_gene, best_score, second_score

def main():
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    
    # 1. Load References
    h_names, h_mat = load_embeddings_pt_consolidated(HUMAN_EMB)
    z_names, z_mat = load_embeddings_pt_consolidated(ZFISH_EMB)
    s_names, s_mat = load_embeddings_pt_consolidated(SHARK_EMB)
    o_names, o_mat = load_embeddings_pt_consolidated(OCT_EMB)
    
    # 2. Load Query (BRAKER)
    b_names, b_mat = load_braker_embeddings()
    print(f"Loaded {len(b_names)} BRAKER proteins.")
    
    # 3. Search
    print("Matching to Human...")
    h_hits, h_scores = get_best_match(b_mat.copy(), h_mat.copy(), h_names)
    
    print("Matching to Zebrafish...")
    z_hits, z_scores = get_best_match(b_mat.copy(), z_mat.copy(), z_names)
    
    print("Matching to Shark...")
    s_hits, s_scores = get_best_match(b_mat.copy(), s_mat.copy(), s_names)
    
    print("Matching to Octopus...")
    o_hits, o_scores = get_best_match(b_mat.copy(), o_mat.copy(), o_names)
    
    # 4. Save
    outfile = OUTPUT_DIR / "braker_consensus_annotation.csv"
    print(f"Saving matches to {outfile}...")
    
    with open(outfile, 'w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow([
            "braker_id", "final_name", "source", "best_source_hit", "display_name_source", "confidence",
            "human_hit", "human_score",
            "zfish_hit", "zfish_score",
            "shark_hit", "shark_score",
            "octopus_hit", "octopus_score",
            "best_vertebrate_score", "second_vertebrate_score", "best_minus_second"
        ])
        
        for i, b_name in enumerate(b_names):
            h_gene, h_score = h_hits[i], float(h_scores[i])
            z_gene, z_score = z_hits[i], float(z_scores[i])
            s_gene, s_score = s_hits[i], float(s_scores[i])
            o_gene, o_score = o_hits[i], float(o_scores[i])
            best_source, best_gene, best_score, second_score = choose_best_vertebrate(
                h_gene, h_score, z_gene, z_score, s_gene, s_score
            )
            best_minus_second = best_score - second_score
            
            final_name = "Uncharacterized"
            source = "None"
            best_source_hit = ""
            display_name_source = "Fallback"
            confidence = "Low"
            
            # Consensus logic using the refreshed empirical lamprey null.
            
            # 1. Best vertebrate match by score, not source order
            if best_score >= THRESH_VERT:
                final_name, display_name_source = choose_display_name(h_gene, best_gene)
                source = best_source
                best_source_hit = best_gene
                if best_minus_second >= AMBIG_MARGIN:
                    confidence = "High"
                else:
                    confidence = "Medium"
            # 3. Putative
            elif h_score >= THRESH_MED:
                 final_name, display_name_source = choose_display_name(h_gene, h_gene)
                 source = "Human"
                 best_source_hit = h_gene
                 confidence = "Medium"
                 
            writer.writerow([
                b_name, final_name, source, best_source_hit, display_name_source, confidence,
                h_gene, h_score,
                z_gene, z_score,
                s_gene, s_score,
                o_gene, o_score,
                best_score,
                second_score,
                best_minus_second
            ])
            
    print("Done.")

if __name__ == "__main__":
    main()
