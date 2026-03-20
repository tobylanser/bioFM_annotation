#!/usr/bin/env python3
"""
Step 106: Annotate Ensembl Lamprey Genes via ESM-2 Orthology Search

Same pipeline as annotate_braker_orthology.py, but applied to Ensembl
lamprey proteins. Produces ensembl_consensus_annotation.csv with:
  - ENSPMAG gene ID
  - final_name (human ortholog, zebrafish rescue, or shark rescue)
  - confidence, source, and all pairwise scores

This enables a direct, apples-to-apples comparison:
  "What does ESM-2 find when starting from Ensembl gene models vs. BRAKER?"
"""

import torch
import numpy as np
import faiss
import os
import csv
import sys
from pathlib import Path
from tqdm import tqdm

CONFIG_DIR = Path(__file__).resolve().parents[1] / "configs"
sys.path.insert(0, str(CONFIG_DIR))

from paths import PROJECT_SCRATCH
from display_names import choose_display_name

# ── CONFIG ──
SCRATCH_DIR = PROJECT_SCRATCH

# Reference proteome embeddings (same as BRAKER pipeline)
HUMAN_EMB = SCRATCH_DIR / "esm2_results" / "human_proteome_embeddings.pt"
ZFISH_EMB = SCRATCH_DIR / "esm2_results" / "new_species" / "zebrafish_UP000000437_embeddings.pt"
SHARK_EMB = SCRATCH_DIR / "esm2_results" / "new_species" / "elephant_shark_UP000314986_embeddings.pt"
OCT_EMB = SCRATCH_DIR / "esm2_results" / "new_species" / "octopus_sinensis_UP000515154_embeddings.pt"

# Ensembl lamprey embeddings (from step 105)
ENSEMBL_EMB = SCRATCH_DIR / "esm2_results" / "ensembl_lamprey_embeddings.pt"

# Output
OUTPUT_DIR = SCRATCH_DIR / "final_annotation"
OUTPUT_CSV = OUTPUT_DIR / "ensembl_consensus_annotation.csv"

DIM = 1280
THRESH_VERT = float(os.environ.get("THRESH_VERT", "0.9586894512176514"))
THRESH_MED = 0.85
AMBIG_MARGIN = 0.005


def load_embeddings(path):
    """Load consolidated embedding dict → (names, matrix)."""
    print(f"Loading {path}...")
    data_dict = torch.load(path, map_location='cpu')
    names = list(data_dict.keys())
    matrix = torch.stack([data_dict[n] for n in names]).float().cpu().numpy()
    print(f"  → {len(names)} embeddings, dim={matrix.shape[1]}")
    return names, matrix


def faiss_search(query_mat, target_mat, target_names):
    """Cosine similarity search via FAISS."""
    q = query_mat.copy()
    t = target_mat.copy()
    faiss.normalize_L2(q)
    faiss.normalize_L2(t)
    
    index = faiss.IndexFlatIP(DIM)
    index.add(t)
    
    D, I = index.search(q, 1)
    hits = [target_names[i] for i in I.flatten()]
    scores = D.flatten()
    return hits, scores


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
    
    # 1. Load references
    h_names, h_mat = load_embeddings(HUMAN_EMB)
    z_names, z_mat = load_embeddings(ZFISH_EMB)
    s_names, s_mat = load_embeddings(SHARK_EMB)
    o_names, o_mat = load_embeddings(OCT_EMB)
    
    # 2. Load Ensembl lamprey query
    e_names, e_mat = load_embeddings(ENSEMBL_EMB)
    print(f"\nQuery: {len(e_names)} Ensembl lamprey genes")
    
    # 3. FAISS search against each reference
    print("\nSearching Human...")
    h_hits, h_scores = faiss_search(e_mat, h_mat, h_names)
    
    print("Searching Zebrafish...")
    z_hits, z_scores = faiss_search(e_mat, z_mat, z_names)
    
    print("Searching Shark...")
    s_hits, s_scores = faiss_search(e_mat, s_mat, s_names)
    
    print("Searching Octopus...")
    o_hits, o_scores = faiss_search(e_mat, o_mat, o_names)
    
    # 4. Consensus annotation (same logic as BRAKER pipeline)
    print(f"\nWriting {OUTPUT_CSV}...")
    
    n_high = n_medium = n_unchar = 0
    
    with open(OUTPUT_CSV, 'w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow([
            "ensembl_id", "final_name", "source", "best_source_hit", "display_name_source", "confidence",
            "human_hit", "human_score",
            "zfish_hit", "zfish_score",
            "shark_hit", "shark_score",
            "octopus_hit", "octopus_score",
            "best_vertebrate_score", "second_vertebrate_score", "best_minus_second"
        ])
        
        for i, eid in enumerate(e_names):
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
            
            # Same cutoffs as BRAKER pipeline (from refreshed empirical null):
            # Vertebrate Floor = 0.9587 (99th percentile of lamprey null)
            
            if best_score >= THRESH_VERT:
                final_name, display_name_source = choose_display_name(h_gene, best_gene)
                source = best_source
                best_source_hit = best_gene
                if best_minus_second >= AMBIG_MARGIN:
                    confidence = "High"
                else:
                    confidence = "Medium"
            elif h_score >= THRESH_MED:
                final_name, display_name_source = choose_display_name(h_gene, h_gene)
                source = "Human"
                best_source_hit = h_gene
                confidence = "Medium"
            
            if confidence == "High":
                n_high += 1
            elif confidence == "Medium":
                n_medium += 1
            else:
                n_unchar += 1
            
            writer.writerow([
                eid, final_name, source, best_source_hit, display_name_source, confidence,
                h_gene, f"{h_score:.4f}",
                z_gene, f"{z_score:.4f}",
                s_gene, f"{s_score:.4f}",
                o_gene, f"{o_score:.4f}",
                f"{best_score:.4f}",
                f"{second_score:.4f}",
                f"{best_minus_second:.4f}",
            ])
    
    # Summary
    print(f"\n{'='*60}")
    print(f"  Ensembl Ortholog Annotation Summary")
    print(f"{'='*60}")
    print(f"  Total genes:      {len(e_names):,}")
    print(f"  High confidence:  {n_high:,} ({100*n_high/len(e_names):.1f}%)")
    print(f"  Medium:           {n_medium:,} ({100*n_medium/len(e_names):.1f}%)")
    print(f"  Uncharacterized:  {n_unchar:,} ({100*n_unchar/len(e_names):.1f}%)")
    print(f"  Output: {OUTPUT_CSV}")
    
    # Spot-check immune genes
    print(f"\n  Spot-check (Immune Families):")
    import pandas as pd
    df = pd.read_csv(OUTPUT_CSV)
    for family in ['TLR', 'IL', 'IFN', 'TNF', 'CXCL', 'CCL', 'CD4']:
        matches = df[df['final_name'].str.contains(family, case=False, na=False)]
        if len(matches) > 0:
            names = sorted(matches['final_name'].unique())
            print(f"    {family}: {len(matches)} genes → {names[:5]}")


if __name__ == "__main__":
    main()
