#!/usr/bin/env python3
"""
Regenerate evo2_consensus_annotation.csv using available reference embeddings.
Adapted from step106_annotate_ensembl_orthology.py.
"""

import torch
import numpy as np
import faiss
import os
import csv
import sys

from pathlib import Path

CONFIG_DIR = Path(__file__).resolve().parents[1] / "configs"
sys.path.insert(0, str(CONFIG_DIR))

from display_names import choose_display_name

# ── CONFIG ──
SCRATCH_DIR = "/dartfs-hpc/scratch/f007z2t/lamprey_annotation"

# Reference embeddings. The RefSeq baseline is now the default; HUMAN_EMB is
# still honored as an explicit override for legacy runs.
HUMAN_EMB = os.environ.get(
    "HUMAN_EMB",
    f"{SCRATCH_DIR}/esm2_results/refseq_baseline_embeddings.pt",
)
ZFISH_EMB = os.environ.get("ZFISH_EMB", f"{SCRATCH_DIR}/esm2_results/new_species/zebrafish_UP000000437_embeddings.pt")
SHARK_EMB = os.environ.get("SHARK_EMB", f"{SCRATCH_DIR}/esm2_results/new_species/elephant_shark_UP000314986_embeddings.pt")
OCT_EMB   = os.environ.get("OCT_EMB", f"{SCRATCH_DIR}/esm2_results/new_species/octopus_sinensis_UP000515154_embeddings.pt")

# Refreshed Evo2 embeddings from the corrected cfgfix rerun
EVO2_EMB  = os.environ.get("EVO2_EMB", f"{SCRATCH_DIR}/esm2_results/evo2_embeddings_cfgfix_20260316.pt")
# New cosine similarity annotations
EVO2_LAMP_COSINE = os.environ.get("EVO2_LAMP_COSINE", f"{SCRATCH_DIR}/functional_annotation/evo2_refresh_cfgfix_20260316/evo2_all_annotations_cosine.tsv")

# Output
OUTPUT_DIR = f"{SCRATCH_DIR}/final_annotation"
OUTPUT_CSV = os.environ.get("OUTPUT_CSV", f"{OUTPUT_DIR}/evo2_consensus_annotation_cfgfix_20260316.csv")

THRESH_VERT = float(os.environ.get("THRESH_VERT", "0.9586894512176514"))
THRESH_MED = 0.85
THRESH_LAMP = 0.98
AMBIG_MARGIN = 0.005

if not (0.0 <= THRESH_VERT <= 1.0):
    raise ValueError(f"THRESH_VERT must be in [0, 1]; got {THRESH_VERT}")
if not (0.0 <= THRESH_MED <= 1.0):
    raise ValueError(f"THRESH_MED must be in [0, 1]; got {THRESH_MED}")
if not (0.0 <= THRESH_LAMP <= 1.0):
    raise ValueError(f"THRESH_LAMP must be in [0, 1]; got {THRESH_LAMP}")


def load_embeddings(path):
    """Load consolidated embedding dict → (names, matrix)."""
    print(f"Loading {path}...")
    data_dict = torch.load(path, map_location='cpu', weights_only=True)
    # Stable order for deterministic outputs
    names = sorted(data_dict.keys())
    matrix = torch.stack([data_dict[n] for n in names]).float().cpu().numpy()
    print(f"  → {len(names)} embeddings, dim={matrix.shape[1]}")
    return names, matrix


def load_optional_embeddings(label, path):
    """Load embeddings if present; otherwise return None and continue."""
    path_obj = Path(path)
    if not path_obj.exists():
        print(f"WARNING: {label} embeddings not found at {path_obj}; skipping this reference.")
        return None
    names, matrix = load_embeddings(str(path_obj))
    return {"label": label, "path": str(path_obj), "names": names, "matrix": matrix}


def faiss_search(query_mat, target_mat, target_names):
    """Cosine similarity search via FAISS."""
    q = query_mat.copy()
    t = target_mat.copy()
    faiss.normalize_L2(q)
    faiss.normalize_L2(t)
    
    dim = q.shape[1]
    index = faiss.IndexFlatIP(dim)
    index.add(t)
    
    D, I = index.search(q, 1)
    hits = [target_names[i] for i in I.flatten()]
    scores = D.flatten()
    return hits, scores


def choose_best_vertebrate(candidates):
    """Return best and second-best scoring vertebrate hits by cosine similarity.

    Second score always comes from the second-ranked candidate in the input list,
    regardless of source. If only one candidate provided, second_score=0.0.
    Candidates are expected in order: Human, Zebrafish, [optional: Shark].
    """
    candidates.sort(key=lambda item: item[2], reverse=True)
    best_source, best_gene, best_score = candidates[0]
    second_score = candidates[1][2] if len(candidates) > 1 else 0.0
    return best_source, best_gene, best_score, second_score


def main():
    output_path = Path(OUTPUT_CSV)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    
    # 1. Load references
    h_names, h_mat = load_embeddings(HUMAN_EMB)
    z_names, z_mat = load_embeddings(ZFISH_EMB)
    shark_ref = load_optional_embeddings("Shark", SHARK_EMB)
    oct_ref = load_optional_embeddings("Octopus", OCT_EMB)
    
    # 2. Load Evo2 query (re-translated Feb 26 embeddings)
    e_names, e_mat = load_embeddings(EVO2_EMB)
    print(f"\nQuery: {len(e_names)} Evo2 proteins")

    # 2.5 Load Ensembl Lamprey Cosine Hits
    print(f"Loading Ensembl hits from {EVO2_LAMP_COSINE}...")
    import pandas as pd
    lamp_hits_df = pd.read_csv(EVO2_LAMP_COSINE, sep='\t')
    lamp_hits_dict = dict(zip(lamp_hits_df['transcript_id'], zip(lamp_hits_df['hit_gene_id'], lamp_hits_df['cosine_similarity'])))
    # Sanity check: how many Evo2 IDs have a lamprey self-hit?
    lamp_overlap = sum(1 for eid in e_names if eid in lamp_hits_dict)
    overlap_pct = 100.0 * lamp_overlap / max(len(e_names), 1)
    print(f"  Lamprey self-hit overlap: {lamp_overlap:,}/{len(e_names):,} ({overlap_pct:.1f}%)")
    
    # 3. FAISS search against each reference
    print("\nSearching Human...")
    h_hits, h_scores = faiss_search(e_mat, h_mat, h_names)
    
    print("Searching Zebrafish...")
    z_hits, z_scores = faiss_search(e_mat, z_mat, z_names)
    
    if shark_ref is not None:
        print("Searching Shark...")
        s_hits, s_scores = faiss_search(e_mat, shark_ref["matrix"], shark_ref["names"])
    else:
        s_hits = [""] * len(e_names)
        s_scores = np.zeros(len(e_names), dtype=np.float32)
    
    if oct_ref is not None:
        print("Searching Octopus...")
        o_hits, o_scores = faiss_search(e_mat, oct_ref["matrix"], oct_ref["names"])
    else:
        o_hits = [""] * len(e_names)
        o_scores = np.zeros(len(e_names), dtype=np.float32)
    
    # 4. Consensus annotation
    print(f"\nWriting {OUTPUT_CSV}...")
    
    n_high = n_medium = n_unchar = 0
    
    with open(output_path, 'w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow([
            # NOTE: braker_id retained for backward compatibility (historical column name)
            "braker_id", "evo2_id", "final_name", "source", "best_source_hit", "display_name_source", "confidence",
            "best_vertebrate_score", "second_vertebrate_score", "best_minus_second",
            "lamprey_hit", "lamprey_score",
            "human_hit", "human_score",
            "zfish_hit", "zfish_score",
            "shark_hit", "shark_score",
            "octopus_hit", "octopus_score"
        ])
        
        for i, eid in enumerate(e_names):
            h_gene, h_score = h_hits[i], float(h_scores[i])
            z_gene, z_score = z_hits[i], float(z_scores[i])
            s_gene, s_score = s_hits[i], float(s_scores[i])
            o_gene, o_score = o_hits[i], float(o_scores[i])
            vertebrate_candidates = [
                ("Human", h_gene, h_score),
                ("Zebrafish", z_gene, z_score),
            ]
            if shark_ref is not None:
                vertebrate_candidates.append(("Shark", s_gene, s_score))
            best_source, best_gene, best_score, second_score = choose_best_vertebrate(vertebrate_candidates)
            best_minus_second = best_score - second_score
            
            # Ensembl Lamprey hit (Self-species reference)
            l_gene, l_score = lamp_hits_dict.get(eid, ("Unknown", 0.0))
            
            final_name = "Unknown"
            source = "None"
            best_source_hit = ""
            display_name_source = "Fallback"
            confidence = "Low"
            
            # Priority 1: Strong vertebrate hit (human/zfish/shark) by cosine similarity
            # THRESH_VERT=0.9586894512176514 is calibrated from null + positive controls
            if best_score >= THRESH_VERT:
                final_name, display_name_source = choose_display_name(h_gene, best_gene, l_gene)
                source = best_source
                best_source_hit = best_gene
                # AMBIG_MARGIN=0.005 distinguishes clear winner (High) from borderline (Medium)
                if best_minus_second >= AMBIG_MARGIN:
                    confidence = "High"
                else:
                    confidence = "Medium"
            # Priority 2: Strong lamprey self-hit (Ensembl reference)
            # THRESH_LAMP=0.98 reserves High confidence for very strong self-species matches
            elif l_score >= THRESH_LAMP:
                final_name, display_name_source = choose_display_name(h_gene, l_gene, l_gene)
                source = "Lamprey_Ensembl"
                best_source_hit = l_gene
                confidence = "High"
            # Priority 3: Weak vertebrate hit (human only, lower threshold)
            # THRESH_MED=0.85 captures human hits above base null but below vertebrate null
            elif h_score >= THRESH_MED:
                final_name, display_name_source = choose_display_name(h_gene, h_gene, l_gene)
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
                eid, eid, final_name, source, best_source_hit, display_name_source, confidence,
                f"{best_score:.4f}",
                f"{second_score:.4f}",
                f"{best_minus_second:.4f}",
                l_gene, f"{l_score:.4f}",
                h_gene, f"{h_score:.4f}",
                z_gene, f"{z_score:.4f}",
                s_gene, f"{s_score:.4f}",
                o_gene, f"{o_score:.4f}"
            ])
    
    # Summary
    print(f"\n{'='*60}")
    print(f"  Evo2 Ortholog Annotation Summary (Regenerated)")
    print(f"{'='*60}")
    print(f"  Total proteins:   {len(e_names):,}")
    print(f"  High confidence:  {n_high:,} ({100*n_high/len(e_names):.1f}%)")
    print(f"  Medium:           {n_medium:,} ({100*n_medium/len(e_names):.1f}%)")
    print(f"  Unknown:          {n_unchar:,} ({100*n_unchar/len(e_names):.1f}%)")
    print(f"  Output: {output_path}")
    
    # Spot-check immune genes
    print(f"\n  Spot-check (Immune Families):")
    import pandas as pd
    df = pd.read_csv(OUTPUT_CSV)
    for family in ['TLR', 'IL', 'IFN', 'TNF', 'CXCL', 'CCL', 'CD4', 'SOX', 'HOX', 'FOX']:
        matches = df[df['final_name'].str.contains(family, case=False, na=False)]
        if len(matches) > 0:
            names = sorted(matches['final_name'].unique())
            print(f"    {family}: {len(matches)} genes → {names[:5]}")


if __name__ == "__main__":
    main()
