#!/usr/bin/env python3
"""
annotate_novel_evo2_cosine.py
━━━━━━━━━━━━━━━━━━━━━━━━━━━━
Re-run the FAISS annotation of novel Evo2 models against
the Ensembl lamprey reference using COSINE SIMILARITY
instead of L2 distance.

Cosine similarity is more appropriate for ESM-2 embeddings
because it normalizes for vector magnitude, focusing on
structural direction rather than embedding scale.

Output: evo2_novel_annotations_cosine.tsv
  (transcript_id, hit_gene_id, cosine_similarity)
"""

import torch
import numpy as np
import faiss
import os
import sys

SCRATCH_DIR = "/dartfs-hpc/scratch/f007z2t/lamprey_annotation"
ENSEMBL_EMB_PATH = f"{SCRATCH_DIR}/esm2_results/ensembl_lamprey_embeddings.pt"
NOVEL_EMB_PATH = f"{SCRATCH_DIR}/functional_annotation/evo2_novel_embeddings.pt"
OUTPUT_FILE = f"{SCRATCH_DIR}/functional_annotation/evo2_novel_annotations_cosine.tsv"

def load_embeddings(path):
    print(f"Loading embeddings from {path}...")
    data = torch.load(path, map_location='cpu')
    ids = list(data.keys())
    vecs = np.array([data[k].numpy() for k in ids]).astype('float32')
    return ids, vecs

def l2_normalize(vecs):
    """L2-normalize each vector so that inner product = cosine similarity."""
    norms = np.linalg.norm(vecs, axis=1, keepdims=True)
    norms[norms == 0] = 1  # avoid division by zero
    return vecs / norms

def main():
    if not os.path.exists(NOVEL_EMB_PATH):
        print(f"Error: {NOVEL_EMB_PATH} not found.")
        sys.exit(1)

    # 1. Load Reference (Ensembl lamprey)
    ref_ids, ref_vecs = load_embeddings(ENSEMBL_EMB_PATH)

    # 2. Load Query (Novel Evo2)
    query_ids, query_vecs = load_embeddings(NOVEL_EMB_PATH)

    print(f"Reference size: {len(ref_ids)}")
    print(f"Query size: {len(query_ids)}")
    print(f"Embedding dimension: {ref_vecs.shape[1]}")

    # 3. L2-normalize all vectors
    print("L2-normalizing vectors...")
    ref_vecs_norm = l2_normalize(ref_vecs)
    query_vecs_norm = l2_normalize(query_vecs)

    # 4. Build FAISS Inner Product Index (IP on normalized vectors = cosine similarity)
    dim = ref_vecs_norm.shape[1]
    index = faiss.IndexFlatIP(dim)
    index.add(ref_vecs_norm)

    # 5. Search for nearest neighbors (top-1)
    print("Searching for nearest neighbors (cosine similarity)...")
    D, I = index.search(query_vecs_norm, 1)
    # D now contains cosine similarity scores (higher = more similar)

    # 6. Print distribution
    similarities = D[:, 0]
    print(f"\n=== Cosine Similarity Distribution ===")
    print(f"  Min:    {similarities.min():.4f}")
    print(f"  25th:   {np.percentile(similarities, 25):.4f}")
    print(f"  Median: {np.median(similarities):.4f}")
    print(f"  75th:   {np.percentile(similarities, 75):.4f}")
    print(f"  Max:    {similarities.max():.4f}")
    print(f"  Mean:   {similarities.mean():.4f}")
    print(f"  Std:    {similarities.std():.4f}")

    # 7. Show how many pass at various thresholds
    print(f"\n=== Threshold Analysis ===")
    for thresh in [0.90, 0.92, 0.94, 0.95, 0.96, 0.9627, 0.97, 0.9737, 0.98, 0.99]:
        n = (similarities >= thresh).sum()
        pct = (n / len(similarities)) * 100
        print(f"  cosine >= {thresh:.4f}: {n:>6} models ({pct:.1f}%)")

    # 8. Save results
    print(f"\nSaving annotations to {OUTPUT_FILE}...")
    with open(OUTPUT_FILE, 'w') as f:
        f.write("transcript_id\thit_gene_id\tcosine_similarity\n")
        for i, q_id in enumerate(query_ids):
            hit_id = ref_ids[I[i][0]]
            sim = D[i][0]
            f.write(f"{q_id}\t{hit_id}\t{sim:.6f}\n")

    print("Done.")

if __name__ == '__main__':
    main()
