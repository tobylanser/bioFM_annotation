#!/usr/bin/env python3
"""
A2: Shuffled-sequence null for ESM-2 cosine similarity threshold validation.

Takes a stratified sample of ~500 DIAMOND-dark Evo2 rescue loci, generates
5 length-and-composition-preserved shuffles of each sequence, embeds them
with ESM-2 650M (fair-esm API), and computes cosine similarity to the nearest
RefSeq baseline protein.

If the threshold captures real structural signal (not just sequence
composition), shuffled sequences should score systematically below 0.9587
even though they share amino-acid composition with the originals.

Requires: esm2_env (fair-esm 2.0, faiss-cpu, torch)
Submit: sbatch a2_shuffled_sequence_null.sh

Output: RESULTS/tables/shuffled_sequence_null.tsv
"""

import sys
import random
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import torch
import faiss
from Bio import SeqIO
from tqdm import tqdm

# ── PATHS ──────────────────────────────────────────────────────────────────
PROJECT_HOME = Path("/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation")
PROJECT_SCRATCH = Path("/dartfs-hpc/scratch/f007z2t/lamprey_annotation")
PROJECT_LAB = Path("/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation")

RESCUE_CLF = PROJECT_HOME / "RESULTS" / "tables" / "full_rescue_space_classification.csv"
EVO2_FASTA = PROJECT_SCRATCH / "functional_annotation" / "evo2_refresh_refseq_20260323" / "evo2_novel_proteins.fa"
# RefSeq baseline embeddings — the actual FAISS reference used by the rescue pipeline
# (Evo2 loci are nearest-neighbored against RefSeq lamprey proteins whose names
# are inherited from human gene annotations)
REFSEQ_EMB = PROJECT_LAB / "esm2_results" / "refseq_baseline_embeddings.pt"
OUT = PROJECT_HOME / "RESULTS" / "tables" / "shuffled_sequence_null.tsv"

THRESHOLD = 0.9587
N_SAMPLE = 500        # number of DIAMOND-dark loci to test
N_SHUFFLES = 5        # shuffles per sequence
MAX_SEQ_LEN = 1022    # ESM-2 token limit minus special tokens
RANDOM_SEED = 42


def shuffle_sequence(seq: str, seed: int) -> str:
    rng = random.Random(seed)
    chars = list(seq)
    rng.shuffle(chars)
    return "".join(chars)


def embed_sequences_fairesm(seqs: list[str], model, alphabet, device,
                             batch_size: int = 8) -> np.ndarray:
    """Embed sequences using fair-esm 2.0 API, mean-pooling the token representations."""
    batch_converter = alphabet.get_batch_converter()
    model.eval()
    all_embs = []
    for i in range(0, len(seqs), batch_size):
        batch_seqs = seqs[i:i + batch_size]
        data = [(f"seq{j}", s[:MAX_SEQ_LEN]) for j, s in enumerate(batch_seqs)]
        _, _, tokens = batch_converter(data)
        tokens = tokens.to(device)
        with torch.no_grad():
            results = model(tokens, repr_layers=[33], return_contacts=False)
        token_reps = results["representations"][33]  # (B, L+2, D)
        # Mean-pool over non-padding, non-BOS, non-EOS positions
        # Mask: positions 1..-1 (exclude BOS=0 and EOS=last token)
        mask = tokens > 1  # 1=BOS, 2=EOS (padding is 1 in ESM alphabet)
        # Re-derive mask: BOS at pos 0, EOS at the sequence end, PAD after that
        batch_lens = (tokens != alphabet.padding_idx).sum(1)
        embs = []
        for b_idx in range(len(batch_seqs)):
            seq_len = batch_lens[b_idx].item()
            # exclude position 0 (BOS) and position seq_len-1 (EOS)
            rep = token_reps[b_idx, 1:seq_len - 1]  # (seq_len-2, D)
            embs.append(rep.mean(0).cpu().float().numpy())
        all_embs.extend(embs)
    return np.vstack(all_embs)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--n-sample", type=int, default=N_SAMPLE)
    parser.add_argument("--n-shuffles", type=int, default=N_SHUFFLES)
    parser.add_argument("--seed", type=int, default=RANDOM_SEED)
    args = parser.parse_args()

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"Device: {device}")

    # ── 1. Sample DIAMOND-dark loci ──────────────────────────────────────
    print("Loading rescue classification…")
    clf = pd.read_csv(RESCUE_CLF)
    dark_evo2 = clf[
        (clf["rescue_class"] == "Alignment-dark rescue") &
        clf["gene_id"].str.startswith("Evo2_")
    ]
    print(f"  Total Evo2 DIAMOND-dark loci: {len(dark_evo2):,}")
    sample = dark_evo2.sample(n=min(args.n_sample, len(dark_evo2)),
                               random_state=args.seed)
    sample_ids = set(sample["gene_id"].tolist())
    print(f"  Sampled {len(sample_ids)} loci")

    # ── 2. Load sequences ────────────────────────────────────────────────
    print(f"Loading sequences from {EVO2_FASTA}…")
    seqs_by_id: dict[str, str] = {}
    for rec in SeqIO.parse(EVO2_FASTA, "fasta"):
        gene_id = rec.id.split()[0]
        if gene_id in sample_ids:
            seqs_by_id[gene_id] = str(rec.seq)
    print(f"  Found sequences for {len(seqs_by_id)}/{len(sample_ids)} sampled loci")
    if len(seqs_by_id) == 0:
        sys.exit("ERROR: no sequences found — check EVO2_FASTA path and ID format")

    # ── 3. Build RefSeq baseline FAISS index ─────────────────────────────
    print(f"Loading RefSeq baseline embeddings from {REFSEQ_EMB}…")
    ref_emb_dict = torch.load(REFSEQ_EMB, map_location="cpu")
    ref_names = list(ref_emb_dict.keys())
    ref_mat = np.vstack([ref_emb_dict[k].float().numpy() for k in ref_names])
    norms = np.linalg.norm(ref_mat, axis=1, keepdims=True)
    ref_mat_norm = ref_mat / np.maximum(norms, 1e-8)
    print(f"  {len(ref_names):,} RefSeq baseline proteins, dim={ref_mat_norm.shape[1]}")

    index = faiss.IndexFlatIP(ref_mat_norm.shape[1])
    index.add(ref_mat_norm.astype(np.float32))
    print("  FAISS index built")

    # ── 4. Load fair-esm model ───────────────────────────────────────────
    import esm as fair_esm
    print("Loading fair-esm 2.0 (ESM-2 650M)…")
    model, alphabet = fair_esm.pretrained.esm2_t33_650M_UR50D()
    model = model.to(device).eval()
    print("  Model ready")

    # ── 5. Embed originals + shuffles and search ─────────────────────────
    records = []
    gene_ids = list(seqs_by_id.keys())

    for gene_id in tqdm(gene_ids, desc="Loci"):
        orig_seq = seqs_by_id[gene_id]
        truncated = orig_seq[:MAX_SEQ_LEN]

        all_seqs = [truncated]
        all_labels = ["original"]
        for sh in range(args.n_shuffles):
            shuffled = shuffle_sequence(truncated, seed=args.seed + sh)
            all_seqs.append(shuffled)
            all_labels.append(f"shuffle_{sh+1}")

        embs = embed_sequences_fairesm(all_seqs, model, alphabet, device)
        embs_norm = embs / np.maximum(np.linalg.norm(embs, axis=1, keepdims=True), 1e-8)

        scores, idxs = index.search(embs_norm.astype(np.float32), 1)
        for label, score, idx in zip(all_labels, scores[:, 0], idxs[:, 0]):
            records.append({
                "gene_id": gene_id,
                "seq_len_orig": len(orig_seq),
                "label": label,
                "max_refseq_cosine": float(score),
                "refseq_nn": ref_names[idx],
                "above_threshold": float(score) >= THRESHOLD,
            })

    # ── 6. Save and report ───────────────────────────────────────────────
    df = pd.DataFrame(records)
    df.to_csv(OUT, sep="\t", index=False)
    print(f"\nSaved: {OUT}")

    orig = df[df["label"] == "original"]
    shuffles = df[df["label"] != "original"]

    print("\n=== Summary ===")
    print(f"Originals above threshold (S >= {THRESHOLD}): "
          f"{orig['above_threshold'].sum()}/{len(orig)} "
          f"({100*orig['above_threshold'].mean():.1f}%)")
    print(f"Shuffles above threshold (S >= {THRESHOLD}): "
          f"{shuffles['above_threshold'].sum()}/{len(shuffles)} "
          f"({100*shuffles['above_threshold'].mean():.1f}%)")
    print(f"Mean cosine — originals: {orig['max_refseq_cosine'].mean():.4f}")
    print(f"Mean cosine — shuffles:  {shuffles['max_refseq_cosine'].mean():.4f}")
    print(f"Max cosine  — shuffles:  {shuffles['max_refseq_cosine'].max():.4f}")


if __name__ == "__main__":
    main()
