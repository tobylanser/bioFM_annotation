#!/usr/bin/env python3
"""
Embed a protein FASTA with ESM-2 650M and save a consolidated .pt dict.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import esm
import torch
from Bio import SeqIO
from tqdm import tqdm


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--batch-size", type=int, default=16)
    args = parser.parse_args()

    fasta = Path(args.fasta)
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)

    print("Loading ESM-2 650M...")
    model, alphabet = esm.pretrained.esm2_t33_650M_UR50D()
    batch_converter = alphabet.get_batch_converter()
    model.eval()

    device = "cuda" if torch.cuda.is_available() else "cpu"
    print(f"Using device: {device}")
    model = model.to(device)

    embedding_dict = {}
    sequences = []
    truncated = 0
    raw_lengths = []
    for record in SeqIO.parse(str(fasta), "fasta"):
        cleaned = str(record.seq).replace("*", "").replace("X", "")
        raw_lengths.append(len(cleaned))
        if len(cleaned) > 1022:
            truncated += 1
        seq = cleaned[:1022]
        if len(seq) >= 10:
            sequences.append((record.id, seq))

    print(f"Sequences to embed: {len(sequences)}")
    if raw_lengths:
        print(f"Raw protein length range: {min(raw_lengths)}-{max(raw_lengths)} aa")
        print(f"Proteins truncated to 1022 aa: {truncated}")
    with torch.no_grad():
        for i in tqdm(range(0, len(sequences), args.batch_size), desc=f"Embedding {fasta.name}"):
            batch = sequences[i:i + args.batch_size]
            ids, strs, toks = batch_converter(batch)
            toks = toks.to(device)
            out = model(toks, repr_layers=[33], return_contacts=False)
            rep = out["representations"][33]
            for j, (seq_id, seq) in enumerate(batch):
                emb = rep[j, 1:len(seq) + 1].mean(0).cpu()
                embedding_dict[seq_id] = emb

    torch.save(embedding_dict, output)
    print(f"Saved {len(embedding_dict)} embeddings to {output}")


if __name__ == "__main__":
    main()
