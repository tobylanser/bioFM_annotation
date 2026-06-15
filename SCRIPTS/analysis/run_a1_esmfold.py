#!/usr/bin/env python3
"""
A1 calibration — ESMFold structure prediction worker.

Uses HuggingFace transformers EsmForProteinFolding (facebook/esmfold_v1).
Single-sequence mode: ESM-2 language model weights supply evolutionary signal
without an explicit MSA, avoiding the MSA-depth confound between groups.

Input:  --fasta  batch FASTA (50 sequences, any group mix)
Output: --out-dir  per-sequence PDB + scores JSON

Per-sequence outputs:
  {gene_id}_rank_001.pdb                  — predicted structure
  {gene_id}_scores_rank_001.json          — {"plddt": [...], "mean_plddt": float}

Sequences > MAX_LENGTH aa are skipped (written as empty outputs) to avoid OOM.
These are logged and will appear as NaN pLDDT in the collate step.
"""

import json
import os
import sys
import argparse
from pathlib import Path

import numpy as np
import torch
from Bio import SeqIO

# Isolate from ~/.local/lib to use the conda env's transformers 4.49
# (set by PYTHONNOUSERSITE=1 in the SBATCH script)
from transformers import EsmForProteinFolding, AutoTokenizer

MODEL_ID = "facebook/esmfold_v1"
HF_CACHE = "/dartfs-hpc/scratch/f007z2t/lamprey_annotation/hf_cache"
MAX_LENGTH = 2000  # skip sequences longer than this to avoid GPU OOM on preempt GPUs


def extract_plddt_from_output(outputs) -> list[float]:
    """Return per-residue pLDDT in [0, 100] from EsmForProteinFolding output.

    HF EsmForProteinFolding returns plddt in [0, 1] (sigmoid).
    Scale by 100 so values match the PLDDT_FLOOR=70 gate in a1_verdict.py.
    Shape: (batch=1, seq_len, 37) per-atom → mean over atoms → per-residue.
    """
    plddt = outputs.plddt  # (1, seq_len, 37) or (1, seq_len)
    if plddt.dim() == 3:
        plddt = plddt[0].mean(dim=-1)  # (seq_len,)
    elif plddt.dim() == 2:
        plddt = plddt[0]  # (seq_len,)
    return (plddt.cpu().float() * 100.0).numpy().tolist()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fasta",      required=True, help="Input FASTA for this batch")
    ap.add_argument("--out-dir",    required=True, help="Output directory for this batch")
    ap.add_argument("--chunk-size", type=int, default=None,
                    help="Folding-trunk chunk size for memory reduction (e.g. 64). "
                         "Smaller = less peak VRAM, slower. Default: no chunking.")
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    device = "cuda" if torch.cuda.is_available() else "cpu"
    print(f"Device: {device}")

    print(f"Loading ESMFold model ({MODEL_ID}) ...")
    os.environ.setdefault("HF_HOME", HF_CACHE)
    os.environ.setdefault("TRANSFORMERS_CACHE", HF_CACHE)

    tokenizer = AutoTokenizer.from_pretrained(MODEL_ID, cache_dir=HF_CACHE)
    model = EsmForProteinFolding.from_pretrained(
        MODEL_ID,
        cache_dir=HF_CACHE,
        low_cpu_mem_usage=True,
    )
    model = model.to(device)
    model.eval()
    # Run ESM-2 trunk in fp16 to halve VRAM; structure module stays fp32
    model.esm = model.esm.half()
    if args.chunk_size is not None:
        model.trunk.set_chunk_size(args.chunk_size)
        print(f"Trunk chunk size: {args.chunk_size} (memory-reduction mode)")
    print("Model loaded.")

    records = list(SeqIO.parse(args.fasta, "fasta"))
    print(f"Sequences in batch: {len(records)}")

    for i, rec in enumerate(records):
        gene_id = rec.id
        seq = str(rec.seq)

        pdb_out  = out_dir / f"{gene_id}_rank_001.pdb"
        json_out = out_dir / f"{gene_id}_scores_rank_001.json"

        if pdb_out.exists() and json_out.exists():
            print(f"  [{i+1}/{len(records)}] {gene_id}: already done, skipping")
            continue

        if len(seq) > MAX_LENGTH:
            print(f"  [{i+1}/{len(records)}] {gene_id}: {len(seq)} aa > MAX_LENGTH={MAX_LENGTH}, skipping")
            json_out.write_text(json.dumps({"plddt": [], "mean_plddt": None, "skipped": True,
                                            "reason": f"len={len(seq)} > MAX_LENGTH={MAX_LENGTH}"}))
            continue

        print(f"  [{i+1}/{len(records)}] {gene_id}: {len(seq)} aa", end="", flush=True)

        try:
            tokenized = tokenizer(
                [seq],
                return_tensors="pt",
                add_special_tokens=False,
            )
            tokenized = {k: v.to(device) for k, v in tokenized.items()}

            with torch.no_grad():
                outputs = model(**tokenized)

            # PDB string
            pdb_string = model.output_to_pdb(outputs)[0]
            pdb_out.write_text(pdb_string)

            # pLDDT
            plddt_vals = extract_plddt_from_output(outputs)
            mean_plddt = float(np.mean(plddt_vals)) if plddt_vals else float("nan")
            json_out.write_text(json.dumps({"plddt": plddt_vals, "mean_plddt": mean_plddt}))

            print(f"  → mean_pLDDT={mean_plddt:.1f}")

        except torch.cuda.OutOfMemoryError:
            print(f"  OOM — skipping {gene_id}", file=sys.stderr)
            torch.cuda.empty_cache()
            json_out.write_text(json.dumps({"plddt": [], "mean_plddt": None,
                                            "skipped": True, "reason": "OOM"}))
        except Exception as e:
            print(f"  ERROR: {e}", file=sys.stderr)
            json_out.write_text(json.dumps({"plddt": [], "mean_plddt": None,
                                            "skipped": True, "reason": str(e)}))

    print(f"\nDone. Output: {out_dir}")


if __name__ == "__main__":
    main()
