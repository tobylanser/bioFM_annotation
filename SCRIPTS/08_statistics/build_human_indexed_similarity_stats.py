#!/usr/bin/env python3
"""Build human-gene-indexed ESM similarity statistics.

This analysis asks whether each human gene has a close structural-space
neighbor in the sea lamprey RefSeq+Evo2 protein universe. The output is one row
per human gene symbol, suitable for competitive gene-set tests such as
limma::cameraPR. This avoids treating all lamprey-human pairwise similarities
as independent observations.
"""
from __future__ import annotations

import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd
import torch

try:
    import faiss
except ImportError as exc:  # pragma: no cover - environment guard
    raise SystemExit(
        "This script requires faiss. Run it in the ESM/FAISS environment "
        "(for example, esm2_env)."
    ) from exc


BASE = Path("/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation")
LAB = Path("/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation")
SCRATCH = Path("/dartfs-hpc/scratch/f007z2t/lamprey_annotation")

DEFAULT_HUMAN_EMB = LAB / "esm2_results/new_species/human_UP000005640_embeddings.pt"
DEFAULT_HUMAN_FASTA = LAB / "esm2_results/new_species/human_UP000005640.fasta"
DEFAULT_LAMPREY_REFSEQ_EMB = LAB / "esm2_results/refseq_baseline_embeddings.pt"
DEFAULT_LAMPREY_EVO2_EMB = SCRATCH / "esm2_results/evo2_embeddings_refseq_20260323.pt"
DEFAULT_OCTOPUS_EMB = LAB / "esm2_results/new_species/octopus_sinensis_UP000515154_embeddings.pt"
DEFAULT_ZFISH_EMB = LAB / "esm2_results/new_species/zebrafish_UP000000437_embeddings.pt"
DEFAULT_SHARK_EMB = LAB / "esm2_results/new_species/elephant_shark_UP000314986_embeddings.pt"
DEFAULT_OUT = BASE / "RESULTS/tables/human_indexed_similarity_stats.csv"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--human-emb", type=Path, default=DEFAULT_HUMAN_EMB)
    parser.add_argument("--human-fasta", type=Path, default=DEFAULT_HUMAN_FASTA)
    parser.add_argument("--lamprey-refseq-emb", type=Path, default=DEFAULT_LAMPREY_REFSEQ_EMB)
    parser.add_argument("--lamprey-evo2-emb", type=Path, default=DEFAULT_LAMPREY_EVO2_EMB)
    parser.add_argument("--octopus-emb", type=Path, default=DEFAULT_OCTOPUS_EMB)
    parser.add_argument("--zfish-emb", type=Path, default=DEFAULT_ZFISH_EMB)
    parser.add_argument("--shark-emb", type=Path, default=DEFAULT_SHARK_EMB)
    parser.add_argument("--top-k", type=int, default=5)
    parser.add_argument("--batch-size", type=int, default=512)
    parser.add_argument("--device", default="auto", choices=["auto", "cuda", "cpu"])
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    return parser.parse_args()


def require_file(path: Path, label: str) -> None:
    if not path.exists():
        raise SystemExit(f"Missing {label}: {path}")


def load_embedding_dict(path: Path) -> dict[str, object]:
    require_file(path, "embedding file")
    data = torch.load(path, map_location="cpu")
    if not isinstance(data, dict) or not data:
        raise SystemExit(f"Embedding file is not a non-empty dict: {path}")
    return data


def tensor_to_numpy(value: object) -> np.ndarray:
    if isinstance(value, torch.Tensor):
        arr = value.detach().float().cpu().numpy()
    else:
        arr = np.asarray(value, dtype=np.float32)
    arr = np.squeeze(arr).astype("float32")
    if arr.ndim != 1:
        raise ValueError(f"Expected 1D embedding, got shape {arr.shape}")
    return arr


def embedding_matrix(data: dict[str, object]) -> tuple[list[str], np.ndarray]:
    names = list(data.keys())
    matrix = np.vstack([tensor_to_numpy(data[name]) for name in names]).astype("float32")
    if matrix.ndim != 2 or matrix.shape[1] != 1280:
        raise SystemExit(f"Expected an N x 1280 embedding matrix, got {matrix.shape}")
    return names, matrix


def parse_human_fasta_symbols(path: Path) -> pd.DataFrame:
    require_file(path, "human FASTA")
    rows = []
    current = None
    with path.open() as handle:
        for line in handle:
            if not line.startswith(">"):
                continue
            header = line[1:].strip()
            token = header.split()[0]
            if "|" in token:
                parts = token.split("|")
                accession = parts[1] if len(parts) > 1 else token
                entry = parts[2] if len(parts) > 2 else ""
            else:
                accession = token
                entry = ""
            match = re.search(r"\bGN=([^\s]+)", header)
            symbol = match.group(1).strip() if match else ""
            rows.append(
                {
                    "human_protein_key": token,
                    "human_uniprot_acc": accession.split("-")[0],
                    "human_entry": entry,
                    "human_symbol": symbol,
                }
            )
            current = header
    if not rows:
        raise SystemExit(f"No FASTA headers parsed from {path}")
    df = pd.DataFrame(rows).drop_duplicates("human_protein_key")
    with_symbols = int(df["human_symbol"].astype(bool).sum())
    print(f"  Parsed human FASTA metadata: {len(df):,} proteins; {with_symbols:,} with GN=")
    return df


def nearest_scores(
    query: np.ndarray,
    target: np.ndarray,
    target_names: list[str],
    top_k: int,
    label: str,
    device: str,
    batch_size: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    k = min(top_k, len(target_names))
    use_cuda = device == "cuda" or (device == "auto" and torch.cuda.is_available())
    if use_cuda:
        target_tensor = torch.from_numpy(target).float()
        query_tensor = torch.from_numpy(query).float()
        target_tensor = torch.nn.functional.normalize(target_tensor, dim=1).to("cuda")
        query_tensor = torch.nn.functional.normalize(query_tensor, dim=1)
        best_scores = []
        mean_scores = []
        best_indices = []
        with torch.no_grad():
            for start in range(0, query_tensor.shape[0], batch_size):
                batch = query_tensor[start:start + batch_size].to("cuda", non_blocking=True)
                sims = batch @ target_tensor.T
                top_scores, top_idx = torch.topk(sims, k=k, dim=1)
                best_scores.append(top_scores[:, 0].detach().cpu())
                mean_scores.append(top_scores.mean(dim=1).detach().cpu())
                best_indices.append(top_idx[:, 0].detach().cpu())
                del batch, sims, top_scores, top_idx
        max_scores = torch.cat(best_scores).numpy().astype("float32")
        mean_topk = torch.cat(mean_scores).numpy().astype("float32")
        idx0 = torch.cat(best_indices).numpy()
        best_names = np.array(target_names, dtype=object)[idx0]
        print(
            f"  {label}: targets={len(target_names):,}; "
            f"max range={max_scores.min():.4f}-{max_scores.max():.4f}; "
            f"k={k}; device=cuda; batch={batch_size}",
            flush=True,
        )
        return max_scores, mean_topk, best_names

    q = np.ascontiguousarray(query.copy())
    t = np.ascontiguousarray(target.copy())
    faiss.normalize_L2(q)
    faiss.normalize_L2(t)
    index = faiss.IndexFlatIP(t.shape[1])
    index.add(t)
    scores, idx = index.search(q, k)
    max_scores = scores[:, 0].astype("float32")
    mean_topk = scores.mean(axis=1).astype("float32")
    best_names = np.array(target_names, dtype=object)[idx[:, 0]]
    print(
        f"  {label}: targets={len(target_names):,}; "
        f"max range={max_scores.min():.4f}-{max_scores.max():.4f}; "
        f"k={k}; device=cpu-faiss"
    )
    return max_scores, mean_topk, best_names


def combine_lamprey_embeddings(paths: list[Path]) -> tuple[list[str], np.ndarray]:
    all_names: list[str] = []
    all_matrices: list[np.ndarray] = []
    for path in paths:
        data = load_embedding_dict(path)
        names, matrix = embedding_matrix(data)
        prefix = path.stem.replace("_embeddings", "")
        all_names.extend([f"{prefix}:{name}" for name in names])
        all_matrices.append(matrix)
        print(f"  Loaded {len(names):,} lamprey embeddings from {path}")
    return all_names, np.vstack(all_matrices).astype("float32")


def collapse_to_human_gene(protein_df: pd.DataFrame) -> pd.DataFrame:
    named = protein_df[protein_df["human_symbol"].astype(str).str.len() > 0].copy()
    if named.empty:
        raise SystemExit("No human proteins had gene symbols; cannot run gene-set analysis.")

    agg = (
        named.groupby("human_symbol", as_index=False)
        .agg(
            max_lamprey=("max_lamprey", "max"),
            mean_top5_lamprey=("mean_top5_lamprey", "max"),
            best_lamprey_protein=("best_lamprey_protein", "first"),
            max_octopus=("max_octopus", "max"),
            max_zfish=("max_zfish", "max"),
            max_shark=("max_shark", "max"),
            n_human_proteins=("human_protein_key", "nunique"),
            representative_uniprot=("human_uniprot_acc", "first"),
        )
    )
    agg["delta_lamprey_vs_octopus"] = agg["max_lamprey"] - agg["max_octopus"]
    agg["delta_lamprey_vs_zfish"] = agg["max_lamprey"] - agg["max_zfish"]
    agg["delta_lamprey_vs_shark"] = agg["max_lamprey"] - agg["max_shark"]
    agg = agg.sort_values("human_symbol")

    variances = agg[
        ["max_lamprey", "mean_top5_lamprey", "max_octopus", "delta_lamprey_vs_octopus"]
    ].std(numeric_only=True)
    near_flat = variances[variances < 1e-6]
    if not near_flat.empty:
        raise SystemExit(f"Near-constant output statistics: {near_flat.to_dict()}")
    print(f"  Collapsed to {len(agg):,} human gene symbols")
    print("  Statistic std-dev:")
    for col, value in variances.items():
        print(f"    {col}: {value:.6f}")
    return agg


def main() -> None:
    args = parse_args()
    for label, path in {
        "human embeddings": args.human_emb,
        "human FASTA": args.human_fasta,
        "lamprey RefSeq embeddings": args.lamprey_refseq_emb,
        "lamprey Evo2 embeddings": args.lamprey_evo2_emb,
        "octopus embeddings": args.octopus_emb,
        "zebrafish embeddings": args.zfish_emb,
        "elephant shark embeddings": args.shark_emb,
    }.items():
        require_file(path, label)

    print("=" * 80)
    print("BUILD HUMAN-GENE-INDEXED ESM SIMILARITY STATISTICS")
    print("=" * 80)

    human_meta = parse_human_fasta_symbols(args.human_fasta)
    human_names, human_matrix = embedding_matrix(load_embedding_dict(args.human_emb))
    human_df = pd.DataFrame({"human_protein_key": human_names})
    human_df = human_df.merge(human_meta, on="human_protein_key", how="left")
    missing_symbol = int(human_df["human_symbol"].isna().sum() + human_df["human_symbol"].eq("").sum())
    print(f"  Human embeddings: {len(human_df):,}; missing GN= after join: {missing_symbol:,}")

    print("\nStep 1: Build sea lamprey RefSeq+Evo2 target index")
    lamprey_names, lamprey_matrix = combine_lamprey_embeddings(
        [args.lamprey_refseq_emb, args.lamprey_evo2_emb]
    )
    scores, mean_topk, best_names = nearest_scores(
        human_matrix,
        lamprey_matrix,
        lamprey_names,
        args.top_k,
        "human -> sea lamprey RefSeq+Evo2",
        args.device,
        args.batch_size,
    )
    human_df["max_lamprey"] = scores
    human_df[f"mean_top{args.top_k}_lamprey"] = mean_topk
    if args.top_k != 5:
        human_df["mean_top5_lamprey"] = mean_topk
    human_df["best_lamprey_protein"] = best_names

    print("\nStep 2: Query comparison species")
    for label, path, out_col in (
        ("human -> octopus", args.octopus_emb, "max_octopus"),
        ("human -> zebrafish", args.zfish_emb, "max_zfish"),
        ("human -> elephant shark", args.shark_emb, "max_shark"),
    ):
        target_names, target_matrix = embedding_matrix(load_embedding_dict(path))
        max_scores, _, best_target = nearest_scores(
            human_matrix,
            target_matrix,
            target_names,
            1,
            label,
            args.device,
            args.batch_size,
        )
        human_df[out_col] = max_scores
        human_df[f"best_{out_col.removeprefix('max_')}_protein"] = best_target

    print("\nStep 3: Collapse isoforms/proteins to human gene symbols")
    gene_df = collapse_to_human_gene(human_df)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    gene_df.to_csv(args.out, index=False)
    print(f"\nSaved: {args.out}")


if __name__ == "__main__":
    main()
