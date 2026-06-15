#!/usr/bin/env python3
"""
A5: Reciprocal best hit (RBH) check in ESM-2 embedding space for rescue assignments.

For each rescue locus (DIAMOND-dark + twilight), the forward search gave:
    Evo2_locus → nearest RefSeq lamprey protein (stored as human_hit in annotation CSV)

The reverse check asks:
    human_hit RefSeq protein → nearest Evo2 locus (searching all 231,387)

A rescue assignment is RBH+ if the reverse nearest is the same Evo2 locus that
initiated the forward search. RBH+ fraction is reported overall and stratified by
rescue class and hub status (from A4 rescue_hub_audit.tsv).

Hub loci cannot all be RBH+: if N loci point to hub X, at most 1 can be X's
reverse NN. So hub RBH+ fraction is approximately 1/degree. This is disclosed
in the output.

Requires: esm2_env (faiss-cpu, torch, pandas)
Run: conda run -n esm2_env env PYTHONNOUSERSITE=1 python3 a5_rescue_rbh_check.py

Output: RESULTS/tables/rescue_rbh_check.tsv
"""

from pathlib import Path
import numpy as np
import pandas as pd
import torch
import faiss

# ── PATHS ──────────────────────────────────────────────────────────────────
PROJECT_HOME = Path("/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation")
PROJECT_SCRATCH = Path("/dartfs-hpc/scratch/f007z2t/lamprey_annotation")
PROJECT_LAB = Path("/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation")
RESULTS = PROJECT_HOME / "RESULTS" / "tables"

RESCUE_CLF = RESULTS / "full_rescue_space_classification.csv"
ANNOTATION_CSV = Path(
    "/dartfs-hpc/scratch/f007z2t/lamprey_annotation/final_annotation_refseq/"
    "evo2_consensus_annotation_refseq_20260520_frozen.csv"
)
HUB_AUDIT = RESULTS / "rescue_hub_audit.tsv"
EVO2_EMB = PROJECT_SCRATCH / "esm2_results" / "evo2_embeddings_refseq_20260323.pt"
REFSEQ_EMB = PROJECT_LAB / "esm2_results" / "refseq_baseline_embeddings.pt"
OUT = RESULTS / "rescue_rbh_check.tsv"

RESCUE_CLASSES = {"Alignment-dark rescue", "Twilight-zone rescue"}
THRESHOLD = 0.9587


def load_emb_matrix(pt_path: Path) -> tuple[list[str], np.ndarray]:
    """Load a {id: tensor} PT file into parallel (names, matrix) with L2-normalisation."""
    d = torch.load(pt_path, map_location="cpu")
    names = list(d.keys())
    mat = np.vstack([d[k].float().numpy() for k in names])
    norms = np.linalg.norm(mat, axis=1, keepdims=True)
    mat = mat / np.maximum(norms, 1e-8)
    return names, mat.astype(np.float32)


def build_index(mat: np.ndarray) -> faiss.IndexFlatIP:
    idx = faiss.IndexFlatIP(mat.shape[1])
    idx.add(mat)
    return idx


def main():
    # ── 1. Load rescue classifications and annotation CSV ─────────────────
    print("Loading rescue classification…")
    clf = pd.read_csv(RESCUE_CLF)
    rescue = clf[clf["rescue_class"].isin(RESCUE_CLASSES)].copy()
    print(f"  {len(rescue):,} rescue loci")

    print("Loading annotation CSV…")
    ann = pd.read_csv(ANNOTATION_CSV, usecols=["evo2_id", "human_hit", "human_score"])
    ann = ann.rename(columns={"human_score": "emb_human_score"})
    ann = ann[ann["emb_human_score"] >= THRESHOLD]

    rescue_ann = rescue.merge(ann, left_on="gene_id", right_on="evo2_id", how="left")
    n_no_hit = rescue_ann["human_hit"].isna().sum()
    print(f"  {n_no_hit:,} rescue loci without embedding-space NN (excluded)")
    rescue_ann = rescue_ann.dropna(subset=["human_hit"])
    print(f"  {len(rescue_ann):,} rescue loci with human_hit → forward calls known")

    # ── 2. Load hub audit for hub/non-hub stratification ──────────────────
    hubs = pd.read_csv(HUB_AUDIT, sep="\t", usecols=["human_hit", "is_hub", "n_rescue"])
    rescue_ann = rescue_ann.merge(
        hubs.rename(columns={"human_hit": "hub_target", "n_rescue": "hub_degree"}),
        left_on="human_hit", right_on="hub_target", how="left"
    )
    rescue_ann["is_hub"] = rescue_ann["is_hub"].fillna(False)
    rescue_ann["hub_degree"] = rescue_ann["hub_degree"].fillna(1).astype(int)

    # ── 3. Load embeddings ─────────────────────────────────────────────────
    print(f"Loading RefSeq baseline embeddings ({REFSEQ_EMB})…")
    ref_names, ref_mat = load_emb_matrix(REFSEQ_EMB)
    ref_id_to_idx = {n: i for i, n in enumerate(ref_names)}
    print(f"  {len(ref_names):,} RefSeq proteins")

    print(f"Loading Evo2 embeddings ({EVO2_EMB})…")
    evo2_names, evo2_mat = load_emb_matrix(EVO2_EMB)
    evo2_id_to_idx = {n: i for i, n in enumerate(evo2_names)}
    print(f"  {len(evo2_names):,} Evo2 proteins")

    # ── 4. Build FAISS index over ALL Evo2 proteins (for reverse search) ──
    print("Building Evo2 FAISS index (reverse search)…")
    evo2_index = build_index(evo2_mat)
    print("  Index ready")

    # ── 5. Verify forward hits & compute reverse RBH ──────────────────────
    print("Computing RBH…")
    # Group by unique human_hit to do one reverse search per RefSeq protein
    unique_hits = rescue_ann["human_hit"].unique()
    print(f"  {len(unique_hits):,} unique human_hit RefSeq proteins to reverse-search")

    # Build query matrix from unique_hits that exist in ref_mat
    valid_hits = [h for h in unique_hits if h in ref_id_to_idx]
    n_missing = len(unique_hits) - len(valid_hits)
    if n_missing:
        print(f"  Warning: {n_missing} human_hit IDs not found in RefSeq embedding file")

    q_mat = np.vstack([ref_mat[ref_id_to_idx[h]] for h in valid_hits])
    scores, idxs = evo2_index.search(q_mat, 1)

    # Map: RefSeq protein → nearest Evo2 locus (in the full Evo2 space)
    refseq_to_reverse_nn = {
        h: evo2_names[idxs[i, 0]]
        for i, h in enumerate(valid_hits)
    }
    refseq_to_reverse_score = {
        h: float(scores[i, 0])
        for i, h in enumerate(valid_hits)
    }

    # ── 6. Annotate rescue loci with RBH status ────────────────────────────
    rescue_ann["reverse_nn"] = rescue_ann["human_hit"].map(refseq_to_reverse_nn)
    rescue_ann["reverse_score"] = rescue_ann["human_hit"].map(refseq_to_reverse_score)
    rescue_ann["rbh_plus"] = rescue_ann["gene_id"] == rescue_ann["reverse_nn"]

    # ── 7. Save ────────────────────────────────────────────────────────────
    out_cols = [
        "gene_id", "rescue_class", "human_hit", "emb_human_score",
        "is_hub", "hub_degree", "reverse_nn", "reverse_score", "rbh_plus",
    ]
    rescue_ann[out_cols].to_csv(OUT, sep="\t", index=False)
    print(f"\nSaved: {OUT}")

    # ── 8. Report ──────────────────────────────────────────────────────────
    print("\n=== RBH Summary ===")
    total = len(rescue_ann)
    rbh_n = rescue_ann["rbh_plus"].sum()
    print(f"Overall RBH+: {rbh_n:,}/{total:,}  ({100*rbh_n/total:.1f}%)")

    print("\nBy rescue class:")
    for cls, grp in rescue_ann.groupby("rescue_class"):
        n = len(grp)
        r = grp["rbh_plus"].sum()
        print(f"  {cls}: {r:,}/{n:,}  ({100*r/n:.1f}%)")

    print("\nBy hub status:")
    for is_hub, grp in rescue_ann.groupby("is_hub"):
        label = "Hub loci" if is_hub else "Non-hub loci"
        n = len(grp)
        r = grp["rbh_plus"].sum()
        print(f"  {label}: {r:,}/{n:,}  ({100*r/n:.1f}%)")

    # Theoretical max RBH+ for hubs (only 1 per hub can be RBH+)
    hub_rows = rescue_ann[rescue_ann["is_hub"]]
    n_unique_hubs = hub_rows["human_hit"].nunique()
    print(f"\n  Note: {len(hub_rows):,} hub loci point to only {n_unique_hubs} unique RefSeq proteins")
    print(f"  Theoretical max RBH+ for hub loci: {n_unique_hubs}/{len(hub_rows)} ({100*n_unique_hubs/len(hub_rows):.1f}%)")


if __name__ == "__main__":
    main()
