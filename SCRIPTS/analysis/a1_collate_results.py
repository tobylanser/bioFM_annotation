#!/usr/bin/env python3
"""
A1 calibration — collate ESMFold + Foldseek results into the verdict input TSV.

Reads:
  - manifests/batch_index.tsv         (gene_id → group mapping)
  - manifests/rescue_manifest.tsv     (gene_id → s_score)
  - esmfold_outputs/**/               (rank-001 PDB + scores JSON → mean pLDDT)
  - foldseek/foldseek_raw.tsv         (Foldseek hits → qtmscore)

Writes:
  RESULTS/tables/a1_tmscore_calibration.tsv
    columns: gene_id, group, s_score, tm_score, plddt

Usage:
  python3 SCRIPTS/analysis/a1_collate_results.py [--a1-root DIR] [--out TSV] [--pdb-root DIRNAME]
  --pdb-root: subdirectory under a1-root containing prediction outputs
              default: esmfold_outputs  (legacy ColabFold runs used colabfold_outputs)
"""

import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

A1_ROOT_DEFAULT  = Path("/dartfs-hpc/scratch/f007z2t/lamprey_annotation/a1_calibration")
OUT_DEFAULT      = Path("/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/RESULTS/tables/a1_tmscore_calibration.tsv")
PDB_ROOT_DEFAULT = "esmfold_outputs"   # ColabFold runs used "colabfold_outputs"
FOLDSEEK_COLS    = ["query", "target", "evalue", "gapopen", "pident", "nident",
                    "qlen", "tlen", "alnlen", "bits", "lddt", "qtmscore", "ttmscore"]


def extract_gene_id_from_pdb(pdb_path: Path) -> str:
    """Extract gene_id from a PDB filename produced by ColabFold or ESMFold.

    ColabFold: {gene_id}_unrelaxed_rank_001_alphafold2_ptm_model_1_seed_000.pdb
    ESMFold:   {gene_id}_rank_001.pdb
    Foldseek query field: {gene_id}_rank_001  (no .pdb extension)

    NOTE: must not use Path.stem — it strips versioned accessions like
    XP_075918595.1_rank_001 → "XP_075918595" (wrong; loses the .1 version).
    Always strip .pdb explicitly and split on _rank_.
    """
    name = pdb_path.name   # full filename, no directory part
    # Strip .pdb extension if present
    if name.endswith(".pdb"):
        name = name[:-4]
    # ColabFold pattern: _unrelaxed_rank_ or _relaxed_rank_
    m = re.match(r"^(.+?)_unrelaxed_rank_\d+|^(.+?)_relaxed_rank_\d+", name)
    if m:
        return m.group(1) or m.group(2)
    for sep in ("_unrelaxed", "_relaxed"):
        if sep in name:
            return name.split(sep)[0]
    # ESMFold pattern: {gene_id}_rank_NNN  (also Foldseek query field)
    if "_rank_" in name:
        return name.rsplit("_rank_", 1)[0]
    return name


def load_plddt_from_json(json_path: Path) -> float:
    """Return mean pLDDT from a ColabFold scores JSON file."""
    with open(json_path) as f:
        data = json.load(f)
    plddt = data.get("plddt")
    if plddt is None:
        return float("nan")
    return float(np.mean(plddt))


def collect_pdb_results(a1_root: Path, pdb_root_name: str) -> dict:
    """Walk {a1_root}/{pdb_root_name}/, return {gene_id: mean_plddt}."""
    pdb_root = a1_root / pdb_root_name
    if not pdb_root.exists():
        print(f"  WARNING: {pdb_root} does not exist — pLDDT will be NaN for all")
        return {}
    plddt_map = {}

    rank1_pdbs = list(pdb_root.rglob("*rank_001*.pdb"))
    print(f"  Found {len(rank1_pdbs)} rank-001 PDB files in {pdb_root_name}/")

    for pdb in rank1_pdbs:
        gene_id = extract_gene_id_from_pdb(pdb)
        # Scores JSON: ColabFold writes *scores*rank_001*.json; ESMFold writes *scores_rank_001.json
        json_candidates = list(pdb.parent.glob(f"*{gene_id}*scores*rank_001*.json"))
        if not json_candidates:
            json_candidates = list(pdb.parent.glob(f"*scores*rank_001*.json"))
        if json_candidates:
            plddt_map[gene_id] = load_plddt_from_json(json_candidates[0])
        else:
            plddt_map[gene_id] = float("nan")

    return plddt_map


def collect_foldseek_results(a1_root: Path) -> dict:
    """Parse foldseek_raw.tsv, return {gene_id: max_qtmscore}."""
    raw_tsv = a1_root / "foldseek" / "foldseek_raw.tsv"
    if not raw_tsv.exists() or raw_tsv.stat().st_size == 0:
        print("  WARNING: foldseek_raw.tsv missing or empty — tm_score will be 0 for all")
        return {}

    df = pd.read_csv(raw_tsv, sep="\t", names=FOLDSEEK_COLS, header=None)
    print(f"  Foldseek hits: {len(df)}")

    # Query field is the PDB filename from Foldseek; extract gene_id
    df["gene_id"] = df["query"].apply(lambda q: extract_gene_id_from_pdb(Path(q)))

    # Take max qtmscore per gene_id (best structural hit)
    top = df.groupby("gene_id")["qtmscore"].max().to_dict()
    return top


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--a1-root", type=Path, default=A1_ROOT_DEFAULT)
    ap.add_argument("--out", type=Path, default=OUT_DEFAULT)
    ap.add_argument("--pdb-root", default=PDB_ROOT_DEFAULT,
                    help="Subdirectory under --a1-root containing PDB outputs "
                         f"(default: {PDB_ROOT_DEFAULT}; ColabFold runs: colabfold_outputs)")
    args = ap.parse_args()

    a1_root = args.a1_root

    # ── Load manifests ─────────────────────────────────────────────────────
    print("=== Loading manifests ===")
    batch_index = pd.read_csv(a1_root / "manifests" / "batch_index.tsv", sep="\t")
    rescue_mf   = pd.read_csv(a1_root / "manifests" / "rescue_manifest.tsv", sep="\t")
    diamond_mf  = pd.read_csv(a1_root / "manifests" / "diamond_manifest.tsv", sep="\t")
    shuffled_mf = pd.read_csv(a1_root / "manifests" / "shuffled_manifest.tsv", sep="\t")

    s_score_map = dict(zip(rescue_mf["gene_id"], rescue_mf["s_score"]))
    # diamond_pos and shuffled have NaN s_score — included in manifests as nan

    print(f"  batch_index: {len(batch_index)} loci")
    print(f"  rescue: {len(rescue_mf)}, shuffled: {len(shuffled_mf)}, diamond_pos: {len(diamond_mf)}")

    # ── Collect structure prediction pLDDT ────────────────────────────────
    print(f"\n=== Collecting pLDDT from {args.pdb_root}/ ===")
    plddt_map = collect_pdb_results(a1_root, args.pdb_root)
    n_with_plddt = sum(1 for v in plddt_map.values() if not np.isnan(v))
    print(f"  pLDDT available: {n_with_plddt}/{len(plddt_map)}")

    # ── Collect Foldseek TM-scores ─────────────────────────────────────────
    print("\n=== Collecting Foldseek TM-scores ===")
    tm_map = collect_foldseek_results(a1_root)
    n_with_tm = len(tm_map)
    print(f"  Loci with Foldseek hit: {n_with_tm}")

    # Sanity-check the Foldseek join: if the TSV has rows but 0 rescue IDs matched,
    # gene_id extraction is broken (extension or version-suffix mismatch).
    if n_with_tm > 0:
        rescue_ids_set = set(rescue_mf["gene_id"])
        n_rescue_matched = sum(1 for g in rescue_ids_set if g in tm_map)
        if n_rescue_matched == 0:
            sample_tm = next(iter(tm_map))
            sample_rescue = next(iter(rescue_ids_set))
            raise RuntimeError(
                f"Foldseek has {n_with_tm} gene_id entries but 0 match rescue gene_ids — "
                f"ID format mismatch. Example Foldseek gene_id: {sample_tm!r}; "
                f"example rescue gene_id: {sample_rescue!r}"
            )
        print(f"  Rescue gene_ids matched in Foldseek: {n_rescue_matched}/{len(rescue_ids_set)}")

    # ── Build output TSV ───────────────────────────────────────────────────
    print("\n=== Building output TSV ===")
    rows = []
    n_missing_plddt = 0
    n_missing_tm    = 0

    for _, r in batch_index.iterrows():
        gid   = r["gene_id"]
        group = r["group"]
        s     = s_score_map.get(gid, float("nan"))
        plddt = plddt_map.get(gid, float("nan"))
        tm    = tm_map.get(gid, 0.0)  # 0.0 = no structural match found

        if np.isnan(plddt):
            n_missing_plddt += 1
        if gid not in tm_map:
            n_missing_tm += 1

        rows.append({"gene_id": gid, "group": group, "s_score": s,
                     "tm_score": tm, "plddt": plddt})

    out_df = pd.DataFrame(rows)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(args.out, sep="\t", index=False, float_format="%.6f")

    print(f"  Output: {args.out}")
    print(f"  Total loci: {len(out_df)}")
    print(f"  Missing pLDDT (ColabFold incomplete): {n_missing_plddt}")
    print(f"  Missing TM-score (no Foldseek hit): {n_missing_tm}")
    print()
    for group in ("rescue", "shuffled", "diamond_pos"):
        sub = out_df[out_df["group"] == group]
        n_total = len(sub)
        n_fold  = (sub["tm_score"] >= 0.5).sum()
        print(f"  {group}: n={n_total}, TM≥0.5={n_fold} ({100*n_fold/max(n_total,1):.1f}%)")

    print("\nNext:")
    print(f"  python3 SCRIPTS/analysis/a1_verdict.py {args.out} --out a1_verdict_report.txt")
    print(f"  (re-run with --pdb-root colabfold_outputs to use legacy ColabFold outputs)")


if __name__ == "__main__":
    main()
