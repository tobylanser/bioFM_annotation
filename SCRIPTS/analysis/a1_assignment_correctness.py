#!/usr/bin/env python3
"""
A1 supplemental analysis — assignment correctness test.

Tests whether the ESM-2 embedding assigned each high-confidence rescue locus
to a structurally consistent human reference protein.

For the ~5% of rescue loci whose ESMFold model achieves mean pLDDT >= 70,
this asks: does the rescue structure TM-align to PDB100 structures of the
assigned human protein better than to randomly drawn PDB100 structures?

The null here is random assignment, not the scramble floor (which was too
thin to adjudicate). This test carries its own null and sidesteps the
INSUFFICIENT_DATA token entirely.

Mapping chain:
  rescue gene_id
    → annotation frozen CSV (human_hit = lamprey XP_ = assigned reference)
    → refseq_gene_human_symbol_map.csv (lamprey XP_ → human UniProt)
    → sifts_uniprot_pdb.csv (human UniProt → PDB chain IDs)
    → foldseek_raw.tsv (rescue PDB → PDB chain → qtmscore)

Outputs:
  a1_assignment_correctness.tsv  — per-locus results
  a1_assignment_correctness_summary.txt — statistical summary
"""

import argparse
import hashlib
import json
import random
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu


PLDDT_FLOOR = 70.0
N_RANDOM_DRAWS = 100
MIN_HITS_FOR_TEST = 5


def load_plddt_map(esmfold_root: Path, rescue_ids: set) -> dict:
    """Return {gene_id: mean_plddt} for all folded rescue loci."""
    best = {}
    for json_f in esmfold_root.rglob("*_scores_rank_001.json"):
        gene_id = json_f.stem.replace("_scores_rank_001", "")
        if gene_id not in rescue_ids:
            continue
        d = json.loads(json_f.read_text())
        if d.get("skipped") or d.get("mean_plddt") is None:
            continue
        mp = float(d["mean_plddt"])
        if gene_id not in best or best[gene_id] < mp:
            best[gene_id] = mp
    return best


def load_foldseek(foldseek_tsv: Path) -> dict:
    """Return {query_gene_id: [(target_pdb_id, qtmscore), ...]} sorted by qtmscore desc."""
    cols = ["query", "target", "evalue", "gapopen", "pident", "nident",
            "qlen", "tlen", "alnlen", "bits", "lddt", "qtmscore", "ttmscore"]
    df = pd.read_csv(foldseek_tsv, sep="\t", header=None, names=cols)

    # Foldseek query field: {gene_id}_rank_001  (no .pdb extension in actual output)
    # Pattern makes .pdb optional to handle both staging conventions.
    df["gene_id"] = df["query"].str.replace(r"_rank_\d+(?:\.pdb)?$", "", regex=True)
    # target: extract 4-char PDB ID (lowercase)
    df["pdb_id"] = df["target"].str[:4].str.lower()

    result = defaultdict(list)
    for _, row in df.iterrows():
        result[row["gene_id"]].append((row["pdb_id"], float(row["qtmscore"])))

    # Sort by qtmscore descending
    for gid in result:
        result[gid].sort(key=lambda x: x[1], reverse=True)

    return dict(result)


def load_sifts(sifts_csv: Path) -> dict:
    """Return {uniprot_acc: set(pdb_id)} from SIFTS uniprot_pdb.csv."""
    mapping = {}
    with open(sifts_csv) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#") or line.startswith("SP_PRIMARY"):
                continue
            parts = line.split(",", 1)
            if len(parts) != 2:
                continue
            uniprot, pdb_str = parts
            pdb_ids = {p.strip().lower() for p in pdb_str.split(";") if p.strip()}
            mapping[uniprot.strip()] = pdb_ids
    return mapping


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--foldseek-tsv", required=True,
                    help="Foldseek raw output TSV (foldseek_raw.tsv)")
    ap.add_argument("--esmfold-root", default="a1_calibration/esmfold_outputs",
                    help="Root of ESMFold output directories")
    ap.add_argument("--rescue-manifest", required=True,
                    help="rescue_manifest.tsv (gene_id, group, s_score, length_aa)")
    ap.add_argument("--annotation-csv", required=True,
                    help="Frozen annotation CSV (evo2_consensus_annotation_refseq_*.csv)")
    ap.add_argument("--symbol-map", required=True,
                    help="refseq_gene_human_symbol_map.csv (protein_id → human_uniprot_acc)")
    ap.add_argument("--sifts-csv", required=True,
                    help="sifts_uniprot_pdb.csv (UniProt → PDB IDs)")
    ap.add_argument("--plddt-floor", type=float, default=PLDDT_FLOOR)
    ap.add_argument("--n-random", type=int, default=N_RANDOM_DRAWS)
    ap.add_argument("--out-dir", default="RESULTS/tables")
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    print("Loading rescue manifest...")
    rescue = pd.read_csv(args.rescue_manifest, sep="\t")
    rescue_ids = set(rescue["gene_id"])
    print(f"  {len(rescue_ids)} rescue loci")

    print("Loading pLDDT values from ESMFold JSONs...")
    plddt_map = load_plddt_map(Path(args.esmfold_root), rescue_ids)
    high_conf = {g: p for g, p in plddt_map.items() if p >= args.plddt_floor}
    print(f"  {len(plddt_map)} folded; {len(high_conf)} with pLDDT >= {args.plddt_floor}")

    print("Loading annotation table...")
    ann = pd.read_csv(args.annotation_csv)
    ann = ann[ann["evo2_id"].isin(rescue_ids)][["evo2_id", "human_hit"]].copy()
    ann.columns = ["gene_id", "assigned_xp"]
    ann = ann.drop_duplicates("gene_id").set_index("gene_id")

    print("Loading symbol map (lamprey XP → human UniProt)...")
    sym = pd.read_csv(args.symbol_map)
    # protein_id = lamprey XP accession; human_uniprot_acc = human UniProt
    xp_to_uniprot = dict(zip(sym["protein_id"], sym["human_uniprot_acc"]))
    print(f"  {len(xp_to_uniprot)} lamprey XP → UniProt mappings")

    print("Loading SIFTS (UniProt → PDB IDs)...")
    sifts = load_sifts(Path(args.sifts_csv))
    print(f"  {len(sifts)} UniProt entries in SIFTS")

    print("Loading Foldseek raw results...")
    fs = load_foldseek(Path(args.foldseek_tsv))
    print(f"  {len(fs)} query gene_ids have Foldseek hits")
    n_rescue_hits = sum(1 for g in rescue_ids if g in fs)
    if len(fs) > 0 and n_rescue_hits == 0:
        sample_fs = next(iter(fs))
        sample_rescue = next(iter(rescue_ids))
        raise RuntimeError(
            f"Foldseek has {len(fs)} gene_ids but 0 match rescue_ids — "
            f"ID format mismatch. Example Foldseek gene_id: {sample_fs!r}; "
            f"example rescue_id: {sample_rescue!r}"
        )
    print(f"  {n_rescue_hits}/{len(rescue_ids)} rescue loci matched in Foldseek")

    # Collect all observed PDB IDs across all queries (for random draw pool)
    all_pdb_ids_in_foldseek = set()
    for hits in fs.values():
        for pdb_id, _ in hits:
            all_pdb_ids_in_foldseek.add(pdb_id)
    all_pdb_list = sorted(all_pdb_ids_in_foldseek)
    print(f"  {len(all_pdb_list)} unique PDB IDs in Foldseek output")

    print(f"\nRunning assignment-correctness test on {len(high_conf)} high-pLDDT loci...")

    results = []
    for gene_id, plddt in sorted(high_conf.items()):
        row = {
            "gene_id": gene_id,
            "mean_plddt": plddt,
            "assigned_xp": None,
            "human_uniprot": None,
            "n_sifts_pdb": 0,
            "n_assigned_hits": 0,
            "tm_assigned_max": float("nan"),
            "tm_random_median": float("nan"),
            "tm_assigned_beats_random": None,
            "top_fs_pdb": None,
            "top_fs_tm": float("nan"),
            "rng_seed": None,
            "status": "no_data",
        }

        # Assigned reference (lamprey XP)
        if gene_id not in ann.index:
            row["status"] = "no_annotation"
            results.append(row)
            continue
        xp = ann.loc[gene_id, "assigned_xp"]
        if pd.isna(xp):
            row["status"] = "no_assigned_xp"
            results.append(row)
            continue
        row["assigned_xp"] = xp

        # Human UniProt
        uniprot = xp_to_uniprot.get(xp)
        if uniprot is None:
            row["status"] = "no_uniprot"
            results.append(row)
            continue
        row["human_uniprot"] = uniprot

        # SIFTS PDB IDs for this UniProt
        sifts_pdb_ids = sifts.get(uniprot, set())
        row["n_sifts_pdb"] = len(sifts_pdb_ids)

        # Foldseek hits for this rescue locus
        hits = fs.get(gene_id, [])
        if not hits:
            row["status"] = "no_foldseek_hits"
            results.append(row)
            continue

        # Aggregate to per-4-char-PDB max TM — multiple chains of the same PDB collapse
        # to one 4-char key (str[:4]); take the maximum across chains explicitly.
        hit_dict: dict[str, float] = {}
        for pdb_id, tm in hits:
            if tm > hit_dict.get(pdb_id, 0.0):
                hit_dict[pdb_id] = tm
        if hits:
            row["top_fs_pdb"] = hits[0][0]
            row["top_fs_tm"] = hits[0][1]

        # TM(assigned): max TM across SIFTS PDB entries that appear in Foldseek
        assigned_tms = [hit_dict[p] for p in sifts_pdb_ids if p in hit_dict]
        row["n_assigned_hits"] = len(assigned_tms)

        if not assigned_tms:
            row["status"] = "assigned_not_in_pdb100"
            results.append(row)
            continue

        row["tm_assigned_max"] = max(assigned_tms)

        # TM(random): draw N_RANDOM random PDB IDs NOT from assigned set,
        # extract their TM scores (only those that appear in Foldseek output)
        non_assigned_hits = [(p, t) for p, t in hit_dict.items()
                             if p not in sifts_pdb_ids]
        if len(non_assigned_hits) < MIN_HITS_FOR_TEST:
            row["status"] = "too_few_random_hits"
            results.append(row)
            continue

        # hashlib-based seed: reproducible across processes (hash() is PYTHONHASHSEED-salted)
        seed = int.from_bytes(hashlib.md5(gene_id.encode()).digest()[:4], "big")
        random.seed(seed)
        row["rng_seed"] = seed
        sample_size = min(args.n_random, len(non_assigned_hits))
        random_hits = random.sample(non_assigned_hits, sample_size)
        random_tms = [t for _, t in random_hits]
        row["tm_random_median"] = float(np.median(random_tms))
        row["tm_assigned_beats_random"] = int(row["tm_assigned_max"] > row["tm_random_median"])
        row["status"] = "ok"

        results.append(row)

    df_out = pd.DataFrame(results)
    out_tsv = out_dir / "a1_assignment_correctness.tsv"
    df_out.to_csv(out_tsv, sep="\t", index=False)
    print(f"\nPer-locus results: {out_tsv}")

    # Summary
    ok = df_out[df_out["status"] == "ok"]
    no_pdb = df_out[df_out["status"] == "assigned_not_in_pdb100"]
    summary_lines = []
    summary_lines.append("=== A1 Assignment-Correctness Test ===\n")
    summary_lines.append(f"High-pLDDT rescue loci (pLDDT >= {args.plddt_floor}): {len(high_conf)}")
    summary_lines.append(f"Status breakdown:")
    for status, n in df_out["status"].value_counts().items():
        summary_lines.append(f"  {status}: {n}")
    summary_lines.append("")

    # Report the assigned-reference join rate: among loci that reached the SIFTS PDB
    # lookup (i.e., had Foldseek hits AND resolved UniProt), what fraction had the
    # assigned protein's SIFTS PDB IDs actually present in their Foldseek hit rows?
    # This join is NOT guarded by the gene-level assertion above.
    n_reached_sifts = int(df_out["status"].isin(
        ["ok", "too_few_random_hits", "assigned_not_in_pdb100"]).sum())
    n_ref_present = int(df_out["status"].isin(["ok", "too_few_random_hits"]).sum())
    if n_reached_sifts > 0:
        summary_lines.append(
            f"Assigned-reference PDB found in Foldseek hits: "
            f"{n_ref_present}/{n_reached_sifts} "
            f"({100*n_ref_present/n_reached_sifts:.0f}%) of loci reaching SIFTS join"
        )
        summary_lines.append("")

    if len(ok) > 0:
        n_beats = ok["tm_assigned_beats_random"].sum()
        concordance = n_beats / len(ok)
        summary_lines.append(f"Testable loci (assigned protein in PDB100): {len(ok)}")
        summary_lines.append(f"  TM(assigned) > median TM(random): {n_beats}/{len(ok)} = {concordance:.3f}")
        summary_lines.append(f"  Mean TM(assigned): {ok['tm_assigned_max'].mean():.3f}")
        summary_lines.append(f"  Mean TM(random_median): {ok['tm_random_median'].mean():.3f}")

        # Population-level test
        if len(ok) >= 10:
            stat, p = mannwhitneyu(ok["tm_assigned_max"], ok["tm_random_median"],
                                    alternative="greater")
            summary_lines.append(f"  Mann-Whitney U (assigned > random): U={stat:.0f}, p={p:.4f}")

        summary_lines.append("")
        summary_lines.append(f"Loci where assigned UniProt has no PDB100 entry: {len(no_pdb)}")
        summary_lines.append("  (These require AlphaFold-DB TM comparison — see AlphaFold-DB note)")
        summary_lines.append("")

        # Top-hit concordance: does Foldseek best hit match assigned protein?
        both = df_out[df_out["top_fs_pdb"].notna() & df_out["human_uniprot"].notna()].copy()
        if len(both) > 0:
            # Check if top hit PDB is in the assigned protein's SIFTS set
            both["top_in_assigned"] = both.apply(
                lambda r: r["top_fs_pdb"] in sifts.get(r["human_uniprot"], set()), axis=1)
            n_topconc = both["top_in_assigned"].sum()
            summary_lines.append(
                f"Best-hit concordance (top Foldseek hit = assigned protein's PDB): "
                f"{n_topconc}/{len(both)} = {n_topconc/len(both):.3f}")
        summary_lines.append("")

    summary_lines.append("Interpretation:")
    summary_lines.append("  concordance > 0.5 → assignment-correctness evidence (B1/B4 direction)")
    summary_lines.append("  concordance ≈ 0.5 → no structural preference (B3 direction)")
    summary_lines.append("  Note: restricted to pLDDT>=70 minority (~5% of rescue). The 88%")
    summary_lines.append("  undetermined population cannot be tested by this method.")

    summary = "\n".join(summary_lines)
    print("\n" + summary)

    out_txt = out_dir / "a1_assignment_correctness_summary.txt"
    out_txt.write_text(summary + "\n")
    print(f"Summary: {out_txt}")


if __name__ == "__main__":
    main()
