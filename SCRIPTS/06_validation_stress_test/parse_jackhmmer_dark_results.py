#!/usr/bin/env python3
"""
Parse jackhmmer tblout results from run_jackhmmer_dark_sample.sh (SLURM 8779117).
Summarizes hit/no-hit rate for 50 alignment-dark Evo2 loci vs human proteome.
Outputs:
  RESULTS/tables/jackhmmer_dark_sample_summary.tsv
  RESULTS/tables/flagship_profile_search_baseline.tsv (appended rows)
"""
from pathlib import Path
import csv

BASE = Path(__file__).resolve().parents[2]
RESULTS_DIR = Path("/dartfs-hpc/scratch/f007z2t/lamprey_annotation/jackhmmer_dark/results")
SAMPLE_CSV = BASE / "RESULTS/tables/jackhmmer_dark_sample_ids.csv"
OUT_TSV = BASE / "RESULTS/tables/jackhmmer_dark_sample_summary.tsv"

def parse_tblout(tblout_path: Path) -> list[dict]:
    hits = []
    with open(tblout_path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 10:
                continue
            hits.append({
                "target_name": parts[0],
                "target_accession": parts[1],
                "query_name": parts[2],
                "evalue": float(parts[4]),
                "score": float(parts[5]),
            })
    return hits


def main():
    import pandas as pd

    sample = pd.read_csv(SAMPLE_CSV)
    rows = []

    n_hit = 0
    n_nohit = 0

    for _, row in sample.iterrows():
        gid = row["gene_id"]
        score = row["human_score"]
        name = row.get("final_name", "")
        tblout = RESULTS_DIR / f"{gid}.tblout"

        if not tblout.exists():
            status = "result_missing"
            top_hit = top_evalue = top_score = n_hits = ""
        else:
            hits = parse_tblout(tblout)
            n_hits = len(set(h["target_name"] for h in hits))
            if hits:
                top = min(hits, key=lambda h: h["evalue"])
                top_hit = top["target_name"]
                top_evalue = top["evalue"]
                top_score = top["score"]
                status = "hit"
                n_hit += 1
            else:
                top_hit = top_evalue = top_score = ""
                status = "no_hit"
                n_nohit += 1

        rows.append({
            "gene_id": gid,
            "final_name": name,
            "esm2_score": score,
            "jackhmmer_status": status,
            "top_hit": top_hit,
            "top_evalue": top_evalue,
            "top_score": top_score,
            "n_unique_hits": n_hits,
            "db": "human_UP000005640_9606",
            "iterations": 3,
            "tool": "jackhmmer/HMMER3.4",
        })

    out_df = pd.DataFrame(rows)
    out_df.to_csv(OUT_TSV, sep="\t", index=False)

    total = n_hit + n_nohit
    print(f"Alignment-dark jackhmmer summary (n={total}):")
    print(f"  Hit (detectable by jackhmmer):     {n_hit}/{total} ({100*n_hit/total:.1f}%)")
    print(f"  No-hit (still dark after jackhmmer): {n_nohit}/{total} ({100*n_nohit/total:.1f}%)")
    print(f"Written to {OUT_TSV}")


if __name__ == "__main__":
    main()
