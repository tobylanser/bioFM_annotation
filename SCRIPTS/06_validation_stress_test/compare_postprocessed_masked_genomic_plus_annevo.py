#!/usr/bin/env python3
"""
Re-run exon-level comparison using post-processed masked BRAKER, Evo2, and
optionally ANNEVO gene sets.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from step104d_compare_masked_zebrafish import calculate_overlap_metrics, parse_gtf_gff


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--truth", required=True)
    parser.add_argument("--braker", required=True)
    parser.add_argument("--evo2-post", required=True)
    parser.add_argument("--annevo-post")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    outdir = Path(args.output)
    outdir.mkdir(parents=True, exist_ok=True)

    truth = parse_gtf_gff(args.truth)
    braker = parse_gtf_gff(args.braker)
    evo2_post = parse_gtf_gff(args.evo2_post)

    rows = [
        {"Model": "BRAKER (Masked)", **calculate_overlap_metrics(truth, braker)},
        {"Model": "Evo2 (Post-processed)", **calculate_overlap_metrics(truth, evo2_post)},
    ]

    if args.annevo_post:
        annevo_post = parse_gtf_gff(args.annevo_post)
        rows.append({"Model": "ANNEVO (Post-processed)", **calculate_overlap_metrics(truth, annevo_post)})

    df = pd.DataFrame(rows)
    df.to_csv(outdir / "masked_postprocessed_genomic_metrics_plus_annevo.csv", index=False)
    print(df.to_string(index=False))


if __name__ == "__main__":
    main()
