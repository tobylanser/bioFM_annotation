#!/usr/bin/env python3
"""
Re-run exon-level comparison using the post-processed masked Evo2 gene set.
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
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    outdir = Path(args.output)
    outdir.mkdir(parents=True, exist_ok=True)

    truth = parse_gtf_gff(args.truth)
    braker = parse_gtf_gff(args.braker)
    evo2_post = parse_gtf_gff(args.evo2_post)

    df = pd.DataFrame([
        {"Model": "BRAKER (Masked)", **calculate_overlap_metrics(truth, braker)},
        {"Model": "Evo2 (Post-processed)", **calculate_overlap_metrics(truth, evo2_post)},
    ])
    df.to_csv(outdir / "masked_postprocessed_genomic_metrics.csv", index=False)
    print(df.to_string(index=False))


if __name__ == "__main__":
    main()
