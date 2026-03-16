#!/usr/bin/env python3
"""Build post-processed transcript and protein catalogs from ANNEVO GFF."""

from __future__ import annotations

import argparse
from pathlib import Path

from postprocess_masked_predictions import build_catalog, normalize_seqid, parse_attributes


def parse_annevo_exons(gff_path: Path) -> dict[str, dict]:
    transcripts: dict[str, dict] = {}
    with gff_path.open() as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2].lower() != "exon":
                continue
            attrs = parse_attributes(parts[8])
            tx_id = attrs.get("Parent")
            if not tx_id:
                continue
            seqid = normalize_seqid(parts[0])
            start = int(parts[3])
            end = int(parts[4])
            strand = parts[6]
            rec = transcripts.setdefault(tx_id, {"seqid": seqid, "strand": strand, "exons": []})
            rec["exons"].append((start, end))
    return transcripts


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--genome", required=True)
    parser.add_argument("--annevo", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--prefix", default="annevo_masked")
    parser.add_argument("--label", default="ANNEVO (post-processed)")
    args = parser.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    annevo_tx = parse_annevo_exons(Path(args.annevo))
    stats = build_catalog(
        annevo_tx,
        Path(args.genome),
        outdir / args.prefix,
        args.label,
    )

    print(stats)


if __name__ == "__main__":
    main()
