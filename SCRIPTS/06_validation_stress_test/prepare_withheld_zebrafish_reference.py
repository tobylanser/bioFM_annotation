#!/usr/bin/env python3
"""
Build a degraded zebrafish backbone by withholding a deterministic subset of
protein-coding genes from the accepted Ensembl annotation.

This creates a rescue benchmark that mirrors the lamprey pipeline:
  trusted backbone + Evo2 structural rescues
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import re
from collections import Counter, defaultdict
from pathlib import Path


def parse_attributes(attr: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for key, value in re.findall(r'([A-Za-z0-9_]+)\s+"([^"]+)"', attr):
        out[key] = value
    for field in attr.strip().split(";"):
        field = field.strip()
        if "=" in field:
            key, value = field.split("=", 1)
            out[key.strip()] = value.strip()
    return out


def choose_withheld(gene_id: str, fraction: float) -> bool:
    bucket = int(hashlib.md5(gene_id.encode("utf-8")).hexdigest()[:8], 16) / 0xFFFFFFFF
    return bucket < fraction


def collect_gene_metadata(gtf_path: Path) -> dict[str, dict]:
    genes: dict[str, dict] = {}
    exon_counts: Counter[str] = Counter()
    transcript_counts: Counter[str] = Counter()

    with gtf_path.open() as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            feature = parts[2]
            attrs = parse_attributes(parts[8])
            gene_id = attrs.get("gene_id")
            if not gene_id:
                continue

            rec = genes.setdefault(
                gene_id,
                {
                    "seqid": parts[0],
                    "start": int(parts[3]),
                    "end": int(parts[4]),
                    "strand": parts[6],
                    "gene_name": attrs.get("gene_name", gene_id),
                    "gene_biotype": attrs.get("gene_biotype", attrs.get("gene_type", "unknown")),
                },
            )
            rec["start"] = min(rec["start"], int(parts[3]))
            rec["end"] = max(rec["end"], int(parts[4]))

            if feature == "exon":
                exon_counts[gene_id] += 1
            elif feature == "transcript":
                transcript_counts[gene_id] += 1

    for gene_id, rec in genes.items():
        rec["n_exons"] = exon_counts.get(gene_id, 0)
        rec["n_transcripts"] = transcript_counts.get(gene_id, 0)
    return genes


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--gtf", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--withhold-fraction", type=float, default=0.10)
    parser.add_argument("--biotype", default="protein_coding")
    args = parser.parse_args()

    gtf_path = Path(args.gtf)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    genes = collect_gene_metadata(gtf_path)
    eligible = {
        gene_id
        for gene_id, rec in genes.items()
        if rec.get("gene_biotype") == args.biotype
    }
    withheld = {gene_id for gene_id in eligible if choose_withheld(gene_id, args.withhold_fraction)}
    retained = eligible - withheld

    reduced_gtf = outdir / "zebrafish_backbone_reduced.gtf"
    withheld_gtf = outdir / "zebrafish_withheld_truth.gtf"
    manifest_csv = outdir / "zebrafish_withheld_manifest.csv"
    summary_csv = outdir / "zebrafish_withheld_split_summary.csv"

    with gtf_path.open() as src, reduced_gtf.open("w") as reduced_out, withheld_gtf.open("w") as withheld_out:
        for line in src:
            if line.startswith("#"):
                reduced_out.write(line)
                withheld_out.write(line)
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            attrs = parse_attributes(parts[8])
            gene_id = attrs.get("gene_id")
            if not gene_id or gene_id not in eligible:
                reduced_out.write(line)
                continue
            if gene_id in withheld:
                withheld_out.write(line)
            else:
                reduced_out.write(line)

    with manifest_csv.open("w", newline="") as handle:
        fieldnames = [
            "gene_id",
            "gene_name",
            "seqid",
            "start",
            "end",
            "strand",
            "gene_biotype",
            "n_transcripts",
            "n_exons",
            "split",
        ]
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for gene_id, rec in sorted(genes.items(), key=lambda x: (x[1]["seqid"], x[1]["start"], x[0])):
            if gene_id not in eligible:
                continue
            writer.writerow(
                {
                    "gene_id": gene_id,
                    "gene_name": rec["gene_name"],
                    "seqid": rec["seqid"],
                    "start": rec["start"],
                    "end": rec["end"],
                    "strand": rec["strand"],
                    "gene_biotype": rec["gene_biotype"],
                    "n_transcripts": rec["n_transcripts"],
                    "n_exons": rec["n_exons"],
                    "split": "withheld" if gene_id in withheld else "backbone",
                }
            )

    mean_exons = sum(genes[g]["n_exons"] for g in eligible) / max(1, len(eligible))
    mean_exons_withheld = sum(genes[g]["n_exons"] for g in withheld) / max(1, len(withheld))
    mean_exons_retained = sum(genes[g]["n_exons"] for g in retained) / max(1, len(retained))
    with summary_csv.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "eligible_genes",
                "withheld_genes",
                "retained_genes",
                "withhold_fraction",
                "eligible_mean_exons",
                "withheld_mean_exons",
                "retained_mean_exons",
            ],
        )
        writer.writeheader()
        writer.writerow(
            {
                "eligible_genes": len(eligible),
                "withheld_genes": len(withheld),
                "retained_genes": len(retained),
                "withhold_fraction": args.withhold_fraction,
                "eligible_mean_exons": f"{mean_exons:.3f}",
                "withheld_mean_exons": f"{mean_exons_withheld:.3f}",
                "retained_mean_exons": f"{mean_exons_retained:.3f}",
            }
        )

    print(f"Eligible {args.biotype} genes: {len(eligible)}")
    print(f"Withheld genes: {len(withheld)}")
    print(f"Retained backbone genes: {len(retained)}")
    print(f"Wrote {reduced_gtf}")
    print(f"Wrote {withheld_gtf}")
    print(f"Wrote {manifest_csv}")
    print(f"Wrote {summary_csv}")


if __name__ == "__main__":
    main()
