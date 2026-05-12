#!/usr/bin/env python3
"""
Provisional rescue deduplication for the current Ensembl-anchored catalog.

This script is written so the same code path can later be rerun on the frozen
RefSeq-backed catalog with only the input CSV/GTF changed.
"""

from __future__ import annotations

import argparse
import csv
import sys
import re
from collections import defaultdict
from pathlib import Path

import pandas as pd

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR.parent / "configs"))

from paths import PROJECT_HOME


DEFAULT_CATALOG = PROJECT_HOME / "RESULTS" / "tables" / "full_rescue_space_classification.csv"
DEFAULT_GTF = PROJECT_HOME / "RESULTS" / "final_annotation" / "ensembl_plus_evo2.gtf"
DEFAULT_OUTDIR = PROJECT_HOME / "RESULTS" / "refseq_rerun_comparison"
DEFAULT_SUMMARY = DEFAULT_OUTDIR / "provisional_dedup_summary.tsv"
DEFAULT_ACCOUNTING = DEFAULT_OUTDIR / "provisional_dedup_family_accounting.csv"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--catalog-csv", default=str(DEFAULT_CATALOG))
    parser.add_argument("--gtf", default=str(DEFAULT_GTF))
    parser.add_argument("--output-dir", default=str(DEFAULT_OUTDIR))
    parser.add_argument("--summary-out", default=str(DEFAULT_SUMMARY))
    parser.add_argument("--accounting-out", default=str(DEFAULT_ACCOUNTING))
    parser.add_argument("--rescue-threshold", type=float, default=0.9587)
    parser.add_argument("--pident-threshold", type=float, default=30.0)
    parser.add_argument("--merge-distance-bp", type=int, default=10_000)
    return parser.parse_args()


def norm(text: object) -> str:
    if pd.isna(text):
        return ""
    return re.sub(r"\s+", " ", str(text).strip())


def normalize_family_name(name: str) -> str:
    name = norm(name)
    return re.sub(r"-(\d+)$", "", name)


def resolve_id_column(df: pd.DataFrame) -> str:
    for col in ["gene_id", "braker_id", "evo2_id", "refseq_protein_id", "parent_candidate_id"]:
        if col in df.columns:
            return col
    raise KeyError("Could not determine ID column in catalog CSV")


def assign_rescue_class(df: pd.DataFrame, rescue_threshold: float, pident_threshold: float) -> pd.Series:
    human_score = pd.to_numeric(df["human_score"], errors="coerce")
    pident = pd.to_numeric(df["pident"], errors="coerce") if "pident" in df.columns else pd.Series([float("nan")] * len(df))

    strong = human_score >= rescue_threshold
    twilight = strong & pident.notna() & (pident < pident_threshold)
    dark = strong & pident.isna()

    rescue_class = pd.Series(["Excluded"] * len(df), index=df.index, dtype="object")
    rescue_class.loc[twilight] = "Twilight-zone rescue"
    rescue_class.loc[dark] = "Alignment-dark rescue"
    return rescue_class


def parse_gtf_attrs(raw: str) -> dict[str, str]:
    attrs: dict[str, str] = {}
    for field in raw.strip().split(";"):
        field = field.strip()
        if not field or " " not in field:
            continue
        key, value = field.split(" ", 1)
        attrs[key] = value.strip().strip('"')
    return attrs


def load_gene_intervals(gtf_path: str) -> dict[str, dict[str, object]]:
    intervals: dict[str, dict[str, object]] = {}
    with open(gtf_path) as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            contig, feature, start, end, strand, attrs_raw = parts[0], parts[2], int(parts[3]), int(parts[4]), parts[6], parts[8]
            attrs = parse_gtf_attrs(attrs_raw)
            gene_id = attrs.get("gene_id")
            if not gene_id:
                continue
            rec = intervals.setdefault(
                gene_id,
                {"contig": contig, "strand": strand, "start": start, "end": end},
            )
            if rec["contig"] != contig:
                # Keep the first contig if mixed features appear; the catalog is
                # expected to be single-contig per gene.
                pass
            rec["start"] = min(int(rec["start"]), start)
            rec["end"] = max(int(rec["end"]), end)
            if rec["strand"] == "." and strand != ".":
                rec["strand"] = strand
    return intervals


def build_rescue_subset(df: pd.DataFrame, rescue_threshold: float, pident_threshold: float) -> pd.DataFrame:
    work = df.copy()
    if "rescue_class" not in work.columns:
        work["rescue_class"] = assign_rescue_class(work, rescue_threshold, pident_threshold)
    else:
        # Normalize to the two rescue classes we care about for the dedup count.
        work["rescue_class"] = work["rescue_class"].astype(str)
        missing = work["rescue_class"].eq("nan") | work["rescue_class"].eq("Excluded")
        if missing.any():
            inferred = assign_rescue_class(work.loc[missing], rescue_threshold, pident_threshold)
            work.loc[missing, "rescue_class"] = inferred.values

    rescue = work[work["rescue_class"].isin(["Twilight-zone rescue", "Alignment-dark rescue"])].copy()
    rescue["final_name"] = rescue["final_name"].astype(str)
    rescue["family_name"] = rescue["final_name"].map(normalize_family_name)
    rescue["family_name"] = rescue["family_name"].where(rescue["family_name"] != "", rescue["gene_id"].astype(str))
    return rescue


def merge_family_intervals(rows: pd.DataFrame, intervals: dict[str, dict[str, object]], merge_distance_bp: int) -> tuple[int, list[list[str]]]:
    if rows.empty:
        return 0, []

    merged_members: list[list[str]] = []
    rows = rows.copy()
    rows["_contig"] = rows["gene_id"].map(lambda gid: intervals.get(gid, {}).get("contig", ""))
    rows["_strand"] = rows["gene_id"].map(lambda gid: intervals.get(gid, {}).get("strand", "."))
    rows["_start"] = rows["gene_id"].map(lambda gid: int(intervals.get(gid, {}).get("start", 0)))
    rows["_end"] = rows["gene_id"].map(lambda gid: int(intervals.get(gid, {}).get("end", 0)))
    rows = rows.sort_values(["_contig", "_strand", "_start", "_end", "gene_id"], kind="mergesort")

    current_members: list[str] = []
    current_contig = ""
    current_strand = "."
    current_end = -1

    for _, row in rows.iterrows():
        gene_id = str(row["gene_id"])
        contig = str(row["_contig"])
        strand = str(row["_strand"])
        start = int(row["_start"])
        end = int(row["_end"])

        start_new = False
        if not current_members:
            start_new = True
        elif contig != current_contig or strand != current_strand:
            start_new = True
        elif start > current_end + merge_distance_bp + 1:
            start_new = True

        if start_new:
            if current_members:
                merged_members.append(current_members)
            current_members = [gene_id]
            current_contig = contig
            current_strand = strand
            current_end = end
        else:
            current_members.append(gene_id)
            current_end = max(current_end, end)

    if current_members:
        merged_members.append(current_members)

    return len(merged_members), merged_members


def write_tsv(path: Path, rows: list[dict[str, object]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def write_csv(path: Path, rows: list[dict[str, object]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def main() -> None:
    args = parse_args()
    outdir = Path(args.output_dir)
    outdir.mkdir(parents=True, exist_ok=True)

    catalog = pd.read_csv(args.catalog_csv)
    if "gene_id" not in catalog.columns:
        id_col = resolve_id_column(catalog)
        catalog = catalog.rename(columns={id_col: "gene_id"})

    rescue = build_rescue_subset(catalog, args.rescue_threshold, args.pident_threshold)
    intervals = load_gene_intervals(args.gtf)

    if "rescue_class" not in rescue.columns:
        rescue["rescue_class"] = "Unknown"

    summary_rows: list[dict[str, object]] = []
    accounting_rows: list[dict[str, object]] = []

    for rescue_class in ["Alignment-dark rescue", "Twilight-zone rescue"]:
        subset = rescue[rescue["rescue_class"] == rescue_class].copy()
        raw_count = len(subset)
        family_count = subset["family_name"].nunique()
        fragment_count = 0

        for family_name, fam in subset.groupby("family_name", sort=True):
            merged_count, merged_members = merge_family_intervals(fam, intervals, args.merge_distance_bp)
            fragment_count += merged_count
            accounting_rows.append(
                {
                    "rescue_class": rescue_class,
                    "family_name": family_name,
                    "raw_loci_count": len(fam),
                    "distinct_genomic_loci_after_fragment_merging": merged_count,
                    "contributing_gene_ids": ";".join(sorted(set(fam["gene_id"].astype(str)))),
                    "merged_gene_id_groups": "|".join([";".join(group) for group in merged_members]),
                }
            )

        summary_rows.append(
            {
                "rescue_class": rescue_class,
                "raw_loci_count": raw_count,
                "family_collapsed_count": family_count,
                "fragment_merged_count": fragment_count,
                "rescue_threshold": args.rescue_threshold,
                "pident_threshold": args.pident_threshold,
                "merge_distance_bp": args.merge_distance_bp,
            }
        )

    total_raw = len(rescue)
    total_family = rescue["family_name"].nunique()
    total_fragment = sum(int(row["fragment_merged_count"]) for row in summary_rows)
    summary_rows.append(
        {
            "rescue_class": "All rescue loci",
            "raw_loci_count": total_raw,
            "family_collapsed_count": total_family,
            "fragment_merged_count": total_fragment,
            "rescue_threshold": args.rescue_threshold,
            "pident_threshold": args.pident_threshold,
            "merge_distance_bp": args.merge_distance_bp,
        }
    )

    write_tsv(
        Path(args.summary_out),
        summary_rows,
        [
            "rescue_class",
            "raw_loci_count",
            "family_collapsed_count",
            "fragment_merged_count",
            "rescue_threshold",
            "pident_threshold",
            "merge_distance_bp",
        ],
    )
    write_csv(
        Path(args.accounting_out),
        accounting_rows,
        [
            "rescue_class",
            "family_name",
            "raw_loci_count",
            "distinct_genomic_loci_after_fragment_merging",
            "contributing_gene_ids",
            "merged_gene_id_groups",
        ],
    )

    print(f"Rescue subset raw loci: {total_raw:,}")
    print(f"Family-collapsed loci: {total_family:,}")
    print(f"Fragment-merged loci: {total_fragment:,}")
    for row in summary_rows:
        print(
            f"{row['rescue_class']}: raw={int(row['raw_loci_count']):,} "
            f"family={int(row['family_collapsed_count']):,} "
            f"merged={int(row['fragment_merged_count']):,}"
        )
    print(f"Wrote summary TSV: {args.summary_out}")
    print(f"Wrote family accounting CSV: {args.accounting_out}")


if __name__ == "__main__":
    main()
