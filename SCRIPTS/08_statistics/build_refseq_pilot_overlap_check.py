#!/usr/bin/env python3
"""
Pilot RefSeq overlap check for the current manuscript anchor candidates.

This script compares the featured loci called out in the journal plan against
the frozen sea-lamprey RefSeq release (GCF_048934315.1 / RS_2025_08) and the
current RefSeq-backed Evo2 consensus. It resolves:

  - single-locus examples from the current rescue table
  - cytokine-axis ligand loci from the IL4R and CD83 docking sets

The output is a single CSV with one row per featured locus, plus a concise
decision summary printed to stdout.
"""

from __future__ import annotations

import argparse
import csv
import sys
import re
from pathlib import Path
from typing import Iterable

import pandas as pd

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR.parent / "configs"))

from paths import PROJECT_HOME, PROJECT_LAB, PROJECT_SCRATCH


BASELINE_REFSSEQ_CSV = PROJECT_SCRATCH / "final_annotation_refseq" / "refseq_consensus_annotation.csv"
REFSEQ_EVO2_CSV = PROJECT_SCRATCH / "final_annotation_refseq" / "evo2_consensus_annotation_refseq_20260323.csv"
CURRENT_RESCUE_CSV = PROJECT_HOME / "RESULTS" / "tables" / "full_rescue_space_classification.csv"
CHEMOKINE_HOME = PROJECT_LAB.parent / "chemokine_discovery"
IL4R_EXPORT_MANIFEST = (
    CHEMOKINE_HOME
    / "results"
    / "phase4_ranking"
    / "v3_refseq_il4r_axis_hits"
    / "export_manifest.tsv"
)
CD83_HIGH_CONFIDENCE = (
    CHEMOKINE_HOME
    / "results"
    / "phase4_ranking"
    / "v3_refseq_high_confidence_hits"
    / "high_confidence_sequences.csv"
)
CD83_MODERATE_CONFIDENCE = (
    CHEMOKINE_HOME
    / "results"
    / "phase4_ranking"
    / "v3_refseq_moderate_confidence_hits"
    / "moderate_confidence_sequences.csv"
)
DEFAULT_OUTDIR = PROJECT_HOME / "RESULTS" / "refseq_rerun_comparison"
DEFAULT_OUTCSV = DEFAULT_OUTDIR / "refseq_pilot_overlap_check.csv"
DEFAULT_OUTSUMMARY = DEFAULT_OUTDIR / "refseq_pilot_overlap_check_summary.tsv"
DEFAULT_OUTDECISION = DEFAULT_OUTDIR / "refseq_pilot_overlap_check_decision.txt"

SINGLE_FEATURE_SYMBOLS = ["BASP1", "TRIM14", "IL27B", "GBP4"]

ID_CANDIDATE_COLUMNS = [
    "refseq_protein_id",
    "evo2_id",
    "braker_id",
    "gene_id",
    "candidate_id",
    "parent_candidate_id",
]

CONFIDENCE_ORDER = {"High": 3, "Medium": 2, "Low": 1, "Unknown": 0}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--rescue-csv", default=str(CURRENT_RESCUE_CSV))
    parser.add_argument("--refseq-baseline-csv", default=str(BASELINE_REFSSEQ_CSV))
    parser.add_argument("--refseq-evo2-csv", default=str(REFSEQ_EVO2_CSV))
    parser.add_argument("--il4r-manifest", default=str(IL4R_EXPORT_MANIFEST))
    parser.add_argument("--cd83-high", default=str(CD83_HIGH_CONFIDENCE))
    parser.add_argument("--cd83-moderate", default=str(CD83_MODERATE_CONFIDENCE))
    parser.add_argument("--output-dir", default=str(DEFAULT_OUTDIR))
    parser.add_argument("--output-csv", default=str(DEFAULT_OUTCSV))
    parser.add_argument("--output-summary", default=str(DEFAULT_OUTSUMMARY))
    parser.add_argument("--output-decision", default=str(DEFAULT_OUTDECISION))
    return parser.parse_args()


def norm(text: object) -> str:
    if pd.isna(text):
        return ""
    return re.sub(r"\s+", " ", str(text).strip()).upper()


def strip_construct_suffix(value: str) -> str:
    return re.sub(r"(-\d+)$", "", value.strip())


def parse_symbol_from_pipe_field(value: object) -> str:
    if pd.isna(value):
        return ""
    text = str(value).strip()
    if not text:
        return ""
    if "|" in text:
        parts = text.split("|")
        if len(parts) >= 3 and parts[2]:
            text = parts[2]
    text = re.sub(r"_(HUMAN|DANRE|CALMI|MOUSE|RAT|MOLL)$", "", text, flags=re.IGNORECASE)
    return text.upper()


def parse_receptor_symbols(label: str) -> list[str]:
    label = (label or "").strip()
    if not label:
        return []
    if label == "IL4R_human":
        return ["IL4R"]
    if label == "IL13RA1_IL4R_human_pair":
        return ["IL13RA1", "IL4R"]
    if label.startswith("CD83__"):
        return ["CD83"]
    # Fallback: split on common delimiters and keep uppercase tokens.
    parts = [p for p in re.split(r"[|/_\-\s]+", label) if p]
    return [p.upper() for p in parts if not p.upper().startswith("HUMAN")]


def confidence_rank(value: object) -> int:
    return CONFIDENCE_ORDER.get(str(value).strip(), 0)


def load_table(path: str) -> pd.DataFrame:
    suffix = Path(path).suffix.lower()
    if suffix in {".tsv", ".tab"}:
        return pd.read_csv(path, sep="\t")
    return pd.read_csv(path)


def _float_or_neg_inf(value: object) -> float:
    if value is None or pd.isna(value):
        return float("-inf")
    try:
        return float(value)
    except (TypeError, ValueError):
        return float("-inf")


def row_score(row: dict[str, object]) -> tuple[float, float, float, float]:
    return (
        float(confidence_rank(row.get("confidence"))),
        _float_or_neg_inf(row.get("human_score")),
        _float_or_neg_inf(row.get("best_vertebrate_score")),
        _float_or_neg_inf(row.get("best_minus_second")),
    )


def better_row(current: dict[str, object] | None, candidate: dict[str, object]) -> dict[str, object]:
    if current is None:
        return candidate
    return candidate if row_score(candidate) > row_score(current) else current


def build_refseq_indexes(*dfs: pd.DataFrame) -> tuple[dict[str, dict[str, object]], dict[str, dict[str, object]]]:
    by_symbol: dict[str, dict[str, object]] = {}
    by_id: dict[str, dict[str, object]] = {}

    for df in dfs:
        if df is None or df.empty:
            continue
        for _, row in df.iterrows():
            record = row.to_dict()
            final_name = norm(row.get("final_name", ""))
            if final_name:
                by_symbol[final_name] = better_row(by_symbol.get(final_name), record)

            for col in ID_CANDIDATE_COLUMNS:
                value = norm(row.get(col, ""))
                if not value:
                    continue
                by_id[value] = better_row(by_id.get(value), record)

    return by_symbol, by_id


def resolve_symbol(symbol: str, by_symbol: dict[str, dict[str, object]]) -> tuple[bool, dict[str, object] | None]:
    key = norm(symbol)
    row = by_symbol.get(key)
    return (row is not None), row


def resolve_id(identifier: str, by_id: dict[str, dict[str, object]]) -> tuple[bool, dict[str, object] | None]:
    key = norm(identifier)
    row = by_id.get(key)
    return (row is not None), row


def load_single_feature_rows(rescue_df: pd.DataFrame, by_symbol: dict[str, dict[str, object]]) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for symbol in SINGLE_FEATURE_SYMBOLS:
        mask = rescue_df["final_name"].astype(str).str.upper().eq(symbol)
        if "human_gene" in rescue_df.columns:
            mask |= rescue_df["human_gene"].astype(str).str.contains(symbol, case=False, na=False)
        matches = rescue_df.loc[mask].copy()
        if matches.empty:
            continue
        for _, row in matches.iterrows():
            predicted_symbol = symbol
            final_name = str(row.get("final_name", "")).strip()
            if final_name and "|" not in final_name and not re.match(r"^(TR|SP)\|", final_name, flags=re.IGNORECASE):
                predicted_symbol = final_name
            if not predicted_symbol or predicted_symbol.upper() == "NAN":
                predicted_symbol = parse_symbol_from_pipe_field(row.get("human_gene", ""))
            refseq_present, refseq_row = resolve_symbol(symbol, by_symbol)
            rows.append(
                {
                    "feature_group": "single_controls",
                    "lamprey_evo2_id": str(row["gene_id"]),
                    "predicted_target_symbol": predicted_symbol,
                    "predicted_target_role": "other",
                    "paired_member_symbol": "",
                    "refseq_gene_present": refseq_present,
                    "refseq_gene_id": "" if refseq_row is None else str(refseq_row.get("refseq_protein_id", refseq_row.get("evo2_id", ""))),
                    "refseq_annotation_status": "" if refseq_row is None else str(refseq_row.get("confidence", "")),
                    "refseq_annotation_source": "" if refseq_row is None else str(refseq_row.get("source", "")),
                    "paired_member_present": "",
                    "asymmetric_pair": "",
                    "match_method": "exact-symbol",
                    "source_set": "current_rescue_catalog",
                }
            )
    return rows


def normalize_pair_manifest(df: pd.DataFrame, group_name: str, receptor_column: str = "receptor") -> pd.DataFrame:
    work = df.copy()
    if "parent_candidate_id" not in work.columns:
        if "candidate_id" in work.columns:
            work["parent_candidate_id"] = work["candidate_id"].astype(str).str.split("__").str[0]
        else:
            raise KeyError(f"{group_name} manifest lacks parent_candidate_id/candidate_id")
    work["parent_candidate_id"] = work["parent_candidate_id"].astype(str)
    work["receptor"] = work[receptor_column].astype(str)
    work["group_name"] = group_name
    return work


def build_pair_feature_rows(
    il4r_manifest: pd.DataFrame,
    cd83_manifest: pd.DataFrame,
    by_symbol: dict[str, dict[str, object]],
    by_id: dict[str, dict[str, object]],
) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []

    pair_inputs = [
        ("IL4R_axis", normalize_pair_manifest(il4r_manifest, "IL4R_axis")),
        ("CD83_axis", normalize_pair_manifest(cd83_manifest, "CD83_axis")),
    ]

    for group_name, manifest in pair_inputs:
        if manifest.empty:
            continue
        for parent_id, sub in manifest.groupby("parent_candidate_id", sort=False):
            receptor_label = str(sub.iloc[0]["receptor"])
            paired_symbols = parse_receptor_symbols(receptor_label)
            refseq_present, refseq_row = resolve_id(parent_id, by_id)

            predicted_symbol = parent_id
            predicted_status = ""
            predicted_source = ""
            if refseq_row is not None:
                predicted_symbol = str(refseq_row.get("final_name", parent_id)).strip() or parent_id
                predicted_status = str(refseq_row.get("confidence", ""))
                predicted_source = str(refseq_row.get("source", ""))

            paired_member_present = False
            for symbol in paired_symbols:
                present, _ = resolve_symbol(symbol, by_symbol)
                paired_member_present = paired_member_present or present

            rows.append(
                {
                    "feature_group": group_name,
                    "lamprey_evo2_id": parent_id,
                    "predicted_target_symbol": predicted_symbol,
                    "predicted_target_role": "ligand",
                    "paired_member_symbol": ";".join(paired_symbols),
                    "refseq_gene_present": refseq_present,
                    "refseq_gene_id": "" if refseq_row is None else str(refseq_row.get("refseq_protein_id", refseq_row.get("evo2_id", parent_id))),
                    "refseq_annotation_status": predicted_status,
                    "refseq_annotation_source": predicted_source,
                    "paired_member_present": paired_member_present,
                    "asymmetric_pair": bool(refseq_present) ^ bool(paired_member_present),
                    "match_method": "exact-id",
                    "source_set": receptor_label,
                }
            )

    return rows


def decision_from_rows(rows: list[dict[str, object]]) -> tuple[str, list[dict[str, object]]]:
    pair_rows = [row for row in rows if row["feature_group"] in {"IL4R_axis", "CD83_axis"}]
    summaries: list[dict[str, object]] = []
    decisions: list[str] = []

    for group_name in ["IL4R_axis", "CD83_axis"]:
        group_rows = [row for row in pair_rows if row["feature_group"] == group_name]
        if not group_rows:
            continue
        any_asym = any(bool(row["asymmetric_pair"]) for row in group_rows)
        any_invalid = any(bool(row["refseq_gene_present"]) and bool(row["paired_member_present"]) for row in group_rows)
        all_absent = all((not bool(row["refseq_gene_present"])) and (not bool(row["paired_member_present"])) for row in group_rows)

        if any_asym:
            decision = "asymmetric pair"
        elif any_invalid:
            decision = "anchor invalid"
        elif all_absent:
            decision = "anchor confirmed"
        else:
            decision = "anchor confirmed"

        summaries.append(
            {
                "feature_group": group_name,
                "rows": len(group_rows),
                "refseq_gene_present": sum(bool(row["refseq_gene_present"]) for row in group_rows),
                "paired_member_present": sum(bool(row["paired_member_present"]) for row in group_rows),
                "asymmetric_pair": sum(bool(row["asymmetric_pair"]) for row in group_rows),
                "decision": decision,
            }
        )
        decisions.append(decision)

    if any(decision == "asymmetric pair" for decision in decisions):
        overall = "asymmetric pair"
    elif any(decision == "anchor confirmed" for decision in decisions):
        overall = "anchor confirmed"
    elif any(decision == "anchor invalid" for decision in decisions):
        overall = "anchor invalid"
    else:
        overall = "no pair decision"

    return overall, summaries


def write_csv(path: Path, rows: list[dict[str, object]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def write_tsv(path: Path, rows: list[dict[str, object]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def main() -> None:
    args = parse_args()
    outdir = Path(args.output_dir)
    outdir.mkdir(parents=True, exist_ok=True)

    rescue_df = load_table(args.rescue_csv)
    baseline_df = load_table(args.refseq_baseline_csv)
    evo2_df = load_table(args.refseq_evo2_csv)
    il4r_manifest = load_table(args.il4r_manifest)
    cd83_high = load_table(args.cd83_high)
    cd83_mod = load_table(args.cd83_moderate)

    by_symbol, by_id = build_refseq_indexes(baseline_df, evo2_df)

    single_rows = load_single_feature_rows(rescue_df, by_symbol)

    cd83_manifest = pd.concat([cd83_high, cd83_mod], ignore_index=True)
    cd83_manifest = cd83_manifest[cd83_manifest["receptor"].astype(str).str.contains("CD83", na=False)].copy()
    pair_rows = build_pair_feature_rows(il4r_manifest, cd83_manifest, by_symbol, by_id)

    rows = single_rows + pair_rows
    rows.sort(key=lambda row: (row["feature_group"], row["predicted_target_symbol"], row["lamprey_evo2_id"]))

    csv_fields = [
        "feature_group",
        "lamprey_evo2_id",
        "predicted_target_symbol",
        "predicted_target_role",
        "paired_member_symbol",
        "refseq_gene_present",
        "refseq_gene_id",
        "refseq_annotation_status",
        "refseq_annotation_source",
        "paired_member_present",
        "asymmetric_pair",
        "match_method",
        "source_set",
    ]
    write_csv(Path(args.output_csv), rows, csv_fields)

    overall_decision, summaries = decision_from_rows(rows)
    write_tsv(
        Path(args.output_summary),
        summaries,
        ["feature_group", "rows", "refseq_gene_present", "paired_member_present", "asymmetric_pair", "decision"],
    )
    Path(args.output_decision).write_text(
        "\n".join(
            [
                "RefSeq pilot overlap check",
                f"Single controls: {len(single_rows)} rows",
                f"IL4R axis rows: {sum(1 for row in rows if row['feature_group'] == 'IL4R_axis')}",
                f"CD83 axis rows: {sum(1 for row in rows if row['feature_group'] == 'CD83_axis')}",
                *(f"{row['feature_group']}: {row['decision']}" for row in summaries),
                f"Overall decision: {overall_decision}",
                "",
            ]
        )
    )

    print(f"Wrote pilot overlap CSV: {args.output_csv}")
    print(f"Wrote pilot overlap summary: {args.output_summary}")
    print(f"Wrote pilot decision note: {args.output_decision}")
    for row in summaries:
        print(f"{row['feature_group']}: {row['decision']}")
    print(f"Overall decision: {overall_decision}")


if __name__ == "__main__":
    main()
