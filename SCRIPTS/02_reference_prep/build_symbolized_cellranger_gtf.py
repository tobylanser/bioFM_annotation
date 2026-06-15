#!/usr/bin/env python3
"""Write a Cell Ranger GTF with human-readable feature names.

The output preserves gene_id values and coordinates exactly. Only display-name
attributes used by Cell Ranger/downstream scRNA tools are changed.
"""

from __future__ import annotations

import argparse
import csv
from collections import Counter
from pathlib import Path


def parse_attrs(attr_text: str) -> list[tuple[str, str]]:
    attrs: list[tuple[str, str]] = []
    for raw in attr_text.strip().rstrip(";").split(";"):
        raw = raw.strip()
        if not raw:
            continue
        if " " not in raw:
            raise ValueError(f"Malformed GTF attribute: {raw!r}")
        key, value = raw.split(" ", 1)
        attrs.append((key, value.strip().strip('"')))
    return attrs


def format_attrs(attrs: list[tuple[str, str]]) -> str:
    return " ".join(f'{key} "{value}";' for key, value in attrs)


def load_symbol_map(path: Path) -> dict[str, dict[str, str]]:
    rows: dict[str, dict[str, str]] = {}
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        required = {"gene_id", "display_name", "human_symbol", "symbol_source"}
        missing = required.difference(reader.fieldnames or [])
        if missing:
            raise SystemExit(f"ERROR: symbol map missing columns: {sorted(missing)}")
        for row in reader:
            gene_id = row["gene_id"].strip()
            display_name = row["display_name"].strip()
            if not gene_id or not display_name:
                continue
            rows[gene_id] = row
    return rows


def choose_display_label(gene_id: str, original_name: str, row: dict[str, str] | None) -> str:
    if gene_id in {"VLRA_diversity", "VLRB_diversity", "VLRB"}:
        return gene_id
    if row is None:
        return original_name or gene_id
    display = row["display_name"].strip()
    if not display or display == gene_id:
        return original_name or gene_id
    return f"{display}|{gene_id}"


def rewrite_attrs(attrs: list[tuple[str, str]], symbols: dict[str, dict[str, str]]) -> tuple[list[tuple[str, str]], str, str, str]:
    gene_id = next((value for key, value in attrs if key == "gene_id"), "")
    if not gene_id:
        return attrs, "", "", "unchanged_no_gene_id"

    original_name = next(
        (value for key, value in attrs if key in {"gene_name", "gene"} and value),
        gene_id,
    )
    row = symbols.get(gene_id)
    display_label = choose_display_label(gene_id, original_name, row)
    status = "symbolized" if row is not None and display_label != original_name else "unchanged"

    new_attrs: list[tuple[str, str]] = []
    wrote_gene = False
    wrote_gene_name = False
    for key, value in attrs:
        if key == "gene":
            if not wrote_gene:
                new_attrs.append((key, display_label))
                wrote_gene = True
            continue
        if key == "gene_name":
            if not wrote_gene_name:
                new_attrs.append((key, display_label))
                wrote_gene_name = True
            continue
        if key in {"human_symbol", "symbol_source", "original_gene_name"}:
            continue
        new_attrs.append((key, value))

        if key == "gene_id":
            if not wrote_gene:
                new_attrs.append(("gene", display_label))
                wrote_gene = True
            if not wrote_gene_name:
                new_attrs.append(("gene_name", display_label))
                wrote_gene_name = True

    if not wrote_gene:
        new_attrs.append(("gene", display_label))
    if not wrote_gene_name:
        new_attrs.append(("gene_name", display_label))

    if row is not None and display_label != original_name:
        new_attrs.append(("human_symbol", row["human_symbol"].strip()))
        new_attrs.append(("symbol_source", row["symbol_source"].strip()))
        new_attrs.append(("original_gene_name", original_name))

    return new_attrs, gene_id, display_label, status


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-gtf", required=True, type=Path)
    parser.add_argument("--symbol-map", required=True, type=Path)
    parser.add_argument("--output-gtf", required=True, type=Path)
    parser.add_argument("--summary-tsv", required=True, type=Path)
    args = parser.parse_args()

    if not args.input_gtf.exists():
        raise SystemExit(f"ERROR: input GTF not found: {args.input_gtf}")
    if not args.symbol_map.exists():
        raise SystemExit(f"ERROR: symbol map not found: {args.symbol_map}")

    symbols = load_symbol_map(args.symbol_map)
    args.output_gtf.parent.mkdir(parents=True, exist_ok=True)
    args.summary_tsv.parent.mkdir(parents=True, exist_ok=True)

    per_gene: dict[str, tuple[str, str]] = {}
    counts: Counter[str] = Counter()
    input_gene_ids: set[str] = set()
    output_gene_ids: set[str] = set()

    with args.input_gtf.open() as inp, args.output_gtf.open("w") as out:
        for line_no, line in enumerate(inp, start=1):
            if line.startswith("#") or not line.strip():
                out.write(line)
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                raise SystemExit(f"ERROR: malformed GTF line {line_no}: expected 9 fields")
            attrs = parse_attrs(fields[8])
            gene_id_in = next((value for key, value in attrs if key == "gene_id"), "")
            if gene_id_in:
                input_gene_ids.add(gene_id_in)
            new_attrs, gene_id, label, status = rewrite_attrs(attrs, symbols)
            if gene_id:
                output_gene_ids.add(gene_id)
                per_gene.setdefault(gene_id, (label, status))
            counts[status] += 1
            fields[8] = format_attrs(new_attrs)
            out.write("\t".join(fields) + "\n")

    if input_gene_ids != output_gene_ids:
        missing = sorted(input_gene_ids - output_gene_ids)[:10]
        extra = sorted(output_gene_ids - input_gene_ids)[:10]
        raise SystemExit(f"ERROR: gene_id set changed. missing={missing} extra={extra}")

    with args.summary_tsv.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["gene_id", "display_label", "status"])
        for gene_id in sorted(per_gene):
            writer.writerow([gene_id, per_gene[gene_id][0], per_gene[gene_id][1]])

    gene_status_counts = Counter(status for _, status in per_gene.values())
    print(f"Wrote: {args.output_gtf}")
    print(f"Wrote: {args.summary_tsv}")
    print(f"Input gene_ids preserved: {len(input_gene_ids):,}")
    print(f"Feature-line statuses: {dict(counts)}")
    print(f"Gene statuses: {dict(gene_status_counts)}")


if __name__ == "__main__":
    main()
