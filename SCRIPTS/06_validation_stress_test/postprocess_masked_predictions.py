#!/usr/bin/env python3
"""
Build post-processed protein catalogs for the masked zebrafish benchmark.

This script converts:
1. Masked BRAKER transcript models
2. Masked Evo2 merged exon calls

into transcript FASTA and robustly translated protein FASTA files, then writes
summary statistics for the resulting catalogs.
"""

from __future__ import annotations

import argparse
import csv
import re
import statistics
import sys
from collections import defaultdict
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq


BASE_DIR = Path("/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation")
sys.path.append(str(BASE_DIR / "SCRIPTS" / "99_utils"))
from translate_robust import find_best_orf  # type: ignore


def normalize_seqid(seqid: str) -> str:
    seqid = str(seqid).strip()
    if "_dna_rm:" in seqid:
        seqid = seqid.split("_dna_rm:", 1)[0]
    elif seqid.endswith("_dna_rm"):
        seqid = seqid[:-7]
    return seqid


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


def parse_braker_exons(gtf_path: Path) -> dict[str, dict]:
    transcripts: dict[str, dict] = {}
    with gtf_path.open() as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2].lower() != "exon":
                continue
            attrs = parse_attributes(parts[8])
            tx_id = attrs.get("transcript_id")
            if not tx_id:
                continue
            seqid = normalize_seqid(parts[0])
            start = int(parts[3])
            end = int(parts[4])
            strand = parts[6]
            rec = transcripts.setdefault(tx_id, {"seqid": seqid, "strand": strand, "exons": []})
            rec["exons"].append((start, end))
    return transcripts


def parse_evo2_exons(gff_path: Path) -> dict[str, dict]:
    by_contig_strand: dict[tuple[str, str], list[tuple[int, int]]] = defaultdict(list)
    with gff_path.open() as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2].lower() != "exon":
                continue
            seqid = normalize_seqid(parts[0])
            start = int(parts[3])
            end = int(parts[4])
            strand = parts[6]
            by_contig_strand[(seqid, strand)].append((start, end))

    transcripts: dict[str, dict] = {}
    idx = 1
    for (seqid, strand), exons in by_contig_strand.items():
        exons = sorted(exons)
        merged: list[list[int]] = []
        for start, end in exons:
            if not merged or start > merged[-1][1] + 1:
                merged.append([start, end])
            else:
                merged[-1][1] = max(merged[-1][1], end)
        for start, end in merged:
            tx_id = f"Evo2Masked_T{idx:06d}"
            transcripts[tx_id] = {"seqid": seqid, "strand": strand, "exons": [(start, end)]}
            idx += 1
    return transcripts


def build_transcript_sequence(genome, seqid: str, exons: list[tuple[int, int]], strand: str) -> str:
    record = genome[seqid]
    pieces = [str(record.seq[start - 1:end]).upper() for start, end in sorted(exons)]
    seq = "".join(pieces)
    if strand == "-":
        seq = str(SeqIO.SeqRecord.seq.__get__(record))  # type: ignore[attr-defined]
    return seq


def reverse_complement(seq: str) -> str:
    table = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    return seq.translate(table)[::-1]


def build_catalog(transcripts: dict[str, dict], genome_fasta: Path, out_prefix: Path, label: str) -> dict[str, float]:
    genome = SeqIO.index(str(genome_fasta), "fasta")
    transcript_fa = out_prefix.with_suffix(".transcripts.fa")
    protein_fa = out_prefix.with_suffix(".proteins.fa")
    gtf_file = out_prefix.with_suffix(".gtf")

    protein_lengths: list[int] = []
    with_start = 0
    total_written = 0

    with transcript_fa.open("w") as tx_out, protein_fa.open("w") as prot_out, gtf_file.open("w") as gtf_out:
        for tx_id, rec in transcripts.items():
            seqid = rec["seqid"]
            if seqid not in genome:
                continue
            dna = "".join(str(genome[seqid].seq[s - 1:e]).upper() for s, e in sorted(rec["exons"]))
            if rec["strand"] == "-":
                dna = reverse_complement(dna)
            if not dna:
                continue
            tx_out.write(f">{tx_id}\n{dna}\n")

            exons_sorted = sorted(rec["exons"])
            tx_start = min(s for s, _ in exons_sorted)
            tx_end = max(e for _, e in exons_sorted)
            gene_id = tx_id.replace("_T", "_G") if "_T" in tx_id else tx_id
            attrs = f'gene_id "{gene_id}"; transcript_id "{tx_id}";'
            gtf_out.write(f"{seqid}\tPostProcess\tgene\t{tx_start}\t{tx_end}\t.\t{rec['strand']}\t.\t{attrs}\n")
            gtf_out.write(f"{seqid}\tPostProcess\ttranscript\t{tx_start}\t{tx_end}\t.\t{rec['strand']}\t.\t{attrs}\n")
            for exon_num, (start, end) in enumerate(exons_sorted, start=1):
                gtf_out.write(
                    f"{seqid}\tPostProcess\texon\t{start}\t{end}\t.\t{rec['strand']}\t.\t{attrs} exon_number \"{exon_num}\";\n"
                )

            protein, frame, strand, has_start, meta = find_best_orf(
                Seq(dna),
                check_reverse=False,
                prefer_start_codon=True,
                min_length=10,
            )
            if not protein:
                continue
            prot_out.write(
                f">{tx_id} frame={frame} strand={strand} start_codon={has_start} len={len(protein)}\n{protein}\n"
            )
            total_written += 1
            protein_lengths.append(len(protein))
            if has_start:
                with_start += 1

    genome.close()

    stats = {
        "model": label,
        "n_input_models": len(transcripts),
        "n_proteins": total_written,
        "protein_yield_fraction": total_written / max(1, len(transcripts)),
        "with_start_codon": with_start,
        "pct_with_start_codon": with_start / max(1, total_written),
        "median_aa_length": statistics.median(protein_lengths) if protein_lengths else 0,
        "mean_aa_length": statistics.mean(protein_lengths) if protein_lengths else 0,
        "p90_aa_length": statistics.quantiles(protein_lengths, n=10)[8] if len(protein_lengths) >= 10 else 0,
    }
    return stats


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--genome", required=True)
    parser.add_argument("--braker", required=True)
    parser.add_argument("--evo2", required=True)
    parser.add_argument("--outdir", required=True)
    args = parser.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    braker_tx = parse_braker_exons(Path(args.braker))
    evo2_tx = parse_evo2_exons(Path(args.evo2))

    summary_rows = []
    summary_rows.append(build_catalog(braker_tx, Path(args.genome), outdir / "braker_masked", "BRAKER (post-processed)"))
    summary_rows.append(build_catalog(evo2_tx, Path(args.genome), outdir / "evo2_masked", "Evo2 (post-processed)"))

    summary_file = outdir / "masked_postprocessed_protein_summary.csv"
    with summary_file.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(summary_rows[0].keys()))
        writer.writeheader()
        writer.writerows(summary_rows)

    print(f"Wrote {summary_file}")
    for row in summary_rows:
        print(row)


if __name__ == "__main__":
    main()
