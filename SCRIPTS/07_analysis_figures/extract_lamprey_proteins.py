#!/usr/bin/env python3
"""
Extract protein sequences for the manuscript structural catalog.

This builds the exact 31,286-gene universe used in the paper:
  - 10,415 Ensembl genes (longest protein per gene)
  - 20,871 novel high-confidence Evo2 genes, ranked by human_score after
    removing names already present in Ensembl

Output: FASTA file ready for DIAMOND sequence-identity analysis.
"""

import re
from pathlib import Path

import pandas as pd

# Config
SCRATCH = "/dartfs-hpc/scratch/f007z2t/lamprey_annotation"
HOME = "/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation"

# Input CSVs with gene info
ENSEMBL_CSV = f"{SCRATCH}/final_annotation/ensembl_consensus_annotation.csv"
EVO2_CSV = f"{SCRATCH}/final_annotation/evo2_consensus_annotation.csv"

# Input protein FASTAs
ENSEMBL_PROTEINS = f"{HOME}/ensembl_proteins.fasta"
EVO2_PROTEINS = f"{SCRATCH}/evo2_v3_proteins.fa"

# Output
OUTPUT_FASTA = f"{HOME}/lamprey_combined_proteins.fasta"
OUTPUT_MAPPING = f"{HOME}/lamprey_protein_mapping.tsv"
MANUSCRIPT_NOVEL_EVO2 = 20871


def load_gene_ids():
    """Load the manuscript structural-catalog gene universe."""
    df_ens = pd.read_csv(ENSEMBL_CSV)
    ensembl_ids = set(df_ens["ensembl_id"].dropna().astype(str).str.split(".").str[0])

    df_evo = pd.read_csv(EVO2_CSV)
    df_evo_hc = df_evo[df_evo["confidence"] == "High"].copy()
    df_evo_hc["braker_id"] = df_evo_hc["braker_id"].astype(str).str.split(".").str[0]
    df_evo_hc["human_score"] = pd.to_numeric(df_evo_hc["human_score"], errors="coerce")

    ensembl_names = set(df_ens["final_name"].dropna().astype(str).str.upper())
    evo2_novel = df_evo_hc[~df_evo_hc["final_name"].astype(str).str.upper().isin(ensembl_names)].copy()
    evo2_novel = evo2_novel.sort_values("human_score", ascending=False).head(MANUSCRIPT_NOVEL_EVO2)
    evo2_novel_ids = set(evo2_novel["braker_id"].dropna())

    return ensembl_ids, evo2_novel_ids


def parse_evo2_fasta(file_path, valid_ids):
    """Parse Evo2 FASTA, keeping requested IDs."""
    sequences = {}
    current_id = None
    current_seq = []

    with open(file_path, 'r') as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                # Save previous sequence
                if current_id and current_id in valid_ids:
                    sequences[current_id] = ''.join(current_seq)

                current_id = line[1:].split()[0]
                current_seq = []
            else:
                current_seq.append(line)

        # Save last sequence
        if current_id and current_id in valid_ids:
            sequences[current_id] = ''.join(current_seq)

    return sequences


def parse_ensembl_longest_by_gene(file_path, valid_ids):
    """Parse Ensembl protein FASTA and keep the longest transcript per gene."""
    gene_to_seq = {}
    current_header = None
    current_seq = []

    def commit_record(header, seq_lines):
        if not header:
            return
        seq = "".join(seq_lines)
        match = re.search(r"gene:(\S+)", header)
        if not match:
            return
        gene_id = match.group(1).split(".")[0]
        if gene_id not in valid_ids:
            return
        if gene_id not in gene_to_seq or len(seq) > len(gene_to_seq[gene_id]):
            gene_to_seq[gene_id] = seq

    with open(file_path, "r") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                commit_record(current_header, current_seq)
                current_header = line[1:]
                current_seq = []
            else:
                current_seq.append(line)
        commit_record(current_header, current_seq)

    return gene_to_seq


def main():
    print("Loading gene IDs from consensus CSVs...")
    ensembl_ids, evo2_novel_ids = load_gene_ids()
    print(f"  Ensembl: {len(ensembl_ids):,} genes")
    print(f"  Evo2 novel: {len(evo2_novel_ids):,} genes")

    print("\nExtracting Ensembl protein sequences (longest transcript per gene)...")
    ensembl_seqs = parse_ensembl_longest_by_gene(ENSEMBL_PROTEINS, ensembl_ids)
    print(f"  Found {len(ensembl_seqs):,} sequences")

    print("\nExtracting Evo2 protein sequences...")
    evo2_seqs = parse_evo2_fasta(EVO2_PROTEINS, evo2_novel_ids)
    print(f"  Found {len(evo2_seqs):,} sequences")

    # Combine
    all_seqs = {**ensembl_seqs, **evo2_seqs}
    print(f"\n✓ Total unique proteins: {len(all_seqs):,}")

    # Write combined FASTA
    print(f"\nWriting {OUTPUT_FASTA}...")
    with open(OUTPUT_FASTA, 'w') as f:
        for gene_id, seq in all_seqs.items():
            f.write(f">{gene_id}\n{seq}\n")

    # Write mapping file (gene_id -> source)
    print(f"Writing {OUTPUT_MAPPING}...")
    with open(OUTPUT_MAPPING, 'w') as f:
        f.write("gene_id\tsource\n")
        for gene_id in ensembl_seqs:
            f.write(f"{gene_id}\tEnsembl\n")
        for gene_id in evo2_seqs:
            f.write(f"{gene_id}\tEvo2\n")

    print("\n✓ Done!")
    print(f"  FASTA: {OUTPUT_FASTA}")
    print(f"  Mapping: {OUTPUT_MAPPING}")


if __name__ == '__main__':
    main()
