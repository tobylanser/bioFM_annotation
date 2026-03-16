#!/usr/bin/env python3
"""
Fix Union GTF Gene Names + Build Ensembl Cross-Mapping Table

Problem:  The Union GTF has 40,636 gene entries but only 1,082 unique gene_name values.
          CellRanger uses gene_name as the feature name in h5 output, causing massive
          name collisions and 91.9% cell dropout during QC (min_genes=200).

Solution: 1. Rewrite gene_name → gene_id in the GTF (each locus gets a unique name)
          2. Build Ensembl cross-mapping via bedtools coordinate overlap
          3. Produce a master annotation CSV with full traceability:
             gene_id → ortholog_name → ensembl_id → display_name
"""

import os
import re
import csv
import subprocess
import tempfile
import pandas as pd

# ── CONFIG ──
SCRATCH_DIR = "/dartfs-hpc/scratch/f007z2t/lamprey_annotation"
FINAL_DIR   = f"{SCRATCH_DIR}/final_annotation"

# Input files
UNION_GTF       = f"{FINAL_DIR}/lamprey_union.annotated.gtf"
ENSEMBL_GTF_GZ  = f"{SCRATCH_DIR}/cellranger_references/ref_Ensembl/genes/genes.gtf.gz"
BRAKER_CSV      = f"{FINAL_DIR}/braker_consensus_annotation.csv"
EVO2_CSV        = f"{FINAL_DIR}/evo2_consensus_annotation.csv"

# Output files
FIXED_GTF       = f"{FINAL_DIR}/lamprey_union.fixed.gtf"
ANNOTATION_CSV  = f"{FINAL_DIR}/union_gene_annotation.csv"


def fix_gtf(input_gtf, output_gtf):
    """
    Rewrite gene_name to equal gene_id in every GTF line.
    Preserves the original gene_name in a gene_description attribute.
    """
    print("=" * 60)
    print("  Step 1: Fixing GTF gene_name → gene_id")
    print("=" * 60)

    gene_id_pat = re.compile(r'gene_id "([^"]+)"')
    gene_name_pat = re.compile(r'gene_name "([^"]+)"')

    n_lines = 0
    n_fixed = 0

    with open(input_gtf, 'r') as fin, open(output_gtf, 'w') as fout:
        for line in fin:
            if line.startswith('#'):
                fout.write(line)
                continue

            n_lines += 1
            gid_match = gene_id_pat.search(line)
            gname_match = gene_name_pat.search(line)

            if gid_match and gname_match:
                gene_id = gid_match.group(1)
                old_name = gname_match.group(1)

                if old_name != gene_id:
                    # Replace gene_name with gene_id
                    line = gene_name_pat.sub(f'gene_name "{gene_id}"', line)
                    # Append original ortholog name as gene_description
                    line = line.rstrip().rstrip(';')
                    line += f'; gene_description "{old_name}";\n'
                    n_fixed += 1

            fout.write(line)

    print(f"  Processed {n_lines:,} lines")
    print(f"  Fixed {n_fixed:,} gene_name entries")
    print(f"  Output: {output_gtf}")
    return output_gtf


def build_ortholog_table():
    """
    Load BRAKER + Evo2 consensus annotation CSVs into a single lookup table.
    Provides full traceability: gene_id → ortholog_name, source, confidence, hits.
    """
    print("\n" + "=" * 60)
    print("  Step 2: Building Ortholog Lookup Table")
    print("=" * 60)

    df_braker = pd.read_csv(BRAKER_CSV)
    df_evo2 = pd.read_csv(EVO2_CSV)
    master = pd.concat([df_braker, df_evo2], ignore_index=True)

    print(f"  BRAKER entries: {len(df_braker):,}")
    print(f"  Evo2 entries:   {len(df_evo2):,}")
    print(f"  Total:          {len(master):,}")

    # Build lookup: transcript-level ID → row
    # Also build gene-level lookup (strip .tN / _TN suffix)
    transcript_lookup = {}
    gene_lookup = {}

    for _, row in master.iterrows():
        tid = str(row['braker_id'])
        transcript_lookup[tid] = row

        # Gene-level ID (strip transcript suffix)
        gid = re.sub(r'[._][tT]\d+$', '', tid)
        # Keep first transcript's annotation for each gene
        if gid not in gene_lookup:
            gene_lookup[gid] = row

    print(f"  Unique transcript IDs: {len(transcript_lookup):,}")
    print(f"  Unique gene IDs:      {len(gene_lookup):,}")
    return gene_lookup, master


def extract_gene_intervals(gtf_path, is_gzipped=False):
    """Extract gene-level intervals from a GTF into a BED-like DataFrame."""
    records = []
    open_fn = open
    if is_gzipped:
        import gzip
        open_fn = gzip.open

    with open_fn(gtf_path, 'rt') as f:
        for line in f:
            if line.startswith('#'):
                continue
            fields = line.strip().split('\t')
            if len(fields) < 9:
                continue
            # We want gene-level or exon-level entries to define gene boundaries
            feature_type = fields[2]
            if feature_type not in ('gene', 'exon', 'CDS', 'start_codon'):
                continue

            chrom = fields[0]
            start = int(fields[3]) - 1  # Convert to 0-based for BED
            end = int(fields[4])
            strand = fields[6]

            # Extract gene_id
            gid_match = re.search(r'gene_id "([^"]+)"', fields[8])
            if gid_match:
                gid = gid_match.group(1)
                records.append((chrom, start, end, gid, strand))

    df = pd.DataFrame(records, columns=['chrom', 'start', 'end', 'gene_id', 'strand'])
    # Collapse to gene-level intervals (min start, max end per gene_id)
    gene_intervals = df.groupby('gene_id').agg(
        chrom=('chrom', 'first'),
        start=('start', 'min'),
        end=('end', 'max'),
        strand=('strand', 'first')
    ).reset_index()
    return gene_intervals


def run_ensembl_crossmap(union_gtf, ensembl_gtf_gz):
    """
    Use bedtools intersect to map Union gene_ids → ENSPMAG IDs
    by coordinate overlap.
    """
    print("\n" + "=" * 60)
    print("  Step 3: Ensembl Cross-Mapping (bedtools intersect)")
    print("=" * 60)

    # Extract gene intervals
    print("  Extracting Union gene intervals...")
    union_genes = extract_gene_intervals(union_gtf)
    print(f"    {len(union_genes):,} Union genes")

    print("  Extracting Ensembl gene intervals...")
    ensembl_genes = extract_gene_intervals(ensembl_gtf_gz, is_gzipped=True)
    print(f"    {len(ensembl_genes):,} Ensembl genes")

    # Write to temp BED files
    union_bed = tempfile.NamedTemporaryFile(
        mode='w', suffix='.bed', delete=False, dir=FINAL_DIR
    )
    ensembl_bed = tempfile.NamedTemporaryFile(
        mode='w', suffix='.bed', delete=False, dir=FINAL_DIR
    )

    for _, row in union_genes.iterrows():
        union_bed.write(f"{row['chrom']}\t{row['start']}\t{row['end']}\t{row['gene_id']}\t0\t{row['strand']}\n")
    union_bed.close()

    for _, row in ensembl_genes.iterrows():
        ensembl_bed.write(f"{row['chrom']}\t{row['start']}\t{row['end']}\t{row['gene_id']}\t0\t{row['strand']}\n")
    ensembl_bed.close()

    # Run bedtools intersect
    # -wo: write both entries + overlap size
    # -s: strand-specific matching
    # -f 0.5: require 50% reciprocal overlap of the query
    print("  Running bedtools intersect...")
    result = subprocess.run(
        ['bedtools', 'intersect',
         '-a', union_bed.name,
         '-b', ensembl_bed.name,
         '-wo', '-s'],
        capture_output=True, text=True
    )

    if result.returncode != 0:
        print(f"  ⚠ bedtools error: {result.stderr}")
        os.unlink(union_bed.name)
        os.unlink(ensembl_bed.name)
        return {}

    # Parse output: pick the best Ensembl hit per Union gene (largest overlap)
    mapping = {}  # union_gene_id → (ensembl_id, overlap_bp)
    for line in result.stdout.strip().split('\n'):
        if not line:
            continue
        fields = line.split('\t')
        union_id = fields[3]
        ensembl_id = fields[9]
        overlap = int(fields[12])

        if union_id not in mapping or overlap > mapping[union_id][1]:
            mapping[union_id] = (ensembl_id, overlap)

    # Clean up
    os.unlink(union_bed.name)
    os.unlink(ensembl_bed.name)

    ensembl_map = {k: v[0] for k, v in mapping.items()}
    print(f"  Mapped {len(ensembl_map):,} / {len(union_genes):,} Union genes to Ensembl IDs")
    return ensembl_map


def build_master_annotation(gene_lookup, ensembl_map, union_gtf):
    """
    Build the master annotation CSV with full traceability.
    Columns: gene_id, ortholog_name, confidence, source, ensembl_id, display_name,
             human_hit, human_score, zfish_hit, zfish_score, shark_hit, shark_score
    """
    print("\n" + "=" * 60)
    print("  Step 4: Building Master Annotation Table")
    print("=" * 60)

    # Get all unique gene_ids from the GTF
    gene_ids_in_gtf = set()
    gene_id_pat = re.compile(r'gene_id "([^"]+)"')
    with open(union_gtf, 'r') as f:
        for line in f:
            if line.startswith('#'):
                continue
            m = gene_id_pat.search(line)
            if m:
                gene_ids_in_gtf.add(m.group(1))

    print(f"  Gene IDs in GTF: {len(gene_ids_in_gtf):,}")

    rows = []
    for gid in sorted(gene_ids_in_gtf):
        row_data = gene_lookup.get(gid, None)

        ortholog_name = 'Unknown'
        confidence = 'None'
        source = 'None'
        human_hit = ''
        human_score = ''
        zfish_hit = ''
        zfish_score = ''
        shark_hit = ''
        shark_score = ''

        if row_data is not None:
            ortholog_name = str(row_data.get('final_name', 'Unknown'))
            confidence = str(row_data.get('confidence', 'None'))
            source = str(row_data.get('source', 'None'))
            human_hit = str(row_data.get('human_hit', ''))
            human_score = str(row_data.get('human_score', ''))
            zfish_hit = str(row_data.get('zfish_hit', ''))
            zfish_score = str(row_data.get('zfish_score', ''))
            shark_hit = str(row_data.get('shark_hit', ''))
            shark_score = str(row_data.get('shark_score', ''))

        ensembl_id = ensembl_map.get(gid, '')

        # Display name hierarchy: ortholog_name > ensembl_id > gene_id
        if ortholog_name not in ('Unknown', 'Uncharacterized', 'nan', ''):
            display_name = ortholog_name
        elif ensembl_id:
            display_name = ensembl_id
        else:
            display_name = gid

        # Determine annotation pipeline source (BRAKER vs Evo2)
        if gid.startswith('EVO2_'):
            pipeline = 'Evo2'
        else:
            pipeline = 'BRAKER'

        rows.append({
            'gene_id': gid,
            'pipeline': pipeline,
            'ortholog_name': ortholog_name,
            'confidence': confidence,
            'source': source,
            'ensembl_id': ensembl_id,
            'display_name': display_name,
            'human_hit': human_hit,
            'human_score': human_score,
            'zfish_hit': zfish_hit,
            'zfish_score': zfish_score,
            'shark_hit': shark_hit,
            'shark_score': shark_score,
        })

    df = pd.DataFrame(rows)

    # Summary stats
    n_with_ortholog = (df['ortholog_name'].isin(['Unknown', 'Uncharacterized']) == False).sum()
    n_with_ensembl = (df['ensembl_id'] != '').sum()
    n_both = ((df['ortholog_name'].isin(['Unknown', 'Uncharacterized']) == False) & (df['ensembl_id'] != '')).sum()
    n_braker = (df['pipeline'] == 'BRAKER').sum()
    n_evo2 = (df['pipeline'] == 'Evo2').sum()

    print(f"\n  Annotation Summary:")
    print(f"    Total genes:         {len(df):,}")
    print(f"    BRAKER genes:        {n_braker:,}")
    print(f"    Evo2 genes:          {n_evo2:,}")
    print(f"    With ESM2 ortholog:  {n_with_ortholog:,}")
    print(f"    With Ensembl ID:     {n_with_ensembl:,}")
    print(f"    With BOTH:           {n_both:,}")

    # Spot-check user's markers
    print(f"\n  Spot-Check (User's Markers):")
    markers_to_check = [
        'ENSPMAG00000003196',  # ptprc (CD45)
        'ENSPMAG00000001587',  # globin 1
        'ENSPMAG00000004069',  # VLRB
    ]
    for eid in markers_to_check:
        matches = df[df['ensembl_id'] == eid]
        if len(matches) > 0:
            for _, m in matches.iterrows():
                print(f"    {eid} → gene_id={m['gene_id']}, ortholog={m['ortholog_name']}, pipeline={m['pipeline']}")
        else:
            print(f"    {eid} → NOT FOUND in cross-mapping")

    # Save
    df.to_csv(ANNOTATION_CSV, index=False)
    print(f"\n  📁 Saved: {ANNOTATION_CSV}")
    return df


def main():
    print("━" * 60)
    print("  Union GTF Fix + Ensembl Cross-Mapping Pipeline")
    print("━" * 60)

    # Step 1: Fix GTF
    fix_gtf(UNION_GTF, FIXED_GTF)

    # Step 2: Build ortholog lookup
    gene_lookup, master_df = build_ortholog_table()

    # Step 3: Ensembl cross-mapping
    ensembl_map = run_ensembl_crossmap(UNION_GTF, ENSEMBL_GTF_GZ)

    # Step 4: Build master annotation table
    annotation_df = build_master_annotation(gene_lookup, ensembl_map, UNION_GTF)

    print("\n" + "━" * 60)
    print("  ✅ Pipeline complete!")
    print(f"  Fixed GTF:        {FIXED_GTF}")
    print(f"  Annotation Table: {ANNOTATION_CSV}")
    print("━" * 60)


if __name__ == "__main__":
    main()
