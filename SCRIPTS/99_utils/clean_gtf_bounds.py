import sys
from pathlib import Path
from Bio import SeqIO

def main():
    if len(sys.argv) != 3:
        print("Usage: python clean_gtf_bounds.py <genome.fasta> <input.gtf>")
        sys.exit(1)

    genome_file = sys.argv[1]
    gtf_file = sys.argv[2]

    gtf_path = Path(gtf_file)
    if not gtf_path.suffixes or gtf_path.suffixes[-1] != '.gtf':
        print(f"WARNING: input file does not end in .gtf; treating as GTF anyway", file=sys.stderr)
    out_file = str(gtf_path.with_suffix('.cleaned.gtf'))

    # 1. Load Genome Sizes
    print(f"Loading genome sizes from {genome_file}...")
    chrom_sizes = {}
    for record in SeqIO.parse(genome_file, "fasta"):
        chrom_sizes[record.id] = len(record.seq)

    print(f"Loaded {len(chrom_sizes)} scaffolds.")

    # 2. Filter GTF
    print(f"Cleaning {gtf_file}...")
    input_features = 0
    kept = 0
    dropped_malformed = 0
    dropped_missing_chrom = 0
    dropped_out_of_bounds = 0
    missing_chroms = set()

    with open(gtf_file, 'r') as f_in, open(out_file, 'w') as f_out:
        for line_num, line in enumerate(f_in, 1):
            if line.startswith("#"):
                f_out.write(line)
                continue

            parts = line.strip().split('\t')
            if len(parts) < 9:
                continue
            input_features += 1

            chrom = parts[0]
            try:
                start = int(parts[3])
                end = int(parts[4])
            except ValueError:
                dropped_malformed += 1
                print(f"WARNING: line {line_num}: malformed coordinates (start={parts[3]}, end={parts[4]})", file=sys.stderr)
                continue

            if start < 1 or start > end:
                dropped_malformed += 1
                print(f"WARNING: line {line_num}: invalid range [{start}, {end}] (1-based GTF requires start >= 1 and start <= end)", file=sys.stderr)
                continue

            if chrom not in chrom_sizes:
                dropped_missing_chrom += 1
                missing_chroms.add(chrom)
                continue

            limit = chrom_sizes[chrom]
            if end > limit:
                dropped_out_of_bounds += 1
                continue

            kept += 1
            f_out.write(line)

    if missing_chroms:
        print(f"WARNING: {len(missing_chroms)} contig(s) in GTF missing from genome FASTA:", file=sys.stderr)
        for c in sorted(missing_chroms):
            print(f"  {c}", file=sys.stderr)

    if input_features == 0 or kept == 0:
        try:
            import os
            os.remove(out_file)
        except FileNotFoundError:
            pass
        raise SystemExit(
            "ERROR: No GTF features were retained after bounds cleaning. "
            "Check that the genome FASTA matches the GTF contig names."
        )

    print("-" * 50)
    print(f"Input feature lines:    {input_features}")
    print(f"Kept lines:             {kept}")
    print(f"Dropped (malformed):    {dropped_malformed}")
    print(f"Dropped (missing chrom):{dropped_missing_chrom}")
    print(f"Dropped (out of bounds):{dropped_out_of_bounds}")
    print(f"Output file:            {out_file}")

if __name__ == "__main__":
    main()
