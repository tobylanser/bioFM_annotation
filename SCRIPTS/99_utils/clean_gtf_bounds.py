import sys
from Bio import SeqIO

def main():
    if len(sys.argv) != 3:
        print("Usage: python clean_gtf_bounds.py <genome.fasta> <input.gtf>")
        sys.exit(1)

    genome_file = sys.argv[1]
    gtf_file = sys.argv[2]
    out_file = gtf_file.replace(".gtf", ".cleaned.gtf")

    # 1. Load Genome Sizes
    print(f"Loading genome sizes from {genome_file}...")
    chrom_sizes = {}
    for record in SeqIO.parse(genome_file, "fasta"):
        chrom_sizes[record.id] = len(record.seq)
    
    print(f"Loaded {len(chrom_sizes)} scaffolds.")

    # 2. Filter GTF
    print(f"Cleaning {gtf_file}...")
    kept = 0
    dropped = 0
    
    with open(gtf_file, 'r') as f_in, open(out_file, 'w') as f_out:
        for line in f_in:
            if line.startswith("#"):
                f_out.write(line)
                continue
                
            parts = line.strip().split('\t')
            if len(parts) < 9: continue
            
            chrom = parts[0]
            try:
                start = int(parts[3])
                end = int(parts[4])
            except ValueError:
                continue

            # Check if chrom exists
            if chrom not in chrom_sizes:
                # Optional: Warn if chrom missing, or skip
                continue

            # Check Bounds
            limit = chrom_sizes[chrom]
            if end > limit:
                # This gene is illegal
                dropped += 1
                # Don't write it
            else:
                kept += 1
                f_out.write(line)

    print("-" * 30)
    print(f"Finished.")
    print(f"Kept lines:    {kept}")
    print(f"Dropped lines: {dropped} (Out of bounds)")
    print(f"New file:      {out_file}")

if __name__ == "__main__":
    main()