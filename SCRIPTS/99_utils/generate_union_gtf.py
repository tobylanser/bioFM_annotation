
import os
import csv
import sys
import bisect

CONFIG_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "configs"))
sys.path.insert(0, CONFIG_DIR)

from paths import PROJECT_SCRATCH

# Inputs
BRAKER_GTF = str(PROJECT_SCRATCH / "braker_out" / "braker" / "braker.gtf")
EVO2_GTF = str(PROJECT_SCRATCH / "final_annotation" / "lamprey_annotated.gtf")
ANNOTATION_CSV = str(PROJECT_SCRATCH / "final_annotation" / "evo2_consensus_annotation.csv")

# Output
UNION_GTF = str(PROJECT_SCRATCH / "final_annotation" / "lamprey_union.gtf")

def parse_gtf_intervals(gtf_path):
    """
    Parses GTF and returns a dict mapping chrom -> sorted list of (start, end) tuples
    Only considers 'gene' features for overlap.
    Also returns the raw lines to write out.
    """
    intervals = {}
    lines = []
    print(f"Parsing {gtf_path}...")
    
    with open(gtf_path, 'r') as f:
        for line in f:
            lines.append(line)
            if line.startswith("#"): continue
            parts = line.strip().split('\t')
            if len(parts) < 9: continue
            
            feature = parts[2]
            if feature == 'gene':
                chrom = parts[0]
                start = int(parts[3])
                end = int(parts[4])
                
                if chrom not in intervals:
                    intervals[chrom] = []
                intervals[chrom].append((start, end))
    
    # Sort intervals for efficient searching
    for chrom in intervals:
        intervals[chrom].sort()
        
    return intervals, lines

def load_high_conf_evo2_ids(csv_path):
    """
    Loads Evo2 IDs that have 'High' confidence annotation.
    Also includes any specific rescue genes if needed.
    """
    valid_ids = set()
    print(f"Loading High Confidence IDs from {csv_path}...")
    
    with open(csv_path, 'r') as f:
        reader = csv.reader(f)
        for row in reader:
            if len(row) < 4: continue
            # Format: ID, FinalName, Source, Confidence, ...
            gene_id = row[0]
            confidence = row[3]
            
            # Additional Check: We want High Confidence RESCUE
            if confidence == 'High':
                # ID mismatch fix: CSV has transcript ID (EVO2_..._T1), GTF has gene ID (EVO2_...)
                # We assume standard suffix _T\d+
                if "_T" in gene_id:
                    gene_id_core = gene_id.rsplit('_T', 1)[0]
                    valid_ids.add(gene_id_core)
                else:
                    valid_ids.add(gene_id)
                
    print(f"Found {len(valid_ids)} High Confidence Evo2 Gene Models.")
    return valid_ids

def has_overlap(chrom, start, end, braker_intervals):
    """
    Checks if (start, end) overlaps with any interval in braker_intervals[chrom].
    Uses bisect to find candidate range.
    """
    if chrom not in braker_intervals:
        return False
        
    chrom_intervals = braker_intervals[chrom]
    
    # Find insertion point for 'start'
    # We want to check intervals that end AFTER my start
    # Iterate from there until an interval starts AFTER my end
    
    # Optimization: Just loop? No, sort logic.
    # We can use binary search to find the first interval ending >= start.
    # But Python's bisect works on simple lists.
    # Let's just do a linear scan from the beginning? No, too slow.
    
    # Custom binary search for start index?
    # Let's effectively filter: i for i in intervals if i[1] >= start and i[0] <= end
    
    # Just iterate. 28k genes is small per chrom. most chroms have <1000 genes.
    for b_start, b_end in chrom_intervals:
        if b_end < start: continue # Check next
        if b_start > end: break    # Passed candidate region
        
        # Overlap condition:
        # standard: max(start, b_start) < min(end, b_end)
        if max(start, b_start) < min(end, b_end):
            return True
            
    return False

def main():
    # 1. Load BRAKER Intervals
    braker_intervals, braker_lines = parse_gtf_intervals(BRAKER_GTF)
    
    # 2. Load High Conf Evo2 IDs
    valid_evo2_ids = load_high_conf_evo2_ids(ANNOTATION_CSV)
    
    # 3. Process Evo2 GTF and Filter
    print(f"Processing Evo2 GTF and merging...")
    
    evo2_kept_count = 0
    evo2_discarded_overlap = 0
    evo2_discarded_lowconf = 0
    
    kept_evo2_lines = []
    
    current_gene_id = None
    current_gene_lines = []
    keep_current_gene = False
    
    with open(EVO2_GTF, 'r') as f:
        for line in f:
            if line.startswith("#"): continue
            parts = line.strip().split('\t')
            if len(parts) < 9: continue
            
            # Extract Gene ID (Assume gene_id "ID";)
            attr = parts[8]
            gene_id = None
            if 'gene_id "' in attr:
                gene_id = attr.split('gene_id "')[1].split('"')[0]
            
            if gene_id != current_gene_id:
                # Process previous gene bundle
                if current_gene_id:
                    if keep_current_gene:
                        kept_evo2_lines.extend(current_gene_lines)
                        evo2_kept_count += 1
                
                # Start new bundle
                current_gene_id = gene_id
                current_gene_lines = []
                keep_current_gene = False
                
                # Check 1: Is it High Conf?
                if gene_id in valid_evo2_ids:
                    # Check 2: Overlap?
                    # We only check overlap on the 'gene' feature line
                    # But wait, does Evo2 GTF have 'gene' feature lines?
                    # Usually yes. If not, we use the first 'exon' or 'CDS'.
                    feature = parts[2]
                    chrom = parts[0]
                    start = int(parts[3])
                    end = int(parts[4])
                    
                    # Assume the first line of a gene block defines the span or is close enough
                    # For strictness, if *any* part overlaps, discard.
                    if not has_overlap(chrom, start, end, braker_intervals):
                        keep_current_gene = True
                    else:
                        evo2_discarded_overlap += 1
                else:
                    evo2_discarded_lowconf += 1
            
            if current_gene_id:
                current_gene_lines.append(line)
                # If we haven't decided to keep yet (maybe didn't hit gene line?), update logic?
                # Actually simpler: if gene_id is valid, check overlap for THIS line.
                # If ANY line overlaps, mark "Discard".
                # Refined Logic:
                # If Keep == True, verify this line doesn't overlap.
                # If overlap found, flip Keep to False.
                
                if keep_current_gene:
                     chrom = parts[0]
                     start = int(parts[3])
                     end = int(parts[4])
                     if has_overlap(chrom, start, end, braker_intervals):
                         keep_current_gene = False
                         evo2_discarded_overlap += 1
                         # Correct previous count? No, we count at the End (line 144)
                         # Wait, my logic at line 144 adds based on final state.
    
    # Process last gene
    if current_gene_id and keep_current_gene:
        kept_evo2_lines.extend(current_gene_lines)
        evo2_kept_count += 1

    # 4. Write Union GTF
    print(f"Writing Union GTF to {UNION_GTF}...")
    with open(UNION_GTF, 'w') as f:
        # Write BRAKER (Core)
        f.writelines(braker_lines)
        # Write Evo2 (Rescue)
        f.writelines(kept_evo2_lines)
        
    print("-" * 30)
    print(f"Union GTF Generated.")
    print(f"BRAKER Genes: {len(braker_lines)} lines (approx 28k genes)")
    print(f"Evo2 Rescue Genes Added: {evo2_kept_count}")
    print(f"Evo2 Discarded (Overlap): {evo2_discarded_overlap}") # This count is approx (genes with overlap)
    print("-" * 30)

if __name__ == "__main__":
    main()
