import sys

def main():
    if len(sys.argv) != 2:
        print("Usage: python make_compatible_gtf_v3.py <evo2_final.gff3>")
        sys.exit(1)

    input_file = sys.argv[1]
    output_file = input_file.replace(".gff3", ".v3_corrected.gtf")
    
    print(f"Reading {input_file}...")
    
    # 1. Load Exons
    exons_by_chrom = {}
    with open(input_file, 'r') as f:
        for line in f:
            if line.startswith("#"): continue
            parts = line.strip().split('\t')
            if len(parts) < 9: continue
            if parts[2] != 'exon': continue 
            
            chrom = parts[0]
            start = int(parts[3])
            end = int(parts[4])
            strand = parts[6]
            
            if chrom not in exons_by_chrom:
                exons_by_chrom[chrom] = []
            exons_by_chrom[chrom].append({'start': start, 'end': end, 'strand': strand})

    print("Clustering exons into genes (Gap=500bp - CORRECTED)...")
    
    with open(output_file, 'w') as out:
        gene_count = 0
        
        for chrom in sorted(exons_by_chrom.keys()):
            # Sort exons
            sorted_exons = sorted(exons_by_chrom[chrom], key=lambda x: x['start'])
            if not sorted_exons: continue
            
            current_cluster = [sorted_exons[0]]
            
            for exon in sorted_exons[1:]:
                prev = current_cluster[-1]
                
                # REVERTED LOGIC: Use 500bp gap.
                # 15kb was way too aggressive and merged distinct genes.
                if (exon['start'] <= prev['end'] + 500) and (exon['strand'] == prev['strand']):
                    current_cluster.append(exon)
                    prev['end'] = max(prev['end'], exon['end']) 
                else:
                    write_gene_block(out, current_cluster, chrom, gene_count)
                    gene_count += 1
                    current_cluster = [exon]
            
            write_gene_block(out, current_cluster, chrom, gene_count)
            gene_count += 1
            
    print(f"Success! Created {output_file} with {gene_count} genes.")

def write_gene_block(out, cluster, chrom, gene_idx):
    gene_id = f"EVO2_{gene_idx:07d}"
    transcript_id = f"EVO2_{gene_idx:07d}_T1"
    start = min(e['start'] for e in cluster)
    end = max(e['end'] for e in cluster)
    strand = cluster[0]['strand']
    
    gene_attrs = f'gene_id "{gene_id}"; gene_name "{gene_id}"; gene_biotype "protein_coding";'
    trans_attrs = f'gene_id "{gene_id}"; transcript_id "{transcript_id}"; gene_name "{gene_id}"; gene_biotype "protein_coding";'
    
    out.write(f'{chrom}\tEvo2\tgene\t{start}\t{end}\t.\t{strand}\t.\t{gene_attrs}\n')
    out.write(f'{chrom}\tEvo2\ttranscript\t{start}\t{end}\t.\t{strand}\t.\t{trans_attrs}\n')
    
    for i, exon in enumerate(cluster):
        exon_attrs = f'gene_id "{gene_id}"; transcript_id "{transcript_id}"; exon_number "{i+1}"; gene_name "{gene_id}"; gene_biotype "protein_coding";'
        out.write(f'{chrom}\tEvo2\texon\t{exon["start"]}\t{exon["end"]}\t.\t{strand}\t.\t{exon_attrs}\n')

if __name__ == "__main__":
    main()
