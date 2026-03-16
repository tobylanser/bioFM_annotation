#!/usr/bin/env python3
"""
Robust DNA to Protein Translation Script
=========================================

This script implements the most thorough translation approach:
1. Finds the longest ORF across all 3 forward reading frames
2. Optionally checks reverse complement (6-frame translation)
3. Prioritizes ORFs starting with ATG (canonical start codon)
4. Handles partial sequences and stop codons correctly
5. Provides detailed statistics and validation

Author: Improved translation for lamprey annotation project
Date: 2026-03-07
"""

import sys
import argparse
from Bio import SeqIO
from Bio.Seq import Seq
from collections import defaultdict


def find_orfs_in_frame(seq, frame=0):
    """
    Find all ORFs in a specific reading frame.

    Returns list of (start_pos, end_pos, protein_seq, has_start_codon) tuples
    """
    if frame >= len(seq):
        return []

    subseq = seq[frame:]
    trim_len = len(subseq) - (len(subseq) % 3)

    if trim_len < 3:
        return []

    # Translate without stopping at first stop codon
    full_translation = subseq[:trim_len].translate(table=1, to_stop=False)

    orfs = []
    current_start = None
    current_seq = []

    for i, aa in enumerate(str(full_translation)):
        if aa == '*':
            # End of ORF
            if current_seq:
                protein = ''.join(current_seq)
                has_start = (current_start is not None)
                start_pos = current_start if current_start is not None else 0
                orfs.append((start_pos, i, protein, has_start))
            current_start = None
            current_seq = []
        elif aa == 'M' and current_start is None:
            # Potential start codon
            current_start = i
            current_seq = [aa]
        elif current_start is not None:
            # Continue ORF from start codon
            current_seq.append(aa)
        elif current_start is None and not current_seq:
            # No start codon yet, but collect for longest ORF fallback
            current_seq.append(aa)

    # Handle ORF that extends to end of sequence (no stop codon)
    if current_seq:
        protein = ''.join(current_seq)
        has_start = (current_start is not None)
        start_pos = current_start if current_start is not None else 0
        orfs.append((start_pos, len(full_translation), protein, has_start))

    return orfs


def find_best_orf(seq, check_reverse=False, prefer_start_codon=True, min_length=10):
    """
    Find the best ORF in a DNA sequence.

    Parameters:
    - seq: Bio.Seq.Seq object
    - check_reverse: If True, also check reverse complement (6-frame translation)
    - prefer_start_codon: If True, prefer ORFs starting with M (ATG)
    - min_length: Minimum protein length to consider

    Returns:
    - (protein_seq, frame, strand, has_start_codon, metadata) tuple
    """
    best_orf = None
    best_metadata = {}

    # Check forward strand
    for frame in range(3):
        orfs = find_orfs_in_frame(seq, frame)
        for start_pos, end_pos, protein, has_start in orfs:
            if len(protein) < min_length:
                continue

            score = len(protein)
            # Bonus for having start codon
            if has_start and prefer_start_codon:
                score += 1000  # Large bonus to prefer start codons

            if best_orf is None or score > best_orf[0]:
                best_orf = (score, protein, frame, '+', has_start, start_pos, end_pos)

    # Check reverse complement if requested
    if check_reverse:
        rc_seq = seq.reverse_complement()
        for frame in range(3):
            orfs = find_orfs_in_frame(rc_seq, frame)
            for start_pos, end_pos, protein, has_start in orfs:
                if len(protein) < min_length:
                    continue

                score = len(protein)
                if has_start and prefer_start_codon:
                    score += 1000

                if best_orf is None or score > best_orf[0]:
                    best_orf = (score, protein, frame, '-', has_start, start_pos, end_pos)

    if best_orf is None:
        return None, None, None, None, {}

    score, protein, frame, strand, has_start, start_pos, end_pos = best_orf

    metadata = {
        'frame': frame,
        'strand': strand,
        'has_start_codon': has_start,
        'start_pos': start_pos,
        'end_pos': end_pos,
        'length': len(protein)
    }

    return protein, frame, strand, has_start, metadata


def translate_fasta(input_file, output_file, stats_file=None,
                    check_reverse=False, prefer_start_codon=True,
                    min_length=10, verbose=True):
    """
    Translate all sequences in a FASTA file using robust ORF finding.
    """
    stats = {
        'total_input': 0,
        'total_output': 0,
        'too_short': 0,
        'no_orf': 0,
        'with_start_codon': 0,
        'without_start_codon': 0,
        'frame_0': 0,
        'frame_1': 0,
        'frame_2': 0,
        'reverse_strand': 0,
        'length_distribution': defaultdict(int)
    }

    comparison_data = []

    with open(output_file, 'w') as out_f:
        for record in SeqIO.parse(input_file, 'fasta'):
            stats['total_input'] += 1

            # Find best ORF
            protein, frame, strand, has_start, metadata = find_best_orf(
                record.seq,
                check_reverse=check_reverse,
                prefer_start_codon=prefer_start_codon,
                min_length=min_length
            )

            if protein is None:
                stats['no_orf'] += 1
                continue

            if len(protein) < min_length:
                stats['too_short'] += 1
                continue

            # Update statistics
            stats['total_output'] += 1
            if has_start:
                stats['with_start_codon'] += 1
            else:
                stats['without_start_codon'] += 1

            if frame == 0:
                stats['frame_0'] += 1
            elif frame == 1:
                stats['frame_1'] += 1
            elif frame == 2:
                stats['frame_2'] += 1

            if strand == '-':
                stats['reverse_strand'] += 1

            # Length distribution (binned)
            length_bin = (len(protein) // 10) * 10
            stats['length_distribution'][length_bin] += 1

            # Write to output
            header = f">{record.id}"
            if verbose:
                header += f" frame={frame} strand={strand} start_codon={has_start} len={len(protein)}"
            out_f.write(f"{header}\n{protein}\n")

            # Also compute old method for comparison
            old_seq = record.seq if strand == '+' else record.seq.reverse_complement()
            old_trim = len(old_seq) - (len(old_seq) % 3)
            old_protein = str(old_seq[:old_trim].translate(to_stop=True))

            comparison_data.append({
                'id': record.id,
                'old_length': len(old_protein),
                'new_length': len(protein),
                'diff': len(protein) - len(old_protein),
                'frame': frame,
                'has_start': has_start
            })

    # Write statistics
    if stats_file:
        with open(stats_file, 'w') as stats_f:
            stats_f.write("Translation Statistics\n")
            stats_f.write("=" * 50 + "\n\n")
            stats_f.write(f"Total input sequences: {stats['total_input']}\n")
            stats_f.write(f"Total output proteins: {stats['total_output']}\n")
            stats_f.write(f"Sequences too short: {stats['too_short']}\n")
            stats_f.write(f"No ORF found: {stats['no_orf']}\n\n")

            stats_f.write("ORF Characteristics:\n")
            stats_f.write(f"  With start codon (ATG): {stats['with_start_codon']} ({100*stats['with_start_codon']/max(1,stats['total_output']):.1f}%)\n")
            stats_f.write(f"  Without start codon: {stats['without_start_codon']} ({100*stats['without_start_codon']/max(1,stats['total_output']):.1f}%)\n\n")

            stats_f.write("Reading Frame Distribution:\n")
            stats_f.write(f"  Frame 0: {stats['frame_0']} ({100*stats['frame_0']/max(1,stats['total_output']):.1f}%)\n")
            stats_f.write(f"  Frame 1: {stats['frame_1']} ({100*stats['frame_1']/max(1,stats['total_output']):.1f}%)\n")
            stats_f.write(f"  Frame 2: {stats['frame_2']} ({100*stats['frame_2']/max(1,stats['total_output']):.1f}%)\n")
            if check_reverse:
                stats_f.write(f"  Reverse strand: {stats['reverse_strand']} ({100*stats['reverse_strand']/max(1,stats['total_output']):.1f}%)\n")
            stats_f.write("\n")

            stats_f.write("Length Distribution:\n")
            for length_bin in sorted(stats['length_distribution'].keys()):
                count = stats['length_distribution'][length_bin]
                stats_f.write(f"  {length_bin}-{length_bin+9} aa: {count}\n")
            stats_f.write("\n")

            # Comparison with old method
            stats_f.write("Comparison with Frame-0-Only Method:\n")
            stats_f.write("=" * 50 + "\n")
            improved = sum(1 for d in comparison_data if d['diff'] > 0)
            same = sum(1 for d in comparison_data if d['diff'] == 0)
            worse = sum(1 for d in comparison_data if d['diff'] < 0)
            total_gain = sum(d['diff'] for d in comparison_data if d['diff'] > 0)

            stats_f.write(f"  Improved (longer): {improved} ({100*improved/max(1,len(comparison_data)):.1f}%)\n")
            stats_f.write(f"  Same length: {same} ({100*same/max(1,len(comparison_data)):.1f}%)\n")
            stats_f.write(f"  Shorter: {worse} ({100*worse/max(1,len(comparison_data)):.1f}%)\n")
            stats_f.write(f"  Total amino acids gained: {total_gain}\n")
            if improved > 0:
                avg_gain = total_gain / improved
                stats_f.write(f"  Average gain (when improved): {avg_gain:.1f} aa\n")

            # Top improvements
            top_improvements = sorted(comparison_data, key=lambda x: x['diff'], reverse=True)[:10]
            stats_f.write("\nTop 10 Most Improved:\n")
            for d in top_improvements:
                if d['diff'] > 0:
                    stats_f.write(f"  {d['id']}: {d['old_length']} -> {d['new_length']} aa (+{d['diff']}, frame {d['frame']})\n")

    return stats, comparison_data


def main():
    parser = argparse.ArgumentParser(
        description='Robust DNA to protein translation using longest ORF method',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Basic usage
  %(prog)s input.fasta output.fasta

  # With statistics and 6-frame translation
  %(prog)s input.fasta output.fasta -s stats.txt -r

  # Lower minimum length threshold
  %(prog)s input.fasta output.fasta -m 5
        """
    )

    parser.add_argument('input', help='Input FASTA file (DNA sequences)')
    parser.add_argument('output', help='Output FASTA file (protein sequences)')
    parser.add_argument('-s', '--stats', help='Output statistics file')
    parser.add_argument('-r', '--reverse', action='store_true',
                        help='Check reverse complement (6-frame translation)')
    parser.add_argument('-m', '--min-length', type=int, default=10,
                        help='Minimum protein length (default: 10)')
    parser.add_argument('--no-start-preference', action='store_true',
                        help='Do not prefer ORFs with start codons')
    parser.add_argument('-q', '--quiet', action='store_true',
                        help='Do not add metadata to output headers')

    args = parser.parse_args()

    print(f"Translating {args.input} -> {args.output}")
    print(f"  Minimum length: {args.min_length} aa")
    print(f"  Check reverse: {args.reverse}")
    print(f"  Prefer start codons: {not args.no_start_preference}")

    stats, comparison = translate_fasta(
        args.input,
        args.output,
        stats_file=args.stats,
        check_reverse=args.reverse,
        prefer_start_codon=not args.no_start_preference,
        min_length=args.min_length,
        verbose=not args.quiet
    )

    print(f"\nTranslation complete!")
    print(f"  Input sequences: {stats['total_input']}")
    print(f"  Output proteins: {stats['total_output']}")
    print(f"  With start codon: {stats['with_start_codon']} ({100*stats['with_start_codon']/max(1,stats['total_output']):.1f}%)")

    if args.stats:
        print(f"\nDetailed statistics written to {args.stats}")


if __name__ == "__main__":
    main()
