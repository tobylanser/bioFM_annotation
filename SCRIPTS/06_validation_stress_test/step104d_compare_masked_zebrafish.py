import pandas as pd
import numpy as np
import os
import argparse
from collections import defaultdict
import matplotlib.pyplot as plt
import seaborn as sns

def normalize_seqid(seqid):
    """
    Normalize sequence IDs across Ensembl truth, BRAKER masked outputs, and Evo2 shards.
    BRAKER emits names like:
      ALT_CTG11_2_7_dna_rm:scaffold_scaffold:GRCz11:ALT_CTG11_2_7:1:230115:1_
    which should be compared against the Ensembl-style contig name:
      ALT_CTG11_2_7
    """
    seqid = str(seqid).strip()
    if "_dna_rm:" in seqid:
        seqid = seqid.split("_dna_rm:", 1)[0]
    elif seqid.endswith("_dna_rm"):
        seqid = seqid[:-7]
    return seqid


def print_table(df):
    """Avoid optional tabulate dependency on the cluster."""
    try:
        print(df.to_markdown(index=False))
    except Exception:
        print(df.to_string(index=False))


def parse_gtf_gff(filepath, is_gff3=False):
    """
    Parse a GTF/GFF file into strand-aware exon intervals.

    The masked-zebrafish benchmark is defined at exon resolution, so we prefer
    `exon` features and only fall back to `cds` if a file truly lacks exon
    records. Keys are `(seqid, strand)` tuples to keep the overlap metric
    strand-aware.
    """
    print(f"Parsing {filepath}...")
    exons = defaultdict(list)
    cds = defaultdict(list)

    with open(filepath, "r") as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.strip().split("\t")
            if len(parts) < 8:
                continue

            seqid = normalize_seqid(parts[0])
            strand = parts[6]
            key = (seqid, strand)
            feature = parts[2].lower()
            start = int(parts[3])
            end = int(parts[4])

            if feature == "exon":
                exons[key].append((start, end))
            elif feature == "cds":
                cds[key].append((start, end))

    intervals = exons if exons else cds
    for key in intervals:
        intervals[key].sort(key=lambda x: x[0])
    return intervals

def calculate_overlap_metrics(truth_dict, pred_dict, overlap_threshold=0.5):
    """
    Calculates Exon-level Sensitivity (Recall) and Precision.
    Uses a greedy overlap matching algorithm.
    """
    total_truth = sum(len(v) for v in truth_dict.values())
    total_pred = sum(len(v) for v in pred_dict.values())
    
    matched_truth = 0
    matched_pred = 0
    
    for key in truth_dict:
        if key not in pred_dict:
            continue

        t_intervals = truth_dict[key]
        p_intervals = pred_dict[key]
        
        # Simple two-pointer approach for sorted intervals
        t_idx = 0
        p_idx = 0
        
        while t_idx < len(t_intervals) and p_idx < len(p_intervals):
            t_start, t_end = t_intervals[t_idx]
            p_start, p_end = p_intervals[p_idx]
            
            # Check overlap
            overlap_start = max(t_start, p_start)
            overlap_end = min(t_end, p_end)
            overlap_len = max(0, overlap_end - overlap_start + 1)
            
            if overlap_len > 0:
                t_len = t_end - t_start + 1
                p_len = p_end - p_start + 1
                
                # If overlap is significant enough
                if overlap_len / t_len >= overlap_threshold or overlap_len / p_len >= overlap_threshold:
                    matched_truth += 1
                    matched_pred += 1
                    t_idx += 1
                    p_idx += 1
                    continue
            
            # Move the pointer that ends first
            if t_end < p_end:
                t_idx += 1
            else:
                p_idx += 1
                
    sensitivity = matched_truth / total_truth if total_truth > 0 else 0
    precision = matched_pred / total_pred if total_pred > 0 else 0
    
    return {
        "Total_Truth": total_truth,
        "Total_Pred": total_pred,
        "Matched": matched_truth,
        "Sensitivity": sensitivity,
        "Precision": precision,
        "F1_Score": 2 * (sensitivity * precision) / (sensitivity + precision) if (sensitivity + precision) > 0 else 0
    }

def main():
    parser = argparse.ArgumentParser(description="Evaluate Structural Annotation Metrics")
    parser.add_argument("--truth", required=True, help="Path to Ground Truth GTF")
    parser.add_argument("--braker", required=True, help="Path to BRAKER GFF/GTF")
    parser.add_argument("--evo2", required=True, help="Path to Evo2 GFF/GTF")
    parser.add_argument("--annevo", help="Optional path to ANNEVO GFF/GTF")
    parser.add_argument("--output", required=True, help="Output directory for results and plot")
    args = parser.parse_args()
    
    os.makedirs(args.output, exist_ok=True)
    
    print("--- Loading Ground Truth ---")
    truth_dict = parse_gtf_gff(args.truth)
    
    print("\n--- Evaluating Masked BRAKER ---")
    braker_dict = parse_gtf_gff(args.braker)
    braker_metrics = calculate_overlap_metrics(truth_dict, braker_dict)
    
    print("\n--- Evaluating Masked Evo2 ---")
    evo2_dict = parse_gtf_gff(args.evo2)
    evo2_metrics = calculate_overlap_metrics(truth_dict, evo2_dict)

    rows = [
        {"Model": "BRAKER (Masked)", **braker_metrics},
        {"Model": "Evo2 (Masked)", **evo2_metrics},
    ]

    if args.annevo:
        print("\n--- Evaluating Masked ANNEVO ---")
        annevo_dict = parse_gtf_gff(args.annevo)
        annevo_metrics = calculate_overlap_metrics(truth_dict, annevo_dict)
        rows.insert(1, {"Model": "ANNEVO (Masked)", **annevo_metrics})

    # Store and Export
    df = pd.DataFrame(rows)
    
    csv_path = os.path.join(args.output, "masked_stress_test_metrics.csv")
    df.to_csv(csv_path, index=False)
    print(f"\nSaved metrics to {csv_path}")
    print_table(df)
    
    # Plotting
    plot_df = pd.melt(df, id_vars=["Model"], value_vars=["Sensitivity", "Precision", "F1_Score"],
                      var_name="Metric", value_name="Score")
                      
    plt.figure(figsize=(10, 6))
    palette = {
        "BRAKER (Masked)": "#636363",
        "ANNEVO (Masked)": "#2166ac",
        "Evo2 (Masked)": "#b2182b",
    }
    sns.barplot(data=plot_df, x="Metric", y="Score", hue="Model", palette=palette)
    plt.title("Zebrafish Masked Genome Stress Test: Structural Recovery")
    plt.ylim(0, 1.0)
    plt.ylabel("Score (0.0 - 1.0)")
    plt.grid(axis='y', linestyle='--', alpha=0.7)
    
    plot_path = os.path.join(args.output, "masked_stress_test_plot.png")
    plt.savefig(plot_path, dpi=300, bbox_inches="tight")
    print(f"Saved plot to {plot_path}")

if __name__ == "__main__":
    main()
