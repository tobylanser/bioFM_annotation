#!/usr/bin/env python3
"""Extract top marker genes from Harmony-integrated immune subset for Fig 5D/E/F."""
from pathlib import Path
import pandas as pd
import scanpy as sc
import numpy as np

BASE_DIR = Path("/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation")
HARMONY_H5AD = BASE_DIR / "RESULTS" / "data" / "refseq_plus_evo2_immune_subset_fig5_rbc_excluded.h5ad"
GENE_MAPPING = BASE_DIR / "RESULTS" / "tables" / "ensembl_to_refseq_immune_marker_mapping.csv"
OUT_MARKERS = BASE_DIR / "RESULTS" / "tables" / "harmony_markers_per_cluster.csv"
OUT_REFSEQ_MARKERS = BASE_DIR / "RESULTS" / "tables" / "harmony_markers_refseq_mapped.csv"

print("=" * 80)
print("EXTRACT HARMONY MARKERS FOR FIGURE 5D/E/F")
print("=" * 80 + "\n")

# Load Harmony-integrated data
print("Loading Harmony-integrated immune subset...")
adata = sc.read_h5ad(HARMONY_H5AD)
print(f"  Cells: {adata.n_obs:,}, Genes: {adata.n_vars:,}")
print(f"  Default clusters (leiden): {len(adata.obs['leiden'].unique())}\n")

# Load gene mapping
print("Loading gene ID mapping...")
mapping_df = pd.read_csv(GENE_MAPPING)
mapping_dict = dict(zip(mapping_df['ensembl_id'], mapping_df['refseq_id']))
print(f"  Mapped {mapping_df['found'].sum()}/{len(mapping_df)} genes\n")

# Extract markers using Wilcoxon rank-sum test
print("Extracting top markers per cluster...")
sc.tl.rank_genes_groups(adata, "leiden", method="wilcoxon", n_genes=25)

# Convert to DataFrame
markers_list = []
for cl in sorted(adata.obs["leiden"].unique(), key=lambda x: int(str(x))):
    cluster_markers = sc.get.rank_genes_groups_df(adata, group=str(cl))
    cluster_markers['cluster'] = str(cl)
    markers_list.append(cluster_markers)

markers_df = pd.concat(markers_list, ignore_index=True)

# Map Ensembl → RefSeq
print("\nMapping Ensembl IDs to RefSeq...")
markers_df['refseq_id'] = markers_df['names'].map(mapping_dict)
markers_df['refseq_mapped'] = markers_df['refseq_id'].notna()

# Summary stats
print(f"\nMarker statistics:")
print(f"  Total markers extracted: {len(markers_df)}")
print(f"  Successfully mapped to RefSeq: {markers_df['refseq_mapped'].sum()}")
print(f"  Mapping rate: {markers_df['refseq_mapped'].sum() / len(markers_df) * 100:.1f}%\n")

# Show top genes per cluster
print("Top 5 markers per cluster:")
for cl in sorted(adata.obs["leiden"].unique(), key=lambda x: int(str(x))):
    top_genes = markers_df[markers_df['cluster'] == str(cl)].head(5)
    mapped_count = top_genes['refseq_mapped'].sum()
    print(f"  Cluster {cl} ({mapped_count}/5 mapped):")
    for _, row in top_genes.iterrows():
        status = "✓" if row['refseq_mapped'] else "✗"
        refseq_id = row['refseq_id'] if pd.notna(row['refseq_id']) else "NOT FOUND"
        print(f"    {status} {row['names']}: {refseq_id} (logFC={row['logfoldchanges']:.2f})")

# Save outputs
markers_df.to_csv(OUT_MARKERS, index=False)
print(f"\n✓ Saved all markers to: {OUT_MARKERS}")

refseq_mapped = markers_df[markers_df['refseq_mapped']].copy()
refseq_mapped.to_csv(OUT_REFSEQ_MARKERS, index=False)
print(f"✓ Saved RefSeq-mapped markers to: {OUT_REFSEQ_MARKERS}")

# Create compact summary for figure annotation
summary_by_cluster = {}
for cl in sorted(adata.obs["leiden"].unique(), key=lambda x: int(str(x))):
    cluster_data = markers_df[markers_df['cluster'] == str(cl)].head(10)
    summary_by_cluster[str(cl)] = {
        'ensembl_genes': cluster_data['names'].tolist(),
        'refseq_genes': [
            (row['refseq_id'] if pd.notna(row['refseq_id']) else row['names'])
            for _, row in cluster_data.iterrows()
        ],
        'logfc': cluster_data['logfoldchanges'].tolist(),
        'pvalues_adj': cluster_data['pvals_adj'].tolist(),
    }

# Save summary as JSON for easy loading in figure scripts
import json
summary_json = BASE_DIR / "RESULTS" / "tables" / "harmony_markers_summary.json"
with open(summary_json, 'w') as f:
    # Convert numpy types to native Python for JSON serialization
    summary_json_compatible = {}
    for cl, data in summary_by_cluster.items():
        summary_json_compatible[cl] = {
            'ensembl_genes': data['ensembl_genes'],
            'refseq_genes': data['refseq_genes'],
            'logfc': [float(x) for x in data['logfc']],
            'pvalues_adj': [float(x) for x in data['pvalues_adj']],
        }
    json.dump(summary_json_compatible, f, indent=2)

print(f"✓ Saved marker summary JSON to: {summary_json}")
print("\n✓ Marker extraction complete")
