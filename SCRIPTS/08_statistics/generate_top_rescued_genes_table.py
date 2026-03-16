#!/usr/bin/env python3
import os
import numpy as np
import pandas as pd
import scanpy as sc
from pathlib import Path
import sys

CONFIG_DIR = Path(__file__).resolve().parents[1] / "configs"
sys.path.insert(0, str(CONFIG_DIR))

from paths import PROJECT_HOME, PROJECT_SCRATCH

CLASSIFICATION_CSV = PROJECT_HOME / "RESULTS" / "tables" / "full_rescue_space_classification.csv"
H5AD_FILE = PROJECT_SCRATCH / "final_annotation" / "round4_ensembl_plus_evo2_vs_ensembl" / "ensembl_plus_evo2_immune.h5ad"
OUTPUT_TWILIGHT = PROJECT_HOME / "RESULTS" / "tables" / "supplementary_table2a_twilight_zone_genes.csv"
OUTPUT_DARK = PROJECT_HOME / "RESULTS" / "tables" / "supplementary_table2b_alignment_dark_genes.csv"


def get_expression_evidence():
    try:
        adata = sc.read_h5ad(H5AD_FILE)
        umi_sums = np.array(adata.X.sum(axis=0)).flatten()
        return {gene_id: int(umi_sums[idx]) for idx, gene_id in enumerate(adata.var.index)}
    except Exception as exc:
        print(f"Warning: failed to load AnnData for rescue evidence: {exc}")
        return {}


def main():
    os.makedirs(OUTPUT_TWILIGHT.parent, exist_ok=True)
    df = pd.read_csv(CLASSIFICATION_CSV)
    df = df[df["rescue_class"].isin(["Twilight-zone rescue", "Alignment-dark rescue"])].copy()
    df["human_score"] = pd.to_numeric(df["human_score"], errors="coerce")
    df["pident"] = pd.to_numeric(df["pident"], errors="coerce")
    df = df.sort_values(["rescue_class", "human_score"], ascending=[True, False])

    expressed_genes = get_expression_evidence()

    def evidence(gene_id):
        if gene_id in expressed_genes and expressed_genes[gene_id] > 0:
            return f"Expressed in scRNA-seq ({expressed_genes[gene_id]} UMIs)"
        return "Genomic model (not detected in blood/thymus)"

    def category(name):
        name = str(name).upper()
        if name.startswith("HOX"):
            return "Hox Cluster"
        if name.startswith("SOX"):
            return "Sox TF"
        if name.startswith("FOX"):
            return "Fox TF"
        if name.startswith("IL") and not name.startswith("ILK"):
            return "Interleukin / Cytokine"
        if name.startswith("TLR"):
            return "Toll-like Receptor"
        if name.startswith("CD") and any(c.isdigit() for c in name):
            return "CD Marker"
        if "IMMUNOGLOB" in name or "VLR" in name:
            return "Immune Receptor"
        return "Structurally rescued factor"

    df["Seq_Identity"] = df["pident"].apply(lambda x: "No measurable hit" if pd.isna(x) else f"{x:.1f}%")
    df["ESM2_Score"] = df["human_score"].map(lambda x: f"{x:.3f}" if pd.notna(x) else "NA")
    df["Evidence"] = df["gene_id"].apply(evidence)
    df["Category"] = df["final_name"].apply(category)

    out = df[[
        "gene_id", "final_name", "annotation_source", "rescue_class",
        "Seq_Identity", "ESM2_Score", "Evidence", "Category"
    ]].copy()
    out.columns = [
        "Gene_ID", "Gene_Name", "Annotation_Source", "Rescue_Class",
        "Seq_Identity", "ESM2_Score", "Evidence", "Category"
    ]

    twilight = out[out["Rescue_Class"] == "Twilight-zone rescue"].copy()
    dark = out[out["Rescue_Class"] == "Alignment-dark rescue"].copy()

    twilight.head(100).to_csv(OUTPUT_TWILIGHT, index=False)
    dark.head(100).to_csv(OUTPUT_DARK, index=False)

    print(f"Wrote {min(100, len(twilight))} rows to {OUTPUT_TWILIGHT}")
    print(f"Wrote {min(100, len(dark))} rows to {OUTPUT_DARK}")


if __name__ == "__main__":
    main()
