#!/usr/bin/env python3
"""
Regenerate derived data tables from updated evo2_consensus_annotation.csv:
1. immune_gene_evolution.csv
2. pathway_conservation_results.csv (via R/cameraPR through subprocess)
"""

import pandas as pd
import numpy as np
import os
import subprocess
import sys

CONFIG_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "configs"))
sys.path.insert(0, CONFIG_DIR)

from paths import PROJECT_HOME, PROJECT_SCRATCH

SCRATCH_DIR = str(PROJECT_SCRATCH)
OUTPUT_DIR = f"{SCRATCH_DIR}/final_annotation"
RESULTS_TABLES_DIR = os.path.join(str(PROJECT_HOME), "RESULTS", "tables")
RESULTS_DATA_DIR = os.path.join(str(PROJECT_HOME), "RESULTS", "data", "multi_species")
CONSENSUS_CSV = os.environ.get("CONSENSUS_CSV", f"{OUTPUT_DIR}/evo2_consensus_annotation_cfgfix_20260316.csv")
BASELINE_CSV = os.environ.get("BASELINE_CSV", "")

# Thresholds from refreshed empirical nulls
THRESH_VERT = float(os.environ.get("THRESH_VERT", "0.9586894512176514"))
THRESH_BILAT = float(os.environ.get("THRESH_BILAT", "0.974533200263977"))


def regenerate_immune_gene_table():
    """Extract immune gene conservation scores across species."""
    print("=== Regenerating immune_gene_evolution.csv ===")
    df = pd.read_csv(CONSENSUS_CSV)
    if BASELINE_CSV and os.path.exists(BASELINE_CSV):
        df_base = pd.read_csv(BASELINE_CSV)
        # Normalize baseline schema to consensus-like fields.
        if "refseq_protein_id" in df_base.columns and "braker_id" not in df_base.columns:
            df_base = df_base.rename(columns={"refseq_protein_id": "braker_id"})
        for col in df.columns:
            if col not in df_base.columns:
                df_base[col] = np.nan
        for col in df_base.columns:
            if col not in df.columns:
                df[col] = np.nan
        df = pd.concat([df, df_base[df.columns]], ignore_index=True)
        print(f"  Included baseline rows from {BASELINE_CSV}: {len(df_base):,}")

    # Curated list of immune genes of interest (from original analysis)
    immune_genes = [
        'TLR3', 'RAG1', 'MMP9', 'PTPN11', 'PRKN', 'SAMHD1', 'RNASEL',
        'TYK2', 'IFI44L', 'ITCH', 'CARD11', 'DTX3L', 'ARPC3', 'WIPF2',
        'DEFB112', 'IL36B', 'TSLP', 'C4BPB', 'MUC1', 'MUC7', 'MUC21',
        'MUCL1', 'HRNR', 'EDARADD', 'RETN', 'ZNRF2', 'KPNA7', 'ATP6V0E1',
        'ATP6V0E2', 'CDC26', 'POLR2L', 'SEM1', 'TUBA4B'
    ]

    rows = []
    for gene in immune_genes:
        matches = df[df['final_name'] == gene]
        if len(matches) == 0:
            # Try partial match
            matches = df[df['human_hit'].astype(str).str.contains(gene, case=False, na=False)]
        if len(matches) > 0:
            best = matches.iloc[0]
            h_score = float(best.get('human_score', 0) or 0)
            z_score = float(best.get('zfish_score', 0) or 0)
            s_score = float(best.get('shark_score', 0) or 0)
            o_score = float(best.get('octopus_score', 0) or 0)

            mean_vert = np.mean([h_score, z_score, s_score])
            delta_oct = mean_vert - o_score
            mean_gnath = np.mean([z_score, s_score])
            delta_lamp = mean_gnath - h_score

            # Classify
            if o_score > THRESH_BILAT:
                category = "Bilaterian (Ancient Innate)"
            elif max(h_score, z_score, s_score) > THRESH_VERT:
                category = "Vertebrate Innovation"
            else:
                category = "Lamprey-Specific"

            rows.append({
                'human_gene': gene,
                'Lamprey': h_score,
                'Zebrafish': z_score,
                'E_Shark': s_score,
                'Octopus': o_score,
                'MeanVert': mean_vert,
                'DeltaOct': delta_oct,
                'Category': category,
                'MeanGnath': mean_gnath,
                'DeltaLamp': delta_lamp
            })

    out_df = pd.DataFrame(rows)
    os.makedirs(RESULTS_DATA_DIR, exist_ok=True)
    scratch_out = f"{OUTPUT_DIR}/immune_gene_evolution.csv"
    results_out = os.path.join(RESULTS_DATA_DIR, "immune_gene_evolution.csv")
    out_df.to_csv(scratch_out, index=False)
    out_df.to_csv(results_out, index=False)
    print(f"  Wrote {len(out_df)} immune genes to {scratch_out}")
    print(f"  Synced immune gene table to {results_out}")
    return out_df


def regenerate_pathway_table():
    """Regenerate pathway conservation results using cameraPR via R subprocess."""
    print("\n=== Regenerating pathway_conservation_results.csv ===")

    score_source_csv = CONSENSUS_CSV
    if BASELINE_CSV and os.path.exists(BASELINE_CSV):
        combined_tmp = "/tmp/combined_consensus_for_pathways.csv"
        df_evo = pd.read_csv(CONSENSUS_CSV)
        df_base = pd.read_csv(BASELINE_CSV)
        if "refseq_protein_id" in df_base.columns and "braker_id" not in df_base.columns:
            df_base = df_base.rename(columns={"refseq_protein_id": "braker_id"})
        for col in df_evo.columns:
            if col not in df_base.columns:
                df_base[col] = np.nan
        for col in df_base.columns:
            if col not in df_evo.columns:
                df_evo[col] = np.nan
        df_combined = pd.concat([df_evo, df_base[df_evo.columns]], ignore_index=True)
        df_combined.to_csv(combined_tmp, index=False)
        score_source_csv = combined_tmp
        print(f"  Using combined baseline+Evo2 score source for pathways: {len(df_combined):,} rows")

    r_script = f"""
library(limma)
library(dplyr)

# Prefer local R libs if present
lib_dir <- "{os.path.join(str(PROJECT_HOME), 'SCRIPTS', 'R_libs')}"
.libPaths(c(lib_dir, .libPaths()))

# Ensure msigdbr is available for Reactome gene sets
if (!requireNamespace("msigdbr", quietly=TRUE)) {{
    install.packages("msigdbr", lib=lib_dir, repos="https://cloud.r-project.org")
}}
library(msigdbr)

# Load consensus annotation
df <- read.csv("{score_source_csv}")

# Use human_score as the ranking statistic
scores <- as.numeric(df$human_score)
names(scores) <- df$braker_id

# Remove NAs
scores <- scores[!is.na(scores)]

# Load Reactome gene sets via msigdbr (no GMT needed)
msig <- msigdbr(species="Homo sapiens", category="C2", subcategory="CP:REACTOME")
gene_sets <- split(msig$gene_symbol, msig$gs_name)

# Map lamprey IDs to human gene names
id_to_name <- setNames(df$human_hit, df$braker_id)

# Convert gene sets to use lamprey IDs
lamprey_sets <- list()
for (name in names(gene_sets)) {{
    human_genes <- gene_sets[[name]]
    # Find which lamprey IDs map to these human genes
    lamprey_ids <- names(id_to_name)[id_to_name %in% human_genes]
    if (length(lamprey_ids) >= 1) {{
        lamprey_sets[[name]] <- lamprey_ids
    }}
}}

cat(sprintf("Mapped %d pathways to lamprey IDs\\n", length(lamprey_sets)))

# Filter to sets with >= 1 gene
valid_sets <- lamprey_sets[sapply(lamprey_sets, length) >= 1]
cat(sprintf("Valid sets (>=1 gene): %d\\n", length(valid_sets)))

if (length(valid_sets) == 0) {{
    cat("No valid gene sets, skipping\\n")
    quit(save="no")
}}

# Create index list for cameraPR
idx <- ids2indices(valid_sets, names(scores))

# Run cameraPR
results <- cameraPR(scores, idx)
results$Pathway <- rownames(results)
results <- results[, c("Pathway", "NGenes", "Direction", "PValue", "FDR")]
results$Database <- "Reactome"

dir.create("{RESULTS_TABLES_DIR}", recursive=TRUE, showWarnings=FALSE)
write.csv(results, "{os.path.join(str(PROJECT_HOME), 'RESULTS', 'tables', 'pathway_conservation_results.csv')}", row.names=FALSE)
cat(sprintf("Wrote %d pathways to pathway_conservation_results.csv\\n", nrow(results)))
"""

    r_script_path = "/tmp/regenerate_pathways.R"
    with open(r_script_path, 'w') as f:
        f.write(r_script)

    # Try to run R
    try:
        result = subprocess.run(
            ['Rscript', r_script_path],
            capture_output=True, text=True, timeout=300
        )
        print(f"  R stdout: {result.stdout[-500:]}" if result.stdout else "  (no stdout)")
        if result.returncode != 0:
            print(f"  R stderr: {result.stderr[-500:]}")
            print("  Falling back to copying archived pathway results...")
            # Copy archived version as fallback
            archived = f"{OUTPUT_DIR}/archive/pathway_conservation_results.csv"
            if os.path.exists(archived):
                import shutil
                shutil.copy2(archived, f"{OUTPUT_DIR}/pathway_conservation_results.csv")
                print(f"  Copied archived pathway results (note: these may be stale)")
    except Exception as e:
        print(f"  R failed: {e}")
        print("  Copying archived pathway results...")
        archived = f"{OUTPUT_DIR}/archive/pathway_conservation_results.csv"
        if os.path.exists(archived):
            import shutil
            shutil.copy2(archived, f"{OUTPUT_DIR}/pathway_conservation_results.csv")


if __name__ == "__main__":
    regenerate_immune_gene_table()
    regenerate_pathway_table()
    print("\n=== Derived data regeneration complete ===")
