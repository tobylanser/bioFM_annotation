## scRNA Downstream

Current round-4 scRNA integration, comparison, annotation, and QC scripts retained in the minimal public tree.

Most important manuscript-facing scripts:

- `build_round4_global_h5ad.py`
- `build_global_integrated_h5ad.py`
- `subset_immune_from_global.py`
- `compare_ensembl_plus_evo2_vs_ensembl.py`
- `annotate_cell_types.py`
- `quantify_annotation_impact.py`
- `check_doublets_ambient.py`
- `plot_cluster_pathway_heatmap.py`

Important shell entry points:

- `run_build_round4_global_h5ad.sh`
- `run_build_global_integrated_h5ad.sh`
- `run_subset_immune_from_global.sh`
- `step130_run_round4_comparison.sh`

Purpose:

- build the integrated and immune-subset `.h5ad` objects
- compare Ensembl-only versus Ensembl+Evo2 references
- generate the current marker, QC, and functional-validation panels used in the manuscript

Excluded from the minimal public tree:

- older sample-specific wrappers
- obsolete comparison/count wrappers tied to earlier scratch layouts
