# Comprehensive Infrastructure Replication Guide: Lamprey Annotation

This guide provides the full end-to-end technical blueprint for replicating the Lamprey Annotation project. It bridges the gap between the high-level manuscript logic and the cluster-level infrastructure requirements, while explicitly documenting remaining gaps in from-scratch reproducibility.

## Replication Audit Status
| Component | Audit Status | Notes |
| :--- | :--- | :--- |
| **Data Acquisition** | Fully specified | SRA fetch, Ensembl download, and BAM-to-FASTQ scripts are functional. |
| **Genome Masking** | Fully specified | RepeatModeler/RepeatMasker pipeline is complete. |
| **BRAKER Pipeline** | Fully specified | Reconstructed in `SCRIPTS/02_braker_pipeline` using production-validated scripts. |
| **Evo2 Discovery** | Uncertain provenance | Generation of original raw Evo2 calls from 7B weights has ambiguous parameters. |
| **ESM-2 Annotation** | Specified but depends on precomputed intermediates | Requires pre-calculated reference embeddings (Human, Zfish, etc). |
| **scRNA Reference** | Fully specified | The "Round 4" chain (mkref_v2, count_v2) is complete. |
| **Final Analysis** | Fully specified | `regenerate_all_figures.sh` acts as a master one-click launcher. |

## Confirmed Gaps & Risks
- **Evo2 Provenance**: The exact sequence of calls or one-off patches used during the initial 44k Evo2 prediction stage are not fully exposed in this checkout.
- **Novel Embedding Provenance**: The logic for subsetting and re-embedding novel Evo2 loci (`step109`, `step110`) depends on ephemeral scratch states that may be hard to replicate from absolute zero.
- **Cell Ranger Layout**: From-scratch reproduction depends on an external FASTQ layout derived from raw BAMs via `bamtofastq`, which is documented but requires specific directory orchestration.
- **Lab-side Runtime State**: Important active assets live under `/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/`, including containers, global integration outputs, and zebrafish validation products. These are now confirmed but still external to the repo.
- **Residual Path Debt**: Most manuscript-facing entry points now use shared path defaults, but a long tail of legacy/debug wrappers still contains hardcoded Dartmouth HPC paths.

---

## Phase 0: Raw Data Acquisition & Infrastructure Setup
* **`SCRIPTS/archive_2026_02_10/00_download_public.sh`**
  Uses `sra-tools` to download raw scRNA-seq FASTQs from NCBI SRA.
* **`SCRIPTS/archive_2026_02_10/step10_bamtofastq_job.sh`**
  **FASTQ Provenance:** Converts raw BAM files from internal repositories (`SC001_rawBAMfiles`) into the structured FASTQ layout required for Cell Ranger.
* **`SCRIPTS/archive_2026_02_10/step11_fetch_ensembl.sh`**
  Downloads the *P. marinus* reference genome and baseline GTF (Release 110) from Ensembl.
* **`SCRIPTS/archive_2026_02_10/01_mask_genome.sh`**
  Executes `RepeatModeler` and `RepeatMasker` for the required hard-masked genome.

## Phase 1: Environments & Dependencies
* **Singularity Containers (`/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/containers/`)**
  * `pytorch_24.09.sif`: Core container for Evo2/ESM-2.
  * `braker3_latest.sif`: Container for BRAKER3.
* **Shared path-config layer**
  * `SCRIPTS/configs/lamprey_paths.sh`
  * `SCRIPTS/configs/paths.py`
  * These provide backward-compatible Dartmouth HPC defaults for `PROJECT_HOME`, `PROJECT_SCRATCH`, `PROJECT_LAB`, `MINICONDA_PROFILE`, `CELLRANGER_BIN`, and container locations.
* **Confirmed lab-side runtime products**
  * `/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/integration_global_2026-03-10/`
    - contains `union_global.h5ad`, `ensembl_global.h5ad`, and integration metrics used by the round-4 scRNA path
  * `/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/validation_stress_test/withheld_rescue_benchmark/`
    - contains the current zebrafish withheld-rescue benchmark outputs referenced by the manuscript figure workflow
* **`SCRIPTS/01_evo2_pipeline/setup_evo2_env.sh`**
  Configures the `evo2_env` Conda environment.
* **`SCRIPTS/99_utils/download_evo2.sh`**
  Fetches the 7B Evo2 model weights.

## Phase 2: Fundamental Gene Discovery (BRAKER)
* **`SCRIPTS/02_braker_pipeline/01_star_align_evidence.sh`**
  Pooled STAR alignment step for transcriptional evidence used by the production BRAKER run.
* **`SCRIPTS/02_braker_pipeline/02_run_braker_production.sh`**
  Runs the production BRAKER3/BRAKER2 backbone in protein-plus-transcript evidence mode.
* **`SCRIPTS/02_braker_pipeline/03_embed_braker.sh`**
  Launches ESM-2 embedding of the BRAKER-derived protein set.
* **`SCRIPTS/02_braker_pipeline/03_run_esm2_braker.py`**
  Python-side embedding logic for the BRAKER models.
* **`SCRIPTS/02_braker_pipeline/04_faiss_braker.sh`**
  Launches FAISS-based semantic identity assignment for the BRAKER backbone.
* **`SCRIPTS/02_braker_pipeline/04_annotate_braker_orthology.py`**
  Performs the BRAKER orthology reconciliation and final semantic annotation step.

## Phase 3: Ab Initio Discovery (Evo2)
* **`SCRIPTS/06_validation_stress_test/stream_evo2_l40s.py`**
  Production engine for *ab initio* genomic feature prediction.
* **`SCRIPTS/01_evo2_pipeline/evo2_probe_parallel.sh`**
  SLURM launcher for distributed streaming inference.

## Phase 4: Semantic Identity (ESM-2 & FAISS)
* **`SCRIPTS/99_utils/run_esm2_inference.py`**
  Generates embeddings for the full predicted proteome.
* **`SCRIPTS/06_validation_stress_test/embed_fasta_esm2.py`**
  Operational script for embedding specific FASTA segments.
* **`SCRIPTS/07_analysis_figures/regenerate_evo2_consensus.py`**
  Master orthology script using multi-species FAISS search.
* **`SCRIPTS/06_validation_stress_test/annotate_novel_evo2_cosine.py`**
  Refines identities specifically for novel Evo2 additions using cosine similarity thresholds.
* **`SCRIPTS/archive/legacy_analysis/00_calc_thresholds.py`**
  Calculates the empirical null distribution used for the $S \ge 0.9627$ cutoff.

## Phase 5: Reference Consolidation (Round 4)
* **`SCRIPTS/06_validation_stress_test/step109_prep_novel_evo2.sh`**
  Operational script to isolate and format novel Evo2 loci for merging.
* **`SCRIPTS/06_validation_stress_test/step110_embed_novel_evo2.sh`**
  Operational SLURM script for embedding the refined novel subset.
* **`SCRIPTS/05_scrnaseq_downstream/fix_gtf_add_ensembl_mapping.py`**
  **CRITICAL:** Resolves the gene ID collision bottleneck for Cell Ranger.
* **`SCRIPTS/06_validation_stress_test/step113_mkref_v2.sh`**
  Compiles the "Round 4" hybrid Reference.

## Phase 6: Quantification & Stress Test
* **`SCRIPTS/06_validation_stress_test/step114_count_v2.sh`**
  Production `cellranger count` script for manuscript samples.
* **`SCRIPTS/06_validation_stress_test/step104h_run_withheld_rescue_benchmark.sh`**
  Operational script for the Zebrafish withheld-gene rescue validation.
* **`SCRIPTS/05_scrnaseq_downstream/compare_ensembl_plus_evo2_vs_ensembl.py`**
  Master comparative script for scRNA-seq metrics.

## Phase 7: Final Figure Generation
* **`SCRIPTS/07_analysis_figures/step120_regenerate_all_figures.sh`**
  The one-click production launcher for Figs 1-5.

---
### Conclusions on Reproducibility
This document provides a strong **Manuscript Replication Guide**—the analysis path from precomputed intermediates to final figures is fully specified and verifiable. However, a true **Infrastructure Replication Guide** (guaranteed soup-to-nuts regeneration from absolute zero) is still incomplete due to provenance gaps in the early Evo2 and some intermediate subsetting layers.

An important improvement since the initial audit is that most canonical scripts now support a shared path-config layer while retaining the live Dartmouth HPC paths as defaults. That reduces public-repo friction without breaking the current cluster workflow.

---

## First-pass GitHub Triage

This section is a practical cleanup map for repository publication. The goal is to separate what should be presented as the canonical pipeline from what should be retained only for provenance or moved clearly into archive status.

### Triage labels

- **Canonical**
  Active, manuscript-facing, should be easy to find in GitHub.
- **Legacy but keep**
  Not the main path anymore, but still useful for provenance, comparison, or one-off recovery.
- **Archive**
  Historical material that should not compete with the canonical path.

### Directory-level triage

| Path | Triage | Rationale |
| :--- | :--- | :--- |
| `SCRIPTS/01_evo2_pipeline/` | Canonical | Core Evo2 launch and environment setup live here, though wrappers should be pruned. |
| `SCRIPTS/03_esm2_annotation/` | Canonical | Current Ensembl embedding/annotation logic is active. |
| `SCRIPTS/05_scrnaseq_downstream/` | Canonical | Current manuscript scRNA logic lives here. |
| `SCRIPTS/06_validation_stress_test/` | Canonical | Active stress-test, mkref/count, and some production operational wrappers live here. |
| `SCRIPTS/07_analysis_figures/` | Canonical | Current figure regeneration lives here. |
| `SCRIPTS/08_statistics/` | Canonical | Current rescue-space, TF, and statistics scripts live here. |
| `SCRIPTS/99_utils/` | Canonical | Important shared utility layer, though some legacy/debug files still need pruning. |
| `SCRIPTS/configs/` | Canonical | Shared path/config layer now used by most manuscript-facing scripts. |
| `SCRIPTS/02_braker_pipeline/` | Canonical | Reconstructed production BRAKER path with transcript alignment, BRAKER run, ESM-2 embedding, and FAISS annotation. |
| `SCRIPTS/archive/` | Archive | Historical iterations; useful for provenance but should not appear as active code. |
| `SCRIPTS/archive_2026_02_10/` | Legacy but keep | Contains some production-provenance assets missing from active dirs, especially early data/BRAKER steps. |
| `SCRIPTS/04_integration/` | Legacy but keep | Present as a namespace, but not central to the current manuscript path. |

### `SCRIPTS/02_braker_pipeline/` triage

#### Canonical

- `01_star_align_evidence.sh`
- `02_run_braker_production.sh`
- `03_embed_braker.sh`
- `03_run_esm2_braker.py`
- `04_faiss_braker.sh`
- `04_annotate_braker_orthology.py`

### `SCRIPTS/01_evo2_pipeline/` triage

| Script | Triage | Notes |
| :--- | :--- | :--- |
| `setup_evo2_env.sh` | Canonical | Keep. |
| `evo2_probe_parallel.sh` | Canonical | Main active launcher mentioned throughout the guide. |
| `evo2_probe_array.sh` | Legacy but keep | Likely useful provenance, but overlaps with `parallel`. |
| `evo2_step2_probe.sh` | Legacy but keep | Name suggests older staging logic. |
| `local_evo2_l40s.py` | Legacy but keep | Local/prototype-style runner, not the clean canonical entry point. |
| `extract_proteins_pilot.py` | Archive | Pilot-oriented and likely superseded. |

### `SCRIPTS/06_validation_stress_test/` triage

#### Canonical

- `stream_evo2_l40s.py`
- `step105_run_evo2_streaming_lamprey.sh`
- `step109_prep_novel_evo2.sh`
- `step110_embed_novel_evo2.sh`
- `embed_fasta_esm2.py`
- `annotate_novel_evo2_cosine.py`
- `step113_mkref_v2.sh`
- `step114_count_v2.sh`
- `step104d_compare_masked_zebrafish.py`
- `step104d_run_masked_comparison.sh`
- `postprocess_masked_predictions.py`
- `compare_postprocessed_masked_genomic.py`
- `prepare_withheld_zebrafish_reference.py`
- `evaluate_withheld_zebrafish_rescue.py`
- `finalize_withheld_rescue_outputs.py`
- `generate_masked_benchmark_figure.py`
- `step104h_run_withheld_rescue_benchmark.sh`

#### Legacy but keep

- `annotate_all_evo2_cosine.py`
- `annotate_novel_evo2.py`
- `compare_masked_structural_recovery.py`
- `evo2_gff_to_gtf.py`
- `extract_evo2_proteins.py`
- `merge_evo2_gff.py`
- `merge_evo2_gffs.py`
- `step100_fetch_zebrafish.sh`
- `step100b_fetch_masked_zebrafish.sh`
- `step101_run_evo2_zebrafish_pilot.sh`
- `step101b_run_probe_only.sh`
- `step103_validate_pilot_vs_ensembl.py`
- `step104_run_evo2_zebrafish_full.sh`
- `step104_run_evo2_zebrafish_parallel.sh`
- `step104b_run_braker_zebrafish_full.sh`
- `step104b_run_evo2_streaming_zebrafish.sh`
- `step104c_run_braker_zebrafish_masked.sh`
- `step104c_run_evo2_streaming_zebrafish_masked.sh`
- `step104e_plot_masked_metrics.py`
- `step104e_run_plot.sh`
- `step104f_run_postprocessed_masked_benchmark.sh`
- `step104g_embed_compare_postprocessed.sh`
- `step106_merge_evo2_gtf.sh`
- `step107_mkref_v1_streaming.sh`
- `step108_count_v1_streaming.sh`
- `step112_filter_evo2_structural.py`
- `step112b_filter_evo2_cosine_hybrid.py`
- `write_postprocessed_masked_gtfs.py`

#### Archive / ignore in GitHub cleanup

- `activations_debug.log`
- `debug_evo2_shard0.sh`
- `job_evo2_full_embeddings.sh`
- `job_evo2_full_probe.sh`
- `job_evo2_zebrafish_pilot.sh`
- `rename_evo2_anndata.py`

### `SCRIPTS/99_utils/` triage

#### Canonical

- `calc_multispecies_scores.py`
- `clean_gtf_bounds.py`
- `consolidate_embeddings.py`
- `download_evo2.sh`
- `fetch_human_ref.py`
- `format_evo2_gtf.py`
- `generate_union_gtf.py`
- `install_annotation_libs.R`
- `install_r_packages.R`
- `run_esm2_inference.py`
- `sc_utils.py`
- `step7_merge_cons_annotations.py`
- `translate_robust.py`

#### Legacy but keep

- `annotate_braker_orthology.py`
- `annotate_evo2_orthology.py`
- `annotate_using_orthology.py`
- `calc_human_scores.py`
- `clean_union_gtf.py`
- `run_esm2_filtered.py`
- `translate_proteins.py`
- `verify_embedding_consistency.py`
- `verify_immune_genes.py`

#### Archive / debug

- `STATS_union_gtf.py`
- `cleanup_project.sh`
- `debug_gtf_parsing.py`
- `inspect_embeddings.py`

### `SCRIPTS/archive/` triage

Treat the entire directory as **Archive** by default.

Subsets worth mentioning in GitHub docs, but not surfacing as active code:

- `SCRIPTS/archive/legacy_analysis/00_calc_thresholds.py`
  - useful provenance for threshold derivation
- old scRNA compare/mkref/count scripts
  - useful to explain evolution of the pipeline, but not current
- old figure-generation scripts
  - keep only if they help explain manuscript history

### Highest-priority cleanup actions before GitHub

1. Make the canonical directories easy to discover.
   - especially `01`, `03`, `05`, `06`, `07`, `08`, `99_utils`
2. Move obvious non-code artifacts out of active script folders.
   - logs, debug shells, temporary helpers
3. Add a short README inside ambiguous directories.
   - especially `06_validation_stress_test/` and `99_utils/`
4. Decide whether `archive_2026_02_10/` stays in the public repo.
   - if yes, label it clearly as provenance
5. Export exact live env manifests for the active BRAKER, ESM-2, and Cell Ranger runtimes.
6. Finish documenting the shared path-config layer and identify any remaining active scripts that still require manual HPC path cleanup.

## Release-boundary audit from the current filesystem checkout

The current working tree is substantially cleaner than it was before the path-config pass, but the March 13, 2026 filesystem audit shows that this directory still contains a large amount of local runtime state that should not be treated as publishable source.

### Clearly local-only state

- `.venv/`
- `R_libs/`
- `.agent/`
- `.claude/`
- `logs/`
- many top-level `*.log` files from one-off cluster jobs
- LaTeX build products under `sn-article-template/`

These are now covered by `.gitignore` or should remain excluded from any GitHub migration.

### Large generated project outputs

- `RESULTS/data/`
- `RESULTS/figures/`
- `RESULTS/tables/`
- most binary intermediates such as `.h5ad`, `.pt`, `.dmnd`, and alignment files

These should be treated as release artifacts or regenerated outputs, not as default tracked source.

### Special-case directories needing an explicit decision

- `GeneTEA/`
  - confirmed external class-project side project; do not ship it as part of the manuscript-facing or default public repo for lamprey annotation
  - if needed, document it as a separate dependency
- `class_projects/`
  - local-only quarantine area for side projects; exclude it from the default lamprey manuscript repo
- `RAW_BACKUP/`
  - clearly archival/raw-state storage; should not ship in the public repo
- `archive_legacy/`
  - legacy manuscript state; keep only if you want historical provenance in the public tree

### Practical implication

Before initializing or attaching a GitHub remote, treat the repository boundary as:

- source and docs to keep:
  - `SCRIPTS/`
  - `envs/`
  - `sn-article-template/` source files and bibliography, but not local build products
  - `README.md`
  - `containers.md`
  - `GITHUB_MIGRATION_CHECKLIST.md`
- generated or local state to exclude by default:
  - `RESULTS/`
  - `GeneTEA/`
  - `class_projects/`
  - local libraries and virtual environments
  - cluster logs
  - release bundles
  - raw/backup archives

## Recommended public repo layout

The current best release target is a source-first repository, not a data dump. The recommended default public layout is:

- keep as the main public tree:
  - `SCRIPTS/`
  - `envs/`
  - `sn-article-template/` source files
  - `README.md`
  - `containers.md`
  - `GITHUB_MIGRATION_CHECKLIST.md`
- optionally keep for provenance:
  - `SCRIPTS/archive_2026_02_10/`
  - a very small curated subset of manuscript-facing example outputs
- exclude from the default repo:
  - `RESULTS/`
  - `GeneTEA/`
  - `RAW_BACKUP/`
  - local virtual environments and R libraries
  - scheduler logs and ad hoc local artifacts

## Current staging export

A first-pass source-first staging tree has been assembled at:

- `public_repo_staging/`

This staging tree includes the recommended core public material and intentionally excludes `RESULTS/`, `GeneTEA/`, raw backups, local environments, and most runtime/build artifacts. It still includes `SCRIPTS/archive_2026_02_10/` for provenance; that directory remains an explicit final-release decision point.

A leaner release candidate has also been assembled at:

- `public_repo_minimal/`

This variant removes `SCRIPTS/archive_2026_02_10/`, drops the bundled `SCRIPTS/bin/` helper, excludes class-project GeneTEA figure-side-project launchers, and removes a small number of obvious debug leftovers. If the goal is a cleaner default GitHub starting point rather than a provenance-heavy handoff, `public_repo_minimal/` is the better base.

After the follow-up pruning pass, `public_repo_minimal/` also removes many files already classified in this checklist as legacy/debug within `SCRIPTS/01_evo2_pipeline/`, `SCRIPTS/06_validation_stress_test/`, and `SCRIPTS/99_utils/`. It should now be treated as the preferred default base for a first public push.

---

## File-level Migration Checklist

This is the first-pass file-level cleanup map for moving the project into a public GitHub repository.

### Status labels

- `Keep as canonical`
  - active and should be easy to find in the public repo
- `Keep but mark legacy`
  - retain for provenance, but do not present as the default entry point
- `Move to archive`
  - historical or superseded enough that it should not stay in an active script directory
- `Leave out of GitHub`
  - logs, local artifacts, large intermediates, or machine-specific state
- `Needs reconstruction`
  - important enough to document, but currently incomplete or missing

### Repository root

| Path | Status | Notes |
| :--- | :--- | :--- |
| `sn-article-template/` | Keep as canonical | Active manuscript source. |
| `RESULTS/` | Leave out of GitHub or split | Keep only small exemplar outputs if desired; large figures/data should be curated or released elsewhere. |
| `overleaf_bundle/` | Keep but mark legacy | Useful export artifact, but not part of the scientific pipeline itself. |
| `overleaf_bundle.tar.gz` | Leave out of GitHub | Release artifact, not source. |
| `pipeline_scripts_and_envs.txt` | Keep but mark legacy | Provenance note, but superseded by this checklist. |
| `GITHUB_MIGRATION_CHECKLIST.md` | Keep as canonical | This should live in the public repo. |
| `README.md` | Keep as canonical | Repo-level entry point is now present and should continue to be expanded. |

### `SCRIPTS/01_evo2_pipeline/`

| Path | Status | Notes |
| :--- | :--- | :--- |
| `setup_evo2_env.sh` | Keep as canonical | Current environment bootstrap. |
| `evo2_probe_parallel.sh` | Keep as canonical | Best current top-level launcher. |
| `evo2_probe_array.sh` | Keep but mark legacy | Likely useful provenance, but overlaps with `parallel`. |
| `evo2_step2_probe.sh` | Keep but mark legacy | Older stage-specific wrapper. |
| `local_evo2_l40s.py` | Keep but mark legacy | Local/prototype runner. |
| `extract_proteins_pilot.py` | Move to archive | Pilot-only naming and likely superseded. |

### `SCRIPTS/03_esm2_annotation/`

| Path | Status | Notes |
| :--- | :--- | :--- |
| `step105_embed_ensembl.sh` | Keep as canonical | Active Ensembl embedding entry point. |
| `step106_annotate_ensembl_orthology.py` | Keep as canonical | Active orthology logic. |
| `job_annotate_ensembl.sh` | Keep but mark legacy | Wrapper, but not the conceptual source of truth. |
| `step102_annotate_zebrafish_esm2.py` | Keep but mark legacy | Useful for validation provenance. |

### `SCRIPTS/05_scrnaseq_downstream/`

#### Keep as canonical

- `build_round4_global_h5ad.py`
- `run_build_round4_global_h5ad.sh`
- `subset_immune_from_global.py`
- `run_subset_immune_from_global.sh`
- `compare_ensembl_plus_evo2_vs_ensembl.py`
- `step130_run_round4_comparison.sh`
- `annotate_cell_types.py`
- `quantify_annotation_impact.py`
- `check_doublets_ambient.py`
- `validate_and_prepare_cellranger_ref.sh`

#### Keep but mark legacy

- `plot_cluster_pathway_heatmap.py`
- `generate_scrna_benchmarking_fig.py`
- `deep_functional_analysis.py`
- `plot_curated_immune_genes.py`
- `plot_functional_umaps.py`
- `plot_known_markers_umap.py`
- `plot_novel_evo2_umaps.py`
- `plot_immune_pathways.py`
- `run_immune_pathway_analysis.py`
- `run_rescued_ensembl_pathway_analysis.py`
- `run_evo2_only_pathway_analysis.py`

#### Move to archive

- ad hoc exploratory scripts whose names start with `explore_`, `dump_`, or `extract_` unless they are explicitly cited in docs

### `SCRIPTS/06_validation_stress_test/`

#### Keep as canonical

- `stream_evo2_l40s.py`
- `step105_run_evo2_streaming_lamprey.sh`
- `step109_prep_novel_evo2.sh`
- `step110_embed_novel_evo2.sh`
- `embed_fasta_esm2.py`
- `annotate_novel_evo2_cosine.py`
- `step113_mkref_v2.sh`
- `step114_count_v2.sh`
- `step104d_compare_masked_zebrafish.py`
- `step104d_run_masked_comparison.sh`
- `postprocess_masked_predictions.py`
- `compare_postprocessed_masked_genomic.py`
- `prepare_withheld_zebrafish_reference.py`
- `evaluate_withheld_zebrafish_rescue.py`
- `finalize_withheld_rescue_outputs.py`
- `generate_masked_benchmark_figure.py`
- `step104h_run_withheld_rescue_benchmark.sh`

#### Keep but mark legacy

- `annotate_all_evo2_cosine.py`
- `annotate_novel_evo2.py`
- `compare_masked_structural_recovery.py`
- `evo2_gff_to_gtf.py`
- `extract_evo2_proteins.py`
- `merge_evo2_gff.py`
- `merge_evo2_gffs.py`
- `step100_fetch_zebrafish.sh`
- `step100b_fetch_masked_zebrafish.sh`
- `step101_run_evo2_zebrafish_pilot.sh`
- `step101b_run_probe_only.sh`
- `step103_validate_pilot_vs_ensembl.py`
- `step104_run_evo2_zebrafish_full.sh`
- `step104_run_evo2_zebrafish_parallel.sh`
- `step104b_run_braker_zebrafish_full.sh`
- `step104b_run_evo2_streaming_zebrafish.sh`
- `step104c_run_braker_zebrafish_masked.sh`
- `step104c_run_evo2_streaming_zebrafish_masked.sh`
- `step104e_plot_masked_metrics.py`
- `step104e_run_plot.sh`
- `step104f_run_postprocessed_masked_benchmark.sh`
- `step104g_embed_compare_postprocessed.sh`
- `step106_merge_evo2_gtf.sh`
- `step107_mkref_v1_streaming.sh`
- `step108_count_v1_streaming.sh`
- `step112_filter_evo2_structural.py`
- `step112b_filter_evo2_cosine_hybrid.py`
- `write_postprocessed_masked_gtfs.py`

#### Move to archive or leave out

- `activations_debug.log` → Leave out of GitHub
- `debug_evo2_shard0.sh` → Move to archive
- `job_evo2_full_embeddings.sh` → Move to archive
- `job_evo2_full_probe.sh` → Move to archive
- `job_evo2_zebrafish_pilot.sh` → Move to archive
- `rename_evo2_anndata.py` → Move to archive unless still required

### `SCRIPTS/07_analysis_figures/`

#### Keep as canonical

- `regenerate_evo2_consensus.py`
- `regenerate_derived_data.py`
- `extract_lamprey_proteins.py`
- `regenerate_all_figures.py`
- `beautify_all_figures.py`
- `step120_regenerate_all_figures.sh`
- `generate_true_fig1a_twilight_zone.py`

#### Keep but mark legacy

- `generate_fig4_panels_v2.py`
- `generate_fig4_panels.py`
- `generate_fig4_scrna_seq.py`
- `generate_fig4_redesign.py`
- `generate_fig4_optimized.py`
- `generate_fig5_scrna_compact.py`
- `generate_figure1_schematic.py`
- `step121_fix_figures.sh`

#### Move to archive

- one-off script variants that correspond to abandoned panel layouts rather than current figures

### `SCRIPTS/08_statistics/`

| Path | Status | Notes |
| :--- | :--- | :--- |
| `build_full_rescue_space.py` | Keep as canonical | Active rescue-space logic. |
| `generate_top_rescued_genes_table.py` | Keep as canonical | Active supplement-table generator. |
| `analyze_rescue_cloud_enrichment.py` | Keep as canonical | Current enrichment logic. |
| `analyze_tf_conservation.py` | Keep as canonical | Current TF analysis. |
| `scrna_gene_family_expansion.py` | Keep as canonical | Current Supplementary Table S3 source. |

### `SCRIPTS/99_utils/`

#### Keep as canonical

- `calc_multispecies_scores.py`
- `clean_gtf_bounds.py`
- `consolidate_embeddings.py`
- `download_evo2.sh`
- `fetch_human_ref.py`
- `format_evo2_gtf.py`
- `generate_union_gtf.py`
- `install_annotation_libs.R`
- `install_r_packages.R`
- `run_esm2_inference.py`
- `sc_utils.py`
- `step7_merge_cons_annotations.py`
- `translate_robust.py`

#### Keep but mark legacy

- `annotate_braker_orthology.py`
- `annotate_evo2_orthology.py`
- `annotate_using_orthology.py`
- `calc_human_scores.py`
- `clean_union_gtf.py`
- `run_esm2_filtered.py`
- `translate_proteins.py`
- `verify_embedding_consistency.py`
- `verify_immune_genes.py`

#### Move to archive

- `STATS_union_gtf.py`
- `cleanup_project.sh`
- `debug_gtf_parsing.py`
- `inspect_embeddings.py`

### `SCRIPTS/archive/` and `SCRIPTS/archive_2026_02_10/`

| Path | Status | Notes |
| :--- | :--- | :--- |
| `SCRIPTS/archive/` | Keep but clearly archive | Provenance only. Should not compete with canonical scripts. |
| `SCRIPTS/archive_2026_02_10/` | Keep but clearly archive | Especially important for raw-data provenance and older production history. |

### Special cases requiring manual decisions

| Item | Recommended status | Reason |
| :--- | :--- | :--- |
| `SCRIPTS/02_braker_pipeline/` | Keep as canonical | Reconstructed production BRAKER layer. |
| `.sif` container paths referenced in scripts | Document only or reconstruct | Do not upload raw images; provide provenance or build recipe. |
| top-level env exports | Keep as canonical | `envs/esm2_env.yml` and `envs/evo2_env.yml` are now live conda exports; `envs/star_env.yml` remains provisional until a production export is captured. |
| top-level `README.md` | Keep as canonical | Already added; continue refining as the public entry point. |
| `SCRIPTS/configs/lamprey_paths.sh` | Keep as canonical | Shared shell-side path defaults for backward-compatible HPC runs. |
| `SCRIPTS/configs/paths.py` | Keep as canonical | Shared Python-side path defaults for backward-compatible HPC runs. |

### Minimum next cleanup pass

If you want a fast first GitHub cleanup, do these in order:

1. Export exact live env YAMLs / lockfiles from the production runtimes
2. Add short directory READMEs where intent is still ambiguous
3. Add container provenance docs
4. Move obvious logs/debug artifacts out of active script folders
5. Mark `archive/` and `archive_2026_02_10/` clearly as provenance
6. Finish documenting the shared path-config layer and list the remaining legacy/debug scripts that still hardcode HPC paths
