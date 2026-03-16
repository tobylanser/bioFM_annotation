# Lamprey Annotation

This repository contains the manuscript source, analysis scripts, and pipeline utilities for the sea lamprey annotation project.

The current manuscript is built from:

- `sn-article-template/lamprey_sn.tex`
- `sn-article-template/lamprey_supplement.tex`

The current project-level migration and cleanup guide is:

- `GITHUB_MIGRATION_CHECKLIST.md`

The local publish workflow for keeping `public_repo_minimal/` in sync lives in:

- `PUBLIC_RELEASE_WORKFLOW.md`
- `repo_tools/sync_public_repo_minimal.sh`

Public update rule:

- when you make public-facing changes, run `repo_tools/sync_public_repo_minimal.sh`
- then commit and push from `public_repo_minimal/`

## Conceptual pipeline

```mermaid
flowchart LR
    A[Genome assembly and baseline annotation] --> B
    B{Discovery layer} --> B1[BRAKER]
    B --> B2[Evo2]
    B --> B3[ANNEVO benchmark]
    B1 --> C[Predicted coding loci and proteins]
    B2 --> C
    B3 --> C
    C --> D[Translation correction and filtering]
    D --> E[ESM-2 protein embeddings]
    E --> F[FAISS orthology assignment]
    F --> G[Consensus annotation and semantic rescue]
    G --> H[Evolutionary analyses]
    G --> I[UTR-aware scRNA reference]
    G --> J[Manuscript figures and tables]
```

## Repository layout

```text
lamprey_annotation/
├── README.md
├── containers.md
├── GITHUB_MIGRATION_CHECKLIST.md
├── PIPELINE_DOCUMENTATION.md
├── PUBLIC_RELEASE_WORKFLOW.md
├── envs/
│   ├── esm2_env.yml
│   ├── evo2_env.yml
│   └── star_env.yml
├── SCRIPTS/
│   ├── 01_evo2_pipeline/
│   ├── 02_braker_pipeline/
│   ├── 03_esm2_annotation/
│   ├── 04_orthogroups/
│   ├── 05_scrnaseq_downstream/
│   ├── 06_validation_stress_test/
│   ├── 07_analysis_figures/
│   ├── 08_statistics/
│   ├── 99_utils/
│   ├── analysis/
│   └── configs/
├── repo_tools/
│   └── sync_public_repo_minimal.sh
└── sn-article-template/
    ├── ANNEVO_RESPONSE_PLAN.md
    ├── COLLEAGUE_COMMENTS_LOG.md
    ├── lamprey_sn.tex
    ├── lamprey_supplement.tex
    ├── references.bib
    ├── sn-jnl.cls
    ├── bst/
    └── _template_reference/
```

Quick orientation:

- `SCRIPTS/`
  - primary pipeline and analysis code
- `envs/`
  - conda environment manifests and runtime notes
- `sn-article-template/`
  - manuscript and supplement source files
- `GITHUB_MIGRATION_CHECKLIST.md`
  - release-boundary, provenance, and GitHub-prep notes

## Current canonical script areas

- `SCRIPTS/01_evo2_pipeline/`
  - Evo2 launchers and environment setup
- `SCRIPTS/03_esm2_annotation/`
  - ESM-2 embedding and orthology annotation
- `SCRIPTS/05_scrnaseq_downstream/`
  - current manuscript scRNA analysis and figure logic
- `SCRIPTS/06_validation_stress_test/`
  - zebrafish benchmark, mkref/count wrappers, and some operational Evo2 steps
- `SCRIPTS/07_analysis_figures/`
  - non-scRNA figure regeneration and derived manuscript data
- `SCRIPTS/08_statistics/`
  - rescue-space, TF, and supplementary statistics
- `SCRIPTS/99_utils/`
  - shared utility scripts used across the pipeline

## Important caveat

This checkout is strong for manuscript replication from current intermediates, but it is not yet a fully closed soup-to-nuts infrastructure release.

The reconstructed BRAKER production layer now lives in:

- `SCRIPTS/02_braker_pipeline/`

The main remaining reproducibility gaps are earlier-stage provenance and a smaller number of still-HPC-bound scripts:

- exact Evo2 generation/probe provenance for the original raw call set
- some novel-Evo2 embedding/subsetting steps that still depend on scratch-era state
- a remaining long tail of legacy/debug wrappers that still hardcode Dartmouth HPC paths

## Environments

Environment manifests and notes live under:

- `envs/`

Current status:

- `envs/esm2_env.yml`
  - live conda export from the current HPC `esm2_env`
- `envs/evo2_env.yml`
  - live conda export from the current HPC `evo2_env`
- `envs/star_env.yml`
  - still provisional; no live export was available during the March 13, 2026 GitHub-prep audit
  - use `SCRIPTS/configs/star_env_backup.yml` as the backup-derived reference until a production export is captured

Container provenance notes live in:

- `containers.md`

Confirmed external lab-side assets currently used by the manuscript pipeline include:

- `/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/containers/pytorch_24.09.sif`
- `/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/containers/braker3_latest.sif`
- `/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/integration_global_2026-03-10/`
- `/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/validation_stress_test/withheld_rescue_benchmark/`

## External dependencies and side projects

- `GeneTEA/`
  - treat as external to this repository
  - it was developed for a class side project using these data and should not be part of the manuscript-facing or default public source tree here
  - if needed for reproduction, document it as a separate dependency rather than vendoring its nested repository into this one
- `class_projects/`
  - local-only quarantine area for side-project material, including the separated GeneTEA class project
  - do not treat it as part of the manuscript-facing repo boundary

## Recommended public repo boundary

If this directory is turned into the public GitHub repo, the default source tree should be:

- keep:
  - `SCRIPTS/`
  - `envs/`
  - `sn-article-template/` source files
  - `README.md`
  - `containers.md`
  - `GITHUB_MIGRATION_CHECKLIST.md`
- keep only if you explicitly want provenance in the public tree:
  - `SCRIPTS/archive_2026_02_10/`
  - selected small example outputs or tiny reference tables
- exclude by default:
  - `RESULTS/`
  - `GeneTEA/`
  - `class_projects/`
  - `RAW_BACKUP/`
  - local envs, local R libraries, logs, Overleaf bundles, and LaTeX build products

## Manuscript build

Build from `sn-article-template/` using the usual LaTeX/BibTeX sequence:

1. `pdflatex lamprey_sn.tex`
2. `bibtex lamprey_sn`
3. `pdflatex lamprey_sn.tex`
4. `pdflatex lamprey_sn.tex`

Repeat analogously for `lamprey_supplement.tex`.

## Path assumptions

Most canonical scripts now support shared path defaults through:

- `SCRIPTS/configs/lamprey_paths.sh`
- `SCRIPTS/configs/paths.py`

Those defaults preserve the current Dartmouth HPC layout, so existing runs here should continue to work unchanged unless you explicitly override the environment variables.

Some scripts still contain Dartmouth HPC-specific absolute paths under:

- `/dartfs-hpc/scratch/...`
- `/dartfs-hpc/rc/lab/...`
- `/optnfs/common/...`

Before public release, the remaining hardcoded legacy/debug paths should either be centralized into config variables or clearly marked as cluster-specific.
