# Lamprey Annotation

This repository contains the manuscript source, analysis scripts, and release tooling for the sea lamprey annotation project.

## Start here

- Manuscript: `sn-article-template/lamprey_sn.tex`
- Supplement: `sn-article-template/lamprey_supplement.tex`
- Pipeline notes: `PIPELINE_DOCUMENTATION.md`
- GitHub cleanup and release boundary: `GITHUB_MIGRATION_CHECKLIST.md`
- Public sync workflow: `PUBLIC_RELEASE_WORKFLOW.md`
- Public sync script: `repo_tools/sync_public_repo_minimal.sh`

If you maintain the live working tree, run `repo_tools/sync_public_repo_minimal.sh` after public-facing changes, then commit and push from `public_repo_minimal/`.

## Pipeline at a glance

1. Build candidate gene models from the lamprey assembly with BRAKER and Evo2.
2. Translate, clean, and filter predicted coding loci.
3. Embed proteins with ESM-2 and assign homologs with FAISS-based searches.
4. Merge structural, homology, and annotation evidence into a consensus annotation set.
5. Use that consensus set for comparative analyses, scRNA reference construction, and manuscript figures.

## Project map

- `SCRIPTS/`
  Primary pipeline and analysis code.
- `SCRIPTS/01_evo2_pipeline/`
  Evo2 launchers and environment setup.
- `SCRIPTS/02_braker_pipeline/`
  BRAKER production and reconstruction scripts.
- `SCRIPTS/03_esm2_annotation/`
  ESM-2 embedding, homology, and annotation logic.
- `SCRIPTS/05_scrnaseq_downstream/`
  scRNA analysis, annotation benchmarking, and figure generation.
- `SCRIPTS/06_validation_stress_test/`
  Zebrafish benchmark, Cell Ranger wrappers, and validation utilities.
- `SCRIPTS/07_analysis_figures/`
  Figure regeneration and derived manuscript tables.
- `SCRIPTS/08_statistics/`
  Rescue-space, TF, and supplementary statistics.
- `envs/`
  Environment manifests and runtime notes.
- `sn-article-template/`
  Manuscript, supplement, bibliography, and response-tracking files.

## License

- Original code and repository-authored utility text are released under the MIT License; see `LICENSE`.
- The manuscript and supplement source for the paper, including manuscript prose and bibliography content in `sn-article-template/`, are not covered by the MIT License and remain under separate author-controlled rights unless released under separate terms.
- Bundled third-party template and style files retain their original notices and licenses; see `THIRD_PARTY_LICENSES.md`.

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

## Maintainer release notes

Use the public repo as a minimal source release.

- Keep: `SCRIPTS/`, `envs/`, `sn-article-template/`, `README.md`, `containers.md`, `GITHUB_MIGRATION_CHECKLIST.md`
- Optional provenance: `SCRIPTS/archive_2026_02_10/`, selected small reference tables
- Exclude: `RESULTS/`, `GeneTEA/`, `class_projects/`, `RAW_BACKUP/`, local envs, logs, Overleaf bundles, and LaTeX build products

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
