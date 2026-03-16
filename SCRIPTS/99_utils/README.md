# `99_utils`

This directory contains shared helper scripts used across multiple pipeline stages.

It is not a pure library layer. It currently mixes:

1. active utility code used by the manuscript pipeline
2. older helper scripts retained for provenance
3. debug / inspection utilities

## Current canonical utilities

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

## Use with caution

The following classes of files are present here but should not be treated automatically as canonical:

- alternate orthology annotators
- debug parsers
- inspection scripts
- older translation helpers

For public-repo cleanup, consult `GITHUB_MIGRATION_CHECKLIST.md`.
