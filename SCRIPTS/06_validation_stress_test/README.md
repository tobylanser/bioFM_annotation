# `06_validation_stress_test`

This directory mixes three related but distinct roles:

1. zebrafish masked-genome stress-test benchmarking
2. operational Evo2/manuscript support scripts that were developed alongside validation
3. scRNA reference-generation wrappers such as `mkref` and `count`

## Current canonical scripts

The most important manuscript-facing scripts here are:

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
- `step104c_run_evo2_streaming_zebrafish_masked.sh`
- `postprocess_masked_predictions.py`
- `compare_postprocessed_masked_genomic.py`
- `prepare_withheld_zebrafish_reference.py`
- `evaluate_withheld_zebrafish_rescue.py`
- `finalize_withheld_rescue_outputs.py`
- `generate_masked_benchmark_figure.py`
- `step104h_run_withheld_rescue_benchmark.sh`

Active ANNEVO benchmark scaffolding also lives here:

- `postprocess_annevo_predictions.py`
- `annotate_lamprey_semantic_consensus.py`
- `compare_postprocessed_masked_genomic_plus_annevo.py`
- `compare_masked_structural_recovery.py`
- `step104i_run_annevo_zebrafish_masked.sh`
- `step104j_postprocess_annevo_masked.sh`
- `step104k_run_annevo_masked_comparison.sh`
- `step104l_run_annevo_lamprey.sh`
- `step104m_postprocess_annevo_lamprey.sh`
- `step104n_embed_annevo_lamprey.sh`
- `step104o_annotate_annevo_lamprey.sh`
- `step104p_submit_annevo_lamprey_semantic_chain.sh`

## Caution

This directory also contains:

- historical wrappers
- pilot scripts
- debug artifacts
- earlier `v1` mkref/count logic

Do not assume every file here is part of the current canonical pipeline.

Use `GITHUB_MIGRATION_CHECKLIST.md` for the current triage status.
