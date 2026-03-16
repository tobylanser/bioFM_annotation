## Analysis Figures

Current non-scRNA figure generation and derived-data logic retained in the minimal public tree.

Most important manuscript-facing scripts:

- `regenerate_all_figures.py`
- `regenerate_derived_data.py`
- `regenerate_evo2_consensus.py`
- `generate_improved_fig1a.py`
- `generate_fig2e_domains.py`
- `generate_fig3_immune_pathways.py`
- `generate_fig5_scrna_compact.py`

Important shell entry points:

- `step120_regenerate_all_figures.sh`
- `run_regenerate_evo2_consensus_slurm.sh`
- `run_diamond_sequence_identity.sh`

Purpose:

- regenerate manuscript-facing figures and derived summary tables
- rebuild the Evo2 consensus layer used by later analysis steps
- run the DIAMOND-based sequence-identity and pathway-support components used in the paper

Excluded from the minimal public tree:

- superseded figure-draft generators
- obsolete fix-up wrappers and older pathway rerun launchers
