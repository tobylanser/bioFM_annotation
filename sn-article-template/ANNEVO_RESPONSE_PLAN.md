# ANNEVO Response Plan

This document tracks how to respond to the newly published ANNEVO paper in the lamprey manuscript.

- Local paper: [../ANNEVO.pdf](../ANNEVO.pdf)
- Current manuscript: [lamprey_sn.tex](./lamprey_sn.tex)
- Goal: differentiate the lamprey paper clearly, avoid overclaiming on generic sequence-only annotation novelty, and decide whether to add an ANNEVO benchmark figure.

## 1. Situation Summary

ANNEVO is a strong new paper on evidence-free, ab initio gene annotation from genomic sequence. It overlaps with our work at the level of sequence-driven gene structure prediction and broad "foundation model for annotation" framing.

It does **not** fully overlap with the central contribution of the lamprey paper, which is:

- decoupling gene discovery from gene identity
- semantic orthology assignment with ESM-2 embeddings
- rescue of loci not confidently recoverable by alignment
- evolutionary stratification across vertebrate and outgroup anchors
- downstream biological validation using scRNA-seq reference construction and immune interpretation

The immediate risk is therefore not that the manuscript is invalid, but that the current framing could make it sound more similar to ANNEVO than it really is.

## 2. Core Positioning

### What ANNEVO owns

- evidence-free ab initio gene structure prediction as a modern deep learning problem
- broad cross-clade benchmarking
- comparisons against Augustus, Helixer, Tiberius, GeneMark-ETP, and BRAKER3
- speed/memory claims for a practical annotation engine
- refinement of existing reference annotations

### What our paper should own

- structure alone is not enough in deeply divergent genomes
- semantic identity assignment is the missing layer after gene discovery
- structural rescue can recover homologous relationships when pairwise alignment fails
- the value of improved annotation should be shown in downstream biology, not only in structural metrics
- UTR-aware reference construction is essential for scRNA-seq usability

### Recommended one-sentence positioning

Recent sequence-only annotation models such as ANNEVO strengthen the case that gene structure can often be predicted directly from genomic sequence, but our contribution addresses the next unsolved problem in divergent genomes: assigning biological identity to those predicted loci and making the resulting annotation usable for downstream evolutionary and single-cell analyses.

## 3. Recommended Text Changes

### Priority 1: must-do framing edits

### Introduction

- Add ANNEVO alongside Helixer and Tiberius as a current example of progress in sequence-only structural annotation.
- Explicitly state that accurate gene structure prediction does not by itself solve:
  - orthology assignment
  - evolutionary placement
  - downstream interpretability
- Reframe the novelty claim away from "foundation models can annotate genes" and toward:
  - hybrid discovery + semantic assignment
  - annotation rescue in deep divergence
  - downstream biological utility

### Discussion

- Add a short paragraph on concurrent progress in evidence-free gene structure prediction.
- State clearly that ANNEVO addresses ab initio structure prediction, whereas this paper addresses:
  - identity assignment
  - alignment-dark rescue
  - evolutionary interpretation
  - scRNA usability
- Avoid defensive wording. Frame ANNEVO as complementary.

### Limitations

- Acknowledge that ANNEVO is now an important external baseline for sequence-only structure prediction.
- State that direct benchmarking against ANNEVO is now a natural next step.

### Priority 2: likely text edits

### Abstract

- Consider lightly reducing generic "foundation models for annotation" emphasis.
- Preserve the core contribution:
  - semantic rescue
  - no-detectable-human-match loci
  - downstream scRNA improvement

### Title

- Current title is still defensible because it emphasizes "annotation blind spots in divergent genomes."
- No change needed unless we decide the introduction/discussion still feels too close to a generic structure-paper framing.

### Priority 3: optional text edits

### Methods

- If we run an ANNEVO benchmark, add a short subsection describing:
  - ANNEVO version
  - transcript convention
  - decoding/output handling
  - whether only longest coding transcript is used
  - how ANNEVO outputs are converted into the semantic assignment pipeline

## 4. Comparison Strategy

The comparison should be designed so we do **not** pretend that ANNEVO and the full lamprey pipeline solve the same problem.

### Fair comparison layers

#### Layer A: structure-only benchmark

Compare discovery engines directly:

- BRAKER2
- Evo2
- ANNEVO

Readouts:

- exon-level precision/recall/F1
- gene-level precision/recall/F1
- BUSCO
- overlap with Ensembl backbone

This is where ANNEVO is most likely to look strong.

#### Layer B: structure plus semantic assignment

Pass each structure source through the same downstream protein-processing and semantic pipeline:

- translation correction
- ESM-2 embedding
- FAISS assignment
- multispecies scoring

Readouts:

- named ortholog assignment rate
- unique named ortholog groups
- number of loci entering rescue space
- number of no-detectable-human-match loci with strong structural support
- recovery of specific immune/developmental genes of interest

This is where our framework should differentiate more clearly.

#### Layer C: downstream utility benchmark

Use the resulting annotation in a downstream test relevant to the manuscript.

Possible readouts:

- number of genes retained in UTR-aware scRNA reference
- DEG concordance relative to baseline
- rescued-marker burden in immune clusters
- marker recovery for VLRA+/VLRB+ programs
- whether cluster interpretation improves without major embedding distortion

Important fairness note:

- ANNEVO currently annotates the longest coding transcript only and is not designed around UTR-aware scRNA references.
- Therefore, scRNA is a downstream usability test, not a pure structure benchmark.

## 5. Figure Plan

### Recommended default

Only add a new or expanded ANNEVO comparison figure if the benchmark is clean, fair, and clearly supports the revised manuscript story.

If the analysis is incomplete or ambiguous, use text-only differentiation in the Discussion and avoid a rushed figure.

### Best figure option if benchmark is successful

### Expand the current validation figure rather than adding a disconnected new figure

Proposed revised validation figure:

- **Panel A:** hard-masked zebrafish structure benchmark
  - BRAKER2 vs Evo2 vs ANNEVO
  - exon/gene/BUSCO summary
- **Panel B:** lamprey structural catalog comparison
  - counts contributed by Ensembl baseline, Evo2 additions, ANNEVO additions, and overlaps
- **Panel C:** semantic rescue benchmark
  - named ortholog rate
  - rescue-space yield
  - no-detectable-human-match recovery
- **Panel D:** downstream usability
  - scRNA marker recovery or rescued-marker burden

This would make the message:

- ANNEVO may improve raw structure prediction
- our main contribution is the semantic and downstream layer

### Alternative figure option

If the full benchmark is too much, add a compact comparison panel or table in the supplement:

- discovery-engine comparison only
- no attempt to force ANNEVO into the whole scRNA story

That still lets us cite ANNEVO responsibly without overextending.

## 6. Decision Rules

### If ANNEVO is clearly better on raw structure and not better downstream

- keep the benchmark
- emphasize complementarity
- strengthen the "structure is not enough" argument

### If ANNEVO plus our semantic layer is strongest overall

- this is actually an excellent outcome
- reposition the paper as discovery-engine-agnostic
- claim that the semantic rescue layer remains necessary even with best-in-class structure models

### If ANNEVO is hard to run fairly or results are inconclusive

- do not force a weak main-text figure
- address ANNEVO in Introduction, Discussion, and Limitations
- note direct benchmarking as future work or supplement-only work

## 7. Priority List

### P0: immediate framing protection

1. Update the Introduction to mention ANNEVO and sharpen the distinction between structure prediction and semantic annotation.
2. Add a short Discussion paragraph positioning ANNEVO as complementary progress in sequence-only structure prediction.
3. Add a Limitations note that ANNEVO is now a relevant external baseline.

### P1: benchmark feasibility

1. Determine whether ANNEVO can be run on:
   - lamprey
   - hard-masked zebrafish
2. Determine output format compatibility with our downstream pipeline.
3. Confirm whether transcript conventions make scRNA comparison unfair or only partially interpretable.

### P2: minimal useful comparison

1. Run structure-only comparison on zebrafish.
2. Run structure plus semantic assignment comparison on lamprey.
3. Decide whether the results are strong enough for a main-text figure.

### P3: best-case comparison

1. Build a full ANNEVO -> ESM-2/FAISS -> rescue-space pipeline branch.
2. Quantify named ortholog rate and no-match rescue recovery.
3. Test downstream scRNA utility if technically feasible.
4. Test ANNEVO explicitly as a replacement for Evo2 in the discovery/rescue stage while keeping the current Ensembl-anchored UTR-aware scRNA reference unchanged.

### P4: manuscript packaging

1. Revise text after benchmark results are known.
2. Add figure or supplementary comparison if warranted.
3. Update title/abstract only if needed after reframing.

## 8. Concrete Tasks

### Text tasks

- [x] Add ANNEVO citation and framing sentence in Introduction
- [x] Add explicit "structure does not solve identity" sentence in Introduction
- [x] Add ANNEVO differentiation paragraph in Discussion
- [x] Add ANNEVO baseline acknowledgment in Limitations

### Analysis tasks

- [x] Locate/install ANNEVO code and dependencies
- [x] Run ANNEVO on hard-masked zebrafish benchmark
- [x] Run ANNEVO on lamprey genome
- [x] Convert ANNEVO output into protein/annotation forms compatible with the semantic layer
- [x] Prepare ANNEVO lamprey semantic-rescue scripts
- [x] Run ANNEVO lamprey proteins through ESM-2 embedding
- [x] Run ANNEVO lamprey semantic assignment against the standard reference panel
- [x] QC the initial ANNEVO semantic CSV and patch source-selection bias in the semantic annotator
- [ ] Compare ortholog naming and rescue-space counts against refreshed Evo2/BRAKER2

### Figure tasks

- [ ] Decide whether ANNEVO comparison belongs in main text or supplement
- [ ] Draft revised validation figure layout
- [ ] Generate candidate comparison panel(s)
- [ ] Evaluate whether scRNA downstream comparison is fair enough to include

## 9. Open Questions

- Can ANNEVO be executed quickly enough to support a serious benchmark before submission?
- Does ANNEVO require any postprocessing that makes direct comparison to Evo2/BRAKER2 tricky?
- Can ANNEVO outputs be merged into a UTR-aware scRNA reference at all, or only into the structural catalog?
- Will ANNEVO materially improve named ortholog recovery once passed through our semantic layer, or only raw structure quality?
- Is the cleanest story a benchmark against ANNEVO, or a text-based repositioning with ANNEVO acknowledged as concurrent work?

## 10. P1 Feasibility Findings

These findings were checked against the public ANNEVO repository and the current Dartmouth HPC project state.

### Official ANNEVO code status

- Public repo: `https://github.com/xjtu-omics/ANNEVO`
- Local clone: [../external/ANNEVO](../external/ANNEVO)
- Current public repo version observed: `v2.2.2`
- License status: non-commercial academic use only

### Runtime feasibility

- ANNEVO ships pretrained models directly in the repo.
- Local model directory exists:
  - [../external/ANNEVO/ANNEVO_model](../external/ANNEVO/ANNEVO_model)
- Relevant model for the current benchmark:
  - `ANNEVO_Vertebrate_other.pt`
- CLI entry points are present and runnable:
  - `annotation.py`
  - `prediction.py`
  - `decoding.py`
- The lower-level `prediction.py --help` entry point opens cleanly on the current HPC software stack, so dependency resolution appears tractable rather than blocked.

### Taxonomic coverage

- ANNEVO's `train_class.txt` includes:
  - `Hyperoartia`
  - `Actinopteri`
- Therefore:
  - sea lamprey is not obviously out-of-distribution at the class level
  - zebrafish is not obviously out-of-distribution at the class level

### Output compatibility

- ANNEVO writes `gene`, `mRNA`, `exon`, and `CDS` features to `GFF`.
- It emits one transcript per gene (`.t1`), consistent with the paper's longest-transcript convention.
- This is compatible in principle with our downstream semantic layer, but requires a small postprocessing bridge analogous to the existing masked-zebrafish postprocessor.

### Zebrafish benchmark status

- The hard-masked zebrafish benchmark is effectively ready to use under the lab path:
  - masked genome exists
  - BRAKER masked outputs exist
  - Evo2 masked outputs exist
  - postprocessed protein catalogs exist
  - withheld rescue benchmark outputs exist
- Confirmed benchmark roots:
  - `/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/validation_stress_test`
  - `/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/validation_stress_test/masked_postprocessed`
  - `/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/validation_stress_test/withheld_rescue_benchmark`
- Initial ANNEVO benchmark scaffolding has been added:
  - [../SCRIPTS/06_validation_stress_test/step104i_run_annevo_zebrafish_masked.sh](../SCRIPTS/06_validation_stress_test/step104i_run_annevo_zebrafish_masked.sh)
  - [../SCRIPTS/06_validation_stress_test/postprocess_annevo_predictions.py](../SCRIPTS/06_validation_stress_test/postprocess_annevo_predictions.py)
  - [../SCRIPTS/06_validation_stress_test/step104j_postprocess_annevo_masked.sh](../SCRIPTS/06_validation_stress_test/step104j_postprocess_annevo_masked.sh)
  - [../SCRIPTS/06_validation_stress_test/compare_postprocessed_masked_genomic_plus_annevo.py](../SCRIPTS/06_validation_stress_test/compare_postprocessed_masked_genomic_plus_annevo.py)
  - [../SCRIPTS/06_validation_stress_test/step104k_run_annevo_masked_comparison.sh](../SCRIPTS/06_validation_stress_test/step104k_run_annevo_masked_comparison.sh)

### Lamprey benchmark status

- The downstream lamprey annotation tables are present, including:
  - `/dartfs-hpc/scratch/f007z2t/lamprey_annotation/final_annotation/evo2_consensus_annotation.csv`
- The Ensembl lamprey GTF is present locally:
  - [../data/genomes/Petromyzon_marinus.Pmarinus_7.0.110.gtf](../data/genomes/Petromyzon_marinus.Pmarinus_7.0.110.gtf)
- A valid release-matched lamprey genome FASTA is present at:
  - `/dartfs-hpc/scratch/f007z2t/lamprey_annotation/genome.clean.fasta`
- Lamprey ANNEVO runner scaffolding has been added:
  - [../SCRIPTS/06_validation_stress_test/step104l_run_annevo_lamprey.sh](../SCRIPTS/06_validation_stress_test/step104l_run_annevo_lamprey.sh)
  - [../SCRIPTS/06_validation_stress_test/step104m_postprocess_annevo_lamprey.sh](../SCRIPTS/06_validation_stress_test/step104m_postprocess_annevo_lamprey.sh)
- Lamprey ANNEVO structure jobs completed cleanly:
  - `7717444`: ANNEVO lamprey inference
  - `7717445`: ANNEVO lamprey postprocessing
- Resulting outputs now exist:
  - `/dartfs-hpc/scratch/f007z2t/lamprey_annotation/annevo_lamprey/annevo_lamprey.gff`
  - `/dartfs-hpc/scratch/f007z2t/lamprey_annotation/annevo_lamprey_postprocessed/annevo_lamprey.gtf`
  - `/dartfs-hpc/scratch/f007z2t/lamprey_annotation/annevo_lamprey_postprocessed/annevo_lamprey.transcripts.fa`
  - `/dartfs-hpc/scratch/f007z2t/lamprey_annotation/annevo_lamprey_postprocessed/annevo_lamprey.proteins.fa`
- Lamprey semantic-assignment scaffolding is now prepared:
  - [../SCRIPTS/06_validation_stress_test/annotate_lamprey_semantic_consensus.py](../SCRIPTS/06_validation_stress_test/annotate_lamprey_semantic_consensus.py)
  - [../SCRIPTS/06_validation_stress_test/step104n_embed_annevo_lamprey.sh](../SCRIPTS/06_validation_stress_test/step104n_embed_annevo_lamprey.sh)
  - [../SCRIPTS/06_validation_stress_test/step104o_annotate_annevo_lamprey.sh](../SCRIPTS/06_validation_stress_test/step104o_annotate_annevo_lamprey.sh)
  - [../SCRIPTS/06_validation_stress_test/step104p_submit_annevo_lamprey_semantic_chain.sh](../SCRIPTS/06_validation_stress_test/step104p_submit_annevo_lamprey_semantic_chain.sh)
- Lamprey semantic jobs completed:
  - `7717815`: ANNEVO lamprey ESM-2 embedding
  - `7717816`: ANNEVO lamprey semantic annotation
- Resulting semantic outputs now exist:
  - `/dartfs-hpc/scratch/f007z2t/lamprey_annotation/esm2_results/annevo_lamprey_embeddings.pt`
  - `/dartfs-hpc/scratch/f007z2t/lamprey_annotation/final_annotation/annevo_lamprey_consensus_annotation.csv`
- Initial QC on the first semantic CSV exposed an important annotation-rule problem:
  - the first version of [../SCRIPTS/06_validation_stress_test/annotate_lamprey_semantic_consensus.py](../SCRIPTS/06_validation_stress_test/annotate_lamprey_semantic_consensus.py)
    assigned `Human` first whenever the human cosine cleared threshold
  - this was too permissive because many proteins had even stronger Zebrafish or
    Shark hits, but were still labeled `Human`
  - the result was an implausibly high `High`-confidence rate (`12,716 / 12,971`,
    `98.0%`) and a heavily Human-skewed source mix (`12,363` Human assignments)
- Motivation for the patch:
  - the ANNEVO branch should be judged on real semantic recoverability, not on
    source-order bias in the consensus code
  - overcalling Human names would make ANNEVO look artificially decisive and
    would not be a fair comparison to the refreshed Evo2/BRAKER branches
- The semantic annotator was patched and rerun in place:
  - it now chooses the best vertebrate hit by score across Human, Zebrafish, and Shark
  - borderline wins are downgraded to `Medium` when the top vertebrate score
    barely beats the runner-up
  - original permissive CSV retained for provenance:
    `/dartfs-hpc/scratch/f007z2t/lamprey_annotation/final_annotation/annevo_lamprey_consensus_annotation.pre_scorefix_20260317.csv`
  - corrected rerun job:
    `7719467`
- Corrected semantic summary:
  - `High`: `10,938 / 12,971` (`84.3%`)
  - `Medium`: `2,031`
  - `Low`: `2`
  - source mix:
    - `Shark`: `5,398`
    - `Zebrafish`: `4,630`
    - `Human`: `2,834`
    - `Lamprey_Ensembl`: `107`
- Practical interpretation:
  - the ANNEVO structure and embedding outputs look technically sound
  - the corrected semantic CSV is now plausible enough to compare downstream
  - however, many assignments remain close across vertebrate anchors, so the
    `Medium` class should be retained rather than collapsed into `High`

### scRNA comparison fairness

- ANNEVO is not designed to produce UTR-aware references and follows a longest-transcript coding model.
- Therefore:
  - structure-only comparison is fair
  - semantic-assignment comparison is fair with postprocessing
  - direct scRNA reference comparison is only partially fair and should be framed as downstream usability, not pure annotation accuracy
- Current project status:
  - the refreshed Ensembl+Evo2 scRNA branch is now complete and stable enough for manuscript use
  - ANNEVO remains acknowledged in the manuscript text, but not yet promoted into a main figure pending the fully refreshed hard-masked zebrafish benchmark

### Practical verdict

- **Zebrafish ANNEVO benchmark:** feasible now
- **Lamprey structure benchmark:** feasible now
- **Lamprey semantic benchmark:** feasible now, with initial QC and bias correction completed
- **Lamprey scRNA benchmark:** possible only as a limited downstream usability test

## 11. Immediate Recommendation After P1

The shortest serious path is:

1. Run ANNEVO on hard-masked zebrafish with `ANNEVO_Vertebrate_other.pt`.
2. Compare structure metrics against the existing BRAKER2 and Evo2 masked outputs.
3. Build a small ANNEVO postprocessor that converts ANNEVO `GFF` to transcript/protein catalogs.
4. Only then decide whether to run the full lamprey ANNEVO branch.

This keeps the first benchmark fair, fast, and low-risk. It also answers the most important immediate question: whether ANNEVO materially changes the structure-only validation story.

## 12. Active Slurm Benchmark Chain

Current masked-zebrafish ANNEVO chain:

- `7702370`: ANNEVO masked inference
- `7702371`: ANNEVO postprocessing and postprocessed genomic overlap metrics
- `7703607`: ANNEVO-aware comparison job

Current lamprey ANNEVO chain:

- `7703949`: ANNEVO lamprey inference
- `7703950`: ANNEVO lamprey postprocessing

The final comparison job is configured to:

1. add `ANNEVO (Masked)` to the raw exon-level benchmark
2. embed ANNEVO postprocessed proteins with ESM-2
3. add `ANNEVO (post-processed)` to the structural-recovery comparison
4. generate `fig4_zebrafish_validation_summary_plus_annevo.png`

Expected outputs:

- `validation_stress_test/annevo_masked_comparison/masked_stress_test_metrics.csv`
- `validation_stress_test/annevo_masked_comparison/masked_structural_recovery_summary.csv`
- `validation_stress_test/annevo_masked_comparison/masked_postprocessed_structural_recovery.png`
- `validation_stress_test/annevo_masked_comparison/fig4_zebrafish_validation_summary_plus_annevo.png`

## 12. Working Recommendation

Proceed in two phases:

1. **Immediate manuscript protection**
   - revise Introduction, Discussion, and Limitations now
   - do not wait for a benchmark to fix positioning

2. **Rapid ANNEVO benchmark triage**
   - run a minimal fair comparison
   - only promote it to a main-text figure if the result clearly strengthens the paper's true contribution

The strategic goal is not to beat ANNEVO at being ANNEVO. The goal is to show that even very strong sequence-only structure prediction still leaves the central divergent-genome problem unsolved unless semantic assignment and downstream biological validation are added.

## 13. Immediate Next Steps

1. Let the corrected raw Evo2 lamprey rerun complete so ANNEVO is compared against the refreshed Evo2 branch, not the stale one.
2. Use the corrected ANNEVO semantic CSV, not the pre-patch permissive version:
   - `annevo_lamprey_consensus_annotation.csv`
3. Compare ANNEVO semantic outputs against refreshed Evo2 and existing BRAKER outputs:
   - high-confidence ortholog yield
   - rescue-space counts
   - representative immune/developmental recoveries
4. Decide whether the ANNEVO comparison is strong enough for a main-text panel or belongs in the supplement.

## 14. Zebrafish Masked Benchmark Decision

Current recommendation: **do not swap ANNEVO into the main Figure 4 yet**.

Why:

1. The raw masked benchmark logic is now cleaner and more defensible:
   - [../SCRIPTS/06_validation_stress_test/step104d_compare_masked_zebrafish.py](../SCRIPTS/06_validation_stress_test/step104d_compare_masked_zebrafish.py)
     now evaluates exon-only, strand-aware overlap.
2. The current Evo2 masked side on disk is still based on the pre-`cfgfix`
   masked run, so the three-way BRAKER/ANNEVO/Evo2 comparison is not yet fully
   fair.
3. The current ANNEVO-inclusive figure
   (`fig4_zebrafish_validation_summary_plus_annevo.png`) is asymmetric:
   ANNEVO appears in the raw caller panel, but the rescue-tradeoff panels still
   summarize Evo2-only rescue filtering.

Implication:

- ANNEVO should remain acknowledged in text now.
- ANNEVO can be promoted to a figure panel only after the masked `cfgfix` Evo2
  rerun, the refreshed withheld-rescue benchmark, and the versioned ANNEVO-aware
  comparison are regenerated together.
