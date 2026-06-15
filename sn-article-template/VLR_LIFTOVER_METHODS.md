# VLR Liftover Methods and Provenance

Date: 2026-06-01
Scope: sea lamprey RefSeq+Evo2+VLR Cell Ranger reference

## Purpose

The RefSeq sea lamprey assembly `GCF_048934315.1_UKy_Petmar_22M1.pri1.0` contains VLR-associated sequence, but the RefSeq annotation does not label complete `VLRA` or `VLRB` gene models. We therefore lifted Ensembl VLR-associated gene models from `Pmarinus_7.0` onto the RefSeq assembly and added only validated VLR features to the RefSeq+Evo2 Cell Ranger GTF.

## Source Loci

Four Ensembl VLR-associated loci were tested:

| Ensembl gene ID | Working label | Ensembl interval |
|---|---|---|
| `ENSPMAG00000004069` | `VLRB` | `GL476584:51,477-317,343 (-)` |
| `ENSPMAG00000000943` | `VLRA_diversity` | `GL477382:177,694-188,975 (-)` |
| `ENSPMAG00000009977` | `VLRB_diversity` | `GL479795:23,777-24,473 (+)` |
| `ENSPMAG00000008102` | `RGC` | `GL487232:48-5,367 (+)` |

Whole-locus minimap2 alignments mapped these intervals to RefSeq chromosomes with high query coverage:

| Working label | RefSeq placement | Whole-locus query coverage |
|---|---|---:|
| `VLRB` | `NC_133687.1:5,441,375-5,744,529` | 97.3% |
| `VLRA_diversity` | `NC_133724.1:10,140,647-10,152,394` | 99.9% |
| `VLRB_diversity` | `NC_133687.1:5,804,548-5,805,216` | 96.0% |
| `RGC` | `NC_133716.1:8,201,737-8,207,043` | 99.7% |

These alignments showed that the VLR sequence content is present in RefSeq. The missing piece was annotation naming and model completeness.

## Lifting Procedure

We used Liftoff to transfer VLR gene models from Ensembl scaffold sequences to the corresponding RefSeq chromosome sequences. The run used a chromosome correspondence file derived from the minimap2 locus mappings and required alignment and sequence identity thresholds of 0.9:

```bash
liftoff \
  -g RESULTS/vlr_liftoff_20260520/ensembl_vlr.gtf \
  -o RESULTS/vlr_liftoff_20260520/vlr_refseq_liftoff.gtf \
  -u RESULTS/vlr_liftoff_20260520/vlr_unmapped.txt \
  -dir RESULTS/vlr_liftoff_20260520/liftoff_intermediate \
  -a 0.9 \
  -s 0.9 \
  -p 8 \
  -chroms RESULTS/vlr_liftoff_20260520/chroms.csv \
  RESULTS/vlr_liftoff_20260520/refseq_vlr_target_chromosomes.fa \
  RESULTS/vlr_liftoff_20260520/ensembl_vlr_reference_scaffolds.fa
```

We rejected an earlier linear-coordinate interpolation approach. It produced lifted exons with only 20-37% sequence identity and is not used in any production reference.

## Validation

Each lifted exon was validated by extracting the RefSeq sequence at the lifted coordinates and globally aligning it to the corresponding Ensembl source exon in transcript orientation. The acceptance threshold was 95% global sequence identity. Validation artifacts are stored in:

- `RESULTS/vlr_liftoff_20260520/vlr_liftoff_transcript_aware_validation.tsv`
- `RESULTS/vlr_liftoff_20260520/vlr_liftoff_exon_validation.tsv`
- `RESULTS/vlr_liftoff_20260520/vlrb_cigar_vs_liftoff.tsv`
- `RESULTS/vlr_liftoff_20260520/vlr_refseq_overlaps.tsv`

Validation results:

| Working label | Validation outcome |
|---|---|
| `VLRA_diversity` | 4/4 transcripts retained; all exons passed sequence validation. |
| `VLRB_diversity` | 1/1 transcript retained; exon passed sequence validation. |
| `VLRB` | 8/10 transcripts retained; two transcripts were dropped because each contained one failed exon. |
| `RGC` | Exons validated, but the locus was excluded from the VLR add-in because it overlaps the native RefSeq `LOC116953140` RGS-like protein-coding model. |

Direct CIGAR walking was tested as a diagnostic for `VLRB`, but the VLRB locus is segmentally duplicated and transcript alignments can multi-map to the wrong repeat copy. Liftoff coordinates plus transcript-aware exon validation gave the consistent gene-model basis.

## Overlap Policy

The lifted VLR loci overlapped same-strand RefSeq annotations. To avoid Cell Ranger ambiguity from duplicate same-strand gene models, we removed RefSeq placeholder features that competed with validated VLR models:

| Removed RefSeq feature | Reason |
|---|---|
| `LOC142905761` | same-strand lncRNA overlapping `VLRA_diversity` |
| `LOC116944516` | same-strand lncRNA overlapping `VLRB_diversity` |
| `LOC116944518` | same-strand lncRNA overlapping `VLRB` |
| `LOC116944337` | partial protein-coding RefSeq VLRB surrogate overlapping curated `VLRB` |

We retained `LOC116953140` because `RGC` was not added to the VLR annotation.

## Final Reference Content

The final VLR add-in GTF is:

```bash
RESULTS/vlr_liftoff_20260520/vlr_genes_for_refseq.gtf
```

It contains:

- 3 VLR genes: `VLRA_diversity`, `VLRB_diversity`, and `VLRB`
- 13 transcripts
- 44 exons
- 43 CDS features
- no orphan child features

The final merged production GTF is:

```bash
/dartfs-hpc/scratch/f007z2t/lamprey_annotation/final_annotation_refseq/refseq_plus_evo2_plus_vlr_20260521.gtf
```

The permanent release copy is:

```bash
/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/sea_lamprey_refseq_evo2_release_20260521/annotation/refseq_plus_evo2_plus_vlr_20260521.gtf
```

This GTF was used to build the Cell Ranger reference:

```bash
/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/sea_lamprey_refseq_evo2_release_20260521/cellranger_references/Lamprey_RefSeq_Plus_Evo2_Plus_VLR_20260521
```

## Manuscript Text

Suggested Methods wording:

> VLR-associated loci annotated in Ensembl `Pmarinus_7.0` were not labeled as complete VLR models in the RefSeq `GCF_048934315.1_UKy_Petmar_22M1.pri1.0` GTF. We first aligned Ensembl VLR genomic intervals and transcripts to the RefSeq assembly to verify locus presence, then used Liftoff with scaffold-to-chromosome correspondence constraints to transfer VLR gene models onto RefSeq coordinates. Lifted exons were retained only when the RefSeq sequence at the lifted coordinates matched the corresponding Ensembl exon at >=95% global identity in transcript orientation. The final Cell Ranger annotation retained validated `VLRA_diversity`, `VLRB_diversity`, and clean `VLRB` transcripts, removed same-strand RefSeq placeholder models that would compete for UMI assignment, and excluded `RGC` because the native RefSeq RGS-like model was retained.

Suggested Results wording:

> The newer RefSeq assembly contains the Ensembl-annotated VLR regions, but the default RefSeq annotation does not preserve complete VLR gene labels. Adding validated VLR models to the RefSeq+Evo2 reference allowed direct quantification of `VLRA_diversity`, `VLRB_diversity`, and curated `VLRB` transcripts in the scRNA-seq analysis.

## Files to Cite Internally

- `VLR_REFSEQ_VERIFICATION.md`
- `VLR_LIFTOFF_RUN_20260520.md`
- `VLR_LIFTING_STATUS.md`
- `RESULTS/vlr_liftoff_20260520/vlr_liftoff_transcript_aware_validation.tsv`
- `RESULTS/vlr_liftoff_20260520/vlr_refseq_overlaps.tsv`
- `RESULTS/vlr_liftoff_20260520/vlr_genes_for_refseq.gtf`
