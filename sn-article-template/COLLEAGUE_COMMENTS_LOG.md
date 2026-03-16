# Colleague Comments Log

This document is the running review log for `lamprey_sn.tex` and related submission materials.

Use one entry per colleague comment. Keep the original wording in `Raw comment`, then rewrite it in a manuscript-ready form in `Formalized comment`.

## Category Guide

- `Major scientific concerns`: central claims, biological interpretation, overstatement, unsupported conclusions
- `Methods and reproducibility`: pipeline details, thresholds, validation, missing parameters, missing controls
- `Results and interpretation`: result framing, logic gaps, unclear comparisons, statistical interpretation
- `Figures and tables`: figure clarity, legends, panel order, axis labels, readability, table completeness
- `Writing and organization`: clarity, flow, redundancy, tone, section order, wording
- `Journal and formatting`: title, abstract length, citation style, LaTeX issues, submission formatting
- `References`: missing citations, incorrect attribution, outdated references
- `Supplementary materials`: supplementary methods, figures, tables, appendix organization

## Entry Template

Copy this block for each new comment:

```md
### CXX. Short title

- Date received:
- From:
- Manuscript section:
- Category:
- Priority: High / Medium / Low
- Status: Open / In progress / Resolved / Deferred

Raw comment:
> 

Formalized comment:
- 

Proposed action:
- 

Notes:
- 
```

## Active Comments

## Implementation Triage

### 1. Manuscript text edits

- `Highest priority`: C06, C09, C10, C11, C15, C17, C18, C19, C20, C22, C23, C24
- `Secondary priority`: C07, C12, C13, C14, C16, C26, C29
- `Scope`: terminology definitions, Methods clarification, Results wording, moving method-heavy text out of Results, adding brief structural subsections

### 2. Figure and layout edits

- `Highest priority`: C08, C25, C27, C28
- `Scope`: split dense multi-panel figures where needed, reduce whitespace, enlarge figure text, improve preprint readability

### 3. Back-matter and preprint cleanup

- `Highest priority`: C30, C31, C32, C33, C34
- `Scope`: remove or comment out unresolved placeholders, keep only finalized preprint-ready compliance and availability text

### Recommended implementation order

1. Resolve manuscript text edits first so figure captions, terminology, and section structure are stable.
2. Perform figure/layout revisions after the text is settled.
3. Finish with back-matter cleanup immediately before generating the next preprint draft.

### 4. Second-author triage

#### Easy wording and local clarity fixes

- `Priority set`: C35, C37, C38, C42, C43, C45, C48, C50
- `Scope`: title wording, sentence tightening, first-use definitions, citation cleanup, figure references, removal of evaluative adjectives, and smoother subsection transitions

#### Methods clarifications and reproducibility edits

- `Priority set`: C39, C40, C41
- `Scope`: explicit data provenance, species/sample definitions, taxonomic terminology, and keeping the Methods section procedural rather than interpretive

#### Higher-stakes scientific interpretation edits

- `Priority set`: C36, C44, C46, C47, C49
- `Scope`: alignment-failure rationale, immune-cluster interpretation, precision of immune terminology, proportionality of transcription-factor conclusions, and caution in evolutionary claims about ancestral immune complexity

### Recommended order for the second-author batch

1. Take the easy wording and definition fixes first so the manuscript reads more cleanly with minimal scientific risk.
2. Resolve the Methods clarifications next, since several of the Results concerns are partly caused by unclear setup and missing context.
3. Handle the higher-stakes interpretation edits last and with the most care, since these change how strongly the manuscript frames its biological conclusions.

### Major scientific concerns

### C01. Add a blinded human-genome control

- Date received: 2026-03-12
- From: Chinmay
- Manuscript section: Validation framework / benchmarking
- Category: Major scientific concerns
- Priority: High
- Status: Resolved

Raw comment:
> what happens if you run your model on a blinded version of the human genome? Just as a control context? Maybe I missed it but would be interesting to see

Formalized comment:
- The manuscript would be strengthened by including a control experiment in which the framework is applied to a deliberately blinded or reduced-annotation human genome. This would provide a near-best-case validation context and help calibrate expected performance under conditions where the underlying gene content is comparatively well understood.

Proposed action:
- Consider adding a blinded human validation experiment, or explicitly explain why such a control was not included.

Notes:
- This comment is primarily about calibration of model performance in a high-confidence reference setting.

### C06. Reconsider specialized labels for rescue classes

- Date received: 2026-03-12
- From: Corresponding author
- Manuscript section: Abstract; Results
- Category: Major scientific concerns
- Priority: High
- Status: Resolved

Raw comment:
> "20,448 alignment-dark loci and 211 strict twilight-zone cases"
> If the definition of "alignment-dark" and "twilight-zone" is not common knowledge in the field, then I would consider alternative terms.

Formalized comment:
- The manuscript should reconsider the use of specialized labels such as "alignment-dark" and "twilight-zone" unless they are standard and immediately interpretable to the target audience. If these terms are retained, they should be explicitly defined at first use; otherwise, clearer descriptive alternatives may be preferable.

Proposed action:
- Either define both terms at first use or replace them with more transparent labels such as "no detectable human sequence match" and "low-confidence sequence match."

Notes:
- This affects both terminology clarity and accessibility for readers outside the immediate subfield.

### Methods and reproducibility

### C02. Clarify treatment of pseudogenes

- Date received: 2026-03-12
- From: Chinmay
- Manuscript section: Methods; limitations; annotation scope
- Category: Methods and reproducibility
- Priority: High
- Status: Resolved

Raw comment:
> what about pseudogenes? can your model detect those relative to regular expression genes? Like whatever an analogue of IGHGP is

Formalized comment:
- The manuscript should clarify how pseudogenes are handled within the annotation framework. In particular, it would be useful to state whether the model can distinguish pseudogenes from functional protein-coding genes, and whether pseudogene-like immune receptor loci are expected to be retained, filtered, or misclassified.

Proposed action:
- Add a short subsection or limitation statement describing the expected behavior of Evo2/ESM-2 for pseudogene detection and classification.

Notes:
- The immune receptor context suggests this is especially important for complex loci with partial homology or degraded coding potential.

### C03. Provide an upper-bound validation benchmark

- Date received: 2026-03-12
- From: Chinmay
- Manuscript section: Validation framework / benchmarking
- Category: Methods and reproducibility
- Priority: High
- Status: Resolved

Raw comment:
> did see the masked zebrafish run--I think it’s a great point, danio rerio is like ~70% overlap w/human genome correct? I think the F1/sens/spec scores are good relative to the benchmark of raw Evo2 but I think an upper bounds of those scores would give a better sense of how well the model is doing
>
> Like, if zebrafish is lower bounds stress test I’d be curious to see what best-case scenario looks like so I can gauge expectations

Formalized comment:
- The zebrafish masking experiment is useful as a stress test, but the manuscript would benefit from a complementary upper-bound benchmark. Presenting performance in a more favorable validation context would help readers interpret the observed F1, sensitivity, and specificity values and better understand what constitutes strong performance for this framework.

Proposed action:
- Add a best-case or near-best-case benchmark alongside the zebrafish stress test, or explicitly frame zebrafish as a lower-bound validation scenario if no upper-bound benchmark is available.

Notes:
- This comment overlaps conceptually with the blinded human control request, but is broader and focused on benchmarking expectations.

### C07. Add a data sources subsection in Methods

- Date received: 2026-03-12
- From: Corresponding author
- Manuscript section: Methods
- Category: Methods and reproducibility
- Priority: Medium
- Status: Resolved

Raw comment:
> \section{Methods}
> Similar to the Into, this reads well and contains the key items needed for the preprint. One thing to consider adding for the preprint is a "Data sources" subsection that details the source and structure of the different data inputs (e.g., reference sequences, scRNA-seq data, etc.). If you do that, I would also split up the other content into relevant subsections.

Formalized comment:
- The Methods section would benefit from a brief "Data sources" subsection describing the origin and structure of the primary inputs, including reference proteomes, genome annotation resources, and scRNA-seq datasets. Introducing explicit subsections may also improve navigability.

Proposed action:
- Add a "Data sources" subsection and consider subdividing the remaining Methods text into short thematic subsections.

Notes:
- The author indicates the current Methods text is adequate for the preprint but could be easier to navigate with clearer structure.

### C08. Separate the pipeline schematic into its own figure

- Date received: 2026-03-12
- From: Corresponding author
- Manuscript section: Methods; Figure 1
- Category: Methods and reproducibility
- Priority: Medium
- Status: Resolved

Raw comment:
> "Our pipeline (Fig.~\ref{fig:figure1}A)"
> I would move this into it's own figure - it is quite detailed so should be as large as possible on the page. B, C and D can then probably be turned into a 1-by-3 panel figure (but I would lean towards more figures than trying to collapse things into multipanel figures for the preprint; save that optimization for the extended version).

Formalized comment:
- The pipeline schematic appears detailed enough to warrant presentation as a standalone figure. Separating it from the remaining panels would improve readability and allow the benchmark panels to be reorganized more clearly for the preprint.

Proposed action:
- Split the current Figure 1 so that the pipeline schematic becomes its own figure and the remaining benchmark panels are grouped separately.

Notes:
- This is primarily a figure-design and readability recommendation rather than a conceptual revision.

### C09. Clarify cosine similarity in phylogenetic stratification

- Date received: 2026-03-12
- From: Corresponding author
- Manuscript section: Methods
- Category: Methods and reproducibility
- Priority: High
- Status: Resolved

Raw comment:
> "here genes are binned into phylogenetic cohorts based on empirical similarity thresholds "
> I would add details here regarding the use of cosine similarity on the embedding vectors. For the extended version, should add some language and refs regarding why cosine similarity is appropriate in this context

Formalized comment:
- The Methods text should explicitly state that the similarity thresholds are based on cosine similarity between embedding vectors. Readers would benefit from a brief explanation of what quantity is being measured, with additional methodological justification reserved for the extended version if needed.

Proposed action:
- Revise the stratification description to define the similarity metric as cosine similarity between protein embedding vectors.

Notes:
- This comment is closely related to the request to define the statistic `S`.

### C10. Explicitly define the statistic S

- Date received: 2026-03-12
- From: Corresponding author
- Manuscript section: Methods; Results
- Category: Methods and reproducibility
- Priority: High
- Status: Resolved

Raw comment:
> "(vertebrate: $S \ge 0.9627$; "
> Need to explicitly define "S"

Formalized comment:
- The manuscript should explicitly define the statistic `S` at first use, including what it measures and how it is computed.

Proposed action:
- Introduce a concise definition of `S` when the thresholds are first presented, and use consistent terminology thereafter.

Notes:
- This is essential for interpretability because `S` is used repeatedly in threshold-based claims.

### C11. Clarify the pathway enrichment input and interpretation

- Date received: 2026-03-12
- From: Corresponding author
- Manuscript section: Methods
- Category: Methods and reproducibility
- Priority: High
- Status: Resolved

Raw comment:
> "Pathway enrichment was performed with \texttt{cameraPR} (limma) "
> Specify what cameraPR was executed on (i.e., the max cosine similarity value for each lamprey gene embedding) and what enrichment represents (i.e., genes in the pathway have ESM embeddings with a larger than expected max cosine similarity value relative to all human genes). Definitely OK to leave some of the details to the Supp but want to provide enough info here for users to be able to interpret the implications. For the extended paper, may also want to discuss the limitations of just using the max similarity and alternative approaches that explore the full set of similarity values.

Formalized comment:
- The Methods section should more clearly specify the input to the `cameraPR` analysis and the meaning of the resulting enrichment statistics. In particular, readers should understand whether the analysis is based on each lamprey gene's maximum cosine similarity to human embeddings and how pathway-level enrichment should be interpreted biologically.

Proposed action:
- Add one to two sentences clarifying the ranking statistic used for `cameraPR` and what a significant enrichment result represents.

Notes:
- The corresponding author indicates that fuller discussion of alternative ranking strategies can remain in the Supplementary Methods or extended version.

### C12. Spell out Gene Ontology and align pathway terminology

- Date received: 2026-03-12
- From: Corresponding author
- Manuscript section: Methods
- Category: Methods and reproducibility
- Priority: Medium
- Status: Resolved

Raw comment:
> "To assess regulatory remodeling without inflating broad GO terms"
> should spell out Gene Ontology (assuming that is what this references). Also, the prior pathway enrichment sentence mentions Reactome vs. GO.

Formalized comment:
- The manuscript should spell out "Gene Ontology" at first use and ensure that the distinction between Reactome pathway analysis and Gene Ontology terminology is clear.

Proposed action:
- Expand `GO` to `Gene Ontology` and revise nearby text so the pathway framework and ontology framework are not conflated.

Notes:
- This is mainly a terminology consistency issue.

### C13. Clarify whether additional citations are needed for annotation fields

- Date received: 2026-03-12
- From: Corresponding author
- Manuscript section: Methods
- Category: Methods and reproducibility
- Priority: Low
- Status: Resolved

Raw comment:
> "calls through \texttt{human\_hit} and, when needed, \texttt{final\_name};"
> Are additional refs needed here?

Formalized comment:
- The manuscript should verify whether the fields `human_hit` and `final_name` require citation or additional explanation, particularly if they originate from a defined annotation workflow or prior resource.

Proposed action:
- Confirm whether these terms are internally defined variables or established resource fields, and add explanation or citation if needed.

Notes:
- This may be resolved by clarifying provenance in the Methods or Supplementary Methods.

### C14. Add detail for the Octopus branch-shift statistic

- Date received: 2026-03-12
- From: Corresponding author
- Manuscript section: Methods
- Category: Methods and reproducibility
- Priority: Medium
- Status: Resolved

Raw comment:
> "computed from vertebrate mean similarity and the Octopus branch-shift statistic"
> I would add a bit more detail here.

Formalized comment:
- The description of the Octopus branch-shift statistic is currently too compressed and should include a brief explanation of how the quantity is derived and how it should be interpreted.

Proposed action:
- Add a short methodological clause defining the branch-shift statistic in intuitive terms, with fuller detail deferred to the Supplementary Methods if necessary.

Notes:
- This is mainly a readability and interpretability issue.

### C15. Expand the explanation of read siphoning from CDS-only references

- Date received: 2026-03-12
- From: Corresponding author
- Manuscript section: Methods
- Category: Methods and reproducibility
- Priority: High
- Status: Resolved

Raw comment:
> "references built from \emph{ab initio} models (which predict only CDS) suffer catastrophic read siphoning \citep{zheng2017massively}."
> I would add more detail here.

Formalized comment:
- The manuscript should provide a more explicit explanation of why CDS-only references perform poorly for 10x-style scRNA-seq quantification, including how 3'-biased capture and incomplete UTR annotation can cause reads to be misassigned or lost.

Proposed action:
- Expand this sentence into a brief mechanistic explanation of why CDS-only ab initio references are inadequate for UTR-dependent quantification workflows.

Notes:
- This point is important for readers who are less familiar with scRNA-seq reference construction.

### C22. Document how named ortholog groups were identified

- Date received: 2026-03-12
- From: Corresponding author
- Manuscript section: Results; Methods
- Category: Methods and reproducibility
- Priority: High
- Status: Resolved

Raw comment:
> "Fig.~\ref{fig:figure2}A: 6,620 unique named ortholog groups "
> Is the process used to identify these ortholog groups detailed in the methods?

Formalized comment:
- The manuscript should make clear in the Methods how the 6,620 unique named ortholog groups were defined and identified, so the corresponding Results statement is traceable to a reproducible procedure.

Proposed action:
- Add a brief methodological description of how named ortholog groups are constructed from the annotation and orthology-assignment pipeline.

Notes:
- This likely requires a short cross-reference between the figure/result and the Methods.

### C23. Document phylogenetic structural projection with the Octopus outgroup

- Date received: 2026-03-12
- From: Corresponding author
- Manuscript section: Results; Methods
- Category: Methods and reproducibility
- Priority: High
- Status: Resolved

Raw comment:
> "Projecting each ortholog group into phylogenetic structural space using the Octopus outgroup"
> Similar to above comment, is this process specified in the methods?

Formalized comment:
- The Methods section should explicitly describe how ortholog groups are projected into phylogenetic structural space and how the Octopus outgroup is incorporated into that analysis.

Proposed action:
- Add a short methods description for the phylogenetic structural projection procedure and the role of the Octopus outgroup.

Notes:
- This is another case where a Results claim appears to depend on under-described methodology.

### Results and interpretation

### C04. Add a closer-to-human real-genome use case

- Date received: 2026-03-12
- From: Chinmay
- Manuscript section: Results; validation strategy
- Category: Results and interpretation
- Priority: Medium
- Status: Resolved

Raw comment:
> do annotation for immune receptors of rhesus macaque, which would then really drive home your point of “Evo2 is most useful as a structurally
> filtered rescue stage layered onto a stable transcript-guided backbone” and show that it resolves messiness on that.their genome is poorly annotated rn.

Formalized comment:
- A closer-to-human real-genome use case, such as immune receptor annotation in rhesus macaque, could strengthen the central claim that Evo2 is most effective as a structurally filtered rescue layer built on top of a stable transcript-guided backbone. Such an example would demonstrate practical value in a biologically relevant but less extreme annotation setting.

Proposed action:
- Consider adding a rhesus macaque case study focused on difficult immune loci, or discuss this as a future validation direction if it is outside the current scope.

Notes:
- This is positioned as an intermediate-complexity use case between human and more evolutionarily distant species.

### C24. Move benchmark-specific methodological details into Methods

- Date received: 2026-03-12
- From: Corresponding author
- Manuscript section: Results; Methods
- Category: Results and interpretation
- Priority: High
- Status: Resolved

Raw comment:
> "To validate the generalizability of our approach, we performed a stress test using the zebrafish (\textit{Danio rerio}) genome with repetitive elements aggressively hard-masked---simulating the fragmentation characteristic of the lamprey assembly. We first compared BRAKER2 and Evo2 \textit{de novo} on this degraded genome at raw exon resolution, then evaluated a manuscript-aligned rescue benchmark in which Evo2 additions were structurally filtered and merged onto a reduced Ensembl backbone."
> Some of this content should be in the methods at some point (same goes for some of the other result sections that I believe include methodological text not detailed in the current methods section)

Formalized comment:
- Several Results sections currently contain methodological detail that should either be summarized more briefly in the Results or relocated into the Methods for reproducibility and narrative clarity. The zebrafish stress-test paragraph is a clear example.

Proposed action:
- Move benchmark setup details into the Methods and streamline the corresponding Results text so it focuses on findings rather than procedure.

Notes:
- This may apply beyond the zebrafish section and should be handled consistently across the manuscript.

### C16. Clarify whether the final scRNA reference count refers to genes or gene models

- Date received: 2026-03-12
- From: Corresponding author
- Manuscript section: Methods; Results
- Category: Results and interpretation
- Priority: Medium
- Status: Resolved

Raw comment:
> "yielding a final reference of 16,298 gene models"
> should this be gene symbols?

Formalized comment:
- The manuscript should clarify whether the reported count of 16,298 refers to gene models, unique genes, named ortholog groups, or gene symbols.

Proposed action:
- Replace the current label with the most precise entity type and keep that terminology consistent throughout the manuscript.

Notes:
- This is primarily a nomenclature precision issue.

### C17. Clarify what structural support means in thresholded rescue claims

- Date received: 2026-03-12
- From: Corresponding author
- Manuscript section: Results
- Category: Results and interpretation
- Priority: High
- Status: Resolved

Raw comment:
> "Loci with strong structural support ($S > 0.96$)"
> Clarify the details here, i.e., what is the statistic capturing structural support

Formalized comment:
- Results statements that refer to "strong structural support" should briefly clarify that this support is quantified through embedding similarity and specify what aspect of protein-level similarity the statistic is intended to capture.

Proposed action:
- Revise thresholded rescue statements so that `S > 0.96` is tied explicitly to the defined embedding-based similarity measure.

Notes:
- This is conceptually linked to defining `S`, but it also affects interpretation in the Results.

### C18. Clarify the meaning of the broader rescue-space estimate

- Date received: 2026-03-12
- From: Corresponding author
- Manuscript section: Results
- Category: Results and interpretation
- Priority: Medium
- Status: Resolved

Raw comment:
> "and a broader estimate of the full rescue space (Supplementary Methods S3)"
> clarify

Formalized comment:
- The phrase "broader estimate of the full rescue space" is too vague and should be explained more concretely, including what loci are counted, what criteria are relaxed relative to the stricter subset, and why this broader estimate is informative.

Proposed action:
- Replace this phrase with a more explicit description of the broader rescue-space definition and point readers to the Supplementary Methods for the full criteria.

Notes:
- The current wording is difficult to interpret without consulting supplementary material.

### C19. Replace or define rescue-space labels in Results

- Date received: 2026-03-12
- From: Corresponding author
- Manuscript section: Results
- Category: Results and interpretation
- Priority: High
- Status: Resolved

Raw comment:
> "this full rescue space at $S > 0.96$: 20,448 are alignment-dark under our human sequence-search settings"
> I'm mixed on the "alignment-dark" and "twilight-zone" labels; if there are descriptions that are both short and capture the definition, that might be preferable, e.g., "no human match" and "low confidence match".

Formalized comment:
- In the Results section, the rescue-space categories should use terminology that communicates the operational definition directly. Descriptors such as "no human match" and "low-confidence human match" may be clearer than specialized labels unless those labels are carefully defined.

Proposed action:
- Update the Results wording to use more transparent labels or add inline definitions at first use.

Notes:
- This overlaps with the broader terminology concern in C06 but is specific to Results phrasing.

### C20. Define or rephrase deep homology

- Date received: 2026-03-12
- From: Corresponding author
- Manuscript section: Results; Discussion
- Category: Results and interpretation
- Priority: Medium
- Status: Resolved

Raw comment:
> "deep-homology"
> should clarify the definition of "deep-homology"

Formalized comment:
- The term "deep homology" should either be defined in the manuscript's intended sense or replaced with wording that more directly describes the inferred evolutionary relationship.

Proposed action:
- Add a brief definition at first use or substitute a more explicit phrase such as "homology detectable only across deep evolutionary divergence."

Notes:
- This is a terminology precision issue that affects interpretability for a broad audience.

### Figures and tables

### C25. Improve readability of the vertebrate innovation figure

- Date received: 2026-03-12
- From: Corresponding author
- Manuscript section: Figure 2
- Category: Figures and tables
- Priority: Medium
- Status: Resolved

Raw comment:
> "\caption{\textbf{Vertebrate innovation gene set.}"
> See if you can reduce white space between panels; may also want to increase font size. Separating into multiple figures is OK if that makes it more readable.

Formalized comment:
- The vertebrate innovation figure would benefit from layout refinement to improve readability, including reduced whitespace between panels and larger text. If necessary, the figure may be split into multiple figures rather than preserving a dense multi-panel layout.

Proposed action:
- Rework the figure layout to reduce unused space and increase legibility, with figure splitting as an acceptable option.

Notes:
- This is a presentation-focused recommendation.

### C26. Replace the phrase "To move beyond static heatmaps"

- Date received: 2026-03-12
- From: Corresponding author
- Manuscript section: Results transition text
- Category: Figures and tables
- Priority: Low
- Status: Resolved

Raw comment:
> "To move beyond static heatmaps,"
> Dont like this intro

Formalized comment:
- The transition phrase "To move beyond static heatmaps" is stylistically weak and should be replaced with a more precise introduction to the next analytical step.

Proposed action:
- Rewrite this transition sentence in a more direct and manuscript-appropriate style.

Notes:
- This is a localized writing revision.

### C27. Improve readability of the phylogenetic structural profiles figure

- Date received: 2026-03-12
- From: Corresponding author
- Manuscript section: Figure 3
- Category: Figures and tables
- Priority: Medium
- Status: Resolved

Raw comment:
> " \caption{\textbf{Phylogenetic structural profiles expose branch-specific remodeling.}"
> Need to increase fig/font size; very hard to read

Formalized comment:
- The phylogenetic structural profiles figure is difficult to read at its current size and should be reformatted to increase both figure scale and text size.

Proposed action:
- Adjust the figure dimensions and label sizing to improve readability, even if that requires separating panels or changing the page layout.

Notes:
- This is a figure legibility issue.

### C28. Improve readability of the scRNA-seq immune figure

- Date received: 2026-03-12
- From: Corresponding author
- Manuscript section: Figure 5
- Category: Figures and tables
- Priority: Medium
- Status: Resolved

Raw comment:
> "{\textbf{scRNA-seq validation of the immune compartment.} "
> Try to reduce white space and increase text size.

Formalized comment:
- The scRNA-seq immune-compartment figure would benefit from reduced whitespace and larger text to improve readability in the preprint format.

Proposed action:
- Tighten the panel layout and increase text size where possible.

Notes:
- Another figure-presentation refinement for the preprint version.

### C21. Positive assessment of the Introduction for the preprint

- Date received: 2026-03-12
- From: Corresponding author
- Manuscript section: Introduction
- Category: Writing and organization
- Priority: Low
- Status: Resolved

Raw comment:
> "\section{Introduction}"
> Also reads very well. For the extended journal/conf paper, should consider expanding with subsections but current text captures all of the key items and is definitely sufficient for the preprint

Formalized comment:
- The Introduction is effective in its current preprint form. For a future extended version, subsections could improve navigation, but no immediate revision is required for adequacy.

Proposed action:
- No immediate change required; keep as a potential structural enhancement for a longer journal version.

Notes:
- Included for tracking, but this is supportive rather than corrective feedback.

### Writing and organization

### C05. Reorder validation narrative from simple to extreme cases

- Date received: 2026-03-12
- From: Chinmay
- Manuscript section: Overall manuscript organization
- Category: Writing and organization
- Priority: Medium
- Status: Resolved

Raw comment:
> Tbh the way I’ve been told to do it is to do robustness and validation first on synth data, then on real data, then on wild edge case; I think Homo sapiens is pretty close to synth data->macaques = close + low hanging fruit -> danio rerio = more distant + well known -> lamprey = wild + fun. Bc in reading it, feels kinda reversed, that’s just semantics and totally my take though so w/e

Formalized comment:
- The validation narrative may be easier to follow if it progresses from simpler and more interpretable cases to more difficult edge cases. A sequence such as human control, closely related but incompletely annotated primate, established vertebrate benchmark, and finally lamprey would create a clearer escalation of difficulty and make the lamprey application feel like the culmination of the framework rather than the starting point.

Proposed action:
- Reconsider the ordering of validation examples and manuscript framing so that benchmark contexts progress from controlled to progressively more difficult biological settings.

Notes:
- This is primarily a presentation and framing issue rather than a critique of the underlying analyses.

### C29. Consider a Future directions subsection in the Discussion

- Date received: 2026-03-12
- From: Corresponding author
- Manuscript section: Discussion
- Category: Writing and organization
- Priority: Low
- Status: Resolved

Raw comment:
> "\section{Discussion}"
> Consider adding a Future directions subsection

Formalized comment:
- The Discussion may benefit from a short Future directions subsection to separate immediate conclusions from prospective applications and validation work.

Proposed action:
- Consider adding a brief Future directions subsection if the Discussion becomes too compressed or if forward-looking content expands.

Notes:
- This is optional for the preprint but may improve structure.

### Journal and formatting

### C30. Comment out unresolved acknowledgment TODO text

- Date received: 2026-03-12
- From: Corresponding author
- Manuscript section: Back matter
- Category: Journal and formatting
- Priority: Medium
- Status: Resolved

Raw comment:
> "The final acknowledgment text, including grant support and any specimen-collection acknowledgments, should be inserted before submission."
> Can just comment out these future TODO notes.

Formalized comment:
- Unresolved placeholder acknowledgment notes should be commented out or removed for the preprint version if final language is not yet available.

Proposed action:
- Comment out submission-stage acknowledgment TODO text pending final wording.

Notes:
- This is a preprint-cleanup task.

### C31. Add full ethics details or remove the section for the preprint

- Date received: 2026-03-12
- From: Corresponding author
- Manuscript section: Back matter
- Category: Journal and formatting
- Priority: High
- Status: Resolved

Raw comment:
> "\textbf{Ethics approval and consent to participate}\par
> This study involves vertebrate animal material. Institutional animal care and use approval details, including protocol number and oversight body, will be inserted before submission."
> I would add the full details or remove this section for the preprint.

Formalized comment:
- The Ethics approval section should not remain as a placeholder. For the preprint, it should either include the complete approval details or be removed/commented out until finalized.

Proposed action:
- Replace the placeholder with full ethics information if available; otherwise remove or comment out the section for the preprint.

Notes:
- This is a higher-priority back-matter issue because placeholder compliance language can appear incomplete.

### C32. Specify or comment out the Data availability placeholder

- Date received: 2026-03-12
- From: Corresponding author
- Manuscript section: Back matter
- Category: Journal and formatting
- Priority: High
- Status: Resolved

Raw comment:
> "\textbf{Data availability}\par
> The re-annotated GTF files, protein sequences, and structural embeddings will be deposited in a public repository before publication. Accession details will be inserted at submission."
> specify or comment out for preprint

Formalized comment:
- The Data availability statement should either provide concrete repository details or be commented out for the preprint if those details are not yet finalized.

Proposed action:
- Replace the placeholder with specific access information if available; otherwise remove or comment out the statement for the preprint.

Notes:
- This is another preprint-cleanup and compliance issue.

### C33. Specify or comment out the Code availability placeholder

- Date received: 2026-03-12
- From: Corresponding author
- Manuscript section: Back matter
- Category: Journal and formatting
- Priority: High
- Status: Resolved

Raw comment:
> "\textbf{Code availability}\par
> The analysis pipeline code will be made available in a public GitHub repository before publication. Repository details will be inserted at submission.."
> specify or comment out for preprint

Formalized comment:
- The Code availability statement should either provide a concrete repository location or be commented out for the preprint if the release details are not yet ready.

Proposed action:
- Replace the placeholder with a specific repository reference if available; otherwise remove or comment out the statement for the preprint.

Notes:
- This should be handled consistently with the Data availability statement.

### References

### Supplementary materials

### C34. Update or remove the Supplementary information note for the preprint

- Date received: 2026-03-12
- From: Corresponding author
- Manuscript section: Back matter
- Category: Supplementary materials
- Priority: Medium
- Status: Resolved

Raw comment:
> "\section*{Supplementary information}"
> No strictly necessary to include the SI in the preprint but, if it is included, need to update this section.

Formalized comment:
- The Supplementary information section should be revised to match the actual preprint submission package. If supplementary files are not being included at this stage, the section may be unnecessary.

Proposed action:
- Update the Supplementary information note to reflect the current preprint plan, or remove/comment it out if supplementary materials are not being distributed with the preprint.

Notes:
- This depends on the intended submission package.

### C35. Reconsider whether "divergent" is the best title term

- Date received: 2026-03-15
- From: Second author
- Manuscript section: Title
- Category: Journal and formatting
- Priority: Medium
- Status: Resolved

Raw comment:
> \section{Introduction}
> Is divergent correct in the title?

Formalized comment:
- The title should be checked to confirm that "divergent" is the most precise descriptor for the genomes under study. If the term is ambiguous or broader than intended, a more specific alternative may improve clarity.

Proposed action:
- Reassess the title wording and confirm whether "divergent genomes" is the best framing for the manuscript's scope.

Notes:
- This is a framing and precision issue at the title level.

### C36. Expand and sharpen the alignment-failure rationale in the Introduction

- Date received: 2026-03-15
- From: Second author
- Manuscript section: Introduction
- Category: Writing and organization
- Priority: High
- Status: Resolved

Raw comment:
> Is this normal length for intro is very good but seems a little short and I'll highlight where you could expand but ignore if the length is correct
>
> At evolutionary distances $>$500\,Myr, where protein identity falls into the 20--30\% ``twilight zone,'' alignment methods lose the ability to distinguish true orthologs from background noise \citep{rost1999twilight}.
> I feel like could elaborate on this since it is the rationale of this tool. Any studies about this? or could you elebaroate why the alignment fails? or maybe what tools try to solve this but aren't as successful as they should be
>
> ``twilight zone,''
> Is this correct terminology? If not standard it seems a little too casual
>
> 'true orthologs from'
> Could be homolog too?
>
> 'protein-coding potential classified as ``hypothetical'' or ``orphan,'' obscuring the origins of complex traits'
> I think what you mean to say is so far in time genetically that even though doesnt map to similar sequence doesn;t mean its not a coding gene

Formalized comment:
- The Introduction would benefit from a slightly fuller explanation of why sequence alignment fails at deep evolutionary distances, why the 20--30\% identity regime matters, and how this creates a specific annotation problem that existing alignment-based tools do not fully resolve. The terminology around the classical "twilight zone" should be checked for field appropriateness, and the wording should clarify that failure to recover a sequence match does not imply absence of bona fide protein-coding function.

Proposed action:
- Expand the alignment-limit rationale by two to four sentences with citations, define or rephrase the "twilight zone" term, consider whether "homologs" is more accurate than "orthologs" in this sentence, and revise the "hypothetical/orphan" wording so it more clearly describes annotation failure rather than gene absence.

Notes:
- This is the central conceptual motivation for the manuscript and likely worth strengthening even if the Introduction remains relatively short overall.

### C37. Tighten and better support the foundation-model motivation sentences

- Date received: 2026-03-15
- From: Second author
- Manuscript section: Introduction
- Category: Writing and organization
- Priority: Medium
- Status: Resolved

Raw comment:
> 'First, \textbf{syntactic discovery} via Evo2, a genomic foundation model, predicts gene structure from DNA syntax alone --- splice sites, codon usage, promoter motifs --- bypassing the need for homology or transcriptomic evidence'
> this is very wordy
>
> 'exploiting the fact that'
> I dont think you need to say the fact bc prob sometiems where this is not true
>
> '3D protein structure is more conserved than primary sequence '
> didnt look at the citation but make sure its citing this statement

Formalized comment:
- The Introduction's explanation of the Evo2 and ESM-2 roles could be made more concise and slightly more cautious in tone. In particular, the manuscript should streamline the Evo2 description, avoid overstated phrasing such as "exploiting the fact that," and ensure that the citation directly supports the statement about structural conservation relative to primary sequence.

Proposed action:
- Rewrite these two framing sentences more compactly and verify that the cited reference is specifically appropriate for the structure-versus-sequence conservation claim.

Notes:
- This is mainly a clarity and tone refinement rather than a conceptual objection.

### C38. Strengthen lamprey evolutionary framing and divergence notation

- Date received: 2026-03-15
- From: Second author
- Manuscript section: Introduction
- Category: Writing and organization
- Priority: Medium
- Status: Resolved

Raw comment:
> 'whose $\approx 550\,\mathrm{Myr}$ divergence highly repetitive genome make it a demanding test case for'
> could say like oldest living vertebrate or something
>
> '\mathrm{Myr'
> define Myr and i would say the word about or approximately. also divergence from what?

Formalized comment:
- The lamprey introduction should give slightly clearer evolutionary context, including what the stated divergence time refers to and, if appropriate, a more informative one-line description of lamprey as an early-diverging vertebrate lineage. The notation `Myr` should also be clarified for general readers.

Proposed action:
- Revise the lamprey framing sentence to specify the comparative reference point for the divergence estimate, define or avoid `Myr`, and consider adding a short evolutionary-context phrase if it can be done accurately and without overstatement.

Notes:
- This comment is about accessibility and phylogenetic orientation for non-specialist readers.

### C39. Expand Methods data provenance and dataset definitions

- Date received: 2026-03-15
- From: Second author
- Manuscript section: Methods; Data sources
- Category: Methods and reproducibility
- Priority: High
- Status: Resolved

Raw comment:
> 'Primary inputs included the sea lamprey'
> you switch to past tense here
>
> '(Human, Zebrafish, Elephant Shark, Octopus)'
> should put species
>
> 'and whole-blood 10x'
> whole blood from where? data from where? which animal?
>
> '10x scRNA-seq'
> define
>
> ' Elephant Shark (\textit{'
> I like that you deinfe why but this is prob relevnant for the results not the method. THis method section should have speieces and where the reference sequances came from

Formalized comment:
- The Methods should provide more explicit data provenance, including full species names, the source and biological origin of the whole-blood single-cell dataset, and a first-use definition of 10x single-cell RNA sequencing. The Data sources section should prioritize concrete resource provenance and sample description over interpretive evolutionary framing.

Proposed action:
- Expand the Data sources subsection to identify the exact organisms, sample origin, and sequencing modality, and keep tense and dataset-description conventions consistent throughout the section.

Notes:
- This is directly relevant to reproducibility and reader orientation.

### C40. Define and standardize comparative phylogeny terminology

- Date received: 2026-03-15
- From: Second author
- Manuscript section: Introduction; Methods
- Category: Methods and reproducibility
- Priority: High
- Status: Resolved

Raw comment:
> 'cartilaginous-fish gnathostome reference'
> this hasnt been defined. if you use gnathostome need aganthan for sea lamprey
>
> 'mammalian, teleost, and cartilaginous-fish gnathostome'
> define which species in what
>
> 'Elephant Shark in particular provides a conservative chondrichthyan reference for comparisons near the cyclostome--gnathostome split'
> you maybe want a paragraph in intro about the relantionship between all these species bc common preson might not know. super cool! and would be fun to descirbe when they split and the differences, etc.
>
> 'vertebrate anchors (Elephant Shark, Zebrafish, Human)'
> ur wording of these groups changes so make sure to define once and keep consitent

Formalized comment:
- The manuscript should define and then consistently use comparative phylogeny terms such as gnathostome, cyclostome/agnathan, teleost, chondrichthyan, and vertebrate anchors. Readers would likely benefit from a brief orienting statement in the Introduction explaining how lamprey, elephant shark, zebrafish, human, and octopus relate to one another in the comparative design.

Proposed action:
- Add a short phylogenetic orientation sentence or paragraph, define key taxonomic terms at first use, and standardize the species-group labels throughout the manuscript.

Notes:
- This affects both accessibility and consistency of evolutionary framing.

### C41. Keep Methods procedural and reduce results-style framing

- Date received: 2026-03-15
- From: Second author
- Manuscript section: Methods
- Category: Methods and reproducibility
- Priority: High
- Status: Resolved

Raw comment:
> '\subsection{Annotation and structural orthology pipeline}'
> I thought this was result. I wouldnt cite figures in method section unless that is common for computaitonal papers
>
> 'Our pipeline (Fig.~\ref{fig:figure1})'
> consider avoiding our? Just weird to start with it but maybe this is common phrasing?
>
> 'To evaluate how strongly cluster interpretation depended on the rescue layer,'
> this is a sentence for reuslts not methods
>
> 'level to provide a focused functional readout that is closer to the manuscript's annotation-dependent interpretation claim than broad pathway enrichment.'
> this should go in results
>
> 'To distinguish measurable sequence divergence from complete alignment failure,'
> results section
>
> 'additions were merged onto a reduced Ensembl backbone after withholding 10\% of protein-coding genes. Supplementary Methods gives the exact masking, withholding, and filtering settings.
> '
> I think generally for methods. focus on how you did it. if someone looked at ur methods is it clear and could they replicate. any rationale for why you chose the methods and the readous will be in results so try to keep that distinction

Formalized comment:
- Several parts of the Methods currently drift into result framing or manuscript-level argumentation. The Methods should focus more strictly on what was done, with interpretive rationale and statements about what the analysis demonstrates reserved for the Results or Discussion.

Proposed action:
- Remove or relocate results-like framing from the Methods, minimize figure citation unless necessary for orientation, and rewrite these sections so they emphasize inputs, procedures, and reproducibility rather than downstream interpretation.

Notes:
- This is a structural clarity issue across multiple Methods subsections rather than one isolated sentence.

### C42. Add missing first-use definitions and software citations

- Date received: 2026-03-15
- From: Second author
- Manuscript section: Methods; Results
- Category: Methods and reproducibility
- Priority: Medium
- Status: Resolved

Raw comment:
> 'single cells with Scanpy's gene-set scoring'
> cite scanpy
>
> 'defined by CD45 or what?'
>
> 'and DEG concordance'
> define DEG
>
> 'MHC-related homologs'
> define MHC

Formalized comment:
- The manuscript should make sure that software tools and abbreviations are introduced cleanly at first use. In particular, the Scanpy analysis should be cited explicitly, and abbreviations such as DEG and MHC should be defined before they are used in Results statements.

Proposed action:
- Add the Scanpy citation in Methods and define DEG, MHC, and any other unresolved abbreviations at first use.

Notes:
- The CD45-specific wording likely belongs to the broader scRNA interpretation/background issue tracked separately below.

### C43. Reduce evaluative adjectives and unsupported qualifiers in Results

- Date received: 2026-03-15
- From: Second author
- Manuscript section: Results
- Category: Results and interpretation
- Priority: Medium
- Status: Resolved

Raw comment:
> 'th'e outgroup and Elephant Shark, Zebrafish, and Human as vertebrate anchors cleanly separated'
> let the reader decide if clean just facts and cut off and whatever vaule to define results. and avoid adjectives
>
> 'shows a modest but reproducible'
> avoid adjectives.
> instead keep the second part of the sentence
>
> 'This is a modest but real rescue signal'
> adjectives again. can you ever know if its rel?
>
> 'interpretability rather than a large shift in overall cell recovery. '
> avoid adjectives
>
> 'scRNA reference the most important change'
> avoid adjectives

Formalized comment:
- The Results section would be stronger if it relied more consistently on quantitative description and less on evaluative adjectives such as "cleanly," "modest but reproducible," or "real." Several claims could be presented more neutrally and left for the reader to assess from the numbers and figures.

Proposed action:
- Replace subjective qualifiers with direct descriptions of the relevant thresholds, counts, effect sizes, and figure-supported patterns.

Notes:
- This is a tone and evidence-weighting issue across several Results paragraphs.

### C44. Clarify immune-cluster naming, support, and background in the scRNA section

- Date received: 2026-03-15
- From: Second author
- Manuscript section: Results; scRNA-seq analysis
- Category: Results and interpretation
- Priority: High
- Status: Resolved

Raw comment:
> "The Ensembl+Evo2 reference did not radically reorganize the lamprey immune embedding, but it changed what that embedding could be interpreted to mean. "
> you need intro sentences in all of ur results sentences. steal what you used in ur methods. like we next assessed this using this because of this. and then it flows nicely into this sentence about the results.
>
> 'resolves four  immune populations '
> defined by CD45 or what?
>
> 'hybrid reference improves interpretability'
> interpretability or just improves the genes?
>
> 'UTR-aware scRNA reference'
> normally scRNA-seq
>
> 'a VLRA+ T-like cluster, a VLRB+ B-like cluster'
> might need to give some background on this?
>
> 'the top 25 markers are rescue-dependent, and the iron-associated T-like and iron-associated B-like clusters still retain 8/25 and 7/25 rescue-dependent markers, '
> start this as new setnece kind of run on
>
> 'lymphocyte receptor (VLR)'
> you already mentioned VLR previously so define the first time

Formalized comment:
- The scRNA Results section needs a clearer lead-in, a more explicit statement of how the immune populations are defined, and earlier background for the VLRA+/VLRB+ terminology. The section should also distinguish more clearly between improved annotation of genes and improved biological interpretation of clusters, and should avoid run-on sentences in the cluster-interpretation paragraph.

Proposed action:
- Add a brief introductory sentence to the scRNA Results subsection, define VLR and the VLRA+/VLRB+ programs at first use, clarify how the four immune populations are operationally identified, and break the rescue-dependent marker sentence into shorter units.

Notes:
- This is one of the more important readability issues in the current Results draft.

### C45. Add figure references and limited functional context for representative genes

- Date received: 2026-03-15
- From: Second author
- Manuscript section: Results
- Category: Results and interpretation
- Priority: Medium
- Status: Resolved

Raw comment:
> 'the strongest vertebrate-biased TF orthologs'
> wheres the figure reference here?
>
> '\textit{SATB2}, \textit{UBP1}, \textit{FOSL1}, \textit{POU5F2}, and \textit{NFATC4}.'
> you list a lot of genes throughout results which is cool but should you describe at least generally what their function is?

Formalized comment:
- Results paragraphs that list representative genes should point readers to the corresponding figure or table and, where possible, give a short indication of why those genes are biologically relevant rather than presenting long unsupported name lists.

Proposed action:
- Add the appropriate figure reference for the TF example set and consider adding very brief functional qualifiers when enumerating representative genes in Results.

Notes:
- This applies especially to sections where lists of genes currently appear without immediate interpretive context.

### C46. Refine immune and pathway terminology in the vertebrate innovation section

- Date received: 2026-03-15
- From: Second author
- Manuscript section: Results
- Category: Results and interpretation
- Priority: Medium
- Status: Resolved

Raw comment:
> 'immune components --- interleukin-like cytokines,'
> interleukin is not necessarily adaptive
>
> 'MHC-related homologs'
> define MHC

Formalized comment:
- The vertebrate-innovation Results should use more precise immune terminology. Interleukin-like cytokines should not automatically be framed as adaptive immune components, and MHC should be expanded at first use.

Proposed action:
- Revise this sentence to use a more accurate immune classification and define MHC explicitly.

Notes:
- This is a scientific precision issue rather than a purely stylistic one.

### C47. Clarify the transcription-factor framing and support level of the conclusion

- Date received: 2026-03-15
- From: Second author
- Manuscript section: Results; transcription factor analysis
- Category: Major scientific concerns
- Priority: Medium
- Status: Resolved

Raw comment:
> 'is often framed as regulatory novelty'
> im confused by this
>
> 'These results argue that the lamprey regulatory toolkit is largely ancient, with branch-specific remodeling concentrated in a limited subset of developmental and immune-linked factors rather than in global TF turnover.'
> can you conclude this?

Formalized comment:
- The transcription-factor section should more clearly explain why this analysis addresses the question of regulatory novelty, and the concluding sentence should be checked to ensure that it does not overstate what the data actually support.

Proposed action:
- Rewrite the framing sentence for the TF analysis and either strengthen the evidence trail or soften the concluding statement about the age and remodeling pattern of the regulatory toolkit.

Notes:
- This is mainly about interpretive proportionality.

### C48. Clarify zebrafish stress-test framing at first mention

- Date received: 2026-03-15
- From: Second author
- Manuscript section: Results; validation benchmark
- Category: Results and interpretation
- Priority: Medium
- Status: Resolved

Raw comment:
> 'This stress test exposed the same'
> didnt define the stress test yet
>
> 'We therefore treat the zebrafish analysis '
> oh is this on zebrafish? i think starting this paragraph with what species ur looking into would help

Formalized comment:
- The validation paragraph should identify the zebrafish system and define the stress-test setup immediately at the start of the section, rather than assuming that context from earlier text.

Proposed action:
- Revise the opening of the zebrafish validation paragraph so that species, benchmark design, and purpose are all clear before the results are presented.

Notes:
- This is a flow issue that affects readability more than the underlying analysis.

### C49. Revisit the discussion claim about ancestral immune complexity

- Date received: 2026-03-15
- From: Second author
- Manuscript section: Discussion
- Category: Major scientific concerns
- Priority: High
- Status: Resolved

Raw comment:
> ' other immune-linked factors is consistent with a model in which substantial components of vertebrate immune complexity predate the divergence of cyclostomes and gnathostomes but have diverged beyond the practical reach of alignment tools.'
> i dont think we know if it diverged or one came from the ohter? also where are agnathans in this list?

Formalized comment:
- The Discussion may currently overcommit to a specific evolutionary interpretation of immune-system history. If the data do not distinguish between deep conservation, lineage-specific retention, and later innovation followed by differential loss, the text should frame the inference more cautiously and clarify the taxonomic groups being compared.

Proposed action:
- Soften this evolutionary conclusion and make the cyclostome/agnathan versus gnathostome framing more explicit.

Notes:
- This is one of the more important scientific-interpretation comments in the batch.

### C50. Keep Future directions placement conventional

- Date received: 2026-03-15
- From: Second author
- Manuscript section: Discussion
- Category: Writing and organization
- Priority: Low
- Status: Resolved

Raw comment:
> 'on*{Future directions} Immediate extensions of this framework include'
> normally this is at the end of discussion

Formalized comment:
- The Future directions subsection should follow conventional discussion ordering and appear at the end of the Discussion unless there is a strong structural reason to do otherwise.

Proposed action:
- Check the ordering of Future directions relative to the remainder of the Discussion and move it if needed.

Notes:
- This is a low-priority structural preference.

## Resolved Comments

Move completed entries here once addressed in the manuscript.
