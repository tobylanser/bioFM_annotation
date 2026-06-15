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
- Updated on 2026-04-29 with BioProject \texttt{PRJNA1459322} and submission \texttt{SUB16137332} in the manuscript back matter.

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

### C51. Define terminology and units at first use in Introduction and scRNA Results

- Date received: 2026-03-23
- From: Second author
- Manuscript section: Introduction; Methods; Results
- Category: Writing and organization
- Priority: Medium
- Status: Resolved

Raw comment:
> define Myr
>
> maybe clarify this means amino acid
>
> UTR-aware scRNA-seq just make sure this is defined at the beginning
>
> include the specific isoform you used bc there are multiple in lamprey I think
>
> 8455 what? cells? genes?

Formalized comment:
- The manuscript should define abbreviations and units at first use and should make entity references more specific in the scRNA section. In particular, `Myr`, amino-acid versus nucleotide sequence, `UTR-aware scRNA-seq`, the specific `ptprc/CD45` locus, and the units attached to recovery counts should all be explicit.

Proposed action:
- Define `Myr` in the Introduction, clarify that the alignment discussion concerns amino-acid identity, expand `UTR-aware scRNA-seq` at first use, specify the `ptprc/CD45` locus ID in the scRNA Results, and attach `genes` explicitly to the QC recovery counts.

Notes:
- Implemented in the Introduction, Methods, and scRNA Results on 2026-03-23.

### C52. Simplify the comparative phylogeny sentence in the Introduction

- Date received: 2026-03-23
- From: Second author
- Manuscript section: Introduction
- Category: Writing and organization
- Priority: Medium
- Status: Resolved

Raw comment:
> gnathostome is also zebrafish and human? i think its just cna be simplied to say we chose an early ancestor prior to development of vebrate and a range of vertebrates after lamprey or something?

Formalized comment:
- The comparative species sentence in the Introduction should explain the panel more cleanly and avoid taxonomic wording that may confuse general readers.

Proposed action:
- Rewrite the species-panel sentence so lamprey, elephant shark, zebrafish, human, and octopus are placed in the comparative design in a more direct and accessible way.

Notes:
- Implemented on 2026-03-23 by simplifying the lineage description while retaining the cyclostome/gnathostome logic.

### C53. Replace over-specific MHC wording with a broader antigen-processing description

- Date received: 2026-03-23
- From: Second author
- Manuscript section: Results; vertebrate innovation section
- Category: Results and interpretation
- Priority: Medium
- Status: Resolved

Raw comment:
> maybe look in to see what components are a match? maybe its not MHC but down or upstream things? just to tweak this wording

Formalized comment:
- The vertebrate-innovation paragraph should avoid implying direct MHC homolog recovery if the stronger support lies in antigen-processing and cross-presentation pathway components more broadly.

Proposed action:
- Replace the `MHC-related homologs` wording with a broader description tied to antigen-processing and cross-presentation factors.

Notes:
- Implemented on 2026-03-23.

### C54. Clarify that the zebrafish validation uses a hard-masked genome stress test

- Date received: 2026-03-23
- From: Second author
- Manuscript section: Results; zebrafish benchmark
- Category: Results and interpretation
- Priority: Medium
- Status: Resolved

Raw comment:
> what does degraded mean? its unclear

Formalized comment:
- The zebrafish validation subsection should say explicitly that the benchmark uses a hard-masked genome and should explain in one sentence what makes that substrate degraded for annotation.

Proposed action:
- Rename the subsection and add a lead sentence explaining that repeat masking removes much of the native exon signal.

Notes:
- Implemented on 2026-03-23.

### C55. Tighten scRNA paragraph structure and immune-state wording

- Date received: 2026-03-23
- From: Second author
- Manuscript section: Results; scRNA-seq analysis
- Category: Results and interpretation
- Priority: High
- Status: Resolved

Raw comment:
> are they stress markers? also aren't ferritin and iron the same thing?
>
> These markers are not generic background genes. you seperate ur paragraphs interestingly. if you are still talking about previous paragraph they should be together.
>
> if you have time add VLRC? bc its technically is mroe abudanct than A but also i think its fine

Formalized comment:
- The scRNA Results should use more precise wording for the iron-linked clusters, improve the transition into the rescued-marker paragraph, and keep the VLR framing focused on the cluster programs most directly used in the manuscript.

Proposed action:
- Replace vague `stress-response` wording with a more specific redox-oriented description, improve the paragraph transition around rescued-marker burden, and keep the main cluster framing centered on the VLRA/VLRB-linked programs used in the figures.

Notes:
- Implemented on 2026-03-23.
- A separate VLRC expansion was not added in this pass because the compact four-state summary and figure annotations are organized around the VLRA/VLRB-linked split.

### C56. Push the Discussion toward interpretation and tool comparison rather than result restatement

- Date received: 2026-03-23
- From: Second author
- Manuscript section: Discussion
- Category: Major scientific concerns
- Priority: High
- Status: Resolved

Raw comment:
> a lot of ur sentences I read a sentence and im like wtf. and then i look and the next sentence has what should have been in the first sentence.
>
> I dont think you need to restate everything in results. you don't need actual numbers. Instead this is where you speculate on ur results and talk about what the results mean.
>
> try to bring this in to speclate on what the results mean not jsut restating them.

Formalized comment:
- The Discussion should state the bottleneck directly, compare the framework more explicitly to other annotation tools, reduce repetitive result restatement, and use the iron-linked immune states to discuss biological implications and uncertainty rather than replaying the Results.

Proposed action:
- Rewrite the opening Discussion paragraphs so they define the post-discovery naming problem up front, contrast the manuscript's semantic-assignment contribution with BRAKER2 and ANNEVO, and replace result recap with cautious interpretation of the iron-linked immune states.

Notes:
- Implemented on 2026-03-23.

### C57. Restore the explicit framing question in the Introduction

- Date received: 2026-03-23
- From: Second author
- Manuscript section: Introduction
- Category: Writing and organization
- Priority: Medium
- Status: Resolved

Raw comment:
> she liked the question that we had in our intro.

Formalized comment:
- The Introduction should keep an explicit framing question so readers can see the central problem before the framework is introduced.

Proposed action:
- Add one direct question after the ANNEVO/setup paragraph that states the core problem in plain terms and leads into the framework paragraph.

Notes:
- Implemented on 2026-03-23.


### C58. Strengthen abstract framing around structural conservation

- Date received: 2026-03-28
- From: Duane R. Wesemann, MD, PhD
- Manuscript section: Abstract
- Category: Writing and organization
- Priority: High
- Status: Resolved

Raw comment:
> consider making the point about structural conservation is more durable than primary sequence over time.

Formalized comment:
- The abstract should state more directly that structural protein similarity often persists longer than primary amino-acid sequence similarity across deep evolutionary time.

Proposed action:
- Reframe the opening abstract sentence and closing take-home sentence to make the structure-versus-sequence contrast explicit.

Notes:
- Source: TBL_bioFM_draft_03242026.

### C59. Clarify what “recoverable by alignment alone” means

- Date received: 2026-03-28
- From: Duane R. Wesemann, MD, PhD
- Manuscript section: Abstract
- Category: Writing and organization
- Priority: High
- Status: Resolved

Raw comment:
> any chance this could be framed more clearly? is this implying that identity is or has been required for discovery?

Formalized comment:
- The abstract should make clear that the manuscript is discussing confidence of protein-level assignment by alignment, not whether sequence identity is required to discover genes in the first place.

Proposed action:
- Rewrite the abstract language around alignment so it refers to assignment or naming by protein-sequence alignment alone.

Notes:
- Source: TBL_bioFM_draft_03242026.

### C60. Define early specialized terminology for general readers

- Date received: 2026-03-28
- From: Duane R. Wesemann, MD, PhD
- Manuscript section: Introduction
- Category: Writing and organization
- Priority: High
- Status: Resolved

Raw comment:
> assumed reader knows?

Formalized comment:
- The Introduction should define specialized framing terms early enough for a broad biology audience.

Proposed action:
- Add plain-language definitions where specialized terms first appear.

Notes:
- Source: TBL_bioFM_draft_03242026.

### C61. Define “primary sequence” on first use

- Date received: 2026-03-28
- From: Duane R. Wesemann, MD, PhD
- Manuscript section: Introduction
- Category: Writing and organization
- Priority: Medium
- Status: Resolved

Raw comment:
> primary sequence?

Formalized comment:
- The manuscript should specify that “primary sequence” refers to the amino-acid sequence of the protein.

Proposed action:
- Replace ambiguous uses of “primary sequence” with “primary amino-acid sequence” where appropriate.

Notes:
- Source: TBL_bioFM_draft_03242026.

### C62. Define additional undefined term in the Introduction

- Date received: 2026-03-28
- From: Duane R. Wesemann, MD, PhD
- Manuscript section: Introduction
- Category: Writing and organization
- Priority: Medium
- Status: Resolved

Raw comment:
> defined?

Formalized comment:
- The Introduction should define terms that may not be standard outside computational genomics.

Proposed action:
- Add a short definition at first use rather than relying on field-specific shorthand.

Notes:
- Source: TBL_bioFM_draft_03242026.

### C63. Explain how embedding-based assignment differs from sequence alignment

- Date received: 2026-03-28
- From: Duane R. Wesemann, MD, PhD
- Manuscript section: Introduction
- Category: Results and interpretation
- Priority: High
- Status: Resolved

Raw comment:
> was this superior to regular primary sequence alignment? if so, how?

Formalized comment:
- The Introduction should explain more explicitly how the embedding-based assignment step extends conventional protein-sequence alignment and why it helps in the twilight-zone regime.

Proposed action:
- Add one or two sentences clarifying that embeddings complement rather than replace alignment, with the advantage appearing when structural similarity persists after primary sequence diverges.

Notes:
- Source: TBL_bioFM_draft_03242026.

### C64. Define the two uses of “orphan”

- Date received: 2026-03-28
- From: Duane R. Wesemann, MD, PhD
- Manuscript section: Introduction
- Category: Writing and organization
- Priority: High
- Status: Resolved

Raw comment:
> consider defining the two kinds of orphan..

Formalized comment:
- The Introduction should distinguish between truly taxonomically restricted genes and annotation orphans that lack a detectable homolog under current search settings.

Proposed action:
- Add a sentence at first use defining the two common meanings of “orphan.”

Notes:
- Source: TBL_bioFM_draft_03242026.

### C65. Blank Word comment marker in the Introduction

- Date received: 2026-03-28
- From: Duane R. Wesemann, MD, PhD
- Manuscript section: Introduction
- Category: Writing and organization
- Priority: Low
- Status: Deferred

Raw comment:
> [blank comment, location marker only]

Formalized comment:
- A location marker appears in the Word draft without explanatory text.

Proposed action:
- Leave this item deferred unless the original context can be recovered from the marked draft.

Notes:
- Source: TBL_bioFM_draft_03242026.

### C66. Reconsider Fc epsilon receptor wording

- Date received: 2026-03-28
- From: Duane R. Wesemann, MD, PhD
- Manuscript section: Results §3.2
- Category: Results and interpretation
- Priority: High
- Status: Resolved

Raw comment:
> word choice

Formalized comment:
- The Results should avoid wording that implies lamprey uses mammalian Fc epsilon receptor biology in a literal one-to-one way.

Proposed action:
- Remove or reframe the Fc epsilon receptor example and clarify that pathway labels come from human Reactome sets.

Notes:
- Source: TBL_bioFM_draft_03242026.

### C67. Add clearer take-home sentences at section ends

- Date received: 2026-03-28
- From: Duane R. Wesemann, MD, PhD
- Manuscript section: Results
- Category: Writing and organization
- Priority: High
- Status: Resolved

Raw comment:
> consider adding a summary take home message for each results section. ...these data illustrate that......

Formalized comment:
- Each Results subsection should close with a short take-home sentence that states what the data show.

Proposed action:
- Strengthen or add end-of-subsection synthesis sentences in the Results.

Notes:
- Source: TBL_bioFM_draft_03242026.

### C68. Avoid implying mammalian Fc epsilon biology in lamprey

- Date received: 2026-03-28
- From: Duane R. Wesemann, MD, PhD
- Manuscript section: Results §3.2/§3.3
- Category: Major scientific concerns
- Priority: High
- Status: Resolved

Raw comment:
> epsilon here denotes something that only exists in mammals. difficult to interpret what is meant by fc epsilon receptor signaling in this context

Formalized comment:
- The manuscript should not imply that a mammalian Fc epsilon receptor pathway exists in lamprey in the same form simply because a mapped human Reactome gene set scores in the analysis.

Proposed action:
- Replace the example in the prose and clarify that the pathway labels are imported from orthology-mapped human Reactome sets.

Notes:
- Source: TBL_bioFM_draft_03242026.

### C69. Clarify the MHC implication of pathway naming

- Date received: 2026-03-28
- From: Duane R. Wesemann, MD, PhD
- Manuscript section: Results §3.3
- Category: Results and interpretation
- Priority: Medium
- Status: Resolved

Raw comment:
> on that note, this invovled MHC....

Formalized comment:
- The manuscript should clarify that pathway names such as antigen cross-presentation are human reference labels and do not imply identical mammalian MHC biology in lamprey.

Proposed action:
- Add a sentence explaining the interpretation limits of the imported human pathway labels.

Notes:
- Source: TBL_bioFM_draft_03242026.

### C70. Clarify the immunoglobulin implication of pathway naming

- Date received: 2026-03-28
- From: Duane R. Wesemann, MD, PhD
- Manuscript section: Results §3.3
- Category: Results and interpretation
- Priority: Medium
- Status: Resolved

Raw comment:
> immunoglobulins....

Formalized comment:
- The manuscript should avoid language that sounds like a direct claim about mammalian immunoglobulin systems when discussing orthology-mapped pathway labels in lamprey.

Proposed action:
- Fold this clarification into the paragraph that explains how the human Reactome labels should be read.

Notes:
- Source: TBL_bioFM_draft_03242026.

### C71. Define what “gene structure” means

- Date received: 2026-03-28
- From: Duane R. Wesemann, MD, PhD
- Manuscript section: Results / Discussion
- Category: Writing and organization
- Priority: High
- Status: Resolved

Raw comment:
> what is meant here by gene structure

Formalized comment:
- The manuscript should define “gene structure” in concrete terms rather than assuming the phrase is self-explanatory.

Proposed action:
- Replace or gloss “gene structure” with explicit terms such as exon-intron boundaries, coding coordinates, and transcript boundaries where needed.

Notes:
- Source: TBL_bioFM_draft_03242026.

### C72. Clarify “symbol-level deduplication”

- Date received: 2026-03-28
- From: Duane R. Wesemann, MD, PhD
- Manuscript section: Results / Discussion
- Category: Writing and organization
- Priority: High
- Status: Resolved

Raw comment:
> still wrestling with this phrase

Formalized comment:
- The manuscript should replace “symbol-level deduplication” with plainer language that explains what was collapsed and why.

Proposed action:
- Rewrite the phrase in terms of collapsing loci that share the same resolved orthology label or display name.

Notes:
- Source: TBL_bioFM_draft_03242026.

### C73. Reduce distracting right-margin justification and hyphenation

- Date received: 2026-03-28
- From: Duane R. Wesemann, MD, PhD
- Manuscript section: Global formatting
- Category: Journal and formatting
- Priority: Medium
- Status: Resolved

Raw comment:
> these hyphens come up a lot. could be distracting. consider not justifying the right margin

Formalized comment:
- The manuscript layout should avoid aggressive right-margin justification that increases visible hyphenation.

Proposed action:
- Switch the document body to ragged-right formatting.

Notes:
- Source: TBL_bioFM_draft_03242026.

### C74. Add more explicit explanation of the collapsing step

- Date received: 2026-03-28
- From: Duane R. Wesemann, MD, PhD
- Manuscript section: Results / Discussion
- Category: Methods and reproducibility
- Priority: High
- Status: Resolved

Raw comment:
> could use some explanation of what this is

Formalized comment:
- The manuscript should explain the collapsing step more plainly so readers understand how loci were consolidated after assignment.

Proposed action:
- Add a short explanation when the manuscript describes the post-assignment collapse of loci.

Notes:
- Source: TBL_bioFM_draft_03242026.

### C75. Make the BRAKER2/ANNEVO comparison more explicit

- Date received: 2026-03-28
- From: Duane R. Wesemann, MD, PhD
- Manuscript section: Results / Discussion
- Category: Writing and organization
- Priority: High
- Status: Resolved

Raw comment:
> consider more explicit language of what's going on

Formalized comment:
- The Discussion should state more directly that BRAKER2 and ANNEVO operate on the discovery side of the problem, whereas the manuscript focuses on post-discovery biological assignment.

Proposed action:
- Rewrite the comparison paragraph in more explicit operational terms.

Notes:
- Source: TBL_bioFM_draft_03242026.

### C76. Define the comparison term in the Discussion

- Date received: 2026-03-28
- From: Duane R. Wesemann, MD, PhD
- Manuscript section: Discussion
- Category: Writing and organization
- Priority: Medium
- Status: Resolved

Raw comment:
> does this have a definition?

Formalized comment:
- The Discussion should define the specific comparison term or shorthand in the ANNEVO/BRAKER2 paragraph instead of assuming the reader can infer it.

Proposed action:
- Replace the shorthand with an explicit description of the model output being compared.

Notes:
- Source: TBL_bioFM_draft_03242026.

### C77. Remove defensive tone from iron-state interpretation

- Date received: 2026-03-28
- From: Duane R. Wesemann, MD, PhD
- Manuscript section: Discussion
- Category: Writing and organization
- Priority: High
- Status: Resolved

Raw comment:
> seems defensive

Formalized comment:
- The Discussion should present the uncertainty around the iron-linked states more directly and less defensively.

Proposed action:
- Rewrite the paragraph so it states the unresolved biological question plainly without sounding apologetic.

Notes:
- Source: TBL_bioFM_draft_03242026.

### C78. End the paper with a stronger concluding note

- Date received: 2026-03-28
- From: Duane R. Wesemann, MD, PhD
- Manuscript section: Limitations / end of main text
- Category: Writing and organization
- Priority: High
- Status: Resolved

Raw comment:
> consider an ending that is more of a general conclusion and/or more general forward thinking / aspirational/inspirational and/or the overall conclusion or take home point here

Formalized comment:
- The end of the main text should close on a stronger general conclusion rather than ending on a narrow limitations-forward-directions cadence.

Proposed action:
- Add a broader final sentence that states the general take-home point of the framework.

Notes:
- Source: TBL_bioFM_draft_03242026.

### C79. Acknowledgements punctuation cleanup

- Date received: 2026-03-28
- From: Jessica Chen
- Manuscript section: Acknowledgements
- Category: Journal and formatting
- Priority: Low
- Status: Resolved

Raw comment:
> changed "and" → "," (before "the U.S. Geological Survey...")

Formalized comment:
- The Acknowledgements sentence should use punctuation that cleanly separates the thank-you clauses.

Proposed action:
- Replace the conjunction before the USGS acknowledgment with a comma.

Notes:
- Source: Overleaf tracked changes, March 27.

### C80. Add BWH Flow Core acknowledgement

- Date received: 2026-03-28
- From: Jessica Chen
- Manuscript section: Acknowledgements
- Category: Journal and formatting
- Priority: Medium
- Status: Resolved

Raw comment:
> Added: ", and Grigoriy Losyev from the Brigham and Women's Hospital (BWH) Flow Core for assistance with flow cytometry and fluorescence-activated cell sorting (FACS)."

Formalized comment:
- The Acknowledgements should thank Grigoriy Losyev and the BWH Flow Core for assistance with flow cytometry and FACS.

Proposed action:
- Add the acknowledgment sentence exactly or in equivalent form.

Notes:
- Source: Overleaf tracked changes, March 27.

### C81. Add F31 grant to funding statement

- Date received: 2026-03-28
- From: Jessica Chen
- Manuscript section: Declarations / Funding
- Category: Journal and formatting
- Priority: Medium
- Status: Resolved

Raw comment:
> Added grant: "F31AI186232 (JWC);" to the NIH grants list

Formalized comment:
- The Funding statement should include F31AI186232 associated with JWC.

Proposed action:
- Add the grant to the NIH funding list.

Notes:
- Source: Overleaf tracked changes, March 27.

### C82. Add Ragon Foundation and Hypothesis Fund to funding statement

- Date received: 2026-03-28
- From: User / manuscript update
- Manuscript section: Declarations / Funding
- Category: Journal and formatting
- Priority: Medium
- Status: Resolved

Raw comment:
> Please add two additional funding sources to the Declarations/Funding section in lamprey_sn.tex: the Philip and Susan Ragon Foundation, and The Hypothesis Fund. Add them in a natural place in the existing funding sentence. Also note them in COLLEAGUE_COMMENTS_LOG.md as applied.

Formalized comment:
- The Funding statement should include support from the Philip and Susan Ragon Foundation and The Hypothesis Fund.

Proposed action:
- Add both funders to the existing funding sentence in a natural position near the other foundation and institutional support items.

Notes:
- Applied in `lamprey_sn.tex` and logged here on 2026-03-28.

### C83. Discussion wording: "homolog assignment" -> "cross-species similarity mapping"

- Date received: 2026-04-13
- From: Duane R. Wesemann, MD, PhD
- Manuscript section: Discussion (paragraph 1)
- Category: Writing and organization
- Priority: Medium
- Status: Resolved

Raw comment:
> [tracked change in Lanser_etal_04062026_dwComments.docx]

Formulated comment:
- Replace "but homolog assignment still becomes difficult" with "but cross-species similarity mapping still becomes difficult" for clarity and precision.

Proposed action:
- Substitute the phrase in the Discussion opening paragraph.

Notes:
- Applied in `lamprey_sn.tex` on 2026-04-13.

---

### C84. Results: doublet sentence reword + VLR lineage note with new citations

- Date received: 2026-04-13
- From: Duane R. Wesemann, MD, PhD
- Manuscript section: Results (doublet/mixed-state paragraph)
- Category: Scientific content
- Priority: High
- Status: Resolved (with citation flag)

Raw comment:
> [tracked changes in Lanser_etal_04062026_dwComments.docx; new sentence added citing PMID:40664669, PMID:37542721, and PMID:20660745]

Formulated comment:
- Change "argues against technical admixture and supports these clusters as mixed-function immune states in the lamprey blood compartment." to "argues against technical admixture and is consistent with these clusters representing mixed-function immune states in the lamprey blood compartment."
- Append new sentence: "We note that multiple T-like VLR lineages exist in lamprey, including VLRC and additional recently described VLR classes (citations); therefore, the VLRA-associated cluster identified here likely reflects a broader T-like transcriptional state rather than a one-to-one mapping to a single receptor-defined lineage."

Proposed action:
- Apply reworded sentence and append new sentence with citations.

Notes:
- Applied in `lamprey_sn.tex` on 2026-04-13 using `\citep{guo2009lamprey}` (PMID:20660745, already in references.bib).
- Added PMID:40664669 and PMID:37542721 to `references.bib` on 2026-04-13 and included them in the inline citation list.

---

### C85. Discussion: explicit VLRA/VLRB transcriptional-state clarification

- Date received: 2026-04-13
- From: Duane R. Wesemann, MD, PhD
- Manuscript section: Discussion (single-cell/mixed adaptive-state paragraph)
- Category: Scientific content
- Priority: High
- Status: Resolved

Raw comment:
> [tracked changes in Lanser_etal_04062026_dwComments.docx; added clarification that VLRA/VLRB labels denote transcriptional states, not direct receptor expression]

Formulated comment:
- Replace "states next to the VLRA- and VLRB-associated adaptive clusters. Those cells combine..." with expanded text clarifying that: (1) "VLRA-associated" and "VLRB-associated" denote clusters enriched for transcripts mapping to those receptor programs, not direct protein-level measurement; (2) because multiple VLR genes exist beyond VLRA and VLRB, these clusters represent broader T-like and B-like transcriptional states rather than exhaustive receptor-defined populations.

Proposed action:
- Replace the phrase in the Discussion and add two clarifying sentences before continuing with the existing text.

Notes:
- Applied in `lamprey_sn.tex` on 2026-04-13.

---

### C86. Supplement S5 caption: rephrase final diagnostic sentence

- Date received: 2026-04-13
- From: Duane R. Wesemann, MD, PhD
- Manuscript section: Supplement / Figure S5 caption
- Category: Writing and organization
- Priority: Medium
- Status: Resolved

Raw comment:
> [tracked change in supplement_Lanser_etal_04062026_dwComments.docx]

Formulated comment:
- Change "These diagnostics support the main-text interpretation that the mixed adaptive-state/iron-recycling signature reflects a biological state rather than a clustering artifact." to "These diagnostics are consistent with a biological origin of the mixed adaptive-state/iron-recycling signature and argue against a simple clustering artifact."

Proposed action:
- Substitute the final sentence of the Fig. S5 caption.

Notes:
- Applied in `lamprey_supplement.tex` on 2026-04-13.

---

### C87. Global terminology pass: avoid overclaiming homology/orthology

- Date received: 2026-04-13
- From: Duane R. Wesemann, MD, PhD
- Manuscript section: Global terminology across main text and supplement
- Category: Major scientific concerns
- Priority: High
- Status: Resolved

Raw comment:
> The term “homolog” has a specific meaning (shared evolutionary ancestry), and in this context we are not directly establishing that. What we have is structural similarity and embedding-based mapping, which may reflect homology but could also arise from convergent similarity. I therefore shifted wording toward “similarity-based” or “cross-species similarity mapping/assignment” to keep the claims aligned with what the data support. This applies in several places across the manuscript. Please consider updating for consistency if you come across any I missed.

Formalized comment:
- Replace residual uses of `homolog`/`ortholog` language in places where the manuscript is describing embedding-based label transfer or structural similarity mapping rather than direct demonstration of shared ancestry.

Proposed action:
- Do a global pass across `lamprey_sn.tex` and `lamprey_supplement.tex`, converting those statements to `cross-species similarity mapping`, `human-match label`, `label group`, or `structural similarity` where appropriate, while preserving true ortholog-set references in external validation contexts.

Notes:
- Applied on 2026-04-13 in `lamprey_sn.tex` and `lamprey_supplement.tex`.
- Updated abstract, Introduction, Methods, figure captions, Discussion, and Supplementary Methods for terminology consistency.

---

### C88. Clarify model-level outputs versus gene-level interpretation

- Date received: 2026-04-13
- From: Duane R. Wesemann, MD, PhD
- Manuscript section: Main text and supplement
- Category: Results and interpretation
- Priority: High
- Status: Resolved

Raw comment:
> I tried to consistently separate model-level outputs from gene-level biological interpretation. The distinction between semantic inputs, catalog loci, and biologically distinct genes is important, especially given the scale of the rescue space. Tightening this helps the paper read as both rigorous and credible.

Formalized comment:
- Make sure the manuscript consistently distinguishes translated protein models, catalog loci, and biologically distinct genes, especially when reporting rescue-space totals and grouped annotation counts.

Proposed action:
- Tighten wording in the abstract, Methods, Discussion, and figure captions so grouped counts are described as model-, label-, or catalog-level outputs rather than direct counts of distinct genes.

Notes:
- Reinforced on 2026-04-13 during the terminology pass, including `translated protein models`, `catalog loci`, and `cross-species label groups` wording in `lamprey_sn.tex` and `lamprey_supplement.tex`.

---

### C89. Benchmark framing: masking versus evolutionary divergence

- Date received: 2026-04-13
- From: Duane R. Wesemann, MD, PhD
- Manuscript section: Discussion / Future directions
- Category: Major scientific concerns
- Priority: Medium
- Status: Resolved

Raw comment:
> The masking benchmark tests whether genes can be recovered when sequence information is missing, whereas a comparison across divergent vertebrates such as shark would test whether relationships can be recovered when sequence is present but no longer alignable, which is more directly aligned with the core claim of the framework.

Formalized comment:
- Acknowledge that the zebrafish masking analysis is a lower-bound stress test, but not a complete proxy for the evolutionary-comparison regime that motivates the framework.

Proposed action:
- Add one sentence in `Limitations` clarifying what the masking benchmark does and does not test, and add one sentence in `Future directions` naming a closer vertebrate benchmark such as shark as the next biologically aligned validation.

Notes:
- Applied in `lamprey_sn.tex` on 2026-04-13.

---

### C90. Direct reconciliation against copied Word file

- Date received: 2026-04-13
- From: Duane R. Wesemann, MD, PhD
- Manuscript section: Main text / copied `Lanser_etal_04062026_dwComments.docx`
- Category: Writing and organization
- Priority: High
- Status: Resolved

Raw comment:
> Tracked changes accepted from `Lanser_etal_04062026_dwComments.docx`; verify against the actual Word file rather than a summary.

Formalized comment:
- Reconcile the main manuscript TeX directly against the copied Word document so any tracked wording not captured in the earlier summary is reflected in `lamprey_sn.tex`.

Proposed action:
- Extract Duane-authored tracked changes from the `.docx`, compare them paragraph by paragraph to the LaTeX source, and apply the missing edits in the abstract, Introduction, vertebrate-cohort section, single-cell subsection title/body, and Discussion.

Notes:
- Completed on 2026-04-13 after the Word file was copied into the repository root as `Lanser_etal_04062026_dwComments.docx`.
- Added `_duane_docx_tracked_changes.txt` in `sn-article-template/` as a local extraction aid while reconciling the tracked changes.

---

### C91. Direct reconciliation against copied supplement Word file

- Date received: 2026-04-13
- From: Duane R. Wesemann, MD, PhD
- Manuscript section: Supplement / copied `supplement_Lanser_etal_04062026_dwComments.docx`
- Category: Supplementary materials
- Priority: Medium
- Status: Resolved

Raw comment:
> Tracked changes accepted from `supplement_Lanser_etal_04062026_dwComments.docx`; verify against the actual Word file rather than a summary.

Formalized comment:
- Reconcile the supplement TeX directly against the copied supplement Word document so any tracked wording not captured in the earlier summary is reflected in `lamprey_supplement.tex`.

Proposed action:
- Extract Duane-authored tracked changes from the supplement `.docx`, compare them to `lamprey_supplement.tex`, and patch the supplement if needed.

Notes:
- Completed on 2026-04-13 after the Word file was copied into the repository root as `supplement_Lanser_etal_04062026_dwComments.docx`.
- Added `_duane_supp_docx_tracked_changes.txt` in `sn-article-template/` as a local extraction aid.
- The supplement Word file contained one Duane-authored tracked wording change, corresponding to the final sentence of Fig. S5; `lamprey_supplement.tex` already matched that wording, so no additional TeX edit was required.

---

### C92. Abstract wording: soften `assigns cross-species labels`

- Date received: 2026-05-03
- From: Duane R. Wesemann, MD, PhD
- Manuscript section: Abstract; Results
- Category: Results and interpretation
- Priority: Medium
- Status: Resolved

Raw comment:
> In the abstract and a few places in the Results, I would consider softening “assigns cross-species labels” to something like “derives cross-species similarity assignments,” just to keep everything aligned with the distinction between similarity and evolutionary inference.

Formalized comment:
- Replace wording that implies direct label assignment with wording that states the manuscript derives cross-species similarity assignments.

Proposed action:
- Update the abstract and the matching Results/Discussion passages to use `derives cross-species similarity assignments` or equivalent phrasing.

Notes:
- Applied in `lamprey_sn.tex` on 2026-05-03.

---

### C93. Terminology pass: `assignment` versus `label` versus `mapping`

- Date received: 2026-05-03
- From: Duane R. Wesemann, MD, PhD
- Manuscript section: Main text terminology
- Category: Writing and organization
- Priority: Medium
- Status: Resolved

Raw comment:
> Related to that, a quick consistency pass on “assignment” vs “label” vs “mapping” would help keep the terminology fully coherent throughout.

Formalized comment:
- Keep `mapping` for the embedding-based process, `assignment` for per-locus outputs, and `label group` for collapsed grouped summaries.

Proposed action:
- Do a focused consistency pass across the abstract, Introduction, figure caption, and Discussion to align those three terms with their intended uses.

Notes:
- Applied in `lamprey_sn.tex` on 2026-05-03.

---

### C94. Clarify VLRA/VLRB wording as transcript-associated cluster programs

- Date received: 2026-05-03
- From: Duane R. Wesemann, MD, PhD
- Manuscript section: Results; scRNA-seq subsection
- Category: Results and interpretation
- Priority: High
- Status: Resolved

Raw comment:
> The VLRA+/VLRB+ language in the abstract is fine, but just make sure the Results clearly state that these reflect transcript association rather than direct receptor measurement, and that other VLR lineages are not excluded by the clustering.

Formalized comment:
- State earlier in the scRNA Results subsection that the `VLRA+` and `VLRB+` labels denote transcript-associated cluster programs rather than direct receptor measurement, and that the clustering does not exclude additional VLR lineages.

Proposed action:
- Rewrite the first VLR-defining paragraph in the scRNA Results subsection so it states transcript association, non-exclusion of other VLR lineages, and the cluster-program interpretation before the downstream cluster descriptions.

Notes:
- Applied in `lamprey_sn.tex` on 2026-05-03.

---

### C95. Confirm elephant shark benchmark framing

- Date received: 2026-05-03
- From: Duane R. Wesemann, MD, PhD
- Manuscript section: Elephant shark benchmark
- Category: Results and interpretation
- Priority: Low
- Status: Resolved

Raw comment:
> The elephant shark benchmark reads well as a lower-bound stress test. I think the current framing is appropriate.

Formalized comment:
- Keep the current lower-bound stress-test framing for the elephant shark benchmark.

Proposed action:
- No text change required; confirm that the current framing remains in place.

Notes:
- Verified against `lamprey_sn.tex` on 2026-05-03. No manuscript edit was needed for this point.

---

### C96. Make the hybrid scRNA merge strand-aware before the journal version

- Date received: 2026-05-12
- From: Post-preprint review planning
- Manuscript section: Methods; scRNA reference construction
- Category: Methods and implementation
- Priority: High
- Status: Open

Raw comment:
> For the hybrid reference build, the strategy to filter out Evo2 predictions that overlap Ensembl UTRs is the right call for 10x data to avoid UMI siphoning. Since 10x 5' chemistry is strand specific, Cell Ranger handles opposite strand overlaps perfectly. I wanted to ensure the custom filtering script used for the merge was strand aware. If it filtered strictly by coordinates, we might have accidentally deleted valid Evo2 genes on the reverse strand that would not have actually competed for reads.

Formalized comment:
- Patch the hybrid-reference merge so opposite-strand overlaps are retained and only same-strand read-competition conflicts are removed.

Proposed action:
- Update the RefSeq-backed scRNA merge logic to respect strand, rebuild the hybrid reference, rerun the whole-blood counts, and refresh the Methods and Results numbers.

Notes:
- Also tracked in `JOURNAL_SUBMISSION_CHECKLIST.md` as an open journal-submission item.

---

### C97. Do not let the elephant shark stress test carry the validation story alone

- Date received: 2026-05-12
- From: Post-preprint review planning
- Manuscript section: Validation benchmark; Results framing
- Category: Results and interpretation
- Priority: High
- Status: Open

Raw comment:
> The elephant shark stress test honestly hurts more than it helps when read alone — strict setting rescues 12 of 1,932 withheld genes and bumps coverage from 0.9005 to 0.9011. You're right to frame it as a lower bound, but a reviewer will read it as "the method barely works on the only ground-truth benchmark in the paper." Everything else I'd suggest flows from closing that gap.

Formalized comment:
- Keep the lower-bound framing, but pair the elephant shark stress test with stronger companion evidence before journal submission.

Proposed action:
- Add structural and benchmark context so the elephant shark panel reads as one lower-bound validation slice rather than as the sole ground-truth proof.

Notes:
- The manuscript framing can stay. The surrounding validation package needs to expand.

---

### C98. Promote the AlphaFold rescue/docking case study into the main Results

- Date received: 2026-05-12
- From: Post-preprint review planning
- Manuscript section: Results; Discussion
- Category: Results and interpretation
- Priority: High
- Status: Open

Raw comment:
> Your AlphaFold docking data is the single highest-impact addition. Build a new results section around it. The reason this lands harder than the rest of the rescue evidence is that it converts the central claim — "structural signal persists past the twilight zone" — from a statement about ESM-2 embedding cosines into a statement about actual 3D structure and, critically, preserved interaction interfaces. The chain of inference you want is: (1) rescued/alignment-dark lamprey locus, (2) AlphaFold structure matches predicted vertebrate ortholog at TM-score level, (3) AlphaFold-Multimer recovers a plausible receptor–ligand complex with reasonable ipTM/pTM, (4) interface residues are conserved or convergent with the vertebrate complex. If even one or two of your cytokine pairs sit in the alignment-dark or twilight-zone class, that becomes the strongest figure in the paper — it directly anchors the immune-biased cohort and Fig. 3D's family-expansion story to a concrete, structurally validated example. I'd lead the discussion with this case study rather than burying it.

Formalized comment:
- Build the journal-version Results and Discussion around a structural case study that connects rescue, fold, docking, and interface support.

Proposed action:
- Identify the strongest promoted cytokine case or cases, write a new structural-validation subsection, and move that example toward the front of the Discussion.

Notes:
- The current IL4R-axis output is the leading candidate set for this addition.

---

### C99. Add Foldseek as the structural baseline

- Date received: 2026-05-12
- From: Post-preprint review planning
- Manuscript section: Results; Methods; benchmarking
- Category: Comparative baseline
- Priority: High
- Status: Open

Raw comment:
> Foldseek comparison is close to mandatory at this point. It's the obvious "why didn't you just use this" question. Run Foldseek on ESMFold or AlphaFold structures of a representative slice of your catalog and compare hit recovery to the embedding-based rescue. The honest finding is probably that they're complementary — embeddings catch some divergent cases Foldseek misses because of fold-level remodeling, and Foldseek confirms a large fraction of your high-confidence calls. Either way, framing your method against Foldseek instead of just DIAMOND defangs the most predictable reviewer critique.

Formalized comment:
- Benchmark the structural rescue story against Foldseek rather than only against DIAMOND.

Proposed action:
- Run Foldseek on a representative rescued subset, compare recovery against embeddings and DIAMOND, and report agreement and disagreement directly.

Notes:
- Focused Foldseek checks already exist for the promoted IL4R lead. The journal version needs a broader comparison.

---

### C100. Strengthen the sequence baseline for the alignment-dark subset

- Date received: 2026-05-12
- From: Post-preprint review planning
- Manuscript section: Results; Methods; benchmarking
- Category: Comparative baseline
- Priority: High
- Status: Open

Raw comment:
> A more rigorous sequence baseline. Right now your "alignment-dark" claim is anchored to DIAMOND --sensitive with e-value 1e-3. Reviewers will push on this. Add HHpred/HHblits (profile–profile) and jackhmmer iterative search against UniRef on at least the alignment-dark subset, and report what fraction remain genuinely undetectable. Whatever survives that gauntlet is a much harder number to dismiss than 21,184.

Formalized comment:
- Re-derive the `alignment-dark` subset after stronger profile-based and iterative sequence searches.

Proposed action:
- Run HHpred or HHblits plus jackhmmer on the alignment-dark subset or a representative subset and update the reported counts accordingly.

Notes:
- Any locus that remains dark after this step becomes much stronger evidence for the paper's central claim.

---

### C101. Add synteny support for a prioritized rescued subset

- Date received: 2026-05-12
- From: Post-preprint review planning
- Manuscript section: Results; Supplement
- Category: Orthogonal support
- Priority: Medium
- Status: Open

Raw comment:
> Synteny support for a subset. For rescued loci that map near a predicted vertebrate ortholog, check whether flanking lamprey genes are syntenic with the vertebrate locus. Vakirlis et al. (your own citation) sets up the natural framing here. Even synteny support for 20–30% of high-confidence rescues would meaningfully shift the interpretation.

Formalized comment:
- Add locus-context support for a subset of high-confidence rescued assignments.

Proposed action:
- Test local synteny for prioritized rescued loci and add a short Results or Supplementary statement if the support rate is meaningful.

Notes:
- This should focus on manuscript-relevant loci rather than on the entire catalog.

---

### C102. Add a companion validation benchmark and smaller robustness analyses

- Date received: 2026-05-12
- From: Post-preprint review planning
- Manuscript section: Validation; Supplement
- Category: Robustness analysis
- Priority: Medium
- Status: Open

Raw comment:
> Validation on a less-divergent test case. You note this in future work, but a single supplementary figure doing the full pipeline on a moderately-annotated teleost or on hagfish — where you have real orthology truth and can compute precision/recall at the rescue-call level rather than the withheld-gene level — would do a lot of work. Hagfish is the obvious choice since it preserves the cyclostome framing.
>
> Smaller things worth doing: sensitivity analysis around the 0.9587/0.9745 thresholds (a curve, not a single cutoff); ablation across ESM-2 model sizes or layers so it doesn't look like a hyperparameter just happened to work; a clearer accounting of how many of the 21,391 rescue loci collapse onto distinct vertebrate families once duplicates and fragments are removed, since reviewers will absolutely re-derive this number.

Formalized comment:
- Add one more biologically aligned validation layer and strengthen the journal supplement with threshold, ablation, and deduplicated-count analyses.

Proposed action:
- Run a companion benchmark if feasible, and otherwise make sure the journal supplement includes threshold curves, an ESM-2 ablation, and a raw-versus-collapsed rescue count table.

Notes:
- The companion benchmark is the most expensive optional addition in this batch.

---

### C103. Elevate the hagfish companion benchmark above most remaining validation work

- Date received: 2026-05-12
- From: Post-preprint review planning
- Manuscript section: Validation strategy
- Category: Prioritization
- Priority: High
- Status: Open

Raw comment:
> The hagfish benchmark (Priority 3, item 8) deserves to be higher than Medium. Right now your validation rests on (a) the elephant shark stress test, which you correctly demoted, (b) the structural case study, which is one or two loci deep, and (c) various ablations and threshold curves. A precision/recall benchmark on a less-divergent vertebrate with real orthology truth at the rescue-call level is the only thing that gives you a quantitative, generalizable claim about how well the method works at the level it's actually used. Hagfish is the natural choice and the cyclostome framing is a bonus. I'd argue this matters more than the RefSeq rerun for the journal-version validation story, and I'd consider swapping their priorities if time is finite.

Formalized comment:
- For validation-facing work, the hagfish or similar companion benchmark should outrank most remaining robustness analyses and may outrank the RefSeq rerun if time is limited.

Proposed action:
- Elevate the companion benchmark in the journal checklist and make the validation-versus-production tradeoff explicit.

Notes:
- The revised checklist now states that the companion benchmark outranks the RefSeq rerun for the validation story if a schedule tradeoff is necessary.

---

### C104. Recompute the deduplicated rescue count before updating headline framing

- Date received: 2026-05-12
- From: Post-preprint review planning
- Manuscript section: Abstract; Results; figures
- Category: Quantification and reporting
- Priority: High
- Status: Open

Raw comment:
> The deduplicated rescue count (Priority 4, item 12) should happen before you do anything else that depends on the headline numbers, because it changes how the paper is framed everywhere from abstract to figures. The current "21,391 rescued loci" almost certainly contracts substantially once you collapse duplicates and fragments to distinct vertebrate-family mappings, and that contracted number is the one you want to live with in the abstract.

Formalized comment:
- Stabilize the biologically interpretable rescue count before revising abstract and figure language.

Proposed action:
- Move deduplicated rescue counting to the front of the execution order and update any manuscript-facing totals from the collapsed count rather than from the raw locus total.

Notes:
- The revised checklist now treats this as one of the first journal-submission tasks.

---

### C105. Treat the strand-aware merge patch as a bug fix, not as a defensive rerun

- Date received: 2026-05-12
- From: Post-preprint review planning
- Manuscript section: Methods; Fig. 5
- Category: Methods and implementation
- Priority: High
- Status: Open

Raw comment:
> The strand-aware merge patch is a real bug fix, not just a defensive add — depending on how many opposite-strand Evo2 loci got pruned, your gene-recovery improvement could shift up. Worth doing early since Fig. 5 numbers depend on it.

Formalized comment:
- Move the strand-aware merge patch earlier in the journal plan and treat it as a correctness fix that may change the scRNA recovery numbers.

Proposed action:
- Patch the merge early, rerun the whole-blood scRNA comparison, and then update Fig. 5 from the corrected outputs.

Notes:
- The revised checklist now labels this explicitly as a bug fix.

---

### C106. Avoid validation creep and keep only a small number of pillars in the main text

- Date received: 2026-05-12
- From: Post-preprint review planning
- Manuscript section: Full manuscript strategy
- Category: Writing and organization
- Priority: High
- Status: Open

Raw comment:
> There's a risk of validation creep where adding Foldseek, HHpred, jackhmmer, RNS, synteny, hagfish, threshold curves, ablations, and a structural case study makes the paper read defensively rather than confidently. Pick the two or three that you'd lead with in a review response and make sure those land cleanly; the rest can live in the supplement without being hyped in the main text. The RNS confidence analysis is a nice addition but I'd treat it as supplementary unless the confidence score genuinely changes a manuscript conclusion.

Formalized comment:
- Limit the main text to a small number of validation pillars and treat most robustness analyses as supplementary unless they change a core conclusion.

Proposed action:
- Add an explicit main-text guardrail to the journal checklist and demote RNS by default to a supplement-first analysis.

Notes:
- The revised checklist now names the structural case study, the strand-aware scRNA rerun, and the companion benchmark as the main-text pillars.

---

### C107. Run a fast RefSeq pilot overlap check before locking the structural case-study anchor

- Date received: 2026-05-12
- From: Post-preprint review planning
- Manuscript section: Structural case study; featured loci
- Category: Prioritization
- Priority: High
- Status: Open

Raw comment:
> The pilot check for RefSeq overlap with featured rescue examples is missing from the plan. This is the one piece from the last exchange that didn't make it into either document. Before committing to the IL4R axis (or CD83 axis) as the case study anchor, check whether the RefSeq build already names those specific loci. If RefSeq has IL4R-related genes but not the ligand, that's the strongest possible case study because the rescue is asymmetric and AlphaFold-Multimer recovers the pair. If RefSeq has both, you need a different case study locus. If RefSeq has neither, you can proceed as currently planned. This is a few hours of work and de-risks step 3, so it probably belongs as step 0 or 1.5 in the execution order — and as its own log entry, since it's the only piece of upstream information that determines what the lead figure shows.

Formalized comment:
- Add a fast RefSeq pilot overlap check before locking the lead structural case-study figure.

Proposed action:
- Check the featured rescue loci against the current RefSeq-backed baseline, record whether the receptor and ligand are already present, and use that result to decide whether the IL4R or CD83 axis stays the lead case study.

Notes:
- The revised checklist now treats this as the first gate in the execution order.

---

### C108. Make the two-pass deduplicated count explicit

- Date received: 2026-05-12
- From: Post-preprint review planning
- Manuscript section: Abstract; Results; planning logic
- Category: Quantification and reporting
- Priority: High
- Status: Open

Raw comment:
> The deduplication-versus-RefSeq ordering has an unstated tension. Step 1 of the execution order does the deduplicated count on the current Ensembl-anchored catalog, but step 5 reruns everything on RefSeq, at which point the deduplicated count has to be redone. That's fine if the goal of the early dedup is to stabilize the current numbers so the AlphaFold case study can be written against a fixed target, but it means accepting one pass of throwaway counting. The alternative is to do a fast RefSeq pilot first (one to two days, just enough to know which featured rescue examples survive) and then either commit to the RefSeq freeze before counting or proceed on Ensembl with the knowledge of what will shift. Either order is defensible, but it should be explicit which one you're choosing.

Formalized comment:
- Make it explicit whether the early deduplicated rescue count is provisional and whether it will be recomputed after the RefSeq freeze.

Proposed action:
- State in the checklist that the fast RefSeq pilot comes first, that any Ensembl-backed deduplicated count is provisional if computed early, and that the final count must be rerun on the frozen RefSeq-backed catalog.

Notes:
- The revised checklist now uses that exact two-pass structure.

---

### C109. Name zebrafish as the explicit fallback benchmark if hagfish is not feasible

- Date received: 2026-05-12
- From: Post-preprint review planning
- Manuscript section: Validation strategy
- Category: Prioritization
- Priority: Medium
- Status: Open

Raw comment:
> The hagfish fallback should be named. Step 4 says "Decide whether the hagfish benchmark is feasible now. If not, pick the best available moderately annotated vertebrate benchmark." That's correct but leaves the fallback unspecified. Zebrafish is the safer alternative — better annotated, Ensembl Compara provides clean human orthology truth, compute is similar — at the cost of giving up the cyclostome framing. Worth deciding now which way you'd fall back, because if it's zebrafish, you can start setting up the benchmark scaffolding in parallel with the hagfish feasibility check rather than serializing them.

Formalized comment:
- Name zebrafish as the explicit fallback benchmark and start its scaffolding in parallel with the hagfish feasibility check.

Proposed action:
- Update the checklist so hagfish remains the preferred benchmark but zebrafish is the declared fallback if feasibility fails or timing slips.

Notes:
- The revised checklist now states that zebrafish is the fallback and that its setup can run in parallel.

---

### C110. Engage TranscriptFormer as concurrent work and position the paper as the annotation layer

- Date received: 2026-05-12
- From: Post-preprint review planning
- Manuscript section: Introduction; Discussion; optional supplement
- Category: Related work / positioning
- Priority: Medium
- Status: Open

Raw comment:
> TranscriptFormer is a near-must-cite for your journal version, and it's actually a gift more than a threat. A few reasons it matters specifically to your paper, and then thoughts on how to integrate.
> Why it's directly relevant. The architectural overlap is unusually close: TranscriptFormer uses ESM-2 protein embeddings as gene tokens, which is the exact same protein language model you use for cross-species similarity. Both papers are essentially betting that ESM-2 carries usable cross-species signal — they bet it at the cell level (gene tokens feed into a transformer that learns cell representations), you bet it at the gene/protein level (embedding similarity does the annotation transfer). That shared premise means TranscriptFormer's main result — that cross-species cell-type classification holds out to ~685 Myr divergence — is independent validation of the underlying ESM-2 cross-species signal hypothesis. You should be citing it as supporting evidence, not avoiding it.
> They evaluated on lamprey. This is the single most important specific connection. TranscriptFormer used the Lamanna et al. 2023 lamprey neural cell type atlas (E-MTAB-11087) as an out-of-distribution evaluation species — lamprey was not in their training set. That means there is now a published, high-profile demonstration that ESM-2-derived cross-species models work on lamprey transcriptomic data, but only as well as the underlying gene annotation allows. Their lamprey performance is constrained by whatever gene-set was in Ensembl at the time, which is precisely what your framework expands. That's a clean discussion-level argument and doesn't require you to rerun anything of theirs.
> The framing that works best. Position your paper as the annotation layer that downstream cell-level foundation models depend on. TranscriptFormer and similar models take a gene annotation as given and learn from expression patterns over that gene set. For deeply divergent species, the gene set itself is the bottleneck — if half the protein-coding genes are missing or unnamed, the cell-level model has nothing to attend to. Your framework expands that gene set in exactly the species where these cell-level models struggle most. Two paragraphs in the Discussion can make this point cleanly: cell-level cross-species foundation models work; their headroom on divergent species is bounded by annotation quality; rescue-style annotation closes that headroom; cell-level and gene-level foundation models compose rather than compete.
> Where to cite, concretely. Introduction: one sentence acknowledging TranscriptFormer alongside UCE and scPRINT as concurrent ESM-2-based cross-species foundation models at the cell level, with your work positioned as addressing the upstream annotation problem they take for granted. Methods scRNA reference section: a short note that downstream cross-species cell-level models depend on the quality of the underlying gene annotation, which motivates the UTR-aware hybrid reference. Discussion: the longer treatment described above, ideally with the explicit observation that TranscriptFormer's lamprey evaluation used the unannotated Ensembl baseline. You can make this point factually without claiming you've benchmarked TranscriptFormer yourself.
> Optional high-value experiment. If you want one concrete demonstration that ties the two papers together, you could run TranscriptFormer on your whole-blood lamprey data twice — once with the Ensembl-anchored gene set and once with your RefSeq+Evo2 hybrid gene set — and report whether cell-type classification or embedding quality improves with the expanded annotation. That single supplementary panel would be the cleanest possible demonstration that better annotations translate into better downstream foundation-model performance, and it costs you one inference run rather than any new training. But — given how thoroughly scoped your current plan already is, this firmly belongs in the "only if it's cheap" bucket. The framing-based integration above is sufficient on its own; the inference experiment is upside.
> One thing to be careful about. Don't claim TranscriptFormer "fails" on lamprey or that your annotations would have rescued it — their lamprey F1 isn't catastrophic, and you don't have the benchmark to back that claim. The defensible claim is structural: cell-level cross-species models are bounded by their input gene set, and your framework expands that gene set in the regime where the bound bites hardest. That's a positioning argument, not a benchmarking claim.

Formalized comment:
- Cite TranscriptFormer as concurrent ESM-2-based cross-species work at the cell level and position the manuscript as the annotation layer that those downstream models depend on.

Proposed action:
- Add TranscriptFormer to the Introduction and Discussion, keep the claim factual, and treat any direct inference comparison as an optional stretch goal rather than a required validation task.

Notes:
- The journal checklist now includes a dedicated TranscriptFormer item with the optional Ensembl-versus-RefSeq inference comparison as a cheap demonstration if feasible.

---

### C111. Make the RefSeq pilot the only gate and separate infrastructure prep from production runs

- Date received: 2026-05-12
- From: Post-preprint review planning
- Manuscript section: Execution order; journal plan
- Category: Methods and implementation
- Priority: High
- Status: Open

Raw comment:
> Start today — gating or fully parallel work
> The RefSeq pilot overlap check (step 0) is the literal first job and it's a few hours of scripting. Pull each featured rescue locus — BASP1, TRIM14, IL27B, GBP4, and every cytokine pair currently in the IL4R and CD83 docking sets — query against the RefSeq lamprey annotation, and produce a small decision table with columns for receptor present/absent, ligand present/absent, annotation confidence, and a column flagging asymmetric pairs (receptor named, ligand still dark, or vice versa). The output is one CSV and one decision. Nothing else in the plan should start until this returns.
> The deduplicated counting logic (steps 1–2) can be written today against the current Ensembl-anchored catalog. The script needs to collapse by predicted vertebrate similarity family, merge fragment-like loci within some genomic distance threshold, and report raw, family-collapsed, and fragment-merged counts as three separate numbers. Run it once now to get the provisional count; the same script runs again unchanged on the frozen RefSeq catalog later.
> The strand-aware merge patch (step 3) is a code fix to existing merge logic. It's independent of which backbone you're on. Patch it now, regression-test on the Ensembl reference to make sure the strand logic is correct, and have it ready to apply the moment RefSeq is frozen.
> Hagfish feasibility and zebrafish fallback scaffolding (steps 5–6) should both start now in parallel. For each species: confirm genome assembly availability, pull Ensembl Compara human orthology calls as the ground-truth set, and set up the benchmark scoring code (precision/recall at the rescue-call level against orthology truth). The benchmark scoring pipeline is the same for both species; only the inputs differ. Get both inputs staged so that whichever species clears feasibility first becomes the companion benchmark without serializing the work.
> Build infrastructure now, defer the run
> The AlphaFold case study analysis pipeline (step 4) can be fully built against your existing docking outputs even before the pilot check returns. The scaffolding you need: TM-score computation for monomer-against-vertebrate-ortholog comparison, ipTM/pTM extraction from the Multimer output, an interface-residue identification routine (PyMOL or PDB-level distance cutoff), interface conservation scoring against the vertebrate reference complex, and the figure-generation code. Build this on the current IL4R axis data so it's ready to point at whatever locus the pilot check selects. If the anchor changes, you swap the input PDB files and rerun; you don't rewrite the analysis.
> Foldseek (step 8) needs a structure database before you can use it. Stage that now: pick the catalog representatives you'll search, run ESMFold or AlphaFold2 to predict structures, build the Foldseek index, and write the search and comparison scripts. The actual search waits for the final catalog, but the structure prediction is the long pole and can run in parallel with everything else.
> HHpred/HHblits and jackhmmer (step 8) similarly need infrastructure: HHsuite installation, UniRef profile database setup, HMMER environment, and the comparison scripts that take alignment-dark loci and report what each method recovers. Get the environment and scripts working on a small test subset now; the production run on the final alignment-dark subset waits for RefSeq.
> The RNS confidence analysis (step 9) needs the negative-control sequence set built before any of the actual scoring can happen. That construction is independent of which catalog you score, so it can start now.
> Genuinely wait
> The full RefSeq rerun (step 7) waits on the pilot check decision. The final deduplicated count waits on the RefSeq freeze. The final Foldseek and sequence-baseline runs wait on the final catalog. Synteny analysis and threshold curves wait on the same final catalog and aren't worth running twice.
> One practical note on order
> If you have GPU capacity to spare, the structure prediction for Foldseek is the longest-running parallel job and the one that benefits most from starting immediately. Begin queuing those predictions today even before the pilot check completes — the catalog representatives are stable enough that almost none of them will be invalidated by either the pilot decision or the RefSeq freeze. That's the single most leveraged use of compute time you can start right now.

Formalized comment:
- Treat the RefSeq pilot overlap check as the only blocking run, and separate script/infrastructure prep from production runs so useful work can start immediately.

Proposed action:
- Update the journal checklist to mark the pilot as the hard gate, list the prep tasks that can run now, and defer only the final catalog-level analyses until the gate returns.

Notes:
- The live checklist now has an explicit `Hard gate`, `Parallel prep`, and `Genuine waits` split that matches this instruction.

## Resolved Comments

### C114. Run the IL4R case-study writing in parallel with the infrastructure work

- Date received: 2026-05-12
- From: Post-pilot planning
- Manuscript section: Results; Discussion; execution order
- Category: Methods and implementation
- Priority: High
- Status: Open

Raw comment:
> Three things fire now in parallel, one feasibility check starts beside them, and the writing runs alongside all of it. The critical-path job is the IL4R structural analysis pipeline against the existing AlphaFold docking outputs. In parallel, apply the strand-aware merge patch, rebuild the hybrid reference, rerun Cell Ranger on the two whole-blood libraries, and refresh cluster markers and module scores. Also in parallel, start ESMFold or AlphaFold2 structure predictions on the Foldseek catalog representatives. Beside that, pull the hagfish genome and Ensembl Compara orthology calls, evaluate annotation completeness, and stage the benchmark scoring code. On the writing side, draft the IL4R structural subsection now with locus-specific claims only, and draft the TranscriptFormer Discussion paragraph in the same pass since the framing is shared.

Formalized comment:
- Treat the IL4R structural analysis as the critical-path biological result and draft it now with locus-level claims only.
- Run the strand-aware merge, the hybrid reference rebuild, and the scRNA refresh in parallel.
- Queue the Foldseek structure-prediction jobs and start the hagfish/zebrafish benchmark scaffolding now.
- Draft the TranscriptFormer framing alongside the IL4R subsection.

Proposed action:
- Update the manuscript with a new IL4R Results subsection, a TranscriptFormer Discussion paragraph, and scRNA wording that survives a strand-aware rerun.

### C115. Lock the weaker IL4R contingency framing before the full arrays finish

- Date received: 2026-05-12
- From: Preliminary partial-results review
- Manuscript section: IL4R case study; Discussion; figure framing
- Category: Interpretation and validation contingency
- Priority: High
- Status: Open

Raw comment:
> The smoke test is enough to keep the analysis pipeline moving, but the partial scores already bound the case-study claim. If the reference baseline stays in the 0.6-0.7 range and the lamprey sweep stays below that with a concordant interface, write the case study as a moderate-confidence similarity assignment with interface geometry support. If the full lamprey sweep falls much lower, replace IL4R as the lead. Also sanity-check the reference pairing before the full sweep lands, because a low reference score can reflect setup rather than family-level behavior.

Formalized comment:
- Decide now how the case study reads if the reference baseline tops out around 0.65 and the lamprey sweep tops out around 0.6 with the same interface geometry.
- Keep the manuscript ready to narrow from "confident recovered complex" to "moderate-confidence similarity assignment with interface-level support" if that is what the full data show.
- Check the reference baseline pairing before the full sweep lands so a setup issue does not masquerade as a family-level ceiling.

Proposed action:
- Add the weaker IL4R contingency to the checklist now so the Results draft already matches the lower-confidence interpretation if the full arrays do not improve.
- Verify the reference-context setup against the cognate ligand pair before the final write-up.

### C116. Reframe the case study around receptor-family mismatch if the reference baseline keeps pointing to GDF/BMP-like candidates

- Date received: 2026-05-12
- From: Partial reference-baseline readout
- Manuscript section: Results; Discussion; case-study anchor
- Category: Major scientific concerns
- Priority: High
- Status: Open

Raw comment:
> The focused reference-context rerun does not support a clean IL4R-family story. The top similarity assignments map to GDF/BMP-like proteins and to a few non-cytokine enzymes, and the moderate ipTM values against IL2RG and IL4R look like non-cognate interfaces rather than a specific IL4R complex. If the full sweep behaves the same way, the stronger case study is the matching cognate receptor pair for the GDF/BMP-like candidates, not IL4R.

Formalized comment:
- Treat the reference baseline as a receptor-family specificity check, not just a score checkpoint.
- If the full sweep keeps the same pattern, move the structural case study away from IL4R and toward the cognate receptor family for the GDF/BMP-like rescued candidates.
- Do not write the manuscript as though moderate ipTM against IL4R implies IL4R-family identity.

Proposed action:
- Add a cognate-receptor screen for the GDF/BMP-like candidates before the case-study prose hardens.
- Keep IL4R only if the full data support family-level specificity, not just a moderate non-cognate interface.

Notes:
- The current scores look compatible with a structurally plausible but non-specific interface against the wrong receptor family.

### C117. Include a canonical BMP/GDF positive control in the cognate-family screen

- Date received: 2026-05-12
- From: Partial reference-baseline readout
- Manuscript section: Case study; Methods; validation framing
- Category: Methods and reproducibility
- Priority: High
- Status: Open

Raw comment:
> If the case study shifts from IL4R to a GDF/BMP-like candidate, the cognate-family screen needs a canonical vertebrate positive control in the same run. Otherwise the lamprey scores are hard to interpret because you do not know whether the moderate ipTM reflects a model ceiling or genuine cross-species specificity. A human GDF2-BMPR2 or BMP2-BMPR1A pair is cheap to include and resolves that ambiguity.

Formalized comment:
- Add a canonical BMP/GDF complex to the cognate-family screen so the screen has a built-in ceiling check.
- Compare the lamprey candidate scores against the positive control from the same AF-Multimer setup.
- Use the positive control to separate model limitations from real cross-species differences.

Proposed action:
- Add the canonical vertebrate receptor-ligand pair to the receptor panel before the cognate-family rerun.
- Report the positive-control score alongside the lamprey candidates in the case-study table.

Notes:
- The screen remains small enough that this can be added without changing the broader queue plan.

### C118. Use binary receptor jobs for the BMP/GDF cognate screen

- Date received: 2026-05-12
- From: Methods planning
- Manuscript section: Methods; case-study screen design
- Category: Methods and reproducibility
- Priority: High
- Status: Open

Raw comment:
> BMP/GDF signaling uses ligand plus a type I receptor plus a type II receptor, but for this screen binary jobs are the cleaner choice. Test the ligand against the type I and type II receptors separately, keep the positive controls to GDF2-BMPR2 and BMP2-BMPR1A, and state the choice explicitly in the Methods.

Formalized comment:
- Use binary AF-Multimer jobs for the cognate-family screen rather than ternary three-chain jobs.
- Test the lamprey candidates against the type I and type II receptor panels separately.
- Include the positive controls GDF2-BMPR2 and BMP2-BMPR1A in the same binary design.

Proposed action:
- Add the binary design choice to the checklist and Methods notes before launch.
- Keep ternary complexes out of the first-pass screen unless the binary screen produces an ambiguous result.

Notes:
- Binary jobs keep the interpretation tied to receptor specificity rather than chain-count noise.

### C119. Keep AF-Multimer primary and add a second-method robustness check on the top cognate complexes

- Date received: 2026-05-12
- From: Methods planning
- Manuscript section: Case study; Methods; validation framing
- Category: Methods and reproducibility
- Priority: High
- Status: Open

Raw comment:
> AF-Multimer should stay the primary complex-prediction tool. For the strongest cognate pairs, run a second method such as Boltz-2 or Chai-1 as an independent check, and report MSA depth for those candidates before over-interpreting the scores. ESM3 is not the right replacement here.

Formalized comment:
- Keep AF-Multimer as the primary method for the cognate-family case study.
- Run one second complex-prediction method on the strongest 1-2 cognate pairs as a robustness control.
- Report MSA depth for the same candidates before drawing a family-level conclusion.

Proposed action:
- Add a second-method robustness check to the case-study plan, using Boltz-2 or Chai-1 on the top cognate pairs.
- Keep ESM3 out of the primary screen unless monomer-fold ambiguity becomes the bottleneck.

Notes:
- The purpose is confirmation, not a method switch.

Notes:
- The live checklist now has a separate `Writing now` block that matches this instruction.

### C112. Implement the RefSeq pilot overlap check and provisional rescue dedup scripts

- Date received: 2026-05-12
- From: Journal submission build-out
- Manuscript section: RefSeq pilot; rescue deduplication; execution order
- Category: Methods and implementation
- Priority: High
- Status: Resolved

Formalized comment:
> Build the RefSeq pilot overlap check against the frozen sea-lamprey RefSeq release and the current docking exports, and build a provisional deduplication script that can run on the current Ensembl-anchored catalog now and on the frozen RefSeq catalog later.

Proposed action:
- Add a RefSeq pilot script that resolves the featured single-locus examples and the IL4R/CD83 axis loci against the frozen RefSeq consensus tables.
- Add a rescue dedup script that filters by the manuscript rescue threshold, collapses by family, merges same-strand fragments within a configurable distance, and reports raw, family-collapsed, and fragment-merged counts.

Notes:
- Implemented at `SCRIPTS/08_statistics/build_refseq_pilot_overlap_check.py` and `SCRIPTS/08_statistics/build_provisional_dedup_summary.py`.
- Pilot output written to `RESULTS/refseq_rerun_comparison/refseq_pilot_overlap_check.csv`.
- Pilot decision: `asymmetric pair` for the IL4R axis, `anchor invalid` for the CD83 axis, overall `asymmetric pair`.
- Provisional dedup summary written to `RESULTS/refseq_rerun_comparison/provisional_dedup_summary.tsv`.

Move completed entries here once addressed in the manuscript.

### C113. Keep the IL4R case study locus-specific and hold catalog counts until RefSeq freezes

- Date received: 2026-05-12
- From: Post-preprint review planning
- Manuscript section: Results; Discussion; figure planning
- Category: Major scientific concerns
- Priority: High
- Status: Open

Raw comment:
> The IL4R framing is the single biggest place this paper can over-claim. The defensible claim is a rescued cross-species similarity assignment with structural and interface-level support, not direct orthology or lamprey canonical IL4 signaling. Keep the structural narrative locus-specific, and hold catalog-wide statements until the RefSeq freeze. Also decide the figure budget now so the structural case study does not become an afterthought.

Formalized comment:
- Write the IL4R case study as a locus-level structural result with interface support, not as direct evidence for canonical lamprey IL4 signaling.
- Keep monomer fold, multimer scores, and interface conservation separate from catalog-wide rescue counts until the RefSeq backbone is frozen.
- Decide whether the case study displaces an existing main figure rather than adding one more crowded panel.

Proposed action:
- Draft the IL4R subsection with explicit scope limits, add placeholder language for the catalog-wide context, and decide the figure budget before final layout work.

Notes:
- This should be coordinated with the TranscriptFormer paragraph so the two arguments reinforce each other.

### C120. Pre-commit the cognate BMPR/ActR screen outcomes before the screen lands

- Date received: 2026-05-19
- From: Post-preprint review planning
- Manuscript section: Results; Discussion; case-study framing
- Category: Major scientific concerns
- Priority: High
- Status: Open

Raw comment:
> The setup is right. 4 ligands × 4 receptors = 16 binary jobs, positive controls in-run rather than as a separate baseline, receptor panel covers both type I (BMPR1A, ACVR1) and type II (BMPR2, ACVR2A) with the canonical pairings. Roughly 4-12 hours wall clock at 4 concurrent tasks should put results in your hands today. Three patterns to watch when the analyzer lands: positive control ipTM, type specificity in positive controls, and lamprey patterns relative to positive controls. Worth pre-committing now what each outcome means for the case study: which pattern corresponds to "write it," which to "narrow the framing," and which to "look for a different lead." Settling that before the data lands keeps the post-results decision rule-based rather than emotional.

Formalized comment:
- Keep the cognate-family screen binary and in-run, with GDF2-BMPR2 and BMP2-BMPR1A as positive controls.
- Pre-commit the interpretation rule before the analyzer returns so the case study outcome is not rewritten after the fact.
- If the positive control is strong and the lamprey candidates show the same receptor-family preference, write the case study.
- If the positive control is strong but the lamprey candidates remain only moderate and family-specific, narrow the framing to a receptor-family-specific similarity assignment with interface support.
- If the positive control is weak, treat the screen as model-limited and move to a different lead.

Proposed action:
- Keep the launch focused on the binary BMPR/ActR screen already in flight, and use the outcome rule to drive the manuscript rewrite once the analyzer returns.

### C121. Refresh the Immediate Workstreams section to match the BMPR cognate gate

- Date received: 2026-05-19
- From: Post-preprint review planning
- Manuscript section: Checklist / roadmap
- Category: Housekeeping
- Priority: Medium
- Status: Resolved

Raw comment:
> The "Immediate Workstreams" section is stale. It still names the RefSeq pilot as the hard gate and IL4R/CD83 as the case-study candidates, none of which is current. The current hard gate is the cognate-family screen results plus the C120 decision rule applied to them. Productive uses of the wait window are the strand-aware merge patch and Cell Ranger rerun, queuing ESMFold or AF2 structure predictions for Foldseek, and the TranscriptFormer Discussion paragraph. What should not start in this window is the case-study subsection itself.

Formalized comment:
- Replace the stale RefSeq/IL4R/CD83 gate with the current BMPR cognate gate.
- Keep the strand-aware merge, Foldseek structure predictions, and TranscriptFormer paragraph in the parallel-prep/writing buckets.
- Hold the case-study subsection until the cognate screen and C120 decision rule return.

Proposed action:
- Refresh the Immediate Workstreams section so the checklist reads correctly when opened cold.

### C122. Add a sea-lamprey scope lock so the manuscript checklist cannot be mixed with L. reissneri notes

- Date received: 2026-05-19
- From: Project hygiene
- Manuscript section: Checklist
- Category: Housekeeping
- Priority: Medium
- Status: Resolved

Raw comment:
> We're not working with L. reissneri here. The active manuscript is sea lamprey, Petromyzon marinus, and we do not want the checklist to inherit the other branch by accident.

Formalized comment:
- Add an explicit scope lock to the journal checklist.
- State that the sea lamprey manuscript is the only active manuscript track in this file.
- Keep the separate L. reissneri planning branch out of the sea-lamprey manuscript roadmap.

Proposed action:
- Add a short scope-lock section at the top of the checklist and leave the L. reissneri runbook in its own branch.

### C123. Move the deduplicated-count work out of the Ensembl prep bucket and defer it to the frozen RefSeq pass

- Date received: 2026-05-19
- From: Roadmap cleanup
- Manuscript section: Checklist / execution order
- Category: Housekeeping
- Priority: Medium
- Status: Resolved

Raw comment:
> The parallel-prep bucket still lists the deduplicated-count script on the current Ensembl-anchored catalog. My read of our earlier exchanges is that you'd decided to defer the dedup entirely to the RefSeq pass and skip the throwaway Ensembl version. If that decision still stands, this line probably belongs in the waits bucket.

Formalized comment:
- Remove the provisional Ensembl dedup path from the active workstream.
- Keep the deduplicated count as a RefSeq-final task only.
- Make the execution order and bucket labels match that decision.

Proposed action:
- Move dedup out of parallel prep and leave only the frozen RefSeq count in the waits bucket and execution order.

### C124. State the narrow manuscript claim explicitly: similarity assignment plus structural validation, not direct orthology

- Date received: 2026-05-19
- From: Pipeline framing
- Manuscript section: Checklist / Results framing
- Category: Major scientific concern
- Priority: High
- Status: Resolved

Raw comment:
> The scripts collectively answer a narrower question than the stated goal. The upstream framework names candidates by cross-species similarity. Foldseek and AF-Multimer then check whether those named candidates keep a plausible fold and interface. That supports a rescued cross-species similarity assignment with structural and interface-level support, not direct discovery of cytokine orthologs. The receptor panel is also finite, so the screen tests curated vertebrate receptors rather than the full lamprey receptor space.

Formalized comment:
- State the manuscript claim as similarity assignment plus structural validation, not direct orthology or independent cytokine discovery.
- Keep the receptor-panel limitation explicit.
- Treat synteny and expression as downstream support, not as evidence this pipeline already produces.

Proposed action:
- Add a checklist guardrail that keeps the claim narrow and the manuscript language consistent with the pipeline.

### C125. Add a few non-cognate receptor controls to the cognate screen if they are not already present

- Date received: 2026-05-19
- From: Specificity control
- Manuscript section: Cognate screen / case-study validation
- Category: Scientific strengthening
- Priority: Medium
- Status: Open

Raw comment:
> The cognate-family screen gets stronger if it includes 2-3 obvious non-cognate receptors as should-not-bind controls. A transferrin receptor, a complement receptor, or something equally outside the cytokine receptor family would show that the framework separates cognate from non-cognate at the receptor-family level, not just within cytokine receptors.

Formalized comment:
- Add a small non-cognate receptor control set if the live screen does not already include one.
- Use obvious outside-family receptors so the specificity claim is receptor-family level, not only cognate-vs-cognate.
- Keep this as a cheap follow-up rather than blocking the current run.

Proposed action:
- Queue 2-3 non-cognate negative-control receptors after the in-flight BMPR/ActR screen if the current panel does not already cover them.

### C126. Keep the verified IL4R axis in the main-text plan and treat BMPR as complementary rather than a default replacement

- Date received: 2026-05-19
- From: Fresh 1IAR rerun
- Manuscript section: Results framing / case-study selection
- Category: Major scientific concern
- Priority: High
- Status: Resolved

Raw comment:
> The refreshed IL4R interface table is stronger than the moderate framing suggests. The sequence alignment check passed with offset=0 and only the expected positions 1 and 182 flagged, and all six hits clear the script's own interface threshold. The best hit reaches 75% recall and 79% precision, and the consensus residues are real IL4 contact residues. That supports keeping IL4R as a main-text interface-recognition case study, not moving it to the supplement by default.

Formalized comment:
- Keep the verified IL4R axis in the main-text case-study plan.
- Frame it as interface-level recognition at moderate complex confidence, not as direct orthology or a high-confidence receptor complex.
- Treat BMPR as a complementary specificity story if it lands cleanly, not an automatic replacement for IL4R.

Proposed action:
- Update the checklist guardrail so IL4R remains a live main-text case-study candidate unless later data force a demotion.

Implemented:
- Patched `lamprey_sn.tex` to use the IL4R example framing, verified numbering provenance, and the interface-mapping language with the consensus residue cluster and fold divergence noted explicitly.

### C127. Lock the BMPR/ActR screen into supplement-only status under strict C120 branch 3

- Date received: 2026-05-19
- From: Post-results review
- Manuscript section: Results framing / supplement
- Category: Major scientific concern
- Priority: High
- Status: Resolved

Raw comment:
> The BMPR/ActR screen does not hold up as a parallel case study. The GDF2-BMPR2 positive control is only moderate, BMP2-BMPR1A did not complete, and the lamprey candidate pairs do not cleanly separate cognate from non-cognate interactions at the relevant ipTM range. Keep IL4R as the sole main-text case study and document BMPR/ActR as a model-limited supplementary attempt.

Formalized comment:
- Apply strict C120 branch 3 to the BMPR/ActR run.
- Keep IL4R as the sole main-text case study.
- Document BMPR/ActR in the supplement as a model-limited screen rather than a second case study.

Proposed action:
- Add a brief supplementary note that records the BMPR/ActR screen outcome and the weak canonical positive control.

Implemented:
- Updated `lamprey_sn.tex`, `lamprey_supplement.tex`, and `JOURNAL_SUBMISSION_CHECKLIST.md` to reflect strict branch 3 and the IL4R-only main-text framing.

### C128. Separate the completed Ensembl+Evo2 scRNA branch from the pending RefSeq branch

- Date received: 2026-05-19
- From: Roadmap audit
- Manuscript section: Checklist / scRNA execution order
- Category: Housekeeping
- Priority: High
- Status: Resolved

Raw comment:
> The scRNA work is split across two branches. The Ensembl+Evo2 build is already complete and can feed downstream cluster analysis now, but the RefSeq strand-aware build is still pending and needs its own launch. Do not call the completed Ensembl branch strand-aware unless it is rerun with the strand flag set.

Formalized comment:
- Separate the completed Ensembl+Evo2 counts from the pending RefSeq strand-aware build.
- Use the finished Ensembl+Evo2 counts now for downstream analysis.
- Launch the RefSeq build separately before the final manuscript numbers move.
- Do not label the completed Ensembl+Evo2 branch strand-aware unless it is rerun with the strand flag set.

Proposed action:
- Rewrite the checklist language so the two scRNA branches are named and ordered separately.

Implemented:
- Updated `JOURNAL_SUBMISSION_CHECKLIST.md` to add a scRNA branch-status block, re-scope the parallel work, and split the RefSeq rebuild from the completed Ensembl+Evo2 analysis.

### C129. Rescue-gene burden is broad, not iron-specific, in the hybrid immune atlas

- Date received: 2026-05-19
- From: Hybrid rescue-enrichment check
- Manuscript section: Fig. 5 / rescue-gene interpretation
- Category: Results and interpretation
- Priority: Medium
- Status: Resolved

Raw comment:
> The top marker sets in the five-cluster hybrid immune atlas are dominated by ESM-2 rescued loci across all clusters. The iron-associated pair is not selectively enriched for rescued markers versus the T-like, B-like, and oxidative iron-handling clusters. The rescue layer looks broadly useful, but it does not appear to be the cluster-specific driver of the iron-associated state.

Formalized comment:
- Treat rescued loci as a general annotation gain across the hybrid immune atlas, not as an iron-cluster-specific signal.
- Do not build the iron-associated state claim on rescue-gene enrichment.
- Keep the with/without clustering comparison as optional validation, not as a required narrative hinge.

Proposed action:
- Preserve the rescue-enrichment summary as a supporting result, but keep the main manuscript claim centered on the immune state itself and the marker/module evidence.

Implemented:
- Added a focused rescue-gene distribution analysis for the hybrid five-cluster atlas and saved the outputs under `RESULTS/figures/scrna_benchmarking/rescue_gene_enrichment_hybrid_20260519`.

### C130. Make strand awareness the safe default and keep the completed Ensembl branch provisional

- Date received: 2026-05-19
- From: Strand-aware scRNA review
- Manuscript section: scRNA Methods; checklist; submission wrappers
- Category: Methods and reproducibility
- Priority: High
- Status: Resolved

Raw comment:
> The completed Ensembl+Evo2 comparison branch is still the right sandbox for Fig. 5 iteration, but it is strand-naive unless rerun with `STRAND_AWARE_OVERLAP=1`. The launcher should fail safe by defaulting to strand-aware overlap, and the checklist should call the current branch a conservative lower bound until the RefSeq strand-aware build lands.

Formalized comment:
- Treat the completed Ensembl+Evo2 scRNA branch as a provisional lower-bound sandbox until it is rerun with strand-aware overlap filtering.
- Make strand-aware overlap the safe default in the Ensembl launch path so future runs do not repeat the same footgun.
- Keep the RefSeq production build on the strand-aware path and keep the manuscript wording provisional until that run lands.

Proposed action:
- Patch the Ensembl builder and launcher defaults to `STRAND_AWARE_OVERLAP=1`, update the checklist to call the current branch a lower-bound sandbox, and document the caveat in the supplement.

Implemented:
- Updated the Ensembl builder and its launcher wrappers to default to strand-aware overlap.
- Marked the completed Ensembl+Evo2 branch as a conservative lower-bound sandbox in the journal checklist.
- Added a supplement note that the completed Ensembl comparison branch remains conservative until the RefSeq strand-aware rerun lands.

### C131. Point the strand-aware Ensembl rerun at the raw Ensembl GTF source

- Date received: 2026-05-19
- From: Rerun launch check
- Manuscript section: scRNA build; submission wrapper
- Category: Methods and reproducibility
- Priority: High
- Status: Resolved

Raw comment:
> The strand-aware Ensembl rerun failed because the old `ref_Ensembl/genes/genes.gtf.gz` backbone was not present in the current workspace. The build should use the raw Ensembl GTF source already tracked in the repo and accept plain `.gtf` input so the rerun does not depend on a vanished Cell Ranger reference directory.

Formalized comment:
- Point the Ensembl strand-aware rerun at the raw Ensembl annotation source under `data/genomes/` instead of a missing derived Cell Ranger reference directory.
- Allow the builder to read either `.gtf` or `.gtf.gz` so the run path stays robust if the baseline input is archived in plain-text form.

Proposed action:
- Patch the builder to accept plain GTF input, default it to the repo-tracked Ensembl annotation, and relaunch the strand-aware comparison branch.

Implemented:
- Updated the builder and wrapper defaults to use `data/genomes/Petromyzon_marinus.Pmarinus_7.0.110.gtf` as the Ensembl backbone.
- Relaunched the strand-aware Ensembl comparison branch under `strandaware_20260519`.

### C132. Use the scaffold-matched combined FASTA for cfgfix bounds cleaning and transcript extraction

- Date received: 2026-05-19
- From: cfgfix rerun recovery
- Manuscript section: scRNA build; reproducibility
- Category: Methods and reproducibility
- Priority: High
- Status: Resolved

Raw comment:
> The cfgfix refresh chain is still collapsing to an empty cleaned GTF because the bounds-cleaning step is using the wrong freeze FASTA. The Evo2 shard GTF is keyed to `GL...` contigs, so the cleaning and transcript-extraction steps need the scaffold-matched combined FASTA, not the L. reissneri freeze file.

Formalized comment:
- The Evo2 cfgfix shard bundle uses `GL...` contig IDs that match the combined `ensembl_plus_evo2.fasta` scaffold headers.
- Bounds cleaning and transcript extraction should use that scaffold-matched FASTA so valid Evo2 loci are not dropped as out-of-range.

Proposed action:
- Point the cfgfix refresh wrapper, merge step, and prep/extract defaults at `RESULTS/final_annotation/ensembl_plus_evo2.fasta`, then relaunch the chain and verify non-empty protein and embedding outputs.

Implemented:
- Updated the cfgfix refresh wrapper and downstream helpers to use the scaffold-matched combined FASTA.
- Relaunched the cfgfix refresh chain and confirmed the prep stage now emits 214,030 transcripts and non-empty protein FASTA.

### C133. Fail fast on empty outputs in the Evo2 GTF/FASTA utility path

- Date received: 2026-05-19
- From: defensive pass after cfgfix recovery
- Manuscript section: scRNA build; reproducibility
- Category: Methods and reproducibility
- Priority: Medium
- Status: Resolved

Raw comment:
> The wrong-FASTA failure mode is too easy to miss when the pipeline keeps running and only the downstream product goes empty. The GTF bounds cleaner, transcript extractor, and embedding launcher should stop immediately if they see zero retained features or zero eligible sequences.

Formalized comment:
- `clean_gtf_bounds.py` should fail if no GTF features survive bounds cleaning, because an empty output usually means the genome FASTA and GTF contig names do not match.
- `extract_evo2_proteins.py` should fail if no Evo2 exons/transcripts/proteins are extracted, instead of emitting empty FASTA files.
- The embedding step should fail if no protein sequences are eligible after cleanup and length filtering, instead of treating that as a completed run.

Proposed action:
- Add fail-fast checks to the shared utility scripts so a wrong FASTA or empty intermediate output becomes a hard error instead of a silent success.

Implemented:
- Added empty-output guards to `clean_gtf_bounds.py`, `extract_evo2_proteins.py`, and the ESM-2 embedding launcher.
- Confirmed the current cfgfix recovery still passes all three stages with non-empty outputs.

### C134. Note the live RefSeq embedding producer before any future consensus rerun

- Date received: 2026-05-19
- From: RefSeq consensus verification
- Manuscript section: methods; reproducibility
- Category: Workflow caveat
- Priority: Low
- Status: Logged

Raw comment:
> The RefSeq consensus build completed while the embedding producer job 8655204 was still running and writing `evo2_embeddings_refseq_20260323.pt`. Any future rerun of the RefSeq consensus should wait for that job to finish so the input embedding file is stable.

Formalized comment:
- `8655204` is still the active producer for `evo2_embeddings_refseq_20260323.pt`.
- The current RefSeq outputs are valid, but any later rerun should wait for the producer job to finish before reusing that embedding file.

Proposed action:
- Keep the live-file caveat in the lab record so future reruns do not reuse a moving target.

### C135. Freeze the RefSeq rescue count and point the comparison scaffold at the real hybrid GTF

- Date received: 2026-05-19
- From: dedup count and scaffold refresh
- Manuscript section: Results; abstract; reproducibility
- Category: Count lock and path fix
- Priority: Medium
- Status: Resolved

Raw comment:
> The frozen RefSeq dedup summary is now available, but the comparison scaffold still points `refseq_hybrid` at the stale scratch path. That keeps the hybrid branch marked absent even though the real GTF exists in the `l_reissneri_scrna_reference` tree.

Formalized comment:
- The frozen dedup summary on the RefSeq-backed catalog is `519` family-level rescue groups, or `523` fragment-merged loci, from `21,391` raw rescue loci.
- The RefSeq comparison scaffold should read the actual frozen hybrid GTF from `l_reissneri_scrna_reference`, not the stale scratch placeholder path.

Proposed action:
- Use the frozen collapsed count in the manuscript and keep the comparison scaffold wired to the real hybrid reference path.

### C136. Rerun the RefSeq consensus and frozen backbone on the completed embeddings

- Date received: 2026-05-20
- From: frozen RefSeq rerun after `8655204` completion
- Manuscript section: Results; Methods; reproducibility
- Category: Methods and reproducibility
- Priority: Medium
- Status: Resolved

Raw comment:
> Rerun the RefSeq consensus and build against the now-frozen embeddings for defensibility, and patch the legacy `8655206` consensus path so it no longer points at the missing human proteome file.

Formalized comment:
- The RefSeq consensus rerun should use the completed `evo2_embeddings_refseq_20260323.pt` file, not the in-progress snapshot.
- The frozen rerun now yields 231,387 translated protein models with 94,485 high-confidence assignments, 136,842 medium-confidence assignments, and 60 low-confidence or unassigned.
- The strand-aware RefSeq backbone build on the frozen consensus adds 7,872 Evo2 transcripts in the dedicated frozen output directory.
- The legacy consensus wrapper should default to `refseq_baseline_embeddings.pt` rather than the deleted human-proteome embedding file.

Proposed action:
- Keep the manuscript and supplement aligned to the frozen RefSeq rerun outputs and retain the legacy-path fix for future reruns.

### C137. Record the snapshot-vs-frozen gap before the RefSeq Cell Ranger rerun

- Date received: 2026-05-20
- From: frozen RefSeq rerun comparison
- Manuscript section: Methods; reproducibility
- Category: Methods and reproducibility
- Priority: Medium
- Status: Logged

Raw comment:
> The snapshot-to-frozen jump is large enough that future builds should not treat in-progress embeddings as a harmless placeholder.

Formalized comment:
- The RefSeq consensus rerun on the frozen embedding file increased the query set from 136,016 to 231,387 translated proteins and increased the RefSeq backbone from 5,231 to 7,872 added Evo2 transcripts.
- In-progress snapshot inputs can understate downstream products by large fractions, so future reruns should wait for the producer file to finish before the consensus step starts.

Proposed action:
- Keep a one-line lab note on the snapshot-vs-frozen gap so future RefSeq reruns do not reuse a moving target.
