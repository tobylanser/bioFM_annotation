# Springer Template Notes

This folder now contains the manuscript reformatted against the Springer Nature `sn-jnl` template.

## Files

- `lamprey_sn.tex`
  - main manuscript in Springer format
- `lamprey_supplement.tex`
  - supplementary methods as a separate Springer-format file
- `sn-jnl.cls`
  - template class from the supplied Springer package
- `sn-basic.bst`
  - local copy of the bibliography style used by the generic draft
- `cuted.sty`
  - minimal local fallback added only to support compilation on the current cluster TeX install
- `wrapfig.sty`
  - minimal local fallback added only to support compilation on the current cluster TeX install

## Current style choice

The draft currently uses:

```tex
\documentclass[pdflatex,sn-basic]{sn-jnl}
```

This is a generic numbered Springer style. It should be changed if a target journal requires a different option such as:

- `sn-nature`
- `sn-vancouver-num`
- `sn-mathphys-num`

## Build

From inside `sn-article-template/`:

```bash
pdflatex lamprey_sn.tex
bibtex lamprey_sn
pdflatex lamprey_sn.tex
pdflatex lamprey_sn.tex

pdflatex lamprey_supplement.tex
bibtex lamprey_supplement
pdflatex lamprey_supplement.tex
pdflatex lamprey_supplement.tex
```

## Submission note

The supplied Springer template notes that the main submission should be a single `.tex` manuscript file, with supplementary files attached separately. The current setup follows that rule:

- main article: `lamprey_sn.tex`
- supplement: `lamprey_supplement.tex`

## Remaining manual items

Before submission, fill in:

- funding
- ethics / animal protocol statement
- author contributions
- final acknowledgements
- repository and accession details
