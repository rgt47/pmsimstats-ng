# analysis/report/

Shared infrastructure consumed by the manuscripts under
`analysis/report/`. Per-manuscript sources (`report.Rmd`,
paper-specific `references.bib`, `statistics-in-medicine.csl`)
live inside each manuscript's own subdirectory.

## Contents

- `01-dgp-mean-moderation-vs-mvn/` and `02-carryover-sensitivity/` are
  the two foundational papers. They are frozen apart from referee
  revisions.
- `18-missing-data-tutorial/` and `19-` to `25-` hold the tutorial T1
  and the consolidated manuscripts M1 to M7. Table below.
- `archive/` holds the superseded papers 03 to 17 (`archive/03-...`
  to `archive/17-...`) and, in `archive/planning/`, old plans, audit
  stubs and the Zotero sync notes. Nothing in `archive/` is cited as
  a live source, but the M manuscripts still read some helpers and
  data files from it (paper 05 helpers, paper 15 helpers, paper 16
  data).
- `share/` holds staged PDF renders. `MANIFEST.md` lists one row per
  render. A `-wip` suffix means the working tree was dirty at render
  time.
- `sim-preamble.tex` is the shared LaTeX preamble used by all
  manuscripts (line numbers, math-line patches, page footer with
  source path and render timestamp). Each `report.Rmd`
  references it via `includes: in_header: ../sim-preamble.tex`
  in the YAML.
- `references.bib` is a master candidate bibliography. Each
  manuscript uses its own `references.bib` inside its directory.
- `NOTATION.md` is the canonical notation and controlled-vocabulary
  reference for every manuscript in this directory. New manuscripts
  should adopt it rather than re-deriving symbols, and any deviation
  should be stated explicitly in the deviating paper's Methods
  section. Consistency rests on `tools/notation-lint.pl`. The
  audit stub `archive/planning/whitepaper-notation-audit.md` holds
  no audit content.
- `STYLE.md` is the manuscript voice and terminology guide.
- `BASE-SPEC.md` defines the base specification (the refined
  process) that the consolidated manuscripts report against.
- `compendium-mathematics.tex` is the mathematics compendium.

## Canonical YAML for all manuscripts

All manuscripts share an identical YAML targeting Statistics in
Medicine submission style (continuous line numbers, 1.5 line
spacing, 12pt, asymmetric geometry to leave wide right margin
for editor and reviewer comments, numbered sections, TOC depth 2,
SIM CSL bibliography). The canonical YAML is:

```yaml
---
title: "[paper title]"
author:
  - pmsimstats team
date: "`r format(Sys.Date(), '%Y-%m-%d')`"
output:
  bookdown::pdf_document2:
    latex_engine: xelatex
    keep_tex: true
    toc: true
    toc_depth: 2
    number_sections: true
    includes:
      in_header: ../sim-preamble.tex
bibliography: references.bib
csl: statistics-in-medicine.csl
link-citations: true
linestretch: 1.2
fontsize: 12pt
geometry: "left=2.5cm,right=6cm,top=2.5cm,bottom=2.5cm"
---
```

The `treatment-main-effect/report.Rmd` and
`treatment-main-effect/report_short.Rmd` use
`bibliography: "nof1-pgt.bib"` instead of `references.bib` (the
two are kept distinct in that paper's directory). Otherwise the
YAML is identical across manuscripts.

After the YAML and the `setup` chunk, every manuscript also
includes a `footer-setup` chunk that injects the source-file path
and render timestamp into the page footer:

```r
{r footer-setup, echo = FALSE, results = 'asis'}
if (knitr::is_latex_output()) {
  src <- tryCatch(normalizePath(knitr::current_input()),
                  error = function(e) 'unknown')
  src_disp <- gsub('^/Users/zenn/Dropbox', '~/Dropbox', src)
  src_disp <- gsub('^/Users/zenn', '~', src_disp)
  src_tex <- gsub('([_~^&%#$])', '\\\\\\1', src_disp)
  ts <- format(Sys.time(), '%Y-%m-%d %H:%M %Z')
  cat(sprintf('\\renewcommand{\\rmdsource}{Source: \\texttt{%s}}\n',
              src_tex))
  cat(sprintf('\\renewcommand{\\rendertimestamp}{Rendered: %s}\n',
              ts))
}
```

The `\rmdsource` and `\rendertimestamp` macros are defined as
placeholders in `sim-preamble.tex` and overridden at knit time.

## Current manuscripts

Each lives under `analysis/report/<NN-slug>/` with `report.Rmd`
as the canonical source. The numbers `03` to `17` are archived, so
the live numbers are `01`, `02` and `18` to `25`. Directory numbers
do not follow the M labels: `19` is M2 and `20` is M1.

| Directory | Label | Title (working) |
|---|---|---|
| `01-dgp-mean-moderation-vs-mvn` | paper 01 | Two data-generating architectures for the biomarker-treatment interaction in N-of-1 trials. |
| `02-carryover-sensitivity` | paper 02 | Robustness of carryover-mitigation analysis strategies for the biomarker-treatment interaction. |
| `18-missing-data-tutorial` | T1 | Missing outcome data in aggregated N-of-1 and crossover trials: a tutorial. |
| `19-m2-interaction-test-calibration` | M2 | Calibration of the model-based test of a biomarker-by-treatment interaction. |
| `20-m1-main-effect-power` | M1 | Power of aggregated N-of-1 designs and a parallel-group trial for the main effect. |
| `21-m3-prognostic-biomarkers` | M3 | A prognostic biomarker can bias the interaction test in aggregated N-of-1 trials. |
| `22-m4-structural-sensitivity` | M4 | Structural choices in the data-generating process of aggregated N-of-1 trials. |
| `23-m5-calibrated-dropout` | M5 | A calibrated hazard-based dropout process, checked against known results and stored cells. |
| `24-m6-dropout-design` | M6 | Dropout, bias and the choice of design for the biomarker-by-treatment interaction. |
| `25-m7-class-aware-tests` | M7 | Class-aware tests of a biomarker-by-treatment interaction. |

## Reproducibility

Simulation runs that feed a manuscript are orchestrated from
`analysis/scripts/` and checkpointed under `analysis/data/`. Each
manuscript `.Rmd` loads stored results rather than re-running
simulations inline. A number that needs a rerun carries a marker of
the form `[RERUN Rn: ...]`. The run plan is `docs/106`.

## Relationship to `docs/`

- `docs/` contains the internal technical reports, audit notes,
  and white papers used to develop the arguments.
- `analysis/report/` contains the journal-format distillations
  intended for external submission.

A manuscript may cite specific `docs/` reports as supplementary
material when a journal permits linking to a companion technical
report; in particular, the
`analysis/report/01-dgp-mean-moderation-vs-mvn/longform.tex`
document is the extended technical companion to that
manuscript's `report.Rmd`.

## Sharing manuscript drafts with collaborators

Every render automatically copies the produced PDF into a
project-local staging directory at `analysis/report/share/`
with a reproducible filename
`<NN-slug>[-short]-<YYYY-MM-DD>-d<N>.pdf`, where `<N>` is the
per-day draft counter (incremented for every render on the same
calendar day). The original `report.pdf` continues to land in
the manuscript directory unchanged; the staged copy is added
alongside.

Three invocation paths all trigger staging:

- **RStudio Knit button**: respects each Rmd's YAML `knit:` hook
  and routes the render through `tools/stage-render.R`.
- **Terminal wrapper**: `bash tools/render.sh <paper-slug>` (or
  `--short` for paper 04's short variant).
- **R session**: source the helper and call it directly with
  `source('tools/stage-render.R')$value('path/to/report.Rmd')`.

The staging directory is gitignored except for `MANIFEST.md`
(auto-generated by the render hook with one row per
render-and-stage event listing the staged filename, source path,
and render timestamp). To share a specific draft with a
collaborator, copy the file from `analysis/report/share/` and
attach it to email or upload to wherever they prefer.

Plain `Rscript -e "rmarkdown::render('report.Rmd')"` calls do
**not** trigger staging because they bypass the YAML `knit:`
hook. Use the terminal wrapper or the R-session helper for
distribution-ready renders.

## Splitting out at submission time

If a target journal requires a standalone submission bundle,
use `git subtree split` on the manuscript subdirectory to create
a focused repository preserving the relevant history.
