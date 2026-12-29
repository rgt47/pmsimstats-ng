# Paper 02: carryover-mitigation analysis strategies
*2026-07-30 17:12 PDT*

> **This paper has moved (2026-12-28).** The current manuscript, scripts and
> data are in the repository `rgt47/nof1analysis-simulation`, which will be made public
> with the paper. The local copy is
> `~/prj/res/40-nof1analysis-simulation/nof1analysis-simulation`.
> The files in this folder are an outdated copy, kept for history. Do not
> edit or render them.

Directory conventions and draft lineage for the carryover-sensitivity
manuscript.

## Master source

**Current state (2026-12-27).** `draft.Rmd` is the canonical manuscript and
`supplement.Rmd` its supplement. `report.Rmd` is a bullet outline of
`draft.Rmd`, rebuilt on 2026-12-27 with the `bulletize-report` skill. It keeps
the draft's headings, equations, tables, figure chunks and captions, and
reduces the prose to bullets that keep every number, citation and
cross-reference. The previous outline, which predates the null rerun of
2026-12-17, is `archive/report-2026-12-13-outline.Rmd`. Render the manuscript
with `bash tools/render.sh analysis/report/02-carryover-sensitivity/draft.Rmd`.

The rest of this section, and the layout and history below, describe earlier
states of the manuscript, when `report.Rmd` held the prose.

`report.Rmd` was then the single maintained source. Its scope was:

- Architecture B (MVN differential correlation) only.
- Exponential and Weibull DGP decay forms.
- Analysis specifications E2 (exposure-weighted) versus E3
  (lagged-treatment).
- Sensitivity blocks S1 through S4, plus the S6 cluster-robust
  recalibration.
- 216 cells at 500 replicates, filtered from the 540-cell production
  grid.

It consumes the `02xs-*` filtered figures under `analysis/figures/`
and the shared cell-level summaries under `analysis/data/`. It runs
no simulation code during knit. The build pipeline is documented in
the HTML comment at the top of the file.

Render with:

```bash
bash tools/render.sh analysis/report/02-carryover-sensitivity/report.Rmd
```

## Other live files

- `supplement.Rmd` is the supplement the master cites.
- `shared-data.R` is sourced by `report.Rmd` and `supplement.Rmd`.
  It loads the stored summaries and relabels pre-2026-12-09 files.
- `references.bib` and `vancouver.csl` are the master's bibliography
  and citation style.
- `cover-letter.md` and `title-page.md` are submission materials.
- `revisions/` holds the revision plans and the 2026-06-16 referee
  reports. It stays at the top level because comments in
  `analysis/scripts/carryover-sensitivity/41-run-g10-backfill.R` and
  `spec-labels.R` cite it.

## Directory layout

```
draft.Rmd                  canonical manuscript
report.Rmd                 bullet outline of draft.Rmd
supplement.Rmd             supplement
shared-data.R              data loader for both
references.bib, vancouver.csl
cover-letter.md, title-page.md
revisions/                 revision plans and 2026-06-16 referee reports
archive/
  report*.Rmd, ...         superseded manuscript drafts (see below)
  summaries/               summary.Rmd, its template and build script,
                           two-page summary, 02-*.pdf copies
  whitepapers/             whitepaper-g9, three-analysis-specifications,
                           carryover-specification-summary
  referee/                 referee reports of 2026-10-27 to 2026-11-15
  devresults/              report-devresults (development-run review;
                           150 replicates per cell, pre-A0b to A4b)
  misc/                    collab-edits PDF, statistics-in-medicine.csl
```

`archive/summaries/build-summary.R` builds `summary.Rmd` from
`summary-template.Rmd` and resolves paths relative to its own
location, so it needs a path check before it is run from the archive.
`archive/devresults/report-devresults.Rmd` still reads
`output/*-dev.rds` under `analysis/scripts/carryover-sensitivity/`.
Neither was re-run after the 2026-12-13 move.
`analysis/report/share/MANIFEST.md` records render-time source paths
and was not rewritten.

## Archived drafts

Four drafts preceded the master, in this order. Each is retained with
its final rendered PDF. None is maintained; the master supersedes all
of them.

| File | Scope | Superseded because |
|---|---|---|
| `archive/report.Rmd` | Full: both architectures, three decay forms (linear, exponential, Weibull), E1+E2+E3, S1-S5, full front and back matter, TOC | Scope narrowed for a self-contained evaluation |
| `archive/report-slim.Rmd` | Same scope; condensed Discussion, adds an N-of-1 primer, no TOC | Same |
| `archive/report-extra-slim.Rmd` | Narrowed to the master's scope; carries the `bullets`/`rgt`/`orig` three-part scaffolding with `rgt` placeholders | Scaffolding stripped and prose rewritten |
| (promoted to `report.Rmd`) | Narrative rewrite of the above | Current master |

Two later companions of the master are also archived:

| File | Scope | Superseded because |
|---|---|---|
| `archive/supplement-2026-10-21.Rmd` | Supplement to the nine-specification (G1-G9) report | Replaced by the A0-A4 `supplement.Rmd` (2026-11-11) |
| `archive/bullets-2026-10-09.Rmd` | Bullet outline of the report as of 2026-10-09 (nine specifications G1-G9, Tier 1/Tier 2 blocks); an authoring aid, not a manuscript | The 2026-11-11 short-list refactor (A0-A4) changed every section it outlines |

**Content held only by the archived full-scope drafts.** The
following is not in the master and must be taken from `archive/` if
needed:

- Architecture A (mean moderation) results and the Discussion
  subsection on architecture dependence.
- The linear decay form.
- The E1 (binary on-drug) specification results.
- Sensitivity block S5 (autocorrelation by carryover, exploratory).
- Discussion subsections on the latent-subtype question and on
  comparison with prior simulation studies, and the long-form
  Limitations section.

The journal back matter (conflict of interest, funding, data
availability, reproducibility) was restored into the master during
consolidation and does not need to be recovered from `archive/`.

**Rendering an archived draft.** Their relative paths were repointed
one level deeper on archiving (`../../../figures/`,
`../references.bib`, and `misc/statistics-in-medicine.csl` since
2026-12-13), and
`archive/claudecode.tex` supplies the scaffolding environments they
require. They should therefore still render in place, though this has
not been verified since the move. They read the full-scope `02-*`
figures, which are produced by the unsuffixed scripts
`03-render-figures.R`, `04-sensitivity-figures.R`, and
`07-type1-cr2-figure.R` under
`analysis/scripts/carryover-sensitivity/`. Those scripts are retained
solely for the archived drafts and are not part of the master's
build.

**Caveat on archived claims.** The full-scope drafts state the
exposure-weighted-dominance result more broadly than the data
support. The master qualifies it: the exposure-weighted
specification leads only under the Hybrid and OL+BDC designs and is
markedly inferior under the classical crossover design. Read the
archived drafts with that correction in mind.

**Specification labels.** The simulation output stores the three
analysis specifications as `A1`, `A2`, `A3`; every document here
displays them as E1, E2, E3. The mapping is applied at display time
in the `spec_display()` helper in each document's setup chunk, and
the stored values are never rewritten.

## Revision history

`revisions/` holds the referee reports of 2026-06-16 (full and slim
variants), the revision plan of the same date, the sister-paper
consistency review against paper 01, and the readability and
consistency review with its supporting figures. These are historical
records, not manuscript inputs.

## Analysis labels and stored codes

*2026-12-09*

The manuscript and supplement label the five analyses A0b to A4b. The
suffix b marks the fit with the baseline row. The code and data files use
other codes. Companion papers and earlier drafts use G codes.

| Manuscript | Companion papers | Stored code | Description |
|--|--|--|--|
| A0b | E0 | `E0` | Starting analysis |
| A1b | G1 | `E1` | Binary drug indicator |
| A2b | G6 | `E1cr2` | Binary indicator with CR2 |
| A3b | G8 | `E2cr2` | Exposure-weighted at the true half-life, CR2 |
| A4b | G10 | `E7null_cr2` | Exposure-weighted at the AIC half-life, CR2 |

The files of the with-row fits label A0b to A3b as `A0b` to `A3b` and A4b
as `A5`, a temporary label of `docs/87`. `to_a()` in
`analysis/scripts/carryover-sensitivity/spec-labels.R` maps the stored and
G codes to the manuscript labels. Summary files written before 2026-12-09
hold A0 to A4 in values and column names, and `shared-data.R` relabels them
on input.
