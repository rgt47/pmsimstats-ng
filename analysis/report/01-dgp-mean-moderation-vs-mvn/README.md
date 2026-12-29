# Paper 01: DGP architectures for biomarker-treatment interaction
*2026-07-31 11:51 PDT*

> **This paper has moved (2026-12-28).** The current manuscript, scripts and
> data are in the repository `rgt47/dgptutorial`, which will be made public
> with the paper. The local copy is
> `~/prj/res/39-dgp-tutorial/dgptutorial`.
> The files in this folder are an outdated copy, kept for history. Do not
> edit or render them.

Directory conventions and draft lineage for the
mean-moderation-versus-MVN manuscript.

## Master source

**Current state (2026-12-19).** `draft.Rmd` is the canonical manuscript,
titled 'Generating data for simulated clinical trials: a tutorial, with
N-of-1 trials as a focused case'. `supplement.Rmd` is its supporting
information. `report.Rmd` is a bullet outline of `draft.Rmd`, regenerated on
2026-12-19 with the `bulletize-report` skill. It keeps the draft's headings,
equations, tables, figure chunks and captions unchanged, and reduces the prose
to bullets that keep every number, citation and cross-reference. The outline
of 2026-12-14, which preceded the IMRaD renumbering, is
`archive/report-2026-12-14-outline.Rmd`. Render the manuscript with
`bash tools/render.sh analysis/report/01-dgp-mean-moderation-vs-mvn/draft.Rmd`.

The rest of this section, and the layout and history below, describe the
manuscript as it stood before 2026-12-14, when `report.Rmd` held the prose.

`report.Rmd` was then the single maintained source. Its scope was:

- Two DGP architectures: mean moderation (the biomarker scales the
  treatment effect in the conditional mean) and covariance
  moderation (differential correlation, the multivariate normal
  approach).
- Three within-subject designs: crossover (CO), Hybrid, and
  open-label plus blinded discontinuation (OL+BDC).
- Carryover half-lives of 0, 0.5, and 1.0 weeks, with $N = 35$ per
  randomization path and an $N = 70$ robustness check.
- Tutorial framing aimed at applied statisticians new to the N-of-1
  setting, including an N-of-1 primer in the Introduction.
- Plain prose. The three-part `bullets` / `rgt` / `orig` paragraph
  scaffolding was dropped on 2026-10-07; do not reintroduce it.

The scope bullets above describe the 2026-07-31 consolidation and
are stale. Since then the manuscript was retitled 'Toward an optimal
data-generating process for simulating predictive-biomarker
interactions in aggregated N-of-1 trials', all mean-moderation
material was removed (2026-10-27), and the Hybrid design at $N = 70$
is the primary case. Refresh these bullets with the pending outline
noted under Known defects below.

The document runs no simulation code during knit, but it does load
stored results: its chunks call `read.csv()` on files under
`analysis/data/` (about 19 calls) and include figures from
`analysis/figures/`. It requires `../sim-preamble.tex`,
`../references.bib` (the shared bibliography one level up) and the
local `vancouver.csl`.

Render through the stamping wrapper, from the repository root:

```bash
bash tools/render.sh analysis/report/01-dgp-mean-moderation-vs-mvn/report.Rmd
```

The render of 2026-11-21 is 72 pages (`pdfinfo report.pdf`).

## Other live files

- `title-page.md` is submission material.
- `vancouver.csl` is the master's citation style. The bibliography
  is the shared `../references.bib`.
- `supplement/` holds the PDFs S1 to S7. The master cites S5 (the
  mathematics compendium) and S6 (separable covariance).
- `m1-parameter-provenance-2026-11-02.md` records where the
  response and baseline parameters of `simulation-core.R` came from
  (referee comment M1). It stays at the top level because a header
  comment in `analysis/scripts/carryover-sensitivity/simulation-core.R`
  cites it by name.
- `planning/` holds the journal-target recommendation.
- `docs/` holds the `pub_review` whitepaper and remediation log.

## Directory layout

```
draft.Rmd                  canonical manuscript (since 2026-12-14)
supplement.Rmd             supporting information
report.Rmd                 bullet outline of draft.Rmd
vancouver.csl              citation style
title-page.md              submission material
supplement/                supplement PDFs S1 to S7
planning/                  journal-target recommendation
docs/                      pub_review whitepaper and remediation log
m1-parameter-provenance-2026-11-02.md
archive/
  report.Rmd, ...          superseded manuscript drafts (see below)
  summaries/               bullets, summary, two-page summary,
                           appendix-b, correlation-structure
  whitepapers/             Architecture C whitepapers and the
                           extraction plan (material now in paper 11)
  referee/                 referee reports; revisions/ holds the
                           response drafts and reviews
  misc/                    local references.bib and CSL for the
                           archived drafts, claudecode.tex, the
                           annotated review PDF
  build/                   knit figure output of earlier renders
```

Files cited elsewhere by their former top-level paths now live
under `archive/`. For example,
`revisions/33-paper01-dgp-architecture-review.md` is at
`archive/referee/revisions/`, and
`architecture-c-extraction-plan.md` is at `archive/whitepapers/`.
`analysis/report/share/MANIFEST.md` records render-time source paths
and was not rewritten.

## Archived drafts

Two drafts preceded the master. Each is retained with its rendered
PDF. Neither is maintained; the master supersedes both.

| File | Scope | Superseded because |
|---|---|---|
| `archive/report.Rmd` | Comprehensive two-architecture manuscript: numbered subsections throughout Sections 4, 6, and 7, a TOC, line numbers, and full journal back matter | Tutorial rewrite adopted; its long-form subsections were condensed into narrative sections |
| `archive/report-with-responses.Rmd` | Response draft of 2026-05-06: the older two-architecture body with tracked changes (`\add`, `\del`, `\repl`) plus a point-by-point reply to eleven reviewer comments | Superseded by the revisions it proposed |

**Content held only by the archived comprehensive draft.** The
following is not in the master and must be taken from
`archive/report.Rmd` if needed:

- The numbered biology subsections 4.1 (when mean moderation is
  appropriate), 4.2 (when covariance moderation is appropriate),
  and 4.3 (the prazosin-PTSD case), which the master compresses
  into the single narrative Section 4.
- The seven numbered alternative-analysis subsections 6.1 through
  6.7 (on-drug-only restriction, weighted analysis, within-subject
  contrast, two-stage random slopes, exclusion of contaminated
  observations, design-level solutions, qualitative comparison),
  which the master compresses into Section 6 plus a single
  comparison subsection 6.1.
- The four numbered literature subsections 7.1 through 7.4
  (treatment effect heterogeneity, prevalence of each architecture,
  crossover and N-of-1 methodology, precision medicine trial
  design), which the master compresses into Section 7.
- Separate journal back matter under its own headings: conflict of
  interest, funding, data availability, reproducibility. The master
  carries this material condensed into a single
  "Notes and reproducibility" section.

**Content held only by the archived response draft.** The editorial
preface and the point-by-point responses C1 through C11 to the
reviewer (Rebecca C. Hendrickson) exist nowhere else in this
directory. The tracked-changes markup itself is of historical
interest only.

**Rendering an archived draft.** Their `bibliography` and `csl`
bibliography and CSL paths point to `archive/misc/` (repointed
2026-12-13 when the local copies moved there), and
`archive/claudecode.tex` supplies the scaffolding environments the
comprehensive draft requires. Both were re-rendered in place on
2026-07-31. They have not been re-rendered since the 2026-12-13 move.

## The dual-channel architecture (paper 11)

A third architecture, activating the mean and covariance channels
simultaneously with independent parameters $c_{bm,A}$ and
$c_{bm,B}$, was developed in this manuscript through 2026-07-01 and
then extracted to paper 11
(`analysis/report/11-combined-dgp-architecture/`) under
`architecture-c-extraction-plan.md`. The extraction was applied to
the comprehensive draft on 2026-07-01 but not to the draft that
became the master, which continued to carry the material until the
consolidation of 2026-07-31.

The master now retains only forward-pointing references to paper
11, in the Introduction, at the close of Section 2.2, in Section 4,
and in Section 5.1. Material removed from the master during
consolidation, and available from paper 11 or from the
pre-consolidation history:

- Subsection 2.3 defining the combined architecture (sequential
  MVN-draw-then-mean-shift construction, algebraic boundary
  reductions, the $\alpha$ mixing parameterization) and its
  paragraph in the Mathematical Comparison.
- Subsection 3.4 and its $3 \times 3$ power table
  (`tab:arch-c-power`), covering the $c_{bm,A} \times c_{bm,B} \in
  \{0, 0.22, 0.45\}^2$ grid at $t_{1/2} = 1.0$ week, together with
  the super-additivity commentary.
- The Architecture C column of the Section 5.1 decision table and
  the mixing-weight guidance that followed it.

**Caveat on the archived boundary-validation claim.** The
subsection 3.4 that was removed asserted that the combined
parameterization recovers each single-channel limit, while also
noting that its boundary cells are not numerically comparable to
the Section 3.1 tables because that grid used $N = 35$ as a total
rather than per randomization path. The extraction plan records
this as referee finding MC-1 and assigns the corrective re-run to
paper 11. Read the archived grid with that correction in mind.

## Known defects and pending changes in the master

- None recorded. The raw-citekey defect listed here earlier
  (`[@pmsimstats-paper08]` inside a raw-LaTeX `bullets` block) no
  longer applies: the current `report.Rmd` does not cite that key at
  all (checked by grep, 2026-11-23). It survives only in the
  superseded `archive/summaries/bullets.Rmd`.
- `archive/summaries/bullets.Rmd` summarizes the pre-2026-08-26 manuscript, not the
  master, and is no longer cited by it. It now carries a superseded
  notice, and its Section 3.3 ($N = 140$ robustness check) is
  labeled as an unverified legacy result with no generating script
  or data in the repository.
- The manuscript's goal is being restated (2026-10-07): from a
  comparison of two architectures to the specification of the
  compendium's reference data-generating process, refined from the
  published process for prazosin-like drugs. A section outline for
  the restated paper is pending.
