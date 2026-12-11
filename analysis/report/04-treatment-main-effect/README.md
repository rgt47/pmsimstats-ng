# treatment-main-effect

*2026-05-06 10:17 PDT; revised 2026-12-10 22:55 PST*

## Title

Power of a multi-crossover N-of-1 design versus a parallel-group trial
for a treatment main effect: a linear-DGP pilot simulation.

## Status (2026-12-10)

`report.Rmd` is a complete manuscript. It reports a closed-form power
derivation and a simulation of eight cells with 2,000 replicates each
(job 45, finished 2026-10-29, seed 20261028). It has no pending
tables. It reads `analysis/data/derived_data/04-mainfx-pilot-summary.rds`
and the eight replicate files in
`analysis/data/derived_data/04-mainfx-pilot/`, and it stops with an
error if either is missing.

The manuscript is a pilot. It uses a linear DGP and a randomized 4 + 4
multi-crossover. It does not simulate the Hybrid design,
treatment-effect heterogeneity or a placebo response. The target
journal is undecided (Statistics in Medicine or Trials). The author
roster, affiliations, contributions and suggested reviewers are
placeholders. No referee has read this version. The report of
2026-10-28 concerned the manuscript archived at
`archive/report-2026-10-09-pre-revision.Rmd`.

## Provenance

The manuscript was migrated into `pmsimstats-ng` on 2026-05-06 from the
standalone compendium `~/prj/res/06-nof1-power/nof1_power/`. The
current text depends on
`analysis/scripts/treatment-main-effect/pilot-core.R`. It does not use
the vendored `nof1power` package.

## Directory contents

| File | Role |
|---|---|
| `report.Rmd` | Canonical manuscript source |
| `report.tex`, `report.pdf` | Last rendered LaTeX and PDF |
| `references.bib` | Manuscript bibliography |
| `statistics-in-medicine.csl` | Citation style |
| `title-page.md` | Title page, word counts and front matter |
| `cover-letter.md` | Cover letter for the current manuscript |
| `referee-report-2026-10-28.md` | Referee report on the archived manuscript |
| `archive/` | Superseded manuscript, short report and outputs |
| `00-remediation-plan.md` | Plan of 2026-05-19 for the archived manuscript; not current |
| `PLAN_power_methods_section.md` | Planning note for a methods section; not current |
| `bullets.Rmd`, `bullets.tex`, `bullets.pdf` | Bullet summary of the archived study (2026-10-09); not current |

Driver scripts are in `analysis/scripts/treatment-main-effect/`. The
files `pilot-core.R`, `production-run.R` and `check-pilot.R` belong to
the current manuscript. The governing protocol is
`00-ademp-protocol-v1.md`.

## Build

Render through the project wrapper from the repository root:

```bash
bash tools/render.sh analysis/report/04-treatment-main-effect/report.Rmd
```

The manuscript loads stored summaries and computes the closed form at
render time. It does not rerun the simulation. The fast checks are
`Rscript analysis/scripts/treatment-main-effect/check-pilot.R`.

## Author

pmsimstats team
