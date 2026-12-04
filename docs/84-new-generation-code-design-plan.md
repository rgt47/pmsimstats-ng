---
geometry: 'left=133pt,right=67pt'
---

# Design Plan for the Next Generation of the pmsimstats-ng Code
*2026-12-04 10:58 PST*

Author: pmsimstats team

Status: plan only. No code is written or changed by this document. The
plan is to be started after paper 01 is submitted (section 8).

## 1. Problem

The project has several code paths that generate and analyze the same
kind of data.

| Path | Location | Lines | Role |
|---------|----------------------|------|----------------|
| original | `original/` | 313 | frozen reference of the published process |
| original-extended | `original-extended/` | 403 | data.table, both architectures |
| package | `R/` (top level) | 636 | `pmsimstats` 0.3.0, refined process |
| tidyverse | `tidyverse/R/` | 1,184 | tidyverse, both architectures; the whole collection is one file |
| simple | `simple/` | not counted | base-R sandbox |
| nof1power | `nof1power/` | 541 | vendored engine for paper 04 |
| general builder | `31-general-sigma-builder.R` | 513 | paper 01 framework |

Locations are under `implementations/`, except the package and the
builder. The builder is in
`analysis/scripts/quick-sim/carryover-closed-form/`. The line count is
that of the generator file of each path (the whole collection file for
tidyverse).

Line counts are from `wc -l` on 2026-12-04 and are rough measures of
size, not of quality.

Three problems follow from this layout.

1. A choice of the data-generating process (DGP) is implemented
   several times, and each implementation needs its own parity test.
2. The estimand is not an object. It is defined by evaluating named
   assignments out of `01-e9-closed-form.R` (scripts 30, 37, 41, 43
   do this), and `01` does not run as a whole script against the
   current builder (`docs/83`, finding 1). A user can choose a
   moderation mechanism that is inconsistent with the estimand reported.
3. The generalization of paper 01 exists only as scripts. The package
   cannot express most of it (graded links as general rules, other
   kernels, lag and state carryover, combined moderation with
   arbitrary links).

## 2. Goals and non-goals

Goals:

- One place for each DGP choice, with the seven choices of paper 01 as
  the arguments of one specification object.
- The estimand as an object that carries its definition, its true
  value under a given specification and design, its estimator(s), and
  its performance measures.
- Exact agreement of matrices with the original and the package at
  the published settings, and statistical agreement for draws.
- Refuse non-positive-definite matrices by default, with repair only
  under an explicit option (the existing project rule).
- A report object that lists the parameters and their provenance
  (published, chosen, calibrated), to support the 18-item checklist.

Non-goals:

- Replacing the frozen `implementations/original`. It stays as the
  oracle.
- New statistical methods. Analyses are wrapped, not redesigned.
- Calibrating to a real trial.
- Carryover forms outside section 7.4 of paper 01, for versions 1 and
  2. Sequence-specific carryover and more than two treatments are
  extensions E1 and E2 of `docs/85` and are a possible later phase.

## 3. Principles

1. Specifications are data. A list or small classed object that can be
   printed, saved, and compared. Functions are accepted where the
   builder already accepts them (kernel, decay, link rule).
2. Separate four concerns: generator, design, estimand and analysis,
   runner.
3. Parity is the acceptance criterion for each step, not a late check.
4. Measure before optimizing (section 6).
5. Keep the existing manuscripts and scripts running by keeping
   these three public wrappers:

   - `buildSigma()`
   - `generateData()`
   - `generateSimulatedResults()`

## 4. Proposed architecture

Names are provisional.

| Object or function | Content | Built from |
|---|---|---|
| `dgp_spec()` | processes, kernel, cross-process block, carryover rule and decay, biomarker links, baseline link, moderation type, shifts | `sigma_spec()`, `process_def()`, `spec_*()` in script 31 |
| `design()` | visit schedule, expectancy, paths, allocation to paths; specified in `docs/85` (low-level fields, randomization points, constructor parameters) | `path_clocks()` and the `designs` list in `04-power-simulation.R` |
| `build()` | mean vector and covariance for one path, feasibility check, refusal rule | `build_general()`, `check_pd()` |
| `estimand()` | name, true value given spec and design, estimator, closed form if available, performance measures | new; definitions now in scripts 01, 30, 37 |
| `analysis()` | the contrast (E9, E9b), the published mixed model, the recommended model with CR2 | existing `lme_analysis()`, script 01, paper 02 core |
| `simulate()` | draws with cached Cholesky factors, censoring, replicates, parallel workers, seeds, results with Monte Carlo standard errors | the package and tidyverse simulation functions |
| `closed_form()` | exact moments and power for estimands that declare a closed form | script 01 and 30 |
| `report()` | parameter table with provenance, checks that ran, replicate counts | new |

Intended use, which is the case the user raised (interaction estimand
with the mean moderation mechanism):

```r
spec <- dgp_spec(
  moderation = 'mean',
  c_bm = 0.25,
  carryover = 'anchored',
  half_life = 1)

des <- design('hybrid')

est <- estimand('interaction', target = 'on_drug')

res <- simulate(spec, des, est, n = 70, reps = 5000)

closed_form(spec, des, est, n = 70)
report(res)
```

If an estimand and a specification disagree (for example an
interaction target defined through a covariance link when
`moderation = 'mean'`), `estimand()` must either compute the correct
target for that mechanism or stop with a message. The current scripts
handle this by branching on the rule inside `target_on()` (script 37).

## 5. Parity and test plan

Tests use `tinytest` in `inst/tinytest/`, per the project standard.

| Level | What | Reference | Existing basis |
|---|---|---|---|
| 1 | Mean and correlation matrices equal | original code at published settings, package, paper 02 core | scripts 32, 33, 34, 38 |
| 2 | Special cases of earlier processes | docs/81 section 2.8 | scripts 35, 36 |
| 3 | Closed forms equal Monte Carlo within error | stored matrix cells | script 30, 42 |
| 4 | Stored paper 01 outputs reproduce exactly (closed forms) | `matrix-cells/` | clean-directory run in `docs/83` (maximum difference 0) |
| 5 | Draws agree statistically with the original | power at published cells | script 40 (agreement within Monte Carlo error) |
| 6 | Refusal rule, repair only under the option | package tests | `test_sigma.R` in the package tests, per project notes |
| 7 | The design constructor rebuilds the stored `CO`, `2-cycle`, `Hybrid`, `OL+BDC` and `OL` designs and the paper 05 comparators exactly (schedule, expectancy, every path) | stored designs | `docs/85` section 7 |

Exact draw-for-draw agreement with the original is not achievable
across implementations that use different random-number order and,
between a container and a local session, different BLAS (project
notes). Level 5 is therefore statistical.

Diagnosed 2026-12-04 (docs/81 section 6N, one cell checked): the stored
`04` summary does not reproduce exactly on this host because the
simulated data differ (0 of 500 replicate estimates match, correlation
0.55), not because of the script version or the analysis software. The
likely cause, not tested, is the LAPACK-dependent eigendecomposition in
`MASS::mvrnorm`. Exact reproduction is therefore probably not possible
here, and level 5 stays statistical, as planned. Level 5 can be used as
an acceptance test on that basis.

## 6. Performance

The tidyverse collection is described as a production collection with
both architectures. Its efficiencies over the package were not
identified in preparing this plan. The package already caches Sigma
across parameter cells (`cached_sigma`) and uses `furrr` for
parallel workers (`R/generateSimulatedResults.R`). The tidyverse
`generate_data` also accepts `cached_sigma`.

Step 0 of the plan is a benchmark, not a port:

1. Time the package, tidyverse, original-extended, and builder-based
   drivers on one fixed grid (for example 3 designs, 3 half-lives,
   1,000 replicates, one worker and eight workers).
2. Profile the slowest path.
3. Decide which tidyverse features are worth carrying over, if any.

No speed target is set here, because no measurement exists.

## 7. Migration phases

| Phase | Work | Exit criterion |
|---|---|---|
| 0 | Tag the code that paper 01 relies on; benchmark; diagnose the 04 reproduction problem; resolve the license of code derived from the original | tag exists, benchmark table, written decision on license |
| 1 | Move `31-general-sigma-builder.R` into the package as `dgp_spec()`, `design()`, `build()` without changing behavior; `design()` follows `docs/85` (low-level specification, constructor, validity checks) | scripts 32 to 36 pass as tinytest; level 7 passes |
| 2 | Add `estimand()` and `closed_form()` from scripts 01, 30, 37; repair or replace script 01's main body | levels 3 and 4 pass |
| 3 | Add `simulate()` and `analysis()` wrappers; keep old entry points as thin wrappers | level 5 and 6 pass; paper 01 scripts run against the package |
| 4 | Migrate paper 02's driver core to the package | paper 02's checks (scripts 38, 39) pass on package code |
| 5 | Retire original-extended, tidyverse, and simple; archive them; document in `docs/legacy/INDEX.md` | no live manuscript or script sources them |

## 8. Timing

Start after paper 01 is submitted and its repository is tagged
(`docs/83`). Reasons: the paper's evidence rests on the current
scripts and stored outputs; changing them during review risks breaking
the link between the paper's numbers and the code that produced them.
The code derived from the original also needs a license decision
before it is redistributed in any form.

## 9. Risks

| Risk | Mitigation |
|---|---|
| Scope grows into a rewrite of the analyses | Wrap existing analyses; no new methods in phases 1 to 3 |
| Behavior drift breaks old manuscripts | Level 4 and 5 tests; wrappers keep old signatures; tag before phase 1 |
| Retiring collections loses a feature that a manuscript needs | Inventory each collection's exports against live scripts before phase 5 |
| The 04 reproduction problem is a real defect in a shared piece | Diagnose in phase 0; do not use level 5 until resolved |
| Another implementation is added without retiring the others | Phase 5 is part of the plan, not optional |
| License of derived code blocks public release | Phase 0 decision; ship fetch script instead of files if needed |

## 10. Decisions needed

1. Home of the new code: inside the `pmsimstats` package, or a separate
   package that the manuscripts depend on.
2. Package name and namespace, since `pmsimstats` is already the name
   of the original authors' package.
3. Whether paper 02 migrates (phase 4) or keeps its own driver core.
4. Which estimands ship first: the interaction on drug and the
   treatment effect as in paper 01, or also the main effect of paper 04.
5. Whether the `original-extended` and `tidyverse` collections are
   retired or kept for paper 04 and 11 reproduction.
6. The effort level: phases 0 to 2 only, or the whole plan.
7. The design-layer decisions of `docs/85` section 9.3: whether
   version 1 includes Williams-type designs; whether `analyzed` is a
   design field or an analysis argument; how 'told versus given' is
   modeled; whether designs outside the on-off structure are in scope;
   and which external reproduction targets are worth the effort.

Decided 2026-12-04:

- Decision 1: a separate package, so that the name of the original
  authors' `pmsimstats` package is not conflated and manuscripts depend
  on a versioned release.
- Decision 7, in `docs/85` terms: version 1 covers static
  two-treatment designs only (E1 and E2 deferred); `analyzed` is a
  design field; designs outside the on-off structure are kept on the
  roadmap as runner extensions (E4, E5, E7), not excluded.

- 'Told versus given' is modeled as an expectancy mapping.
- External reproduction targets for the first release: Grenet 2020,
  Hedges 2023 and the Hendrickson-based stored runs (`docs/85`
  section 7). Wang 2019 is skipped.

- Decision 2: the package is named `gxn1` ('generalized crossover and
  N-of-1'). It was free on CRAN on 2026-12-04; GitHub and Bioconductor
  were not checked.
- Decision 3: paper 02 migrates to `gxn1` in phase 4. Because paper 02
  is under collaborator review, phase 4 starts only after its
  submission and its checks (scripts 38 and 39) pass on the package
  code.
- Decision 4: the first release ships the interaction and the
  treatment effect; the paper 04 main effect follows later.
- Decision 5: `original-extended`, `tidyverse` and `simple` are
  retired after an inventory of live dependencies (phase 5).
- Decision 6: the whole plan, phases 0 to 5, is committed to.

All decisions in this section are now made.

## 11. Evidence status

- Inspected: file and line counts; the builder's arguments
  (`docs/83` and the earlier parameter inventory); the package's use
  of Sigma caching and `furrr`.
- Not verified: any speed difference between implementations; the
  content of the simple collection and the tidyverse analysis code
  beyond the function list; whether paper 04 and 11 scripts depend on
  features that exist only in a collection to be retired; the license
  of the original code.

## 12. Related documents

- `docs/81-paper01-refactor-general-crossover-carryover.md`
- `docs/83-paper01-repo-map-and-dependency-test.md`
- `docs/85-design-framework-whitepaper.md` (design layer)
