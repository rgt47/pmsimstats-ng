---
geometry: 'left=133pt,right=67pt'
---

# Design Plan for the Next Generation of the pmsimstats-ng Code
*2026-12-04 10:58 PST; section 7.9 added 2026-12-09 17:05 PST*

Author: pmsimstats team

Status: plan, with phases 0 to 3 largely built in `gxn1`. Section 7.9
(added 2026-12-09) records the state of the code. The plan text of the
earlier sections is unchanged; where it says 'no remote' or 'not
built', section 7.9 supersedes it. The plan was to start after paper 01
is submitted (section 8); work began earlier, in a separate package.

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

### 6.1 Benchmark results (2026-12-04)

Scripts: `analysis/scripts/quick-sim/benchmark/01-*` and `02-*`; data
in `analysis/data/quick-sim/benchmark/`. Host: 10 cores, 32 GB, R 4.6.2,
BLAS threads fixed at 1. Settings: designs CO, Hybrid and OL+BDC;
half-lives 0, 0.5 and 1 week; N = 70; compound-symmetry covariance
moderation. Implementations: original, original-extended, package,
tidyverse. Not benchmarked: the builder-based drivers.

Script 01 times one trial at a time (generate all paths, then fit the
implementation's own `lme_analysis`). Mean seconds per trial, one
worker, over the nine cells (median of 3 blocks of 60 trials each):

| Implementation | Generation | Fit | Total |
|---|---|---|---|
| original | 0.0328 | 0.0538 | 0.0866 |
| original-extended | 0.0326 | 0.0542 | 0.0868 |
| tidyverse | 0.0236 | 0.0644 | 0.0880 |
| package | 0.0334 | 0.0556 | 0.0890 |

Scaling from 1 to 8 workers (Hybrid, 480 trials) was 6.9 to 7.6 times
for all four.

Script 02 mirrors the batch functions: one generate call per path with
N times n_reps participants, covariance built once per path (cached
variants exist for the package and tidyverse only). Milliseconds per
simulated trial, 200 replicates per cell, mean over the nine cells:

| Mode | ms per trial |
|---|---|
| tidyverse, cached | 0.19 |
| tidyverse, uncached | 0.20 |
| original, original-extended, uncached | 0.25 |
| package, uncached | 0.26 |
| package, cached | 0.26 |

Findings (verified for these settings):

1. The four implementations differ by about 3% end to end. There is no
   speed reason to carry over anything from the tidyverse collection.
2. The model fit (`nlme` with AR(1) residual correlation) is about 54
   ms per trial. Batch-style generation is about 0.2 ms, so the fit is
   over 99% of the time of a batched run.
3. Caching gives no measurable gain in a batch: each cache entry is
   used about once, because its key includes the parameter set. Cached
   and uncached generation return identical data under the same seed.
4. Script 01 charges the covariance build to every trial, because it
   calls the generator once per trial. Its 'generation' column
   (about 33 ms) is therefore not a batch cost; it is the cost of
   rebuilding the covariance on every call.

Limits: one run per cell with no estimate of run-to-run variation, so
differences of 1 to 3% are noise; 200 replicates per cell in script 02;
memory for large N times n_reps and the batch functions' own splitting
and fitting overhead were not measured; script 01 converts between
`data.table` and tibble inside the timed sections for the tidyverse
collection, which confounds its generation and fit split.

Consequence for the plan: the only cost that matters is the fit. A
faster `gxn1` would need a lighter fitting routine or closed forms for
the estimands (phase 2), not a port of tidyverse generation code. No
speed target is set.

## 7. Migration phases

| Phase | Work | Exit criterion |
|---|---|---|
| 0 | Tag the code that paper 01 relies on; benchmark; diagnose the 04 reproduction problem; resolve the license of code derived from the original | tag exists, benchmark table, written decision on license |
| 1 | Move `31-general-sigma-builder.R` into the package as `dgp_spec()`, `design()`, `build()` without changing behavior; `design()` follows `docs/85` (low-level specification, constructor, validity checks) | scripts 32 to 36 pass as tinytest; level 7 passes |
| 2 | Add `estimand()` and `closed_form()` from scripts 01, 30, 37; repair or replace script 01's main body | levels 3 and 4 pass |
| 3 | Add `simulate()` and `analysis()` wrappers; keep old entry points as thin wrappers | level 5 and 6 pass; paper 01 scripts run against the package |
| 4 | Migrate paper 02's driver core to the package | paper 02's checks (scripts 38, 39) pass on package code |
| 5 | Retire original-extended, tidyverse, and simple; archive them; document in `docs/legacy/INDEX.md` | no live manuscript or script sources them |

### 7.1 Status (2026-12-04)

Phase 0: license inspected (unresolved, see below); diagnosis of the
stored `04` mismatch recorded (section 5); benchmark done (section
6.1); `gxn1` scaffolded locally at `~/prj/sfw/20-gxn1/gxn1` with no
remote. The tag of the code paper 01 relies on is not made; it waits
for paper 01's submission.

Phase 1 is complete in the sense of its exit criterion. The package has
`dgp_spec()`, the covariance builder, `design()` with its constructors
(docs/85, version 1), and `build()`, in base R with `stats` as the only
import. Scripts 32 to 36 are ported as tinytest files and level 7 is
tested. Verified by running: 104 checks pass without reference code (also
from an installed copy), and 162 pass with `GXN1_REFERENCE` set to this
repository. The reference run compares the builder with `04`'s `build()`
in 288 cells (clocks identical; mean, correlation and covariance within
1e-10, 1e-12 and 1e-12), the stored coupling ceilings, and the package's
`buildSigma()` and `generateData()` across 15 option cases and 6
draw-shift checks.

What this does not show:

- The parity files run only when `GXN1_REFERENCE` is set, so a bare
  `R CMD check` skips them.
- The refined-construct mean differs from the package's `buildSigma()` by
  4.5e-6 (relative covariance 3.1e-7), independent of carryover. The
  tolerance was set just above the observed value; rounding of the
  extracted parameters is a plausible cause, not verified.
- `R CMD check` has not been run, and `use_general_builder()` was not
  ported.
- `design()` records identifiability conditions as notes on the object,
  not as warnings, because a warning would fire on the legitimate
  open-label design (docs/85 says 'warn').
- Version 1 covers two treatments and static designs only. Estimands,
  closed forms and the runner (phases 2 and 3) do not exist.
- No code was taken from the tidyverse or original-extended collections,
  and those collections were not reviewed for features other than speed.
- The license of code derived from the original is unresolved: its
  `DESCRIPTION` says GPL 2.0 and its `LICENSE` file is GPL-3. `gxn1`
  copies no original code and its `License:` field is provisional.

### 7.2 Phase 2 status (2026-12-04)

`gxn1` commit 161eee0 adds `estimand()`, `closed_form()` and their helpers
(`allocate_n()`, `contrast_weights()`, `path_moments()`,
`pooled_slope()`, `treatment_moments()`) for the interaction estimator
(E9, E9b) and the treatment-effect estimator, in base R.

Verified by running:

- Level 4: `closed_form()` equals all 576 stored cells of paper 01
  (216 interaction, 144 treatment effect, 216 on-drug target; the
  CO, 2-cycle and Hybrid designs, constructs CS and sep, N = 70) to
  within 1e-10 (worst 5e-13).
- Level 3: a self-contained Monte Carlo (4000 replicates per cell) agrees
  with the closed forms in 15 comparisons of mean, SD and power (three
  interaction specifications and the treatment effect under the drug and
  null scenarios). Tolerances were 4 Monte Carlo standard errors for the
  mean, 4 binomial standard errors for power and 6% for the SD. The draws
  come from the builder's own matrices, so this checks the moment algebra,
  not the builder.
- Test totals: 119 checks without the reference repository, 182 with it.

What this does not show:

- The Monte Carlo check covers the Hybrid design, N = 70 and a few
  specifications; shifts other than the mean-moderation shift have no
  closed-form test.
- The interaction contrast keeps the sign convention of the old scripts
  (outcome reduction) and the treatment effect the opposite one; the two
  were not unified.
- The plan's item 'repair or replace script 01's main body' is not done:
  script 01 and its figures were left unchanged.
- The lme and CR2 analysis wrappers are not built (phase 3).
- `R CMD check` has not been run.

### 7.3 Phase 3 status (2026-12-04), in progress

`gxn1` commits eed2c16 and 0c0d2b2 add `draw_paths()`, `long_data()`,
`analysis()` (methods `published`, `car1`, `contrast`), `simulate()` and
`simulate_grid()` (furrr with an mclapply fallback, one cell per task, the
seed set inside the cell, one checkpoint file per cell), and helpers for
paper 01 (`design_paper01()`, `spec_construct()`, `coupling_ceiling()`,
`n_for_power()`).

Verified by running:

- Level 5: 15 Hybrid cells (arms A to E, half-lives 0, 0.5, 1, c_bm 0.25,
  500 replicates, lmerTest analysis) agree with the stored `04` power
  summary; largest |z| 1.87 for power and 2.04 for the mean estimate.
- Level 6: a coupling above the ceiling is refused; with refusal off the
  draw itself stops; a zero-expectancy visit is drawn at its mean.
- 229 checks pass with the reference repository, 147 without it.
- Paper 01 migration, first part: `50-matrix-cells-gxn1.R` recomputes the
  closed-form, target, planning (N for 80 percent power) and power-grid
  files of the matrix on `gxn1`. Compared by
  `51-compare-gxn1-to-stored.R`, 1,260 rows in five files agree with the
  stored files to within 4e-15 (planning N80 exactly). Its Monte Carlo
  (5,000 replicates, contrast analysis) agrees statistically with the
  stored Monte Carlo files: 216 interaction cells, max |z| 2.48 (mean) and
  3.36 (power); 144 treatment cells, max |z| 2.43 and 2.32; mean z near 0.
  The output went to a new directory, `matrix-cells-gxn1/`; the stored
  files were not overwritten.

- Paper 01 migration, second part (same day):
  - `53-e9-closed-form-gxn1.R` recomputes script 01's numerical output.
    Compared by `55-compare-e9-gxn1-to-stored.R`, the per-path table (768
    rows), the curves (8,712 and 2,904 rows), the gap curve, the heatmap
    grid, the ceilings, the factorization and the comparison with the
    stored `lmer` run agree with the stored files to within 1e-13 (most
    exactly). The new Monte Carlo (283 cells, both variants, 5,000
    replicates) agrees with the stored one (max |z| 3.24 for the mean and
    2.98 for power over 566 cells, mean z near 0) and with the closed
    forms (max |z| 3.16; 20 of 566 cells beyond 2, 3.5 percent).
  - `54-e9-figures-gxn1.R` redraws the docs/37 figures from those files.
    Figures 2 (power against the gap) and 3 (heatmap) are byte-identical
    to the stored images; figures 1, 4 and 5 differ only in their Monte
    Carlo points, which were redrawn.
  - `52-old01-comparison-gxn1.R` replaces script 40. Item 2: 62 feasible
    cells against the stored `04` summary, max |z| 3.14 for power, mean z
    0.02. Item 1 (published against decaying rule, 8 cells): max |z| 1.61.
    Constant rule at 0.1 week, 4,000 replicates: power 0.092.
  - `43-paper01-figures.R` now reads the gxn1 matrix files; five of its six
    paper figures are byte-identical to the stored ones (the sixth differs
    in its Monte Carlo points).
  - `inst/tinytest/test-moment-formulas.R` in `gxn1` replaces script 42
    (82 checks). `gxn1` gained the covar structure and a decayed mean
    rule; 311 checks pass with the reference repository, 234 without.
  - The superseded scripts (01, 30, 37, 40, 41, 42) carry a header note and
    were otherwise left unchanged; all new output went to new directories
    (`matrix-cells-gxn1`, `e9-gxn1`, `old01-comparison-gxn1`), so the stored
    files were not overwritten.

What this does not show or has not been done:

- Not migrated: the `lmer` Monte Carlo of script 30; scripts 06, 07, 08, 10, 11, 17, 24 of the same directory, the
  `hendrickson-problems` and `hybrid-design-primer` scripts, the
  compendium checks, paper 02's recommended-analysis loader and the patches
  verification, which also source script 31 or `04`. The dropout and
  censoring machinery behind the stored figure 4B reproduction
  (`fig4b-graded`, `g10-planning`) has no counterpart in `gxn1`. Those
  scripts still run on the old code, so the phase 3 exit criterion is not
  met.
- The thin wrappers for the old entry points are not built.
- The F1 analysis (CR2 standard errors) and the half-life selection
  methods are not in `gxn1`. (Updated
  2026-12-05: A4 and its half-life selection and CR2 inference are in
  `gxn1`, Section 7.5; F1 itself, with the expectancy terms, is not.)
- Level 5 covers the Hybrid design at c_bm 0.25 only.
- `simulate()` masks `stats::simulate()` when `gxn1` is attached.
- BLAS threads are not controlled in code.
- The migrated script needs `gxn1` installed; `gxn1` has no remote, so a
  clean checkout of this repository cannot run it yet.

### 7.4 Phase 3 status, analysis specification (2026-12-05)

Motivation. The A4b evaluation of paper 02 (`docs/86`, `docs/87`) compared
four variants of one analysis (A4, A4b, a version with the biomarker effect
freed at baseline, a covariate version), and the other estimand may need
another model. `analysis()` had three hard-coded methods. `gxn1` commit
a9ceadc adds a specification layer:

- `analysis_model()` describes the test of one estimand by its engine
  (`lmer`, `lme`, `contrast`), fixed-effects formula, target coefficient,
  random effect, residual structure (`iid`, `car1`), inference, exposure
  rule and row rule.
- `analysis_spec(interaction =, treatment =)` holds one model for each
  estimand, so the two may differ in engine and form. `analysis()` takes a
  preset name or a specification and selects the model by the estimand's
  type, and stops if there is none.
- `modify_analysis()` changes one component for one estimand or all.
  `analysis_preset()` gives `published`, `car1` and `contrast`.
- Values that are named but not implemented (`unstructured`, `satterthwaite`,
  `kenward_roger`, `cr2`, `fixed`, `aic_null`, `aic_full`, `post`,
  `add_baseline`, `covariate`, `intercept_slope`) are refused with an error.

Verified by running: a frozen copy of the original `published` and `car1`
methods is compared with the presets on four simulated trials, for both
estimands; all outputs are identical (`expect_identical`). A mixed
specification reproduces `car1` for the interaction and `contrast` for the
treatment effect; the target coefficient is found whatever the order of the
factors in the formula. The new test file has 35 checks. The suite without
the reference repository gives 273 results with no failure, and the parity
files that need the reference (68 results) have none either.

What this does not show or has not been done:

- No new analysis is implemented in this step (A4 followed, Section 7.5).
  The covariate coding and the freed-biomarker term are step 3; A4 is first, with a parity test that passes the stored data
  of `E7null_cr2` through the new function (tolerance 1e-4).
- `simulate()` still takes one analysis function. A named list of analyses
  fitted on each draw (so that variants are paired by construction) is
  step 4.
- The level 5 power comparison (`test-parity-power-sim.R`) was not rerun
  after this change; the identical-output test covers the same code path.
- A specification holds one model per estimand type; it does not
  distinguish variants of an estimand, except that the `contrast` engine
  reads the variant from the estimand.
- Not pushed: `gxn1` has no remote.

Order of the remaining work on this item: (1) specification and presets
(done); (2) port A4; (3) the A4b variants as presets; (4) several analyses
per draw.

### 7.5 Phase 3 status, A4 in gxn1 (2026-12-05)

`gxn1` commit b8f8b1b ports the recommended analysis of paper 02 to the
specification layer of Section 7.4.

- New components. Half-life rules `fixed`, `aic_null` and `aic_full`
  (candidates 0.25, 0.5, 1, 2 weeks; ML AIC to choose, REML refit; the
  exposure-weighted column `Dbc` is 1 on drug, 2^(-tsd/h) off drug after
  exposure, 0 before). CR2 inference through `clubSandwich` with
  Satterthwaite degrees of freedom. A row rule `post` that drops the
  baseline row. Half-life rules and CR2 need the `lme` engine and use the
  `optim` optimizer, as the original; the data are sorted by patient and
  time before fitting, because CR2 clusters by row position.
- Presets `a4` (the `E7null_cr2` analysis: post-baseline rows, `corCAR1`,
  aic_null, CR2; interaction model only) and `a5` (the same with the
  baseline row). The treatment-effect version of A4 is not defined, because
  nothing validates it.
- `long_data()` gains the columns `tsd` and `De` (8 columns, were 6), and
  every analysis returns a `half_life` column (`NA` unless a half-life
  rule is used).

Verified by running:

- A4 (null rule), the full-model rule and a fixed half-life of 0.5 week
  agree with a frozen copy of the original procedure on three trials
  (tolerance 1e-10), and with the original `fit_spec_s7` (`E7null_cr2`,
  `E7cr2`, `E3fix_cr2`) loaded from the repository on identical data
  (tolerance 1e-8); A4b agrees with the original fit on the same rows. The
  comparison is deterministic and does not depend on random streams. It is
  not a comparison with the stored simulation results.
- The suite without the reference repository gives 294 results with no
  failure. The files that need the reference (level 5 power test excluded)
  give 136, none failing.

What this does not show or has not been done:

- Three simulated trials of one design (Hybrid, N = 40, F arm) back the
  parity claim; the original and the port agree on the data they are given,
  but the port has not been run through the 47,000-trial cells of paper 02.
- The treatment-effect analysis and F1 (expectancy terms) are not in
  `gxn1`. The A4b variants (freed biomarker effect, covariate) are not
  presets yet, and `simulate()` still takes one analysis.
- The level 5 power test was not rerun after this change.
- `mmrm` and `glmmTMB` are engines as of 7.6. CR2 for fits other than
  `nlme::lme` has not been checked.
- Not pushed: `gxn1` has no remote.

### 7.6 Phase 3 status, `mmrm` and `glmmTMB` engines (2026-12-05)

`nlme` stays the reference for A4. The spec now accepts engine
`'glmmTMB'` (random intercept plus `ou()` on `t`, residual variance fixed
at 0, which gives the marginal covariance of random intercept plus
`corCAR1`) and `'mmrm'` (`sp_exp(t | ptID)`, with no random intercept, or
`us(visit | ptID)`). New spec values: `random = 'none'` (`mmrm`) and
`resid = 'unstructured'` (`mmrm`). The half-life rules work with both
engines. CR2 stays `nlme`-only. The `singular` output is a
non-convergence flag for the new engines. Tests: `test-analysis-engines.R`
(27 checks, none failing).

Comparison (scripts 66 and 67; 300 trials per cell; N = 35 and 70, c_bm =
0 and 0.25; `gxn1` separable-AR(1) graded construct, Hybrid design, a
fixed half-life of 0.5 week; AIC rule on the first 100 trials per cell).
This DGP is not the paper 02 driver's.

- `glmmTMB` reproduces `nlme` where it converges (median difference in the
  estimate 0, 95th percentile 0.0005, maximum 0.02; the p-value decision
  agrees in 98 to 99.7 percent of trials). The REML log-likelihoods differ
  by less than 0.02 at the 5th and 95th percentiles.
- 34 to 40 percent of `glmmTMB` fits at N = 35 and 18 to 22 percent at N =
  70 were flagged with a non-positive-definite Hessian. Flagged fits
  differ more from `nlme` (median 0.0066). The cause (weak identification
  of the random-intercept and OU variance split) is a hypothesis, not
  tested. `glmmTMB` took 0.3 to 1.7 s per fit against about 0.07 s for
  `nlme`. It is a cross-check, not a replacement.
- `mmrm` with `sp_exp` has size and power close to `nlme` model-based but
  is a different model (median difference in the estimate 0.008).
- `mmrm` unstructured is liberal: size 0.157 at N = 35 and 0.083 at N =
  70, SE/SD 0.72 to 0.87.
- CR2 against model-based `nlme` (same fit): size 0.037 and 0.063 against
  0.027 and 0.033 in the null cells; the decisions differ in 3 to 10
  percent of trials.

Limits: 4 cells, one design, one DGP, a half-life equal to the truth, 300
trials (Monte Carlo error about 0.01 for rejection rates). `mmrm`
`sp_exp` has not been evaluated on the paper 02 DGP.

### 7.7 Phase 3 status, A4b variants and paired analyses (2026-12-05)

The `rows` axis of the analysis spec gained `'covariate'` (post-baseline
rows with the baseline outcome as covariate `bl`) and `'free_bm'` (all rows
plus a baseline-only term `bm:bl0`), with presets `'a4c'` and `'a5s'`, the
two variants of `docs/87` Section 3.9. `simulate_multi()` applies a named
list of analyses to the same simulated trials, so that differences are
paired; for a given seed each analysis equals `simulate()` with that
analysis alone (tested). Checks: 342 results, none failing, with the level
5 power test excluded. The estimates of the new row rules equal direct
`nlme` fits at a fixed half-life (tested on 3 trials). The presets have
not been compared with script 64's draws from the paper 02 driver, so
parity with the 47,000-trial variants run is not established. The
generated-baseline visit (`rows = 'add_baseline'`) remains planned.

### 7.8 Scope: progression presets (2026-12-05)

**Purpose.** The mean path and the temporal correlation of the three
response components (`br`, `tv`, `pb`) are Gompertz and AR(1) in every
paper 01 and 02 run. The conclusions about the baseline row (`docs/87`)
depend on that choice, because every component is zero at baseline and the
baseline therefore shares only the patient level $BL_i$ with later visits.
A progression preset names an alternative mean path or correlation
structure for the three components, so that a robustness run is a few lines
and not a new driver.

**What exists (inspected, not all run).** `process_def()` accepts, per
component, a Gompertz curve (`max`, `disp`, `rate`), an arbitrary `curve`
function of the clock, a distributed `lag`, a first-order `state` model
(`target`, `tau_in`, `tau_out`), an expectancy scaling, a carryover rule
with exponential, linear or Weibull decay, and a covariance function
`cov_fn` (for example `wiener_cov()`). The kernel of the correlation is
AR(1) or compound symmetry. Tests cover `state`, `lag`, the decay
functions, a step `curve` and a `wiener_cov` process
(`test-extended-forms.R`, `test-special-cases.R`). The preset constructors
`spec_arm()`, `spec_construct()` and `spec_hendrickson()` fix the three
processes at the published Gompertz values.

**Findings from the scoping.**

1. *`lag` counts visits, not weeks.* The convolution is over visit lags.
   The Hybrid schedule has gaps of 4, 4, 1, 1, 1, 1, 4 and 4 weeks, so a
   cumulative effect built with `lag` would accumulate per visit and not per
   week. The `state` model uses the gaps in weeks and is the right form for
   a cumulative `br` in this design.
2. *Component names are load-bearing.* `moderation_shift()` finds the
   processes by the names `br` and `tv`. Presets must keep the names `tv`,
   `pb` and `br`.
3. *A persistent deviation needs no new code up to a point.* A `cov_fn`
   equal to $\sigma_p^2 \mathbf{1}\mathbf{1}' + \sigma_e^2 I$ gives a
   component whose deviation is partly fixed per patient. We built `tv`
   this way in the Hybrid design (published constants, separable cross
   correlation 0.2, total SD 10) for persistent shares $f$ of the variance.
   Verified by running `build()`: $f$ = 0.2, 0.4, 0.6 and 0.8 build (minimum
   eigenvalue 0.095) and $f$ = 0.9 builds (0.023); $f = 0.99$ and $f = 1$ are
   refused as non-positive definite. So persistence is available up to about
   0.9 and the limit is the same feasibility ceiling as for the coupling. A
   fully fixed deviation would need an independent patient-level node added
   to the sum of the components after baseline, which is new code in
   `draw_paths()`.
4. *The baseline is not a process node.* The processes have one value per
   post-baseline visit, so a persistent component is absent from the
   baseline row automatically. This is the property that makes the persistent
   case informative for A4b.
5. *Parameters for new shapes have no source.* The published Gompertz
   constants (`tv` 6.506, 5, 0.35; SDs 10, 10 times expectancy, 8) are
   Hendrickson's: the package data at commit 58b32a9, verified in
   `analysis/report/01-dgp-mean-moderation-vs-mvn/m1-parameter-provenance-
   2026-11-02.md`. That note does not say how Hendrickson derived them, and
   it shows that paper 02's `simulation-core.R` set is a different one (a
   test fixture with `tv` on the `br` curve, `tv` SD 6, `pb` SD 2). The
   note also finds that the published parameters give a standard deviation
   of change from baseline (16.0 to 19.2) closer to the CSP 563 data (17 to
   24) than the fixture set (about 11). Alternative shapes need a calibration
   rule or the comparison confounds shape with effect size.

**Proposed interface.**

- `progression(br, tv, pb, persistence, calibrate_to)` returns a list of
  `process_def()` objects named `tv`, `pb` and `br`.
  - `br`: `'gompertz'` (default), `'state'` (cumulative, with `tau_in`,
    `tau_out` and `target`), `'step'`.
  - `tv` and `pb`: `'gompertz'` (default), `'constant'` (the mean is a
    step to a level from the first post-baseline visit; `pb` keeps the
    expectancy scaling), `'zero'`.
  - `persistence`: named vector of persistent variance shares in [0, 0.9],
    default 0 (AR(1), unchanged).
  - `calibrate_to`: a reference visit and mean, so that a new shape matches
    the published mean at that visit (default: the published mean at week
    8 on drug).
- `spec_progression(spec, progression)` replaces the processes of a
  specification from `spec_construct()` or `spec_arm()`.
- Named presets: `'published'` (identical to the current specification),
  `'constant_nuisance'`, `'cumulative_br'` and `'persistent_nuisance'`.

**Tests.** (1) `'published'` reproduces `spec_hendrickson()` exactly
(means, SDs and correlation matrix). (2) Each preset has zero means at
baseline and a positive-definite matrix on every path of every paper 01
design. (3) Each mean equals the direct formula at the visits. (4) The
persistent share gives the stated within-patient correlation. (5) An
infeasible request is refused with the feasibility message. Existing
results must not change, because the default is `'published'`.

**Effort and risk.** About one day for the interface, the four presets and
the tests, plus the run time of the two robustness comparisons. The
fully fixed deviation (finding 3) is an additional small change to the
draw step and is not included. The risks are the calibration rule
(finding 5) and treating a robustness run as evidence about real trials,
since none of the alternatives has an empirical source.

**Decisions needed.** (a) Whether `calibrate_to` is the default or an
option. (b) Whether persistence above 0.9 matters enough to add the
independent patient-level node. (c) Which comparison to run first
(`'persistent_nuisance'`, the sharpest test of the baseline assumption, or
`'cumulative_br'`).

**Status (2026-12-05, later).** The interface is built in `gxn1`
(`R/progression.R`): `progression()`, `progression_preset()` and
`spec_progression()`, with the presets of this section and the options
`'emax'`, `'weibull'`, `'dose_ramp'` and `'dose_ramp_lag'`. The dose-ramp
options drive the drug effect from a titration schedule (relative dose
rising linearly over `ramp_weeks` of time on drug, an Emax function of the
relative dose, optionally through a first-order effect compartment) and
restart the ramp at each re-exposure. The `state` model of `process_def()`
now accepts a target that is a function of time on drug (steps of at most
0.05 week). The suite has 425 checks, none failing (level 5 power test
excluded). The first comparison, `persistent_nuisance`, is in `docs/87`
Section 3.10: A4b and A4bs lose 5 to 10 points against A4 at persistent shares
of 0.8 to 0.9. Not done: resuming at the dose reached after a
discontinuation, the independent patient-level node for shares above 0.9,
and any run of `cumulative_br`, `constant_nuisance` or the dose-ramp
options. The titration lengths (5 and 6 weeks) come from two prazosin trials
read in this project; `ed50`, `tau_in` and `tau_out` have no support in the
trials read and are sensitivity parameters.

### 7.9 State of the gxn1 codebase (2026-12-09)

We read the repository at `~/prj/sfw/20-gxn1/gxn1` (private) for this
section. Items are labeled run, inspected or not done. The last full
suite run we made, earlier today, gave 754 checks with no failure. We
did not rerun it for this update. The count is lower than the 1,040
reported on 2026-12-07. The likely reason is that the Shiny app and its
tests moved out of the package (below); we did not confirm it.

**Size and layout (inspected).** The package has 17 files in `R/`
(3,399 lines), 31 test files in `inst/tinytest/`, 70 exports, and base R
with `stats` as the only import. The `DESCRIPTION` still says that
estimands and simulation are not yet implemented, which is out of date.
Its license field remains provisional. The `origin` remote is
`github.com/rgt47/gxn1`. The branch is level with `origin/main` at
commit 0198ed0 (2026-12-09), apart from the uncommitted work listed
below.

**Phases against the plan.**

| Phase | State | Evidence |
|---|---|---|
| 0 | benchmark, diagnosis and scaffold done; the tag and the license decision are open | sections 7.1, 8 |
| 1 | done: `dgp_spec`, `design()` with its constructors, `build()` | run |
| 2 | done: `estimand()`, `closed_form()`; between-arm forms added 2026-12-05 | run |
| 3 | `analysis()`, `simulate()`, `simulate_grid()`, `simulate_multi()` built; old entry points are not wrapped | inspected |
| 4 | not started; paper 02 keeps its own driver core | not rechecked |
| 5 | not started | inspected |

**Built since section 7.8.**

1. *Design layer (`docs/85` section 11).* `design_trial()` gained
   `spacing_by` and `segment_order`. The `analyzed` flag is stored but
   no analysis function reads it (inspected).
2. *Analysis axes.* `analysis_model()` has engine (`nlme`, `glmmTMB`,
   `mmrm`), random, residual, inference (model, CR2), half-life rule and
   rows. The ladder A0 to A4b, and the variants A4c and A4bs, are
   presets. `'add_baseline'` is still refused.
3. *Missing data.* `missing_spec()` and its presets (the three paper 02
   mechanisms, the Hendrickson patterns, and block-dependent dropout
   through `prev_off` and `prev_on`), calibration of the rate,
   inverse-probability weights (oracle and estimated), analyses on
   incomplete data, and a study layer (`missing_study_grid()`,
   `missing_diagnostics()`, `missing_study()`). Validation is written
   up in `docs/missingness-validation-2026-12-08.md` and covers
   calibration, a population-level run, the Figure 4 reproduction and
   the paper 02 dropout cells. The grid run of the study layer for
   paper 02 and the intermittent-missingness case are not done.
4. *Progression.* `progression()`, `progression_preset()` and
   `spec_progression()`, with per-process parameters, as in section
   7.8. The `cumulative_br`, `constant_nuisance` and dose-ramp options
   have not been run in a study.
5. *Diagnostics.* `observed_correlation()` gives the correlation of the
   biomarker with the observed response by visit.
   `coupling_ceiling()` gives the largest feasible `c_bm` for a design.
6. *Gradual onset of the interaction (`docs/91`).* `mean_rule =
   'carryover'` for the mean-shift form is committed. The covariance
   form (`'cov_gradual'`, a trajectory link with a design-wide
   denominator) and `link_denoms()` are uncommitted. Its 21 new checks
   pass (run). Its `NAMESPACE` entry was not regenerated because
   `devtools` is not installed, and it has no parity test against the
   original package generator.
7. *Removed.* The prognostic components were taken out of the DGP on
   2026-12-06. The Shiny app was moved to a separate package,
   `gxn1shiny`, on 2026-12-08, and the deployment plan
   (`gxn1.rgtlab.org`) is a proposal with no provisioning run.

**Parity coverage.** The parity files for the package, the original
data generator, the closed form, censoring and the power simulation are
in `inst/tinytest/`. Those that need the reference repository run only
when `GXN1_REFERENCE` is set. Level 5 covers the Hybrid design at
`c_bm` 0.25 only, and the level 5 power test is excluded from the
default run.

**Not done or open (inspected unless noted).**

- `R CMD check` has not been run (as of the 2026-12-07 plan; not
  rechecked).
- The tag of the code paper 01 relies on is not made. Paper 01 is not
  yet resubmitted, and its Tables 1 and 4 now depend on the decision on
  the covariance-form normalization (`docs/91`, `docs/92`).
- The F1 analysis with expectancy terms is not a preset. `simulate()`
  still masks `stats::simulate()`.
- A named Weibull carryover decay exists (`decay_weibull(k)`, tested).
  Parity with the tidyverse `carryover_decay()` was checked by reading
  the formulas, not by a test.
- The phase 3 exit criterion is not met: the scripts listed in section
  7.3 still run on the old code, and no thin wrappers for the old entry
  points exist.
- Decision 3 of section 10 (paper 02 migrates after its submission)
  stands. Paper 02 is still under review.
- The external targets of `docs/85` section 7 have not been run.

**Order of the remaining work.** (1) Commit the covariance-form work
after its `NAMESPACE` and a parity test; (2) fix the `DESCRIPTION` and
run `R CMD check`; (3) make `analyzed` take effect or document it; (4)
the thin wrappers and the remaining script migrations, which close
phase 3; (5) tag the paper 01 code after resubmission. Phases 4 and 5
follow the decisions already recorded.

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

Parallelization of `simulate()` (decided 2026-12-04, built in phase 3;
`gxn1` has no runner yet):

- The backend is `future` with `furrr`, with a fallback to
  `parallel::mclapply` when `future` is not available.
- The unit of work is one cell (design, half-life, effect size, N), with
  the seed set inside the cell as in `04`, so that results do not depend
  on the number of workers on a given platform.
- The worker count comes from `parallelly::availableCores()`, not
  `parallel::detectCores()`, because the simulation host limits each job
  by a cgroup.
- BLAS threads are fixed at 1 in the workers.
- Each cell's result is saved as it finishes, so an interrupted run
  resumes.
- Draws are not identical between a container and a local session
  (different BLAS and LAPACK builds); paired arms must run on the same
  platform.
- The benchmark (section 6.1) found 6.9 to 7.6 times speedup on 8 workers
  for all four existing implementations.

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
