# Group C run plan for M1 to M7
*2026-12-12 19:12 PST*

Author: pmsimstats team. This plan is a proposal for approval. Nothing
in it has been started. No cost has been timed. Every duration below is
an estimate from the cell counts in the marker text and from the
8-core, 24 GB limit per job on the default simrun host. Evidence label
for all entries: proposed.

## 1. Principles

- Run in the order of dependency. M1 R1 comes first because most other
  items need a driver on the base specification.
- Use simrun for any job over about 10 minutes. Ask before each launch.
- Record commit, package versions, parameter set and seed in every
  stored output. This also closes M1 R11 and the container reruns.
- Pair arms on the same platform and seed stream. Container and local
  draws are not identical.
- Store replicate counts and MCSE with each summary. Fit failures stay
  in the counts.
- Replace a marker only from a stored file, never from a recalled value.

## 2. Stage 0: engine work (no long runs)

| Step | Marker | Work | Output |
|---|---|---|---|
| 0.1 | M1 R1 | Port the paper 04 engine DGP to the base specification (rho 0.7, c_1 0.2, anchored carryover, weeks, stop on non-PD). | Engine version tag |
| 0.2 | M1 R2 | Baseline row or visit factor in the Hybrid and diagnostic-design analyses. | Driver flag |
| 0.3 | M1 R11 | Version and commit stored in every artifact. | Shared helper |
| 0.4 | M1 R12 | `check-pilot.R` and `00-smoke-test.R` pass after 0.1 to 0.3. | Test log |
| 0.5 | (M2 R1, R13; M4 R13) | Extend the paper 10 drivers to OL, N = 35 and 140, and mean moderation. | Driver flags |

Stage 0 is code work and short smoke runs. Gate: 0.4 passes, and the
no-row arms reproduce stored rates to the printed digits, as the
baseline-row path did on 2026-12-12.

## 3. Stage 1: shared-cell runs (largest cost)

One grid serves several manuscripts, so we run it once and read it
from M2, M3 and M4.

| Job | Markers served | Cells | Replicates | Est. time |
|---|---|---|---|---|
| J1 null and alternative grid | M2 R13, R3, R6; M4 R1, R13 | 4 designs x 2 encodings x N 35, 70, 140 x null and alternative x half-lives 0, 0.5, 1 | 3,000 | 6 to 12 h |
| J2 decomposition | M2 R4 | Same designs, encodings and N, both parameter sets | 3,000 | 4 to 8 h |
| J3 null calibration of main-effect arms | M1 R8 | Every arm, base specification | 5,000 | 2 to 4 h |
| J4 M1 sensitivities | M1 R3, R4, R5, R6, R10 | S1, S2, S3, S7, S8, S4, and the paper 04 grid | 1,000 to 3,000 | 4 to 8 h |

Gate before J1: a one-cell pilot at 200 replicates per design to
time the job and to confirm the fit-failure rate.

## 4. Stage 2: manuscript-specific runs

| Manuscript | Markers | Run | Est. time |
|---|---|---|---|
| M2 | R5, R7, R8, R9 | Kenward-Roger, parametric bootstrap, selection-aware interval, four-strategy comparison, GEE and MMRM with the row | 6 to 10 h |
| M3 | P3, P4, P9, P10, P11 | Placebo-response and trend pathways with the row, random-slope variants, noisy row | 6 to 10 h |
| M3 | P8 | F1A0B, 1,000 trials with a full bootstrap, three cells | 10 to 24 h (bootstrap dominates) |
| M4 | R3, R4, R5, R9, R10 | Three-component arm, c_1 0.2 at every lag, boundary cells, curve family, curve null cells | 6 to 10 h |
| M4 | R11 | Worker-count dependence of dual-channel results | 1 to 2 h |
| M5 | R2, R5, R6, R7, R9 | Calibration on the base DGP, stored-side comparison, seed check, population run, cells that run under the base DGP | 3 to 6 h |
| M6 | R9 | CR2 null size of A4b under each dropout condition, 3,000 or more null datasets (`cr2-olbdc-check/01-run-cr2-null.R`; not opened, so reuse is unchecked) | not estimated |
| M7 | R4, R5 | Per-replicate bootstrap LRT at N = 70, Lo-Mendell-Rubin test | 6 to 20 h (hlme fits) |

Total, all stages: roughly 55 to 120 hours of job time, serial per
host. Using the second host (`sim-mercury-ts`) for M7 and M3 P8 would
shorten the elapsed time. Both estimates are unverified.

## 5. Dependencies

- M1 R1 gates M1 R3 to R10, M1 R11 and R12.
- Stage 0.5 gates J1, J2 and M4 R13.
- M7 R4 gates M7 R3. M7 R1 and R7 are run first as cheap hlme fits.
- M5 R3, R4, R8 and R10 need gxn1 and the paper 02 driver. They run
  before the release only if the release tag is fixed.
- Blocked and not in this plan: M5 R1, and M6 R1 to R8 and R12, wait on
  the gxn1 release (`docs/103`: R1 to R8 call the `gxn1` process). M6 R10
  needs the paired replicates of R2 and R3. M6 R7 runs only if decision 6
  keeps the DR pseudo-outcomes. M6 R4 and R11 are reading only and can
  start now. M6 cannot be written before M5 fixes the preset names. Container reruns M2 R12, M3 P12, M4 R12 and M5 R11 run once
  after all stages, in one container, with versions recorded.

## 6. Risks

- The base specification may change power in cells the drafts already
  describe. Text that cites a replaced number must be rewritten, not
  patched.
- M1 R7 (closed form on the base DGP) may not extend. If so, the
  closed-form claim is dropped from M1.
- hlme fits may fail more often with the row and a non-stationary
  residual. Failure counts are reported, not dropped.
- The M3 P8 bootstrap may exceed the time estimate by a factor of two
  or more. A pilot at 50 trials gives the real cost before launch.
- Paper 13's Hybrid bound (M3 P5) is still untraced.

## 7. Proposed order and approval points

1. Stage 0 (0.1 to 0.5). Approval point: none, no long runs.
2. J1 pilot, then J1. Approval point A: launch J1.
3. J2, J3, J4. Approval point B.
4. Stage 2, M2 then M4 then M3, with M3 P8 last. Approval point C.
5. M5, M6, M7 runs. Approval point D.
6. Container rerun, marker cleanup, re-render, then the archive moves.

## 8. Not covered

- gxn1 release and its public flip.
- T1 open items.
- The stale `docs/86` and `docs/87` PDFs.
- Moving papers 03 to 17 to `analysis/report/archive/`.

## 9. Stage 0 progress (2026-12-12)

Route decided: patch `nof1power` (the paper 05 engine). The paper 04
linear DGP stays a labeled departure.

- 0.1 done in part. `nof1power` 0.2.0 adds `rule = 'anchored'` to
  `apply_carryover_to_component()` and the model-parameter column
  `carryover_rule` (default `compounding`, so stored results are
  unchanged). New tests in `inst/tinytest/test_carryover_rule.R`: 6
  pass. The full suite gives 81 of 82. The one failure is
  `test_trial_design.R` line 39 (`p1$tod`). It is in code this change
  does not touch, and it was not investigated.
- The driver switch is `PMSIM_SPEC=base` in `00-designs.R`. It sets
  rho 0.7, c_1 0.2 at every lag and anchored carryover. The default
  `legacy` keeps 0.3, 0.1 and 0.05 and compounding. Base runs write
  `sensitivity-NN-name-base.rds`, so no stored file is overwritten.
- Checks run: legacy-spec data with the new column equals data without
  it in all four Hybrid paths (`all.equal`, same seed). Anchored differs
  from compounding by at most 0.23 in the BR draws at half-life 1 week,
  path 1. The smoke test passes in both specs.
- 0.3 done for the paper 05 sweeps. `save_sweep()` stores spec, package
  versions and an optional `PMSIM_GIT_REV`. Paper 04 artifacts are not
  covered. Skipped by decision (2026-12-13): paper 04 results stay
  without stored versions, and M1 should say so.
- 0.4 partly done. `00-smoke-test.R` passes in both specs.
  `check-pilot.R` passes (0 failures). A rerun of S1, S2, S3 and S7 is
  still needed before M1 R12 closes.
- 0.2 code done (nof1power 0.3.0). `lme_analysis` takes
  `op$baseline_step` (default FALSE, so stored runs are unchanged).
  When TRUE it adds `fu`, 1 at follow-up and 0 at the baseline row, if
  `Dbc` varies among follow-up visits (OL and parallel designs get no
  term, since `fu` would equal `Dbc`). `default_analysisparams()` has
  a `baseline_step` argument. Tests: `test_baseline_step.R`, 4 of 4
  pass. The M1 R2 rerun of the Hybrid cells is not done.
- Not done: the baseline-row analysis for the diagnostic designs, and
  stage 0.5 (paper 10 drivers for OL, N = 35 and 140, mean moderation).
- Text to fix in M1: the departure table says paper 05 uses days. The
  code uses weeks (`STD_WEEKS`, `carryover_t1half` and the AR(1) gaps
  are in weeks), with a 3/7 week half-life as the 3-day baseline.

## 10. Stage 0.5 progress (2026-12-12)

`diagnose-null-type1-cr2.R` and `diagnose-alt-cell-cr2.R` now take
`--design` (OL, CO, Hybrid, OLBDC), `--n`, `--t1half`, `--arch` (mvn or
mean_moderation) and `--prefix`. The defaults (Hybrid, N = 70, 1 week,
mvn) keep the stored output names. Any other cell adds design, N,
half-life and encoding to the file name.

- Verified by running: the default cell with 60 replicates reproduces
  the stored estimates and CR2 p-values to 4e-8 (300 paired rows).
- Verified by running at 12 replicates, with the row: OL N = 70, CO
  N = 35, OL+BDC N = 140 with mean moderation, Hybrid N = 70 with mean
  moderation. All generate and fit. These runs check that the code
  executes. Their rejection rates carry no information.
- OL needs `--bl-row`. Without it Dbc is constant and bm:Dbc is aliased
  with bm, so the driver stops. In OL the specifications E1, E2, G9 and
  G10 give identical rows. E3 (lag term) and F1 (expectancy) fail in 12
  of 12 replicates because expectancy and the lag are constant. The
  failures are recorded in the fit-failure table, not dropped.
- Under mean moderation c_bm scales BR by the centered biomarker. It is
  not a correlation, so one non-null c_bm does not carry across
  encodings. The alternative c_bm for that encoding needs a decision
  before J1.
- `diagnose-kappa-analytic.R` was not extended. It is analytic and
  covers the covariance encoding only.

## 11. Alternative c_bm for mean moderation (2026-12-12)

Decision (user): match the two encodings, not the nominal value.

Run: Hybrid, N = 70, half-life 0, A4b (G10) with CR2 and the row, 1,000
replicates per cell, seed 20261212. The five output files were
deleted after the numbers below were read and are not stored. The runs
are seeded and take about 20 minutes, so the table can be regenerated.

Power was 1.000 for covariance moderation at c_bm = 0.45 and 0.995 to
1.000 for every mean-moderation cell, so power is saturated and cannot
calibrate. The match is on the standardized effect, the mean estimate
over its empirical SD (MCSE of each about 0.13):

| Encoding | c_bm | Mean estimate | Empirical SD | Estimate / SD |
|---|---|---|---|---|
| Covariance | 0.45 | -3.730 | 0.645 | -5.78 |
| Mean | 0.45 | -3.725 | 0.784 | -4.75 |
| Mean | 0.50 | -4.138 | 0.784 | -5.28 |
| Mean | 0.55 | -4.549 | 0.785 | -5.79 |
| Mean | 0.60 | -4.963 | 0.787 | -6.31 |

The on-drug slope is the same at nominal 0.45 (difference 0.005, MCSE
0.03). The mean-moderation estimate has an empirical SD 1.21 times
larger. Interpolation gives a matched mean-moderation c_bm of 0.55,
with an uncertainty of about 0.02 from the MCSE of both z values. The
match holds at half-life 0 only. With carryover the covariance
encoding fades off drug and the mean shift does not, so the encodings
differ in exposure profile and no single c_bm matches them there.
Use 0.55 for the mean-moderation alternative cells of J1 and J2.

## 12. J1 pilot (2026-12-12)

Five cells at 200 replicates, N = 70, half-life 1 week, with the row,
seed 20261213, 7 workers on the local host. Outputs deleted after
reading. Evidence: run, not stored.

| Cell | s per replicate | Fit failures | G10 CR2 rejection (MCSE) |
|---|---|---|---|
| OL, mvn, c_bm 0 | 0.10 | E3 and F1 200 of 200 | 0.055 (0.016) |
| CO, mvn, c_bm 0 | 0.12 | none | 0.035 (0.013) |
| Hybrid, mvn, c_bm 0 | 0.12 | none | 0.030 (0.012) |
| OL+BDC, mvn, c_bm 0 | 0.12 | none | 0.025 (0.011) |
| Hybrid, mean, c_bm 0.55 | 0.13 | none | 0.995 (0.005) power |

Projection for J1 (144 cells, 3,000 replicates): about 6 minutes per
cell at N = 70, about 14 hours in total. N = 140 is slower and N = 35
faster, so the total is uncertain. The 200-replicate rates say nothing
about size. No generation failures in any cell.
