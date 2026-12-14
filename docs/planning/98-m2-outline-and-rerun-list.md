# M2 outline and rerun list: calibration of the interaction test
*2026-12-11 19:16 PST*

**Author.** pmsimstats team

**Purpose.** This document outlines manuscript M2 of `docs/97` and lists
the reruns that must finish before its text can be written. M2 merges
paper 10, paper 08 and paper 17, and takes one paragraph from paper 07.
It uses the base specification of `analysis/report/BASE-SPEC.md`.
Nothing here has been run.

## Evidence

| Label | Meaning |
|-----------|--------------------------------------------------------|
| inspected | I read the passage in the manuscript or script listing |
| agent | reported by a review agent for `docs/97`, not rechecked |
| proposed | a design choice made here, not yet agreed |

Table: Evidence labels

For this outline I read the section headings of papers 08, 10 and 17,
the Limitations of papers 10 and 17, the deviations table of paper 08
and the Reproducibility section of paper 10. I did not reread the Results
sections. Numbers below come from the agent reports and are not
recomputed. I did not open any driver script.

## 1. The question and the claim

**Question.** Why is the model-based Wald test for the biomarker-by-drug
interaction conservative in aggregated N-of-1 trials, and which
correction restores size without losing power under the recommended
analysis A4b?

**Claim the stored evidence supports so far (agent).** For the
production model M3 the exact population calibration ratio kappa is about
1.06, and size is about 0.03 to 0.04. About a third of the excess comes
from mean misfit. The excess does not shrink with N. CR2 moves size to
about 0.045 to 0.049 and raises power by 3 to 4 points. A degrees-of-freedom
correction cannot repair the conservatism. These results hold for E1 to
E3, G9 and F1 and are not evidence about A4b (inspected, paper 10
Limitations).

**The gap M2 must close.** No fit in paper 10 includes a baseline row, and
A4b was not fitted (inspected). Paper 02 recommends A4b. M2 is not
publishable as 'calibration of the recommended analysis' until A4b is in
the ladder.

## 2. Proposed outline

Target length is about 10,000 words (proposed). Source sections are in
parentheses.

| Section | Content | Source | Words |
|---------|--------------------------------|-------------------------|-------|
| 1 | Introduction: the conservative test, what is known | 10 Intro, 08 Intro | 800 |
| 2 | Setting: base DGP, ladder, estimand | cite 01, 02, BASE-SPEC | 500 |
| 3 | Diagnostic instruments: exact kappa, first-order decomposition, working-covariance ladder M0 to M3, mean-model ladder | 10 Diagnostic instruments | 1,600 |
| 4 | Why the test is conservative: mean part and covariance part, no shrinkage with N | 10 Results 1 to 3 | 1,800 |
| 5 | Remedies: CR2, Kenward-Roger, selection-aware interval, bootstrap | 10 Results 4, 17 Sec. 5.1 to 5.2 | 1,700 |
| 6 | Power at the alternative: free mean, random slopes, random-effect structures | 10 Results 5, 17 Sec. 5.3 to 5.4 | 1,000 |
| 7 | Test procedure: dichotomization, GEE, MMRM | 08 Results, 17 Sec. 5.5 | 1,400 |
| 8 | Discussion and limits | 10, 08, 17 | 900 |
| 9 | Conclusions (numbered) | all | 300 |

Table: Proposed outline

**What is cut (proposed).**

- The closed-form strict RM-ANOVA derivation of paper 08 (about 1,500
  words) becomes an appendix paragraph. The paper itself calls it
  standard.
- Cohen's 2/pi result is stated and cited, not derived.
- The F-family bootstrap of paper 17 (F1A0B, 20 cells) moves to M3.
  The agent report finds little inflation for calibration to remove and a
  power loss of 0.05 to 0.085.
- The glossaries of the three papers merge into one.
- Paper 07 contributes one paragraph: the pooled size of 0.034 (MCSE
  0.004) at the OL+BDC cell and a pointer to Section 4.

**Order of argument.** Sections 3 and 4 explain the problem exactly.
Section 5 tests the remedies on the same DGP. Section 6 asks what the
remedies cost in power. Section 7 compares families of procedures.
Section 8 states what rests on one design and one cell.

## 3. Decisions needed before the reruns

1. **Encoding for the test-procedure section.** Paper 08 used mean
   shift with no carryover. The base DGP uses graded covariance coupling
   (proposed default). Cohen's 2/pi factor assumes a bivariate normal
   biomarker and may not carry over. Options are the base encoding only,
   or both, with the second as a sensitivity arm.
2. **Designs.** Paper 10 used the Hybrid design only. Paper 08 used
   OL+BDC. Proposed: Hybrid as the primary design and OL+BDC as the second.
   CO is excluded unless a referee asks, because the agent reports that
   its size is anticonservative under model-based inference.
3. **Where the F-family goes.** Proposed: M3. This removes about one
   third of paper 17's cells from M2.
4. **Sample sizes.** Paper 10's gradient used 35, 70, 140, 280. Paper 08
   used 25, 35, 70, 100. Proposed: 35, 70, 140 for all arms.
5. **Parameter set for the decomposition.** The split of the excess
   depends on the set (inspected, paper 10 Limitations). Proposed: report
   the published and the refined sets side by side, one table.

## 4. Rerun list

Costs are not estimated. The simulation host gives each job 8 cores and
runs one job at a time (inspected, `CLAUDE.md`). Every rerun uses paired
seeds, one container, the base DGP and `stopOnNonPD = TRUE`, and records
the git commit and package versions in the output file.

| ID | Rerun | Closes | Gate | Existing driver (agent) |
|----|--------------------------------------------|-----------------|------|----------------|
| R1 | Fit A4b (baseline row, AIC half-life, CR2) in the paper 10 ladder: size, kappa, power | no A4b in paper 10 | blocks M2 | `diagnose-null-type1-cr2.R`, `55-run-a4-baseline.R` |
| R2 | Exact population kappa for the model with the baseline row, analytic | A4b not covered by kappa | blocks Sec. 4 | `diagnose-kappa-analytic.R` |
| R3 | One shared-cell run at Hybrid and OL+BDC, N = 70: LME, CR2, A4b, dichotomized RM-ANOVA, contrast, GEE-MD t reference | power values 0.782, 0.831, 0.852 unreconciled | blocks Sec. 7 | `01-study1-test-procedure.R`, `02-mancl-t-reference.R` |
| R4 | Decomposition at published and refined parameter sets | split depends on set | Sec. 4 | `diagnose-null-type1.R` |
| R5 | Kenward-Roger on M3; parametric-bootstrap reference; design dependence (stages 4b and 5) | stated as not run | Sec. 5 | `diagnose-null-type1-kr.R` |
| R6 | Power under the alternative for a free mean per visit | not evaluated | Sec. 6 | `diagnose-alt-cell-cr2.R` |
| R7 | Selection-aware interval and slope factorial at OL+BDC and one more half-life, published set | one design, one half-life | Sec. 5 and 6 | `02-a4b-bootstrap-interval.R`, `01-run-baseline-row.R` |
| R8 | Four-strategy comparison and random-effect structures under the published set with the row | run under simcore2026 only | Sec. 6 | `29-run-g9-random-effects.R` |
| R9 | GEE and MMRM with the row, with an AR(1) working correlation, in one engine | gxn1 and driver engines differ | Sec. 7 | `diagnose-null-type1-gee.R`, `66-engine-comparison.R` |
| R10 | Diagnose the 2 percent gls versus mmrm M2 SE difference | unresolved | minor | none named |
| R11 | Store the output of the architecture-equivalence check | marked [verify] | minor | `check-null-architecture-equivalence.R` |
| R12 | Rerun all of the above in the container with commit and package versions recorded | files carry no commit | all | `run-paper10-refined.sh` |

Table: Rerun list. The driver names are from directory listings and agent
reports. I did not open them to confirm that they can be reused.

**Dependencies.** R1 and R2 come first, because Sections 3 to 5 depend on
A4b being in the ladder. R3 gates the comparison in Section 7. R12 is a
property of every other run and not a separate job.

**Risks (inferred).**

1. If A4b shows a different kappa from M3, the narrative of Section 4
   changes. The merged paper then explains A4b, not M3.
2. The baseline row in the DGP has no visit-level noise (agent, paper
   17). Any power gain from the row rests on that choice. R1 and R7 should
   include a noisy-baseline arm, as paper 02 and `docs/86` evaluated.
3. Moving paper 17 to the published set may change its F-family-free
   results. They are reported as paired differences, which should be
   stable, but this is not checked.
4. The agent reports four different parameter versions across papers 08,
   10 and 17. Reconciling them is part of R3 and R4.

## 5. Order of work

1. Settle the five decisions of Section 3.
2. Run R1 and R2 and read the result before anything else.
3. Run R3, R4 and R5 in parallel on the two simulation hosts.
4. Run R6 to R9.
5. Write Sections 3 to 7 from stored files, with every number read at
   render time, as papers 08 and 10 already do.
6. Run R10 and R11 as cleanup, then render through `tools/render.sh`.

## 6. Decisions recorded 2026-12-12

- Test-procedure section: both encodings (covariance and mean
  moderation). The 2/pi factor must be checked under each.
- Designs: all four (OL, CO, Hybrid, OL+BDC). The CO design preset is
  unidentifiable for the expectancy model (docs/64), so expectancy
  analyses on CO need a stated substitute.
- F-family bootstrap: moves to M3.
- Sample sizes 35, 70, 140. Decomposition at the published and refined
  parameter sets.
- The two-encoding, four-design choice multiplies the cells in R3 to
  R9. Section 4 gives no cost estimate, so one is needed before launch.
- Section 3 lists these as open. The choices above supersede it.

## 6a. Driver findings (inspected 2026-12-12)

I opened the driver heads, not their full bodies. Nothing was run.

- `55-run-a4-baseline.R` already fits A2, A3 and A4 with and without
  the baseline row (the 'bl' suffix) on the 30 cells of job 27. That
  is A4b in the paper 01 and 02 labels. It takes `--params published`
  or `simcore2026`, `--check`, `--smoke` and `--max-reps`. Its cells use
  the CO, Hybrid and OLBDC designs at N = 35 and 70, covariance
  encoding, c_bm 0.45. It has no OL design, no N = 140 and no
  mean-moderation cell. Its guard compares the plain refits with stored
  estimates, so it cannot be pointed at new cells unchanged.
- R1 is therefore partly met for paper 02's cells. It is not met for
  paper 10's ladder. The paper 10 drivers (`diagnose-null-type1*.R`,
  `diagnose-alt-cell-cr2.R`, `diagnose-kappa-analytic.R`) use
  `p10_gen_long()` from `paper10-common.R` and I found no baseline-row
  step in them. `add_bl_rows()` in script 55 is the function to reuse.
- `paper10-common.R` fixes `dgp_arch = 'mvn'`. The mean-moderation
  runs need a new cell grid or the paper 08 driver, which calls
  `generateData` with `mean_moderation` on OL+BDC only.
- `run-paper10-refined.sh` states about 10 CPU-hours, 1.5 to 2 hours of
  wall time, for one parameter set, covariance encoding, three designs
  and N = 35 and 70 (comment dated 2026-10-29, not re-timed). Adding the
  baseline row, OL, N = 140, a second encoding and a second parameter
  set multiplies that by roughly 2 for the parameter set, 2 for the
  encoding and 1.3 for the extra design, before the row and N = 140
  costs. I did not time any of it, so treat 50 CPU-hours as an
  order-of-magnitude guess.
- The CO design is also in script 55's grid, where A4 uses the
  expectancy-free model, so the docs/64 problem does not arise there.
  It does arise for any F-family or A5 fit on CO.

## 7. What was not checked

- I did not reread the Results sections of papers 08, 10 or 17.
- I did not open any driver. Whether `55-run-a4-baseline.R` or the paper
  10 drivers accept a baseline-row option is unknown.
- The kappa values in Section 1 are agent reports and were not
  recomputed.
- Run times and host availability are unknown.
- Journal fit for *Statistics in Medicine* was not checked against
  current author instructions.
