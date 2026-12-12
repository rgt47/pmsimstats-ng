# M7 outline and rerun list: class-aware tests for latent classes
*2026-12-12 06:48 PST*

**Author.** pmsimstats team

**Purpose.** This document outlines manuscript M7 of `docs/97` and lists
the reruns and edits needed before submission. M7 is paper 03 kept as a
stand-alone manuscript. It uses the base specification of
`analysis/report/BASE-SPEC.md`. Nothing here has been run.

## Evidence

| Label | Meaning |
|-----------|--------------------------------------------------------|
| inspected | I read the passage in the manuscript or script listing |
| stored | I read the value from a stored `.rds` summary file |
| proposed | a design choice made here, not yet agreed |

Table: Evidence labels

I read `report.Rmd` of paper 03 from the Abstract to the Conclusions, the
README and the head of the 2026-10-28 referee report. I read the header
and the lines around the analysis call of `12-referee-rerun.R`
(719 lines) and the header of `13-check-referee-rerun.R`. I read the
null and alternative `summary.rds` files for selected cells. I did not
read the supplement, the remaining drivers, `00-ademp-protocol.md` or
`02-deviations-log.md`. I did not run anything.

## 1. The question and the claim

**Question.** Can a test from a two-class mixture model detect a
biomarker-predicted responder class in an aggregated N-of-1 trial with
valid size and more power than a linear mixed model?

**Claim the stored evidence supports (stored).** In the Hybrid design the
answer is no, at N = 35, 70 and 140.

- The linear mixed model with CR2 rejected 0.046, 0.052 and 0.048 of
  2,000 null replicates (MCSE 0.005 each). Its kappa was 0.96, 0.99 and
  1.00.
- The gating Wald test rejected 0.192, 0.270 and 0.307 of 1,895, 1,897
  and 1,901 converged fits (MCSE 0.009 to 0.011). The rate rose with N.
- The bootstrap likelihood-ratio test of two classes rejected 0.088,
  0.136 and 0.200. The rate rose with N.
- The bootstrap-gated gating test rejected 0.029, 0.055 and 0.085.
- At N = 70 under class scaling with gating slope 1.5, the bootstrap-gated
  test had power 0.121 (MCSE 0.011). The linear mixed model with CR2 had
  0.353 (MCSE 0.015).

These numbers come from `referee-rerun-null/summary.rds` and
`referee-rerun-alt/summary.rds`. They agree with the Abstract of the
current `report.Rmd`, which computes them at render time.

**What the paper can claim, and what it cannot.** It can claim that the
tests it implemented were invalid or underpowered. It cannot claim that
no class-aware analysis can compete. The manuscript already says so.

## 2. Can paper 03 go forward nearly as is?

**Yes for the structure, no for the analysis label and the scope.**

What is ready (inspected):

- The Hybrid-design study is a complete null block (3 cells, 2,000
  replicates) and alternative block (15 cells, 1,000 replicates), with
  the seed scheme, package versions and parameter set recorded.
- The referee report of 2026-10-28 asked for a rerun on a design with an
  off-drug contrast. The rerun was done. The Results now rest on it.
- The pilot and production null cells are retained 'for the record'
  and are labeled as not answering the question.

What blocks submission:

1. **The analysis is not on the ladder.** The driver comment states that
   `lme_analysis()` fitted `Sx ~ bm + t + Dbc + bm:Dbc + De` at a fixed
   analysis half-life of 0.2 week (inspected, verified by
   `13-check-referee-rerun.R` per its header). That is A3 at the policy
   half-life plus a design-expectancy main effect. It has no baseline
   row in the formula, and I did not find a baseline-row step in the
   listing I read. It is neither A4b nor A5. The manuscript calls it
   'the linear mixed model' without a ladder label. See R1.
2. **The class-aware arm shares the fixed effects of that model, so its
   comparison is internally fair but not against the recommended
   analysis.** The reader of paper 02 will ask how the tests compare
   with A4b.
3. **Parameter-set text conflicts with the driver header.** The Methods
   state the published parameter set (biomarker mean 124.3, SD 15.4).
   The driver header describes the simcore2026 defaults (BR sd 8, TV sd
   6, PB sd 2, biomarker N(0, 1)). The code later standardizes the
   biomarker, and the stored `PARAM_SET` file exists. I did not open it.
   One of the two descriptions is stale. See R2.
4. **The producing drivers were written before the base-spec labels.**
   Nothing in them needs recoding, but the manuscript text needs the
   BASE-SPEC labels.
5. **Length and scope.** The manuscript has 7,425 words with the Glossary,
   Abbreviations and Declarations, plus a supplement. The pilot,
   production null cells and the MVN-approximation derivation make it
   longer than a stand-alone result needs. See Section 3.

## 3. Proposed outline

Target length is about 7,000 words in the main text (proposed). The
supplement keeps the extended literature review and taxonomy.

| Section | Content | Source in paper 03 | Words |
|---------|--------------------------------|----------------------------|-------|
| 1 | Introduction: three encodings, aims | Background, Aims | 800 |
| 2 | Setting: base DGP, ladder labels, estimand | Notation, cite 01, 02 | 500 |
| 3 | Latent-class DGPs: gate, class scaling, random slopes, correlation match | Methods DGP sections | 900 |
| 4 | The MVN approximation: marginal correlation formula and its failure regimes | MVN approximation | 600 |
| 5 | Tests of class count: non-regular problem, bootstrap LRT, gated tests | Testing for a second class | 800 |
| 6 | Design of the study: Hybrid design, cells, analyses, measures | Methods | 900 |
| 7 | Results: size, power, calibration | Hybrid-design Results | 1,500 |
| 8 | Discussion and limitations | Discussion | 700 |
| 9 | Conclusions | Conclusions | 300 |

Table: Proposed outline of M7

Cuts (proposed):

- The open-label pilot and production null cells move to the supplement
  as a short appendix. They tested a different model on a design with no
  off-drug contrast, and the manuscript says they do not answer the
  question.
- The Related work section keeps the paragraphs on Muthen, Senn and the
  growth mixture literature and moves the rest to the supplement.
- The Glossary and Abbreviations merge with the shared glossary of the
  consolidated set.

Additions (proposed):

- A5 and A4b rows in the comparison (R1).
- One paragraph on the per-replicate bootstrap, if R4 is run.

## 4. Decisions needed before the reruns

1. **Comparator.** Should the linear mixed model arm be refit as A4b, as
   A4b and A5, or kept as the current model with a ladder label
   (A3 at 0.2 week plus De)? Proposed: report the current model under its
   label and add A4b.
2. **Class-aware arm and the baseline row.** `hlme` would need the same
   baseline row to keep the fixed effects identical. Proposed: add the
   row to both arms, so every arm is A4b-like.
3. **Per-replicate bootstrap.** The manuscript names it as untested.
   Proposed: run it on the null block at N = 70 only, because the cost is
   one bootstrap per replicate. Alternative: state it as a limitation and
   run nothing.
4. **Other class-count tests.** The Lo-Mendell-Rubin and Chen modified
   likelihood-ratio tests are named and not run. Proposed: run Lo-Mendell
   -Rubin if `lcmm` or a companion package provides it, else leave as a
   limitation.
5. **Size-adjusted power.** The Limitations say the stored per-replicate
   statistics were not used for size adjustment. Proposed: compute it
   from `all.rds` if the file holds the statistics, which needs no new
   simulation.
6. **Encoding.** The study covers the correlation encoding and two
   mixture DGPs. Proposed: no mean-moderation cell.

## 5. Rerun and edit list

Costs are not estimated. The driver prints a timing block with `--time`.

| Id | Item | Cost class | Blocks |
|----|---------------------------------------------------------|---------|-------|
| R1 | Add a baseline row to `lme_analysis()` input and to the `hlme` data in `12-referee-rerun.R`, and fit A4b-like arms. Reuse `add_bl_rows()` from `55-run-a4-baseline.R` after checking that its column set matches. | rerun | Section 7 |
| R2 | Reconcile the parameter-set text. Open `PARAM_SET` and `meta.rds` in both stored directories and compare with the Methods and the driver header. Edit whichever is stale. | no run | Section 6 |
| R3 | Size-adjusted power from `all.rds` if it holds per-replicate statistics. | no run | Section 7 |
| R4 | Per-replicate bootstrap likelihood-ratio test on the null block at N = 70. | rerun, large | Section 5 |
| R5 | Lo-Mendell-Rubin test on the null block, if available. | rerun | Section 5 |
| R6 | Diagnose the rising bootstrap rate. The Discussion offers an untested explanation (independent residuals in `hlme`, autocorrelated components). Test it by refitting with an autocorrelated residual if `hlme` allows it, or by simulating the null from the one-class fit with independent residuals. | rerun | Section 7 |
| R7 | Check `hlme` multi-start budget (5 starts, 30 iterations) against a larger budget on 200 null replicates at N = 70. | rerun, small | Section 6 |
| R8 | Record commit, R and package versions in the stored run. The run records package versions and seed scheme. Confirm the commit and container. | no run | Section 6 |
| R9 | Apply BASE-SPEC labels to the text and the tables. | edit | Section 2 |
| R10 | Move the pilot and production null material to the supplement. | edit | Section 3 |
| R11 | Rerender the manuscript and supplement through `tools/render.sh`. | edit | all |

Table: Rerun and edit list

R1 is the only rerun that changes the headline comparison. R3 and R8 cost
nothing in simulation and should be done first. R2 may change the Methods
text, so it comes before any rerun.

## 6. Order of work

1. R2 and R8. Both are reads of stored files.
2. R3. It may remove one limitation without a run.
3. Decide items 1 to 6 of Section 4.
4. R1 with `--smoke`, then `--time`, then the full null and alternative
   blocks on the simulation host.
5. R4 to R7 as decided.
6. R9 to R11.

## 7. Risks

- Adding the baseline row may change the null calibration of the linear
  mixed model. Paper 10 found kappa near 1.06 for its models (agent), and
  the current kappa of 0.96 to 1.00 might not hold. The size comparison
  would then need restating.
- The mixture fits may fail more often with the extra row. The null
  non-convergence rate is already about 5 percent (stored: 105, 103 and 99
  of 2,000 fits did not converge).
- The Biometrical Journal may expect a worked application. The prazosin
  data are not analyzed. The manuscript says so. This is the largest
  submission risk.

## 8. What was not checked

- I did not read the supplement, the referee report beyond its first
  sections, the ADEMP protocol or the deviations log.
- I did not open `PARAM_SET`, `meta.rds` or `all.rds`.
- I did not confirm that `lme_analysis()` omits a baseline row. The
  formula has none, and a grep of `R/lme_analysis.R` for a baseline-row
  step found nothing.
- I did not check whether `lcmm` provides the Lo-Mendell-Rubin test.
- The stored values in Section 1 come from `summary.rds`. I did not
  recompute them from replicate-level data.
- Journal fit for the *Biometrical Journal* was not checked against
  current author instructions.
