# M3 outline and rerun list: prognostic biomarkers and omitted components
*2026-12-12 06:48 PST*

**Author.** pmsimstats team

**Purpose.** This document outlines manuscript M3 of `docs/97` and lists
the reruns and reconciliations that must finish before its text can be
written. M3 merges paper 15 and paper 06, takes the feasibility bound from
Appendix C of paper 13, and takes the F-family bootstrap that `docs/98`
moved out of M2. It follows the format of `docs/98` and the base
specification of `analysis/report/BASE-SPEC.md`. Nothing here has been run.

## Evidence

| Label | Meaning |
|-----------|--------------------------------------------------------|
| inspected | I read the passage or script listing |
| agent | reported by a review agent for `docs/97`, not rechecked |
| proposed | a design choice made here, not yet agreed |

Table: Evidence labels

For this outline I read the abstract, stored-runs table, Limitations and
Conclusions of paper 15, the abstract, parameter-set section, 'not run'
list, Discussion and Reproducibility of paper 06, the Appendix C headings
and C.4 to C.5 of paper 13, and the F-family section of paper 17. I read
the head comments of drivers 05, 28, 31, 32 and 36 and listed the data
folders. I did not read the Results sections of paper 15 or paper 06 in
full, and I recomputed no number.

## 1. The question and the claim

**Question.** When a biomarker is also prognostic, which analysis keeps the
size of the interaction test and the meaning of the interaction estimate,
and what does each remedy cost in power?

**Claim the stored evidence supports so far (inspected, paper 15 and paper
06).**

- A constant prognostic shift is absorbed by the biomarker main effect and
  cannot move the interaction estimate.
- A biomarker correlated with the placebo-response component displaces the
  one-component slope with the sign the omitted-variable identity predicts,
  in every contaminated cell of paper 06. The simulated size was a
  design-dependent multiple of the prediction.
- Under the published set at N = 280, G9 and A4 reject a true null above the
  band under a placebo-response correlation of 0.45. The analyses with
  expectancy terms (A5, F1) do not.
- A biomarker that predicts the natural-history trend biases every analysis
  without a baseline row. The bias does not shrink with N. A baseline row
  reverses its sign, and A5b with no time term removes it at three trend
  sizes, with a residual bias at a half-life of 1 week.
- The power loss once attributed to a prognostic correlation of 0.6 came
  from silently repaired matrices.
- The F-family bootstrap (F1A0B) restores size at a true half-life of 2
  weeks and costs 0.05 to 0.09 of power at two cells (inspected, paper 17,
  200 trials per cell).

**The gaps M3 must close.**

1. Paper 06 used a fixture parameter set that `docs/70` judges to have no
   scientific basis (inspected). Its sizes are not comparable with paper
   15's. Published-set reruns of its studies exist on disk and the paper
   does not read them (inspected). Section 3 below proposes how to
   reconcile this.
2. Paper 15 states that A4b and A5b were not run under the
   placebo-response pathway at N = 280, and that the second stress test,
   which has the row, ran at N = 70 only (inspected, paper 15 Limitations).
3. The F-family comparison has about 500 trials per cell, and the full
   bootstrap has 200. The paired power differences were not tested
   (inspected, paper 17).

## 2. Proposed outline

Target length is about 11,000 words (proposed). Source sections are in
parentheses. Target journal is *Pharmaceutical Statistics*.

| Section | Content | Source | Words |
|---------|--------------------------------|-------------------------|-------|
| 1 | Introduction: three components, predictive versus prognostic, what is known | 06 Intro, 15 Intro | 900 |
| 2 | Setting: base DGP, ladder with A5 and A5b, prognostic pathways, estimand | cite 01, 02, BASE-SPEC, 15 Methods | 700 |
| 3 | The omitted-variable identity and the feasibility bound | 06 Model, Identity; 13 App. C; docs/65 | 1,500 |
| 4 | Feasible prognostic correlations: joint bounds, the repair artifact | 15 Feasibility, Artifact | 1,000 |
| 5 | Correlation pathways: placebo, natural-history, baseline level; size and bias with N | 15 Stress, Grid, Large N | 1,800 |
| 6 | The trend pathway and the baseline row | 15 Trend, bmt, Baseline row | 1,600 |
| 7 | Expectancy terms: what they remove, what they cost in power and when no confound exists | 15 gvf, Expectancy; 06 Study 1, Study 4 | 1,300 |
| 8 | Data-chosen half-life under a confound: the F-family and bootstrap calibration | 17 Sec. 5.1 | 900 |
| 9 | Discussion and limits | 15, 06 | 900 |
| 10 | Conclusions (numbered) | all | 400 |

Table: Proposed outline

**What is cut (proposed).**

- Paper 15's second stress test (ten analyses, three runs, post hoc fits)
  shrinks to one table. Its run history belongs in an appendix or a
  supplement. The paper has more than 20,000 words and most of its run
  provenance is not needed in a journal text.
- Paper 06's identifiability map and the nonlinear component-matched fit.
  The paper's own 'not run' list says the fit is a stub with no output.
- Paper 06's Study 3 and the June contamination run. Study 3 has no
  published-set rerun and the contamination run is superseded.
- Paper 06's long discussion of predictive-biomarker validation shrinks to
  one paragraph. The pharmacometric precedents stay as citations.
- Paper 13 Appendix C keeps the Schur-complement result, the compound-
  symmetry closed form, and the table of bounds from C.4. The remaining
  proofs go to a supplement.
- The pairs F1A and F1A0B are reduced to the two settings where the
  half-life is chosen under a confound (Section 8). Paper 17's 20-cell table
  does not enter M3 whole.

**Order of argument.** Section 3 states what the identity predicts and what
the geometry allows. Section 4 says which cells are feasible. Sections 5
and 6 test the predictions on the published set. Section 7 asks what the
remedy costs. Section 8 asks whether a data-chosen half-life changes the
answer.

## 3. Decisions needed before the reruns

1. **Reconciling paper 06's parameter set.** Proposed: report paper 06's
   studies from the published-set reruns that already exist (Studies 1, 2
   and 4 and the feasibility bounds), and drop the fixture runs from the
   text. The size ratios to the identity's prediction must then be recomputed
   from the published SDs (published sigma_PB is 10, against 2 in the fixture,
   so ratios may change). Option: keep the fixture runs as a short
   sensitivity table. Not proposed, because `docs/70` judges the set
   unfounded.
2. **Which design carries the identity result.** Paper 06 used the
   eight-visit, sixteen-visit and balanced-placebo designs. Paper 15 used
   Hybrid and OL+BDC. Proposed: Hybrid and OL+BDC as in the base DGP, with
   the balanced-placebo design kept as the one design that separates
   exposure from belief (paper 06 Study 4). CO is excluded. Its constant
   expectancy makes the expectancy terms unidentifiable (inspected, driver
   05 comments, `docs/64`).
3. **Analyses reported.** Proposed: A4b as the reference, A5 and A5b as the
   remedies, F1 and F1A0B as off-ladder comparators, G9 as the historical
   selection analysis. Paper 15 shows A4 without the row in several cells.
   The text must label which have the row.
4. **Scope of the F-family.** Proposed: Section 8 reports the half-life
   selection and its bootstrap only at the cells where a confound or a long
   half-life is present, with the full bootstrap at 1,000 trials. Option:
   drop the F-family and cite paper 17 only if M2 absorbs it.
5. **Encoding.** Paper 15 and paper 06 use covariance moderation. The
   `docs/98` decision asks M2 for both encodings. Proposed: M3 uses the
   covariance encoding only. The mean-moderation encoding changes the
   meaning of 'prognostic correlation' and is not tested here.
6. **Sample sizes.** Paper 15 used 70 and 280. Paper 06 used 35 to 300.
   Proposed: 35, 70, 140 and 280 for the placebo-response pathway only,
   and 70 elsewhere.

## 4. Rerun list

Costs are not estimated. The simulation host gives each job 8 cores and
runs one job at a time (inspected, `CLAUDE.md`). Every rerun uses paired
seeds, one container, the base DGP and `stopOnNonPD = TRUE`, and records the
git commit and package versions in its output.

| ID | Rerun or task | Closes | Gate | Existing driver |
|----|--------------------------------------------|-----------------|------|----------------|
| P1 | Read the published-set reruns of paper 06 (`study-a-alt1000-null5000-published`, `study-2-feasible-published`, `study-b-balanced-published`, `feasibility-bounds-published`); recompute size ratios, null rejection rates and bias from them | paper 06 numbers rest on the fixture set | blocks Sec. 3, 7 | none needed (read only) |
| P2 | Check that the published-set reruns used the same code, cells and seeds as the fixture runs, and apply `--params published` to Study 3 only if Section 7 needs it | stored differences unattributed | Sec. 3 | `run-study-2-feasible.R` (has `--params`) |
| P3 | A4b and A5b under the placebo-response pathway at N = 70, 140, 280 (null and alternative), Hybrid | paper 15 limit: no row at N = 280 | blocks Sec. 5 | `32-run-g9-gap-fill.R` block C, `59-run-a5-baseline.R` |
| P4 | A5 and A5b under the trend pathway at OL+BDC and a second half-life, with 5,000 null replicates | trend cells have 1,000 replicates and one null cell at the larger N | Sec. 6 | `36-run-referee-variants.R` blocks T and N |
| P5 | Joint feasibility bounds for all four couplings at the Hybrid and OL+BDC designs, reproduced from the closed form and checked against the grid search | App. C bounds came from a reimplemented builder | blocks Sec. 3, 4 | `31-prognostic-coupling-ceiling.R`, `05-feasibility-bounds.R` |
| P6 | Bound under the production `buildSigma` in place of the reimplemented builder | App. C provenance note | Sec. 3 | `check-crossover-binding-path.R` (compendium-mathematics) |
| P7 | Second stress test at N = 140 and 280 with the baseline row | ran at N = 70 only | Sec. 5 | `quick-sim/.../11-strawman-stress-test.R` |
| P8 | F1A0B with the full bootstrap, 1,000 trials, at Hybrid null, Hybrid c_bm = 0.25, and true half-life 2 weeks, null and alternative; paired differences with their standard errors | paired power loss not tested | blocks Sec. 8 | `05-f1a0b-evaluation.R` |
| P9 | A4b and A5b with a noisy baseline row in the placebo-response and trend cells | the row has no visit-level noise in the DGP | Sec. 6 | `61-run-a5-noise.R` |
| P10 | Random-slope variants under the published set with the row, no repair | stored cells are historical and repaired | Sec. 7 | `29-run-g9-random-effects.R` |
| P11 | Placebo-response contrast under the published SDs | stated as not recomputed | Sec. 5 | `32-run-g9-gap-fill.R` |
| P12 | Rerun the stored cells in the container with commit and package versions recorded | files carry no commit | all | `simrun` |

Table: Rerun list. The driver names come from directory listings and head
comments, which I read. I did not read driver bodies, so whether each driver
accepts the cells above is unknown.

**Dependencies.** P1 and P5 come first and need no new simulation for P1.
P3 and P9 decide how the baseline row is described in Sections 5 and 6.
P8 gates Section 8, which can be dropped (decision 4). P12 is a property of
every run.

**Risks (inferred).**

1. Folder names under `analysis/data/carryover-sensitivity/published/`
   (`a5-baseline`, `a5-noise`, `a5-variants`) use the old A5 label for the
   baseline-row analysis, which is A4b under `BASE-SPEC.md`. Paper 15
   already uses A5 for the expectancy analysis. Text and file names must be
   mapped, or readers will confuse A5 and A4b.
2. If P1 shows paper 06's size ratios change under sigma_PB = 10, the claim
   that the identity predicts the size 'by design' needs to be restated.
3. Paper 15's stored runs differ in code between the original, second and
   third runs of the stress test (carryover rule, allocation). Only the
   third run is reported, and the earlier two should not enter M3.
4. Paper 15's trend shifts are unpaired across cells. A comparison between
   A5 and A5b across cells then carries extra noise.
5. If the F-family section is retained, M3 combines two kinds of claim,
   confounding and half-life selection, and may read as two papers.

## 5. Order of work

1. Settle the six decisions of Section 3.
2. Do P1 and P5. Both are reading or analytic work and settle the numbers
   of Sections 3 and 4.
3. Run P3 and P9, then P4 and P7.
4. Run P8 only if the F-family section stays.
5. Run P10 and P11 as cleanup, then P12 for every file that enters the text.
6. Write Sections 3 to 7, then 1, 2, 8 to 10, and render through
   `tools/render.sh`.

## 6. What was not checked

- I did not read the Results sections of papers 15 and 06 in full, so every
  number in Section 1 comes from the abstracts and Conclusions.
- I did not open any driver body.
- I did not confirm that the published-set reruns of paper 06 are complete
  or what code produced them. They are named in paper 06 and present as
  folders (inspected, directory listing).
- I did not check whether the feasibility bounds of paper 13 C.4 agree with
  `docs/65` and driver 31.
- Journal fit for *Pharmaceutical Statistics* was not checked against
  current author instructions.
- I recomputed no number.
