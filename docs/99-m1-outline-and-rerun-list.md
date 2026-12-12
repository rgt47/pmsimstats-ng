# M1 outline and rerun list: power for the treatment main effect
*2026-12-12 06:52 PST*

**Author.** pmsimstats team

**Purpose.** This document outlines manuscript M1 of `docs/97` and lists
the reruns that must finish before its text can be written. M1 merges
paper 04 (closed-form power for a randomized multi-crossover) and paper
05 (sweeps of the Hybrid design against a parallel group). It uses the
base specification of `analysis/report/BASE-SPEC.md`. Nothing here has
been run.

## Evidence

| Label | Meaning |
|-----------|--------------------------------------------------------|
| inspected | I read the passage in the manuscript or script listing |
| agent | reported by a review agent for `docs/97`, not rechecked |
| proposed | a design choice made here, not yet agreed |

Table: Evidence labels

For this outline I read the Introduction, Methods, Discussion and
Conclusions of papers 04 and 05, the Limitations and Reproducibility of
both, the deviations table of paper 04, the abstract of paper 05 and
the driver directory listings. I did not read the Results sections, the
stored data or the bodies of the drivers. Numbers below come from the
Discussion and Conclusions text of the papers and are not recomputed.

## 1. The question and the claim

**Question.** How does the power of the treatment main effect compare
between an aggregated N-of-1 design and a parallel-group trial on one
estimand, and how do carryover, heterogeneity and serial correlation
change the answer?

**What the papers say (inspected).**

- Paper 04 derives closed-form power for a randomized 4 + 4
  multi-crossover with eight weekly periods and five carryover rules, at
  N = 35. Simulation agreed with the closed form within the stated MCSE
  at an effect of -1. Type I error stayed in a stated band. Most of the
  one-visit parallel-group gap is the number of observations per
  participant. An eight-visit comparator removes most of it, and the
  multi-crossover keeps some advantage.
- Paper 05 simulates the Hybrid and a blinded parallel group on a
  matched estimand across nine sweeps. At N = 35 the Hybrid had 0.020
  less power than the parallel group (MCSE 0.009, pooled over eight
  sweeps). Carryover cut Hybrid power from 0.840 to 0.362 between
  half-lives of 0 and 14 days. Heterogeneity cut parallel-group power
  from 0.810 to 0.412 as tau rose from 0 to 1.

**The tension between the two papers (inspected).** Paper 04 reports an
N-of-1 advantage. Paper 05 reports a small parallel-group advantage for
the Hybrid. The comparators differ. Paper 04 is a randomized
multi-crossover with a linear DGP and no placebo response. Paper 05 is
the Hybrid with open-label visits and expectancy. M1 must say that the
sign flips with the design and the DGP. It cannot say that aggregated
N-of-1 designs have more power in general.

**The gap M1 must close.** Both papers run on departures from the base
specification (Section 2). Paper 05 states that its sweeps are not yet
rerun with a corrected engine. M1 cannot report paper 05's power values
as results of the refined process until the rerun is done.

## 2. Reconciliation with BASE-SPEC

BASE-SPEC lists the departures of papers 04 and 05 (inspected, Section
3 of BASE-SPEC). The table adds what I found in the two manuscripts.

| Item | Base | Paper 04 | Paper 05 |
|----------------|-------------------|------------------------|--------------------------|
| Response model | Gompertz BR, TV, PB | linear, no components | Gompertz, matched estimand |
| Parameter set | published | assumed (mu 8, SDs 1.5, 2.3) | unit-scale set of the paper |
| Serial correlation | rho 0.7 | 0.3 per week | 0.3 per week (S8 varies it) |
| Cross terms | c_1 0.2 | none | 0.1 and 0.05 |
| Carryover | anchored | decays from last on-drug mean, anchored | compounded |
| Time unit | weeks | weeks | days (3-day baseline) |
| Design | Hybrid, CO, OL, OL+BDC | randomized 4 + 4 | Hybrid, RCT, RCT-OL, Compact2 |
| Inference | CR2, Satterthwaite | containment df and CR2 | containment df, no CR2 |
| Non-PD | stop | not applicable | dropped, not repaired |
| Baseline row | A4b | no row | no row, no baseline-to-follow-up term |

Table: Departures of papers 04 and 05 from the base

Paper 04 already anchors carryover and uses the 0.2 week analysis
half-life. Its DGP is linear by design. It departs from the base in the
response model, the parameter values and rho. Paper 05 departs in the
engine itself. M1 can keep paper 04's closed form and restate it on the
base DGP only if the closed form extends to graded coupling and
separable AR(1). I did not check that it does (proposed question, Section
4).

## 3. Proposed outline

Target length is about 9,000 words (proposed). Source sections are in
parentheses.

| Section | Content | Source | Words |
|---------|--------------------------------|-------------------------|-------|
| 1 | Introduction: matched estimand, prior comparisons, what is open | 04 Intro, 05 Intro | 800 |
| 2 | Setting: base DGP, ladder, estimand definition, Table of departures | cite 01, 02, BASE-SPEC | 600 |
| 3 | Closed-form power: variance components, carryover rules, Senn form | 04 Methods and Results | 1,400 |
| 4 | Simulation design: ADEMP, designs, comparators, sweeps | 04, 05 Methods | 1,200 |
| 5 | Validation: closed form against simulation, null calibration, kappa | 04, 05 Results | 1,200 |
| 6 | Power of the Hybrid and the parallel group: effect size, sample size, carryover, decay form | 05 S1, S2, S3, S7 | 1,300 |
| 7 | Heterogeneity, serial correlation and biomarker encoding | 05 S4, S8, S10 | 900 |
| 8 | Discussion: why the sign flips between designs, limits | 04, 05 Discussion | 1,000 |
| 9 | Conclusions | both | 300 |

Table: Proposed outline of M1

**Cuts (proposed).**

- Paper 05's alternating design and crossover appear only as null
  calibration. M1 drops their Type I error discussion to one paragraph
  and a pointer to M4 (engine and mean-model sensitivity). The mean-model
  finding is that a missing baseline-to-follow-up term inflates their
  error, and the rerun with the row removes the problem for the Hybrid
  as well.
- S5 (within-participant variability) and S11 (misspecification
  factorial) are shortened to one table each, or moved to a supplement.
- The version 1 protocol history of paper 04 is cut. One sentence cites
  the working protocol.
- The glossaries of both papers merge into one.
- Paper 04's closed form for the oracle rule XO is kept as a bound and
  not developed.

**Where M1 stands against the other manuscripts (proposed).** The
interaction is out of scope. M3 handles prognostic biomarkers, and M2
handles interaction calibration. M1 reports the biomarker encoding only
in S10, for the main effect.

## 4. Decisions needed before the reruns

1. **DGP for the closed form.** Keep paper 04's linear DGP as a
   teaching case and restate the simulation on the base DGP, or restate
   everything on the base DGP. The first keeps the closed form exact. The
   second needs a closed form for graded coupling and separable AR(1),
   which I did not check exists. Proposed: both, with the linear DGP in
   one section.
2. **Designs.** The randomized multi-crossover of paper 04 is not one of
   the four project designs. Options: keep it as a comparator, or replace
   it by CO. Proposed: keep it, labeled as a non-Hybrid design, because
   it carries the main closed-form result.
3. **Analysis ladder for the main effect.** BASE-SPEC defines the
   interaction ladder A0b to A4b and A5, A5b. Main-effect analyses carry
   an M- prefix (`docs/58`). M1 needs a short label table for the five
   rules ALL, XS, DBC, DBCL, XO and the Hybrid's `lme` model. Proposed:
   M-ALL, M-XS, M-DBC, M-DBCL, M-XO. The mapping of DBC to the half-life
   chosen by AIC (as in `docs/58`) is not settled.
4. **Baseline row.** The Hybrid analysis in paper 05 has no
   baseline-to-follow-up term. The rerun must add the row or visit as a
   factor. Proposed: fit both and report the difference as a result.
5. **Inference.** Paper 05 uses containment df. The base uses CR2 with
   Satterthwaite df. Proposed: CR2 throughout, with containment df in
   one table to show the change.
6. **Sample sizes.** Paper 04 uses N = 35 only. Paper 05 uses a grid in
   S7. Proposed: 35, 70 and 140, as in M2.
7. **Heterogeneity scaling.** Paper 05 scales tau by each design's
   asymptote, so a given tau is a different amount of heterogeneity in
   each design. Proposed: define tau on the scale of the matched
   estimand in the rerun.

## 5. Rerun list

Costs are not estimated. Paper 05's sweeps have their own driver set in
`analysis/scripts/nof1-design-sensitivity/` and a `run-all-host.sh`.
Paper 04 has `production-run.R`, `pilot-core.R` and `check-pilot.R` in
`analysis/scripts/treatment-main-effect/`. The numbering below is
proposed.

| Id | Rerun | Why | Gates |
|-----|--------------------------------------------------|-------------------------------|-------|
| R1 | Port the engine DGP to the refined process: rho 0.7, c_1 0.2, anchored carryover, weeks, stop on non-PD | paper 05 departs from the base in the engine | M1 |
| R2 | Add the baseline row or visit as a factor to the Hybrid and diagnostic-design analyses | the engine analysis has no baseline-to-follow-up term | R3 to R8 |
| R3 | Rerun S1, S2, S3, S7 on the refined DGP with CR2 | headline power results | M1 |
| R4 | Add the data-generating half-life as an analysis option across S2 | paper 05 states the share of loss recovered is not estimated | M1 |
| R5 | Rerun S4 with a random slope for the drug indicator or CR2, with tau on the estimand scale | kappa 0.815 and coverage 0.888 under heterogeneity | M1 |
| R6 | Rerun S8 and S10 on the refined DGP | serial correlation and encoding | M1 |
| R7 | Restate paper 04's closed form on the base DGP, or check that it extends, and validate by simulation | the closed-form claim | M1 |
| R8 | Null calibration for every arm on the refined DGP, 5,000 replicates, with MCSE | Hybrid Type I error 0.057 (MCSE 0.003) in the old run | M1 |
| R9 | Reconcile paper 04 and paper 05 on one table: same estimand, N, carryover rule and design set | the sign of the design difference | M1 |
| R10 | Rerun paper 04's production run with the base parameter set as a second cell grid | parameter dependence | M1 |
| R11 | Store engine version, commit and package versions in every artifact | provenance | all |
| R12 | Check `check-pilot.R` and `00-smoke-test.R` still pass after the changes | regression | R1 to R3 |

Table: Reruns for M1

R1 and R2 gate everything in paper 05's Results. R7 is independent and
can run first because it needs no simulation host.

## 6. Order of work

1. Settle decisions 1 to 7 of Section 4.
2. Open the bodies of `00-common.R`, `00-designs.R` and `01-effect-size.R`
   to find how the engine DGP is built, and check whether `nof1power`
   accepts rho, cross terms, carryover rule and a baseline row as
   arguments.
3. Run R7, then R1 and R2 with the smoke test.
4. Run R3 to R6 and R8 on the simulation host.
5. Run R9 and R10.
6. Draft M1 from the stored text, replacing each number by its rerun
   value. Insert a marker `[RERUN Rn]` wherever a number is not yet
   available.
7. Run R11 and R12, then render through `tools/render.sh`.

## 7. Risks (proposed)

- The sign of the design difference may change on the refined DGP. Paper
  05's 0.020 deficit is small against its MCSE of 0.009, and compounded
  carryover lowers Hybrid power more than anchored carryover would.
- A closed form on graded coupling may not exist in a usable form.
- `nof1power` is a vendored package with its own DGP. Porting it to the
  refined process may be larger than a parameter change.
- Paper 04 and paper 05 differ in comparator, so a merged claim may be
  weaker than either paper's own conclusion.

## 8. What was not checked

- I did not read the Results sections of papers 04 or 05.
- I did not open any driver body, the `nof1power` source or any stored
  data file.
- I did not check that paper 04's closed form extends to the base DGP.
- I did not check whether `nof1power` accepts the base parameters or a
  baseline row.
- The power values in Section 1 are quoted from the Discussion and
  Conclusions of the papers and were not recomputed.
- I did not check the literature claims in the two papers' introductions
  or the fit of Trials to the merged paper.
- Run times and host availability are unknown.
