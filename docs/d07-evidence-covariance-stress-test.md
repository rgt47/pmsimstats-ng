# D7. Evidence: covariance study and stress test
*2026-12-12 07:35 PST*

Author: pmsimstats team

Status: revised draft. It has passed a referee pass, a correction pass and a
cross-document audit. Written from `docs/43`, `docs/45`, `docs/46`, `docs/47`, `docs/36` Section 6 and `series/ch13`
as read on 2026-12-12. The names of the F-family analyses come from `docs/57`. For
the 0.2-week rerun of Section 3.7 we recomputed every summary from the stored
replicates, and Section 6 lists the scripts. Decisions 4, 5, 7 and 10 of `docs/96`
remain open here. Mathematical derivations are cited to the mathematics
compendium (CM) and are not repeated.

## 1. Purpose, prerequisites and evidence regime

This document holds the simulation evidence on which analysis of the
biomarker-by-drug interaction $\beta_{bm:D}$ to use in the Hybrid
design. It reports three bodies of work. The first is the covariance
study of `docs/45`, which compared 63 analyses in 16 cells. The second is
the stress test of `docs/46` and `docs/47`, which compared 14 analyses in
41 cells. The third is the configuration study of `docs/36` Section 6,
which compared six data-generating configurations. A rerun of the
stress test at a 0.2-week analysis half-life, made on 2026-12-11 and
2026-12-12, is reported beside the stored values.

The theory of each analysis is in D6. The ceilings and closed-form power
are in D4. The selection of the half-life from the data is in D8. This
document does not repeat them. It holds the run tables, the evidence
regime of every number, and the dropout table.

### 1.1 Evidence status

We state first which runs we report, how each was generated, and which
predate the parameter-set remediation of `docs/70` (dated 2026-11-02).
Every table in this document carries one of these regime labels.

| ID | Run | Dates | Carryover | Allocation | Analysis half-life | Replicates |
|---|---|---|---|---|---|---|
| C1 | Covariance study, main pass | 2026-10-04 to 10-06 | recursive | fixed | binary $D_{it}$ | 500 null, 250 alternative, 16 cells |
| C2 | Covariance study, follow-up and exposure passes | 2026-10-05 to 10-06 | recursive | fixed | binary $D_{it}$, or 0.5, 1 and 2 for $D_{bc,it}$ | as C1 |
| C3 | Covariance study, anchored rerun of the main pass | 2026-10-11 | anchored | fixed | binary $D_{it}$ | as C1 |
| C4 | Pre-exposure coding check | 2026-10-06, anchored from 2026-10-09 | anchored | fixed | equal to the true value, 1 | 250 alternative, 4 cells |
| T1 | Stress test, stored run | 2026-10-07 | recursive | fixed | 0.5 | 1,000 null, 500 alternative, 41 cells |
| T2 | Stress test, anchored rerun, jobs 15, 21, 22 | 2026-10-11 and 10-15 | anchored | randomized | 0.5 | as T1 |
| T3 | Stress test, fresh trials, job 37 | 2026-10-15 | anchored | randomized | 0.5 | 1,500 per cell, 41 cells, 8 analyses |
| T4 | Stress test, anchored with fixed allocation, named the third reported run in report 15 | date not recorded | anchored | fixed | 0.5 | as T1 |
| T5 | Stress test, 0.2-week rerun | 2026-12-11 to 12-12 | anchored | randomized | 0.2 | as T1, same trials as T2 |
| H1 | Configuration study, power | 2026-10 | anchored | published | binary $D_{it}$ | 500 per cell, 360 cells |

Table: Evidence regimes of the runs reported in this document

The ids C1 to C4, T1 to T5 and H1 are the master ids of D10 Section 3.4. D10 lists H1 there as QS1. Other drafts use local ids for the same runs. D9 calls T1 'T5', and D6, D8 and D5 use ids R1 to R7. D10 Section 3.4 maps each local id to a master id. When D10 and a local id disagree, D10 governs.

The ids C1 and C2 also name two stress-test analyses, which are S with residual variances by phase under CR2 and under model-based inference. In this table, in Section 3.2 and in the Reproduce table of Section 6 they are regimes. In Sections 3.3 to 3.8 and in open item 15 they are analyses. The text says which meaning applies wherever both could be read.

Decision 4 of `docs/96` is open. It asks whether the interaction acts at full strength from the first on-drug visit (Rule 1) or in proportion to the drug response (Rule 2), as D1 Section 3.9.2 states. The stress-test runs T1 to T5 use the graded coupling of configuration C, which is Rule 1 (inferred from the definition in `CLAUDE.md`). Their values hold under Rule 1. We report none of them under Rule 2, and we do not say which rule the refined process should use.

This document departs from the skeleton of `docs/96` Section 4.3 in three ways. Section 3 is titled 'Evidence' and not 'Main text'. The open items follow Section 7 as an unnumbered section. The appendix holds a local number trace, and the master trace is D10 Section 3.1.

Four statements qualify this table.

1. All ten runs take their response means and standard deviations from
   the published parameter set. The set is the `04-power-simulation.R`
   construct (inspected, `docs/70` Section 4, `docs/45` Section 3, and
   the header of `10-dbc-preexposure-check.R`). `docs/70` lists the
   stress-test and power-simulation drivers under 'Published' with the
   action 'None'.
2. All ten runs therefore predate the remediation, and none needs to be
   repeated for it. The remediation concerned the `simcore2026` and
   unit-test sets, which these runs did not use. T5 was run after the
   remediation date and uses the same published set.
3. The runs differ in carryover form, allocation and analysis half-life.
   The covariance study and the stored stress test (C1, C2, T1) used the
   recursive carryover of the published code and the fixed 18/18/17/17
   allocation. D2 explains why the recursion counts elapsed time twice.
   The anchored runs (C3, T2 to T5) use the refined-process carryover.
   Only the stress-test runs T2, T3 and T5 also randomize the allocation.
4. T4 is a file set, `summary-full-anchored-fixed-ha0.5.csv` and its
   siblings. `analysis/report/archive/15-prognostic-biomarker/report.Rmd` names
   it the third reported run, gives its command and uses its files. The
   date of the run is not recorded. No numbered document in `docs/`
   reports it, and we quote only the values of Section 3.6.3.

Two decisions of `docs/96` Section 7 bear on how we present these runs.
Decision 6 is settled. It states that the stored 0.5-week runs are not
carried into D7 as results. We therefore show them as comparison columns
with their regime label. Decision 5 is open. It asks whether D7 reports
stored, anchored or remediated runs, or reruns what is missing. We do
not choose among them. Every stress-test table shows the stored run, the
anchored rerun and the 0.2-week rerun side by side.

The 0.2-week rerun T5 differs from T2 in the analysis half-life only.
The driver uses the grid $\{0, 0.25, 0.5, 1, 2\}$ for the AIC-selecting
analyses. The policy grid of `CLAUDE.md` is $\{0, 0.2, 0.5, 1, 2\}$. T5
is therefore not a run at the policy grid. Section 3.7 gives the
consequence for each analysis.

### 1.2 Evidence labels

We use six labels. 'Verified (docs/N)' means the cited document ran the
computation and stored the output. We read the document and did not
rerun it. 'Reproduced 2026-12-12' means we recomputed the value from
stored replicates or by closed-form arithmetic for this document, with
the script named in Section 6. 'Inspected' means we read code or a
stored file. 'Derived' means the value follows from an equation. 'Inferred'
means the statement is consistent with the evidence but was not tested.
'Unverified' means we did not test it.

Monte Carlo standard errors (MCSE) follow from the replicate count. A
rejection rate near 0.05 has MCSE 0.0069 with 1,000 replicates, 0.0097
with 500 and 0.0021 with 11,000. A power near 0.5 has MCSE 0.0224 with
500 replicates and 0.0316 with 250 (reproduced, `d07-annex.R`).

### 1.3 Roadmap

We begin with a summary for a clinician in Section 2. Section 3.1 sets
the one size and power criterion that governs every table. Sections 3.2
and 3.3 report the covariance study and the catalog of approaches that
motivated it. Section 3.4 states the protocol of record for the stress
test. Sections 3.5 to 3.7 report the stored run, the anchored rerun and
the 0.2-week rerun. Section 3.8 gives the dropout table. Section 3.9
reports the configuration study. Section 3.10 gives the names of the
F-family analyses. Limitations, the annex, the reproduction commands and
the closing points follow.

## 2. Summary for a clinician

A Hybrid trial of prazosin asks whether blood pressure predicts who
benefits from the drug. The answer is the biomarker-by-drug interaction.
A statistical test of it is useful only if it rejects a true null in
about 5% of trials. We screened analyses on that rate first and compared
power only among those that passed.

We report five findings. Each is a simulation result under the published
parameters, with the Hybrid design and 70 participants unless stated.

1. The analysis of the published code rejects a true null too often.
   Under serial correlation in the crossover design it rejects 0.15 to
   0.16 of 500 null trials in each of two cells (verified, `docs/45`
   Section 4). In the stress test it rejects 0.0686 of 11,000 null trials
   pooled, with MCSE 0.0024 (reproduced).
2. A prognostic biomarker is the strongest stress. The biomarker is
   prognostic when it predicts the symptom course without the drug.
   Analyses that give the baseline visit and the later visits one shared
   biomarker slope reject 0.102 to 0.515 of 1,000 null trials in their
   worst prognostic cell. The MCSE is at most 0.016 (reproduced,
   0.2-week rerun, Section 3.7).
3. Two groups of analyses stay within the cap of 0.075 in every
   prognostic cell. One adds an expectancy term, as analysis F1 does. The
   other frees the biomarker slope at baseline, as analysis ES does. The
   largest prognostic null rate among the unflagged analyses is 0.063 in
   the stored run and 0.065 in the 0.2-week rerun. In the anchored rerun
   ES reaches 0.073 in the growing natural-course cell. Six analyses are
   unflagged in the screens, namely ES, EA, F1, F1A, G1 and G2.
   The protocol lists five, because F1A had already failed the size
   screen.
4. The protection lowers power. Averaged over 20 alternative cells, the
   size-adjusted power of F1 is 0.875 times that of the reference analysis S
   in T5, the 0.2-week rerun. The ratio is 0.877 in T2, the anchored rerun,
   and 0.831 in T1, the stored run (reproduced). The deficit is therefore
   12.5% in T5, 12.3% in T2 and 16.9% in T1. The single value of 29% in T1 is
   one cell of 500 trials.
5. Dropout lowers power. With 20% dropout completely at random, the raw
   power of F1 is 0.352 in the anchored rerun, against 0.424 with none.
   With 20% dropout at random given the last observed score it is 0.319.
   The MCSE of each value is 0.021 to 0.022 (verified, `series/ch13`).
   The decision files give 0.318 for the last value. They count one
   failed fit as a non-rejection, and the summary file excludes it.

All of these results are exploratory. The criteria and the set of
analyses were revised after results were seen. The selection of F1 is a
recommendation for confirmation in an independent study.

## 3. Evidence

### 3.1 One size and power criterion

The covariance study and the stress test were written with two
criteria that differ in detail. We adopt one for the whole document. We
state it here, with the changes it makes to the earlier readings.

**Size.** Size is the rejection rate of the interaction test when
$\beta_{bm:D} = 0$, at nominal level $\alpha = 0.05$. An analysis is
*nominal* when two conditions hold. The pooled rejection rate over the
non-prognostic null cells lies within 2 MCSE of 0.05. No single null
cell exceeds 0.075. An analysis that fails either condition fails the
criterion. There is no intermediate class. This is the criterion of
`docs/46` Section 3.

The covariance study of `docs/45` defined a class 'slightly liberal'
after its results were in. `docs/46` Section 8 removes it. We follow
`docs/46`. The bands then depend on the number of null replicates.

| Study | Null cells pooled | Replicates | Pooled MCSE of 0.05 | Band for nominal | Cell cap |
|---|---|---|---|---|---|
| Covariance study | 8 | 4,000 | 0.0034 | 0.0431 to 0.0569 | 0.075 |
| Stress test | 11 non-prognostic | 11,000 | 0.0021 | 0.0458 to 0.0542 | 0.075 |
| Stress test, one cell | 1 | 1,000 | 0.0069 | 0.0362 to 0.0638 | 0.075 |

Table: Size bands by study (reproduced, `d07-annex.R`)

The cap of 0.075 is 2.6 MCSE above 0.05 for a cell of 500 replicates and
3.6 MCSE above it for a cell of 1,000. It was set above the single-cell
band because many cells and analyses are compared (`docs/45` Section 2).
The covariance study ranges over 63 analyses and 8 null cells, so a few
single cells above 0.069 are expected by chance.

**Robust.** An analysis is *robust* when it is nominal in each
prognostic null cell, judged cell by cell against the cap of 0.075. A
failure in one prognostic cell *flags* the analysis. A flagged analysis
is not discarded. The protocol recommends it only together with a remedy
that is nominal in that cell (`docs/46` Section 7).

**Power.** Power is *size-adjusted*. Each analysis rejects at the 5%
quantile of its own p-values in the matching null cell. The matching
null cell is the null twin for stress cells and the zero point of the
same curve for curve cells. Size adjustment compares analyses at a
common realized size. It adds uncertainty, because the quantile is
estimated from 1,000 null replicates in the stress test and 500 in the
covariance study. `docs/45` Section 5 puts the added uncertainty at
about 0.02 in the covariance study. We therefore do not read differences
below 0.05 there as real.

**Shortfall.** In an alternative cell, the *shortfall* of an analysis is
the gap between its size-adjusted power and that of the best analysis in
that cell. The best analysis is taken over all survivors of the size and
sensitivity screens, flagged survivors included. The *maximin shortfall*
of an analysis is its largest shortfall over a set of cells. Selecting
the analysis with the smallest such value is a minimax-regret rule. The
decision outputs keep the name 'maximin'. Two sets of cells are used.
The non-prognostic set has 22 alternative cells. The set of all cells
adds the four prognostic alternatives and has 26 cells. A shortfall
depends on which analyses survive, because survivors define the best
power in each cell. Comparisons of shortfalls across regimes are
therefore partly comparisons of survivor sets.

**Paired comparison.** All analyses in a cell are fitted to the same
trials. McNemar's exact test on the paired size-adjusted rejections
compares two analyses within a cell. CM gives the definitions of
size-adjusted power and of the McNemar rule (CM, section 'Size, power
screens and the selection criteria of the stress test').

**Selection rule of the protocol of record.** The rule of `docs/46`
Section 7, as amended, has five steps.

1. Discard every analysis that is not nominal in any non-prognostic null
   cell.
2. Flag every survivor that fails a prognostic null cell.
3. Remove any survivor whose size-adjusted power curve fails the
   monotonicity screen on the positive side of the grid.
4. Among the rest, select the smallest maximin shortfall. Break ties
   within 0.02 by the smaller detectable coupling, and then by fewer
   covariance parameters.
5. Retain the strawman unless a survivor beats its maximin shortfall by
   more than 0.05 with a significant McNemar difference in at least half
   of the alternative cells.

Amendment 1 of `docs/46` dropped the symmetry screen. Power is exactly
symmetric in the sign of $c_{bm}$ by construction. Its 9 failures in 22
tests were Monte Carlo error, which a fresh-seed rerun confirmed
(verified, `docs/46` Amendment 1).

### 3.2 The covariance study

#### 3.2.1 Design

The covariance study fitted 63 analyses to the same simulated Hybrid and
crossover trials. Its aim was to find which working covariance and which
small-sample correction hold the nominal size (`docs/45` Section 1).

There were two data constructs. The first is the published
compound-symmetry construct with $\rho_{cs} = 0.8$ and $c_{bm} = 0.25$.
The second is configuration C of `docs/36`, a separable AR(1) correlation
with $\rho = 0.7$ and $c_{bm} = 0.45$. Both use graded coupling. Both
kept the published recursive carryover and the fixed published
allocation of 18/18/17/17 in Hybrid and 35/35 in CO. The study is
therefore the covariance construct of the refined process and not the
refined process in full. The sample size was $N = 70$.

The cells crossed the two constructs, the two designs and
$t_{1/2} \in \{0, 1\}$ week. Each has a null twin with $c_{bm} = 0$. That
gives 16 cells. Alternative cells have 250 replicates and null cells have
500 (inspected, `docs/45` Section 3). Three passes were fitted to
identical trials.

| Pass | Analyses | Fits | Failed fits |
|---|---|---|---|
| Main | `cs`, `csh`, `us`, `sp_exp` with Satterthwaite; `us-KR`; `BL+cs`, `BL+us` with Satterthwaite | 120,000 | 0 |
| Follow-up | Kenward-Roger and CR2 versions; `us-KR-sepbm` | 138,000 | 0 |
| Exposure | $D_{bc,it}$ at three assumed half-lives under `us-KR`, `us-CR2`, `RI+CAR1-CR2` | 120,000 | 1 |

Table: Covariance study passes (verified, `docs/45` Section 3)

An analysis name gives its baseline coding, working covariance and
inference. No prefix means baseline is a ninth response row coded off
drug. The prefix `BL+` means baseline is a covariate. The covariances are
compound symmetry `cs`, heterogeneous compound symmetry `csh`,
unstructured `us`, exponential spatial `sp_exp`, and a random intercept
with `corCAR1` residuals `RI+CAR1`. The inference is `Satt` for
Satterthwaite degrees of freedom, `KR` for Kenward-Roger or `CR2` for the
bias-reduced cluster-robust variance. A suffix `-Dbc0.5` replaces the
binary drug state by $D_{bc,it}$ at an assumed half-life of 0.5 week. A
suffix `-sepbm` frees the biomarker main effect at baseline. D6 holds the
label map.

#### 3.2.2 Size

The next table gives the null rejection rate over the eight null cells
with linear time.

| Analysis | Mean | Min | Max, CS | Max, C07 Hybrid | Max, C07 CO | Min $\kappa$ | Shared criterion |
|---|---|---|---|---|---|---|---|
| `cs-Satt` | 0.079 | 0.042 | 0.058 | 0.066 | 0.158 | 0.73 | fails, liberal |
| `cs-KR` | 0.079 | 0.042 | 0.058 | 0.066 | 0.158 | 0.73 | fails, liberal |
| `csh-KR` | 0.073 | 0.040 | 0.058 | 0.048 | 0.154 | 0.75 | fails, liberal |
| `cs-CR2` | 0.051 | 0.042 | 0.064 | 0.044 | 0.060 | 0.95 | nominal |
| `csh-CR2` | 0.054 | 0.048 | 0.064 | 0.054 | 0.056 | 0.93 | nominal |
| `sp_exp-Satt` | 0.042 | 0.028 | 0.062 | 0.048 | 0.034 | 0.95 | fails, conservative |
| `sp_exp-CR2` | 0.048 | 0.040 | 0.064 | 0.050 | 0.044 | 0.92 | nominal |
| `RI+CAR1-CR2` | 0.051 | 0.040 | 0.064 | 0.056 | 0.050 | 0.94 | nominal |
| `us-Satt` | 0.090 | 0.072 | 0.092 | 0.102 | 0.104 | 0.84 | fails, liberal |
| `us-KR` | 0.058 | 0.052 | 0.062 | 0.066 | 0.056 | 0.94 | fails by 0.0006 |
| `us-CR2` | 0.086 | 0.070 | 0.092 | 0.100 | 0.088 | 0.83 | fails, liberal |
| `BL+cs-KR` | 0.077 | 0.038 | 0.052 | 0.070 | 0.158 | 0.73 | fails, liberal |
| `BL+cs-CR2` | 0.048 | 0.036 | 0.052 | 0.050 | 0.054 | 0.97 | nominal |
| `BL+us-Satt` | 0.087 | 0.072 | 0.094 | 0.092 | 0.094 | 0.86 | fails, liberal |
| `BL+us-KR` | 0.059 | 0.050 | 0.068 | 0.060 | 0.066 | 0.96 | fails by 0.0026 |
| `BL+us-CR2` | 0.080 | 0.068 | 0.086 | 0.090 | 0.086 | 0.86 | fails, liberal |

Table: Null size by analysis over 8 null cells of 500 replicates, regime C1 (verified, `docs/45` Section 4.1). The last column applies the shared criterion of Section 3.1.

The published analysis is `cs-Satt`. The mean size is the average over the
eight cells. The visit-factor and spline versions fall in the same
classes with mean sizes within 0.005 of the linear versions (verified,
`docs/45` Section 4.1). The shared criterion places `us-KR` and
`BL+us-KR` just outside the band, by 0.0006 and 0.0026. Both differences
are below the pooled MCSE of 0.0034. `docs/45` called them slightly
liberal. We report both readings and do not use the intermediate class.

#### 3.2.3 Why Kenward-Roger and CR2 are not interchangeable

Kenward-Roger inflates the model-based covariance of the fixed effects
for the uncertainty in the estimated covariance parameters. It also
matches the denominator degrees of freedom to the moments of the Wald
statistic. Both adjustments assume that the working covariance is
correct (`docs/45` Section 4.2).

The unstructured covariance is correct by construction. Its only failure
is the error from estimating 45 parameters from 70 participants.
Kenward-Roger repairs this error. The ratio $\kappa$ of the mean
model-based standard error to the empirical standard deviation rises from
the range 0.84 to 0.90 to the range 0.94 to 1.01. The mean size falls
from 0.090 to 0.058 (verified, `docs/45` Section 4.2).

The `cs` and `csh` structures are misspecified under AR(1) data. Their
failure is bias in the model-based variance. Kenward-Roger does not
address it, and $\kappa$ stays at 0.73 to 0.75 in CO.

The CR2 variance replaces the model-based variance with a sandwich whose
residuals are adjusted by the working model's hat matrix. With a
parsimonious working covariance of 2 or 3 parameters, $\kappa$ is 0.92
to 1.04, and every such analysis is nominal. With `us`, $\kappa$ is 0.83
to 0.89, no better than the uncorrected variance. The mechanism is
inferred. The weights of the unstructured fit are estimated from 45
parameters, adapt to the noise in each replicate, and the sandwich does
not account for this (inferred, `docs/45` Section 4.2). The practical
rule is to pair `us` with Kenward-Roger and a parsimonious covariance
with CR2.

#### 3.2.4 Why the published model fails in the crossover design

In CO the contrast compares two blocks of four visits. Visits within a
block are 2.5 weeks apart and the block centers are ten weeks apart.
Under AR(1) with $\rho = 0.7$ per week, the average correlation within a
block is 0.272 and the average between blocks is 0.069. A compound
symmetry fit estimates one common correlation, the average over all 28
visit pairs, which is 0.156.

For the difference of block means, in units of the per-visit variance,
the true variance is $2(1 + 3 \times 0.272)/4 - 2 \times 0.069 = 0.770$.
The compound symmetry variance is $2(1 - 0.156)/4 = 0.422$. The implied
ratio is $\kappa = \sqrt{0.422 / 0.770} = 0.740$ (reproduced,
`d07-annex.R`). The observed value is 0.73 to 0.75. The derivation
ignores the baseline row, the time term and the cross-component
structure, so it is approximate.

In Hybrid most off-drug visits lie one week from an on-drug visit, so the
averaging does less harm and $\kappa$ is 0.92 to 0.97 (verified,
`docs/45` Section 4.3). The failure depends on the design. It arises in
any design that contrasts long, separated blocks under serial
correlation.

#### 3.2.5 Time adjustment

`docs/40`, `docs/42` and `docs/43` reported an excess of size, about
0.07, for flexible time adjustments in Hybrid under carryover. The next
table gives the cell where it occurs.

| Analysis | Linear | Spline | Visit factor |
|---|---|---|---|
| `cs-Satt` | 0.054 | 0.070 | 0.072 |
| `us-KR` | 0.056 | 0.068 | 0.072 |
| `BL+us-KR` | 0.056 | 0.060 | 0.064 |
| `cs-CR2` | 0.058 | | 0.058 |
| `csh-CR2` | 0.060 | | 0.060 |

Table: Null rejection in the CS Hybrid cell at $t_{1/2} = 1$ by time adjustment, regime C1, 500 replicates, MCSE 0.0097 (verified, `docs/45` Section 4.4)

The excess is 2.0 to 2.3 MCSE above nominal and absent under CR2. The
original reading was that the evidence was weak, because the eight-cell
mean was the same for all three time forms. `docs/45` corrects this. An
independent run in `docs/42` gave 0.075 for the spline and 0.080 for the
visit factor against 0.056 for linear time, with MCSE about 0.007. Two
independent runs at 2 to 4 MCSE each make the excess real under
model-based and Kenward-Roger inference. It is absent under CR2. Its
cause is not explained. Linear time is never worse in any cell.

#### 3.2.6 Power among nominal analyses

The next two tables give size-adjusted power with linear time. Each
value rests on 250 alternative replicates, so its MCSE is up to 0.032.
The critical value rests on 500 null replicates and adds about 0.02.
Differences below 0.05 should not be read as real.

| Analysis | CS, $t_{1/2} = 0$ | CS, $t_{1/2} = 1$ | C07, $t_{1/2} = 0$ | C07, $t_{1/2} = 1$ |
|---|---|---|---|---|
| `us-KR` | 0.688 | 0.424 | 0.940 | 0.756 |
| `us-KR-Dbc0.5` | 0.700 | 0.472 | 0.908 | 0.812 |
| `RI+CAR1-CR2` | 0.616 | 0.456 | 0.940 | 0.692 |
| `cs-CR2` | 0.664 | 0.428 | 0.828 | 0.676 |
| `csh-CR2` | 0.692 | 0.392 | 0.840 | 0.712 |
| `sp_exp-CR2` | 0.476 | 0.332 | 0.936 | 0.664 |
| `BL+us-KR` | 0.704 | 0.404 | 0.784 | 0.464 |
| `BL+cs-CR2` | 0.724 | 0.476 | 0.760 | 0.468 |
| `cs-Satt` (published) | 0.664 | 0.456 | 0.844 | 0.676 |

Table: Size-adjusted power in the Hybrid design, regime C1, 250 replicates (verified, `docs/45` Section 5)

| Analysis | CS, $t_{1/2} = 0$ | CS, $t_{1/2} = 1$ | C07, $t_{1/2} = 0$ | C07, $t_{1/2} = 1$ |
|---|---|---|---|---|
| `us-KR` | 0.720 | 0.748 | 0.804 | 0.768 |
| `us-KR-Dbc0.5` | 0.716 | 0.748 | 0.796 | 0.776 |
| `RI+CAR1-CR2` | 0.684 | 0.704 | 0.688 | 0.732 |
| `cs-CR2` | 0.712 | 0.724 | 0.592 | 0.640 |
| `csh-CR2` | 0.688 | 0.688 | 0.608 | 0.688 |
| `sp_exp-CR2` | 0.336 | 0.312 | 0.660 | 0.668 |
| `BL+us-KR` | 0.708 | 0.756 | 0.492 | 0.520 |
| `BL+cs-CR2` | 0.784 | 0.792 | 0.504 | 0.524 |

Table: Size-adjusted power in the CO design, regime C1, 250 replicates (verified, `docs/45` Section 5)

Four patterns follow. Under compound symmetry data the choice matters
little, with two exceptions. The `sp_exp-CR2` analysis has power 0.476
in CS Hybrid without carryover against 0.688 for `us-KR`, and 0.336
against 0.720 in CS CO. It imposes a decay that the data lack. The
`RI+CAR1-CR2` analysis is 0.072 lower than `us-KR` in CS Hybrid without
carryover.

Under AR(1) data the row-coded `us-KR` analysis is the most powerful or
tied in every cell. In C07 Hybrid it has 0.940 and 0.756. The
`BL+us-KR` analysis has 0.784 and 0.464, which is 0.156 to 0.292 lower.

Kenward-Roger does not lower power at a common size. The `us-KR` and `us-Satt`
analyses agree to within 0.008 in every cell (verified, `docs/45`
Section 5). Kenward-Roger changes the standard error and the degrees of
freedom and leaves the estimate unchanged.

The baseline-covariate analyses lose 0.15 to 0.31 under AR(1) data. The
next subsection gives the reason.

#### 3.2.7 The baseline row and the shared biomarker effect

In the row coding the baseline row and every post-baseline off-drug visit
share one biomarker main effect $\beta_B$. In the covariate coding
baseline is conditioned on. The follow-up pass added `us-KR-sepbm`, which
frees $\beta_B$ at baseline with a term $B_i \cdot \mathbf{1}\{t = 0\}$.

| Analysis | CS Hybrid 0 | CS Hybrid 1 | C07 Hybrid 0 | C07 Hybrid 1 | C07 CO 0 | C07 CO 1 |
|---|---|---|---|---|---|---|
| `us-KR` | 0.704 | 0.468 | 0.944 | 0.796 | 0.800 | 0.788 |
| `us-KR-sepbm` | 0.720 | 0.460 | 0.780 | 0.504 | 0.592 | 0.528 |
| `BL+us-KR` | 0.704 | 0.456 | 0.792 | 0.484 | 0.600 | 0.572 |

Table: Raw power of `us-KR` with a shared and a freed baseline biomarker effect, visit-factor time, regime C2, 250 replicates (verified, `docs/45` Section 6)

Freeing $\beta_B$ at baseline removes the whole advantage of the row
coding. The freed row model and the covariate model agree within Monte
Carlo error in every cell. Their sizes are 0.058 and 0.059. The
derivation of `docs/41` Section 7 shows that a row model with
unstructured covariance and a free baseline effect equals conditioning on
baseline. That derivation holds. Its table applied the equivalence to the
published row coding, which shares $\beta_B$, and so was wrong
(`docs/45` Section 10).

The mechanism is verified empirically by the `sepbm` arm and is not
derived. In Hybrid the post-baseline off-drug visits are few and late.
The shared effect adds a well-measured off-drug observation of the
biomarker association. Under compound symmetry the participant effect
absorbs most of what this adds. Under AR(1) it does not.

The row coding assumes that the biomarker association with the outcome is
the same at baseline and at later off-drug visits. We call this the
constancy assumption. Both constructs satisfy it by design, because the
biomarker is coupled only to the drug response. The null cells of the
covariance study therefore could not test it. `docs/45` inferred that a
prognostic biomarker would break it. The stress test of Section 3.5
confirms this. Under a natural-course or placebo-prognostic biomarker the
row-coded `us-KR` rejects up to 0.416 (verified, `docs/47` Section 3).

#### 3.2.8 The continuous exposure variable in the analysis

The exposure pass compared the binary drug state with $D_{bc,it}$ at
assumed half-lives of 0.5, 1 and 2 weeks.

The size of `us-KR` is unchanged. It is 0.058 with $D_{it}$ and 0.057,
0.055 and 0.059 at the three assumed half-lives. `RI+CAR1-CR2` stays at
0.051 to 0.054. `us-CR2` stays liberal at 0.085 (verified, `docs/45`
Section 7).

| Exposure coding | CS Hybrid 0 | CS Hybrid 1 | C07 Hybrid 0 | C07 Hybrid 1 | CO, all cells |
|---|---|---|---|---|---|
| $D_{it}$ | 0.700 | 0.436 | 0.944 | 0.812 | 0.752 to 0.808 |
| $D_{bc,it}$, 0.5 | 0.708 | 0.492 | 0.928 | 0.852 | 0.748 to 0.808 |
| $D_{bc,it}$, 1 | 0.632 | 0.504 | 0.892 | 0.884 | 0.744 to 0.808 |
| $D_{bc,it}$, 2 | 0.564 | 0.468 | 0.840 | 0.876 | 0.736 to 0.796 |

Table: Raw power of `us-KR` by exposure coding and assumed half-life, regime C2, 250 replicates, linear time (verified, `docs/45` Section 7)

In Hybrid an assumed half-life of 0.5 week costs at most 0.016 in power
without carryover and gains 0.04 to 0.06 at $t_{1/2} = 1$. A longer
assumed half-life gains more under long carryover and costs up to 0.14
without it. In CO the coding makes little difference, with power 0.736 to
0.808 in every cell. The first off-drug visit in CO is 2.5 weeks after
discontinuation, where $D_{bc,it}$ is 0.03 at an assumed half-life of
0.5 week and 0.42 at 2 weeks. Why even the longer assumptions cost
nothing in CO was not analyzed.

With $D_{it}$ the carryover attenuates the estimate, from $-0.135$ to
$-0.100$ in CS Hybrid at $t_{1/2} = 1$. The coding $D_{bc,it}$ with
$t_{1/2}^{a} = t_{1/2}$ recovers $-0.129$. A longer assumed half-life
overshoots, with $-0.151$ at 2 weeks. The coefficient is the interaction
per unit of modeled exposure, so its scale depends on $t_{1/2}^{a}$. The
assumed half-life must be fixed and not chosen from the data. D8 gives
the consequence of choosing it.

#### 3.2.9 The pre-exposure coding in manuscript 02

Manuscript 02 builds $D_{bc,it}$ as 1 on drug and `carryover_decay(tsd,
t_half)` off drug. The package sets $t_{sd} = 0$ before first exposure,
and `carryover_decay(0, h)` returns 1 for any `h > 0`. Off-drug visits
that precede any exposure are therefore coded as fully exposed (inspected,
`docs/45` Section 8). In Hybrid every path starts on drug, so the defect
does not arise. In CO the placebo-first path is off drug for its first four
visits, and the indicator is 1 at every visit for those participants.

The check fitted the same trials with both codings, using manuscript 02's
model at $t_{1/2} = t_{1/2}^{a} = 1$.

| Construct, design | $D_{it}$ | $D_{bc,it}$ corrected | $D_{bc,it}$ as in 02 | Constant indicator |
|---|---|---|---|---|
| CS, Hybrid | 0.424 | 0.496 | 0.496 | 0 |
| CS, CO | 0.744 | 0.744 | 0.484 | 35 |
| C07, Hybrid | 0.476 | 0.572 | 0.572 | 0 |
| C07, CO | 0.548 | 0.552 | 0.256 | 35 |

Table: Power with CR2 standard errors under corrected and manuscript 02 coding, regime C4, 250 replicates per cell (verified, `docs/45` Section 8). The last column counts participants whose indicator is constant over all visits.

In Hybrid the two codings give identical fits, as they must. In CO the
defect costs 0.26 to 0.30 in power. It raises the empirical standard
deviation of the estimate by a factor of 1.44 to 1.47, from 0.049 to
0.070 under CS. The factor is close to $\sqrt{2}$, which is what one
expects from losing the contrast of half the participants. Manuscript 02
reported exposure-weighted power of 0.488 against 0.830 for the binary
coding in CO. The size of that loss matches the defect, so the reported
finding is likely an artifact of the coding (inferred). The driver now
applies the correction through `exposure_weight()`. Whether the CO cells
of manuscript 02 were rerun with it was not established in `docs/45`.

#### 3.2.10 Anchored rerun of the main pass

The main pass was repeated with anchored carryover (regime C3). The
allocation stayed fixed, and the cells, analyses, replicates and seeds
were those of C1. The follow-up and exposure passes were not rerun, by a
decision recorded as DQ-8 in `docs/45`. Sections 3.2.7 and 3.2.8 rest on
the recursive passes only.

With fixed allocation and the same seeds the two passes use the same
trials except for the off-drug means at $t_{1/2} = 1$. In the eight cells
with $t_{1/2} = 0$ every rejection rate and every mean estimate is
identical (verified, `docs/45`). The anchored rerun gave these results.

- No analysis changes class. The mean size over eight cells moves by at most
  0.001. No null rate in a $t_{1/2} = 1$ cell moves by more than 0.004. That is two
  replicates of 500.
- Raw power in the $t_{1/2} = 1$ alternative cells changes by at most
  0.012. Size-adjusted power changes by at most 0.028.
- The mean estimate of $\beta_{bm:D}$ changes by at most 0.0005 in any
  alternative cell.

| Analysis, design | CS, 0 | CS, 1 | C07, 0 | C07, 1 |
|---|---|---|---|---|
| `us-KR`, Hybrid | 0.688 / 0.688 | 0.424 / 0.408 | 0.940 / 0.940 | 0.756 / 0.764 |
| `cs-Satt`, Hybrid | 0.664 / 0.664 | 0.456 / 0.452 | 0.844 / 0.844 | 0.676 / 0.676 |
| `us-KR`, CO | 0.720 / 0.720 | 0.748 / 0.752 | 0.804 / 0.804 | 0.768 / 0.764 |

Table: Size-adjusted power, recursive (C1) against anchored (C3), 250 replicates, linear time (verified, `docs/45` rerun section)

The reason is inferred and not derived. The correction shifts the
off-drug drug-response mean by the same amount for every participant on a
path, independently of the biomarker. The drug and time terms absorb the
shift, and it enters the interaction only through small changes in
residual misfit.

#### 3.2.11 What the study recommended and what superseded it

`docs/45` recommended an unstructured row-coded model with
Kenward-Roger inference and $D_{bc,it}$ at an assumed half-life of 0.5
week. The sensitivity analyses were the freed-baseline model and
`RI+CAR1-CR2`. The stress test of `docs/46` superseded this. The
recommended model rejected 0.057 pooled and 0.087 at $N = 35$, and it
rejected 0.195 to 0.416 in three prognostic null cells (verified,
`docs/47` Section 3). The study remains the evidence for three
findings. The working covariance and its correction determine the size.
The shared biomarker effect explains the power of the row coding. The
pre-exposure coding of $D_{bc,it}$ in manuscript 02 is defective.

### 3.3 The catalog of approaches

`docs/43` lists about 60 approaches that were used, evaluated or proposed
in the project. It organizes them along eleven dimensions. We summarize
the dimensions, the evaluated range of each, and the findings that bear
on size.

| Dimension | Options evaluated | Finding on size |
|---|---|---|
| Estimator | mixed model, marginal MMRM, summary-measure contrast E9, GEE, strict RM-ANOVA | GEE with the Mancl-DeRouen correction restores size. Naive GEE is 1.5 to 1.9 times nominal. |
| Exposure coding | binary, $D_{bc,it}$, lag term, time since discontinuation | Each moves the Type I error by at most about 0.02. |
| Time adjustment | none, linear, expectancy $\eta_t$, spline, visit factor, `bmc:t` | Flexible time inflates size in one Hybrid cell under model-based and KR inference, not under CR2. |
| Expectancy | none, `De` fixed effect, `bmc:De` | `De` with `bmc:De` is prognostic-robust in the stress test. |
| Baseline | ninth row, excluded, covariate, freed row | The shared row coding is prognostic-fragile. |
| Random effects | none, intercept, intercept and slope | The random slope was not evaluated. |
| Working covariance | independent, `corCAR1`, `cs`, `csh`, `us`, `sp_exp`, phase variances | A wrong parsimonious covariance fails in either direction. |
| Standard error | model-based, KR, CR2, GEE sandwiches | CR2 repairs parsimonious covariances. KR repairs `us`. |
| Path term | none, fixed path effect | Power changes by at most 0.001. |
| Biomarker coding | uncentered, centered, dichotomized | Dichotomizing costs 0.08 to 0.21 in power. |
| Design branches | the OL biomarker-by-time test | Confounded with natural course and expectancy. |

Table: Dimensions of an analysis and findings on size (verified or quoted, `docs/43` Sections 2 to 4)

Three points from the catalog remain current. First, the covariance and
its correction determine size more than other choices do. They move the
Type I error by up to 0.10. The exposure coding, the time adjustment and
the baseline coding move it by at most about 0.02. Second, the
catalog's own statements that two analyses hold size everywhere were
corrected on 2026-10-07. The unstructured Kenward-Roger model is
slightly liberal, with mean 0.058. The `sp_exp-Satt` model is
conservative, with mean 0.042 and minimum 0.028. Third, results come from
three constructs, namely the published compound symmetry, configuration C
and the package construct. Not every approach was tested in all three.
The parsimonious covariances are the most construct-dependent.

The stress test uses its own labels S, A, C1, C2, DS, DA, ES, EA, F1, F2, R,
G1, G2 and F1A. Several collide with labels of manuscripts 02 and 06 and of
the covariance study. The catalog cites them with a prefix, so that 46-F1 is
the stress-test analysis F1. We drop the prefix in this document because the
stress-test labels are the only ones used in Sections 3.4 to 3.8. D10 Section
3.2 holds the full label map.

### 3.4 The protocol of record for the stress test

#### 3.4.1 Status and aims

`docs/46` is the working protocol of the stress test. It follows the
ADEMP structure of Morris, White and Crowther. It was revised after
results were seen, in Amendments 1 and 2, so the study is exploratory.
No later document replaces it, and we report it as the protocol of
record in its amended form. Its findings should be confirmed in an
independent study.

The protocol names a provisional analysis, the *strawman*, which is put
forward to be attacked. Its aims are four. The first is to test whether
the strawman holds its nominal size in every stress cell. The second is to
compare its power with every challenger that also holds size. The third is
to replace it if and only if the rule of Section 3.1 says so. The fourth
is to report the published reference arm for comparability with
Hendrickson et al.

The design is Hybrid only, with visits at weeks 4, 8, 9, 10, 11, 12, 16
and 20 and a baseline row. The estimand is $\beta_{bm:D}$. The test is
two-sided at $\alpha = 0.05$. The stored run uses the published
allocation of 18/18/17/17 at $N = 70$.

#### 3.4.2 The fourteen analyses

The strawman is S. The 14 analyses of the amended protocol are these.

| ID | Specification |
|---|---|
| S | Random intercept with `corCAR1` residuals, CR2 variance, baseline row, linear time, $D_{bc,it}$ at $t_{1/2}^{a}$, original strawman |
| DS | S with $t_{1/2}^{a}$ chosen by AIC over $\{0, 0.25, 0.5, 1, 2\}$, ML for selection, REML refit, strawman of Amendment 1 |
| C1, C2 | S with residual variances by phase, with CR2 inference (C1) or model-based inference (C2) |
| F1 | S plus the expectancy term $\eta_t$ and its interaction with the centered biomarker, `De + bmc:De` |
| F1A | F1 with $t_{1/2}^{a}$ chosen by AIC, post hoc |
| G1, G2 | F1 with residual variances by phase, CR2 (G1) or model-based (G2), post hoc |
| F2 | S plus `bmc:t` |
| ES, EA | S and A with the biomarker slope freed at baseline, `+ bmc:bl0` |
| A | Unstructured covariance with Kenward-Roger inference, baseline row, the primary analysis of `docs/45` |
| DA | A with $t_{1/2}^{a}$ chosen by AIC |
| R | Published reference arm: compound symmetry by `mmrm`, model-based variance, Satterthwaite degrees of freedom, binary $D_{it}$ |

Table: The fourteen analyses of the stress test (inspected, `docs/46` Section 4 and Amendment 2, `docs/47` glossary)

The phase is baseline, open label or blinded. The expectancy $\eta_t$ is
0 at baseline, 1 at open-label visits and 0.5 at blinded visits. The
analyses ES, EA, F1 and F2 change the model and not only the inference.
They were fitted in every cell, so their loss of power when nothing is wrong is
measured. Analysis R is the `cs-Satt` arm of the covariance study. `docs/46`
first described it as a random intercept with model-based inference. The
driver fits the compound symmetry structure with Satterthwaite degrees of
freedom instead. The two models coincide when the common correlation is
nonnegative. The inference differs (inspected, `docs/46` correction of
2026-10-08).

#### 3.4.3 Data-generating mechanisms and cells

The base construct is configuration C of `docs/36`. It has a separable AR(1)
correlation at $\rho = 0.7$ within each component and graded coupling of the biomarker
to the drug response. It uses the published Gompertz means and standard
deviations. The biomarker is coupled only to the drug response. The run stops
on any matrix that is not positive definite. The base cell has $N = 70$, $t_{1/2} = 0.5$ week,
no dropout and exponential decay. The stored run keeps the published recursive
carryover and the fixed allocation. It is not the refined process in full
(inspected, `docs/47` Section 2).

The 41 cells are two power curves and stress cells that vary one factor.

| Group | Cells | Levels |
|---|---|---|
| Power curve, AR(1) | 8 | $c_{bm} = -0.30, 0, 0.075, 0.15, 0.225, 0.30, 0.375, 0.45$ |
| Power curve, compound symmetry | 7 | $c_{bm} = -0.20, 0, 0.05, 0.10, 0.15, 0.20, 0.25$ |
| Measurement error | 2 | SD 3 at open-label and 6 at blinded visits |
| Sample size | 4 | $N = 35$ and $N = 150$ |
| Carryover | 4 | $t_{1/2} = 0$ and $t_{1/2} = 1$ week |
| Decay form | 4 | Weibull shape 0.5 and 2 |
| Dropout | 4 | 20% MCAR and 20% MAR |
| Prognostic, natural course | 4 | constant, $c_{bm,TV} = 0.3$, and growing, $\beta_{bm}^{TV} = 0.3$ |
| Prognostic, placebo | 2 | $c_{bm,PB} = 0.3$ |
| Prognostic, baseline severity | 2 | $c_{bm,BL} = 0.3$, added by Amendment 2 |

Table: Cell groups of the stress test. Each stress group has a null twin and an alternative at $c_{bm} = 0.30$ (`docs/46` Sections 5 and Amendment 2)

There are 15 null cells of 1,000 replicates and 26 alternative cells of
500, 28,000 trials in all. The prognostic couplings and the
measurement-error SDs are chosen values and not estimates from trial
data. The prognostic mechanisms exist in the stress-test driver only.
For each prognostic cell the alternative twin keeps the prognostic
coupling, so the question is whether a remedy recovers the interaction.

Dropout is monotone. Under MCAR, 20% of participants drop out, with the
first missing visit uniform over post-baseline visits 3 to 8. Under MAR
the hazard at visits 3 to 8 is logistic in the previous visit's score
standardized across the participants of the path, with slope 1. The
intercept is solved for each path of each trial so that 20% drop out. The
hazard therefore depends only on observed data. It depends on the
other participants' scores as well, so it is not a fixed per-participant
model (inspected, `series/ch13`, `docs/46` Section 5).

#### 3.4.4 The two amendments

Amendment 1 dropped the symmetry screen and made DS the strawman. Without
prognostic coupling, power is exactly symmetric in the sign of $c_{bm}$.
Amendment 1 also made DS, which is S with the half-life chosen by AIC, the
strawman. Under the amended rule, C1 beat DS on maximin shortfall by 0.148, 0.034
against 0.182, and was significantly ahead by McNemar's test in 19 of 22
cells. C1 was flagged, because it rejects 0.382 under a constant
natural-course association. F1 was the best unflagged analysis.

Amendment 2 added cells 40 and 41, added G1, G2 and F1A, and recorded the
failed-fit convention. It also reported the outcome with all 14 analyses.
A, DA, R and F1A fail the size screen. G1 and G2 pass it. ES, EA, F1, G1
and G2 are not flagged in any prognostic cell. G2 and F1 tie within 0.02
and F1 is selected by the rule of fewer covariance parameters (verified,
`docs/46` Amendment 2).

The protocol counts a failed fit as a non-rejection. The summaries of the
driver exclude failed fits from the denominator. The decision script
counts them as non-rejections. Failed fits number 0 to 12 per analysis in
28,000 trials and at most 6 of 1,000 in any cell. The two conventions
differ by at most 0.0025 in any rate (verified, `docs/46` Amendment 2).

### 3.5 Results of the stored run

Settled decision 6 of `docs/96` states that the stored 0.5-week runs are
not carried into D7 as results. We therefore treat this section and the
T1 and T2 columns of Section 3.7 as the regime values against which the
0.2-week rerun is contrasted. They are not offered as results of the
project. The stored run is kept here because it defines the protocol
outcome that decision 5 concerns. We make no choice among the regimes.

This section reports regime T1, the stored run with recursive carryover,
fixed allocation and a 0.5-week analysis half-life. We give its findings in
words. Sections 3.6 and 3.7 give every table, with the stored values
beside the reruns.

**Size.** Ten of the 14 analyses hold their size over the 11
non-prognostic null cells. Their pooled rates are 0.047 to 0.053, inside
the band of 0.046 to 0.054, and no cell exceeds 0.075. Four fail. Analysis
A rejects 0.057 pooled and 0.087 at $N = 35$. Its AIC version DA rejects
0.065 pooled and 0.103 at $N = 35$. The reference arm R rejects 0.069.
Analysis F1A rejects 0.057 pooled and 0.073 when $t_{1/2} = 1$ week
(verified, `docs/47` Section 3).

Inference matters most at small $N$. The unstructured model with
Kenward-Roger inference rejects 0.087 at $N = 35$. The random-intercept
models with CR2 stay at or below 0.069 in every cell, with the exception
of F1A. Choosing the half-life by AIC inflates size slightly. DS passes
with 0.053, while F1A and DA fail. A prognostic association with baseline
severity does little harm, because it enters every visit equally. Every
analysis stays at or below 0.075 in that cell, and R reaches 0.075
exactly.

**Robustness to a prognostic biomarker.** Some analyses keep baseline as a response row. They use one biomarker
slope for baseline and later visits. Such an analysis attributes part of
a prognostic association to the interaction
(derived, `docs/48` Section 2). The stored run shows it directly. The
analyses S, DS, C1, C2, F2, A, DA and R are flagged, with null rejection
up to 0.509. The slope `bmc:t` of F2 repairs the growing natural-course
pathway at 0.048 and not the constant pathway at 0.090 or the placebo
pathway at 0.098.

Two families stay within the cap in every prognostic cell. The
expectancy-term models F1, G1 and G2 let the biomarker association differ
between baseline, open-label and blinded visits. The free-baseline models
ES and EA give the baseline row its own slope. Staying within the cap is
an empirical result and not exact invariance. In Hybrid, F1 leaves a small
residual bias under the constant natural-course pathway, because the
blinded on-drug and off-drug visits carry unequal weight. ES leaks a
little under the placebo pathway through the open-label visits (derived,
`docs/49` Section 3 and `docs/48` Section 2).

**Sensitivity.** Every analysis has a monotone size-adjusted power curve
in both constructs, so the sensitivity screen removes none. The robust
analyses are flatter. Their steepness between $c_{bm} = 0.15$ and 0.30 is
1.5 to 1.8, against 2.2 to 2.7 for the flagged analyses other than R. No
robust analysis reaches power 0.80 by $c_{bm} = 0.45$ at $N = 70$.
Steepness and detectable coupling cannot break ties among them.

**Power.** At $c_{bm} = 0.30$ under AR(1), size-adjusted power is 0.514
for S and 0.364 for F1 in the stored run. Under compound symmetry at
$c_{bm} = 0.25$ it is 0.554 for S and 0.522 for F1. The phase-variance
models C1 and C2 have the highest size-adjusted power in most stress
cells, and both fail the prognostic cells. Analysis A is higher than C1
and C2 in the measurement-error cell, 0.460 against 0.452, and in the
placebo-prognostic cell, 0.752 against 0.736. Their power is not available to a trial whose
biomarker may be prognostic. Under AR(1) the robust analyses have 26%
(G2) to 40% (EA) less size-adjusted power than S at $c_{bm} = 0.30$.
Under compound symmetry ES exceeds S, with 0.662 against 0.554 (verified,
`docs/47` Section 6).

**Choice of the half-life by AIC.** DS, DA and F1A choose from five
values. The shares of fits choosing 0, 0.25, 0.5, 1 and 2 weeks are 0.170,
0.144, 0.299, 0.208 and 0.179 for DS over all cells (verified, `docs/47`
Section 8). The true half-life is 0.5 week in most cells. The selection
step inflates size, because F1A fails where F1 passes. It also lowers
size-adjusted power against S by about 0.03 at the AR(1) reference cell,
0.486 against 0.514. A fixed assumed half-life is preferred with F1. D8 holds
the later work on the choice.

**Selection.** Among the robust analyses the maximin shortfall over
non-prognostic cells is G2 0.232, F1 0.242, G1 0.252, ES 0.278 and EA
0.318. G2 and F1 differ by 0.010, inside the margin of 0.02. Neither
reaches power 0.80, so the rule's last tie-break selects F1. The protocol
then asks whether the strawman survives. DS is flagged, so it cannot be
retained. F1 has significantly lower size-adjusted power than DS in 15 of
22 non-prognostic alternative cells and higher power in none. Over all 26
cells the order is G1 0.308, G2 0.312, F1 0.358, EA 0.528 and ES 0.544.
The protocol does not say which set of cells governs. The two readings
are reported.

### 3.6 Anchored reruns and fresh trials

#### 3.6.1 The anchored rerun of jobs 15, 21 and 22

Regime T2 repeats the stored run with two changes to the generator. The
first is anchored carryover. Off drug, the mean drug response is
$\mu_{\text{last}} 2^{-t_{sd}/t_{1/2}}$, anchored at the last on-drug mean.
The published recursion decays the previous visit's already-decayed mean
by the cumulative time since discontinuation. It therefore counts elapsed
time twice from the second off-drug visit. At $t_{1/2} = 0.5$ week the
recursive mean at the second off-drug visit is one quarter of the anchored
mean. The means of the $t_{1/2} = 0$ cell are unchanged. The second change
randomizes the allocation. Each participant in each trial draws one of
the four Hybrid paths uniformly at random, redrawn when a path receives
fewer than 2 participants.

The 41 cells, the replicate counts, the analyses and the seeds are those
of T1. The trials differ because the means differ and the allocation draws
consume random numbers. The stored and rerun rates are therefore
independent estimates, and a difference is judged with
$z = (\hat\pi_{\text{new}} - \hat\pi_{\text{old}}) /
\sqrt{\text{MCSE}_{\text{old}}^2 + \text{MCSE}_{\text{new}}^2}$.
Analyses within one run remain paired (`docs/47` rerun section). Job 15
fitted the 11 main analyses. Jobs 21 and 22 fitted G1, G2 and F1A to the
same trials. The pairing check on analysis S found 27,997 of 28,000
estimates identical between jobs 15 and 21, and the other three are failed
fits in both (verified, `docs/47`).

The findings of `docs/47` for T2 are these.

1. Size is unchanged within Monte Carlo error. Of 165 null rates, 7 differ
   from the stored run by $|z| > 2$, against about 8 expected by chance.
   The largest is EA at $t_{1/2} = 0$, 0.040 stored and 0.069 rerun, with
   $z = 2.9$.
2. DS and EA move outside the size band. DS has pooled 0.0569 and EA has
   0.0575, and EA reaches 0.076 at $N = 35$ against the cap of 0.075. The pooled
   differences have $z = 1.4$ and 2.0. Both were close to the boundary in
   the stored run.
3. The prognostic flags are unchanged for every analysis. F1 stays at or
   below 0.052 in all four prognostic cells.
4. The survivors of the size and sensitivity screens of Amendment 1
   change from S, DS, C1, C2, F1, F2, ES and EA in the stored run. They
   become S, C1, C2, F1, F2 and ES in the rerun. Of these, F1 and ES are
   unflagged in the rerun. In the stored run F1, ES and EA are unflagged.
5. F1 has the smallest maximin shortfall of the unflagged survivors,
   0.240 against 0.266 for ES over the non-prognostic cells, a lead of
   0.026 and just outside the margin of 0.02.

With G1, G2 and F1A added, the survivors are S, C1, C2, ES, F1, F2, G1 and
G2. F1A fails size, with pooled 0.0592 and 0.078 in the Weibull 0.5 cell.
The maximin order over non-prognostic cells is G2 0.214, G1 0.236, F1
0.240 and ES 0.266. Under the rule as written, G2 leads F1 by 0.026,
beyond the margin, and would be selected. A lead of this size is of the
order of the Monte Carlo error of a maximin shortfall at 500 trials per
alternative cell. The standard error of one size-adjusted power near 0.4
is about 0.022, and the maximin takes the worst of 22 such cells (inferred,
`docs/47`). The authors therefore ran fresh trials instead of selecting G2.

#### 3.6.2 Fresh trials, job 37

Regime T3 fitted eight analyses to 1,500 fresh trials in each of the 41 cells.
These are S, C1, C2, ES, F1, F2, G1 and G2. The trials follow the refined
process and use a distinct seed base. There were 104 failed fits in 492,000.
The run is post hoc. It was made after the decision of T2 had been seen. The
decision script was applied to job 37 alone and to job 37 pooled with jobs 15
and 21. The pool has 2,500 trials per null cell and 2,000 per alternative
cell. Shortfalls were bootstrapped within cell, paired across analyses, with
300 resamples.

| Analysis | Pooled size, job 37 | Pooled size, pooled trials | Maximin, job 37 | Maximin, pooled (bootstrap SE) | Maximin, all cells, pooled |
|---|---|---|---|---|---|
| F1 | 0.0487 | 0.0497 | 0.257 | 0.2155 (0.014) | 0.373 |
| G1 | 0.0482 | 0.0491 | 0.239 | 0.2205 (0.015) | 0.3585 |
| G2 | 0.0474 | 0.0484 | 0.245 | 0.2205 (0.017) | 0.359 |
| ES | 0.0495 | 0.0493 | 0.243 | 0.235 | 0.4385 |
| S | 0.0496 | 0.0504 | 0.151 | 0.122 | 0.133 |

Table: Fresh trials, regime T3. Pooled size over the 11 non-prognostic null cells, 27,500 null trials in the pooled column (verified, `docs/47`). The maximin is over non-prognostic cells unless stated.

On the pooled trials F1, G1 and G2 lie within the tie margin, and the paired
bootstrap SE of their differences is 0.012 to 0.016. The margin of 0.02 is
therefore not much larger than one standard error of the difference at 2,000
trials per cell. It is smaller than the standard error at 500 trials per cell.
The T2 lead of G2 does not recur on fresh trials. C2 fails the size screen on
the pooled trials, as conservative, with 0.0471. At the AR(1) reference cell
the pooled size-adjusted power is 0.496 for S and 0.431 for F1, so F1 has 13%
less. The decision of 2026-10-15 selects F1. It states that the order of F1,
G1 and G2 is not established, and that an independent study with more trials
per cell would be needed (`docs/47`).

#### 3.6.3 An anchored run with fixed allocation

Regime T4 is a file set that no numbered document reports. Its names end
`-anchored-fixed-ha0.5`. It holds the stress test with anchored carryover,
the fixed allocation and a 0.5-week analysis half-life. It is the run that
separates the allocation change from the carryover change, which `docs/47`
said would need `--allocation fixed`. We inspected the summary file and
computed pooled rates as the mean of the 11 non-prognostic null cells, with
failed fits excluded.

| Analysis | T1 pooled | T4 pooled | T2 pooled |
|---|---|---|---|
| S | 0.0483 | 0.0485 | 0.0516 |
| F1 | 0.0511 | 0.0491 | 0.0514 |
| DS | 0.0528 | 0.0528 | 0.0569 |
| EA | 0.0517 | 0.0533 | 0.0575 |
| A | 0.0573 | 0.0555 | 0.0571 |

Table: Pooled null size over 11 cells of 1,000 replicates, MCSE about 0.0022, regimes T1, T4 and T2 (inspected and derived from `summary-full-anchored-fixed-ha0.5.csv`; T1 and T2 verified, `docs/47`)

DS and EA are inside the band 0.0458 to 0.0542 in T4 and outside it in T2.
The two runs differ in the allocation. The randomized allocation may
therefore account for those boundary crossings. This is inferred from three
rows and from one pair of runs. We did not test it. At the AR(1) base
cell the raw power of S is 0.486 and of F1 is 0.404 in T4 (inspected).

### 3.7 The 0.2-week rerun

#### 3.7.1 What was run

Regime T5 repeats T2 with the analysis half-life of the fixed arms set to
0.2 week, the value of the project policy. The driver default is now 0.2
and the stored runs used 0.5. The run covers the 41 cells, 1,000 null and
500 alternative trials per cell, with the 14 analyses. It wrote
`replicates-full-anchored.rds`, `replicates-full-extra-anchored.rds` and
`replicates-full-extra2-anchored.rds` between 2026-12-11 20:49 and
2026-12-12 04:20. `docs/96` Section 8 records the submission on 2026-12-11 as zeus jobs
83 and 84 and mercury job 60, at the driver grid. The files are untracked.

The seeds are those of T2, and the generator is the same, so T5 uses the
trials of T2. We checked this. Analyses R, DS, DA and F1A do not depend on
the fixed half-life. For R, DS and DA the estimates and p-values are identical in all 28,000
trials between T2 and T5. For F1A the estimates are identical. The
p-values differ by at most 3e-16 in 70 trials of the $N = 150$ cell, and
no rejection decision changes (reproduced, `d07-compare.R`). The
analyses S, C1, C2, F1, F2, ES, EA, A, G1 and G2 differ, because they use
$D_{bc,it}$ at 0.2 week in T5 and at 0.5 week in T2. Their column `h` in the
replicate files is 0.2 and 0.5. Differences between T2 and T5 therefore
measure the effect of the assumed half-life on identical data. They are
paired, and we report discordant-trial standard errors.

The driver selects the half-life of DS, DA and F1A over
$\{0, 0.25, 0.5, 1, 2\}$. The policy grid is $\{0, 0.2, 0.5, 1, 2\}$. T5 is
not a run at the policy grid. Because the grid has no 0.2 and the selecting
analyses do not use the fixed value, DS, DA and F1A are unchanged by
T5. Their T5 columns repeat T2 and are not evidence about the policy. A run
with the policy grid would change them. It was not made.

We ran the decision script on T5 on 2026-12-12 in a local session. The
files `decision-*.csv` in `strawman-stress-th02/` are untracked outputs of
that run, and the log `run12.log` is a scratchpad file and not a project
record. The command is given in Section 6. Tables below drawn from those
files are labeled 'reproduced' in the sense that we ran the project
script ourselves, and they are not an independent recomputation.

Every table below shows the stored run T1, the anchored rerun T2 and the
0.2-week rerun T5 side by side. Decision 5 of `docs/96` is open, so we do
not select among them.

#### 3.7.2 Size

| Analysis | T1 | T2 | T5 | MCSE of T5 | T5 minus T2 (SE) | Nominal, T1 / T2 / T5 |
|---|---|---|---|---|---|---|
| S | 0.0483 | 0.0516 | 0.0494 | 0.0021 | -0.0023 (0.0012) | yes / yes / yes |
| DS | 0.0528 | 0.0569 | 0.0569 | 0.0022 | +0.0000 (0.0000) | yes / no / no |
| C1 | 0.0531 | 0.0529 | 0.0515 | 0.0021 | -0.0014 (0.0013) | yes / yes / yes |
| C2 | 0.0519 | 0.0492 | 0.0495 | 0.0021 | +0.0003 (0.0012) | yes / yes / yes |
| F1 | 0.0511 | 0.0514 | 0.0495 | 0.0021 | -0.0019 (0.0013) | yes / yes / yes |
| F1A | 0.0572 | 0.0592 | 0.0592 | 0.0022 | +0.0000 (0.0000) | no / no / no |
| G1 | 0.0494 | 0.0503 | 0.0493 | 0.0021 | -0.0010 (0.0013) | yes / yes / yes |
| G2 | 0.0474 | 0.0499 | 0.0487 | 0.0021 | -0.0012 (0.0013) | yes / yes / yes |
| F2 | 0.0486 | 0.0519 | 0.0489 | 0.0021 | -0.0030 (0.0012) | yes / yes / yes |
| ES | 0.0478 | 0.0490 | 0.0490 | 0.0021 | +0.0000 (0.0012) | yes / yes / yes |
| EA | 0.0517 | 0.0575 | 0.0585 | 0.0022 | +0.0009 (0.0014) | yes / no / no |
| A | 0.0573 | 0.0571 | 0.0587 | 0.0022 | +0.0016 (0.0013) | no / no / no |
| DA | 0.0653 | 0.0656 | 0.0656 | 0.0024 | +0.0000 (0.0000) | no / no / no |
| R | 0.0687 | 0.0686 | 0.0686 | 0.0024 | +0.0000 (0.0000) | no / no / no |

Table: Pooled null rejection over the 11 non-prognostic cells, 11,000 trials, with the paired difference between T5 and T2 and its discordant-trial standard error (reproduced, `d07-compare.R`)

The band for nominal is 0.0458 to 0.0542. The pooled rates reproduce
the values of `docs/47` for T1 and T2 to four digits. Eight analyses are
nominal in T5. They are S, C1, C2, F1, F2, G1, G2 and ES. Six fail. A, DA
and R fail as in T1 and T2. DS and F1A are unchanged from T2 and fail
there. EA fails with 0.0585 and a maximum cell of 0.073, as in T2. The paired difference between T5 and T2 exceeds
2 SE only for F2, with $-0.0030$ and SE 0.0012. For S it is $-0.0023$
with SE 0.0012. The assumed half-life of 0.2 week against 0.5 week
therefore changes pooled size by at most 0.0030 among nominal analyses.

The next tables give the 15 null cells for S and F1, then for G1, G2 and
ES. Each value rests on 1,000 trials with MCSE 0.0069 at 0.05.

| Cell | S, T1 | S, T2 | S, T5 | F1, T1 | F1, T2 | F1, T5 |
|---|---|---|---|---|---|---|
| curve-C07 | 0.049 | 0.051 | 0.051 | 0.062 | 0.048 | 0.045 |
| curve-CS | 0.048 | 0.053 | 0.049 | 0.057 | 0.057 | 0.057 |
| meas-error | 0.051 | 0.056 | 0.053 | 0.047 | 0.059 | 0.062 |
| N35 | 0.058 | 0.061 | 0.055 | 0.053 | 0.049 | 0.046 |
| N150 | 0.047 | 0.042 | 0.038 | 0.047 | 0.046 | 0.041 |
| thalf0 | 0.036 | 0.058 | 0.059 | 0.049 | 0.064 | 0.059 |
| thalf1 | 0.043 | 0.046 | 0.046 | 0.061 | 0.050 | 0.048 |
| weibull0.5 | 0.047 | 0.057 | 0.058 | 0.046 | 0.061 | 0.062 |
| weibull2 | 0.037 | 0.052 | 0.048 | 0.045 | 0.041 | 0.046 |
| dropout-MCAR | 0.059 | 0.051 | 0.048 | 0.051 | 0.048 | 0.042 |
| dropout-MAR | 0.056 | 0.041 | 0.038 | 0.044 | 0.042 | 0.036 |
| prog-TV-const | 0.099 | 0.099 | 0.093 | 0.047 | 0.050 | 0.051 |
| prog-TV-grow | 0.049 | 0.055 | 0.056 | 0.046 | 0.050 | 0.057 |
| prog-PB | 0.100 | 0.114 | 0.106 | 0.040 | 0.048 | 0.048 |
| prog-BL | 0.050 | 0.056 | 0.053 | 0.040 | 0.052 | 0.054 |

Table: Null rejection rates of S and F1 by cell, 1,000 trials per cell (reproduced, `d07-compare.R`)

| Cell | G1, T2 | G1, T5 | G2, T2 | G2, T5 | ES, T2 | ES, T5 |
|---|---|---|---|---|---|---|
| curve-C07 | 0.053 | 0.048 | 0.054 | 0.046 | 0.054 | 0.046 |
| curve-CS | 0.052 | 0.056 | 0.039 | 0.038 | 0.041 | 0.040 |
| meas-error | 0.062 | 0.060 | 0.058 | 0.058 | 0.058 | 0.059 |
| N35 | 0.049 | 0.043 | 0.050 | 0.049 | 0.056 | 0.057 |
| N150 | 0.045 | 0.042 | 0.040 | 0.039 | 0.038 | 0.039 |
| thalf0 | 0.060 | 0.058 | 0.055 | 0.049 | 0.055 | 0.055 |
| thalf1 | 0.054 | 0.050 | 0.052 | 0.050 | 0.049 | 0.049 |
| weibull0.5 | 0.057 | 0.065 | 0.062 | 0.069 | 0.060 | 0.058 |
| weibull2 | 0.038 | 0.039 | 0.046 | 0.049 | 0.045 | 0.048 |
| dropout-MCAR | 0.044 | 0.043 | 0.047 | 0.043 | 0.049 | 0.051 |
| dropout-MAR | 0.039 | 0.038 | 0.046 | 0.046 | 0.034 | 0.037 |
| prog-TV-const | 0.055 | 0.059 | 0.063 | 0.062 | 0.045 | 0.051 |
| prog-TV-grow | 0.057 | 0.056 | 0.049 | 0.048 | 0.073 | 0.065 |
| prog-PB | 0.050 | 0.049 | 0.050 | 0.045 | 0.063 | 0.058 |
| prog-BL | 0.052 | 0.053 | 0.046 | 0.042 | 0.057 | 0.061 |

Table: Null rejection rates of G1, G2 and ES by cell, 1,000 trials per cell, T2 and T5 (reproduced, `d07-compare.R`)

The largest non-prognostic cell for F1 in T5 is 0.062 in the measurement
error cell, and for S it is 0.059 at $t_{1/2} = 0$. No nominal analysis
exceeds 0.069 in any cell, which is G2 in the Weibull 0.5 cell.

The next table gives the four prognostic null cells. Each cell cap is
0.075.

| Analysis | TV constant | TV growing | Placebo | Baseline | Flagged, T1 / T2 / T5 |
|---|---|---|---|---|---|
| S | 0.099 / 0.099 / 0.093 | 0.049 / 0.055 / 0.056 | 0.100 / 0.114 / 0.106 | 0.050 / 0.056 / 0.053 | yes / yes / yes |
| DS | 0.115 / 0.127 / 0.127 | 0.058 / 0.068 / 0.068 | 0.112 / 0.130 / 0.130 | 0.055 / 0.057 / 0.057 | yes / yes / yes |
| C1 | 0.382 / 0.367 / 0.312 | 0.173 / 0.196 / 0.169 | 0.205 / 0.191 / 0.171 | 0.054 / 0.056 / 0.052 | yes / yes / yes |
| C2 | 0.393 / 0.382 / 0.321 | 0.172 / 0.190 / 0.161 | 0.193 / 0.178 / 0.157 | 0.050 / 0.051 / 0.045 | yes / yes / yes |
| F1 | 0.047 / 0.050 / 0.051 | 0.046 / 0.050 / 0.057 | 0.040 / 0.048 / 0.048 | 0.040 / 0.052 / 0.054 | no / no / no |
| F1A | 0.059 / 0.058 / 0.058 | 0.052 / 0.061 / 0.061 | 0.047 / 0.060 / 0.060 | 0.045 / 0.055 / 0.055 | no / no / no |
| G1 | 0.055 / 0.055 / 0.059 | 0.044 / 0.057 / 0.056 | 0.042 / 0.050 / 0.049 | 0.042 / 0.052 / 0.053 | no / no / no |
| G2 | 0.062 / 0.063 / 0.062 | 0.043 / 0.049 / 0.048 | 0.045 / 0.050 / 0.045 | 0.046 / 0.046 / 0.042 | no / no / no |
| F2 | 0.090 / 0.094 / 0.082 | 0.048 / 0.052 / 0.056 | 0.098 / 0.112 / 0.102 | 0.048 / 0.054 / 0.053 | yes / yes / yes |
| ES | 0.049 / 0.045 / 0.051 | 0.063 / 0.073 / 0.065 | 0.049 / 0.063 / 0.058 | 0.050 / 0.057 / 0.061 | no / no / no |
| EA | 0.049 / 0.049 / 0.050 | 0.057 / 0.057 / 0.061 | 0.050 / 0.063 / 0.060 | 0.066 / 0.061 / 0.049 | no / no / no |
| A | 0.416 / 0.411 / 0.342 | 0.195 / 0.210 / 0.183 | 0.222 / 0.193 / 0.165 | 0.051 / 0.063 / 0.059 | yes / yes / yes |
| DA | 0.509 / 0.515 / 0.515 | 0.245 / 0.276 / 0.276 | 0.256 / 0.229 / 0.229 | 0.064 / 0.065 / 0.065 | yes / yes / yes |
| R | 0.107 / 0.119 / 0.119 | 0.053 / 0.077 / 0.077 | 0.159 / 0.167 / 0.167 | 0.075 / 0.069 / 0.069 | yes / yes / yes |

Table: Null rejection in the prognostic cells, 1,000 trials per cell, shown as T1 / T2 / T5, with the prognostic flag (reproduced from the decision screens)

In T5, analyses S, DS, C1, C2, F2, A, DA and R are flagged, as in T1 and
T2. The largest values are 0.515 for DA and 0.342 for A in the constant
natural-course cell. Their MCSE is 0.016 and 0.015. The analyses F1, G1,
G2, ES and EA are not flagged. Their largest prognostic values in T5 are
0.057, 0.059, 0.062, 0.065 and 0.061. The assumed half-life changes the
prognostic rates of three flagged analyses. In the constant
natural-course cell the rate falls from 0.411 to 0.342 for A, from 0.367
to 0.312 for C1 and from 0.382 to 0.321 for C2. The paired differences
are $-0.069$, $-0.055$ and $-0.061$, with SE 0.008. The differences in the
placebo and growing natural-course cells are $-0.028$ to $-0.020$ and
$-0.029$ to $-0.027$, with SE 0.004 to 0.007 (reproduced, `d07-extra.R`).
All three analyses remain flagged. For S the paired difference in the
constant cell is $-0.006$ with SE 0.005. We did not investigate the cause.

The next table gives the largest single null cell of each analysis.

| Analysis | T1 | T2 | T5 |
|---|---|---|---|
| S | 0.059 (dropout-MCAR) | 0.061 (N35) | 0.059 (thalf0) |
| DS | 0.068 (dropout-MCAR) | 0.067 (weibull0.5) | 0.067 (weibull0.5) |
| C1 | 0.069 (N35) | 0.065 (meas-error) | 0.061 (thalf0) |
| C2 | 0.066 (N35) | 0.055 (meas-error) | 0.059 (thalf0) |
| F1 | 0.062 (curve-C07) | 0.064 (thalf0) | 0.062 (meas-error) |
| F1A | 0.073 (thalf1) | 0.078 (weibull0.5) | 0.078 (weibull0.5) |
| G1 | 0.060 (curve-C07) | 0.062 (meas-error) | 0.065 (weibull0.5) |
| G2 | 0.066 (curve-C07) | 0.062 (weibull0.5) | 0.069 (weibull0.5) |
| F2 | 0.059 (dropout-MCAR) | 0.060 (N35) | 0.059 (thalf0) |
| ES | 0.059 (curve-C07) | 0.060 (weibull0.5) | 0.059 (meas-error) |
| EA | 0.070 (N35) | 0.076 (N35) | 0.073 (N35) |
| A | 0.087 (N35) | 0.084 (N35) | 0.082 (N35) |
| DA | 0.103 (N35) | 0.093 (N35) | 0.093 (N35) |
| R | 0.081 (N35) | 0.084 (N35) | 0.084 (N35) |

Table: Largest non-prognostic null cell by analysis, 1,000 trials per cell (reproduced from the decision screens)

#### 3.7.3 Sensitivity

Every analysis has a monotone size-adjusted power curve in both
constructs in T5, so the sensitivity screen removes none.

| Analysis | Steepness T1 / T2 / T5 | Detectable coupling T1 / T2 / T5 |
|---|---|---|
| S | 2.32 / 2.35 / 2.37 | 0.446 / 0.433 / 0.435 |
| DS | 2.21 / 2.33 / 2.33 | not reached / 0.433 / 0.433 |
| C1 | 2.49 / 2.85 / 2.80 | 0.403 / 0.387 / 0.396 |
| C2 | 2.65 / 2.80 / 2.81 | 0.403 / 0.394 / 0.397 |
| F1 | 1.80 / 2.09 / 1.97 | not reached / not reached / not reached |
| F1A | 1.67 / 1.92 / 1.92 | not reached / not reached / not reached |
| G1 | 1.72 / 2.07 / 2.05 | not reached / not reached / not reached |
| G2 | 1.75 / 1.95 / 2.09 | not reached / not reached / not reached |
| F2 | 2.36 / 2.21 / 2.33 | not reached / 0.439 / 0.439 |
| ES | 1.71 / 1.63 / 1.88 | not reached / not reached / not reached |
| EA | 1.48 / 1.64 / 1.71 | not reached / not reached / not reached |
| A | 2.48 / 2.48 / 2.40 | 0.430 / 0.406 / 0.416 |
| DA | 2.25 / 2.53 / 2.53 | 0.434 / 0.412 / 0.412 |
| R | 1.76 / 2.04 / 2.04 | not reached / not reached / not reached |

Table: Steepness between $c_{bm} = 0.15$ and 0.30 and smallest coupling reaching size-adjusted power 0.80, AR(1) curve (reproduced from the decision sensitivity files)

The robust analyses remain flatter. In T5 their steepness is 1.71 for EA to
2.09 for G2, against 2.33 to 2.37 for S, DS and F2 and 2.80 for C1. None of
F1, G1, G2, ES or EA reaches power 0.80 on the grid.

#### 3.7.4 Power, cell by cell

The tables give size-adjusted power at each of the 26 alternative cells.
Each value has 500 trials and MCSE 0.020 to 0.022 near 0.4 to 0.5.
Power in a prognostic cell is size-adjusted and is not the power that a
trial would see for a flagged analysis.

| Cell | S, T1 | S, T2 | S, T5 | F1, T1 | F1, T2 | F1, T5 |
|---|---|---|---|---|---|---|
| curve-C07, -0.300 | 0.450 | 0.468 | 0.456 | 0.352 | 0.410 | 0.416 |
| curve-C07, 0.075 | 0.084 | 0.068 | 0.076 | 0.064 | 0.072 | 0.076 |
| curve-C07, 0.150 | 0.166 | 0.152 | 0.152 | 0.094 | 0.134 | 0.138 |
| curve-C07, 0.225 | 0.302 | 0.268 | 0.266 | 0.226 | 0.244 | 0.246 |
| curve-C07, 0.300 | 0.514 | 0.504 | 0.508 | 0.364 | 0.448 | 0.434 |
| curve-C07, 0.375 | 0.668 | 0.648 | 0.638 | 0.540 | 0.606 | 0.578 |
| curve-C07, 0.450 | 0.808 | 0.846 | 0.840 | 0.672 | 0.788 | 0.760 |
| curve-CS, -0.200 | 0.320 | 0.330 | 0.344 | 0.316 | 0.332 | 0.330 |
| curve-CS, 0.050 | 0.068 | 0.058 | 0.060 | 0.066 | 0.058 | 0.062 |
| curve-CS, 0.100 | 0.112 | 0.130 | 0.138 | 0.100 | 0.106 | 0.102 |
| curve-CS, 0.150 | 0.260 | 0.232 | 0.242 | 0.230 | 0.212 | 0.244 |
| curve-CS, 0.200 | 0.370 | 0.414 | 0.430 | 0.364 | 0.380 | 0.388 |
| curve-CS, 0.250 | 0.554 | 0.490 | 0.498 | 0.522 | 0.510 | 0.498 |
| N150, 0.300 | 0.828 | 0.840 | 0.824 | 0.748 | 0.758 | 0.726 |
| N35, 0.300 | 0.222 | 0.258 | 0.248 | 0.192 | 0.208 | 0.208 |
| dropout-MAR, 0.300 | 0.418 | 0.458 | 0.442 | 0.382 | 0.344 | 0.372 |
| dropout-MCAR, 0.300 | 0.426 | 0.446 | 0.450 | 0.378 | 0.356 | 0.394 |
| meas-error, 0.300 | 0.400 | 0.396 | 0.416 | 0.318 | 0.282 | 0.254 |
| thalf0, 0.300 | 0.594 | 0.498 | 0.500 | 0.496 | 0.398 | 0.428 |
| thalf1, 0.300 | 0.388 | 0.374 | 0.358 | 0.272 | 0.274 | 0.268 |
| weibull0.5, 0.300 | 0.404 | 0.392 | 0.358 | 0.308 | 0.288 | 0.282 |
| weibull2, 0.300 | 0.588 | 0.494 | 0.544 | 0.504 | 0.498 | 0.482 |
| prog-BL, 0.300 | 0.444 | 0.490 | 0.478 | 0.396 | 0.416 | 0.418 |
| prog-PB, 0.300 | 0.652 | 0.586 | 0.584 | 0.446 | 0.398 | 0.384 |
| prog-TV-const, 0.300 | 0.606 | 0.598 | 0.606 | 0.482 | 0.456 | 0.446 |
| prog-TV-grow, 0.300 | 0.516 | 0.544 | 0.510 | 0.378 | 0.430 | 0.396 |

Table: Size-adjusted power of S and F1 by alternative cell, 500 trials per cell (reproduced from the decision power files)

| Cell | G1, T2 | G1, T5 | G2, T2 | G2, T5 | ES, T2 | ES, T5 | C1, T2 | C1, T5 |
|---|---|---|---|---|---|---|---|---|
| curve-C07, -0.300 | 0.382 | 0.406 | 0.406 | 0.430 | 0.382 | 0.396 | 0.580 | 0.582 |
| curve-C07, 0.075 | 0.058 | 0.066 | 0.070 | 0.070 | 0.064 | 0.070 | 0.096 | 0.112 |
| curve-C07, 0.150 | 0.116 | 0.120 | 0.144 | 0.136 | 0.132 | 0.130 | 0.184 | 0.178 |
| curve-C07, 0.225 | 0.240 | 0.244 | 0.248 | 0.256 | 0.202 | 0.220 | 0.356 | 0.342 |
| curve-C07, 0.300 | 0.426 | 0.428 | 0.436 | 0.450 | 0.376 | 0.412 | 0.612 | 0.598 |
| curve-C07, 0.375 | 0.580 | 0.572 | 0.586 | 0.578 | 0.532 | 0.542 | 0.774 | 0.752 |
| curve-C07, 0.450 | 0.760 | 0.772 | 0.762 | 0.762 | 0.738 | 0.726 | 0.938 | 0.926 |
| curve-CS, -0.200 | 0.376 | 0.336 | 0.422 | 0.380 | 0.444 | 0.432 | 0.436 | 0.410 |
| curve-CS, 0.050 | 0.072 | 0.058 | 0.082 | 0.076 | 0.062 | 0.060 | 0.062 | 0.056 |
| curve-CS, 0.100 | 0.116 | 0.104 | 0.112 | 0.106 | 0.168 | 0.142 | 0.152 | 0.122 |
| curve-CS, 0.150 | 0.252 | 0.248 | 0.272 | 0.260 | 0.320 | 0.310 | 0.298 | 0.272 |
| curve-CS, 0.200 | 0.416 | 0.390 | 0.430 | 0.420 | 0.506 | 0.492 | 0.498 | 0.490 |
| curve-CS, 0.250 | 0.536 | 0.506 | 0.572 | 0.546 | 0.602 | 0.576 | 0.624 | 0.594 |
| N150, 0.300 | 0.758 | 0.740 | 0.766 | 0.750 | 0.746 | 0.744 | 0.906 | 0.904 |
| N35, 0.300 | 0.218 | 0.242 | 0.260 | 0.258 | 0.188 | 0.196 | 0.360 | 0.328 |
| dropout-MAR, 0.300 | 0.360 | 0.360 | 0.336 | 0.316 | 0.356 | 0.340 | 0.508 | 0.512 |
| dropout-MCAR, 0.300 | 0.370 | 0.388 | 0.388 | 0.384 | 0.352 | 0.340 | 0.556 | 0.538 |
| meas-error, 0.300 | 0.258 | 0.266 | 0.280 | 0.286 | 0.286 | 0.280 | 0.462 | 0.460 |
| thalf0, 0.300 | 0.424 | 0.442 | 0.460 | 0.476 | 0.428 | 0.444 | 0.556 | 0.568 |
| thalf1, 0.300 | 0.278 | 0.268 | 0.288 | 0.272 | 0.276 | 0.246 | 0.454 | 0.418 |
| weibull0.5, 0.300 | 0.304 | 0.296 | 0.318 | 0.300 | 0.262 | 0.278 | 0.522 | 0.484 |
| weibull2, 0.300 | 0.510 | 0.522 | 0.488 | 0.484 | 0.466 | 0.472 | 0.666 | 0.656 |
| prog-BL, 0.300 | 0.428 | 0.422 | 0.450 | 0.464 | 0.406 | 0.386 | 0.582 | 0.574 |
| prog-PB, 0.300 | 0.396 | 0.408 | 0.404 | 0.392 | 0.448 | 0.460 | 0.746 | 0.744 |
| prog-TV-const, 0.300 | 0.494 | 0.476 | 0.504 | 0.484 | 0.402 | 0.378 | 0.752 | 0.734 |
| prog-TV-grow, 0.300 | 0.490 | 0.458 | 0.528 | 0.496 | 0.206 | 0.196 | 0.684 | 0.674 |

Table: Size-adjusted power of G1, G2, ES and C1 by alternative cell, 500 trials per cell, T2 and T5 (reproduced from the decision power files)

At the AR(1) reference cell with $c_{bm} = 0.30$, S has 0.514, 0.504 and 0.508 and F1 has
0.364, 0.448 and 0.434 in T1, T2 and T5. Under compound symmetry at $c_{bm} = 0.25$ the
values for S are 0.554, 0.490 and 0.498, and for F1 are 0.522, 0.510 and
0.498. Among the six analyses of the tables, C1 has the highest T5 power in 21
of 26 cells. ES has the highest in four cells of the compound symmetry curve
and G2 in one. C1 is flagged.

Changing the assumed half-life from 0.5 to 0.2 week changes size-adjusted
power by at most 0.050 for S and 0.038 for F1 in any non-prognostic cell. The
maxima are 0.040 for G1, 0.042 for G2 and 0.036 for ES. The mean change over
the 22 cells lies between $-0.006$ and $+0.001$ for these five analyses. The changes of
raw power are at most 0.044. A paired comparison on identical trials has a
smaller standard error than the 0.020 to 0.022 of a single cell. The size
adjustment adds noise. We read the changes as Monte Carlo variation. They give
no evidence that 0.2 week lowers or raises the power of F1 against 0.5 week in
these cells (reproduced, `d07-extra.R`).

#### 3.7.5 Selection

The next table gives the maximin shortfall of the analyses that survive.

| Analysis | Non-prognostic, T1 | T2 | T5 | All cells, T1 | T2 | T5 |
|---|---|---|---|---|---|---|
| C1 | 0.034 | 0.032 | 0.038 | 0.064 | 0.032 | 0.038 |
| C2 | 0.040 | 0.022 | 0.024 | 0.040 | 0.058 | 0.046 |
| S | 0.144 | 0.172 | 0.146 | 0.220 | 0.172 | 0.192 |
| F2 | 0.160 | 0.164 | 0.176 | 0.244 | 0.208 | 0.218 |
| DS | 0.182 | fails size | fails size | 0.214 | fails size | fails size |
| G2 | 0.232 | 0.214 | 0.204 | 0.312 | 0.342 | 0.352 |
| F1 | 0.242 | 0.240 | 0.222 | 0.358 | 0.348 | 0.360 |
| G1 | 0.252 | 0.236 | 0.210 | 0.308 | 0.350 | 0.336 |
| ES | 0.278 | 0.266 | 0.226 | 0.544 | 0.498 | 0.506 |
| EA | 0.318 | fails size | fails size | 0.528 | fails size | fails size |

Table: Maximin shortfall in size-adjusted power over the non-prognostic alternative cells (22) and over all alternative cells (26) (reproduced from the decision maximin files). The survivor set differs by run, because DS and EA survive in T1 only.

In T5 the survivors are S, C1, C2, ES, F1, F2, G1 and G2. Among the
unflagged survivors the order over non-prognostic cells is G2 0.204, G1
0.210, F1 0.222 and ES 0.226. G2 leads F1 by 0.018, inside the margin of
0.02, so the rule's tie-break by fewer covariance parameters selects F1.
In T2 the lead of G2 was 0.026, outside the margin. In T1 it was 0.010.
Over all cells the order in T5 is G1 0.336, G2 0.352 and F1 0.360. Neither
the shortfalls nor the survivor sets are comparable without caution,
because the best power in each cell is taken over the survivors of that
run. Decision 5 remains open and we do not select a run.

The next table gives the paired McNemar comparisons on size-adjusted
rejections. Each cell reports the number of the 22 non-prognostic
alternative cells in which the first-named analysis is significantly lower
and significantly higher at 0.05.

| Comparison | T1, lower / higher | T2 | T5 |
|---|---|---|---|
| F1 against S | 13 / 0 | 12 / 0 | 14 / 0 |
| F1 against DS | 15 / 0 | 12 / 3 | 13 / 4 |
| ES against S | 15 / 3 | 14 / 5 | 15 / 4 |
| C1 against S | 0 / 20 | 0 / 20 | 0 / 18 |
| G1 against F1 | 1 / 4 | 5 / 5 | 1 / 2 |
| G2 against F1 | 0 / 5 | 0 / 9 | 1 / 7 |
| G1 against G2 | 2 / 0 | 5 / 0 | 5 / 2 |

Table: McNemar comparisons over 22 non-prognostic alternative cells (reproduced, `d07-mcnemar.R`). The T1 and T2 counts for F1 against S and DS, ES against S and C1 against S reproduce the counts of `docs/47` and `docs/46`.

In T5, F1 is significantly lower than S in 14 cells and higher in none. It
is lower than DS in 13 and higher in 4. The analysis G2 is higher than F1
in 7 cells and lower in 1. We report the last count without
interpretation. `docs/47` did not compare F1 with G1 or G2 cell by cell.

#### 3.7.6 The F1 power deficit against S

Referee review of D6 cited `docs/47` lines 679 to 690. They state that the
power of F1 against S at the AR(1) reference cell is 11% lower in the
anchored rerun and 29% lower in the stored run. The same lines give F1's typical deficit as 17% in the stored run and 12%
in the rerun. Part of the 29% is plausibly Monte Carlo error in one cell
of 500 trials. We checked
this against T5 with the cells above.

| Quantity | T1 | T2 | T5 |
|---|---|---|---|
| F1 / S size-adjusted power, AR(1), $c_{bm} = 0.30$ | 0.708 | 0.889 | 0.854 |
| Deficit at that cell | 29.2% | 11.1% | 14.6% |
| Mean F1 / S size-adjusted power, 20 cells | 0.831 | 0.877 | 0.875 |
| Mean deficit, 20 cells | 16.9% | 12.3% | 12.5% |
| Mean F1 / S raw power, 20 cells | 0.886 | 0.877 | 0.876 |
| F1 / S raw power, AR(1), $c_{bm} = 0.30$ | 0.807 | 0.838 | 0.794 |
| Cells with F1 below S, of 26 | 26 | 21 | 22 |

Table: Power of F1 relative to S, 20 non-prognostic alternative cells with $c_{bm} > 0$ unless stated (reproduced, `d07-compare.R` and `d07-raw.R`). The ratio at one cell has delta-method SE about 0.05 to 0.06 if S and F1 were independent, and the true SE is smaller because the analyses are paired.

The check supports the reconciliation of `docs/47`, and it adds three
points.

1. The 20-cell mean ratios reproduce the rounded values of `docs/47`,
   0.83 and 0.88. The three-digit values 0.831 and 0.877 are ours. T5 gives 0.875. The mean deficit of F1 is 12.5% at an assumed
   half-life of 0.2 week and 12.3% at 0.5 week.
2. T5 does not test the Monte Carlo explanation of the 29%. It uses the
   trials of T2, so it cannot serve as an independent replicate of either
   T1 or T2. Evidence that is independent of T2 comes from T3, the fresh
   trials, where F1 has 13% less size-adjusted power than S at the AR(1)
   cell (pooled, 2,000 trials per cell). The raw ratio of F1 to S at that
   cell in T3 is 0.832 and the mean raw ratio over 20 cells is 0.891
   (inspected, `summary-full-extra4-anchored.csv`). In T4 the mean raw ratio
   is 0.913.
3. The raw power of F1 relative to S is nearly the same across regimes,
   0.886, 0.877 and 0.876 for T1, T2 and T5. The lower stored size-adjusted
   mean, 0.831, and the 29% at one cell follow the size adjustment. In T1,
   F1 rejects 0.062 of the 1,000 null trials in the AR(1) null cell and S
   rejects 0.049. The 1.7 MCSE excess of F1 moves its critical value and
   lowers its size-adjusted power from 0.410 to 0.364 at that cell. In T2
   and T5, F1 rejects 0.048 and 0.045 in that cell. The raw deficit at the
   cell is 19.3%, 16.2% and 20.6% in T1, T2 and T5. The stored 29% is
   therefore consistent with Monte Carlo error in the null cell as well as
   in the alternative cell. This is a derived reading from stored values
   and is not a separate test.

The worst individual F1 to S ratios in T5 are 0.611 at the measurement error
cell and 0.739 at $c_{bm} = 0.10$ under compound symmetry. The latter has power 0.102
against 0.138 and rests on a power near 0.1 with MCSE 0.013. The cell ratios
in T5 range from 0.611 to 1.033 over the 20 cells. A sample-size plan for F1
has to state which regime's deficit it assumes. The mean deficit over 20 cells
is 16.9% in T1, 12.3% in T2 and 12.5% in T5. The deficit at the AR(1)
reference cell is 29.2%, 11.1% and 14.6%. The choice among the regimes is
decision 5, which is open. We do not say which regime a plan should use.

### 3.8 The dropout table

The stress test includes two dropout cells at $c_{bm} = 0.30$ with
$N = 70$. Dropout is 20% monotone, completely at random in the first and at
random given the previous observed score in the second. The next table
gives the unadjusted rejection rate, which is the power that a trial would
observe. Each value rests on 500 trials with MCSE 0.020 to 0.022.

| Dropout | F1, T1 | F1, T2 | F1, T5 | S, T1 | S, T2 | S, T5 |
|---|---|---|---|---|---|---|
| none (base cell) | 0.410 | 0.424 | 0.408 | 0.508 | 0.506 | 0.514 |
| MCAR, 20% | 0.382 | 0.352 | 0.364 | 0.466 | 0.454 | 0.436 |
| MAR, 20% | 0.366 | 0.318 | 0.318 | 0.436 | 0.418 | 0.390 |

Table: Raw power at $c_{bm} = 0.30$ by dropout mechanism, 500 trials, regimes T1, T2 and T5 (reproduced from the decision power files, where a failed fit counts as a non-rejection)

The anchored rerun T2 gives F1 0.424 with no dropout, 0.352 under MCAR and
0.319 under MAR. For S it gives 0.499, 0.455 and 0.418 in `series/ch13`.
The MCSE is about 0.021. The relative loss of F1 is 17.0% under MCAR and
24.8% under MAR. For S, using the value 0.506 of the summary file, the
losses are 10.1% and 17.4% in T2. The difference between 0.424 and 0.352
is 0.072 with SE about 0.031 for two independent cells of 500 trials,
which is 2.3 SE. For MAR the difference is 0.105, or 3.5 SE (derived).

The value 0.499 for S without dropout does not appear in the summary file
of T2. The base-cell value there is 0.506. The decision files give 0.506
as well. We list the discrepancy among the open items. We do not know the
source of 0.499. T3 gives 0.497 for S at that cell, with 1,500 trials.

The table that follows gives size-adjusted power.

| Dropout | F1, T1 | F1, T2 | F1, T5 | S, T1 | S, T2 | S, T5 |
|---|---|---|---|---|---|---|
| none (base cell) | 0.364 | 0.448 | 0.434 | 0.514 | 0.504 | 0.508 |
| MCAR, 20% | 0.378 | 0.356 | 0.394 | 0.426 | 0.446 | 0.450 |
| MAR, 20% | 0.382 | 0.344 | 0.372 | 0.418 | 0.458 | 0.442 |

Table: Size-adjusted power at $c_{bm} = 0.30$ by dropout mechanism, 500 trials, regimes T1, T2 and T5 (reproduced from the decision power files)

The two readings differ. Raw power falls under dropout for F1 in every
regime. Size-adjusted power of F1 in T1 is 0.364 with no dropout, 0.378
under MCAR and 0.382 under MAR. It does not fall in T1. The size adjustment uses a critical value from
each cell's own 1,000 null trials, which can mask a loss of raw power
(inferred). The raw reading is the quantity of interest for a
trial, since a trial does not size-adjust. In T1 the raw power of F1 is
0.410, 0.382 and 0.366.

The explanation in `series/ch13` for the larger loss under MAR is that
participants with higher scores, whose data are most informative, drop
out. This is a plausible account. It was not tested. The same chapter
calls S the symptom-only analysis, and that description is wrong. S is the
random-intercept model with `corCAR1` residuals and CR2 variance, and it
uses the biomarker contrast. The stress test did not quantify the
selection effect of Paper 09, nor the bias of $\hat\beta_{bm:D}$ under
dropout. Both remain open.

### 3.9 The configuration study of docs/36

#### 3.9.1 Design

`docs/36` Section 6 tests three adjustments to the published
data-generating process and a fourth choice, separability. Section 6 of
`docs/36` simulates the generator and does not compare analysis methods.
It supplies the ceilings that the covariance study and the stress test
assume, and it motivates the `corCAR1` analysis. We therefore report it
here as evidence.

Six configurations were simulated with everything else held at the
published values, namely $\rho = 0.8$, $c_1 = 0.2$, $c_\times = 0.1$, the
published Gompertz means and standard deviations, and $N = 70$ with the
published allocation. The grid crossed $c_{bm} \in \{0, 0.25, 0.3, 0.6\}$
with $t_{1/2} \in \{0, 0.1, 0.2, 0.5, 1\}$ weeks, with 500 replicates per
cell. The MCSE is about 0.022 on power near 0.5 and 0.010 on a Type I error
of 0.05. Cells whose matrix is not positive definite were skipped, 51 of
360, exactly those predicted by the ceilings. Each replicate was analyzed
by the published model and by the same model with `corCAR1` residuals.
All 309,000 fits converged (verified, `docs/36` Section 6.8).

| Configuration | Within-factor correlation | Cross-factor block | Coupling | Moderation |
|---|---|---|---|---|
| A, published | compound symmetry | constant $c_\times$ | step | covariance |
| B, adjustment 1 | AR(1) | decaying $c_\times\rho^{\lvert w_t - w_s\rvert}$ | step | covariance |
| F, adjustments 1 and 2 | AR(1) | `covar`, decaying | graded | covariance |
| C, adjustments 1 and 2 | AR(1) | separable $K \otimes A$ | graded | covariance |
| D, adjustment 3 | compound symmetry | not applicable | not applicable | mean |
| E | separable AR(1) | separable | not applicable | mean |

Table: The six configurations (inspected, `docs/36` Section 6.5 and Appendix A.6). The stress test uses the separable AR(1) construct of configuration C at $\rho = 0.7$, labeled C07 in the covariance study (inferred from `docs/45` and `docs/46`).

The carryover on the mean is anchored. An earlier run with the published
recursion and the same seeds gave every quoted value within 0.01, paired
by cell (verified, `docs/36`). Configuration F was run after A to E with
its own seeds.

#### 3.9.2 Ceilings and repair counts

The response block is valid for every configuration examined. Its
smallest eigenvalue is 0.100 for A. It is 0.153 or 0.010 for B and F in
the designs without and with weekly visits. It is 0.225 or 0.097 for C
and E (verified, `docs/36` Section 6.5). Every failure is therefore a
ceiling failure. The ceiling is the largest $c_{bm}$ that the matrix of a
path can hold. A path fails the published positive-definiteness test if
and only if $c_{bm}$ exceeds its ceiling, for all 504 matrices counted.

| Configuration | Design | $t_{1/2} = 0$ | 0.1 | 0.2 | 0.5 | 1 |
|---|---|---|---|---|---|---|
| A | Hybrid | 0.256 | 0.893 | 0.893 | 0.893 | 0.893 |
| A | CO | 0.256 | 0.256 | 0.256 | 0.256 | 0.256 |
| B | Hybrid | 0.291 | 0.595 | 0.595 | 0.595 | 0.595 |
| B | CO | 0.627 | 0.576 | 0.576 | 0.576 | 0.576 |
| F | Hybrid | 0.291 | 0.291 | 0.302 | 0.386 | 0.486 |
| F | CO | 0.627 | 0.627 | 0.627 | 0.627 | 0.627 |
| C | Hybrid | 0.440 | 0.440 | 0.446 | 0.491 | 0.544 |
| C | CO | 0.637 | 0.637 | 0.637 | 0.637 | 0.637 |

Table: Ceilings on $c_{bm}$ at $\rho = 0.8$, minimum over paths (verified, `docs/36` Section 6.5). Configurations D and E have no ceiling. The full table also covers OL and OL+BDC.

The ceilings are derived quantities and carry no Monte Carlo error. The
high ceilings of configuration A at $t_{1/2} > 0$ are cells that have no
signal. The step rule keeps the coupling constant after first exposure, so
no on-drug against off-drug contrast remains. At the project's
$\rho = 0.7$ with no carryover the separable ceiling is 0.480 in Hybrid
on path A and 0.491 on path C. It is 0.474 in OL+BDC. The chosen
$c_{bm} = 0.45$ lies below these values (inspected, `docs/36` Section 6.5). The value
$c_{bm} = 0.6$ exceeds every covariance ceiling in Hybrid and OL+BDC.

| Configuration | Published grid, $c_{bm}$ 0.3 and 0.6 | Common grid, $c_{bm}$ 0.25 and 0.3 |
|---|---|---|
| Published code at commit 58b32a9 | 20/54 (37%) | 12/90 (13%) |
| B, AR(1) | 26/54 (48%) | 3/90 (3%) |
| F, AR(1) and graded, `covar` | 26/54 (48%) | 5/90 (6%) |
| C, AR(1) and graded, separable | 21/54 (39%) | 0/90 (0%) |
| D, mean moderation | 0/54 | 0/90 |
| E, separable AR(1) and mean moderation | 0/54 | 0/90 |

Table: Matrices that the published code would repair silently, by configuration and grid (verified, `docs/36` Section 6.5). A fresh run of the published code on the Figure 4 grid logged the same 20 repairs.

The repair counts are counts of matrices and carry no sampling error.

#### 3.9.3 Type I error and the choice of analysis

With AR(1) data the published analysis rejects a true null too often. The
Type I error is 0.14 to 0.23 in CO and 0.05 to 0.11 in Hybrid and OL+BDC
for configurations B, C, E and F. In CO under the compound-symmetry
configurations A and D it is 0.03 to 0.06. With `corCAR1` residuals the
Type I error in the AR(1) configurations falls to 0.02 to 0.09. F is the
most conservative in Hybrid and OL+BDC, at 0.016 to 0.052 (verified,
`docs/36` Section 6.8). Each cell has 500 null replicates, so MCSE is
0.010. The covariance study of Section 3.2 then shows the same failure
for the compound-symmetry model in CO, with 0.158 at its worst cell.

One pattern is not explained. In OL+BDC the compound-symmetry
configurations run at 0.06 to 0.11 under the published analysis and 0.06
to 0.10 under `corCAR1`. The cause was not investigated (`docs/36`).

#### 3.9.4 Power

The next table gives nominal Hybrid power under the `corCAR1` analysis.
Each value rests on 500 replicates, so MCSE is 0.022 near 0.5.

| Configuration | $c_{bm}$ | $t_{1/2} = 0$ | 0.1 | 0.2 | 0.5 | 1 |
|---|---|---|---|---|---|---|
| A, published | 0.25 | 0.59 | 0.08 | 0.08 | 0.09 | 0.10 |
| B, AR(1) | 0.25 | 0.44 | 0.06 | 0.06 | 0.06 | 0.06 |
| F | 0.25 | 0.43 | 0.41 | 0.44 | 0.36 | 0.23 |
| F | 0.30 | infeasible | infeasible | 0.59 | 0.46 | 0.34 |
| C | 0.25 | 0.51 | 0.48 | 0.52 | 0.41 | 0.28 |
| C | 0.30 | 0.69 | 0.70 | 0.72 | 0.55 | 0.36 |
| D, mean moderation | 0.30 | 0.78 | 0.75 | 0.74 | 0.77 | 0.73 |
| E | 0.30 | 0.67 | 0.65 | 0.67 | 0.66 | 0.65 |

Table: Nominal power in the Hybrid design, `corCAR1` analysis (verified, `docs/36` Section 6.8)

Five findings follow, and they are the reason the stress test uses
graded coupling.

1. AR(1) alone does not help. Configuration B collapses as A does, to 0.06
   at $t_{1/2} = 0.1$, because it keeps the step rule.
2. Graded coupling removes the loss of power. Under C at $c_{bm} = 0.3$, power at
   $t_{1/2} = 0.1$ and 0.2 equals power without carryover, 0.69, 0.70 and
   0.72. It then declines to 0.55 at 0.5 week and 0.36 at 1 week. The
   decline is genuine and not artifactual, because a binary on-drug
   indicator codes the carried interaction as absent. The estimate
   attenuates from $-0.16$ to $-0.11$.
3. Mean moderation is flat. D and E show no loss at any half-life.
4. The response structure matters in CO. Power at $c_{bm} = 0.3$ is 0.85
   under D and 0.44 under E. The two differ only in compound symmetry
   against separable AR(1) responses. In Hybrid the values are 0.78 and
   0.67.
5. Separability changes feasibility and not power. Against each cell's own
   null, C and F are within 0.042 of each other in every Hybrid cell. C
   0.52, 0.50, 0.53, 0.37 and 0.29 compare with F 0.56, 0.47, 0.51, 0.35
   and 0.27. The difference of nominal power, 0.04 to 0.08 at
   $c_{bm} = 0.25$, is 1 to 2.5 standard errors of a difference of 0.031.
   Most of it arises from the more conservative test of F.

Size adjustment moves nominal power by up to 0.15. In configuration A,
Hybrid, with no carryover, nominal power is 0.59 and adjusted power is
0.74, with a Type I error of 0.032 (verified, `docs/36`). The five
findings hold after adjustment.

The covariance study of Section 3.2 and the stress test of Sections 3.4
to 3.7 therefore rest on a generator whose two defects of the published
process are removed. The remaining difference between the stored run and
the refined process is the carryover form and the allocation. D2 and D3
hold the generator itself.

### 3.10 The F-family and how its names enter this document

`docs/57` names the analyses that choose the half-life from the data. We
use these names only to locate the stress-test analysis F1A and to point
to D8. The glossary follows.

| Name | Meaning | Source |
|---|---|---|
| F1 | F1 at a fixed half-life, 0.5 week in the stored runs and 0.2 week by policy | `docs/57` |
| F1A | Half-life chosen by AIC with the interaction in the model, tested as if fixed | `docs/57` |
| F1A0 | Half-life chosen by ML without the interaction term, then REML refit of F1 | `docs/57` |
| F1B | Bootstrap calibration of F1 at a fixed half-life | `docs/57` |
| F1AB | Bootstrap calibration of F1A | `docs/57` |
| F1A0B | Bootstrap calibration of F1A0, the primary data-driven candidate and provisional | `docs/57` |

Table: Names of the F-family (inspected, `docs/57` Sections 4 and 7)

Two sources report the power of F1A0B differently, and we leave them
unreconciled. `docs/57` Section 8 reports that F1A0B rejects 0.050 pooled
over 12 non-prognostic null cells. Its mean size-adjusted power is 0.395
against 0.388 for F1 fixed at 0.5 week. At true $t_{1/2} = 2$ weeks and
$c_{bm} = 0.45$ it has 0.500 against 0.352, and its maximin shortfall is
0.076 against 0.148 (verified from `docs/57` Section 7, not reproduced by
us). The project guidelines summarize `docs/64` as finding no power advantage
of F1A0B over plain F1 and no Type I error inflation. A referee read of
`docs/64` Section 3 shows that the summary is incomplete. At true
$t_{1/2} = 2$ weeks, $c_{bm} = 0.25$ and $N = 70$, with 500 trials,
F1A0B has power 0.269 against 0.193 for F1. Its null rate in that cell is
0.060, and in the four prognostic pathways it is 0.028 to 0.032. At true
$t_{1/2} = 0.5$ week it shows no gain, with 0.477 against 0.513 in Hybrid
at $c_{bm} = 0.25$ and 0.844 against 0.849 in OL+BDC (inspected by the
referee, not by us). The direction at 2 weeks agrees with `docs/57`. The
two documents differ in cells, $N$, $c_{bm}$, replicates and the fixed
half-life of F1, which is 0.2 week in `docs/64` and 0.5 week in
`docs/57`. We do not reconcile them, in line with settled decision 2 of
`docs/96`. D8 holds the comparison by cell.

The stress-test analysis F1A is the AIC selection without calibration. It
fails size in all three runs, with 0.0572, 0.0592 and 0.0592 pooled. It
has no role as a recommended analysis.

### 3.11 Prognostic confounds in paper 02 jobs 28 and 30

`docs/96` Section 5.1 assigns `docs/65` to D7 for the paper 02 jobs 28
and 30. We quote its findings and did not recompute them (quoted,
`docs/65` Section 1).

1. Jobs 28 and 30 reported that every analysis specification lost 15 to 25
   points of power when a strong prognostic confound was added to the
   generator alongside the interaction.
2. At confound strength 0.6 on the placebo and constant natural-course
   pathways, and on baseline severity at $c_{bm} = 0.45$, the joint
   correlation matrix is not positive definite on every Hybrid path. Its
   smallest eigenvalue lies between $-0.11$ and $-0.85$.
3. The paper 02 drivers ran with silent repair enabled. The repair shrinks the
   population on-drug against off-drug slope contrast of the outcome on the
   biomarker. It falls from $-3.5$ to $-2.4$ on the placebo pathway. It falls from
   $-3.3$ to $-1.8$ on the constant natural-course pathway.
4. Three random-effects augmentations of analysis G9 in job 30 changed
   power by at most one point in every cell. No analysis can recover a
   signal that the generator did not produce.
5. At $c_{bm} = 0.45$ in Hybrid, the largest feasible placebo or constant
   natural-course coupling is 0.306 and the largest baseline-severity
   coupling is 0.496. At $c_{bm} = 0.30$ they are 0.451 and 0.815. A
   coupling of 0.6 on either of the first two pathways is infeasible at
   every $c_{bm}$.

The strength-0.6 power numbers of job 28 must not be cited as a confound
effect. Every valid cell, at strength 0.3, shows no power loss. The stress
test of Section 3.4 uses strength 0.3, which lies inside the ceiling at
$c_{bm} = 0.45$. This is inferred from the ceilings above.

## 4. Limitations

We list the limits of the evidence in this document.

1. **The studies are exploratory.** The protocol was amended after
   results were seen, twice in the case of `docs/46`. G1, G2 and F1A were
   added after the first decision. The decision rule has been changed from
   a rule with a symmetry screen and S as strawman to one without the
   screen and with DS as the strawman. None of the findings is
   confirmatory.
2. **The generator used in all runs is the published parameter set.**
   The responses, standard deviations and means come from the published
   Gompertz values. `docs/70` remediated the parameter set on 2026-11-02
   for other drivers. It lists the stress test and the power driver as
   unaffected. We did not audit that claim. A rerun on the remediated set
   is not available.
3. **One design.** The stress test fits the Hybrid design only. The
   covariance study fits Hybrid and CO. Results for OL and OL+BDC rest on
   `docs/36` ceilings alone.
4. **Monte Carlo error governs the selection.** The tie margin of 0.02 is
   smaller than the standard error of a maximin shortfall at 500 trials per
   cell. T3 gives paired bootstrap standard errors of 0.014 to 0.017 at
   2,000 trials per cell. The order of F1, G1 and G2 is not established.
5. **Regimes are not nested.** T1, T2 and T5 differ in carryover form,
   allocation and analysis half-life, in that order. T4 separates the
   allocation from the carryover form. Report 15 calls it the third
   reported run, and no document in `docs/` reports its values. We quote
   its pooled size, its raw power at the AR(1) base cell and its mean raw
   F1 to S ratio only.
6. **T5 is not at the policy grid.** The selection arms DS, DA and F1A
   used the driver grid $\{0, 0.25, 0.5, 1, 2\}$ and not
   $\{0, 0.2, 0.5, 1, 2\}$. Their T5 columns repeat T2. The T5 results for
   fixed analyses give the effect of a 0.2-week assumed half-life with the
   data fixed. They do not give the policy design.
7. **T5 files are untracked.** `docs/96` Section 8 records zeus jobs 83
   and 84 and mercury job 60. The decision outputs in
   `strawman-stress-th02/` come from our own local run of the decision
   script on 2026-12-12, and its log is a scratchpad file.
8. **T5 is not independent of T2.** It uses the same trials. It cannot
   test whether T2 differs from T1 by chance.
9. **The prognostic cells are chosen couplings.** The values 0.3 for each
   pathway are not estimated from trial data. Whether natural-course drift
   of this size occurs in the trials of interest is unknown. The
   conclusion that F1, G1, G2, ES and EA are robust holds for these
   mechanisms and no others.
10. **Size-adjusted power is not the power of a real trial.** Flagged
    analyses have no valid critical value, so their adjusted power is an
    upper reference and not an operating characteristic.
11. **Dropout is a single scenario.** Monotone dropout of 20% under two
    mechanisms was simulated at one $c_{bm}$, 500 trials. The estimand
    under dropout and the bias of $\hat\beta_{bm:D}$ were not examined.
12. **The covariance study used 250 alternative replicates.** The MCSE of
    a power value is up to 0.032. The recommendation of that study was
    superseded, and its mechanism claims for CR2 with an unstructured
    covariance are inferred.
13. **The pre-exposure coding was fixed in the driver, not in manuscript 02
    results.** We could not confirm that the manuscript 02 CO cells were
    rerun.

## 5. Mathematical annex

This annex records the quantities that we computed. The compendium holds
the derivations (CM) and we cite it by section.

### 5.1 Monte Carlo standard errors

For a rejection rate $\hat\pi = x/n$ the standard error is $\sqrt{\hat\pi(1 - \hat\pi)/n}$. At $\pi = 0.05$ it is 0.0069 for
$n = 1{,}000$, 0.0097 for 500 and 0.0138 for 250. For a pool of 11 cells of 1,000 it is
0.0021. For a pool of 8 cells of 500 it is 0.0034. Near $\pi = 0.5$ the values are
0.0158, 0.0224 and 0.0316 (CM, section 'Shared performance measures').

### 5.2 Paired differences

Two analyses fitted to the same trials have a paired difference
$\hat d = (c - b)/n$. Here $b$ counts trials rejected by the first
analysis only, and $c$ counts trials rejected by the second only. The
standard error is $\sqrt{b + c - (c - b)^2/n}/n$. We use it for the T5
against T2 columns in Section 3.7. The standard error is smaller than for
independent samples when the analyses agree.

### 5.3 Size-adjusted power

For analysis $a$ in a cell, let $q_a$ be the 0.05 quantile of its p-values
in the matching null cell. Its size-adjusted power is the proportion of
alternative p-values that fall at or below $q_a$. A failed fit counts as a
non-rejection. The null quantile has its own sampling error. The
adjusted power therefore has an MCSE larger than the binomial value
(CM, section 'Size, power screens and the selection criteria of the
stress test').

### 5.4 The McNemar comparison

For two analyses in one cell, let $n_{10}$ be the number of trials that
the first rejects and the second does not, after adjustment. Let $n_{01}$
be the reverse. The exact test refers $n_{10}$ to a binomial with
$n_{10} + n_{01}$ trials and probability 0.5. The comparison is
significant at 0.05, two-sided. The counts in Section 3.7.5 are numbers
of cells in which the exact test is significant in each direction.

### 5.5 Maximin shortfall

In cell $k$ let $P_a^{(k)}$ be the size-adjusted power of analysis $a$ and
let $P_{*}^{(k)}$ be the largest value among the survivors. The shortfall
is $P_{*}^{(k)} - P_a^{(k)}$. The maximin shortfall of $a$ is its largest
shortfall over the set of cells. The value depends on the survivor set,
because the survivors define $P_{*}^{(k)}$.

### 5.6 The variance ratio of compound symmetry under AR(1)

Section 3.2.4 gives the arithmetic. With $\rho = 0.7$ per week, visits at
2.5-week spacing within a block and 10 weeks between block centers, the
average within-block correlation is 0.272 and the between-block value
0.069. The mean over the 28 pairs is 0.156. The variance of the block
contrast under AR(1) is $2(1 + 3 \times 0.272)/4 - 2 \times 0.069 = 0.770$
and under compound symmetry it is $2(1 - 0.156)/4 = 0.422$. The ratio of
standard errors is $\sqrt{0.422/0.770} = 0.740$. The derivation neglects
the baseline row, time terms and the cross-component structure.

### 5.7 The ratio of two power values

For the ratio $r = \hat P_{F1}/\hat P_S$ of two independent proportions the
delta-method variance is
$r^2(\mathrm{Var}\hat P_{F1}/\hat P_{F1}^2 + \mathrm{Var}\hat P_S/\hat P_S^2)$.
With 500 trials and $\hat P$ near 0.4 to 0.5 this gives a standard error of
0.05 to 0.06 for $r$. The analyses are paired, so the true variance is
smaller. We report the independent value as an upper bound.

## 6. Reproduce

All paths are relative to the repository root unless stated. The scripts
written for this document are in `analysis/scripts/whitepaper-checks/` and are labeled `d07-*`.

| Table or section | Script | Output file | Run |
|---|---|---|---|
| 3.2 covariance study | `analysis/scripts/quick-sim/carryover-closed-form/08-covariance-study.R` | `docs/45` tables, not re-read | C1 (recursive, fixed) |
| 3.2.8, 3.2.9 | `.../09-*.R` and `.../10-dbc-preexposure-check.R` | `docs/45` Sections 7 and 8 | C2 and C4 |
| 3.4 to 3.6 stored | `.../11-strawman-stress-test.R`, `.../12-strawman-stress-decision.R` | `analysis/data/quick-sim/carryover-closed-form/strawman-stress/` | T1, T2 (jobs 15, 21, 22), T3 (job 37) |
| 3.6.3 | same driver, `--carryover anchored --allocation fixed --analysis-half-life 0.5`, tag `-anchored-fixed-ha0.5` (report 15) | `strawman-stress/summary-full-anchored-fixed-ha0.5.csv` | T4 |
| 3.7 rerun | same driver, default `--analysis-half-life 0.2` | `strawman-stress-th02/` | T5, zeus jobs 83 and 84, mercury job 60 (`docs/96` Section 8) |
| 3.9 | `docs/36` scripts `03-adjustment-ceilings.R`, `10-strawman-58b32a9.R`, `12-common-grid-contrast.R`, and for the power file `04-power-simulation.R` followed by `05-summarize-power.R`, all in `analysis/scripts/quick-sim/hendrickson-problems/` | `analysis/data/quick-sim/hendrickson-problems/power-sim/power-summary-reps500-car1-anchored.csv`, written by `05-summarize-power.R` (inspected) | H1 |

Table: Scripts and outputs

We ran the decision script on T5 on 2026-12-12 in a local session with
the following command. The log `run12.log` is a scratchpad file and not a
project record. The `decision-*.csv` files in `strawman-stress-th02/` are
untracked outputs of that run.

```
Rscript analysis/scripts/quick-sim/carryover-closed-form/\
12-strawman-stress-decision.R --strawman DS --no-symmetry \
  --with-extras --tag -anchored \
  --dir analysis/data/quick-sim/carryover-closed-form/strawman-stress-th02
```

The tables of Sections 3.5 to 3.8 were recomputed from the replicate files by
the scripts below. Each is stored as `analysis/scripts/whitepaper-checks/<name>.R`.
On 2026-12-12 we ran all seven from the repository root in the order
`d07-compare.R`, `d07-mcnemar.R`, `d07-tables2.R`, `d07-annex.R`, `d07-gen.R`,
`d07-extra.R` and `d07-raw.R`. Each exited with status 0. The files they wrote
to `analysis/data/whitepaper-checks/d07/out/` and `tables/` are byte identical
to the files that produced the tables of this document (verified by `diff -rq`).

| Script | Content | Output |
|---|---|---|
| `d07-compare.R` | pairing, pooled size, null cells, power cells, F1 to S ratios | `analysis/data/whitepaper-checks/d07/out/*.csv` |
| `d07-mcnemar.R` | McNemar counts | `analysis/data/whitepaper-checks/d07/out/mcnemar.csv` |
| `d07-tables2.R` | prognostic cells, maxima, maximin | console |
| `d07-raw.R` | raw-power ratios, T3 and T4 ratios | console |
| `d07-extra.R` | paired differences by half-life, prognostic cells | console |
| `d07-annex.R` | kappa derivation, MCSE helpers, T4 pooled size | console |
| `d07-gen.R` | markdown tables of Section 3.7 | `analysis/data/whitepaper-checks/d07/tables/*.md` |

The script `14-*` of the project hardcodes the stored folder and was not
run. No simulation was launched for this document.

## 7. Closing points

Four points follow from the evidence.

1. The size of the stress-test analyses is decided by the working
   covariance and its correction, and the power is decided by whether
   the analysis is robust to a prognostic biomarker. The 14 analyses split
   into eight that hold size and six that stay within the cap in every
   prognostic cell. One of the six, F1A, fails the size screen. F1, G1, G2 and ES are robust and nominal in each
   regime reported here.
2. The mean F1 power deficit against S over 20 cells is 16.9% in T1, 12.3% in
   T2 and 12.5% in T5. At the AR(1) reference cell it is 29.2%, 11.1% and
   14.6%. A sample-size plan has to state which regime it takes, and the
   choice is decision 5. The 0.2-week rerun shares trials with the anchored
   rerun, so it does not test the Monte Carlo explanation of the 29%. Fresh
   trials do, and they give 13% at that cell (T3, 2,000 trials per cell).
3. The choice between the stored and rerun numbers is decision 5 of
   `docs/96`, and it is open. We have placed the three regimes side by
   side. The cell, survivor and tie-break outcomes differ by regime, so
   the choice is not neutral for the selection of G2 or F1.
4. The grid and the D8 comparison need action. A rerun of the selection
   arms at the policy grid $\{0, 0.2, 0.5, 1, 2\}$ would give T5 columns
   for DS, DA and F1A that differ from T2. The comparison of F1A0B power between `docs/57` and `docs/64`
   is for D8 and for decision 2. Both show a gain at a true half-life of 2
   weeks, 0.500 against 0.352 in `docs/57` and 0.269 against 0.193 in
   `docs/64`. The cells differ, and we leave the two unreconciled.

## Open items

1. **Decision 5 is open.** Stored (T1), anchored (T2) and 0.2-week (T5)
   values are shown and none is chosen.
2. **T5 provenance.** `docs/96` Section 8 records zeus jobs 83 and 84 and
   mercury job 60. The files are untracked and dated 2026-12-11 20:49 to
   2026-12-12 04:20. The decision outputs are from our local run.
3. **T5 grid.** The selection arms did not use 0.2 in the grid.
4. **T4 has no numbered document.** Report 15 gives the command. The run
   date is not recorded. We read pooled size, cell-6 power and the mean
   raw ratio only.
5. **`series/ch13` S base value.** The chapter gives 0.499 for S without
   dropout. The summary file gives 0.506 and the decision files give 0.506.
   T3 gives 0.497 on 1,500 trials. The origin of 0.499 is unknown.
6. **`series/ch13` description of S.** The chapter calls S the
   symptom-only analysis. S is the random-intercept model with the
   biomarker contrast. The MAR explanation in that chapter is untested.
7. **`docs/45` classes against `docs/46` criterion.** `us-KR` with mean 0.058
   and `BL+us-KR` with 0.059 are 'slightly liberal' in `docs/45` and fail
   the strict band by 0.0006 and 0.0026. We report both.
8. **`docs/45` $\kappa$ for `BL+us-CR2`.** The source prints 0.86, the
   same as `BL+us-Satt`. We did not recompute it from the replicate files.
9. **`docs/43` catalog identifiers.** The catalog states 41 cells and
   28,000 trials, and its identifiers collide with local labels.
10. **`docs/47` job attribution.** `docs/47` credits the anchored rerun to
    job 15. `docs/57` credits its figures to job 14. We did not resolve
    this (D6 referee note).
11. **`docs/57` against `docs/64`.** Both show an F1A0B gain at a true
    half-life of 2 weeks, and `docs/64` shows none at 0.5 week. The cells,
    $N$, $c_{bm}$ and the fixed half-life of F1 differ. They are
    unreconciled for D8. We did not read `docs/64` ourselves.
12. **Whether manuscript 02 CO cells were rerun** with the corrected
    pre-exposure coding.
13. **The Monte Carlo explanation of the 29%.** The check supports it but
    does not test it, because T5 is not independent of T2.
14. **Parameter-set remediation.** `docs/70` lists the stress-test driver
    as unaffected. We did not audit that listing.
15. **Prognostic-rate change at 0.2 week.** A, C1 and C2 fall by 0.055 to
    0.069 in the constant natural-course cell between T2 and T5. The cause
    is not investigated.

## Appendix. Number trace

Each row names the source of a number or the script that produced it. A
number marked 'reproduced' was computed from replicate files by a script in
Section 6. A number marked 'verified' is quoted from a source document that
reports it as verified there, and we did not recompute it unless stated.

| Number | Where used | Source | Label |
|---|---|---|---|
| 63 analyses, 16 cells, 378,000 fits | 3.2.1 | `docs/45` Section 3 | verified (quoted) |
| 250 alternative, 500 null replicates | 3.2.1 | `docs/45` Section 3 | inspected |
| `us-KR` mean 0.058, `cs-Satt` 0.079, `us-Satt` 0.090 | 3.2.2 | `docs/45` Section 4.1 | verified (quoted) |
| kappa 0.740 | 3.2.4 | arithmetic of Section 5.6 | reproduced |
| Hybrid and CO power values | 3.2.6 | `docs/45` Section 5 | verified (quoted) |
| CO power 0.484 against 0.744, 0.256 against 0.556 | 3.2.9 | `docs/45` Section 8 | verified (quoted) |
| 41 cells, 28,000 trials, 14 analyses | 3.4 | `docs/46` Sections 4 and 5, Amendment 2 | inspected |
| Pooled size by analysis, T1, T2, T5 | 3.7.2 | `d07-compare.R` | reproduced |
| Paired difference T5 minus T2 | 3.7.2 | `d07-compare.R` | reproduced |
| Prognostic cell rates | 3.7.2 | decision screens, `d07-gen.R` | reproduced |
| Prognostic paired differences 0.055 to 0.069 | 3.7.2 | `d07-extra.R` | reproduced |
| Power cells, S and F1 | 3.7.4 | decision power files, `d07-gen.R` | reproduced |
| Maximin shortfalls | 3.7.5 | decision maximin files, `d07-gen.R` | reproduced |
| McNemar counts | 3.7.5 | `d07-mcnemar.R` | reproduced |
| F1 / S ratios 0.708, 0.889, 0.854 | 3.7.6 | `d07-compare.R` | reproduced |
| Mean ratios 0.831, 0.877, 0.875 | 3.7.6 | `d07-compare.R` | reproduced |
| Raw ratios 0.886, 0.877, 0.876 | 3.7.6 | `d07-raw.R` | reproduced |
| T3 raw ratio 0.832 at cell 6, mean 0.891 | 3.7.6 | `d07-raw.R` | reproduced |
| T4 mean raw ratio 0.913 | 3.7.6 | `d07-raw.R` | reproduced |
| T4 pooled size S 0.0485, F1 0.0491 | 3.6.3 | `d07-annex.R` | reproduced |
| Job 37 pooled maximin 0.2155, 0.2205 | 3.6.2 | `docs/47` | verified (quoted) |
| Dropout raw power | 3.8 | decision power files | reproduced |
| Dropout relative loss, z values | 3.8 | arithmetic from the table | derived |
| Ceilings table, repair counts | 3.9.2 | `docs/36` Section 6.5 | verified (quoted) |
| Hybrid power table | 3.9.4 | `docs/36` Section 6.8 | verified (quoted) |
| F1A0B 0.500 against 0.352, maximin 0.076 | 3.10 | `docs/57` Sections 7 and 8 | verified (quoted) |
| F1A0B 0.269 against 0.193, null 0.060 | 3.10 | `docs/64` Section 3, via referee read | unverified (not read by us) |
| docs/65 ceilings 0.306, 0.496, 0.451, 0.815 | 3.11 | `docs/65` Section 1 | verified (quoted) |
