# D5. Trial design and efficiency
*2026-12-12 06:47 PST*

Author: pmsimstats team

Status: draft, revised once after a referee pass and once after a
cross-document audit (2026-12-12). It has not had a review by a second
author. It was written from `docs/39`, `docs/40` Sections 2 to 7,
`docs/68`, `docs/85` Section 4 (with Sections 1, 2, 5, 6 and 11 for scope)
and `docs/34` Section 5. Table captions are unnumbered, and tables are
cited by section. Derivations are cited to the mathematics compendium (CM) and are
not repeated.

## 1. Purpose, prerequisites and evidence regime

This document addresses one design problem. For a given drug, population
and outcome, we ask which visit schedule gives the most power to detect a
biomarker-by-treatment interaction. It describes the designs of
Hendrickson et al. (2020) and the quantities that make one design more
efficient than another. It then reports the exhaustive search of `docs/39`.
It ends with the comparison of the Hybrid design with a one-cycle
crossover.

The reader needs three prerequisites. The first is the interaction
estimand $\beta_{bm:D}$ and the paired-difference statistic E9, both
defined in D1 and D4. The second is the response half-life $t_{1/2}$ and
the anchored carryover rule, both defined in D3. The third is the
exposure profile $\Pi_t$, the share of the biomarker moderation present
at visit $t$. It equals 1 on drug and $2^{-t_{sd}/t_{1/2}}$ off drug,
where $t_{sd}$ is the time since discontinuation.

### 1.1 Evidence labels

We use the labels of D2. 'Verified (docs/N)' means the cited document ran
the computation and stored the output. We read the document and did not
rerun it. 'Reproduced 2026-12-12' means we reran a closed-form
computation for this document. The script is named beside it. 'Inspected' means we
read stored output or source text. 'Derived' means the result follows from
an equation. 'Inferred' and 'unverified' carry their usual meaning.
Closed-form values are exact and carry no Monte Carlo standard error
(MCSE). Simulated values carry the MCSE or replicate count of the source.

### 1.2 Evidence regimes

The sources describe four different data-generating regimes. A number is
valid only in the regime that produced it. We tag every table with one of
the tags below.

| Tag | Regime | Where it applies |
|---|---|---|
| R1 | Closed form. Decayed mean moderation with $\beta_{bm} = 0.25$. Correlation 0.8, as compound symmetry ($\rho_{cs}$) or as AR(1) per week ($\rho$). Eight blinded visits, $N = 70$, stratified E9, anchored carryover. | `docs/39` |
| R2 | Published parameters and construct of commit `58b32a9`. Compound symmetry with $\rho_{cs} = 0.8$, step rule, fixed path allocation. The results of `docs/40` were rerun on 2026-10-09 with anchored carryover. Only the 1.27 figure of Section 3.2.2 is the recursive published code. | `docs/40` Sections 2 to 7 |
| R3 | Stored simulation grids of paper 01 (simrun job 40) and paper 02 (simrun job 27). Extended DGP with AR(1) correlation 0.7 per week. We did not audit their carryover form or parameter set. | `docs/68` Section 9 |
| R4 | Feasibility bounds. Non-separable `covar` or compound-symmetry construct at correlation 0.7, no carryover unless stated. | `docs/34` Section 5 |
| R5 | Refined process. Separable AR(1), $\rho = 0.7$, $c_1 = 0.2$, graded correlation, anchored carryover, stop on non-positive-definite matrices. | Reproduced here, closed form only |
| R6 | Stored closed-form power at correlation 0.7 (no measurement error) and under the CSP 563 covariance. E9 stratified, $N = 70$, $c_{bm} = 0.25$, mean moderation under three rules: `current` (decayed), `prop_zero` and `prop_resid` (proportional, `docs/38`). | Scripts 22 and 23, stored CSVs, inspected |

Table: Evidence regimes used in this document

The identifiers R1 to R6 are local to this draft. Other drafts use the same
identifiers for different runs. D10 Section 3.4 holds the master
identifiers. R1, R4 and R5 map to CF (closed form or derived). R2 maps to
PUBA. R3 maps to G9A (grid 1, job 40) and G9B (grid 2, job 27). R6 is
closed-form power from scripts 22 and 23. D10 has no row for it, and we
map it to CF.


`docs/39` uses R1, with correlation 0.8 and a mean-moderation construct
with no ceiling. The refined process uses correlation 0.7 and encodes the
interaction in the covariance. The brief for this document therefore
required that we restate `docs/39` under R5 only where a closed form
we could check supports it. Three closed forms qualify. The time part of the contrast
variance, the optimal spacing function $f(d)$, and the feasibility bound
all depend on the correlation matrix and the schedule alone. We
reproduced each at correlation 0.7 in Sections 3.4, 3.5 and 3.8. The
power tables of `docs/39` need the full E9 machinery with the mean shift,
and we did not rerun it at correlation 0.7. Scripts 22 and 23 did, and
their stored output is reported in Section 3.9 as R6. The `docs/39` tables
stay in R1, and we say so beside each one.

Two further limits apply to the whole document. The studies are
exploratory. The recommended analysis for a real trial is F1 at a fixed
0.2-week half-life, with F1A0B provisional (D6). The power values below
come from E9 (closed form) and from G9 (simulation). Neither is F1, and D10
(Section 3.2) holds the label map that relates them.

## 2. Summary for a clinician

A trial of this kind asks whether a baseline measurement, such as standing
blood pressure, predicts how much a patient benefits from a drug. Every
participant must therefore be observed both on and off the drug. The
difference between the two observations removes the person's own symptom
level, and that removal is the main source of statistical efficiency.

We report six findings.

1. The arrangement of on-drug and off-drug visits matters only if the
   within-patient correlation fades with time. Under compound symmetry the
   order of visits has no effect on power, and only the balance of on and
   off visits and the blinding matter (R1, closed form).
2. If the correlation fades with time, close interleaving of on and off
   visits raises power. At correlation 0.7 per week, the Hybrid contrast
   variance is 0.66 to 0.75 of the crossover's. The alternating
   design's is 0.31 of it. The 0.66 to 0.75 value was recomputed by the
   referee and not rerun by us (Section 3.4.2). The time-part ratios, 0.59 to
   0.69 and 0.31, were reproduced by us.
3. Each open-label visit that replaces a blinded visit lowers power. Two
   such visits cost 0.09 to 0.15 under compound symmetry in R1 (closed
   form). The open-label phase serves recruitment and titration, which a
   power calculation does not measure.
4. In the stored simulations of R3 at $N = 70$ and $c_{bm} = 0.25$ with no
   carryover, the Hybrid design reaches power 0.663 (MCSE 0.015). The
   crossover reaches 0.351 (MCSE 0.015). At a one-week half-life the
   difference is 0.031 (MCSE 0.022), which does not exceed two standard
   errors.
5. The feasibility bound on the biomarker-response correlation falls as
   the number of switches rises. The alternating design is the most
   powerful design in R1 under AR(1). In R5 with no carryover its bound is
   0.415 at 2.5-week spacing and 0.295 at 1-week spacing. It cannot
   represent a correlation of 0.45 at those spacings (reproduced).
6. No single design dominates. The choice depends on the half-life, on
   whether patients accept placebo at entry, and on how correlation
   behaves in the outcome. The design procedure of Section 3.12 states the
   inputs to settle first.

## 3. Main text

### 3.1 The question decides the design family

The estimand is the coefficient $\beta_{bm:D}$ on the product of a
baseline biomarker $B_i$ and a drug indicator $D_{it}$ (`docs/68` Section
2.1). In a parallel-group trial each participant is on one arm only. The
interaction must then come from two biomarker slopes in two groups of
different people, and each slope carries the full between-person variation
in symptom level.

If every participant is observed both ways, each has an on-minus-off
contrast

$$
\Delta_i = \overline{Y}_{i,\text{on}} - \overline{Y}_{i,\text{off}},
$$

and the person's own severity cancels from it. The interaction is then the
slope of $\Delta_i$ on $B_i$. `docs/68` cites Brookes et al. (2004) for
the rule that an interaction test needs about four times the sample of a
main-effect test of equal size. The within-person contrast therefore saves
more for an interaction than for a main effect. We take the rule from the
source and did not check it against the original paper.

The design consequence is direct. Every participant must spend time both
on and off drug. The remaining questions are how much time, in what order,
and when to measure.

### 3.2 The designs

A design answers five questions (`docs/68` Section 1). Which drug states
occur and in what order. Who knows the state. When the visits fall. What
is randomized. How long the trial runs and how many visits it has.
`docs/85` Section 4.1 restates these as three parts of a design object.
The parts are the visit times with phase labels, the treatment given and
the treatment believed at each visit, and the randomization points with
their paths.

The four designs of Hendrickson et al. have eight visits over 20 weeks.
Open label (OL) has every participant on drug throughout. Open label with
blinded discontinuation (OL+BDC) stops the drug late for some
participants. The one-cycle crossover (CO) has two 10-week blocks with
visits every 2.5 weeks, in a drug-first or a placebo-first order. The
Hybrid design combines an open-label lead-in, a blinded-discontinuation
block and a short crossover.

#### 3.2.1 The Hybrid design and its four paths

The Hybrid design was chosen for the prazosin trial for posttraumatic
stress disorder (NCT03539614). The hypothesis was that standing systolic
blood pressure predicts the symptom reduction that prazosin produces
(`docs/40` Section 2). The phases are as follows.

- **Open label, weeks 0 to 8.** Every participant starts on active drug
  and knows it. Hendrickson et al. included the phase so that acutely
  symptomatic patients, who would decline possible placebo assignment,
  could enroll. They report that recruitment then outpaced the budget. The
  phase also titrates the dose, which the paper takes to need 2.5 weeks
  each time the drug starts. Expectancy $\eta_t$ is 1.
- **Blinded discontinuation, weeks 8 to 12.** Participants learn that they
  may be switched to placebo. Every path is on drug at week 9. A first
  randomization then decides whether the drug stops after week 9 or after
  week 10. Expectancy is 0.5.
- **Crossover, weeks 12 to 20.** Two four-week blinded periods, one on
  drug and one on placebo, in an order set by a second randomization. Each
  period has one assessment at its end, at weeks 16 and 20.

The two randomizations make four paths. The published code does not
randomize participants to paths. It allocates them in fixed numbers of 18,
18, 17 and 17 at $N = 70$ and generates each path separately (`docs/40`
Section 2, inspected at commit `58b32a9`). Path allocation in the refined
process is unchanged from this fixed-numbers approach (CLAUDE.md,
2026-10-21).

| Path | Drug state, weeks 4, 8, 9, 10, 11, 12, 16, 20 | $t_{sd}$ (weeks) | On / off visits | Switches |
|---|---|---|---|---|
| 1 | 1 1 1 1 0 0 1 0 | 0 0 0 0 1 2 0 4 | 5 / 3 | 3 |
| 2 | 1 1 1 1 0 0 0 1 | 0 0 0 0 1 2 6 0 | 5 / 3 | 2 |
| 3 | 1 1 1 0 0 0 1 0 | 0 0 0 1 2 3 0 4 | 4 / 4 | 3 |
| 4 | 1 1 1 0 0 0 0 1 | 0 0 0 1 2 3 7 0 | 4 / 4 | 2 |

Table: The four Hybrid paths (R2, `docs/40` Section 2, inspected). The
switch counts are ours and were counted from the drug-state strings.

Two features matter later. The paths differ in drug state only at weeks 10,
16 and 20. At weeks 4, 8, 9, 11 and 12 every path is in the same state.
In the published code, time on drug restarts from zero at a re-exposure,
so it equals 4 weeks at the re-exposure visit. The simulated drug response
therefore rebuilds from zero. `docs/38` argues that it should rebuild from
its residual level, and we did not evaluate that variant.

The CO and OL+BDC designs are simpler. The crossover has paths 1 1 1 1 0 0
0 0 and 0 0 0 0 1 1 1 1 at weeks 2.5 to 20 (`docs/68` Section 3). The
OL+BDC design has visits at weeks 4, 8, 12, 16, 17, 18, 19 and 20. Path A
is off drug at weeks 19 and 20, and path B at weeks 18 to 20 (`docs/34`
Section 3.4). Each of these has one switch per path. Reproduced
2026-12-12, `analysis/scripts/whitepaper-checks/d05-checks.R`.

#### 3.2.2 The response components and what differs between paths

The published process writes each score as baseline minus three
responses (`docs/40` Section 3):

$$
Y_{it} = \mathrm{BL}_i - \bigl[\,TV_{it} + PB_{it} + BR_{it}\,\bigr],
$$

where $TV$ is the natural course, $PB$ the expectancy response and $BR$
the drug response. Each runs on its own clock and follows a modified
Gompertz curve. CM defines the curve and D3 explains it. We keep three
facts that bear on design.

First, the drug response is slow to start. At the published parameters it
reaches 3% of its ceiling after one week, 39% after four weeks and 84%
after eight (R2, verified, `docs/40` Section 4). A four-week crossover
period that restarts from zero therefore recovers only 39% of the ceiling.
Second, in the Hybrid design every path shares the visit weeks and the
expectancy level. The natural course and the expectancy response are then
identical in every path, and only $BR$ differs. Third, the split between
$TV$ and $PB$ is an assumption. No data separate the two, and the tabula
rasa assumption gives them equal parameters (`docs/40` Section 3).

| Week | 4 | 8 | 9 | 10 | 11 | 12 | 16 | 20 |
|---|---|---|---|---|---|---|---|---|
| $TV$, all paths | 1.86 | 4.79 | 5.24 | 5.59 | 5.85 | 6.03 | 6.39 | 6.48 |
| $PB$, all paths | 1.86 | 4.79 | 2.62 | 2.79 | 2.92 | 3.02 | 3.19 | 3.24 |
| $BR$, path 1 | 4.28 | 9.22 | 9.79 | 10.19 | 0 | 0 | 4.28 | 0 |
| $BR$, path 3 | 4.28 | 9.22 | 9.79 | 0 | 0 | 0 | 4.28 | 0 |

Table: Expected component means by week, no carryover (R2, verified,
`docs/40` Section 3, CAPS points)

The total improvement peaks at 18.8 points at week 8. It drops at week 9
although everyone is still on drug, because blinding halves the expectancy
response. Expectancy acts twice, since it scales both the mean and the
standard deviation of $PB$. The expectancy standard deviation halves from
10 to 5 at blinding. This is the only route by which blinding enters the
data.

With carryover, the off-drug mean of $BR$ is the last on-drug mean times
$2^{-t_{sd}/t_{1/2}}$ (anchored carryover). At $t_{1/2} = 1$ week, path 1
has 5.09 at week 11 and 2.55 at week 12 (`docs/40` Section 3, verified).
The published code compounds the decay and gives 1.27 at week 12. D2
treats that defect.

The choice of curve family has little effect. Manuscript 07 replaced the
Gompertz with a logistic, a hyperbolic tangent and a piecewise-linear
curve, matched at the ceiling and at week 5. The design was OL+BDC at
$N = 70$. Under covariance moderation the four families gave identical
rejection decisions. Under mean moderation, power ranged from 0.743
(Gompertz) to 0.782 (logistic), about two MCSE (R2, verified in `docs/40`
Section 4). The source does not state the replicate count.

#### 3.2.3 What the design identifies

Because $TV$ and $PB$ are the same in every path at a given visit, any
comparison between paths at one visit isolates $BR$. In the Hybrid design
such comparisons exist at weeks 10, 16 and 20. Under carryover they also
exist at weeks 11 and 12, where the time since stopping differs.
Comparisons within a path rest on a model of time and expectancy.

| Comparison | Identifies | Relies on |
|---|---|---|
| Between paths, same visit (weeks 10, 16, 20) | $BR$ | randomization only |
| Within path, open label against blinded, on drug (weeks 8, 9) | the expectancy drop, 2.17 points | expectancy model and belief curve |
| Within path, on drug against off drug | $BR$ plus time and expectancy differences | the time and expectancy terms |
| Any of these by biomarker | $\beta_{bm:D}$ | biomarker unrelated to $TV$ and $PB$ |

Table: Comparisons the Hybrid design makes possible (R2, `docs/40`
Section 7)

The week 8 to week 9 contrast is $G(8) - 0.5\,G(9) = 2.17$ points. It
differs from $0.5\,G(9) = 2.62$ because the curve keeps rising between the
two weeks (verified, `docs/40` Section 7).

The interaction is protected by an assumption and the drug main effect by
randomization. The biomarker is unrelated to $TV$ and $PB$ in the
simulation. Any misfit of the time and expectancy terms then adds noise to
the contrast without bias. The main effect has no such protection unless
it is estimated from between-path comparisons alone.

Two consequences follow. First, the mixture of paths hardly affects
interaction power in the Hybrid design. Placing all 70 participants on one
path changes `lmer` power by at most 0.04 (R2, verified, 1000 replicates
per cell, `docs/40` Section 7 citing `docs/37` Section 6). Randomization
is therefore not what powers the interaction test. It protects against a
biomarker associated with natural course or expectancy, and it identifies
the drug main effect. Second, with one open-label and one blinded level of
expectancy, the data identify only the product of the expectancy weight and
the $PB$ ceiling. The value 0.5 is an assumption.

#### 3.2.4 The interaction on the trajectory template

Conditioning the component means on the biomarker makes the interaction
visible. Under covariance moderation the expected drug response of a
participant with standardized biomarker $b_i$ is

$$
\mathbb E(BR_{it} \mid b_i) = \mathbb E(BR_{it})
  + c_{bm}\, g_t\, \sigma_{BR}\, b_i,
$$

where $g_t$ is the correlation weight at visit $t$ and $\sigma_{BR}$ the
standard deviation of $BR$. Participants one standard deviation above and
below the biomarker mean differ by $2 c_{bm} g_t \sigma_{BR}$, or 4 points
at $c_{bm} = 0.25$ and full weight. The estimand is the difference between
the on-drug and off-drug band widths:

$$
\beta_{bm:D} = -\,c_{bm}\,\frac{\sigma_{BR}}{\sigma_{bm}}
  \bigl(\bar g_{\text{on}} - \bar g_{\text{off}}\bigr).
$$

Take $\sigma_{BR} = 8$, $\sigma_{bm} = 15.36$ and $c_{bm} = 0.25$. The
no-carryover value is then $-0.25 \times 8 / 15.36 = -0.130$ CAPS points per
mmHg (derived, matching `docs/40` Section 5).

| Rule, $t_{1/2}$ (weeks) | Path 1 | Path 2 | Path 3 | Path 4 |
|---|---|---|---|---|
| Step, 0 | $-0.130$ | $-0.130$ | $-0.130$ | $-0.130$ |
| Step, 0.1 | 0 | 0 | 0 | 0 |
| Graded, 1 | $-0.095$ | $-0.097$ | $-0.100$ | $-0.101$ |
| Mean moderation, 1 | $-0.130$ | $-0.130$ | $-0.130$ | $-0.130$ |

Table: Per-path interaction slopes by rule and half-life, $c_{bm} = 0.25$
(R2, verified, `docs/40` Section 5)

Under the published step rule, any carryover makes the band equally wide
off drug as on drug, and the estimand is exactly zero. At a half-life of
0.1 week the residual drug effect one week after stopping is 0.1% of its
on-drug value, yet the band stays fully open. Hendrickson et al. report a power fall from 0.74 to 0.12 at $N = 70$ and $c_{bm} = 0.3$ (`docs/36` Section 5.1). The analysis was correctly finding nothing to detect. D2 treats this defect in full. Under graded coupling the off-drug
band narrows as the drug effect fades. Path 4 has the narrowest off-drug
band, because its off-drug visits lie up to 7 weeks after stopping. The
path with the earlier stop and the placebo-first crossover therefore
carries the most interaction information under carryover.

### 3.3 The design criterion

`docs/39` Section 2 states the criterion. For contrast weights $a_t$,
equal to $1/n_{\text{on}}$ on drug and $-1/n_{\text{off}}$ off drug,
power is governed by

$$
r_{\Delta B}^2 = \frac{(\beta_{bm:D}\,\sigma_{bm})^2}{\mathrm{Var}(\Delta)},
\qquad
\beta_{bm:D} = -\beta_{bm}\frac{\sigma_{BR}}{\sigma_{bm}}
  \bigl(1 - \bar\Pi_{\text{off}}\bigr),
\qquad
\mathrm{Var}(\Delta) = a^\top C a,
$$

where $\bar\Pi_{\text{off}}$ is the mean exposure profile over off-drug
visits and $C$ the response covariance. The source labels the ratio
$r_{\Delta B}^2$ for continuity. Under mean moderation it is the
signal-to-noise ratio $\tilde r^2/(1 - \tilde r^2)$, where $\tilde r^2$ is
the squared contrast-biomarker correlation (`docs/39` correction of
2026-10-08). The two are monotone in each other, so no ranking changes.
CM, Section 'Design efficiency and time adjustment', holds the derivation.

Without carryover the slope $-\beta_{bm}\sigma_{BR}/\sigma_{bm}$ does not
depend on the design. A design therefore affects power through two
quantities only. The first is the noise $a^\top C a$ of each participant's
contrast. The second is the share $\bar\Pi_{\text{off}}$ of moderation that
survives at the off-drug visits.

`docs/39` fixes the data-generating rule as decayed mean moderation, so
that the comparison of designs is not distorted by the ceiling on $c_{bm}$.
The biomarker shifts the drug response by $\beta_{bm}\sigma_{BR}\,b\,\Pi_t$.
The rule has the same slope as graded correlation at a matched value and
no ceiling. Under the covariance constructs, high-information designs have
lower ceilings, and Section 3.8 returns to that point.

The designs in R1 have eight post-baseline visits, $N = 70$ in two
counterbalanced sequences of 35, $\beta_{bm} = 0.25$, and the stratified
E9 statistic with sequence-specific intercepts. Response half-lives are
0.5, 1 and 2 weeks. The correlation structures are compound symmetry with
$\rho_{cs} = 0.8$, and the separable form $K \otimes A'$ with time kernel

$$
A'_{ts} = (1 - \omega)\,\rho^{|w_t - w_s|} + \omega\,\mathbf 1[t = s],
$$

where $\omega$ is the share of each factor's variance that is white
measurement error. The source uses $\rho = 0.8$ and $\omega = 0.2$ or
0.5. It also plots $\omega = 0$. Pure AR(1) has no measurement error, so
visits placed very close together would be nearly perfectly correlated.
The most powerful design would then place visits as close as possible for
reasons that are not pharmacological. Symptom ratings carry measurement
error, and that error sets a floor on the contrast noise.

### 3.4 What drives the noise of the contrast

#### 3.4.1 Compound symmetry

Under compound symmetry, E9 weights sum to zero and the person-level
component cancels. Four contributions remain (R1, closed form, verified in
`docs/39` Section 3).

| Design | Path | On / off visits | Balance term | Expectancy confound | Total $\mathrm{Var}(\Delta)$ |
|---|---|---|---|---|---|
| Hybrid (published) | 1, 2 | 5 / 3 | 17.5 | 3.2 | 44.1 |
| | 3, 4 | 4 / 4 | 16.4 | 5.0 | 45.0 |
| Hybrid schedule, blinded | 1, 2 | 5 / 3 | 17.5 | 0 | 38.3 |
| | 3, 4 | 4 / 4 | 16.4 | 0 | 35.9 |
| OL+BDC | 1 | 6 / 2 | 21.9 | 8.9 | 60.4 |
| | 2 | 5 / 3 | 17.5 | 12.8 | 56.4 |
| CO, ABAB, alternating, blinded | all | 4 / 4 | 16.4 | 0 | 35.9 |
| CO with open-label first period | both | 4 / 4 | 16.4 | 20.0 | 64.2 |

Table: Components of the contrast variance under compound symmetry,
$\rho_{cs} = 0.8$ (R1)

The balance term is proportional to $1/n_{\text{on}} + 1/n_{\text{off}}$.
That sum is 0.500 for four and four, 0.533 for five and three, and 0.667
for six and two. The balance term is therefore 7% larger at five and
three, and 33% larger at six and two (reproduced 2026-12-12). Expectancy
confounding arises because open-label visits are always on drug. They make
the on/off contrast partly an open-label against blinded contrast, and the
person-level part of the expectancy factor no longer cancels. Arrangement
does not matter. Every blinded four-and-four design has variance 35.9,
whatever the order of its visits.

Under compound symmetry the open-label lead-in therefore costs power. The corrected values of `docs/39` Section 3 give Hybrid power of 0.663 as
published and 0.739 when run blinded. They give crossover power of 0.765,
against 0.524 with an open-label first period. These use decayed mean moderation
and the stratified statistic (R1, verified). The earlier values of 0.72 to
0.80 and 0.82 to 0.56 came from graded covariance coupling at
$c_{bm} = 0.25$ and appear in the same source. We report the corrected
values and list the earlier ones in the open items.

#### 3.4.2 AR(1) correlation

Under separable AR(1) with constant expectancy, the contrast variance is a
product, $\mathrm{Var}(\Delta) = (v^\top K v)(a^\top A a)$. The vector $v$
holds the factor standard deviations and $K$ the factor correlations. The
time part $a^\top A a$ is the only place where designs differ. It is small
when every on-drug visit has an off-drug visit close to it. The product
form is exact only for constant expectancy, and it holds for the Hybrid
and OL+BDC designs only as an approximation (`docs/39` Section 3).

We recomputed the time part at correlation 0.8, to check the source, and
at 0.7, the refined-process value. The script is
`analysis/scripts/whitepaper-checks/d05-checks.R`, using the code of `docs/68` Section 6.2 with the schedules
of `docs/40` and `docs/34`.

| Design | Switches per path | $a^\top A a$ at 0.8 (R1) | $a^\top A a$ at 0.7 (R5) |
|---|---|---|---|
| CO | 1 | 0.828 | 0.770 |
| OL+BDC, paths A, B | 1 | 0.649, 0.664 | 0.725, 0.703 |
| Hybrid, paths 1, 2, 3, 4 | 3, 2, 3, 2 | 0.384, 0.449, 0.361, 0.443 | 0.464, 0.531, 0.451, 0.522 |
| ABAB 11001100, every 2.5 weeks | 3 | 0.352 | 0.431 |
| ABAB 11001100, at Hybrid visit times | 3 | 0.299 | 0.345 |
| Alternating, every 2.5 weeks | 7 | 0.165 | 0.235 |

Table: Time part of the contrast variance under AR(1). Closed form,
reproduced 2026-12-12, `analysis/scripts/whitepaper-checks/d05-checks.R`. Time parts are unitless.

The 0.8 column reproduces `docs/39` Section 3 to three decimals for CO
(0.828), OL+BDC (0.649 to 0.664), the Hybrid range (0.361 to 0.449), ABAB
(0.352 and 0.299) and alternating (0.165).

The switch counts in the table are baseline-free. They count changes of
drug state between consecutive post-baseline visits. `docs/39` lists 1 to
2 switches for CO, 2 for OL+BDC, 3 to 4 for Hybrid and ABAB, and 7 to 8
for alternating. The conflict is a counting convention. Script 02
(`02-design-characteristics.R`, line 70) computes
`sum(diff(c(0, on)) != 0)`, which treats the week-0 baseline as off drug
and counts the step into the first visit. The stored
`design-contrast-structure.csv` then shows Hybrid 4, 3, 4, 3, OL+BDC 2, 2,
CO 2, 1, ABAB 4, 3 and alternating 8, 7. These reproduce every `docs/39`
range. Script 04 (line 111) computes `sum(diff(p) != 0)` with no baseline,
and the switch table of `docs/39` Section 4 uses it. The two `docs/39`
tables therefore use different conventions. We and `docs/68` use the
baseline-free convention (inspected, referee-confirmed).

Two ratios follow from the table. They are ratios of time parts. At
correlation 0.8 the Hybrid time part is 0.44 to 0.54 of the crossover's.
At 0.7 it is 0.59 to 0.69, which agrees with `docs/68` Section 11. The
alternating design has 0.20 of the crossover's time part at 0.8 and 0.31
at 0.7. A time-part ratio equals a contrast-variance ratio only for
constant expectancy, which the Hybrid does not have. The stored
`var_sep` column of `design-contrast-structure.csv` gives Hybrid contrast
variances of 107.3 to 126.8 against 212.8 for CO at 0.8. The ratio is 0.50
to 0.60. At 0.7 the referee recomputed the contrast variance with the
machinery of scripts 22 and 23. The four Hybrid paths gave 131.4, 148.0,
131.0 and 148.6. CO gave 197.8. The ratio is 0.66 to 0.75
(reproduced by the referee, not rerun by us). The alternating design has
0.31 under both measures, because its expectancy is constant. The
advantage of interleaving shrinks as correlation falls. We infer that
shorter memory leaves less shared noise to cancel.

This is the real advantage of the Hybrid design over the crossover. Its
weekly blinded-discontinuation visits sit next to on-drug visits, and it
switches two or three times, not once.

The `docs/68` Section 11 comparison with measured data deserves a note.
`docs/68` cites the placebo arm of the VA prazosin trial CSP 563 (152
veterans, CAPS total at weeks 0, 6, 10, 18 and 26). Compound symmetry
fitted worst. The best parametric model had about 10% visit-specific noise,
with the remainder decaying at 0.975 per week (`docs/68`, from
`~/prj/alz/14-murray-nejm`, unverified here). Using that kernel we
computed $0.9 \times 0.975^{|d|} + 0.1\,\mathbf 1[t = s]$ and obtained
time parts of 0.312 for CO and 0.116 to 0.134 for the four Hybrid paths. The
ratio is 0.37 to 0.43. `docs/68` states 0.37 to 0.41. The referee traced the
difference to path 1. The sources of `docs/68`, `docs/69` and the CSP 563
`results.md` give 0.115 to 0.128 and omit path 1, which gives 0.37 to 0.41
over paths 2 to 4. The all-path range 0.37 to 0.43 is the correct one for
four paths. Our noise share of 0.10 differs from the stored fit of 0.097,
with no effect on the ratio. The trial measured monthly, so correlations at
weekly lags are extrapolated.

### 3.5 Switches and spacing

#### 3.5.1 Number of switches

From the exhaustive search of Section 3.6, the best power attainable with
a given number of switches in the first sequence, at the best spacing, is
given below. All values are closed form (R1, verified in `docs/39`
Section 4). We checked the best row of each condition against
`design-search-best.csv`, which matches to three decimals (inspected).

| Structure | $t_{1/2}$ | 1 switch | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|---|---|
| CS | 0.5 | 0.765 | 0.765 | 0.764 | 0.764 | 0.763 | 0.763 | 0.763 |
| CS | 1 | 0.759 | 0.752 | 0.746 | 0.739 | 0.733 | 0.726 | 0.719 |
| CS | 2 | 0.731 | 0.703 | 0.675 | 0.645 | 0.616 | 0.584 | 0.559 |
| AR(1), 20% error | 0.5 | 0.268 | 0.386 | 0.453 | 0.512 | 0.510 | 0.522 | 0.547 |
| AR(1), 20% error | 1 | 0.221 | 0.282 | 0.339 | 0.389 | 0.397 | 0.404 | 0.435 |
| AR(1), 20% error | 2 | 0.210 | 0.239 | 0.269 | 0.291 | 0.297 | 0.301 | 0.314 |
| AR(1), 50% error | 0.5 | 0.257 | 0.315 | 0.347 | 0.378 | 0.381 | 0.385 | 0.400 |
| AR(1), 50% error | 1 | 0.243 | 0.275 | 0.305 | 0.326 | 0.332 | 0.340 | 0.352 |
| AR(1), 50% error | 2 | 0.230 | 0.247 | 0.259 | 0.265 | 0.261 | 0.258 | 0.257 |

Table: Best attainable power by number of switches (R1, closed form,
$\rho = \rho_{cs} = 0.8$)

Under compound symmetry, more switches never help. With substantial
carryover they hurt, because each switch puts an off-drug visit soon after
a discontinuation, where moderation survives. Under AR(1), more switches
help, because each brings on-drug and off-drug visits closer together. The
gain shrinks as the half-life lengthens and as measurement error grows. At
a two-week half-life with 50% measurement error it has vanished, with
power 0.230 for one switch, 0.265 for four and 0.257 for seven.

We did not rerun this table at correlation 0.7. It needs the full E9
closed form, and the result would not follow from the time part alone.

#### 3.5.2 Spacing

With eight visits, the spacing $d$ between visits trades two effects.
Visits close together share more of the slowly varying noise, which the
contrast cancels. Visits far from a discontinuation retain less
moderation. The source evaluates power on a 0.25 to 6 week grid.

Under compound symmetry there is no interior optimum, because correlation
does not depend on spacing. The practical choice is the shortest spacing
within 95% of the best power (R1, verified, `docs/39` Section 5).

| Design | Half-life 0.25 | 0.5 | 1 | 2 | Multiple of half-life |
|---|---|---|---|---|---|
| Alternating | 1.25 | 2.25 | 4.0 | 5.25 | 5 to 2.6 |
| ABAB | 1.0 | 1.75 | 3.25 | 4.75 | 2.4 to 4 |
| Crossover | 0.5 | 1.0 | 2.0 | 3.25 | about 2 |

Table: Shortest spacing (weeks) within 95% of best power under compound
symmetry (R1)

The crossover needs the shortest spacing relative to the half-life because
its placebo-first sequence carries no carryover and its off-drug blocks
extend well beyond the discontinuation.

Under AR(1) there is an interior optimum. For the alternating design, the
optimal spacing in R1 is as follows.

| Measurement error | Optimal spacing at $t_{1/2}$ = 0.25 / 0.5 / 1 / 2 weeks | Multiple of $t_{1/2}$ |
|---|---|---|
| none | 0.5 / 1.0 / 2.0 / 4.25 | about 2 |
| 20% | 1.0 / 1.75 / 3.25 / beyond 6 | about 3 to 4 |
| 50% | 1.5 / 2.5 / 4.5 / beyond 6 | about 4.5 to 6 |

Table: Optimal visit spacing for the alternating design under AR(1),
$\rho = 0.8$ (R1, verified, `docs/39` Section 5)

Without measurement error the optimum has a closed form in the
large-sample limit. Each off-drug visit lies one spacing after a
discontinuation, and the AR(1) time part of an alternating contrast is
about $\tfrac12(1 - \rho^d)/(1 + \rho^d)$. Information is then proportional
to

$$
f(d) = \bigl(1 - 2^{-d/t_{1/2}}\bigr)^2\,
  \frac{1 + \rho^d}{1 - \rho^d}.
$$

We maximized $f$ on a 0.01-week grid up to 40 weeks, for $\rho = 0.8$ and
for the refined value 0.7 (reproduced 2026-12-12, `analysis/scripts/whitepaper-checks/d05-fd.R`).

| $t_{1/2}$ (weeks) | Optimum at 0.8 | $f$ at 0.8 | Optimum at 0.7 | $f$ at 0.7 |
|---|---|---|---|---|
| 0.25 | 0.45 | 10.13 | 0.46 | 6.35 |
| 0.5 | 0.91 | 5.08 | 0.93 | 3.19 |
| 1 | 1.88 | 2.57 | 2.01 | 1.64 |
| 2 | 4.34 | 1.35 | none | rises to 1 |

Table: Maximizer of $f(d)$, weeks (R1 at 0.8, R5 at 0.7). Closed form,
exact to the grid step of 0.01 week.

The 0.8 column reproduces the source values of 0.45, 0.91, 1.88 and 4.34.
At 0.7 the optimum is 1.84 to 2.01 half-lives for the three shorter
half-lives, which is again about two. At a two-week half-life and
correlation 0.7, $f$ has no interior maximum on this grid. It rises
monotonically toward 1, with values 0.918 at 4 weeks, 0.986 at 8 weeks and
0.993 at 10 weeks. Wide spacing is then not penalized by a loss of shared
noise, because there is little shared noise left to lose. The rule of
about two half-lives therefore holds at 0.7 whenever an interior optimum
exists. The function $f$ ignores measurement error, which moves the
optimum outward (`docs/39` Section 5, verified for $\rho = 0.8$ only).

The best attainable power falls as the half-life lengthens. A drug with
long carryover is intrinsically harder to study within patients.

### 3.6 Exhaustive design search

The search space contains every on/off pattern of the eight visits with
two to six on-drug visits, paired with its complement. A pattern and its
complement are the same design, which leaves 119 designs. Each was
evaluated at spacings of 0.5, 1, 1.5, 2, 2.5, 3 and 4 weeks, under three
structures and three half-lives. That is 7,497 evaluations, and
`design-search-all.csv` has 7,497 data rows (inspected).

| Structure | $t_{1/2}$ | Best pattern | Switches | Spacing (weeks) | Power |
|---|---|---|---|---|---|
| CS | 0.5 | 11110000 (CO) | 1 | 4.0 | 0.765 |
| CS | 1 | 11110000 (CO) | 1 | 4.0 | 0.759 |
| CS | 2 | 11110000 (CO) | 1 | 4.0 | 0.731 |
| AR(1), 20% error | 0.5 | 10101010 (alternating) | 7 | 2.0 | 0.547 |
| AR(1), 20% error | 1 | 10101010 | 7 | 3.0 | 0.435 |
| AR(1), 20% error | 2 | 10101010 | 7 | 4.0 | 0.314 |
| AR(1), 50% error | 0.5 | 10101010 | 7 | 2.5 | 0.400 |
| AR(1), 50% error | 1 | 10101010 | 7 | 4.0 | 0.352 |
| AR(1), 50% error | 2 | 10011001 | 4 | 4.0 | 0.265 |

Table: Best design in each condition (R1, closed form, verified in
`docs/39` Section 6 and inspected in `design-search-best.csv`)

Under compound symmetry the optimum lies at the edge of the spacing grid.
Wider spacing would be better still, though by little. Under AR(1) the
optimum is interior for the shorter half-lives and moves to the edge as the
half-life grows. At a half-life of 0.5 weeks under compound symmetry,
power is 0.763 to 0.765 with four on-drug visits. It is 0.737 to 0.739 with
three or five, and 0.643 to 0.645 with two or six (R1, verified). These
bands are the balance effect of Section 3.4.

The correlation structure and the half-life of a real drug are uncertain.
A design that performs well across conditions is more useful than one that
is optimal in one. The design-spacing pairs with the highest worst-case
power relative to each condition's best are as follows.

| Pattern, first sequence | Spacing (weeks) | Worst relative power | Mean relative power |
|---|---|---|---|
| 10101001 (tied with 10010101) | 4 | 0.78 | 0.92 |
| 10100101 | 4 | 0.77 | 0.91 |
| 10101010 (alternating) | 4 | 0.77 | 0.94 |
| 10011001 | 3 | 0.76 | 0.88 |

Table: Highest worst-case relative power over nine conditions (R1,
verified, `docs/39` Section 6, inspected: `design-search-robust.csv` gives
0.781 and 0.918 for the first row)

The robust designs are alternating or nearly so, at wide spacing. They lose
some power under compound symmetry with long carryover, where frequent
switching is penalized. They retain most of the AR(1) gain. A
near-alternating design at four-week spacing never falls below 78% of the
best power in any of the nine conditions.

### 3.7 Open-label components and block types

#### 3.7.1 Open-label visits

Hendrickson et al.'s Hybrid and OL+BDC designs begin with open-label
visits, often needed for dose titration. In the model, expectancy $\eta_t$
scales the mean and the standard deviation of the placebo factor. That
factor is unrelated to the biomarker, so the higher placebo response during
open-label visits does not bias the interaction slope. It changes only the
noise. The search was repeated with $n_{\text{OL}} = 0$ to 4 open-label
on-drug visits per participant, followed by counterbalanced blinded
sequences over the remaining $8 - n_{\text{OL}}$ visits. Two analyses were
compared, with the open-label visits in or out of the contrast.

| Structure | $t_{1/2}$ | $n_{\text{OL}} = 0$ | 1, in / out | 2, in / out | 3, in / out | 4, in / out |
|---|---|---|---|---|---|---|
| CS | 0.5 | 0.765 | 0.722 / 0.701 | 0.679 / 0.644 | 0.605 / 0.551 | 0.547 / 0.479 |
| CS | 1 | 0.759 | 0.707 / 0.686 | 0.661 / 0.627 | 0.583 / 0.530 | 0.521 / 0.456 |
| CS | 2 | 0.731 | 0.638 / 0.616 | 0.582 / 0.549 | 0.491 / 0.443 | 0.421 / 0.366 |
| AR(1), 20% error | 0.5 | 0.547 | 0.463 / 0.487 | 0.355 / 0.422 | 0.280 / 0.361 | 0.237 / 0.291 |
| AR(1), 20% error | 1 | 0.435 | 0.370 / 0.374 | 0.306 / 0.328 | 0.251 / 0.274 | 0.215 / 0.228 |
| AR(1), 20% error | 2 | 0.314 | 0.257 / 0.258 | 0.217 / 0.228 | 0.181 / 0.192 | 0.160 / 0.163 |
| AR(1), 50% error | 0.5 | 0.400 | 0.358 / 0.352 | 0.311 / 0.311 | 0.262 / 0.261 | 0.231 / 0.220 |
| AR(1), 50% error | 1 | 0.352 | 0.314 / 0.305 | 0.278 / 0.271 | 0.238 / 0.227 | 0.210 / 0.194 |
| AR(1), 50% error | 2 | 0.265 | 0.228 / 0.217 | 0.208 / 0.197 | 0.179 / 0.165 | 0.161 / 0.144 |

Table: Best power by number of open-label visits (R1, closed form,
`docs/39` Section 7). The entry for AR(1), 50% error, half-life 2, two
visits out is 0.197. The source 'corrected' it from 0.196 to 0.197, but
the stored `design-search-open-label-best.csv` gives 0.19650, which rounds
to 0.196. The correction was a rounding error, and we keep 0.197 as printed
only to match the table of the source.

Each open-label visit that replaces a blinded visit costs power under
every structure and half-life. With the better of the two analyses, two
open-label visits cost 0.09 to 0.15 under compound symmetry and 0.09 to
0.13 under AR(1) with 20% error. The cost has two parts. One part is the
lost blinded visit, and the other is the noisier, confounded contribution
of the open-label visits.

Whether to include them in the contrast depends on the structure. Under
compound symmetry, including them is better, plausibly because they add
on-drug information that outweighs their expectancy noise (inferred in the
source). Under AR(1) with 20% error, leaving them out is better, plausibly
because they come early, far from the blinded off-drug visits, and add
noise that the contrast cannot cancel (inferred). With 50% error the two
analyses are close.

The comparison holds the total number of visits fixed. If an open-label
titration phase is clinically necessary, it can be added before the blinded
visits instead of replacing them. Left out of the contrast, it then costs
no power. Neither the source nor this document evaluated that variant.

#### 3.7.2 Blinded-discontinuation and crossover blocks

The Hybrid design has three parts. The open-label lead-in is at weeks 4
and 8. The blinded-discontinuation (BD) block has four weekly observations
at weeks 9 to 12. The crossover (CO) block has two observations four weeks
apart, at weeks 16 and 20. `docs/39` Section 8 asks whether a BD block performs
differently from a CO block, and whether the Hybrid would do better with a
four-observation CO block.

After a common open-label lead-in, one block of four weekly observations
was run four ways with two paths of 35. BD 10/9 is the Hybrid's own, with
the drug stopped after week 10 or week 9. BD 11/9 stops after week 11 or
week 9. CO is on-on-off-off and off-off-on-on. Alternating is on-off-on-off
and off-on-off-on. The AR(1) columns have 20% measurement error.

| Block | CS, no carryover | CS, 0.5 | CS, 1 | AR(1), none | AR(1), 0.5 | AR(1), 1 |
|---|---|---|---|---|---|---|
| BD 10/9 | 0.528 (0.525) | 0.423 (0.416) | 0.274 (0.281) | 0.231 (0.224) | 0.186 (0.186) | 0.129 (0.131) |
| BD 11/9 | 0.450 (0.444) | 0.326 (0.322) | 0.199 (0.208) | 0.219 (0.215) | 0.162 (0.171) | 0.110 (0.107) |
| CO | 0.532 (0.527) | 0.407 (0.413) | 0.249 (0.251) | 0.277 (0.274) | 0.211 (0.215) | 0.137 (0.137) |
| Alternating | 0.532 (0.530) | 0.335 (0.339) | 0.176 (0.170) | 0.356 (0.349) | 0.222 (0.231) | 0.125 (0.118) |

Table: Power of four blinded block types after the open-label lead-in,
closed form with simulated values in parentheses, 5000 trials per design
(R1, verified, `docs/39` Section 8). Column headers give the half-life in
weeks.

Without carryover under compound symmetry, block type does not matter. BD
and CO blocks of equal length and balance have power 0.528 and 0.532. The
BD variant whose paths stop at very different times, three on and one off
against one on and three off, loses 0.08. With carryover under compound
symmetry, the BD block is slightly better, at 0.423 against 0.407 at a
half-life of 0.5 weeks and 0.274 against 0.249 at one week. Its off-drug
observations run up to three weeks after discontinuation, so less
moderation survives, with an off-drug share of 0.33 against 0.38 at one
week. Under AR(1), the CO block is better, at 0.277 against 0.231 without
carryover. In its off-off-on-on sequence the off-drug observations lie
between on-drug observations, so serially correlated noise cancels on both
sides. In the BD block every off-drug observation comes at the end. The
differences between the Hybrid's BD block and the CO block are at most 0.05
in the source, with a range of 0.004 to 0.046.

The second question compares four Hybrid variants, all with the open-label
lead-in at weeks 4 and 8.

| Design | Visits and length | CS, none | CS, 0.5 | CS, 1 | AR(1), none | AR(1), 0.5 | AR(1), 1 |
|---|---|---|---|---|---|---|---|
| Published | 8 visits, 20 weeks | 0.663 (0.666) | 0.580 (0.571) | 0.438 (0.435) | 0.302 (0.297) | 0.257 (0.267) | 0.193 (0.194) |
| Equal visits | 8 visits, 20 weeks | 0.663 (0.673) | 0.638 (0.640) | 0.542 (0.551) | 0.298 (0.300) | 0.284 (0.285) | 0.235 (0.236) |
| CO weekly | 10 visits, 16 weeks | 0.771 (0.772) | 0.676 (0.674) | 0.498 (0.502) | 0.380 (0.385) | 0.314 (0.314) | 0.221 (0.228) |
| CO two-weekly | 10 visits, 20 weeks | 0.771 (0.776) | 0.703 (0.698) | 0.561 (0.580) | 0.355 (0.351) | 0.310 (0.303) | 0.235 (0.234) |

Table: Power of the published Hybrid and three CO-block variants, closed
form with simulated values in parentheses, 5000 trials per design (R1,
verified, `docs/39` Section 8). Published has a BD block of 4 and a CO block
of 2. Equal visits has a BD block of 2 and a CO block of 4 at weeks 14 to
20.

Moving two observations from the BD block to the CO block, with eight
visits and 20 weeks, changes nothing without carryover under compound
symmetry. Power is 0.663 for both. With carryover it helps substantially,
at 0.638 against 0.580 at a half-life of 0.5 weeks and 0.542 against 0.438
at one week. The off-drug observations then fall two to eight weeks after a
discontinuation. Most of the published design's fall one to three weeks
after it. The average off-drug moderation share at one week falls from
0.245 to 0.134.

Adding two observations to the CO block raises power in every condition by
0.03 to 0.12. The residual contrast variance $a^\top C a$ falls from 44.58
to 34.27 at every half-life, corrected from the 46.9 to 36.3 of an earlier
draft (R1, verified). Weekly observations give the shorter trial and are
better under AR(1) without carryover. Two-weekly observations keep the
20-week length and are better under compound symmetry with carryover.
Under AR(1), leaving the open-label visits out of the contrast helps the
designs with a long CO block, at 0.440 against 0.380 for the weekly
four-observation block without carryover. With the equal-visit design it
does not, at 0.263 against 0.298.

The decayed mean moderation of R1 holds moderation at full value at every
on-drug observation, including immediately after a restart. Under the
proportional moderation of `docs/38`, moderation rebuilds after a restart.
`docs/39` did not evaluate that rule. Scripts 22 and 23 did, and Section
3.14 reports the stored values. For the Hybrid at correlation 0.8 under
compound symmetry and no carryover, power falls from 0.663 under the
decayed rule to 0.351 under either proportional rule (R6, closed form).

### 3.8 Schedule effects on the feasibility bound

The sections above rank designs by power under mean moderation, which has
no ceiling. Under covariance moderation, the largest testable biomarker
correlation $c_{bm}^\ast$ depends on the schedule. `docs/34` Section 5
varies the schedule one feature at a time. The refined process uses
covariance moderation, so these effects bear directly on design choice.

The ceiling is exact. By the Schur complement on the biomarker row, two
conditions are equivalent to positive definiteness of the correlation
matrix. The response block $M$ must be positive definite, and
$1 - c_{bm}^2\, g^\top M^{-1} g > 0$. The ceiling is therefore

$$
c_{bm}^{\ast} = \bigl(g^\top M^{-1} g\bigr)^{-1/2},
$$

where $g$ is the vector of correlation weights on the $BR$ positions. A
design's bound is the minimum over its paths. CM and D4 hold the full
ledger. The ceiling is a feasibility bound and not a power statement. A
design that can test a larger $c_{bm}$ is not thereby more powerful.

#### 3.8.1 Compound symmetry: the schedule is irrelevant

Under compound symmetry every block of $M$ combines $I_n$ and the all-ones
matrix $J_n$. For a 0/1 pattern with $n_{\text{on}}$ of $n$ visits on,

$$
\frac{1}{c_{bm}^{\ast\,2}} = a\,\frac{n_{\text{on}}(n - n_{\text{on}})}{n}
  + a_n\,\frac{n_{\text{on}}^2}{n},
\qquad a = [K_1^{-1}]_{33},\quad a_n = [(K_1 + nK_2)^{-1}]_{33},
$$

with $K_1 = (1 - \rho_{cs}) I_3 + (c_1 - c_\times)(J_3 - I_3)$ and
$K_2 = \rho_{cs} I_3 + c_\times (J_3 - I_3)$. The expression contains only
$n$, $n_{\text{on}}$, $\rho_{cs}$, $c_1$ and $c_\times$. Visit times, gaps,
switch counts and order do not appear. `docs/34` verified the agreement
with the numerical ceiling to $2.8 \times 10^{-16}$.

We reproduced the formula for $\rho_{cs} = 0.7$, $c_1 = 0.2$ and
$c_\times = 0.1$ against a direct computation on the full matrix
(reproduced 2026-12-12, `analysis/scripts/whitepaper-checks/d05-cs.R`). Both give 0.346 for $n = 8$ and
$n_{\text{on}} = 4$. They give 0.533 for $n_{\text{on}} = 1$ and 0.467 for
$n_{\text{on}} = 7$. For $n = 16$ and $n_{\text{on}} = 8$ both give 0.247. The
limit falls roughly as $n^{-1/2}$ at a fixed share. No compound-symmetry
design with 16 or more visits and a balanced share can test
$c_{bm} = 0.45$. With eight visits, only the most unbalanced shares can.

The cross-factor parameters enter almost entirely through their difference
$c_1 - c_\times$. For Hybrid path C the compound-symmetry limit is 0.346 at
$(c_1, c_\times) = (0.1, 0)$, $(0.2, 0.1)$, and 0.345 at $(0.3, 0.2)$. It
is 0.378 and 0.377 when the difference is 0, and 0.261 when it is 0.2
(verified, `docs/34` Section 5.1). The AR(1) limit for the same path is
0.485, 0.465 and 0.435 for the first three rows, and not positive definite
when the difference is 0.2.

#### 3.8.2 AR(1): the schedule governs the limit

Under AR(1) every schedule feature examined moves the limit (R4, verified,
`docs/34` Section 5.2). All values below are for $\rho = 0.7$ and no
carryover.

| Design decision | Effect on the largest testable $c_{bm}$ |
|---|---|
| More visits | Lowers it: 0.605 to 0.434 from 4 to 32 visits at 1-week spacing, and 0.758 to 0.358 at 2.5-week spacing |
| More switches | Lowers it: 0.508 to 0.149 from 1 to 15 switches at 1-week spacing, and 0.480 to 0.278 at 2.5-week spacing |
| Shorter gap at the switch | Lowers it: 0.723 at an 8-week gap to 0.331 at a half-week gap, at fixed study length |
| Uniform spacing | Non-monotone: 0.564 at 1 week, 0.619 at 2.5 weeks, 0.494 at 10 weeks. At 0.5 weeks the response block is not positive definite |
| Clustering on-drug visits | Raises it: 0.735 with 1-week gaps on drug and 4-week gaps off, against 0.555 for the reverse |
| More on-drug visits | Lowers it: 0.867 with 1 of 8 on drug to 0.506 with 7 of 8 |
| Order of on-drug visits | Matters: 0.526, 0.497 and 0.447 for three orders with equal visit and on-drug counts |

Table: Effect of schedule decisions on the AR(1) feasibility bound (R4,
verified in `docs/34`)

The number of switches is the most consequential decision under AR(1), and
its cost depends on spacing. At 1-week spacing, going from one switch to
three costs 0.15. At 2.5-week spacing it costs 0.05. The gap across a
switch matters more than the average spacing. With study length fixed,
widening only the switch gap from 1 to 2.5 weeks raises the limit from
0.505 to 0.619.

Two further results complete the lookup. For 16 visits with 8 on drug,
the trade between spacing and switches reverses with switch count. With one
switch, closer spacing gives the higher limit, at 0.52 for 1.5 weeks
against 0.40 for 5 weeks. With fifteen switches the ordering reverses, at
0.15 for 1 week against 0.33 for 5 weeks. Only 4 of the 24 designs in the
grid can test $c_{bm} = 0.45$, all with a single switch and spacing of
2.5 weeks or less.

The paper 01 schedules place one-week gaps at their switches. Replacing a
path's visit times with evenly spaced times over the same study length
raises the AR(1) limit from 0.465 to 0.507 for Hybrid path C. It raises the
limit from 0.452 to 0.545 for OL+BDC path A. The CO schedule is already evenly spaced.
Uneven spacing therefore accounts for just over half of the gap between
the CO limit and OL+BDC, which is 0.093 of 0.167. It accounts for about a
quarter of the gap for Hybrid, which is 0.042 of 0.154 in the source. The source
measures the Hybrid gap against path C at 0.465. The binding path at
half-life 0 is path A at 0.456. The gap to the CO limit of 0.619 is then
0.163, and the share is 0.26 and not 0.27. The remainder for Hybrid is
consistent with its switch count. The source states that this attribution
was not isolated.

The reason is structural. For unit-variance variables, the correlations of
the biomarker with two response visits cannot differ by more than their
own dissimilarity allows:

$$
\bigl|\mathrm{Cor}(B, BR_t) - \mathrm{Cor}(B, BR_s)\bigr|
  \le \sqrt{2\bigl(1 - \mathrm{Cor}(BR_t, BR_s)\bigr)}.
$$

Covariance moderation needs a difference from $c_{bm}$ at an on-drug visit
to about zero at the adjacent off-drug visit. Visits one week apart
correlate at 0.7, so a switch across a short gap uses much of the room. In
the precision form of AR(1), a switch across a gap $d$ contributes about
$1/(1 - \rho^{2d})$, which is large for short $d$. The expression omits the
cross-factor conditioning and explains direction, not size.

#### 3.8.3 Reproduction at the refined process

We reproduced the bounds of `docs/34` Section 4.1 for the `covar`
construct (AR(1) with decaying cross-factor correlation, graded) at
$t_{1/2} = 0$. The result is 0.619 for CO, 0.456 for Hybrid and 0.452 for
OL+BDC at $\rho = 0.7$. The compound-symmetry values are 0.346, 0.346 and
0.352. At $\rho = 0.8$ the `covar` values are 0.627, 0.291 and 0.303 and
the compound-symmetry values 0.256, 0.256 and 0.262 (reproduced
2026-12-12, `analysis/scripts/whitepaper-checks/d05-checks.R`).

The refined process uses the separable form $K \otimes A$. We computed its
bounds at $\rho = 0.7$ and $c_1 = 0.2$ for the three designs and for three
alternating-type schedules. Off-drug correlation weights are
$2^{-t_{sd}/t_{1/2}}$ after first exposure and zero before it. The
carryover is anchored.

| Design | $t_{1/2} = 0$ | 0.2 | 0.5 | 1 | 2 |
|---|---|---|---|---|---|
| CO, 2.5-week spacing | 0.6163 | 0.6163 | 0.6163 | 0.6163 | 0.6163 |
| OL+BDC | 0.4741 | 0.4789 | 0.5082 | 0.5327 | 0.5408 |
| Hybrid | 0.4801 | 0.4852 | 0.5182 | 0.5470 | 0.5611 |
| ABAB 11001100, 2.5 weeks | 0.5207 | 0.5207 | 0.5230 | 0.5336 | 0.5511 |
| Alternating, 1 week | 0.2950 | 0.3022 | 0.3612 | 0.4465 | 0.5193 |
| Alternating, 2.5 weeks | 0.4152 | 0.4152 | 0.4223 | 0.4554 | 0.5041 |
| Alternating, 4 weeks | 0.4591 | 0.4591 | 0.4597 | 0.4686 | 0.4908 |

Table: Feasibility bound on $c_{bm}$ under the refined process, minimum
over paths (R5, closed form, reproduced 2026-12-12, `analysis/scripts/whitepaper-checks/d05-sep.R`)

The Hybrid row reproduces the four values 0.4801, 0.4852, 0.5182 and 0.547
that the plan ledger attributes to a CM reviewer (docs/96 Section 6.1). The
OL+BDC value 0.474 at half-life 0 matches `docs/35` as quoted in that
ledger. The CO bound does not change with half-life because its binding
path is the placebo-first path, which carries no carryover.

The table connects the two halves of this document. The alternating design
is the most powerful design in R1 under AR(1). At 2.5-week spacing its
refined-process bound is 0.415 with no carryover and 0.455 at a one-week
half-life. At 1-week spacing it is 0.295 with no carryover and 0.447 at a
one-week half-life. A refined-process simulation of $c_{bm} = 0.45$ with
those designs then stops on a non-positive-definite matrix at the shorter
half-lives, unless the repair is enabled. The repair lock forbids that for
manuscript drivers (CLAUDE.md, 2026-10-28). At 4-week spacing the bound is
0.459 with no carryover, which exceeds 0.45. The power ranking of R1 and the feasibility
ranking of R5 therefore disagree. Mean moderation has no ceiling, so it
does not show the disagreement. The disagreement is between regimes and not
a numerical error. A refined-process simulation needs the two read
together.

The ceiling says nothing about power. Alternating designs have low contrast
noise under AR(1), and their feasibility bound is also low. We did not
simulate the full refined process for these designs. Section 3.14 reports
stored power under correlation 0.7 and under proportional moderation.

### 3.9 Design from first principles

`docs/68` derives a design from three sets of facts. These are what the
drug does and how fast, who the patients are and what they accept, and how
the outcome behaves statistically over time. The text addresses
undergraduate readers and has exercises, which we omit here.

#### 3.9.1 Properties of the drug

**Onset.** An on-drug period must be long enough for the effect to appear.
Slow onset favors few, long on-drug periods and an early long phase that
doubles as titration. Each restart costs time, because the model resets
time on drug at every re-exposure.

**Offset and carryover.** The response half-life is the time for the
remaining effect on symptoms to halve. It is not the half-life in blood. An
off-drug visit taken before the effect has decayed is coded off but still
carries drug effect. This shrinks the on-minus-off contrast. Off-drug
visits should fall several half-lives after a discontinuation. `docs/39`
Section 5 gives two to six half-lives, depending on the measurement error
and the correlation structure. Under compound symmetry with a two-week
half-life, the best one-switch design has power 0.731 and the best
seven-switch design 0.559 (R1, `docs/39` Section 4). The alternatives are
a washout, which lengthens the trial, or an analysis that models the decay
(D6).

**Reversibility and safety.** An N-of-1 design assumes that the condition
returns toward its untreated state when the drug stops. A drug that cures
or changes the disease course cannot be studied this way. Reversibility is
a precondition and not a design choice. Drugs with rebound need a
controlled stop and monitoring, so frequent visits right after a
discontinuation serve safety and measurement together.

#### 3.9.2 Properties of the population

**Expectancy.** Patients who know they are on drug improve more than
patients who are unsure. If the open-label visits are all on drug and the
blinded visits are a mixture, part of the on-minus-off contrast is an
open-label against blinded contrast. In the Hybrid long data the
correlation between the drug indicator and the expectancy variable is 0.59
(`docs/40` Section 1). The analysis must then model expectancy. The design
consequence is to keep expectancy equal at the on-drug and off-drug visits
that form the contrast.

**Willingness to enroll.** Acutely ill patients may refuse a trial in
which they could start on placebo. A trial that cannot recruit has no
power at all, so this can outweigh any statistical consideration.
`docs/68` Section 5.2 reports the cost from `docs/39`. Two open-label
visits that replace blinded visits cost 0.09 to 0.15 under compound
symmetry and 0.09 to 0.13 under AR(1) with 20% error (R1). The cheaper
option, adding the open-label phase before the blinded visits and leaving
it out of the contrast, was not evaluated.

**Natural history.** Symptoms may change over months. If participants are
on drug early and off drug late, natural improvement looks like a drug
effect. Randomizing when the drug stops creates visits at which some
participants are on drug and others off at the same calendar time. That
comparison is protected by randomization and not by a model of time.

**Dropout and burden.** Longer trials lose more participants. If dropout
depends on treatment, the missing visits are not missing at random. The
design should not be longer than onset and offset require.

#### 3.9.3 Properties of the outcome

The analysis above covers balance, correlation, switches and measurement
error. We add the two points that `docs/68` develops and that the earlier
sections do not.

First, balance. With eight visits, $1/n_{\text{on}} + 1/n_{\text{off}}$ is
0.50, 0.53 and 0.67 for four and four, five and three, and six and two
(reproduced above). Second, randomization and paths. Randomizing to two or
more paths allows between-path comparisons at the same visit and allows
counterbalancing, so that period effects can be estimated and removed. For
the interaction, the path mixture matters less than one might expect
(Section 3.2.3).

The interplay of switches and carryover is the central trade-off. More
switches put on and off visits closer together, which helps under AR(1).
Each switch also creates a contaminated off-drug window, which hurts when
the half-life is long. Under AR(1) with 20% measurement error and a
one-week half-life, power rises from 0.221 with one switch to 0.435 with
seven. Under compound symmetry with a two-week half-life it falls from
0.731 to 0.559 (R1, `docs/39` Section 4).

#### 3.9.4 The prazosin derivation

`docs/68` Section 7 derives the Hybrid design from the facts of the
prazosin trial. Onset is slow, with about 2.5 weeks of titration and 84% of
the effect by week 8. Offset is plausibly short pharmacologically, at 0.1
to 0.2 week, although longer behavioral persistence is possible. The
treatment is symptomatic, so benefit fades off drug. The population is
acutely symptomatic and reluctant to accept placebo at entry. Natural
history may improve over months. The correlation structure is unknown and
plausibly fades with time. The five decisions are as follows.

1. Start everyone on drug, open label, for eight weeks. This answers the
   recruitment problem and doubles as titration. The cost is expectancy
   mixing, which the analysis must model.
2. Then blind, while everyone is still on drug. The drop in expectancy can
   then be seen without a change in drug.
3. Randomize when the drug stops, after week 9 or week 10. At week 10 the
   two groups differ only in drug state, at equal expectancy and calendar
   time. Weekly visits at weeks 9 to 12 place off-drug visits next to
   on-drug ones and monitor safety after stopping.
4. End with a short blinded crossover of two four-week periods in
   randomized order. Four weeks lets a short carryover decay before the
   off-drug visit.
5. Two randomizations make four paths, as in Section 3.2.1.

The same reasoning gives other designs for other facts. These are
illustrations and not evaluated recommendations (`docs/68` Section 7.3).

| Facts | Design that the principles suggest | Evidence |
|---|---|---|
| Fast onset, short carryover, stable condition, placebo accepted | Blinded design alternating every 2 to 4 weeks | R1: near-best in all nine conditions |
| Long carryover, compound-symmetry-like correlation | Few long blocks, a blinded crossover with wide spacing or a washout | R1 |
| Slow onset, placebo accepted | Long blinded on-drug period, then blinded discontinuation, no open label | R1: Hybrid schedule blinded 0.739 against 0.663 |
| Placebo refused at entry, maximum power needed | Open-label phase added before eight blinded visits, left out of the contrast | Not evaluated |

Table: Alternative designs for other facts (`docs/68` Section 7.3)

### 3.10 The Hybrid design against the one-cycle crossover

`docs/68` Section 9 compares the two designs on each criterion. Both have
eight visits over 20 weeks.

| Criterion | Hybrid | Crossover | Better |
|---|---|---|---|
| Recruitment of symptomatic patients | everyone starts on drug, open label | half start on placebo | Hybrid |
| Titration | built into the open-label phase, before any blinded visit | falls inside a blinded measured period | Hybrid |
| Blinding of the contrast | open-label visits are all on drug | constant expectancy | Crossover |
| Balance | 5 and 3 (paths 1, 2) or 4 and 4 (paths 3, 4) | 4 and 4 | Crossover, slightly |
| Contrast noise under compound symmetry | larger | smaller | Crossover |
| Contrast noise under AR(1) | time part 0.36 to 0.45 at 0.8 | time part 0.83 at 0.8 | Hybrid |
| Robustness to carryover with a binary drug indicator | off-drug visits one to three weeks after stopping | placebo-first path free of carryover | Crossover |
| Estimating the half-life from the data | two or three switches per path | one switch per path | Hybrid |
| Dependence on the model of time | drug state mixed with early trial time | period effect separable by design | Crossover |
| Randomized same-visit comparisons | weeks 10, 16, 20 | every visit | Crossover |

Table: Hybrid and one-cycle crossover compared (`docs/68` Table 6, with
Hybrid switch counts corrected to our count)

The evidence behind the rows is as follows. Under compound symmetry the
contrast variance is 35.9 for the blinded crossover and 44.1 and 45.0 for
the Hybrid paths (R1). With decayed mean moderation and no carryover,
power was 0.765 for the crossover and 0.663 for the Hybrid (R1, closed
form, correlation 0.8). Section 3.10.1 reports a simulated G9 power of
0.663 for the Hybrid in a different regime, R3, at $c_{bm} = 0.25$ and no
carryover. The two values are the same to three decimals by coincidence.
They come from different data-generating rules, analyses and correlations,
and they are not the same quantity. Most of the
difference comes from the open-label phase, since the same schedule run
blinded reached 0.739. The rest comes from the five-and-three imbalance of
paths 1 and 2. Under AR(1) the Hybrid's time part is about half the
crossover's (Section 3.4.2). The gain comes from the weekly
blinded-discontinuation visits and the extra switches, and not from the
open-label phase.

Two further points come from the project's simulations. The first concerns
carryover. At a one-week half-life, an analysis with a binary drug
indicator lost a fifth to two thirds of its power in the Hybrid and OL+BDC
designs. It lost a tenth to a sixth in the crossover (paper 02
Introduction, quoted in `docs/68` and not checked here). The Hybrid's
off-drug visits come soon after stopping.

The second concerns time adjustment. In the Hybrid design, a flexible time
adjustment such as a spline raised interaction power. It also raised Type I
error to 0.075 and 0.080 under one-week carryover, against 0.056 for a
linear time term. These rates have 1,000 null replicates per cell and MCSE
0.007 to 0.009. In the crossover all three time adjustments held their
size (`docs/40` Section 1, R2, verified).

#### 3.10.1 Simulated size and power

Two stored simulation grids run both designs under the same extended DGP
(R3). No new simulation was run. The script
`analysis/scripts/tutorial-design/01-co-vs-hybrid-heatmaps.R` reads the
stored summaries and writes tables to `analysis/data/tutorial-design/`.

Grid 1 is paper 01, simrun job 40. It uses analysis G9, $N = 70$,
$c_{bm} \in \{0, 0.25, 0.35, 0.45\}$ and half-lives 0, 0.2 and 1 week.
There are 2,000 replicates per null cell and 1,000 per alternative cell.
Grid 2 is paper 02, simrun job 27. It uses the whole analysis ladder of
`docs/67`, $N = 35$ and 70, and 500 replicates per cell. The null cells
have a one-week half-life. The power cells have $c_{bm} = 0.45$ and
half-lives 0, 0.5 and 1 week. With 500 replicates the MCSE of a rejection
rate near 0.05 is 0.010, so rates from about 0.03 to 0.07 are consistent
with a correct test.

| Design | 0 wk | 0.2 wk | 1 wk |
|---|---|---|---|
| Hybrid | 0.045 (0.005) | 0.051 (0.005) | 0.051 (0.005) |
| Crossover | 0.059 (0.005) | 0.048 (0.005) | 0.049 (0.005) |

Table: G9 Type I error (MCSE) by half-life, $N = 70$, 2,000 nominal
replicates per cell (R3, grid 1, verified in `docs/68` Section 9.1). The
referee found 1,991 to 1,999 fits per null cell, and the MCSE uses the
actual count.

| Analysis | Hybrid, $N = 35$ | Hybrid, $N = 70$ | Crossover, $N = 35$ | Crossover, $N = 70$ |
|---|---|---|---|---|
| E0 | 0.070 | 0.060 | 0.150 | 0.128 |
| G1 | 0.042 | 0.032 | 0.030 | 0.046 |
| G6 | 0.066 | 0.046 | 0.046 | 0.054 |
| G3 | 0.030 | 0.034 | 0.034 | 0.046 |
| G8 | 0.044 | 0.054 | 0.052 | 0.050 |
| G4 | 0.042 | 0.038 | 0.042 | 0.050 |
| G9 | 0.060 | 0.058 | 0.058 | 0.056 |
| G5 (E9) | 0.052 | 0.056 | 0.054 | 0.038 |

Table: Type I error by analysis, one-week half-life, 500 replicates per
cell, MCSE about 0.010 (R3, grid 2, verified in `docs/68` Section 9.1)

G9 holds its size in both designs, with rates of 0.045 to 0.059 in grid 1
and 0.056 to 0.060 in grid 2. The original analysis E0 is liberal in the
crossover, at 0.150 and 0.128, against 0.070 and 0.060 in the Hybrid. E0
has no residual correlation. One plausible reason for the larger excess in
the crossover is untested. Its on and off visits are far apart in time, and
the omitted correlation changes the contrast variance most there.
No analysis other than E0 lies outside 0.03 to 0.07.

| $c_{bm}$ | Half-life | Hybrid | Crossover | Hybrid minus crossover |
|---|---|---|---|---|
| 0.25 | 0 wk | 0.663 (0.015) | 0.351 (0.015) | +0.312 (0.021) |
| 0.25 | 0.2 wk | 0.650 (0.015) | 0.413 (0.016) | +0.237 (0.022) |
| 0.25 | 1 wk | 0.418 (0.016) | 0.387 (0.015) | +0.031 (0.022) |
| 0.35 | 0 wk | 0.919 (0.009) | 0.651 (0.015) | +0.268 (0.017) |
| 0.35 | 0.2 wk | 0.919 (0.009) | 0.626 (0.015) | +0.293 (0.018) |
| 0.35 | 1 wk | 0.669 (0.015) | 0.647 (0.015) | +0.022 (0.021) |
| 0.45 | 0 wk | 0.997 (0.002) | 0.874 (0.010) | +0.123 (0.011) |
| 0.45 | 0.2 wk | 0.994 (0.002) | 0.867 (0.011) | +0.127 (0.011) |
| 0.45 | 1 wk | 0.854 (0.011) | 0.828 (0.012) | +0.026 (0.016) |

Table: G9 power (MCSE) at $N = 70$, 1,000 replicates per cell (R3, grid 1,
verified in `docs/68` Section 9.1). The standard error of the difference
treats the designs as independent.

| Analysis | Hybrid 0 wk | Hybrid 0.5 wk | Hybrid 1 wk | Crossover 0 wk | Crossover 0.5 wk | Crossover 1 wk |
|---|---|---|---|---|---|---|
| E0 | 0.986 | 0.950 | 0.846 | 0.940 | 0.936 | 0.934 |
| G1 | 0.992 | 0.960 | 0.790 | 0.880 | 0.874 | 0.832 |
| G6 | 0.996 | 0.972 | 0.831 | 0.878 | 0.874 | 0.846 |
| G3 | 0.992 | 0.960 | 0.886 | 0.880 | 0.874 | 0.852 |
| G8 | 0.996 | 0.976 | 0.904 | 0.878 | 0.874 | 0.842 |
| G4 | 0.990 | 0.962 | 0.876 | 0.878 | 0.874 | 0.844 |
| G9 | 0.996 | 0.974 | 0.900 | 0.880 | 0.880 | 0.850 |
| G5 (E9) | 0.986 | 0.950 | 0.848 | 0.788 | 0.780 | 0.752 |

Table: Power by analysis at $c_{bm} = 0.45$, $N = 70$, 500 replicates per
cell, MCSE at most 0.022 (R3, grid 2, verified in `docs/68`). E0 power in
the crossover is not comparable, because E0 is liberal there.

Four findings follow. Without carryover the Hybrid is much more powerful.
At $c_{bm} = 0.25$, G9 power is 0.663 against 0.351, a difference of 0.31
(MCSE 0.02). At $N = 35$, $c_{bm} = 0.45$ and no carryover in grid 2 it is 0.85
(MCSE 0.016) against 0.56 (MCSE 0.022), with 500 replicates per cell. This is the interleaving advantage of Section 3.4.2, and the extended
DGP uses AR(1) correlation, which rewards on and off visits close in time.
At a one-week half-life the advantage disappears. The G9 differences are
+0.031, +0.022 and +0.026 at the three effect sizes, and none exceeds two
standard errors. The Hybrid loses a third or more of its power between 0
and 1 week at $c_{bm} = 0.25$, from 0.663 to 0.418. The crossover loses
almost none, from 0.351 to 0.387, and the rise is within Monte Carlo error.

The analysis matters more in the Hybrid. At one week and $N = 70$, the
binary-indicator analysis G1 has power 0.790 in the Hybrid, and the
exposure-weighted G8 has 0.904, a gain of 0.11. In the crossover, every G
analysis lies between 0.832 and 0.852. With G1, the crossover is slightly
more powerful than the Hybrid at one week, at 0.832 against 0.790. Finally,
the simple paired difference G5 suffers most in the crossover, with power
0.752 to 0.788 against 0.832 to 0.880 for the mixed models. Each crossover
participant contributes one on-minus-off contrast between blocks ten weeks
apart, and the AR(1) noise does not cancel between them.

The two grids disagree for one cell. `docs/68` Table 9 gives G9 power 0.854
(MCSE 0.011, about 1,000 replicates) for the Hybrid at $N = 70$,
$c_{bm} = 0.45$ and a one-week half-life. Table 10 gives 0.900 (MCSE 0.013,
500 replicates) for the same cell. The difference is 0.046. Its standard
error is 0.017, so the difference is about 2.7 standard errors. We found no
source that reconciles them, and `docs/96` Section 5.1 assigns the task to
D5 or D9. The two grids may differ in carryover form or parameter set, which
we did not audit. We report both values and do not prefer either. The stored
grid 1 Hybrid cells also have 990 to 999 fits of the nominal 1,000, and grid
2 cells have 497 to 500 of 500.

Paper 01 attributes part of the crossover's deficit at short half-lives to
the analysis. The crossover has constant expectancy and one switch per
path, which gives G9 little information to choose a half-life. Paper 01
did not separate that from the correlation structure (`docs/68` Section 9).

#### 3.10.2 Verdict

Neither design dominates. The Hybrid's statistical advantage is its
interleaving. That advantage exists only if correlation fades with time,
which the project's main simulation assumes and which must be checked for
a real outcome. In the R3 simulations it is large when the half-life is a
few days and absent at one week. The open-label phase is a statistical cost
incurred for recruitment and titration. The crossover is better when
correlation is roughly constant over time, when the analysis is simple, and
when separating period effects cleanly matters most.

A blinded alternating design beats both in R1 and in the stored R6 values
under the decayed rule. Two results limit that conclusion. First, its
refined-process feasibility bound is 0.415 at 2.5-week spacing with no
carryover (Section 3.8.3). Second, the order reverses under the proportional rule of `docs/38`. The
alternating design then has the lowest power of the six designs at
half-lives up to 0.5 weeks (Section 3.14, R6). The conclusion that an alternating design is
best therefore depends on the moderation rule, and the sources do not say
which rule is correct. If patients will not accept placebo, the open-label
start is the reason the trial can run, whatever the ranking.

### 3.11 A parameterized design layer

The simulation code describes a design as a visit schedule, a vector of
expectancies and a list of on-drug paths. `docs/85` proposes a two-level
layer. This section reports the proposal and its coverage as written. The
proposal text is dated 2026-12-04. `docs/85` Section 11 (2026-12-09) records
that version 1 is built in gxn1 (`R/design.R`, `R/presets.R`). We read Section 11 and checked it against `R/design.R`, lines 13 to 44 and 208 to
215. Those lines define `design()` with `phase` and `analyzed`. They also
define a constructor that sets them (inspected). We did not rerun the gxn1 tests.

The low-level specification lists, for each path, the visit times in
weeks, a phase label, the treatment state, the expectancy, an `analyzed`
flag and the allocation weight. Both fields exist in gxn1 `design()`. The `analyzed` flag is
stored, and no function in `R/analysis.R`, `R/simulate.R` or `R/estimand.R`
reads it. A washout visit flagged false therefore still enters the fit
(inspected, `docs/85` Section 11.2).

A randomization point has a visit at which it acts, a set of options that
continue the state sequence, and option probabilities. The paths of a
design are the product of its randomization points, with weights equal to
the product of the probabilities. The Hybrid arises from one point that
chooses the discontinuation time and a second that chooses the crossover
order, giving two by two paths. A paired-cycle design with $k$ cycles has
$k$ points and $2^k$ paths. Randomization points are not an object in gxn1.
The paths are the product of the discontinuation and crossover options, and
`reorder_each_cycle` gives $2^k$ sequences.

| Design | `open_label` | `discontinue_after` | `washout` | `cycles` | `period_visits` |
|---|---|---|---|---|---|
| open label | 8 | none | 0 | 0 | not applicable |
| single-cycle crossover | 0 | none | 0 | 1 | 4 |
| two-cycle crossover | 0 | none | 0 | 2 | 2 |
| OL then blinded discontinuation | 6 | 5 or 6 | 2 | 0 | not applicable |
| Hybrid | 2, then 1 blinded | 3 or 4 | to the crossover | 1 | 1 |
| paired-cycle aggregated | 0 | none | optional | 3 | 1 |
| parallel | 0 | none | 0 | 0 | not applicable |

Table: Presets of the constructor as proposed (`docs/85` Section 4.5).
`docs/85` Section 11 reports that gxn1 builds the CO, two-cycle, Hybrid,
OL+BDC and OL presets, plus alternating and parallel comparators, and that
tests reproduce their schedules, expectancies and paths.

The presets state what each design is, so that reproduction tests have
targets. Seven extensions are named. E1 to E3 add
treatment identity, sequence-specific carryover and a told-versus-given
mapping. E4 and E5 add selection stages and decision rules. E6 adds
staggered starts, and E7 adds cluster units. E1, E2 and E6 change what is
generated. E4, E5 and E7 are structural and belong to the runner.

The constructor should make five validity checks. All paths must have the
same number of visits. Every transition that the carryover model needs must
occur in at least one path. A constant expectancy across visits should
raise a warning that the expectancy term is not identifiable, as in paper
02's `CO` preset. A design with no off-drug visit after an exposure, or no
on-drug visit, should raise a warning that the contrast is not estimable.
The carryover model should be reported next to the design, because
identifiability depends on both. gxn1 builds four of the five. A path-length
mismatch is an error, and the three warnings are notes. The transition
check and the report of the carryover model are not built, because they
need sequence-specific carryover (E2).

The coverage claims rest on an uneven evidence base. Full text was
available for 26 of the 65 assigned papers, and several were read in part
(`docs/85` Section 1). The rest were read from an abstract or metadata. The
covered designs are single-cycle and multi-cycle crossover, open label,
OL+BDC, Hybrid, paired-cycle aggregated N-of-1, ABAB reversal and
multiple baseline with staggered starts. Williams and totally balanced
designs, sequence-specific carryover, response run-in and enrichment,
adaptive designs and stepped wedge designs are not covered. The recommended
order is static two-treatment designs first, then E1, E2 and E6, then the
decision-rule extensions.

The internal acceptance tests of `docs/85` Section 7 pass in gxn1 according
to `docs/85` Section 11.1, which reports 754 checks on 2026-12-09 (not rerun
here). The external targets of Grenet (2020) and Hedges (2023) are not yet
built. `docs/85` Section 11.5 also lists the unused `analyzed` flag as an
open item.

### 3.12 A design procedure

The procedure of `docs/39` Section 10 and `docs/68` Section 8 has ten
steps. We merge them below and add the feasibility check of Section 3.8.

1. State the estimand, here the biomarker-by-treatment interaction.
2. Check reversibility. If the effect does not fade off drug, do not use an
   N-of-1 design.
3. Estimate onset and the response half-life from pharmacology, earlier
   trials or pilot data. Give a plausible range and not a point.
4. Judge the correlation structure and the measurement-error share from
   earlier repeated-measures data on the same outcome.
5. List the population constraints. These are acceptance of placebo at
   entry, tolerance of withdrawal, expected dropout and maximum length.
6. Blind and balance the contrast. Use equal on-drug and off-drug visits at
   equal expectancy. If open-label titration is necessary, we infer that
   adding it before the blinded phase costs less power than replacing blinded
   assessments. No source evaluated that variant.
7. Choose the number of switches and the spacing against the half-life and
   the correlation structure. Space off-drug assessments several half-lives
   after discontinuation, about two under AR(1) without measurement error.
8. Randomize the timing of at least one switch, so that some visits compare
   paths at the same calendar time.
9. Compute the feasibility bound of the schedule with the closed form of
   Section 3.8 before simulating. Leave a margin below it. The bound is not
   a power statement.
10. Evaluate candidates by closed form or simulation across the plausible
    ranges. Prefer a design that stays near the best in all of them. Fix the
    analysis with the design, since estimating the half-life from the data
    needs more than one switch per path.

`docs/39` adds that the best linear contrast among those with weights
summing to zero is proportional to $C^{-1}(\Pi - \bar\Pi_C \mathbf 1)$.
Here $\bar\Pi_C = \mathbf 1^\top C^{-1}\Pi / \mathbf 1^\top C^{-1}\mathbf 1$.
A correctly specified mixed model attains it. E9 weights all on-drug and
all off-drug visits equally, which is not optimal under AR(1). The stated
form corrects an earlier version that omitted the sum-zero projection.

### 3.13 Monte Carlo checks of the closed form

The stratified E9 statistic was simulated directly, with 5000 trials of 70
patients per design. Three groups of designs were simulated. The first is
the best design in each of the nine conditions. The second is the
crossover, ABAB and alternating designs at 2.5-week spacing in every
condition. The third is the best two-visit open-label designs at a one-week
half-life under both analyses. That is 41 designs. The draws come
from the full joint distribution, including AR(1) with measurement error.
Every design agrees with the closed form within two Monte Carlo standard
errors. The largest deviation is 1.97, with mean $+0.35$ (R1, verified in
`docs/39` Section 9). The closed form is, if anything, slightly
conservative. We inspected `design-search-mc-check.csv`. Its first two rows
give $z = -1.54$ and $-0.17$, consistent with the source.

The block comparison of Section 3.7.2 was checked the same way. Each of its
eight designs was simulated with 5000 trials under both structures and three
half-lives, with the open-label visits in and out of the contrast, which is
96 design-conditions. Agreement is within 2.95 standard errors, with mean
$+0.11$. Three of 96 lie beyond 2, fewer than the five or so expected by
chance. The largest deviation is the alternating block under compound
symmetry at a half-life of 0.5 weeks with open-label visits left out, at
0.301 closed form and 0.320 simulated.

### 3.14 Stored power at correlation 0.7 and under proportional moderation

Scripts 22 and 23 evaluate the closed-form E9 power of six designs under
the decayed rule of `docs/39` and under the proportional rule of `docs/38`.
We read the scripts' headers and the stored CSVs and did not rerun them.
The designs are CO, Hybrid, OL+BDC, ABAB, alternating at 2.5-week spacing
and alternating at 4-week spacing. All values use E9 stratified, $N = 70$,
$c_{bm} = 0.25$, and no variation in the drug effect that the biomarker
does not explain ($\sigma_v = 0$). The mean moderation differs by rule.

- **current.** Moderation is 1 on drug and $2^{-t_{sd}/t_{1/2}}$ off drug.
  This is the decayed rule of `docs/39`.
- **prop_zero.** Moderation follows the normalized drug-response curve,
  which restarts from zero at every re-exposure.
- **prop_resid.** Moderation follows the same curve, but a re-exposure
  restarts it from the residual level (`docs/38` Section 7).

`docs/38` calls the decayed rule an approximation to the proportional form.
The stored Monte Carlo checks agree with the closed form. Script 22 has 72
cells of 5,000 trials with maximum absolute $z$ of 2.67 and mean $-0.03$.
Script 23 has 32 cells of 4,000 trials with maximum absolute $z$ of 1.78
(inspected). The checks do not cover every cell of the tables below.

| Design | current 0 | 1 | 2 | prop_zero 0 | 1 | 2 | prop_resid 0 | 1 | 2 |
|---|---|---|---|---|---|---|---|---|---|
| Alternating, 2.5 weeks | 0.549 | 0.422 | 0.262 | 0.064 | 0.060 | 0.056 | 0.064 | 0.086 | 0.090 |
| Alternating, 4 weeks | 0.425 | 0.388 | 0.284 | 0.106 | 0.100 | 0.084 | 0.106 | 0.134 | 0.140 |
| ABAB | 0.339 | 0.296 | 0.224 | 0.085 | 0.077 | 0.065 | 0.085 | 0.085 | 0.082 |
| Hybrid | 0.272 | 0.175 | 0.116 | 0.145 | 0.091 | 0.065 | 0.145 | 0.100 | 0.073 |
| CO | 0.212 | 0.203 | 0.184 | 0.109 | 0.104 | 0.094 | 0.109 | 0.104 | 0.094 |
| OL+BDC | 0.209 | 0.119 | 0.079 | 0.164 | 0.091 | 0.063 | 0.164 | 0.091 | 0.063 |

Table: Closed-form E9 power, separable AR(1) at $\rho = 0.7$ with no
measurement error, by moderation rule and half-life in weeks (R6, inspected
in `csp563-covariance/closed-form-power.csv`, structure `ar0.7`)

| Design | current 0 | 1 | prop_zero 0 | 1 | prop_resid 0 | 1 |
|---|---|---|---|---|---|---|
| Alternating, 2.5 weeks | 0.765 | 0.625 | 0.074 | 0.067 | 0.074 | 0.111 |
| Alternating, 4 weeks | 0.765 | 0.719 | 0.185 | 0.170 | 0.185 | 0.250 |
| ABAB | 0.765 | 0.699 | 0.160 | 0.135 | 0.160 | 0.162 |
| Hybrid | 0.663 | 0.438 | 0.351 | 0.184 | 0.351 | 0.211 |
| CO | 0.765 | 0.743 | 0.379 | 0.354 | 0.379 | 0.354 |
| OL+BDC | 0.562 | 0.294 | 0.438 | 0.197 | 0.438 | 0.197 |

Table: The same comparison under compound symmetry at $\rho_{cs} = 0.8$
(R6, inspected in `proportional-moderation/closed-form-power.csv`)

Three results follow from the tables.

1. Under the decayed rule at correlation 0.7, alternating at 2.5 weeks
   ranks first at half-lives 0, 0.2, 0.5 and 1 (0.549, 0.548, 0.526 and
   0.422). At a two-week half-life, alternating at 4 weeks ranks first, at
   0.284. The Hybrid falls below CO at a one-week half-life, at 0.175
   against 0.203. This is a stored closed-form result at the correlation
   that D5 restates, with mean moderation and no ceiling. It is not R5.
2. Under either proportional rule the order reverses. At zero half-life
   under compound symmetry, CO has 0.379 and OL+BDC 0.438, while
   alternating at 2.5 weeks has 0.074. Under correlation 0.7 at zero
   half-life the order is OL+BDC 0.164, Hybrid 0.145, CO 0.109 and
   alternating 0.064 among these four designs. The Hybrid exceeds both
   alternating designs at zero half-life in both tables. The cause is that the
   proportional curve rises slowly, so designs with long on-drug blocks
   reach a high moderation, and alternating designs never do (inferred).
3. Restarting from the residual level does not count against the Hybrid.
   Its power under `prop_resid` is at least that under `prop_zero` in every
   cell shown, for instance 0.211 against 0.184 at one week under compound
   symmetry. The restart rule raises the alternating designs most, from
   0.067 to 0.111 and from 0.170 to 0.250 at one week under compound
   symmetry. The earlier statement that restart-from-residual would count
   somewhat against CO blocks is not supported by these values. CO has no
   re-exposure after its first on period, so it is unchanged.

The CSP 563 covariance has exponential decay of 0.975 per week plus 10%
white noise. We take the decayed rule, no variation in the drug effect and
half-life 0. Under it, power is 0.949 for alternating at 2.5 weeks and 0.916 at 4 weeks. It is
0.814 for ABAB and 0.712 for the Hybrid. It is 0.470 for OL+BDC and 0.441
for CO (R6, inspected in `csp563-covariance/hybrid-vs-co.csv`). This supplies power for the
statement that interleaving helps more under the measured covariance than
under the extended DGP. The component split of that covariance is an
assumption of script 23.

Two cautions apply. The stored values at correlation 0.7 for the Hybrid
under the decayed rule are 0.272 at half-life 0. The R3 simulations of
Section 3.10.1 give 0.663 (MCSE 0.015) for the Hybrid at the same
correlation and half-life. The two regimes differ in the moderation
mechanism, the analysis, and the effect size scale. The sources do not
reconcile them, and the Hybrid-versus-CO ranking at one week differs
between them. In R3 the Hybrid is slightly ahead (+0.031, MCSE 0.022). In
R6 under the decayed rule the CO is ahead (0.203 against 0.175). We list
this as an open item. Second, whether the decayed or the proportional rule
describes prazosin is not settled by any source we read.

## 4. Limitations

We state each limitation where it applies and collect them here.

1. **Regime.** The power tables of Sections 3.4 to 3.7 use R1, with
   correlation 0.8, decayed mean moderation and no ceiling. We restated
   only the quantities that depend on the correlation matrix and the schedule
   alone. Stored closed-form power at correlation 0.7 exists for six designs
   (Section 3.14, R6). It is for mean moderation with no ceiling, and it
   covers neither the F1 analysis nor covariance moderation. The R6 ranking
   at correlation 0.7 differs from the R3 simulated ranking at one week
   (open item 4).
2. **Fixed visit count and sample size.** The search uses eight visits and
   $N = 70$ in two equal sequences. Trial length varies with spacing. Unequal
   spacing within a trial was not searched.
3. **Correlation structure.** Which structure describes real symptom data
   decides the ranking of designs. One empirical estimate exists, from the
   CSP 563 placebo arm, with monthly measurement and extrapolation to weekly
   lags.
4. **Analysis.** E9 with equal weights was used in R1 and R6. A mixed model with
   the correct covariance would gain, most under AR(1). The recommended
   analysis, F1, was not evaluated in these designs here.
5. **Expectancy.** The placebo factor is unrelated to the biomarker in the
   models. If the biomarker moderated the expectancy response, open-label
   phases would bias the interaction and not only add noise.
6. **Restart rule.** The published code restarts the drug response from zero
   at every re-exposure. If the response rebuilds from its residual level,
   short re-exposure periods change in value. Section 3.14 reports stored
   values under proportional moderation (`docs/38`), for both restart rules.
   The order of designs reverses with the rule. No source we read settles
   which rule describes prazosin.
7. **Not all designs simulated.** The search is closed form. We counted 41
   designs simulated, with all in agreement, and the 96 block comparisons.
8. **Dropout and recruitment.** Neither was modeled jointly with the design.
   The recruitment benefit of open label is a report of Hendrickson et al.
   and not a simulated quantity.
9. **R3 grids.** We did not audit the carryover form or parameter set of the
   simulation grids. The docs/96 plan notes that several earlier runs predate
   a parameter-set remediation.
10. **Replicates.** Simulated values in Section 3.10.1 carry 500 to 2,000
    nominal replicates per cell. At 500 replicates the MCSE is up to 0.022 for
    a power near 0.5. The stored grids have slightly fewer fits than nominal.
    The closed-form values of R6 have Monte Carlo checks in 72 and 32 cells,
    and the rest are unchecked.

## 5. Mathematical annex

This annex keeps what CM lacks. CM holds the general derivations of the
criterion, the AR(1) time part and the closed-form ceiling.

### 5.1 Time part and its use

For a blinded design with constant expectancy and separable AR(1)
correlation, $\mathrm{Var}(\Delta) = (v^\top K v)(a^\top A a)$. For two
designs with the same $v$ and $K$, the ratio of contrast variances equals
the ratio of time parts. The computation is

```r
time_part <- function(weeks, on, rho = 0.8, om = 0) {
  a <- ifelse(on == 1, 1 / sum(on), -1 / sum(1 - on))
  d <- abs(outer(weeks, weeks, '-'))
  A <- (1 - om) * rho^d + om * diag(length(weeks))
  drop(t(a) %*% A %*% a)
}
```

The `om` argument adds the white-noise share $\omega$ of Section 3.3. We set
it to 0.1 with $\rho = 0.975$ for the CSP 563 comparison.

### 5.2 The spacing function

For an alternating design without measurement error, the large-sample time
part is $\tfrac12(1 - \rho^d)/(1 + \rho^d)$ per unit. Each off-drug visit
retains $2^{-d/t_{1/2}}$ of the moderation, so the slope falls by the factor
$1 - 2^{-d/t_{1/2}}$ and its square enters the numerator of $r^2_{\Delta B}$.
The product gives $f(d)$ of Section 3.5. As $d \to \infty$, $f \to 1$. For
small $d$, $f \to 0$ because the first factor vanishes faster than the
second grows. The maximum exceeds 1 when $\rho^d$ is still large at the
spacing where $2^{-d/t_{1/2}}$ has become small. At $\rho = 0.7$ and
$t_{1/2} = 2$ these two conditions do not overlap, which is why the grid
shows no interior maximum.

### 5.3 The compound-symmetry ceiling in one line

The compound-symmetry ceiling depends on the schedule only through $n$ and
$n_{\text{on}}$. The proof is in `docs/34` Section 5.1 and rests on
$M = K_1 \otimes I_n + K_2 \otimes J_n$. The inverse separates into a part
on the constant direction and a part on its complement. A coupling vector
$g$ with $n_{\text{on}}$ ones has projection $n_{\text{on}}/\sqrt n$ on the
constant direction and squared norm $n_{\text{on}}(n - n_{\text{on}})/n$ on
the complement. The formula of Section 3.8.1 follows.

### 5.4 The separable ceiling used in Section 3.8.3

The matrix $M$ is $K \otimes A$ with $K$ a 3-by-3 correlation matrix of
$TV$, $PB$ and $BR$ with off-diagonal $c_1$, and $A$ the AR(1) matrix over
the visit weeks. The vector $g$ is zero on the $TV$ and $PB$ positions and
equals the exposure profile $\Pi_t$ on the $BR$ positions. The ceiling is
$(g^\top M^{-1} g)^{-1/2}$, minimized over the paths of the design.

## 6. Reproduce

| Table or result | Script | Output | Run |
|---|---|---|---|
| Time parts at 0.8 and 0.7, ratios, CSP 563 kernel, `covar` and CS bounds | `analysis/scripts/whitepaper-checks/d05-checks.R` | console only, not stored | reproduced 2026-12-12 |
| $f(d)$ maximizers | `analysis/scripts/whitepaper-checks/d05-fd.R` | console only, not stored | reproduced 2026-12-12 |
| Separable bounds, Section 3.8.3 | `analysis/scripts/whitepaper-checks/d05-sep.R` | console only, not stored | reproduced 2026-12-12 |
| Compound-symmetry formula check | `analysis/scripts/whitepaper-checks/d05-cs.R` | console only, not stored | reproduced 2026-12-12 |
| `docs/39` tables | `analysis/scripts/quick-sim/carryover-closed-form/02` to `05` | `analysis/data/quick-sim/carryover-closed-form/` and `design-search/` | stored, not rerun |
| `docs/68` Section 9.1 tables | `analysis/scripts/tutorial-design/01-co-vs-hybrid-heatmaps.R` | `analysis/data/tutorial-design/` | stored, not rerun |

The four `d05-*.R` scripts are in `analysis/scripts/whitepaper-checks/`.
Their console output is not stored. The `docs/39` commands, from the repository root, are as follows.

```bash
Rscript analysis/scripts/quick-sim/carryover-closed-form/02-design-characteristics.R
Rscript analysis/scripts/quick-sim/carryover-closed-form/03-optimal-spacing.R
Rscript analysis/scripts/quick-sim/carryover-closed-form/04-design-search.R \
  --mc-reps 5000 --cores 6
Rscript analysis/scripts/quick-sim/carryover-closed-form/05-block-comparison.R \
  --mc-reps 5000 --cores 6
```

## 7. Open items

These are conflicts and gaps that we did not settle.

1. **Switch counts (settled).** `docs/39` lists 1 to 2 switches for CO, 2
   for OL+BDC, 3 to 4 for Hybrid and ABAB, and 7 to 8 for alternating. The
   conflict is a counting convention. Script 02 counts the baseline step and
   script 04 does not. This document and `docs/68` use the baseline-free
   counts of 1, 1, 3, 2, 3, 2, 3 and 7 (Section 3.4.2). `docs/39` Section 1
   repeats 'three or four' and should be corrected.
2. **CSP 563 ratio (settled).** The ratio over four Hybrid paths is 0.37 to
   0.43. The sources give 0.37 to 0.41 because they omit path 1. The
   sources should be corrected.
3. **Earlier Hybrid powers.** `docs/39` Section 1 item 2 and Section 3
   report 0.72 to 0.80 under graded covariance coupling, and 0.663 to 0.739
   under decayed mean moderation. The corrected note says the second pair is
   the one that matches the stated rule. We report the second pair.
4. **Regimes disagree.** The alternating design ranks first in R1 under
   AR(1) and in R6 under the decayed rule. It has a refined-process bound of
   0.415 at 2.5 weeks. It ranks last at short half-lives under the
   proportional rule. In R6 under the decayed rule at correlation 0.7, CO
   (0.203) exceeds the Hybrid (0.175) at a one-week half-life. In R3 the
   Hybrid is ahead by 0.031 (MCSE 0.022). The R6 Hybrid power at half-life 0
   is 0.272, against a simulated 0.663 (MCSE 0.015) in R3. No source
   reconciles these. The moderation rule that describes prazosin is not
   settled.
5. **Table 9 against Table 10.** `docs/68` gives 0.854 and 0.900 for one
   cell (Section 3.10.1). The difference is 2.7 standard errors and is
   unreconciled.
6. **E9 against F1.** All closed-form values use E9. F1 is the recommended
   analysis, and no source here gives F1 power for these designs.
7. **Decisions.** Decision 4 of docs/96 Section 7 bears on this document.
   Every closed-form power table here (R1 and the decayed columns of R6) uses
   the decaying rule, in which moderation is 1 on drug and
   $2^{-t_{sd}/t_{1/2}}$ off drug. That is one side of decision 4. The
   proportional rule of `docs/38` is the other side. Section 3.14 shows the
   Hybrid power at correlation 0.8, compound symmetry and no carryover
   falling from 0.663 under the decaying rule to 0.351 under either
   proportional rule. D3 reports that its gradual rule lowers the Hybrid
   mean-shift power from 0.272 to 0.170 at two weeks (quoted from the audit
   of D3 and not checked here). We did not choose a side. Decisions 5, 7 and
   10 do not bear on D5. Decision 5 concerns the stress-test numbers, decision
   7 the G10 null rate, and decision 10 the closed form that D4 reports. We
   settled none of the four.
8. **R3 regime.** The carryover form of simrun jobs 40 and 27 was not
   audited. D10 Section 3.4 holds the master evidence-regime register.
9. **Sources not read.** `docs/85` Sections 3 and 7 to 10 were not read.
   `docs/37`, `docs/38`, `docs/53` and `docs/36` were not read in full.

## 8. Closing points

1. The arrangement of visits matters only if within-patient correlation
   fades with time. Under compound symmetry, balance and blinding are the
   only design levers.
2. At correlation 0.7, interleaving still lowers the contrast variance. The
   Hybrid value is 0.66 to 0.75 of the crossover's and the alternating
   design's is 0.31. The time-part ratios are 0.59 to 0.69 and 0.31.
3. Open-label visits that replace blinded visits cost power, by 0.09 to
   0.15 under compound symmetry at two visits in R1. A variant that adds the
   open-label phase before the blinded visits has not been evaluated by any
   source. We infer that it costs less power, and a simulation should test
   that inference before a trial relies on it.
4. The feasibility bound limits the designs that a refined-process
   simulation can represent. Compute it before simulating. At correlation 0.7
   and no carryover, the alternating design at 2.5-week spacing cannot
   represent $c_{bm} = 0.45$, since its bound is 0.415.
5. In the stored simulations, the Hybrid's power advantage over the
   crossover is 0.31 (MCSE 0.02) without carryover and 0.03 (MCSE 0.02) at a
   one-week half-life. The advantage depends on the half-life.

## Number trace

| Document | Table | Source file | Script | Output file | Run id | Evidence regime |
|---|---|---|---|---|---|---|
| D5 | Evidence regimes | `docs/39`, `40`, `68`, `34` | none | none | none | text |
| D5 | Hybrid paths | `docs/40` Section 2 | `analysis/scripts/whitepaper-checks/d05-checks.R` (switch counts) | console only, not stored | reproduced 2026-12-12 | R2 inspected |
| D5 | Component means | `docs/40` Section 3 | `analysis/scripts/quick-sim/hybrid-design-primer/01-figures.R` | `analysis/data/quick-sim/hybrid-design-primer/hybrid-component-means.csv` | verified in `docs/40` | R2 (anchored) |
| D5 | Per-path slopes | `docs/40` Section 5 | `analysis/scripts/quick-sim/hybrid-design-primer/01-figures.R` | `analysis/data/quick-sim/hybrid-design-primer/interaction-gap-by-path.csv` | verified in `docs/40` | R2 (anchored) |
| D5 | Contrast variance, CS | `docs/39` Section 3 | `02-design-characteristics.R` | `design-contrast-structure.csv` | verified in `docs/39`, inspected | R1 |
| D5 | Time part table | `docs/39` Section 3, `docs/68` Section 6.2 | `analysis/scripts/whitepaper-checks/d05-checks.R` | console | reproduced 2026-12-12 | R1 and R5 |
| D5 | Switch table | `docs/39` Section 4 | `04-design-search.R` | `design-search-by-switches.csv` | verified in `docs/39` | R1 |
| D5 | CS spacing, AR(1) spacing | `docs/39` Section 5 | `03-optimal-spacing.R` | `optimal-spacing-optimum.csv`, `optimal-spacing.csv` | verified in `docs/39`, inspected | R1 |
| D5 | $f(d)$ maximizers | `docs/39` Section 5 | `analysis/scripts/whitepaper-checks/d05-fd.R` | console | reproduced 2026-12-12 | R1 and R5 |
| D5 | Best design per condition | `docs/39` Section 6 | `04-design-search.R` | `design-search-best.csv` | inspected | R1 |
| D5 | Robust designs | `docs/39` Section 6 | `04-design-search.R` | `design-search-robust.csv` | inspected | R1 |
| D5 | Open-label table | `docs/39` Section 7 | `04-design-search.R` | `design-search-open-label-best.csv` | verified in `docs/39` | R1 |
| D5 | Block comparisons | `docs/39` Section 8 | `05-block-comparison.R` | `block-comparison.csv` (closed form), `block-comparison-mc-reps5000.csv` (simulated) | verified in `docs/39`, inspected | R1 |
| D5 | MC checks | `docs/39` Section 9 | `04-design-search.R` | `design-search-mc-check.csv` | inspected, 41 rows, max absolute $z$ 1.974, mean +0.345 | R1 |
| D5 | AR(1) bound effects | `docs/34` Section 5.2 | `analysis/scripts/quick-sim/cbm-ceiling/02-ceiling-determinants.R` | `analysis/data/quick-sim/cbm-ceiling/determinants*.csv` | verified in `docs/34` | R4 |
| D5 | `covar` and CS bounds at 0.7, 0.8 | `docs/34` Section 4.1 | `analysis/scripts/whitepaper-checks/d05-checks.R` | console | reproduced 2026-12-12 | R4 |
| D5 | Separable bounds table | docs/96 Section 6.1 | `analysis/scripts/whitepaper-checks/d05-sep.R` | console | reproduced 2026-12-12 | R5 |
| D5 | CS formula check | `docs/34` Section 5.1 | `analysis/scripts/whitepaper-checks/d05-cs.R` | console | reproduced 2026-12-12 | R4 |
| D5 | G9 size and power, grid 1 | `docs/68` Section 9.1 | `tutorial-design/01-co-vs-hybrid-heatmaps.R` | `g9-size-n70.csv`, `g9-power-n70.csv`, `g9-power-difference-n70.csv` | simrun job 40 | R3 |
| D5 | Ladder size and power, grid 2 | `docs/68` Section 9.1 | same | `ladder-size.csv`, `ladder-power-cbm045.csv` | simrun job 27 | R3 |
| D5 | Design presets | `docs/85` Section 4.5 and Section 11 | none | gxn1 `R/design.R`, `R/presets.R` | inspected, tests not rerun | proposal and gxn1 version 1 |
| D5 | Contrast variance ratios, Section 3.4.2 | `design-contrast-structure.csv` (0.8), referee recomputation (0.7) | scripts 22 and 23 machinery | not stored | referee, not rerun by us | R1 and R5 |
| D5 | Power at 0.7 and under proportional rules | scripts 22 and 23 headers | `22-proportional-moderation-designs.R`, `23-csp563-covariance-designs.R` | `proportional-moderation/closed-form-power.csv`, `csp563-covariance/closed-form-power.csv`, `hybrid-vs-co.csv`, `monte-carlo-check.csv` | inspected, not rerun | R6 |
