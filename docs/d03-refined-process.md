# D3. The refined process
*2026-12-12 06:47 PST*

Author: pmsimstats team

Status: revised draft. Written from `docs/24`, `docs/25`, `docs/32`,
`docs/38`, `docs/44`, `docs/51`, `docs/78`, `docs/91`, `docs/93`,
`series/ch05`, `ch06`, `ch07`, `ch08` and `ch10` as read on 2026-12-12.
The roadmap status column was checked against `R/generateData.R`,
`R/buildtrialdesign.R` and `implementations/` on the same date. Revised
after a referee pass, a correction pass and a cross-document audit on
2026-12-12. No second reader has signed it off. Derivations are cited to
the mathematics compendium (CM) by section and are not repeated.

## 1. Purpose, prerequisites and evidence regime

### 1.1 Purpose

This document specifies the data-generating process that the project
recommends for power simulations of aggregated N-of-1 trials. We call it
the refined process. We state each component, give the reason for each
choice, and report the evidence behind each reason. We also record which
parts of the specification the package implements and which parts remain
proposals.

The document has eight parts. Section 2 gives a one-page summary.
Section 3 holds the main text. Section 3.1 states the specification.
Sections 3.2 and 3.3 treat the response components and carryover on the
mean. Sections 3.4 and 3.5 treat the interaction architectures and the
biomarker coupling. Section 3.6 states the two competing rules for the
onset of the interaction. Section 3.7 gives the roadmap table with its
status column. Section 3.8 gives the feature framework. Section 3.9
reports operating characteristics. Sections 4 to 7 hold limitations, the
annex, reproduction notes and closing points. Section 8 lists open items,
and a number trace table follows it.

### 1.2 Prerequisites

The reader needs the trial designs and the exposure clocks of D1. The
reader also needs the published process and its defects of D2. We refer
to the two outcomes of D2 as the step rule and the compounding
recursion. The notation follows `analysis/report/NOTATION.md`. Where
this document uses a symbol twice we say so.

### 1.3 Evidence labels

We use eight labels. 'Verified (docs/N)' means the cited document ran the
computation and stored the output. We read that document and did not rerun
it. 'Reproduced' means we reran a closed-form computation for this
document. The script is `analysis/scripts/whitepaper-checks/d3-check.R`.
'Inspected' means we read source code or a cited document. 'Quoted' means a
document we read reports a value from a source we did not open. We cite the
document that reports it. 'Derived' means the result follows from an
equation in the cited document. 'Argued' means a reasoned position that no
computation checked. 'Inferred' means a judgment from a pattern in the
sources. 'Unverified' means we did not check it.

Monte Carlo standard errors (MCSE) are given where the source gives
them. Closed-form values are exact and carry no MCSE. Where a source
gives a rate without a replicate count, we say that the source gives
none.

### 1.4 Evidence regime of the results

Three regimes matter, and the reader should keep them apart.

1. Closed-form values are deterministic. They hold for the stated
   construct and design.
2. Quick-simulation values come from the drivers in
   `analysis/scripts/quick-sim/`. The power table of Section 3.9.1 comes
   from the anchored rerun with 500 replicates per cell.
3. Stress-test values come from `11-strawman-stress-test.R`. The stored
   values in Section 3.9.2 used a 0.5-week analysis half-life. The
   project policy since 2026-10-11 is 0.2 week. Decision 6 of `docs/96`
   calls for a rerun at 0.2 week, and decision 5 leaves open which
   stress-test numbers survive. We report the stored numbers as stored
   and do not carry them forward as results.

The numbered regimes above are local to this draft. They map to the master
identifiers of D10 Section 3.4 as follows. Regime 1 is CF. Regime 2 is QS1
for the power table of Section 3.9.1 and GRD for the gradual-onset tables
of Section 3.6. Regime 3 is T1 for the stored 41-cell run and T2 for the
anchored job 15 values. The synthetic checks of this document are SYN.
D3 uses no other regime ids.

Every Rule 1 value in this document rests on one side of decision 4, which
remains open. Rule 2 values stand beside them wherever we have them. At a
half-life of 2 weeks the closed-form power of the mean-shift encoding is
0.272 under Rule 1 and 0.170 under Rule 2 (Section 3.6.5). We do not
choose between the rules.

## 2. Summary for a clinician

A simulation of an N-of-1 trial invents patients and then tests whether a
design and an analysis can recover a known biomarker effect. The answer
depends on how the invented patients behave. This document sets out how
the project invents them.

Each simulated symptom score is a baseline score minus three
improvements. The first improvement comes from the drug. The second comes
from belief that one is being treated. The third comes from the natural
course of the illness. The drug improvement rises over weeks on a
saturating curve. After the drug stops, it fades with a half-life that
the analyst chooses. A biomarker such as resting blood pressure predicts
how large the drug improvement is for each patient.

The refined process differs from the published code of Hendrickson et al.
(2020) in four ways. First, the link between biomarker and drug response
fades after the drug stops, in step with the drug effect. The published
code held the link at full strength, so the simulated biomarker effect
disappeared whenever any carryover was present. Second, the correlation
between visits decays with the time between them. Third, the drug effect
fades from its last on-drug value, and elapsed time is counted once.
Fourth, the code stops when a requested effect size is impossible. The
published code altered the model without a message.

At a correlation of 0.7 between weekly visits, the refined process supports a
biomarker-response correlation of 0.45 in every design and half-life studied.
The published construct supports 0.256 at a correlation of 0.8. Consider the
Hybrid design with 70 participants and a biomarker correlation of 0.25. Under
the published process the simulated power of the interaction test fell from
0.59 to 0.08 at a 0.1-week half-life. Under the refined process it was 0.48.
Each value used 500 replicates, so its MCSE is at most 0.022.

Two limits matter for a clinician. The half-life of benefit after prazosin
stops is not known, so we report results across a range. The rule for how the
biomarker effect builds up in the first weeks on drug is undecided. Section
3.6 states the two candidate rules. The choice changes the sample size
required at a 2-week half-life from 285 to 530 participants in one closed-form
comparison under compound symmetry. The 285 is the decaying rule with
correlation encoding. The 530 is the gradual rule with mean-shift encoding.
The like-for-like decaying rule with mean-shift encoding needs 159
participants at 1 week and 293 at 2 weeks (docs/91 Section 7.4). The
like-for-like ratio at 2 weeks is therefore 530 to 293, which is 1.81. About 8
of the 245 extra participants arise from the encoding.

## 3. Main text

### 3.1 The specification

#### 3.1.1 Named processes

We use four names, as in `NOTATION.md`.

| Name | Meaning |
|---|---|
| the published process | Hendrickson's `generateData()` at commit `58b32a9` |
| the refined process | the recommended process defined in this section |
| `orig` | the covariance construct of the published process as implemented |
| `covar` | the package construct, AR(1) within component with a decaying cross-component block |

Table: Names of the processes

Configurations A to F label covariance and coupling constructs. They come from
`docs/36`. Configuration A is the published construct. Configuration C is
separable AR(1) with graded coupling. Configuration F is AR(1) with the
decaying cross-component block and graded coupling. The refined process is
configuration C at a correlation of 0.7. It uses anchored carryover and a stop
on infeasible matrices. It keeps the published allocation of participants to
paths (docs/44 Section 1, `ch10`). Configuration C alone is only its
covariance and coupling construct.

#### 3.1.2 Components of the specification

The refined process fixes eight components. The table gives each with its
value and its evidence.

| Component | Refined process | Reason |
|---|---|---|
| Decomposition | $Y_{it} = \mathrm{BL}_i - (TV_{it} + PB_{it} + BR_{it})$ | kept from the published process |
| Drug response mean | modified Gompertz in time on drug | kept from the published process |
| Carryover on the mean | anchored, $\mu_{BR,\text{last}}\,2^{-t_{sd}/t_{1/2}}$ | repair, Section 3.3 |
| Within-component correlation | AR(1), $\rho^{\lvert w_t - w_s\rvert}$, $\rho = 0.7$ per week | modeling choice, Section 3.5 |
| Cross-component correlation | separable, $c_1\rho^{\lvert w_t - w_s\rvert}$, $c_1 = 0.2$ | consequence of AR(1), Section 3.5 |
| Biomarker coupling | graded, $c_{bm}$ on drug, $c_{bm}\,2^{-t_{sd}/t_{1/2}}$ off drug after exposure, 0 before | repair, Section 3.5 |
| Infeasible matrices | stop with an error | repair, Section 3.5 |
| Allocation to paths | fixed numbers as published | decision of 2026-10-21 |

Table: Components of the refined process

Two details need statement. The coupling is computed from the time since
discontinuation and not from the response mean. That keeps it independent
of the carryover correction (docs/55 Section 9, as cited in D2). Time on
drug restarts at zero at each re-exposure, so the Gompertz clock restarts
(inspected, `R/buildtrialdesign.R` lines 85 to 106).

The pre-exposure rule is part of the specification. Before the first exposure
no drug response exists, so both the response mean and the coupling are zero.
A rule written as 'coupling equals the decay weight' would return 1 at $t_{sd}
= 0$. It would then couple the biomarker at baseline and at the visits of a
placebo-first path (`ch08`, derived). The package avoids this because `tsd` is
multiplied by an ever-on-drug indicator (inspected, `R/buildtrialdesign.R`
line 105).

#### 3.1.3 Parameters used throughout

The reference values are the compendium defaults. The Gompertz parameters
of the published set are $m = 10.99$ (10.986 in the shipped code),
$d = 5$ and $r = 0.42$ per week for the drug response. The natural course
and the expectancy response both use $m = 6.51$, $d = 5$ and
$r = 0.35$ per week. The standard deviations are 8 for the drug response
and 10 for the other two (docs/25 Section 4, inspected). The reference
biomarker-response correlation is $c_{bm} = 0.45$ (NOTATION.md, rule 2).
The Hybrid design has visits at weeks 4, 8, 9, 10, 11, 12, 16 and 20.

The `simcore2026` driver uses different standard deviations. They are 6, 2 and
8 for the natural course, expectancy and drug response. The driver also gives
the natural course the drug-response curve (docs/25 Section 4, inspected). D1
holds the table of parameter sets. Results quoted below say which set they
used where the source does.

### 3.2 The response components

#### 3.2.1 Why decompose

A lumped model writes improvement as one treatment effect plus error. The
error then absorbs every unmeasured cause. If the true improvement is
four points of drug, six of expectation and one of natural change, a
lumped model attributes eleven points to treatment. It then reads a
cohort with stronger expectations as a cohort with a stronger drug
(docs/24, illustrative).

The decomposition answers cause-specific questions. A biomarker that
predicts the drug component is a pharmacological predictor. A biomarker
that predicts only the expectancy component selects placebo responders. A
biomarker that predicts only the natural course is prognostic. Only the
first answers the precision-medicine question (docs/24, argued).

#### 3.2.2 The three components and their clocks

Each component has its own clock.

| Component | Clock | Meaning |
|---|---|---|
| $BR$, drug response | $t_{od}$, time on drug in the current on-drug period | restarts at 0 on re-exposure |
| $PB$, expectancy response | $t_{pb}$, expectancy-weighted time | resets to 0 at any visit with $\eta_t = 0$ |
| $TV$, natural course | $t$, calendar time in the trial | no reset |

Table: Clocks of the response components

The expectancy weight $\eta_t$ is 1 in open-label phases and 0.5 in
blinded phases. The $PB$ mean and its standard deviation are both scaled
by $\eta_t$ (inspected, `buildSigma()`, lines 365 to 379). A visit with
$\eta_t = 0$ therefore has a $PB$ variance of exactly zero. The stop path
factors only the positive-variance sub-block and draws the degenerate
components at their means (inspected, `R/generateData.R` lines 522 to
546).

The value 0.5 for the blinded phases is an assumption inherited from
Hendrickson et al. We found no source for a specific range in the project
bibliography (docs/24, flagged 2026-10-07). Sensitivity analyses should
vary it.

#### 3.2.3 The modified Gompertz curve

Each component mean follows

$$
G(t; m, d, r) = m\,\frac{\exp(-d\,e^{-r t}) - e^{-d}}{1 - e^{-d}},
$$

where $m$ is the ceiling, $d$ the displacement and $r$ the rate. The
curve passes through zero at $t = 0$ and tends to $m$ as $t$ grows. The
displacement sets the length of the initial lag. The inflection lies at
$t^{\ast} = \ln(d)/r$ (docs/24, docs/25, inspected in `R/utilities.R`).
CM defines the curve and its numerical conditioning in the section on
shipped parameters and landmarks (`sec:invc-gomp-landmarks`).

At the shipped drug-response parameters the landmarks are as follows.

| Landmark | Value | Evidence |
|---|---|---|
| Inflection | 3.83 weeks | reproduced, `d3-check.R` |
| Half of the ceiling | 4.73 weeks | reproduced, `d3-check.R` |
| 90% of the ceiling | 9.21 weeks | reproduced, `d3-check.R` |
| Fraction of ceiling at week 12 | 0.968 | reproduced, `d3-check.R` |
| Fraction of ceiling at the inflection | 0.364 | reproduced, `d3-check.R` |

Table: Landmarks of the drug-response curve, $m = 10.986$, $d = 5$,
$r = 0.42$ per week. Deterministic.

The sources give 3.8, 4.7, 9.2, 97% and 0.36 (docs/24, docs/25, `ch05`).
Our values agree.

The Gompertz curve has three advantages here. It is monotone and
saturating. It is closed form and stable across the parameter ranges the
project uses. It has a long record in tumor and bacterial growth work
(docs/25 Section 5, inspected from the literature). It also has costs,
which Section 3.2.5 lists.

Evaluation of the numerics showed one correction. The loss of accuracy at
very small displacement comes from cancellation in the numerator
$\exp(-d e^{-rt}) - e^{-d}$, and not from the rescaling factor. The
relative error is of order $\epsilon_{\text{mach}}/d$. It is
$6 \times 10^{-9}$ at $d = 10^{-8}$ and $3 \times 10^{-4}$ at
$d = 10^{-14}$, and $d = 0$ returns `NaN` (verified, docs/25 Section 3).
An `expm1` form removes the cancellation. The code guards against
`maxr == 0` but not against small `disp` (inspected, docs/25).

The name 'modified Gompertz' has a different meaning in microbiology,
where it denotes the form of Zwietering et al. with a lag time and a
maximum growth rate. The project usage shifts and rescales the curve to
pass through the origin. We keep the project name and say so in each
document (docs/25 Section 3).

#### 3.2.4 What each design contrast identifies

The components are observed only through their sum. Identification comes
from design contrasts (docs/24, inspected against `docs/40`).

| Contrast | What it isolates |
|---|---|
| on drug against off drug at the same blinded visit | $BR$, because $PB$ and $TV$ match across paths |
| open-label on drug against blinded on drug | the expectancy change, if $BR$ and $TV$ change little |
| off-drug visits | $TV$ plus $PB$ at $\eta_t = 0.5$, plus any residual $BR$ |

Table: Contrasts and the components they identify in the Hybrid design

Every open-label visit in the Hybrid design is on drug. Every off-drug
visit is blinded. Because $\eta_t > 0$ at every visit, $t_{pb}$ equals
calendar time and $TV$ and $PB$ share one clock. The two components are
separated only by the drop in expectancy at week 9 and by their assumed
curve shapes. The drug contrast is clean. The split between $TV$ and
$PB$ is weakly identified (docs/24, inspected).

The published parameter set gives $TV$ and $PB$ identical parameters. The
package documentation of `extracted_rp` calls this a 'tabula rasa' in
which the time course and maximum of the two were assumed equal. The
split between them is an assumption and not an estimate (docs/25
Section 4).

#### 3.2.5 Limits of the Gompertz choice

Docs/25 ranks the limits by their bearing on the interaction test. The
ranking is argued and not simulated, except where noted.

1. Participant heterogeneity is level-only. The parameters $(m, d, r)$ are
   population constants. Participants differ by additive deviations
   around the common curve. A biomarker moves the level and not the
   ceiling or the rate. This matters most for designs whose on-drug
   visits fall on the rising part of the curve.
2. The curve is monotone. It cannot represent response followed by
   relapse during treatment. The process models relapse only as off-drug
   decay, which merges treatment escape with washout. The effect on
   simulated power is plausibly optimistic.
3. The analysis model is linear in time and the true mean is sigmoidal.
   The interaction term is the quantity most exposed to the choice of
   family.
4. The inflection lies at $1/e$ of the ceiling, 0.36 for $d = 5$, against
   0.5 for the logistic curve.
5. The displacement and rate parameters are correlated in a likelihood
   surface. A sweep over one of them also moves the inflection time.
6. Rescaling is numerically unstable at very small displacement. The
   published parameters are far from that region.
7. The name overlaps with Zwietering's form.
8. The Hill and Emax forms are the usual pharmacodynamic choice and were
   not tested.

Paper 07 ran the sensitivity that point 3 requested. It used a 16-cell
factorial with four families, both architectures and two effect sizes.
The design was $N = 70$, OL+BDC, $t_{1/2} = 0$ and 1,000 replicates per
cell. Under covariance moderation the family is exactly inert. Matched
seeds give identical rejection decisions. Under mean moderation with
trajectory-scaled moderation the four powers span 0.743 to 0.782, with
the Gompertz lowest. This value is quoted from the paper 07 abstract in
docs/25. We did not rerun it, and the source states no MCSE. The logistic,
hyperbolic-tangent and piecewise-linear families were tested. The Hill
and Weibull families were not. The 144-cell extension with carryover
remains open (docs/25, `ch05`).

`ch05` summarizes the same result as small differences across families.
We report the span of 0.039 and not the word. The correction made to
docs/25 on 2026-10-07 also applies. An earlier version said that
covariance-moderation signal weights the early trajectory. Paper 07 shows
it does not.

The package now dispatches on a response family through
`trajectoryShape()` and the `br_family` argument of `generateData()`
(inspected, `R/generateData.R` line 383).

#### 3.2.6 Why the analysis model need not match the process

A reader may ask why the data are simulated with three Gompertz
components while the analysis fits a linear mixed model. The reasons are
four (docs/24, argued).

1. The design must supply identifiability. A pure open-label design
   offers no contrast that separates $BR$ from $PB$.
2. Each added parameter lowers the precision of the interaction term. A
   component-matched fit adds about a dozen parameters, half on a
   nonlinear scale. At $N$ from 30 to 150 the variance of the interaction
   estimate is dominated by participant and visit counts.
3. Nonlinear component fits converge less reliably. The convergence rate
   has not been measured in this compendium. An earlier figure of 'below
   90%' had no source and was removed (docs/24).
4. The moderation estimand is robust to the split between $BR$ and $PB$
   for the validation question. A phase-by-treatment indicator answers
   the secondary question of whether the moderation shrinks under
   blinding.

The phase extension has a known aliasing. In the Hybrid design every
open-label visit is on drug. The column for `Dbc` is then an exact linear
combination of the intercept, the phase columns and the `Dbc:phase`
columns. Six columns are added and five parameters are identified
(verified, docs/24 correction of 2026-10-08, rank computed in
`analysis/scripts/compendium-mathematics/check-gompertz-rmanova-cycles.R`).
CM treats the rank in `sec:invb-collinearity`.

The asymmetry between a rich data-generating process and a simple
analysis is deliberate. Simulation lets the analyst specify any structure.
Each parameter that the analysis estimates uses information from the
data and lowers precision for the others. D6 treats the analysis model.

#### 3.2.7 The joint covariance of the components

The components are correlated. Hendrickson's framework parameterizes the
correlation with two constants. The correlation between different factors
at one visit is $c_1$ (code `c.cf1t`). The correlation between different
factors at different visits is $c_\times$ (code `c.cfct`). One joint
matrix per path has dimension $(3K + 2) \times (3K + 2)$ for $K$ visits.
It holds the biomarker, the baseline and $K$ visits of each response. The
Hybrid design has $K = 8$ and so 26 variables (inspected, `buildSigma()`).

The variance of a sum is the sum of variances only when the components
are pairwise uncorrelated. In general the cross-covariances add twice.
Under the project parameters the components are correlated, so any
variance partition must use the full matrix (docs/24, derived).

### 3.3 Carryover on the mean

#### 3.3.1 Two kinds of carryover

Pharmacokinetic carryover is drug that remains in the body. Prazosin left
plasma with a half-life of about 2.3 hours in 24 normotensive volunteers
(Hobbs et al., 1978). Five half-lives, about 12 hours, remove 97% of the
drug. The half-lives of 0.1 and 0.2 week used by Hendrickson et al.
correspond to 17 and 34 hours. They lie on this scale or a little above
it.

Pharmacodynamic carryover is improvement that persists after the drug has
gone. Examples are consolidated sleep, fewer nightmares and recovery of a
physiological set point. Its time course follows the turnover of the
response and not the elimination of the drug. For outcomes measured
weekly or less often, only this kind matters. The simulation half-life is
therefore a response half-life, written $t_{1/2}^{R}$ when the distinction
needs emphasis (docs/38 Section 2, `ch06`).

A response half-life of 0.5 week is 84 hours. That is about 37 times the
plasma half-life of 2.3 hours (reproduced, `d3-check.R`, 36.5). The source
states 36-fold and labels the ratio inferred and not independently
verified (`ch06`, quoted). The appropriate response half-life for prazosin in
PTSD is not known. We therefore report results across the range 0 to 2
weeks. Values near 0.1 and 0.2 week describe a response that returns to
baseline within a day or two. Values of 1 to 2 weeks describe slower
behavioral consolidation.

#### 3.3.2 Anchored decay

The refined process decays the drug-response mean from its last on-drug
value:

$$
\mu_{BR,t} = \mu_{BR,\text{last}}\,2^{-t_{sd,t}/t_{1/2}}.
$$

The published code instead multiplies the previous visit's already-decayed
mean by the decay factor for the cumulative time since discontinuation.
At the $k$-th consecutive off-drug visit the factors multiply, and elapsed
time is counted more than once from the second off-drug visit. The two
forms agree at the first off-drug visit of each run (derived, docs/53,
as cited in `ch06`). D2 treats the defect in full.

The next table gives Hybrid path 1 at $t_{1/2} = 1$ week with
$\mu_{\text{last}} = 10.187$.

| Visit | Week | $t_{sd}$ | Compounding | Anchored |
|---|---|---|---|---|
| BD3 | 11 | 1 | 5.094 | 5.094 |
| BD4 | 12 | 2 | 1.273 | 2.547 |

Table: Carryover mean by form, Hybrid path 1, $t_{1/2} = 1$ week.
Verified (docs/53 Section 6.2) and reproduced (`d3-check.R`, 5.0935,
1.2734, 2.5468). Deterministic.

The `ch06` copy of the table also lists a week 20 row, $t_{sd} = 4$,
with 0.268 under both forms. Docs/53 Section 6.2 explains the value. Week
20 is the first off-drug visit of a new run after re-exposure at week 16,
where $G(4) = 4.2813$. Both forms then give $4.2813 \times 2^{-4} = 0.2676$
(inspected, docs/53 Section 6.2). The anchor is the week 16 mean and not
the week 8 value of 10.187.

The largest shortfall of the published mean against the intended mean
over all off-drug visits is 1.273 points in the Hybrid design at one week
(quoted, docs/53 Table 5). It is 2.238 points at two weeks and 0.478 at
half a week. In the crossover design it is 0.262 points at one week and
1.044 at two weeks.

A paired simulation with 500 replicates (Hybrid, $N = 70$, $c_{bm} = 0.25$)
found that replacing the recursion by the anchored form changed the
interaction estimate by at most 0.005. At most 4 of 500 test decisions changed
at half-lives up to 2 weeks (quoted, docs/53 Section 8.3 via `ch06`). The
comparison used the published `lmer` analysis with a binary on-drug indicator
and not the recommended analysis F1. The recursion therefore changes the
interaction test by at most 0.005 in the estimate and 4 decisions in 500 at
these settings. D2 reports its larger effect on the treatment-effect bias.

#### 3.3.3 The 2024 revision and the scale factor

The 2024 upstream head adds a scale factor $s_f$ with default 2 to the
exponent. At the first off-drug visit the mean is then understated by the
factor $2^{-t_{sd,1}/t_{1/2}}$. The scale factor acts on the mean. Its
counterpart in the correlation matrix is the ratio-graded coupling of
Section 3.5. The refined process uses no scale factor (`ch06`, inspected).

#### 3.3.4 Decay families

The tidyverse collection implements three decay forms through
`carryover_decay()`. They are exponential, linear and Weibull. The `nof1power`
collection adds a fourth, the power form (inspected,
`implementations/tidyverse/R/functions.R` line 50 and
`implementations/nof1power/R/carryover_models.R` line 42). The first three
give a value of 0.5 at the half-life. The power form gives $(2/3)^p$, which is
0.544 at the default $p = 1.5$. It equals 0.5 only at $p = \ln 2/\ln 1.5
\approx 1.71$ (derived, `ch06`, corrected 2026-10-08). The Weibull form
recovers the exponential at shape $k = 1$.

Paper 02 tests $k$ in 0.25, 0.5, 2 and 4. The advantage of the
exposure-weighted analysis widens under the light-tailed shapes and
narrows under the heavy-tailed ones (paper 02 abstract, as cited in
`ch06`, not rerun). The package `R/generateData.R` applies the
exponential form only. The tidyverse code applies the chosen form to both
the mean and the correlation, and `docs/93` records the same for
`nof1power` (inspected for the tidyverse code only).

#### 3.3.5 Restart on re-exposure

Every current process restarts the Gompertz clock at zero when the drug
resumes. For a participant at near-full response at week 10, the curve
credits $G(4) = 4.28$ of 10.99 at week 16. That is 39% of the ceiling
(reproduced, `d3-check.R`, 4.283 and 0.390, against 4.28 and 39% in
docs/51 and `ch06`). The rule understates the on-drug response in the
crossover phase for a drug whose benefit persists.

Restart from the residual is a drug-specific choice. For a drug that is
re-titrated, as prazosin is because of first-dose hypotension, restart from
zero is defensible. Restart from the residual is a feature of the turnover
model of Appendix D. It is roadmap step 7 and is not implemented.

### 3.4 Interaction architectures and the units of the estimand

#### 3.4.1 The architectures

Two architectures place the biomarker-by-treatment interaction in the
data. A third combines them.

Covariance moderation places the interaction in the joint normal
distribution. The correlation of the biomarker with the drug response is
$\mathrm{Cor}(B_i, BR_{it}) = c_{bm}\,g_t$, where $g_t$ is the coupling
profile of Section 3.5. The code value is
`dgp_architecture = 'mvn'`. Hendrickson et al. introduced this form.

Mean moderation shifts the drug-response mean after the draw. The shift is
$\beta_{bm}\,b_i\,\sigma_{BR}\,\Pi_t$, where $b_i$ is the standardized
biomarker and $\Pi_t$ is the exposure profile. The code value is
`dgp_architecture = 'mean_moderation'`. The plain profile is 1 on drug and
0 off drug. The decayed profile is $2^{-t_{sd}/t_{1/2}}$ off drug.

The dual-channel architecture applies both channels with independent
weights $c_{bm,A}$ for the mean and $c_{bm,B}$ for the covariance. The
code value is `'combined'`. The two channels add on the covariance scale,
so the effective on-drug coupling is $c_{bm,A} + c_{bm,B}$ (derived,
`ch07`). The mean channel stops when the drug stops. The covariance
channel supplies the graded off-drug coupling (inspected, `R/generateData.R`
lines 195 to 232 and 449 to 464). Paper 11 treats this architecture. Its
boundary cells, which should reduce to the two single-channel cases, have
not been rerun with a driver that matches paper 01 (`ch07`, open item).

The package offers further branches that combine with the refined process.
Three are couplings of a contaminated biomarker. The first is to the
expectancy response (`c.bm.pb`). The second is to the natural course
(`c.bm.tv`). The third is to baseline severity (`c.bm.bl`). The package also
offers reduced component sets and alternative response families (inspected,
`R/generateData.R`). The three prognostic couplings let an analysis be tested
against a biomarker that acts without the drug. Docs/44 Section 4 listed the
natural-course coupling as missing. The code now has it. This is a change
since that paper was written.

#### 3.4.2 Conditional equivalence

Conditional on the biomarker, covariance moderation is mean moderation
with a smaller residual variance (derived, `ch07`, docs/51 Feature 5):

$$
\mathbb{E}(BR_{it} \mid B_i) = \mu_{BR,t} + c_{bm}\,g_t\,\sigma_{BR}\,b_i,
\qquad
\mathrm{Cov}(BR_{i\cdot} \mid B_i) = \Sigma_{BR} - c_{bm}^2\sigma_{BR}^2\,
\mathbf{g}\mathbf{g}^{\top}.
$$

The covariance form is therefore mean moderation with profile
$\Pi_t = g_t$ and strength $\beta_{bm} = c_{bm}$. The residual covariance
loses a rank-one term. A check on Hybrid path 1 under graded coupling at
$t_{1/2} = 1$ week agreed to machine precision (quoted, `ch07`,
`check-coupling-closed-form.R`). CM gives the derivation in the sections
on the two architectures and the coupling rules.

The difference in power between the two architectures at matched
strength reflects two things. One is the
exposure profile. The other is the encoding, because the correlation
encoding lowers the residual variance of the contrast. We return to this
in Section 3.6.

#### 3.4.3 Estimand and units

The interaction estimand is the coefficient of the centered biomarker by
$D_{bc}$ term. Under both single-channel architectures it equals

$$
\beta_{bm:D} = -\,c_{bm}\,\frac{\sigma_{BR}}{\sigma_{bm}} \quad
(\text{covariance}), \qquad
\beta_{bm:D} = -\,\beta_{bm}\,\frac{\sigma_{BR}}{\sigma_{bm}} \quad
(\text{mean}),
$$

per raw biomarker unit and per unit of $D_{bc}$ (`ch07`, derived). With
no carryover the sign is negative because $Y$ subtracts $BR$. At
$c_{bm} = 0.25$, $\sigma_{BR} = 8$ and $\sigma_{bm} = 15.36$ the value is
$-0.130$ (derived, recomputed by hand in R, not part of `d3-check.R`).
Paper 01 reports a mean estimate of
$-0.126$, which matches within the sampling variation of the run
(docs/78 Section 1, source gives no MCSE for the estimate).

Papers 01 and 02 use different scales (docs/78).

| Source | Biomarker in the model | Coefficient per |
|---|---|---|
| Paper 01, reruns of Hendrickson's code | raw | raw unit |
| Paper 01, A4 on the Figure 4B grid | standardized by the process mean and SD | SD |
| Paper 01, stress test | centered at the sample baseline mean | raw unit |
| Paper 02, all analyses | standardized by the process mean and SD | SD |
| Package `lme_analysis()` | raw | raw unit |

Table: Biomarker scale by analysis (inspected, docs/78 Section 1)

Paper 02 states its target as $\theta = -c_{bm}\sigma_{BR}$. At
$c_{bm} = 0.45$ this is $-3.6$ (derived, recomputed by hand in R, not part of
`d3-check.R`). The two scales
differ by the factor $\sigma_{bm} = 15.4$ in parameter set 1, and neither
paper stated this when docs/78 was written. Docs/78 records that the
statements were added to the text of both papers on 2026-11-23.

#### 3.4.4 When scale does not change the test

Replace the biomarker $B$ by $(B - a)/s$ in a model that contains an
intercept, $B$, a drug term $X$ and the product $BX$. The two design
matrices span the same space. Fitted values, likelihood and residuals are
identical. The interaction coefficient and its standard error are both
multiplied by $s$, so the $t$ statistic is unchanged (derived, docs/78
Section 2). The REML likelihood changes by a constant. The CR2
adjustment depends on the hat matrix, which depends only on the column
space. The Satterthwaite degrees of freedom follow. The AIC comparison of
candidate half-lives is unchanged because every candidate shifts by the
same constant.

Docs/78 checked this on 20 synthetic data sets of 70 participants with 8
visits each, fitted raw and standardized. The ratio of interaction
estimates was 15.4 in every data set. The largest differences in $t$,
degrees of freedom and $p$ were below $10^{-9}$ (quoted, docs/78
Section 2, script
`analysis/scripts/quick-sim/biomarker-scaling/01-invariance-check.R`).
The result held for the published `lmer` analysis and for the paper 02
`nlme` core with `corCAR1` and CR2.

The argument needs every term containing $B$ to appear with its
lower-order terms. A0 to A4, the baseline-row version of A4, the
expectancy model F1 and Hendrickson's analysis all satisfy this.

#### 3.4.5 When scale does change the test

The free-baseline model of the stress test does not satisfy the
condition. It is `Sx ~ bmc + t + X + bmc:X + bmc:bl0`, where `bl0` is 1
at the baseline visit and 0 elsewhere, and it has no `bl0` main effect.
Shifting the biomarker by $a$ adds $a$ times `bl0` to the span of the
`bmc:bl0` column. A centered biomarker lets only the slope differ at
baseline. A raw biomarker also moves the baseline mean, which is a
different model.

Docs/78 measured the difference on synthetic data with 300 replicates per
setting. The MCSE of a rejection rate is about 0.015.

| Setting | Rejection, raw | Rejection, centered | Mean estimate, raw | Mean estimate, centered |
|---|--:|--:|--:|--:|
| Null, baseline on trend | 0.067 | 0.067 | 0.0042 | 0.0053 |
| Null, baseline 5 points off trend | 0.060 | 0.067 | 0.0126 | 0.0053 |
| $\beta = -0.13$, baseline 5 points off trend | 0.947 | 0.923 | $-0.1174$ | $-0.1247$ |

Table: Free-baseline model, raw against centered biomarker. Verified
(docs/78 Section 3, 300 replicates per setting). Estimates are per raw
unit.

The rejection rates differ by less than two MCSE, so we claim no
difference in size or power. The individual fits do differ. The $p$-values
of raw and centered fits differed by up to 0.66 within one data set. When
the baseline lies off the linear trend, the raw fit moves the mean
estimate away from the true $-0.13$ and the centered fit does not.

The stress test centers at the sample baseline mean, so it fits the
intended model. The centering rule belongs to the model definition. We
state it with the definition of the analysis in D6.

#### 3.4.6 Open questions on scale

Docs/78 lists four open questions. The checks used synthetic data with a
simple design and not the process of paper 01. The size of the
free-baseline difference under the stress-test process is unknown. The
stress test has not been rerun with a raw biomarker in the free-baseline
model. The coverage loss from standardizing by a sample SD has not been
measured. At $N = 70$ the sample SD varies by about 8.5% (reproduced,
$1/\sqrt{2(N-1)} = 0.0851$). The scale of the 'own implementation'
estimates in paper 01 was inferred and not traced.

#### 3.4.7 The power contrast between architectures

At matched total $N = 70$ in the Hybrid design, the relative power loss
under carryover is 15.4% for covariance moderation against 6.9% for mean
moderation (inspected, `NOTATION.md` lines 507 to 516). `NOTATION.md`
gives no half-life for the figure. The half-life of 0.5 week appears only
in `ch07` at line 298. The figure was computed for a version of paper 01
before the 2026-10-07 restatement. No live manuscript narrates it. A
referee pass of 2026-10-07 had also flagged that the original comparison
used non-comparable absolute-power baselines across architectures
(`CLAUDE.md`). We cite `NOTATION.md` Part 2 for
the figure and do not cite paper 01. The older contrast of 40 to 60%
against 8 to 13% is superseded.

Mean moderation with the plain profile has flat power across half-lives. The
closed-form power of the paired contrast is 0.681 at half-lives of 0 and 0.1
week. It is 0.682 at 0.2 week and at every longer half-life. The design is
Hybrid with $N = 70$, $\beta_{bm} = 0.25$ and compound symmetry (quoted,
docs/91 Table 1, and D4 Section 3.6). Paper 01 calls the flatness a coding
choice. The drug effect carries over, and the moderation is not coded to carry
over with it. Section 3.6 returns to this point.

Configurations D and E carry the same message in simulation. The Hybrid
design at $c_{bm} = 0.30$, $N = 70$ and 500 replicates gave the following.

| Configuration | $t_{1/2} = 0$ | 0.1 | 0.2 | 0.5 | 1 |
|---|---|---|---|---|---|
| D, mean moderation, compound symmetry | 0.78 | 0.75 | 0.74 | 0.77 | 0.73 |
| E, mean moderation, separable AR(1) | 0.67 | 0.65 | 0.67 | 0.66 | 0.65 |

Table: Power under mean moderation, Hybrid, $c_{bm} = 0.30$, $N = 70$.
Quoted (`ch07` from docs/36 Section 6.8, lines 911 and 912, and
`power-summary-reps500-car1-anchored.csv`). The replicate count of 500 is
that of the power-summary file named in `ch10`. The MCSE of a power near
0.7 at 500 replicates is 0.020.

In the crossover design D gives 0.85 and E gives 0.44 at the same
strength. Compound symmetry against separable AR(1) at 2.5-week spacing
accounts for the difference (quoted, `ch10`).

#### 3.4.8 A latent-class reading

Paper 03 asks which mechanism a covariance model could summarize if the
truth were a discrete responder class. Let the class label satisfy
$Z_i \mid B_i \sim \mathrm{Bernoulli}\{\mathrm{expit}(\psi_0 + \psi_g
b_i)\}$. A two-component mixture with class-dependent means and a common
within-class covariance has second moments that a single normal
reproduces with $c_{bm}^2 = f_B f_{BR}$. Here $f_B$ and $f_{BR}$ are the
between-class variance fractions of the biomarker and of the drug
response (derived, `ch07`, docs/51 Feature 5). The approximation fails for
strongly bimodal responses, a step-function gating and class-varying
within-class covariance. CM treats the reading in the section on a
latent-variable reading of covariance moderation.

#### 3.4.9 Biological rationale

Hendrickson et al. justify covariance moderation by the probabilistic
nature of prediction. A high-biomarker patient is likely to respond well
but not certain to. Mean moderation asserts that the biomarker fixes the
drug effect, which is the standard precision-medicine model. Mean
moderation has no ceiling on its strength and no positive-definiteness
constraint from the biomarker row (docs/36 Section 6.3, as cited in
`ch07`). It changes the model and does not repair it.

### 3.5 Biomarker coupling under carryover: four differences

The refined process differs from `orig` in four components. Docs/32
asks of each whether it repairs a defect, is a defensible choice or
follows from another change.

| Component | `orig` | refined |
|---|---|---|
| Within-factor correlation | $\rho_{cs}$ at every lag | $\rho^{\lvert w_t - w_s\rvert}$ |
| Cross-factor correlation, $t \neq s$ | $c_\times$ | $c_1\rho^{\lvert w_t - w_s\rvert}$ |
| Coupling off drug (Rule 1, see Section 3.6) | 0 or $c_{bm}$ | $c_{bm}e^{-\lambda t_{sd}}$ |
| Carryover on $\mu_{BR}$ | recursive | anchored |

Table: Four differences between the published and refined processes
(docs/32 Section 2, `ch10`)

Docs/32 classifies the first change as a modeling choice. It classifies
the second as a consequence of the first. It classifies the third as a
repair. It classifies the fourth as a correction made by this project and
not an architectural difference. We take them in order of how strongly we
defend them.

The refined cross-factor entry differs from the package. The package
uses $c_1$ at the same visit and $c_\times\rho^{\lvert w_t - w_s\rvert}$
at different visits, with $c_\times = 0.1$. The refined process uses
$c_1\rho^{\lvert w_t - w_s\rvert}$ at every lag with one constant $c_1$.
Section 3.7 records this as step 5.

#### 3.5.1 The coupling vector is a repair

The published code sets the biomarker-response correlation to $c_{bm}$
wherever the response mean is nonzero. Carryover keeps the mean nonzero
after discontinuation. In the Hybrid design every path begins on drug, so
at any positive half-life every off-drug visit after exposure receives
the full $c_{bm}$. The coupling vector is constant, $\tilde r =
c_{bm}\mathbf{1}_n$ (inspected, `58b32a9`, `R/generateData.R` lines 83 to
92 and 131 to 138, as cited in docs/32).

The interaction is identified by the coupling varying between on-drug
and off-drug visits. A constant coupling describes a biomarker that
correlates with the response equally on and off drug. That is a
biomarker main effect and not an interaction. Under the published rule
the loss is a jump at $t_{1/2} = 0$, and it is not gradual (derived,
docs/37 and docs/32 Section 3.2). Carryover should blur the contrast and
should not equalize it at full strength.

The refined rule gates on the drug indicator and decays with time since
discontinuation:

$$
\tilde r_t = \begin{cases}
c_{bm}, & \text{on drug},\\
c_{bm}e^{-\lambda t_{sd,t}}, & \text{off drug after exposure},\\
0, & \text{before first exposure,}
\end{cases}
\qquad \lambda = \ln 2/t_{1/2}.
$$

For $c_{bm} = 0.45$ and $t_{1/2} = 1$ week the values are 0.45 on drug and
0.225 and 0.113 at one and two weeks off drug (quoted, docs/32
Section 3.4, reproduced in `d3-check.R`). The contrast survives and
narrows as residual exposure decays.

Docs/32 is explicit about the standing of the change. The rule is not a
recovery of what the published code tried to do. It departs from what the
code does. The warrant is the stated rationale of Hendrickson et al.
that the biomarker is informative because it shares variance with
drug-responsive physiology (docs/32 Section 3.4). A coupling that persists
undiminished through a washout does not express that rationale.

The pharmacokinetic argument supports the rate. Suppose each patient's
drug effect decays by the same factor $\phi_t = 2^{-t_{sd}/t_{1/2}}$. The
off-drug conditional means at standardized biomarker values $\pm 1$ are
$\phi_t(\mu \pm c_{bm}\sigma_{BR})$ and the spread is $\phi_t$ times the
on-drug spread. Matching it to the conditional-normal spread
$2c_{bm}g_t\sigma_{BR}$ gives $g_t = \phi_t$ (derived, `ch08`).

For Hybrid path 1 at $t_{1/2} = 1$ week and $c_{bm} = 0.5$ the ratio of spread
to mean is 0.785 on drug and 0.785 under graded coupling off drug. It is 0
with zero coupling and 1.57 under the step rule (quoted, `ch08`,
`check-historical-results.R` block G, not rerun). Only graded coupling keeps
the ratio at its on-drug value.

Two qualifications apply. The premise is decayed mean moderation. The argument
fixes the conditional mean and says nothing about the conditional variance.
The construct keeps $\mathrm{Var}(BR_{it} \mid B_i) = \sigma_{BR}^2(1 -
c_{bm}^2g_t^2)$, which is close to $\sigma_{BR}^2$ off drug, whereas a decay
of the whole drug-dependent deviation would shrink it by $\phi_t^2$ (`ch08`,
from docs/legacy/23 Section 5.8). The argument also supports an exponential
decay at the carryover rate and no other shape. Weibull coupling is a
counterfactual that the package does not implement.

Whether graded decay is structurally required is an open point. Paper 02
argues that a step coupling which detects the pre-exposure zero correctly
is internally consistent. On that view the collapse is a property of the
specific published definition and not of step functions in general.
Graded coupling is preferred on pharmacokinetic grounds and not on
structural grounds (`ch08`, unresolved note). We record the point as open.

At $t_{1/2} = 0.1$ week every off-drug visit has $t_{sd} \ge 1$ week, so
$\bar g_{\text{off}} \le 2^{-10} = 0.00098$ (reproduced, `d3-check.R`).
The coupling gap exceeds 0.999. As $t_{1/2} \to \infty$ the graded rule
tends to the step rule (`ch08`, derived).

#### 3.5.2 The within-factor form is a modeling choice

Compound symmetry assigns one constant to every pair of visits. On the
Hybrid schedule at $\rho_c = 0.7$ the AR(1) correlations are 0.700 for a
gap of 1 week, 0.240 for 4 weeks and 0.003 for 16 weeks (reproduced,
`d3-check.R`). Compound symmetry gives 0.70 for all three. Under AR(1)
the near pair is about 211 times more strongly correlated than the far
pair.

Compound symmetry is not an error. It is the correlation induced by a
participant random intercept. It is exchangeable and has one parameter.
In a design with few, evenly spaced visits the two forms nearly coincide.
Our claim is that the Hybrid schedule mixes gaps of one and four weeks
and that the two should not be treated alike. We do not find the
compound-symmetric claim credible for a fluctuating condition measured
over five months (docs/32 Section 4.1).

We hold the choice as a judgment and not as a finding. The value
$\rho = 0.7$ per week is an unestimated assumption about the
autocorrelation of PTSD symptoms (docs/44 Step 6). Results across values
of $\rho$ are not directly comparable.

#### 3.5.3 The ceiling and what changes it

The ceiling $c_{bm}^{\ast}$ is the largest $c_{bm}$ for which every path's
matrix is positive definite. Drop the baseline row and column. Write $M$
for the correlation block of the response factors and $\tilde r =
c_{bm}v$ for the coupling extended by zeros. The matrix is positive
definite if and only if $M$ is positive definite and $1 - \tilde
r^{\top}M^{-1}\tilde r > 0$. The ceiling is

$$
c_{bm}^{\ast} = \bigl(v^{\top}M^{-1}v\bigr)^{-1/2}
$$

(derived, docs/32 Section 8). The ceiling depends on how the coupling
pattern sits relative to $M^{-1}$. This is why the coupling change moves
it as much as the correlation change does. CM gives the closed forms in
the ceiling sections. D4 holds the ledger.

The next table gives the binding cell, the minimum over designs at
$t_{1/2} = 0$, by correlation and construct.

| $\rho$ ($\rho_{cs}$ for compound symmetry) | Compound symmetry | AR(1), decaying cross (F) | Separable AR(1) (C) |
|---|---|---|---|
| 0.8 | 0.256 | 0.291 | 0.440 |
| 0.7 | 0.346 | 0.452 | 0.474 |
| 0.6 | 0.410 | 0.457 | 0.462 |
| 0.5 | 0.458 | 0.448 | 0.448 |

Table: Graded-coupling ceilings on $c_{bm}$. Verified (docs/44 Step 6,
`ceilings-graded-by-rho.csv`). Deterministic.

At $\rho = 0.8$ and $0.7$ carryover raises or keeps every ceiling. At
$\rho = 0.5$ the crossover ceilings at $t_{1/2} = 2$ lie 0.003 to 0.004
below their no-carryover values under both AR(1) forms (quoted, docs/44).
The minimum over designs is at $t_{1/2} = 0$ in every row.

The Hybrid ceiling of configuration C at $\rho = 0.7$ is 0.480, and 0.491
on path C (`ch10`, inspected from docs/35 Section 6). A reviewer
recomputation, reported in the ledger of docs/96 Section 6.1, gives 0.4801,
0.4852, 0.5182 and 0.547 at half-lives of 0, 0.2, 0.5 and 1 week. Docs/65
gives 0.518 at half-life 0.5 with $c_1 = 0.2$. The values agree. The
reference strength $c_{bm} = 0.45$ is feasible with a margin of at least
0.02 in every design and half-life (inspected, docs/44 Step 6). We
advise against running within about 0.02 of a ceiling. There the
conditional variance of $BR$ given the biomarker approaches zero and
results then depend on the choice of the time grid.

At $\rho = 0.8$ the published construct allows 0.256 without carryover.
Graded coupling alone, under compound symmetry, leaves the ceiling at
0.256 and raises it to 0.307 at one week in the Hybrid design. Above 0.256
graded coupling alone converts the power collapse into an infeasibility
(quoted, docs/44 Step 2). This is why the order of the roadmap steps
matters.

#### 3.5.4 The cross-factor form follows from the within-factor form

If the within-factor block decays and the cross-factor block does not,
the process asserts something implausible. At the widest Hybrid gap the
drug response at week 4 correlates with itself at week 20 at
$0.7^{16} = 0.003$ and with the expectancy response at week 20 at 0.1.
That makes the drug response about 30 times more strongly related to a
different factor than to itself (reproduced, `d3-check.R`, ratio 30.1).
No account of a patient supports this.

Applying the cross-factor decay without the AR(1) change lowers the
ceiling from 0.34 to 0.16, the worst of 16 configurations in the crossed
decomposition of docs/legacy/54 Section 5. With every visit coupled the worst
cell is 0.151 in OL+BDC (docs/32 Section 5.2, citing docs/34 Table 4.1).
Applied alongside AR(1) the decay changes the ceiling by +0.004 to +0.042
across the graded cells. Within that range the Hybrid change is +0.004
and the crossover change is +0.028, from 0.591 to 0.619 without
carryover (quoted, docs/32).

The cross-factor form is therefore not an independent design choice. It is
nearly free when it agrees with the within-factor form and costly when it
does not. We take the two changes together for consistency. A reader who
rejects the argument for AR(1) should reject this one and would then hold
compound symmetry throughout, which is coherent.

#### 3.5.5 What each change does to the ceiling

Docs/32 separates the two comparisons that earlier drafts mixed. We
report them together because the comparison used must be named whenever a
number is quoted.

| Comparison | Value |
|---|---|
| `orig`, $t_{1/2} = 0$, $\rho_c = 0.7$, even 8-visit schedule | 0.346 |
| `orig`, $t_{1/2} > 0$, same schedule | 0.841 |
| `covar`, $t_{1/2} = 1$, same schedule | 0.670 |
| graded coupling, compound symmetry, $t_{1/2} = 1$ | 0.370 |
| graded coupling, AR(1) within, constant cross block | 0.646 |
| graded coupling, AR(1) within, decaying cross block | 0.670 |

Table: Ceiling on $c_{bm}$ on an evenly spaced 8-visit schedule, 2 weeks
apart, four visits on drug and four off. Verified (docs/32 Sections 3.3 and
4.3, recomputed in the 2026-10-07 review). Deterministic.

At the published $\rho_c = 0.8$ the `orig` values are 0.256 and 0.893 on
this schedule and on the paper 01 Hybrid design. The first three rows are
the comparison of `orig` against `covar`, which mixes the coupling change
and the correlation change and reverses direction at positive
half-life. At positive carryover the published process admits a larger
nominal strength, 0.841, and carries no signal. A constant coupling
vector aligns with the direction in which the matrix is best conditioned.
The last three rows hold the coupling fixed and compare within-factor
forms like with like. The AR(1) form nearly doubles the strength the
covariance can carry on this schedule, 0.646 against 0.370. The
cross-factor decay adds about 0.02 of the final 0.670. An earlier draft
of paper 01's appendix reported either figure without saying which
comparison it belonged to (docs/32 Section 4.3).

The gain from AR(1) depends on schedule and $\rho$. On the paper 01
designs without carryover at $\rho = 0.7$ it is 0.09 to 0.25 with a
constant cross block. At $\rho = 0.3$ compound symmetry admits the higher
ceiling (docs/32, citing docs/34 Sections 4.3 and 4.4).

Under compound symmetry the ceiling falls with the number of visits at a fixed
on-drug share, roughly as $n^{-1/2}$. The values are 0.480, 0.346, 0.247 and
0.176 at $n = 4, 8, 16$ and 32. Half the visits are on drug. The source is the
docs/32 Section 8 correction, with the closed form in docs/34 Section 5.1
(quoted). The smallest eigenvalue of the compound-symmetry response block does
not depend on $n$ and equals $(1 - \rho_c) - (c_1 - c_\times)$, which is 0.200
at the production parameters. The loss comes through the coupling vector and
not through the response block.

#### 3.5.6 The carryover recursion

The fourth difference is a correction made to the refined process and to
the mean-moderation process. It was not made to `orig`, because the
purpose of that arm is to describe the published code. Docs/32 Section 6
recommended restoring the recursion in `covar` for the headline
comparison, so that the architectural differences are isolated. Paper 01
took the other course. It applies the anchored form to the published code
as a listed change to `58b32a9` (docs/32 note of 2026-10-07).

#### 3.5.7 The 2024 revision does not settle the questions

Commit `8609f12` of 6 May 2024 replaced the step gate with a graded form,
added a scale factor to the carryover adjustment and left the first visit
unassigned. The first change points the same way as Section 3.5.1. We do not
offer it as corroboration. The commit message describes the edits as this
project's, so the two lines of reasoning are not independent. The argument of
Section 3.5.1 rests on identification and on nothing else. D2 gives the later
history. The 2024 head is vendored at
`analysis/scripts/quick-sim/hendrickson-original-comparison/vendored-hendrickson-generateData.R`.
It contains `scalefactor`. The collection `implementations/original/` is
neither the 2024 head nor the published code. Its `R/generateData.R` has no
`scalefactor`. It gates on `d[p]$onDrug` and uses `c.cfct * rho^tg` for the
cross-factor off-diagonal, which docs/legacy/54 Section 7 calls a third
variant (inspected, coordinator grep and docs/legacy/54 lines 1221 to 1226).
The published code at commit 58b32a9 is at
`analysis/data/quick-sim/hendrickson-58b32a9/R/generateData.R`. A reproduction
of published results must use that snapshot.

#### 3.5.8 Invalid matrices: stop and do not repair

The published code repairs a matrix that fails the positive-definiteness
check with `corpcor::make.positive.definite(sigma, tol = 1e-3)`. At
$c_{bm} = 0.6$ the on-drug correlation actually simulated is 0.54 to 0.57.
Off-drug visits acquire 0.03 to 0.04, and other correlations move by up to
0.10 (quoted, docs/36 Section 4.3 via docs/44 Step 1). The
published no-carryover results at 0.6 describe a model other than the
one stated.

The refined process stops. The package now does so by default. The
argument `stopOnNonPD` defaults to `TRUE`, and an infeasible matrix
raises an error that reports the minimum eigenvalue (inspected,
`R/generateData.R` lines 515 to 546). Repair runs only when the session
sets `options(pmsimstats.allow_repair = TRUE)` and the call passes
`stopOnNonPD = FALSE` (inspected, lines 547 to 565 and 628 to 635). Two
paper 02 jobs had silently repaired infeasible cells and reported the
attenuated interaction as a power loss, which prompted the default
(`CLAUDE.md` and the docs/60 update of 2026-10-26).

A zero-variance component is not a failure. The expectancy amplitude
scales with $\eta_t$, so a visit with $\eta_t = 0$ has exactly zero
variance and the matrix is singular by construction. The stop path
factors the positive-variance sub-block. It draws the degenerate
components at their means and leaves the correlations unmodified
(inspected, lines 522 to 546).

### 3.6 The onset of the biomarker interaction: two rules

This section states the choice and its consequences. We do not choose.
Decision 4 of `docs/96` leaves the rule open. Decision 7 leaves open a
related discrepancy between the null rates of papers 01 and 15. Decision
10 leaves open which closed form D4 reports.

#### 3.6.1 What a specification must decide

A simulation of a biomarker-by-treatment interaction must say how
strongly the biomarker is tied to the drug response at each visit. Three
regimes need a statement (docs/93 Section 1).

1. Before first exposure no drug response exists, and the association
   should be zero. Both rules below set it to zero.
2. On drug, the response builds over the first weeks and then plateaus.
   The association may follow it or may not.
3. Off drug after exposure, a carryover remains and fades. The
   association may follow the carryover, fade faster or vanish.

Two choices are separate and are often run together. The first is the
target. The correlation encoding varies the correlation of the biomarker
with the response. The mean-shift encoding varies the size of the mean
shift. Conditional on the biomarker the first is the second with a
smaller residual variance (Section 3.4.2). The second is the profile
$g_t$ that scales the strength at visit $t$. The correlation encoding
sets the correlation to $c_{bm}g_t$. The mean-shift encoding adds
$c_{bm}\,\sigma_{BR}\,z_i\,g_t$ to the response of patient $i$, where
$z_i$ is the standardized biomarker (docs/93 Section 2).

The setting is the Hybrid design with compound symmetry, $c_{bm} = 0.25$ and
$N = 70$, at no carryover. The closed-form power is 0.721 for the correlation
encoding and 0.681 for the mean-shift encoding (quoted, docs/91 Section 7.4).
The difference of 0.040 is a cost of the encoding and not of any profile.
Total sample size for 80% power is 85 against 93.

#### 3.6.2 Rule 1: constant strength on drug, decay off drug

Rule 1 is the graded rule of Section 3.5. The profile is
$g_t = 1$ on drug and $g_t = e^{-\lambda t_{sd}}$ off drug after
exposure. The strength is at its maximum from the first on-drug visit.
It fades off drug at the rate of the mean, from the full strength
$c_{bm}$.

The case for Rule 1 is continuity with the published code, which also applies
full strength at every on-drug visit. A closed-form theory is already derived
for it (docs/37). The case against it came from a collaborator. Comments 52,
53 and 78 on paper 01 raised one question. They asked why the interaction
should be at full strength in the first weeks of titration. In those weeks the
mean of $BR$ is a small fraction of its maximum (docs/91 Section 1). Docs/91
Section 2 agrees that the reading is correct. It reports that the authors have
no argument separating a vanishing $BR$ off drug from a still-small $BR$ early
on drug. The rule is a modeling choice, and a paper that uses it should say so
and give a reason.

#### 3.6.3 Rule 2: strength proportional to the response

Rule 2 sets $g_t$ proportional to the drug-response mean, $\mu_{BR}(t)$.
The biomarker scales the amplitude of the response:

$$
BR_i(t) = \mu_{BR}(t)\,(1 + b\,z_i) + \varepsilon_{it}.
$$

Here $b$ is the fractional change in response per standard deviation of
the biomarker. The interaction signal at visit $t$ is $b\,z_i\,\mu_{BR}(t)$.
It rises with the response on drug, peaks at the plateau and falls with
the carryover mean. No separate decay factor applies, so there is one
curve and not two (docs/91 Section 3).

The case for Rule 2 is mechanistic. A predictive biomarker changes how
much a patient responds, so the interaction cannot exist before the drug
acts and cannot outlast the response. Docs/38 reaches the same profile
from a pharmacodynamic model, in which the biomarker acts on sensitivity
(Appendix D). The case against it is that it costs power at long
half-lives and that the covariance form has not been run in a power
study (Section 3.6.6).

Rule 2 exists in two encodings. The mean-shift form is implemented in
gxn1 as `mean_rule = 'carryover'` with trajectory scaling. The covariance
form sets the correlation to $c_{bm}\,\mu_{BR}(t)/D$, with $D$ the largest
drug-response mean over all visits of all paths (docs/91 Section 5.3).
The package of this project has neither form. It has trajectory scaling
of the mean shift at on-drug visits only (inspected, `R/generateData.R`
lines 209 to 232). We did not inspect gxn1 and report its status from
docs/91 Section 8.

The combination of trajectory scaling with a decayed mean rule is not
Rule 2. Off drug the scale already contains the carryover mean, and the
decay profile would multiply it again. The off-drug interaction would then
decay as the square of the carryover curve (docs/91 Section 4).

#### 3.6.4 What the rules do off drug

Off drug, the two rules fade at the same rate $\lambda$. They differ in
the level from which they fade. Rule 1 fades from the full strength
$c_{bm}$. Rule 2 fades from the strength reached at discontinuation,
which is proportional to $\mu_{BR,\text{last}}$. When the profile is
normalized by its on-drug average, $\mu_{BR,\text{last}}$ is typically
above that average, so Rule 2 keeps more interaction off drug (inferred,
docs/93 Section 4).

The usual estimator is a paired contrast, the on-drug average minus the
off-drug average. An interaction that persists off drug is subtracted from
the on-drug interaction. This is the mechanism by which carryover biases
a treatment effect, applied to the interaction. It is the proposed reason
that a rule with more off-drug interaction gives less power. The reason
is inferred and was not tested, for example by varying the off-drug share
directly (docs/91 Section 7.5).

#### 3.6.5 Closed-form results

All values are for the Hybrid design, compound symmetry, $c_{bm} = 0.25$
and $N = 70$. They are exact for the paired contrast (quoted, docs/91
Sections 7.1 and 7.4, scripts `89-gradual-onset-tables.R` and
`88-matched-observed-correlation.R`). The rows for the decaying rule
reproduce Table 1 of paper 01 exactly, which checks the pipeline.

| Rule and encoding | 0 | 0.5 | 1 | 2 |
|---|---|---|---|---|
| Constant after first exposure, correlation | 0.721 | 0.050 | 0.050 | 0.050 |
| Rule 1 decaying, correlation | 0.721 | 0.631 | 0.473 | 0.278 |
| Rule 1 decaying, mean shift | 0.681 | 0.599 | 0.454 | 0.272 |
| Rule 2 gradual, mean shift | 0.681 | 0.566 | 0.373 | 0.170 |
| On drug only, mean shift | 0.681 | 0.682 | 0.682 | 0.682 |

Table: Closed-form power of the paired contrast by carryover half-life in
weeks (columns). Deterministic.

The constant-rule value of 0.050 is the nominal size. The step rule
collapses the test to its size, as D2 explains.

The total sample size for 80% power, Hybrid, follows.

| Rule, structure | 0 | 0.2 | 0.5 | 1 | 2 |
|---|---|---|---|---|---|
| Decaying, compound symmetry | 85 | 87 | 104 | 151 | 285 |
| Gradual, compound symmetry | 93 | 95 | 120 | 201 | 530 |
| Decaying, separable | 229 | 233 | 279 | 404 | 760 |
| Gradual, separable | 237 | 243 | 310 | 524 | 1,394 |

Table: Total sample size for 80% power, Hybrid. Quoted (docs/91
Section 7.2). Deterministic.

The sample size under Rule 2 is 1.0 to 1.1 times that under Rule 1 up to 0.2
week. It is 1.1 to 1.2 times at 0.5 week and 1.3 times at 1 week. It is 1.8 to
1.9 times at 2 weeks (docs/91). Rule 2 is a mean-shift rule, so the clean
comparison is the third and fourth rows of the power table. At 2 weeks Rule 2
gives 0.170 against 0.272 for Rule 1 under the same encoding. The difference
of 0.102 involves no change of encoding. The encoding gap between the
correlation and mean-shift rows of Rule 1 is 0.040 at no carryover, 0.032 at
0.5 week and 0.006 at 2 weeks. Docs/91 and docs/93 describe the pairs 0.599
against 0.631 and 0.272 against 0.278 as the cost of the decaying factor. They
are encoding gaps, and Section 8 flags the wording.

The two figures that the summary of Section 2 quotes, 285 and 530
participants at 2 weeks, come from the compound-symmetry rows. The 285
uses the correlation encoding and the 530 uses the mean-shift encoding.
The like-for-like decaying figure is 293, so the ratio is 530 to 293, or
1.81. About 8 of the 245 extra participants come from the encoding. Under
separable correlation they are 760 and 1,394.

#### 3.6.6 Monte Carlo results under analysis A4b

Docs/91 Section 7.3 ran the Hybrid design with $N = 70$, separable correlation
and 1,000 replicates per cell. The analysis was A4b, the exposure-weighted
drug indicator at an AIC-chosen half-life, with CR2 standard errors and the
baseline row. A4b is not the recommended analysis. The recommended analysis is
F1 at a fixed half-life of 0.2 week (D6). The MCSE is about 0.007 for size and
0.015 for power. The Rule 2 arm used the mean-shift form through an in-memory
patch of the shift function, run before the rule was committed to gxn1. It was
not rerun with the committed code.

| Half-life (weeks) | 0 | 0.2 | 0.5 | 1 | 2 |
|---|---|---|---|---|---|
| Size, Rule 1 | 0.048 | 0.040 | 0.045 | 0.049 | 0.060 |
| Size, Rule 2 | 0.055 | 0.050 | 0.053 | 0.060 | 0.049 |
| Power, Rule 1 | 0.523 | 0.505 | 0.400 | 0.309 | 0.263 |
| Power, Rule 2 | 0.534 | 0.513 | 0.402 | 0.259 | 0.175 |

Table: Size ($c_{bm} = 0$) and power ($c_{bm} = 0.25$) under A4b, 1,000
replicates per cell. Quoted (docs/91 Section 7.3). The Rule 2 arm used a
patched shift function held in memory. We did not rerun it, and the source
names no script or output file.

Docs/91 states that size cannot depend on the rule, because with
$c_{bm} = 0$ the draws are identical. The table does not support this
sentence. Size differs between the rules by up to 0.011 in the same
half-life row, so either the seeds or the patch differ between the arms.
We report the inconsistency and do not resolve it. The ten values lie
between 0.040 and 0.060. Power agrees to
within 0.011 up to 0.5 week. It is lower under Rule 2 by 0.050 at 1 week
and by 0.088 at 2 weeks. The Monte Carlo agrees with the closed form in
direction and magnitude. The level differs because the analyses differ.

#### 3.6.7 Normalization, feasibility and observed correlation

A profile proportional to $\mu_{BR}(t)$ needs a denominator, and the
choice changes what $c_{bm}$ means (docs/93 Section 5).

1. Dividing by the on-drug average makes the average strength during
   exposure equal $c_{bm}$. Tables at a given $c_{bm}$ stay comparable
   with Rule 1. The peak exceeds $c_{bm}$.
2. Dividing by the largest value makes the peak equal $c_{bm}$. The
   average is then below $c_{bm}$, and tables are not comparable with
   Rule 1.
3. The maximum must be taken over the whole design and not path by path.
   A per-path maximum gives a path with a short exposure a profile that
   reaches one although its mean never does.

The effect of the denominator on power was measured in docs/91 Section
5.3. The Hybrid design at a half-life of 1 week gives two closed-form powers.
The mean-shift form normalized by the on-drug average gives 0.373. The
covariance form normalized by the design-wide maximum gives 0.217. The total
sample size for 80% power under separable AR(1) rises from 524 to 1,028.
The relative shortfall of the expected value is the same in both forms to
within 0.1 percentage point, 33.2% and 33.3% (quoted, docs/91). The
normalization therefore sets the absolute power and not the shape of the
loss.

Feasibility also differs. For the correlation encoding a single link of
strength $c$ and profile $u$ requires $c^2u^{\top}M^{-1}u < 1$. A profile
bounded by one gives entries no larger than $c$ and does not by itself
guarantee a valid matrix.

| Design | $t_{1/2}$ (weeks) | Rule 1 ceiling | Rule 2 ceiling |
|---|---|---|---|
| Hybrid | 0.2 | 0.257 | 0.310 |
| Hybrid | 0.5 | 0.274 | 0.335 |
| Hybrid | 1 | 0.307 | 0.372 |
| Hybrid | 2 | 0.369 | 0.415 |
| Crossover | 0.2 to 2 | 0.256 | 0.323 |
| OL+BDC | 0.2 | 0.265 | 0.288 |
| OL+BDC | 1 | 0.348 | 0.370 |
| OL+BDC | 2 | 0.469 | 0.467 |

Table: Largest feasible $c_{bm}$ under compound symmetry. Verified
(docs/91 Section 5.3 and docs/93 Table 1, `coupling_ceiling()` in gxn1).
Deterministic.

The ceiling under Rule 2 is higher in every cell except OL+BDC at 2 weeks,
where it is 0.467 against 0.469. The strength 0.25 lies below both in
every cell. The result is for the cells shown and was not proved in
general.

At $c_{bm} = 0.25$ the mean on-drug observed-response correlation is
0.115 in the Hybrid design under every rule. Under Rule 2 it varies by
visit, from 0.059 at the lowest on-drug visit to 0.174 at the peak at a
half-life of 1 week. Under Rule 1 the range is 0.104 to 0.125. Matching
the rules on the on-drug average changed power by at most 0.007, so the
differences above come from the off-drug profile (inspected, docs/91
Section 7.6).

#### 3.6.8 The analysis indicator under Rule 2

The analysis indicator $D_{bc}$ equals one on drug and decays off drug.
Under Rule 2 the true profile ramps on drug. The analysis is then
misspecified on drug in addition to a possible misspecified half-life.
The cost is part of the 0.088 loss at 2 weeks and has not been separated
from the cost of the contrast (docs/91 Section 5.6, docs/93 Section 7).

#### 3.6.9 What the sources say about the decision

Docs/91 records two choices. Option A replaces Rule 1 by Rule 2 in paper 01.
Option B adds Rule 2 as a second extended rule and keeps Rule 1. It also lists
Options C, keep Rule 1 and present it as a choice, and D, replace in the main
text and report Rule 1 in a supplement. The document records Option A as the
decision of 2026-12-09. It recommends Option B for the reason that the authors
cannot choose on evidence and that the difference between the rules is as
large as the effects the paper reports. It states that Option A is acceptable
only after the covariance form is implemented (docs/91 Section 10).

`docs/96` Section 7 lists the choice as open and notes that the
correlation rule and the 0.1-week half-life differ between `docs/81`,
`docs/91` and `docs/92`. It also reports that `docs/92` gives a Hybrid
closed-form power of 0.427 under the new rule against 0.721 in CM. We read
`docs/92` and `table1-gradual.csv`. The row `gradual_cov, Hybrid` gives
0.4273 at no carryover and 0.1101 at 2 weeks. It is the correlation
encoding with normalization by the design-wide maximum, compound symmetry,
$c_{bm} = 0.25$ and $N = 70$. The value 0.721 belongs to the decaying
correlation rule. The two values are therefore not a comparison of a new
rule against the old rule, because 0.427 includes the effect of the
normalization. Docs/92 says it has not isolated the normalization effect
from the effect of carryover. We do not settle decision 10. We list the
point in Section 8. We did not read `docs/81`.

Both sources agree on four items. No empirical data distinguish the rules. The
gradual rule has a mechanistic argument and the others do not. Rule 2 covers
amplitude scaling only, while a biomarker could instead change how fast the
response builds and give a different profile. Rule 2 is the most pessimistic
of the rules for the paired contrast, and an estimator that used off-drug
visits differently might lose less. Docs/93 Section 8 therefore asks every
paper to report five things. The first is the profile in a formula and a
figure. The others are the encoding, the normalization, the observed
correlation by visit with the feasible range of $c_{bm}$, and the result under
at least two profiles.

The package remains at Rule 1 for the correlation. The mean-moderation branch
has trajectory scaling at on-drug visits only. Paper 02's simulation driver
uses Rule 1. Docs/91 Section 12 recommends no change to the primary process of
paper 02. It adds one sentence to the process section and one to the
limitations. The sentences state that moderation is at full strength from the
first on-drug visit.

### 3.7 The roadmap from the published process

Docs/44 sets eight steps in a recommended order. We reproduce the
sequence and report the status of each step against the code as of
2026-12-12. The status column of docs/44 and `ch10` is out of date for
step 1.

| Step | Change | Status in the refined process | Package `R/` status, inspected 2026-12-12 |
|---|---|---|---|
| 1 | Stop and do not repair | yes | implemented. `stopOnNonPD = TRUE` is the default. Repair needs `stopOnNonPD = FALSE` and `options(pmsimstats.allow_repair = TRUE)` |
| 2 | Graded coupling | yes | implemented. Coupling is $c_{bm}$ on drug and $c_{bm}e^{-\lambda t_{sd}}$ off drug with $t_{sd} > 0$ and $\lambda > 0$ |
| 3 | Anchored carryover | yes | implemented in `R/generateData.R` and the tidyverse collection. The `original-extended` collection and `nof1power::apply_carryover_to_component()` still compound the decay |
| 4 | AR(1) within component | yes | implemented, $\rho^{tg}$ in calendar weeks |
| 5 | Separable cross block and factored generator | yes in drivers | not implemented. The package uses the decaying cross block of configuration F |
| 6 | $\rho$ and strength inside the ceiling | decision | not code. $\rho = 0.7$ and $c_{bm} = 0.45$ |
| 7 | Restart from the residual | no | not implemented. $t_{od}$ restarts at zero |
| 8 | Pharmacodynamic sensitivity model | no | not implemented. Proposal |

Table: Status of the roadmap steps. Inspected, `R/generateData.R`,
`R/buildtrialdesign.R`, `implementations/original-extended/R/generateData.R`,
`implementations/tidyverse/R/functions.R`.

#### 3.7.1 Step 1, stop and do not repair

Docs/44 and `ch10` called this step partial because the Cholesky fallback
still repaired silently. That is no longer so. The default raises an error
at the explicit positive-definiteness check and at the Cholesky step
(inspected, lines 530 to 546). The `original-extended` and tidyverse
collections carry the same default (inspected by grep of `stopOnNonPD` and
`stop_on_nonpd`). The `nof1power` collection is described as sharing the
default in `CLAUDE.md`. We did not inspect it. The `original` collection
is described in `CLAUDE.md` as Hendrickson's frozen reference that keeps
the silent repair by design. It is a third variant of the code and not the
published code (Section 3.5.7).

The package function `validateParameterGrid()` still checks feasibility
before a sweep. The cost of the step is that some published cells become
infeasible. That is a statement about the construct and not a loss.

#### 3.7.2 Step 2, graded coupling

The step removes the power collapse. At the published half-lives of 0.1
and 0.2 week the loss is under 0.01 in the closed form (docs/44 Step 2,
citing docs/37 Proposition 3). On RH's own code, graded coupling returned
power from 0.13 to 0.64 at 0.1 week. Power without carryover was 0.67 (Hybrid,
$N = 70$, $c_{bm} = 0.25$, 500 replicates per cell, same seeds, quoted from
docs/51 Feature 5 citing docs/37 Appendix A). The MCSE at 500 replicates
is at most 0.022, and the source states none.

A second run of the comparison used 250 replicates per cell with other
seeds. Published power fell from 0.66 to 0.08 at both 0.1 and 0.2 week.
Graded power was 0.62 at 0.1 and 0.68 at 0.2 week. The two runs agree
within Monte Carlo error except for the published cell at 0.1 week, which
is 0.126 in the first and 0.076 in the second. That is about 2.2 combined
standard errors (docs/51 Feature 5 clarification of 2026-10-09). We
report the range and do not choose.
Docs/37 Appendix A compares the same 0.126 with an independent
reconstruction of 0.080, about 2.4 combined standard errors apart. Open
item 8 lists the three comparators.

The pre-exposure rule matters for the analysis as well. Docs/44 Section 5
warns that an exposure indicator coded $e^{-\lambda \cdot 0} = 1$ before any
exposure gives a placebo-first crossover path a value of 1 at every visit.
That error in the analysis code of paper 02 cost the exposure-weighted
analysis 0.26 to 0.30 in power. The loss was in the crossover design (quoted,
docs/45 Section 8 via docs/51 Feature 3, no replicate count given). Crossover
power rose from 0.484 to 0.744 under compound symmetry once the guard was
added (docs/44 Section 5).

#### 3.7.3 Step 3, anchored carryover

The package and the tidyverse code anchor at the last on-drug mean
(inspected, `R/generateData.R` lines 391 to 398, `functions.R` lines 147
to 175). The roxygen text of `apply_carryover_to_component()` in the
tidyverse file still describes a recurrence, while its code body anchors.
The text should be corrected.

The `original-extended` collection still uses `brmeans[p] + brmeans[p-1] *
(1/2)^(tsd/t_half)` at line 217. That is the compounding recursion. The
vendored `nof1power` package also compounds. Its
`apply_carryover_to_component()` adds `component_means[prev_idx]` times the
decay of the cumulative `tsd` (inspected,
`implementations/nof1power/R/carryover_models.R` lines 99 to 112). Roadmap and
CLAUDE.md language that calls the collections production implementations
should state this. A parity test between `original-extended` and the tidyverse
collection would therefore differ in carryover at $t_{1/2} > 0$ from the
second off-drug visit. We did not run the parity tests (unverified).

Drivers default to anchored carryover since 2026-10-08. The flag
`--carryover recursive` reproduces earlier stored runs (`CLAUDE.md`,
`RERUN-anchored.md` as cited in docs/44).

#### 3.7.4 Steps 4 and 5, AR(1) and separability

AR(1) alone does not help and can hurt. Applied with the decaying cross
block it raises the ceiling where the coupling has an on and off contrast
and lowers it where the coupling is constant. OL falls from 0.893 to
0.576 under the decaying cross block. With the published constant block
the values are 0.535 for OL and 0.363 for Hybrid at $t_{1/2} = 0$ (docs/44
Step 4 correction of 2026-10-08, all quoted). On the published grid AR(1)
alone leaves 48% of matrices to repair against 37%.

AR(1) also requires a different analysis. Under AR(1) data the published
random-intercept analysis rejected 14% to 23% of null crossover trials, and
the covariance study gave 0.14 to 0.16 (quoted, docs/36 Section 6.8 via
docs/44). The source gives no replicate count for these rates. Section 3.9 and
D6 return to this.

Separability makes the response block a Kronecker product $K \otimes A$.
Each factor is a valid correlation matrix, so the product is valid for
every schedule. The decaying cross form of Step 4 has no such guarantee,
and its smallest eigenvalue falls to 0.010 (docs/44 Step 5). The Hybrid
ceiling without carryover rises from 0.291 for configuration F to 0.440 at
$\rho = 0.8$. Separability changes feasibility and not power. With graded
coupling, configurations C and F gave the same power within $\pm 0.04$ at
$\rho = 0.8$ once each test is judged against its own null (quoted,
docs/36 Section 6.8 via docs/44). The cells used 500 replicates.

The factored generator draws the data from the factorization without
forming the full matrix. It has three stages, three AR(1) recursions, a
$3 \times 3$ mixing step and a conditional draw of the biomarker. Its
conditional variance is positive exactly below the ceiling, so an
infeasible effect size stops the run (docs/44 Step 5). The package does not
have it. The drivers do (`04-power-simulation.R`, arm C).

The near-term target of docs/44 Section 4 has four changes. They are to
add the separable form to `buildSigma`, to add the factored generator, to
remove the Cholesky fallback and to anchor carryover in configuration C.
We find the third and fourth done in the package as of 2026-12-12. The
first and second remain open.

#### 3.7.5 Step 6, choosing the strength

Docs/44 recommends configuration C at $\rho = 0.7$. It admits
$c_{bm} = 0.45$ everywhere with a margin of at least 0.02. The alternative
is $\rho = 0.8$ with $c_{bm}$ capped at 0.4. Section 3.5.3 gives the
ceilings.

#### 3.7.6 Steps 7 and 8, residual restart and the pharmacodynamic model

Both steps are proposals. Step 7 lets the response rebuild from its
residual level on re-exposure. The Hybrid crossover recovers only 39% of
the ceiling in the four on-drug weeks under the zero restart. Step 8
replaces the matrix specification of the drug response with a generative
model. Appendix D states it. It is derived and has not been simulated.

#### 3.7.7 Analysis that keeps pace

Each step needs an analysis that keeps pace (docs/44 Section 5).

| Process step | Analysis implication |
|---|---|
| graded coupling, anchored carryover | an exposure-weighted drug indicator $D_{bc}$ matches the coupling decay. A binary indicator stays valid and loses power under carryover |
| AR(1) | the working covariance must allow serial correlation. `corCAR1` with CR2 is used. An unstructured covariance with Kenward-Roger was slightly liberal and failed the stress test |
| feasible strengths | compare power at matched feasible strengths |
| residual restart, pharmacodynamic model | $D_{bc}$ built from the response half-life. A nonlinear turnover model could estimate it |

Table: Analysis implications of each process step. Docs/44 Section 5.

The stress test selected F1 under the recursive-carryover run. F1 uses a
random intercept, `corCAR1` residuals, CR2 inference, the baseline row, linear
time, $D_{bc}$ at a fixed half-life and the expectancy term with its biomarker
interaction. The recommended half-life is 0.2 week, with F1A0B provisional
(settled decision, `docs/96` Section 7). The unstructured covariance with
Kenward-Roger that docs/45 recommended rejected 0.057 of null trials pooled
and 0.087 at $N = 35$ and failed all three original prognostic cells (quoted,
docs/44). The pool covered 11,000 null trials with 1,000 per cell, from
`decision-screen-ds-nosym-all14.csv`. The MCSE is about 0.002 for the pooled
rate and 0.007 per cell. D6 treats these results. Docs/44 reports that the
stress test used 41 cells, 28,000 trials and 14 analyses, and that docs/46 and
docs/49 hold the evidence.

### 3.8 The DGP feature framework

Docs/51 identifies seventeen features that determine what a simulation of
an aggregated N-of-1 trial can reveal. The title of docs/51 says seventeen
and its filename says ten. The document grew from ten to seventeen on
2026-10-07. We use the name 'DGP feature framework'. The first ten are
features on which existing processes differ. The last seven are
simplifications that all five compared processes share.

#### 3.8.1 The seventeen features

| # | Feature | Recommended choice |
|---|---|---|
| 1 | Outcome decomposition | baseline minus drug, expectancy and natural-course responses, each with its own clock |
| 2 | Onset of the drug response | saturating curve in time on drug, with clinically read landmarks |
| 3 | Offset and carryover | pharmacodynamic half-life, anchored at discontinuation, zero before first exposure |
| 4 | Re-exposure | drug-specific. Restart from zero for re-titrated drugs, from the residual otherwise |
| 5 | Encoding of the predictive biomarker | a profile that fades with the drug effect, never a step |
| 6 | Prognostic pathways | optional couplings to natural course, expectancy and baseline |
| 7 | Within-person dependence | separable AR(1) plus a person-level term, valid for every schedule |
| 8 | Between-person heterogeneity | explicit unexplained sensitivity. Drug-response variance that shrinks off drug |
| 9 | Observation process | phase-specific error, schedule as data, specified missingness |
| 10 | Validity, estimand, calibration | stop and do not repair. Explicit estimand. Calibrated and reported parameters |
| 11 | Biomarker measurement and distribution | reliability below 1. Realistic distribution where allowed |
| 12 | Functional form of moderation | linear reference with a threshold and a responder-mixture scenario |
| 13 | Exposure against assignment | titration ramp and adherence below 1 as stress scenarios |
| 14 | Integrity of blinding | an unblinding parameter, zero in the reference |
| 15 | Between-person variation in carryover | log-normal person-level half-lives as a stress scenario |
| 16 | Selection and regression to the mean | a noisy screening score with an eligibility threshold |
| 17 | Outcome scale | check the range. Use a bounded model if out-of-range scores are not rare |

Table: The seventeen features and the recommended choice (docs/51
Section 1)

Three cross-cutting findings motivate the list. Defects in features 3 and
5 together produced the published power collapse. Feature 7 bounds what
feature 5 can represent. Feature 6 decides which analysis is valid
(docs/51 Section 1). A comparison that varies one feature and holds the
others fixed is the only way to attribute a result to a modeling choice.

The five processes compared in docs/51 are the published process, the
package construct, the refined process, mean moderation and the
pharmacodynamic sensitivity model. They agree on every row from 11 to 17.
Those rows therefore do not discriminate among them and mark limitations
that all share.

#### 3.8.2 Features that matter most for the refined process

We give the evidence behind the features that change a result, in the
order of the table.

Feature 3, offset. Docs/51 lists exponential decay with Weibull as a
sensitivity option. It lists a half-life grid of 0, 0.5 and 1 week. It also
lists a pharmacological range of 0.1 to 0.2 week for prazosin in paper 01. The
policy of 2026-10-11 adds a grid of 0, 0.2, 0.5, 1 and 2 weeks for new runs
(`CLAUDE.md`). We use the policy grid and note that docs/51 predates it.

Feature 5, encoding. Power under the paired contrast falls with the
coupling gap $\mathcal{G} = 1 - \bar g_{\text{off}}$, and the required
sample size scales roughly as $1/\mathcal{G}^2$ (derived, docs/51). Under
the step rule the gap is zero at any positive half-life. Under Rule 1 it
falls smoothly with the half-life. The sensitivity model gives a profile
proportional to the response.

Feature 6, prognostic pathways. Each pathway implies a slope of the
outcome on the biomarker at baseline and afterward. An analysis that
shares one biomarker slope between baseline and the off-drug visits fits
a slope of about $f\,s_{\text{prog}}$ for some $0 < f < 1$ set by the
weight of the baseline row. It then reports a spurious interaction of
about $(1 - f)\,s_{\text{prog}}$ (heuristic, docs/48 as cited in docs/51).
At a prognostic coupling of 0.3 the null rejection rate was up to 0.10 for
the random-intercept analysis S. It was up to 0.42 for the unstructured
analysis A. Adding the expectancy terms in F1 restored it to 0.040 to
0.047 in all four prognostic cells (quoted, docs/49, stress-test file
`strawman-stress/decision-screen-ds-nosym-all14.csv`, regime recursive
carryover). In the
prognostic-baseline cell 40 under the null, S rejected 0.050, F1 0.040,
G1 0.042 and G2 0.046, while the published analysis R rejected 0.075
(quoted, same file). The source gives no replicate count in this
passage and we do not derive one.

Feature 7, dependence. At the same $c_{bm}$, AR(1) data give much less
power than compound-symmetry data. The closed-form values are 0.335
against 0.721 in the Hybrid design at $c_{bm} = 0.25$ without carryover
(derived, docs/37 Section 5.8 as cited in docs/51). A compound-symmetry
working model applied to AR(1) data rejected a true null 0.15 to 0.16 of
the time in the crossover design (quoted, docs/45 Section 4, no
replicate count given). The
implied outcome covariance is
$\mathrm{Cov}(Y_t, Y_s) = \sigma_{BL}^2 + (\boldsymbol\sigma^{\top}K
\boldsymbol\sigma)\rho^{\lvert w_t - w_s\rvert}$. That is a random
intercept plus AR(1), the structure the recommended analysis assumes. The
match is approximate because the expectancy standard deviation scales with
$\eta_t$.

Feature 8, heterogeneity. The published construct gives the drug response
its full standard deviation of 8 at off-drug visits where its mean is
zero. Docs/38 judges this the least defensible feature of the construct.
The sensitivity model makes the variance proportional to the squared
response (Appendix D).

Feature 9, observation. Under 20% MCAR or MAR dropout the
random-intercept-plus-AR(1) analyses with CR2 stayed within the
single-cell cap of 0.075. The maximum was 0.068 for DS under MCAR, about
2.6 MCSE above 0.05. The published analysis R rejected 0.079 under MCAR
dropout and 0.071 with phase-specific measurement error. The unstructured
analysis with AIC selection, DA, rejected 0.075 under MAR (quoted, stress
test cells 16, 23 and 24, `strawman-stress/summary-full.csv`). The MCSE
is about 0.007 per cell at 1,000 null trials.

Features 11 to 17 are first-order derivations and arguments. None has been
simulated in this compendium. The derived effects are as follows.

- Reliability $R_B$ below 1 attenuates the interaction coefficient by
  $R_B$ and raises the required sample size by about $1/R_B$. At
  $R_B = 0.8$ that is about 25% more participants (derived).
- A threshold moderation at the median of a standard normal biomarker
  gives a linear projection of $0.40\,\Delta_h$. The linear term captures
  about 0.64 of the moderation variance and the test keeps about 80% of
  the noncentrality (derived).
- Mean adherence $\bar{\mathcal A}$ scales the interaction and raises the
  sample size by about $1/\bar{\mathcal A}^2$ (derived).
- An unblinding parameter $\chi$ biases the drug main effect by
  $-\chi\,\overline{PB}^{\text{full}}$ and the interaction by
  $-\chi\,s_{pb}$ per standard deviation of the biomarker. A simulation
  check gave a slope of $-0.723$ against the derived $-0.720$ (derived).
  Docs/51 reports that CM eq:pd-unblind verifies it. The symbol $\chi$ is
  local to this appendix and is not registered in `NOTATION.md`. It is
  unrelated to the registered dual-channel weight $\chi_A$.
- Between-person variation in the half-life turns the common-half-life
  profile into a mixture of exponentials that decays more slowly at long
  $t_{sd}$ (derived).
- Selection on a screening score reduces the biomarker variance in the
  enrolled sample, and interaction precision is proportional to it
  (derived).
- A Gaussian outcome can leave the instrument range. The fraction of
  simulated scores outside the range has not been computed.

Docs/51 states limits of its own. The features come from one disease area
and one drug. The statement 'every process we examined' refers to the
five processes in the comparison, only one of which is published. Parameter
calibration to trial data is outstanding.

### 3.9 Evidence for the refined process

#### 3.9.1 Power under the adjustments

The next table gives nominal Hybrid power at $c_{bm} = 0.25$ with the
`corCAR1` analysis. It comes from the anchored power simulation of docs/36
Section 6.8 with 500 replicates per cell.

| Configuration | 0 | 0.1 | 0.2 | 0.5 | 1 |
|---|---|---|---|---|---|
| A published (step, compound symmetry) | 0.59 | 0.08 | 0.08 | 0.09 | 0.10 |
| F, AR(1) with graded coupling, `covar` | 0.43 | 0.41 | 0.44 | 0.36 | 0.23 |
| C, separable, graded, $c_{bm} = 0.25$ | 0.51 | 0.48 | 0.52 | 0.41 | 0.28 |
| C, separable, graded, $c_{bm} = 0.30$ | 0.69 | 0.70 | 0.72 | 0.55 | 0.36 |
| D, mean moderation, $c_{bm} = 0.30$ | 0.78 | 0.75 | 0.74 | 0.77 | 0.73 |

Table: Hybrid power by carryover half-life in weeks (columns). $N = 70$,
500 replicates per cell, so the MCSE of a value near 0.5 is 0.022.
Quoted (`ch10` from
`hendrickson-problems/power-sim/power-summary-reps500-car1-anchored.csv`).

Five findings follow (docs/36 Section 6.8 as cited in `ch10`).

1. AR(1) alone does not help. Configuration B collapses as A does,
   because it keeps the step rule.
2. Graded coupling removes the collapse. At 0.1 and 0.2 week power under
   C equals its no-carryover value to within the MCSE, with 0.48 and 0.52
   against 0.51.
3. Mean moderation is flat across half-lives, from 0.73 to 0.78.
4. The response structure matters for the crossover design. At
   $c_{bm} = 0.3$ configuration D gives 0.85 and E gives 0.44.
5. Separability changes feasibility and not power. Curves for F and C have
   a similar shape.

The common-grid contrast of the same file pairs the published process
with configuration C.

| $c_{bm}$ | $t_{1/2}$ | Published (A) | Refined (C) |
|---|---|---|---|
| 0.25 | 0 | 0.59 | 0.51 |
| 0.25 | 0.1 | 0.08 | 0.48 |
| 0.25 | 0.5 | 0.09 | 0.41 |
| 0.25 | 1 | 0.10 | 0.28 |
| 0.30 | 0 | infeasible, ceiling 0.256 | 0.69 |
| 0.30 | 0.1 | 0.09 | 0.70 |
| 0.30 | 0.5 | 0.09 | 0.55 |
| 0.30 | 1 | 0.08 | 0.36 |

Table: Published against refined power, Hybrid, $N = 70$, `corCAR1`, 500
replicates per cell. Quoted (`ch10`) and matched to
`analysis/data/quick-sim/hendrickson-problems/power-sim/power-summary-reps500-car1-anchored.csv`,
produced by `04-power-simulation.R`.

The refined process keeps power near its no-carryover value at 0.1 and 0.2
week and falls at longer half-lives. These values use the published analysis
model with a binary on-drug indicator and `corCAR1`, and not $D_{bc}$ or F1
(docs/36 Section 6.8 and Section 9 item 1). Docs/36 attributes the decline at
0.5 and 1 week partly to this mismatch, since the estimate attenuates from
$-0.16$ to $-0.11$. The decline therefore mixes carryover with a coding
mismatch. A continuous exposure variable should recover part of it, and
docs/36 marks this as a prediction not yet tested. At $c_{bm} = 0.30$ the
published construct is infeasible without carryover, and the published numbers
for positive half-lives come from a process whose interaction has vanished.
The 0.59 for the published process at no carryover is higher than the 0.51 of
the refined process. The construct alone does not explain this. The
closed-form gap is 0.39, from 0.721 to 0.335, while the simulated gap is 0.08.
Docs/36 gives the explanation as calibration. The published cell has a Type I
error of 0.032, so nominal power is 0.59 and size-adjusted power is 0.74
(docs/36, lines 972 to 980). Docs/37 Appendix A and docs/53 Section 8.3 report
the same cell as 0.668 and 0.628, against 0.588 in the CSV. The spread of 0.08
is larger than the MCSE of 0.022 at 500 replicates.

The sources differ on the closed-form and simulation values for the
published process at no carryover. Docs/91 gives closed-form 0.721 for
the correlation encoding. `ch10` gives simulated 0.59 with the `corCAR1`
analysis. The analyses and the encodings differ, and we do not reconcile
them.

#### 3.9.2 Stress-test operating characteristics, stored runs

`ch10` says that jobs 14 and 15 ran the stress-test driver under configuration
C at $\rho = 0.7$. It says job 14 used the recursive carryover and job 15 used
the anchored form. `docs/57` Section 8.1 gives a different account of job 14.
It says job 14 ran the extension of that section on commit e077526, with 58
cells and 40,000 trials. D6, D7, D8 and D10 follow it. They record job 14 as
anchored and randomized, in `docs/96` register row X57. We did not open the
job log and cannot say which account is right. The stored recursive run of
2026-10-07 carries no job id in the sources we read. We therefore do not rely
on the label of job 14 in this section. The values below are from job 15
(`strawman-stress/summary-full-anchored.csv`) with 1,000 null and 500
alternative trials per cell. They used an analysis half-life of 0.5 week. Two
other anchored files exist under `strawman-stress/`. The file
`summary-full-anchored-fixed-ha0.5.csv` gives 0.404 for C07 and 0.688 for $N =
150$, with a maximum null rejection of 0.067. An untracked rerun at 0.2 week
in `strawman-stress-th02/summary-full-anchored.csv` gives 0.408 for C07 and
0.706 for $N = 150$. We did not read these two files in detail and report the
values as stored. The project policy is now 0.2 week, so we report them as
stored and do not carry them as results (`ch10` construct box, `docs/96`
decision 6).

Type I error. Under F1 the null rejection rate across the fifteen cells is
0.041 to 0.064, with a per-cell MCSE of about 0.007 (quoted, `ch10`).
The top value is 0.014 above 0.05, which is twice the MCSE. `ch10` states
every cell lies within two MCSE of 0.05, and we note that the largest value
sits on that boundary. The analysis S is controlled across the
non-prognostic cells at 0.041 to 0.061. It is inflated at 0.099 for the
constant prognostic natural-course cell and 0.114 for the prognostic
expectancy cell, where the omitted expectancy term correlates with the
biomarker interaction. That is the behavior that motivates the expectancy
term in F1.

Power at $c_{bm} = 0.3$ across the core cells spans 0.208 at $N = 35$ to
0.736 at $N = 150$.

| Cell | F1 power | MCSE |
|---|---|---|
| reference curve C07 | 0.424 | 0.022 |
| measurement error | 0.316 | 0.021 |
| $N = 35$ | 0.208 | 0.018 |
| $N = 150$ | 0.736 | 0.020 |
| no carryover | 0.448 | 0.022 |
| half-life 1 week | 0.274 | 0.020 |
| Weibull shape 0.5 | 0.334 | 0.021 |
| Weibull shape 2 | 0.464 | 0.022 |
| dropout MCAR | 0.352 | 0.021 |
| dropout MAR | 0.319 | 0.021 |

Table: F1 power in stored stress-test cells, $c_{bm} = 0.3$. Quoted
(`ch10`) and matched to
`analysis/data/quick-sim/carryover-closed-form/strawman-stress/summary-full-anchored.csv`.
Regime: anchored carryover, analysis half-life 0.5 week, pre-remediation
parameter set. Allocation is not stated in the source. The driver default is
randomized, but we do not infer the allocation of this file (see the paragraph
below). The compound-symmetry cell of the source table has no value.

The lowest power at $N = 70$ is 0.274 at a half-life of 1 week. The
lowest overall is 0.208 at $N = 35$. The source gives MCSE of 0.018 to
0.022 for these cells.

The sources disagree in one place on the regime. Docs/44 describes the
stress test as run with recursive carryover and fixed allocation. Its
update of 2026-10-09 says the drivers default to anchored carryover and
randomized allocation and that anchored reruns were pending. Later,
decision 2026-10-21 dropped randomized allocation from the definition of
the refined process. `ch10` states that job 15 is the anchored run. We
report which run each number is from and do not infer the allocation of
job 15. D10 Section 3.4 holds the register of regimes.

#### 3.9.3 Half-life selection, reported by cell

The settled decision of `docs/96` is to report the F1A0B gain from docs/57 and
the absence of gain from docs/64 by cell and without reconciliation. Neither
document is a source of this document. We therefore do not tabulate cells.
`docs/96` Section 7 gives one cell of the first, 0.500 against 0.352 at a true
half-life of 2 weeks and $c_{bm} = 0.45$. It also says that `CLAUDE.md`
reports no power advantage from the second. The two results are not reconciled
here. D8 holds the cells.

## 4. Limitations

The limitations appear where they apply. We collect the principal ones.

1. The refined process is a proposal for simulation and not a model of
   prazosin in PTSD. The response half-life, the autocorrelation $\rho$
   and the expectancy weight are unestimated assumptions.
2. The evidence for several steps is derived and not simulated. Steps 7
   and 8 are proposals. Features 11 to 17 have not been simulated.
3. The two onset rules of Section 3.6 are modeling choices. No data
   distinguish them. The covariance form of Rule 2 has not been run in a
   power study. The Monte Carlo evidence for Rule 2 is one design, one
   strength and 1,000 replicates, and the Rule 2 arm used a patched shift
   function.
4. The stored stress-test numbers used an analysis half-life of 0.5 week
   and a pre-remediation parameter set. They are not carried forward.
5. Section 3.7 found that `original-extended` and `nof1power` still
   compound carryover. We did not run the parity tests that would show
   the effect.
6. The Gompertz family is monotone, has level-only heterogeneity and was
   compared with three alternative families at one design and no carryover.
   The Hill and Weibull families were not tested.
7. The estimand-scale checks used synthetic data, and the stress-test
   process was not used.
8. We read gxn1 only through docs/91 and docs/93.

## 5. Mathematical annex

CM holds the derivations of this document. This annex keeps what CM
lacks, as `docs/96` Section 3.3 specifies. Appendices A to C are short
pointers with the one result each that we use. Appendices D and E hold
the pharmacodynamic proposal and the process comparison.

### Appendix A. Gompertz landmarks

For $G(t; m, d, r)$ of Section 3.2.3 the inflection is $t^{\ast} =
\ln(d)/r$. The half-ceiling time solves $G = m/2$. The fraction of the
ceiling at the inflection is $(e^{-1} - e^{-d})/(1 - e^{-d})$, which is
0.364 for $d = 5$. Landmark values are in Section 3.2.3 (reproduced). CM
treats conditioning in `sec:invc-gomp-landmarks`.

### Appendix B. The ceiling

The closed form of Section 3.5.3 follows from the Schur complement of the
response block. CM gives it in the ceiling sections. Two facts that CM
lacks in this form are the schedule dependence of the compound-symmetry
ceiling and the separable validity argument. The first is that under
compound symmetry the ceiling falls as $n^{-1/2}$ at a fixed on-drug share
(Section 3.5.5). The second is that the eigenvalues of $K \otimes A$ are
products of those of $K$ and $A$, so the response block is valid for every
schedule. A non-separable decaying cross block fails whenever the smallest
eigenvalue of $A$ is at most $(c_1 - c_\times)/(1 - c_\times)$, which
happens on dense schedules (docs/51 Feature 7, derived).

Under separability the joint validity condition with a baseline coupling
generalizes to $c_{bm,BL}^2 +
\sum_{cc'}[K^{-1}]_{cc'}\,\mathbf{r}_c^{\top}A^{-1}\mathbf{r}_{c'} < 1$
(derived, docs/35 Section 4.8 via docs/51).

### Appendix C. The coupling gap and the estimand

For the paired-difference statistic E9 with contrast weights $a_t$ equal to
$1/n_{\text{on}}$ on drug and $-1/n_{\text{off}}$ off drug, the interaction
slope is

$$
\beta_{bm:D} = -\,c_{bm}\frac{\sigma_{BR}}{\sigma_{bm}}\,
\bigl(\bar g_{\text{on}} - \bar g_{\text{off}}\bigr)
= -\,c_{bm}\frac{\sigma_{BR}}{\sigma_{bm}}\,\mathcal{G}.
$$

The contrast variance does not depend on $t_{1/2}$ under the correlation
encoding of docs/37 Proposition 1. Power is then strictly increasing in
the gap (docs/37 Section 5.4, `ch08`, derived). The statement that power
depends only on the average coupling holds for a fixed encoding. It does
not hold when the encoding changes the residual variance, as Section 3.6
shows. Under the sensitivity model of Appendix D the contrast variance
depends on carryover through the term $(\bar\varsigma^2\zeta^2 +
\sigma_v^2)\Delta_h^2$.

Under the step rule every post-exposure visit has $g_t = 1$ in the Hybrid and
OL+BDC designs. The gap is zero. The variant E9b counts the baseline as one
more off-drug visit. It retains a remnant of
$c_{bm}\sigma_{BR}/\{(n_{\text{off}} + 1)\sigma_{bm}\}$, about one quarter of
the full slope on Hybrid paths 1 and 2 (derived, `ch08` from docs/55 Section
5).

### Appendix D. The pharmacodynamic sensitivity model, unsimulated

This appendix states the proposal of `docs/38`. It is derived and has not
been implemented or simulated. Nothing below is a result of the refined
process. Symbols follow `docs/44`. The time course is $h(t)$ and was
$f(t)$ in docs/38. The contrast-weighted exposure is $\Delta_h$ and was
$F$. The sensitivity is $\varsigma_i$. It was $\theta_i$, and it was $\omega_i$ in
docs/44 and in CM until 2026-12-13. The moderation
strength is $\zeta$ and was $\kappa$. These renames avoid collisions with
canonical symbols.

#### D.1 The model

Let $h(t) \in [0, 1]$ be the population drug-response time course. A
turnover model gives

$$
\frac{dh}{dt} = k_{\text{out}}\bigl(h^{\ast}(t) - h(t)\bigr), \qquad
k_{\text{out}} = \frac{\ln 2}{t_{1/2}^{R}},
$$

where $h^{\ast}$ is the drug-driven target, 1 on drug and 0 off drug. For
a target constant within each interval the solution is piecewise exact.
Off drug,

$$
h(t) = h(t_{\text{stop}})\,2^{-t_{sd}/t_{1/2}^{R}}.
$$

On drug the response approaches the target from wherever it started. Three
properties follow. Decay is anchored. Restart is from the residual level.
Onset and offset come from one process (docs/38 Section 3). The simplest
compatible change keeps the Gompertz onset, anchors the offset and starts
each on-drug interval from the residual level.

A predictive biomarker acts on sensitivity. Patient $i$ has

$$
BR_{it} = \varsigma_i\,h(t) + \xi_{it}, \qquad
\varsigma_i = \bar\varsigma\,(1 + \zeta b_i) + v_i,
$$

with $b_i$ the standardized biomarker, $v_i \sim \mathcal{N}(0,
\sigma_v^2)$ the sensitivity the biomarker does not explain, and $\xi_{it}$
serial noise with variance $\sigma_\xi^2$ independent of $b_i$ and $v_i$.
The mean response is $\bar\varsigma h(t)$. The biomarker-dependent part
$\bar\varsigma\zeta b_i h(t)$ has the same time course. The moderation
profile is therefore $h(t)$ itself. This is Rule 2 of Section 3.6 with a
pharmacodynamic justification.

#### D.2 Implied moments

Every second moment follows from $\bar\varsigma\zeta$, $\sigma_v$,
$\sigma_\xi$ and the serial correlation $r_\xi$ of $\xi$ (derived):

$$
\mathrm{Var}(BR_t) = (\bar\varsigma^2\zeta^2 + \sigma_v^2)\,h(t)^2 +
\sigma_\xi^2,
$$

$$
\mathrm{Cov}(BR_t, BR_s) = (\bar\varsigma^2\zeta^2 + \sigma_v^2)\,h(t)h(s)
+ \sigma_\xi^2\,r_\xi(t, s),
$$

$$
\mathrm{Cor}(B, BR_t) = \frac{\bar\varsigma\zeta\,h(t)}
{\sqrt{(\bar\varsigma^2\zeta^2 + \sigma_v^2)h(t)^2 + \sigma_\xi^2}}.
$$

Four consequences follow. The biomarker correlation follows the response
and is zero where $h = 0$. The drug-response variance shrinks off drug to
the serial-noise variance, whereas the published construct keeps the full
standard deviation of 8 at off-drug visits with zero mean. The
cross-visit correlation is a rank-one sensitivity term plus the serial
correlation. The covariance is a positive semidefinite rank-one term plus
a positive definite noise covariance, so it is valid for every design,
schedule and half-life. No ceiling on $c_{bm}$ exists, because correlations
are outputs and not inputs. The peak correlation is
$c_{bm}^{\text{peak}} = \bar\varsigma\zeta/\sqrt{\bar\varsigma^2\zeta^2 +
\sigma_v^2 + \sigma_\xi^2}$.

#### D.3 Consequences for the interaction test

With the paired statistic E9 define $\Delta_h = \sum_t a_t h(t) =
\bar h_{\text{on}} - \bar h_{\text{off}}$. Then (derived, docs/38 Section 6)

$$
\beta_{bm:D} = -\frac{\bar\varsigma\zeta\,\Delta_h}{\sigma_{bm}}, \qquad
\mathrm{Var}(\Delta) = (\bar\varsigma^2\zeta^2 + \sigma_v^2)\Delta_h^2 + V_0,
$$

$$
r_{\Delta B} = -\frac{\bar\varsigma\zeta\,\Delta_h}
{\sqrt{(\bar\varsigma^2\zeta^2 + \sigma_v^2)\Delta_h^2 + V_0}}.
$$

Here $V_0$ is the variance from serial noise and the other response
factors, assumed independent of $\varsigma_i$. With $\Gamma = \bar\varsigma\zeta$ and
$H = \bar\varsigma^2\zeta^2 + \sigma_v^2$ the magnitude
$\lvert r_{\Delta B}\rvert = \Gamma\lvert\Delta_h\rvert/\sqrt{H\Delta_h^2 + V_0}$
has derivative $\Gamma V_0/(H\Delta_h^2 + V_0)^{3/2} > 0$ in $\lvert\Delta_h\rvert$.
Power is therefore strictly increasing in the contrast-weighted exposure.

Two features differ from the published construct. The contrast variance
now depends on carryover. Power is capped by the share of sensitivity
variation that the biomarker explains, because $\lvert r_{\Delta B}\rvert
< \bar\varsigma\zeta/\sqrt{\bar\varsigma^2\zeta^2 + \sigma_v^2}$ for every
$\Delta_h$. With $h \in [0, 1]$ the attainable value is lower still. No
design can exceed the bound.

Under anchored offset with the on-drug course held fixed, each off-drug
$h(t)$ rises with $t_{1/2}^{R}$ and $\Delta_h$ falls, so power falls. Under
the full turnover model a longer response half-life also slows onset and
changes the restart level, so $\Delta_h$ need not be monotone for every
schedule. It must be checked per design.

#### D.4 Design and analysis implications

Off-drug visits soon after discontinuation carry the least contrast when
the response half-life is long. Assessment at four to five response
half-lives restores $\bar h_{\text{off}} \approx 0$. If the response
half-life is a week or more, an assessment one week after stopping adds
little to the interaction whatever the analysis. The analysis should use an
exposure variable built from the same time course, $D_{bc}$ with the
response half-life. Because the half-life is uncertain, power should be
reported across a range.

#### D.5 What adopting the model would involve

A new `dgp_architecture` value would need parameters $\bar\varsigma$,
$\zeta$ or $c_{bm}^{\text{peak}}$, $\sigma_v$, $\sigma_\xi$ with its
correlation, and the response half-life. No correlation matrix would be
formed. Three checks are required before use (docs/38 Section 9). Size must
hold when $\zeta = 0$. Results must reduce to the no-carryover case as
$t_{1/2}^{R} \to 0$. Simulated moments must match Section D.2. Every paper
that simulates through `generateData()` would need its results compared
with the current architectures before any are replaced.

#### D.6 Limits of the proposal

The premises are pharmacological. The prazosin plasma half-life comes from
one study of 24 normotensive volunteers. The response half-life is unknown.
Multiplicative moderation is a modeling choice. A biomarker that acts on
the onset or offset rate would need moderation of $k_{\text{out}}$ and
would give a different profile. The derivations assume joint normality and
independence of the other response factors from $\varsigma_i$. Shared
patient-level effects would add terms to $V_0$ and to $\beta_{bm:D}$.

### Appendix E. Five processes on the seventeen features

Docs/51 Section 20 compares five processes. Features 1 and 11 to 17 are the
same for all five except where noted. The rows that differ follow.

| Feature | Published | Package `covar` | Refined | Mean moderation | Sensitivity model |
|---|---|---|---|---|---|
| 2 Onset | Gompertz | Gompertz | Gompertz | Gompertz | turnover $h(t)$ |
| 3 Offset | recursion | anchored | anchored | anchored or recursion | anchored |
| 4 Re-exposure | zero | zero | zero | zero | residual |
| 5 Encoding | covariance, step | covariance, graded | covariance, graded | mean, on drug or decayed | mean through sensitivity |
| 6 Prognostic pathways | none | expectancy only, now more | natural course, expectancy, baseline in driver | possible | possible |
| 7 Dependence | compound symmetry 0.8 | non-separable AR(1) | separable AR(1) 0.7 | as chosen | rank-one plus serial |
| 8 Heterogeneity | constant variance | same | same | same | shrinks with response |
| 9 Observation | censoring sets | censoring sets | phase error, MCAR and MAR in driver | as chosen | as chosen |
| 10 Validity | silent repair | repair in sampler | stop | always valid | valid by construction |

Table: Differing rows of the five-process comparison (docs/51 Section 20,
inspected). The package column for feature 6 is updated from the current
code, which has expectancy, natural-course and baseline couplings.
The package column for feature 10 is superseded by Section 3.7.1.

Docs/51 Section 21 states three findings for the introduction of paper 01.
The power collapse under small carryover is produced jointly by features 3
and 5. Feature 7 bounds feature 5. The compound-symmetry ceiling of
0.256 sits below the published effect sizes. A separable AR(1) structure
raises it to 0.440 at $\rho = 0.8$ and to 0.474, or 0.480 in Hybrid, at
$\rho = 0.7$. Feature 6 decides which analysis is valid.

## 6. Reproduce

The closed-form checks of this document are in one script,
`analysis/scripts/whitepaper-checks/d3-check.R`. It computes the Gompertz
landmarks, the carryover means, the AR(1) correlations, the coupling values
and the ratios quoted as reproduced. Run it with `Rscript`. It needs only
base R. The directory has a README that maps each check script to its
draft. Other `d3-check.R` mentions in this document name the same file.

Entry points for the results taken from sources follow.

- Ceilings by correlation: `ceilings-graded-by-rho.csv` and docs/44 Step 6.
- Coupling closed form and conditional equivalence:
  `analysis/scripts/compendium-mathematics/check-coupling-closed-form.R`.
- Spread argument and historical values:
  `analysis/scripts/compendium-mathematics/check-historical-results.R`, block
  G.
- Gompertz landmarks and rank:
  `check-gompertz-rmanova-cycles.R` and `check-landmarks-hybrid-ceilings.R`.
- Power under the adjustments:
  `analysis/scripts/quick-sim/hendrickson-problems/04-power-simulation.R`,
  summarized by `05-summarize-power.R` into
  `power-summary-reps500-car1-anchored.csv`.
- Common-grid contrast values come from the same CSV. The script
  `12-common-grid-contrast.R` defaults to 100 replicates and writes RDS.
- Stress test: `11-strawman-stress-test.R`, output
  `analysis/data/quick-sim/carryover-closed-form/strawman-stress/summary-full-anchored.csv`.
  The 0.2-week rerun output is untracked in `strawman-stress-th02/`.
- Gradual-onset tables: `89-gradual-onset-tables.R` and
  `88-matched-observed-correlation.R`, outputs
  `gradual-onset-tables/table1-gradual.csv` and `table4-gradual.csv`.
- Biomarker scaling:
  `analysis/scripts/quick-sim/biomarker-scaling/01-invariance-check.R` and
  `02-free-baseline-check.R`.
- Carryover recursion tables: docs/53 Section 10.

The sources give no run identifiers for these results, apart from the job
numbers 14 and 15 of the stress test. We record 'none stated' in the
trace table.

## 7. Closing points

1. The refined process fixes eight components. It couples the biomarker to the
   drug response with a profile that fades off drug (Rule 1, with the onset
   rule open in Section 3.6). It uses AR(1) and separable correlation at 0.7.
   It anchors carryover at the last on-drug mean. It stops on an infeasible
   matrix. The reference strength 0.45 lies inside every ceiling by at least
   0.02.
2. Of the four differences from the published process, the coupling rule
   and the carryover recursion are repairs. The within-factor correlation is
   a modeling choice that we hold as a judgment. The cross-factor form
   follows from it. A number quoted for a ceiling must name the comparison
   it belongs to.
3. The code now implements steps 1 to 4 of the roadmap. It does not implement
   the separable cross block or the factored generator. The
   `original-extended` collection and the vendored `nof1power` package still
   compound carryover and need a decision. The status column of earlier
   documents is out of date for step 1.
4. The onset of the biomarker interaction has two candidate rules, and we
   have not chosen between them. At a 2-week half-life the closed-form
   sample size is 285 under the decaying rule with correlation encoding
   and 530 under the gradual rule with mean-shift encoding, with compound
   symmetry. The like-for-like figure for the decaying rule is 293, so the
   ratio is 1.81 and not 1.86. A paper should report the result under at
   least two profiles and state its encoding and normalization.
5. The pharmacodynamic sensitivity model and the features 11 to 17 are
   derived and unsimulated. Their effects should be treated as arguments
   until a simulation checks them.

## 8. Open items

1. **Gradual-onset rule (decision 4).** Section 3.6 states both rules and
   does not choose. Docs/91 records Option A as the decision of 2026-12-09
   and recommends Option B. `docs/96` lists the choice as open. The
   correlation rule and the 0.1-week half-life differ among `docs/81`,
   `docs/91` and `docs/92`. We did not read `docs/81`.
2. **Closed form that D4 reports (decision 10).** CM gives 0.721 for the
   Hybrid closed-form power under the published construct. `docs/96`
   reports 0.427 from `docs/92`. We read `docs/92` and `table1-gradual.csv`.
   The value 0.427 is the correlation encoding with design-wide-maximum
   normalization. It is not comparable with 0.721 as a new rule against the
   old rule. We do not settle the decision.
3. **Which stress-test numbers survive (decision 5) and the paper 01 against
   paper 15 null rate (decision 7).** Section 3.9.2 gives stored values
   and does not choose. We did not read the sources of decision 7.
4. **Encoding gap in docs/91 and docs/93.** Docs/91 Section 7.4 and docs/93
   Section 6 say the decaying factor costs little. They cite 0.599 against
   0.631 at 0.5 week and 0.272 against 0.278 at 2 weeks. Those pairs differ in
   encoding and not in decay factor. The decaying factor itself moves
   mean-shift power from 0.682 on drug only to 0.599 at 0.5 week and 0.272 at
   2 weeks. We report the numbers and flag the wording.
5. **Compounding carryover in two collections.** Line 217 of
   `implementations/original-extended/R/generateData.R` uses the recursion.
   Lines 99 to 112 of `implementations/nof1power/R/carryover_models.R` also
   compound. The package and tidyverse collections anchor. The roxygen text of
   the tidyverse `apply_carryover_to_component()` describes a recurrence while
   its code anchors.
6. **Stale statements about the package.** Docs/44 and `ch10` call step 1
   partial. Docs/44 says no parameter exists for a biomarker related to
   the natural course. Docs/51 says only the expectancy coupling is in the
   package. The code has `c.bm.tv`, `c.bm.bl` and a mean-shift variant of
   the natural-course coupling (inspected).
7. **Ceiling at AR(1) alone.** Docs/32 reports a ceiling of 0.16 and docs/32
   with docs/34 Table 4.1 reports a worst cell of 0.151. The two differ by
   the first-visit coupling convention. Docs/44 reports OL falling from
   0.893 to 0.576 under the decaying cross block and 0.535 under the
   constant block. The labels need one ledger. D4 holds it.
8. **Published power at 0.1 week.** Three comparator runs exist. Docs/37
   Appendix A gives 0.126 against an independent reconstruction of 0.080,
   about 2.4 combined standard errors apart. Docs/51 Feature 5 gives 0.126
   against 0.076 from a run of 250 replicates per cell with other seeds, about
   2.2 combined standard errors apart. D2 reports 0.078 from `docs/53` Section
   8.3 and `docs/55`, with 500 replicates (quoted from D2, sources not
   opened). We report all three and do not choose.
9. **Allocation in the stress-test runs.** The sources do not state it for
   job 15. The driver default is `ALLOCATION='random'`
   (`11-strawman-stress-test.R` lines 58 and 61 to 66). The file-name tag
   rule suggests that `summary-full-anchored.csv` is randomized and that
   `-anchored-fixed` marks fixed allocation. We state this as a pattern
   in the file names only. We do not infer the allocation of job 15 and
   label it unverified.
10. **F1A0B power.** `docs/57` reports a gain and `docs/64` reports no
    gain. They are unreconciled, as the settled decision directs.
11. **The 15.4% and 6.9% figure.** It is not narrated in a live manuscript,
    and its comparability caveat stands.
12. **Pharmacodynamic ratio.** `ch06` states 36-fold for 0.5 week against
    2.3 hours and labels it inferred. We reproduce 36.5.
13. **Sources not read.** We did not read in full `docs/31`, `34`, `35`, `37`,
    `40`, `45` to `49`, `55`, `57`, `64`, `65`, `81`, the other `legacy/`
    notes (`legacy/23` and `legacy/54` included), gxn1, papers 01, 02, 07, 11
    or CM itself. Citations to them rest on the documents we read. The
    correction pass opened only three passages, the Appendix A paragraph of
    `docs/37`, the Section 8.1 paragraph of `docs/57` and the job paragraph of
    `ch10`. We did not run the package tests, the parity tests or any
    simulation.

## Number trace

| Document table | Source file | Script | Output file | Run id | Regime |
|---|---|---|---|---|---|
| Gompertz landmarks | docs/24, 25, ch05 | `d3-check.R` | console | none | closed form, reproduced |
| Carryover means by form | docs/53 6.2 via ch06 | `d3-check.R` | console | none | closed form |
| Ceilings by correlation | docs/44 Step 6 | not stated | `carryover-closed-form/ceilings-graded-by-rho.csv` | none stated | closed form |
| Ceilings, even schedule | docs/32 3.3, 4.3 | not stated | not stated | none stated | closed form |
| Ceilings, Rule 1 and Rule 2 | docs/91 5.3, docs/93 | `coupling_ceiling()` in gxn1 | not stated | none stated | closed form |
| Closed-form power, rules | docs/91 7.1, 7.4 | `89-gradual-onset-tables.R` | `carryover-closed-form/gradual-onset-tables/table1-gradual.csv` | none stated | closed form |
| Sample sizes, rules | docs/91 7.2 | `89-gradual-onset-tables.R` | `table4-gradual.csv` | none stated | closed form |
| Monte Carlo, rules | docs/91 7.3 | patched shift in memory, A4b | not stated | none stated | quoted, not rerun, 1,000 reps |
| Power under adjustments | ch10 via docs/36 6.8 | `04-power-simulation.R`, `05-summarize-power.R` | `hendrickson-problems/power-sim/power-summary-reps500-car1-anchored.csv` | none stated | quick-sim, 500 reps |
| Common-grid contrast | ch10 | `04-power-simulation.R`, `05-summarize-power.R` | `power-summary-reps500-car1-anchored.csv` | none stated | quick-sim, 500 reps |
| Power, configurations D and E | ch07 via docs/36 6.8 | `04-power-simulation.R`, `05-summarize-power.R` | same file | none stated | quick-sim, 500 reps |
| Stress-test F1 power | ch10 | `11-strawman-stress-test.R` | `carryover-closed-form/strawman-stress/summary-full-anchored.csv` | job 15 | stress test, anchored, 0.5-week analysis, allocation not stated (unverified) |
| Free-baseline raw against centered | docs/78 3 | `02-free-baseline-check.R` | not stated | none | synthetic, 300 reps |
| Scale invariance | docs/78 2 | `01-invariance-check.R` | not stated | none | synthetic, 20 data sets |
| Prognostic cells | docs/51 Feature 6 via docs/49 | `11-strawman-stress-test.R` | `carryover-closed-form/strawman-stress/decision-screen-ds-nosym-all14.csv` | none stated | stress test, recursive |
| Dropout cells | docs/51 Feature 9 | `11-strawman-stress-test.R` | `carryover-closed-form/strawman-stress/summary-full.csv` | none stated | stress test, recursive |
