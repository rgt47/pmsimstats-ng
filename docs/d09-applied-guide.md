# D9. Applied guide: tutorials, real trials and software
*2026-12-12 07:26 PST*

Author: pmsimstats team

Status: revised draft. It passed a referee pass and a correction pass,
and the cross-document audit corrections of 2026-12-12 are applied. No
sign-off by the project lead is recorded. Written from `docs/67`,
`docs/68`, `docs/76`, `docs/69`, `docs/84`, `docs/94` and `docs/56` as
read on 2026-12-12. Derivations are cited to D4, D5 and D6
and are not repeated. We reran no simulation. The tables are relabeled
and not regenerated. Where a table is relabeled, the numbers are those of
the source.

## 1. Purpose, prerequisites and evidence regime

### 1.1 Purpose

This document is the applied guide to the pmsimstats-ng program. It
serves a reader who wants to use the results and does not need to
rederive them. It has seven parts.

1. Three tutorials. The first builds the analysis of an aggregated
   N-of-1 trial one component at a time. The second builds the design.
   The third explains the interaction estimand as a difference in band
   width.
2. The recipe for the recommended analysis F1, with two worked
   examples.
3. A chapter on real trials. It reports what the sources say about the
   prazosin trial that motivated the project and about the VA trial
   CSP 563.
4. A chapter on the software package `gxn1`.
5. A pointer to the simulation-host workflow.

The tutorials are written at levels 1 and 2. They define each term
before they use it. They give concrete numbers from the source. The
analysis tutorial ends by adding the expectancy terms of F1, so that it
reaches the analysis the project now recommends. The software and
real-trial chapters are written at level 3.

### 1.2 Prerequisites

The reader of the tutorials needs one course in linear regression. That
means knowing what a coefficient, a standard error, a $p$-value and a
$t$-test are. The reader does not need mixed models. Section 3.1
introduces them where the problem requires them.

The reader of Sections 3.4 to 3.6 needs the design conventions of D1.
The reader who wants a derivation instead of an example should consult D4, D5 and D6. D4 holds the closed-form power and the upper bound on the biomarker-response correlation. D5 holds the design criterion and the Hybrid and crossover comparison. D6 holds the analysis model. Each tutorial section names the
document that holds its derivation.

### 1.3 Evidence labels

The master definitions of the evidence labels are in D10 Section 1.1.
D9 follows them with one addition and one mapping. 'Inspected' means we
read the source document, the code or the stored output and did not rerun
it. 'Reproduced 2026-12-12' means we recomputed a closed-form value in R.
The scripts are `analysis/scripts/whitepaper-checks/d09-check.R` and
`d09-check2.R`. Section 6 lists what they checked. 'Derived' means the
result follows from an equation in the cited document. 'Inferred' means
the statement is consistent with the evidence and was not tested.
'Unverified' means we could not check it.

The addition is 'quoted'. D9 uses it for a value that the source gives and
that we did not check. D10 does not define that word. The nearest D10
label for such a value is 'unverified'.

The mapping concerns 'verified'. D10 uses 'verified' for a source that ran
the computation and stored the output. We ran none of the simulations of
D9, so we never apply 'verified' on our own authority. Where a source says
'verified', we write 'quoted, source marked verified'. In D10 terms that
phrase means 'verified' by the source and not rerun by us.

The Monte Carlo standard error (MCSE) of a rejection rate $\hat\pi$ over
$R$ replicates is $\sqrt{\hat\pi(1-\hat\pi)/R}$. At $\hat\pi = 0.05$ it
is 0.0049 for $R = 2{,}000$ and 0.0097 for $R = 500$. At
$\hat\pi = 0.5$ and $R = 500$ it is 0.022. We reproduced the last value
and the first. We state the replicate count beside every rate. Where a
source gives no MCSE, we give the binomial value and say so.

All studies in this program are exploratory. None was pre-registered.
None is confirmatory.

### 1.4 How to read the tables

The tables of this document are relabeled and not regenerated. We copied
every number from its source and changed only the analysis label. A table
whose numbers were computed under an old label says so in its caption.
Annex 5.3 lists the seven evidence regimes, T1 to T7, and says how far each
carries to the recommended process. Annex 5.4 maps every old label to its
final label. A reader of the tutorials needs neither annex at first reading.

Seven terms recur and are defined here once.

- **Papers and D numbers.** Papers 01, 02 and 15 are manuscripts under
  `analysis/report/`. D1 to D9 are the consolidated documents of this
  series.
- **CM.** The mathematics compendium, `analysis/report/compendium-mathematics.tex`.
- **S.** The stress-test analysis without expectancy terms. It regresses
  the symptom score on the centered biomarker, time, the exposure-weighted
  drug indicator and their product.
- **ES, DS and R.** Three comparison analyses of `docs/56`. ES adds a
  biomarker term at baseline to S. DS lets AIC choose the half-life for S.
  R uses compound symmetry and a binary drug indicator, as the published
  analysis did.
- **Guard.** A rule that codes a patient as unexposed before the first
  dose. Section 3.4.2 explains it.
- **Leak.** The part of a prognostic biomarker slope that the interaction
  estimate absorbs when the model cannot separate the two.
- **$c_{bm}$.** The correlation between the biomarker and the drug
  response. Section 3.3 defines it.


## 2. Summary of findings for a clinician

This guide gives five practical answers. Each cites the section that holds
the evidence. Terms in this summary are defined in Section 3.1 and in
Section 1.4.

1. **The analysis.** We recommend a linear mixed model of the symptom
   score. It gives each patient a random intercept. It lets the
   correlation between visits fade with the time between them. It weights
   the drug indicator by the exposure that remains after drug stops. It
   adds terms for the patient's expectation of benefit. The test of the
   biomarker-by-drug interaction uses a robust standard error with a
   small-sample correction. We fix the carryover half-life at 0.2 week and
   call this analysis F1. The expectancy terms protect the test when the
   biomarker also predicts the placebo response or the natural course.
   They lower power in some settings. Section 3.4 gives the numbers and
   the regime that produced them.
2. **Simpler analyses.** In a toy trial of 40 patients, a random
   intercept alone rejected a true null in 0.082 of 2,000 trials (MCSE
   0.006). Adding AR(1) residuals gave 0.050 (MCSE 0.005). In the stored
   stress test, the analysis without expectancy terms rejected a true null
   in 0.099 and 0.100 of 1,000 trials per cell. Those cells had a
   biomarker that tracked the natural course or the placebo response. F1
   rejected 0.047 and 0.040 (quoted, `docs/56`, run before the 0.2-week
   policy).
3. **The design.** Neither the Hybrid nor the one-cycle crossover is
   better in every setting. The Hybrid starts open label and then
   switches between blinded drug and placebo. The crossover gives each
   patient one drug period and one placebo period. At $N = 70$ and
   $c_{bm} = 0.25$, a mixed-model analysis with a data-chosen half-life
   had power 0.663 in the Hybrid and 0.351 in the crossover without
   carryover. At a one-week half-life the powers were 0.418 and 0.387
   (quoted, `docs/68` Table 9, 1,000 replicates per cell, predates the
   label change).
4. **The blood-pressure biomarker.** CSP 563 did not replicate the
   published association. The interaction was +0.25 CAPS points per
   10 mm Hg with a 95% interval of $-2.72$ to $3.21$ in 279 participants
   (quoted, `docs/69`). The trial cannot test the effect sizes that the
   simulations use.
5. **The software.** The package `gxn1` generates data, specifies designs
   and analyses, and computes closed forms. It covers the Hybrid-type
   designs of papers 01 and 02. It does not yet reproduce the F1 analysis.
   The suite passed 754 checks on 2026-12-09 (quoted, `docs/84`
   Section 7.9, not rerun).

The clinician should read Sections 3.4 and 3.5 first. They state what is
recommended and what the sources do and do not show about real data.

## 3. Main text

### 3.1 Tutorial 1: building the analysis one component at a time

This tutorial follows `docs/67`. The derivations of the recommended
analysis are in D6. Level 1 to 2.

#### 3.1.1 The question

A drug rarely helps every patient equally. Suppose a blood test, the
biomarker $B_i$, could tell in advance who will benefit. A trial would
then need to show that the drug effect changes with the biomarker. In
regression language, it must show a biomarker-by-treatment interaction.
This interaction is the estimand of the whole program.

A biomarker that predicts the size of the drug effect is called
predictive. A biomarker that predicts how ill the patient is, whatever
the treatment, is called prognostic. A biomarker can be both. The
distinction returns in Section 3.1.9.

In an ordinary parallel trial each patient receives the drug or a
placebo. The drug effect of one person is never observed. In an N-of-1
trial one patient is observed on and off drug several times. The
patient's own on-minus-off difference estimates that patient's drug
effect. An aggregated N-of-1 trial analyzes many such patients together.
Each patient serves as the patient's own control. The person-to-person
variation in baseline severity then cancels from the comparison.

The program studies the Hybrid design of Hendrickson et al. (2020). It
has eight weeks of open-label drug, then a blinded discontinuation block,
then a short blinded crossover. Open label means the patient knows the
drug is being taken. Blinded means the patient does not know. There are
eight visits at weeks 4, 8, 9, 10, 11, 12, 16 and 20. Patients follow one
of four paths.

| Path | Drug state at weeks 4, 8, 9, 10, 11, 12, 16, 20 | Weeks since stopping |
|---|---|---|
| 1 | 1 1 1 1 0 0 1 0 | 0 0 0 0 1 2 0 4 |
| 2 | 1 1 1 1 0 0 0 1 | 0 0 0 0 1 2 6 0 |
| 3 | 1 1 1 0 0 0 1 0 | 0 0 0 1 2 3 0 4 |
| 4 | 1 1 1 0 0 0 0 1 | 0 0 0 1 2 3 7 0 |

Table: The four Hybrid paths. A 1 means on drug (`docs/67` Table 1,
quoted from `docs/40`)

Three features of this table shape the analysis. Each
patient contributes eight correlated measurements. The visits are
unequally spaced. Several off-drug visits come one or two weeks after
the drug stopped, so the drug may still be acting.

#### 3.1.2 The first analysis

The simplest analysis computes, for each patient, the mean score on drug
minus the mean score off drug. It then regresses this difference $\Delta_i$
on the biomarker by ordinary least squares. The slope is the interaction.
The test is a plain regression $t$-test with $N - 2$ degrees of freedom.

This analysis is the post-baseline contrast, stored as E9 and written G5
in `docs/67`. It performs respectably in paper 02. It has three
weaknesses. It treats every off-drug visit alike. A visit one week after
stopping is averaged with a visit seven weeks after stopping. It discards
the time order, so drift over twenty weeks is confused with the drug
effect. It weights every patient equally, whatever the number of on and
off visits.

#### 3.1.3 Tools: the model, size, power and simulation

The visit-level model is

$$
Y_{it} = \beta_0 + \beta_B B_i + \beta_T w_t + \beta_D D_{it}
       + \beta_{bm:D}\, B_i D_{it} + \varepsilon_{it},
$$

where $Y_{it}$ is the symptom score, lower is better, $w_t$ is the
calendar week and $D_{it}$ is 1 on drug and 0 off drug. The drug effect
for a patient with biomarker $B_i$ is $\beta_D + \beta_{bm:D} B_i$. The
interaction $\beta_{bm:D}$ is the slope of the drug effect on the
biomarker. Two habits follow. Keep the main effects when the interaction
is in the model. Center the biomarker at its sample mean, so that
$\beta_D$ is the effect for an average patient. Centering does not
change the interaction or its test.

Every analysis in this tutorial tests $\beta_{bm:D} = 0$ at the 0.05
level. Size is the probability of rejecting when the null is true. A
test with size above 0.05 is liberal. A test with size below 0.05 is
conservative. Power is the probability of rejecting when the null is
false. Power is meaningful only for a test whose size is correct.

A simulation study generates many artificial trials in which we choose
the truth. The fraction of rejections at a true null estimates size. The
fraction at a nonzero interaction estimates power. With $R = 2{,}000$
replicates and a true size of 0.05, the MCSE is 0.0049. Rates between
about 0.04 and 0.06 are consistent with a correct test.

#### 3.1.4 The toy laboratory

The companion script `analysis/scripts/tutorial-g9/01-toy-ladder.R` uses a
simple data-generating process.

$$
Y_{it} = 50 + u_i - 0.2\, w_t + (-5 + \beta_{bm:D} b_i)\, D^{*}_{it}
       + e_{it}.
$$

Here $u_i \sim \mathcal N(0, 4^2)$ is a patient intercept and $b_i$ is a
standardized biomarker. The residuals $e_{it}$ have standard deviation 3
and correlation $0.7^{|w_t - w_s|}$ between visits. The true exposure
$D^{*}_{it}$ decays with a half-life of one week after the drug stops.
There are $N = 40$ patients, ten per path. The null cell sets
$\beta_{bm:D} = 0$ and the alternative sets $-0.8$. Each cell has 2,000
replicates, and both cells use the same seeds. The interaction shifts the
mean of the drug effect. This is simpler than the correlation form of the
main program. The two forms behave alike given the biomarker.

| Toy step | Analysis, source label | Final label | Size (MCSE) | Power (MCSE) |
|---|---|---|---|---|
| A | OLS, every visit independent | none | 0.002 (0.001) | 0.095 (0.007) |
| B | random intercept, binary indicator | random intercept | 0.082 (0.006) | 0.501 (0.011) |
| C | G1, plus AR(1) residuals | `A1` | 0.050 (0.005) | 0.426 (0.011) |
| D | G6, G1 plus CR2 | `A2` | 0.058 (0.005) | 0.400 (0.011) |
| E | G3, exposure-weighted, true half-life | G3 | 0.056 (0.005) | 0.508 (0.011) |
| E | G8, G3 plus CR2 | `A3` | 0.056 (0.005) | 0.448 (0.011) |
| F | G9, half-life by AIC, CR2 | G9 | 0.056 (0.005) | 0.450 (0.011) |

Table: Toy ladder, $N = 40$, 2,000 replicates per cell, same seeds in both
cells (`docs/67` Table 2, quoted. Output file
`analysis/data/tutorial-g9/toy-ladder-summary.csv`, inspected and equal to
the table. Regime T1. Predates the label change)

Because every analysis ran on the same trials, two rows can be compared
trial by trial. The paired standard error of a difference is smaller than
either MCSE alone. We quote paired differences below.

#### 3.1.5 Toy steps A and B: clustering

Fitting the model by ordinary least squares treats the 320 rows of 40
patients as independent. They are not. A patient who is sicker than
average at week 4 is usually sicker at week 20. The estimate of
$\beta_{bm:D}$ remains unbiased. Its standard error comes from the wrong
variance formula. The interaction is mostly a within-patient contrast.
Patient-level variation cancels from it, but the ordinary standard error
still contains that variation. In the toy, OLS rejected a true null in
0.002 of trials and had power 0.095.

The cheapest correction gives each patient a random intercept $u_i$. A
random effect is a patient-specific deviation drawn from a distribution.
A mixed-effects model has both population coefficients and such
deviations. The random intercept implies the same correlation between any
two visits of one patient. This pattern is called compound symmetry.

In the toy, the random intercept alone rejected a true null in 0.082 of
trials (MCSE 0.006). In paper 02, the published analysis E0 rejected in
0.110 of trials, more than twice the nominal rate (quoted, `docs/67`
Section 5.4, regime T2). The power of a liberal test is not comparable
with other rows, because such a test rejects too often under any
hypothesis.

#### 3.1.6 Toy step C: correlation that fades with time

Compound symmetry says that weeks 9 and 10 are as alike as weeks 4 and
20. For symptom scores this is implausible. A first-order autoregressive
correlation, AR(1), says that correlation falls geometrically with the
time between visits, $\rho^{|w_t - w_s|}$. At $\rho = 0.7$ per week, two
visits one week apart correlate at 0.7. Visits four weeks apart correlate
at 0.24. Visits sixteen weeks apart correlate at 0.003 (reproduced
2026-12-12). The exponent is the calendar gap in weeks, not the count of
visits. The function `corCAR1(form = ~ t | ptID)` in the R package `nlme`
does this.

The analysis G1 (`A1` on the ladder) keeps the random intercept and adds
AR(1) residuals. In paper 02, E0 rejected at 0.110 and G1 at 0.038. An
isolation study changed one difference at a time. The residual
correlation accounted for the liberal size. The software and the degrees
of freedom method had no effect (quoted, `docs/67` Section 6.3). In the
toy, G1 rejected at 0.050 (MCSE 0.005). The toy generates exactly this
covariance, so G1 is correctly specified there.

#### 3.1.7 Toy step D: cluster-robust standard errors

Level 3. A reader at level 1 to 2 may skip to Section 3.1.8 and return
later. CR2 is a standard error estimator that uses the observed residuals
of each patient. Satterthwaite degrees of freedom adjust the reference
$t$ distribution for the small number of patients.

In paper 02, the size of G1, 0.038, was below 0.05. The extended
data-generating process has three components with different time courses.
No random intercept plus AR(1) reproduces its covariance exactly. The
working covariance is an approximation. A wrong working covariance gives
a wrong model-based standard error but an unbiased estimate.

The sandwich estimator measures the variance from each patient's observed
residuals and not from the assumed covariance. The plain sandwich is too
small when patients are few. The CR2 correction of Bell and McCaffrey
inflates each patient's residuals to undo the shrinkage that the fit
imposed. Satterthwaite degrees of freedom replace the normal reference
by a $t$ distribution whose degrees of freedom come from the data. With
35 or 70 patients they can be far below $N$.

In paper 02, CR2 moved the size from 0.038 to 0.055. In the toy, G1 is
correct, so CR2 had nothing to repair. G6 (`A2`) rejected at 0.058 and lost
0.026 of power against G1 (paired SE 0.007). A robust standard error is
noisier than a correct model-based one. A real analyst cannot know which
case holds. We therefore accept the small loss of size.

#### 3.1.8 Toy steps E and F: carryover and the half-life

Part of this section is level 3. The first paragraph suffices at level 2.

A drug does not stop working the day it is stopped. Suppose its effect
decays exponentially with half-life $t_{1/2}$. One half-life after
stopping, half the effect remains. The binary indicator codes every
off-drug visit as 0. In path 1 at a one-week half-life, week 11 still
carries half the effect and week 12 a quarter. This is measurement error
in a predictor, and it biases the interaction estimate toward zero. Power
falls. Size does not fall, because under the null there is no
interaction to attenuate.

The remedy replaces $D_{it}$ by $D_{bc,it}$. It equals 1 on drug and
$(1/2)^{t_{sd}/t_{1/2}^a}$ off drug after the first exposure. It equals 0
before the first exposure. Here $t_{sd}$ is the time since the drug was
stopped and $t_{1/2}^a$ is the half-life the analysis assumes.

| Week | 4 | 8 | 9 | 10 | 11 | 12 | 16 | 20 |
|---|---|---|---|---|---|---|---|---|
| $D_{it}$ | 1 | 1 | 1 | 0 | 0 | 0 | 1 | 0 |
| $t_{sd}$ | 0 | 0 | 0 | 1 | 2 | 3 | 0 | 4 |
| $D_{bc,it}$ | 1 | 1 | 1 | 0.5 | 0.25 | 0.125 | 1 | 0.0625 |

Table: Binary and exposure-weighted indicators on path 3 at an assumed
half-life of 1 week (`docs/67` Table 3, reproduced 2026-12-12 as
$0.5^{t_{sd}}$)

The third case of the definition matters in designs that begin on
placebo. Without it, a patient who starts on placebo has $t_{sd} = 0$ and
is coded as exposed. In the Hybrid design every path starts on drug, so
the case never arises.

In paper 02, moving from G6 to G8 raised power by 0.053 (paired SE
0.013). In the toy, G8 (`A3`) gained 0.048 over G6 (paired SE 0.008).
Size did not change. The paired difference in null rejection between G8
and G6 was $-0.001$ (SE 0.005). Toy step E gives the analysis the true
half-life, which no real analyst knows.

Toy step F chooses the half-life from the data. It fits the model at each
value of a grid and keeps the value with the smallest Akaike information
criterion, $-2\log L + 2k$. Every candidate has the same number of
parameters, so AIC picks the best-fitting half-life. Two points matter.
Candidates must be compared by maximum likelihood, because restricted
likelihoods of models with different fixed columns are not comparable.
The final fit is then repeated by restricted maximum likelihood.

The same data now choose the half-life and test the interaction. This is
post-selection inference. In paper 02, pooled over 7,987 null fits, G9
rejected at 0.055 and G8 at 0.049. The paired difference was 0.006 with
standard error 0.001 (quoted, `docs/67` Section 9.3, regime T2). In the
toy, G9 rejected at 0.056, the same as G8 (paired difference $-0.001$,
SE 0.002). Its power was 0.450 against 0.448 (paired difference 0.003,
SE 0.003). Under the alternative, AIC chose the true half-life of 1 week
in 1,552 of 2,000 trials, 0.5 week in 232 and 2 weeks in 216.

#### 3.1.9 Toy step G: the expectancy terms, and what the tutorial no longer recommends

`docs/67` ended at G9. Its Section 12 named the limit. If the biomarker
also predicts the placebo response or the natural-history trend, a model
without terms for those pathways attributes them to the interaction. The
program therefore recommends F1. It adds the design expectancy $\eta_t$
and its interaction with the biomarker. The expectancy is 1 in the
open-label phase, 0.5 when blinded and 0 at baseline. Section 3.4 gives
the recipe and the evidence. D6 gives the derivation.

The recommendation changed in three ways since the tutorial was written.
First, F1 replaces G9. Second, the half-life is fixed at 0.2 week and not
chosen by AIC with the interaction in the model. Third, the half-life
chosen from the data is a provisional variant, F1A0B. The tutorial text
of `docs/67` Section 9.3 says that the two stronger fixes gained no power
over a well-chosen fixed half-life. Section 3.4.6 shows that the
sources disagree on this.

| Toy step | Final label | What changes | Question answered |
|---|---|---|---|
| none | E9 (G5) | per-patient difference regressed on $B_i$ | simplest valid analysis |
| A | none | OLS on every visit | ignores clustering |
| B | none, a toy model | random intercept | clustering, compound symmetry |
| C | `A1` | AR(1) residuals in calendar weeks | correlation fades with time |
| D | `A2` | CR2 and Satterthwaite | working covariance is approximate |
| E | `A3` | $D_{bc}$ at an assumed half-life | carryover attenuates the interaction |
| F | G9 | half-life chosen by ML AIC | the true half-life is unknown |
| G | F1 | $\eta_t$ and $B^c_i\eta_t$ added, half-life fixed at 0.2 week | the biomarker may be prognostic |

Table: The analysis ladder of `docs/67` under the final labels. Step G is
added from `docs/56` and is not in `docs/67`

#### 3.1.10 The selection step in code

The selection loops over the half-life grid. It fits the model of Section
3.1.3 by maximum likelihood at each value, takes the value with the
smallest AIC and refits by REML. The CR2 test then comes from
`clubSandwich::coef_test()`. The recipe of Section 3.4.3 gives the code for
F1, and the loop is the same. The grid {0.25, 0.5, 1, 2} of the tutorial
predates the grid {0, 0.2, 0.5, 1, 2} that the project policy now specifies
for new runs.
### 3.2 Tutorial 2: designing a trial from the drug and the patients

This tutorial follows `docs/68`. The design criterion, the search over
schedules and the full comparison of the Hybrid and the crossover are in
D5. Level 1 to 2.

#### 3.2.1 What a design decides

A design specifies five things. They are the drug states and their order,
who knows which state, the visit times, what is randomized, and the length
of the trial with its number of visits. A good design
estimates the interaction precisely and without bias, with patients who
will enroll and stay. Precision, bias and feasibility often favor different designs.

The estimand decides the design family. A parallel trial compares two
groups of different people and carries all the between-person variation.
An aggregated N-of-1 trial sees each person on and off drug, so the
person's own baseline cancels from the contrast
$\Delta_i = \overline{Y}_{i,\text{on}} - \overline{Y}_{i,\text{off}}$.
An interaction test needs about four times the sample of a main-effect
test of the same size (Brookes et al., 2004, as cited in `docs/68`).
The saving from the within-person contrast therefore matters more for
interactions.

#### 3.2.2 The baseline candidate: the one-cycle crossover

The two-period crossover, written AB/BA, gives half the patients drug and
then placebo, and the other half placebo and then drug. The project
version has two 10-week blocks and eight visits every 2.5 weeks. It is
blinded throughout and has no washout. A washout is an unmeasured gap
after stopping, so that the next period starts free of carryover.

| Path | Drug state at weeks 2.5, 5, ..., 20 |
|---|---|
| A | 1 1 1 1 0 0 0 0 |
| B | 0 0 0 0 1 1 1 1 |

Table: The one-cycle crossover (`docs/68` Section 3, quoted)

Its strengths are balance, constant blinding, period effects that the
mirror-image paths make separable, and a carryover-free placebo-first
path. Its weaknesses are carryover in the drug-first path, a placebo
start for half the patients, and one switch per patient. Each strength
and weakness changes with the facts below.

#### 3.2.3 Facts about the drug

Onset is how fast the effect builds. At the published parameters the drug response reaches 3 percent of its ceiling after one week on drug. It reaches 39 percent after four weeks and 84 percent after eight (quoted, `docs/68` Section 4.1, from `docs/40`). A one-week on-drug period would measure
almost nothing. Each restart costs time, because the model resets time on
drug at every restart. Slow onset favors few, long on-drug periods.

Offset is the decay after stopping. The response half-life is the time
for the remaining effect on symptoms to halve. It can differ from the
half-life of the drug in blood. An off-drug visit taken before the effect
has decayed is contaminated. Each switch from on to off creates one
contaminated window. A long half-life therefore favors fewer switches.
With a two-week half-life under compound symmetry, the best one-switch
design has power 0.731 and the best seven-switch design 0.559 (quoted,
`docs/68` Section 4.2, from `docs/39` Section 4).

#### 3.2.4 Facts about the patients

Expectancy is the patient's belief about being on drug. The model scales
the placebo response by the design expectancy $\eta_t$. It is 1 in
open-label visits and 0.5 when blinded. If all open-label visits are on
drug, part of the on-minus-off contrast is really an open-label against
blinded contrast. In the Hybrid design the correlation of the drug
indicator with the expectancy is 0.59 (quoted, `docs/68` Section 5.1).
The analysis must model expectancy. Section 3.4 does so.

Willingness to enroll can outweigh any statistical consideration.
Acutely ill patients may refuse a trial that could start them on
placebo. Hendrickson et al. included an open-label phase so that such
patients could enroll, and they reported that recruitment then outpaced
the budget (quoted, `docs/68` Section 5.2). The loss of power is
measurable. Consider eight visits in total. Two open-label visits that replace two blinded visits cost 0.09 to 0.15 of power under compound symmetry. They cost 0.09 to 0.13 under AR(1) with 20 percent measurement error (quoted, from `docs/39` Section 7). A cheaper option, adding the
open-label phase before the blinded visits and leaving it out of the
contrast, was not evaluated.

#### 3.2.5 Facts about the outcome

Balance matters through the term $1/n_{\text{on}} + 1/n_{\text{off}}$ in
the variance of $\Delta_i$. With eight visits it is 0.50 for four and
four, 0.53 for five and three, and 0.67 for six and two (quoted,
`docs/68` Section 6.1).

The shape of the correlation decides whether the order of visits matters.
Under compound symmetry every pair of visits correlates equally, so the
order is irrelevant. Under AR(1), correlation fades with the gap in
weeks. A slowly drifting current state is shared by nearby visits and
cancels from a difference of nearby visits. The time part of the variance
of the contrast is $a^\top A a$, where $a$ holds the contrast weights and
$A_{ts} = \rho^{|w_t - w_s|}$. The code below computes it. At
$\rho = 0.8$ per week it gives the next table.

```{.r}
time_part <- function(weeks, on, rho = 0.8) {
  a <- ifelse(on == 1, 1 / sum(on), -1 / sum(1 - on))
  A <- rho^abs(outer(weeks, weeks, '-'))
  drop(t(a) %*% A %*% a)
}
co <- seq(2.5, 20, by = 2.5)
hybrid <- c(4, 8, 9, 10, 11, 12, 16, 20)
time_part(co, c(1, 1, 1, 1, 0, 0, 0, 0))      # crossover
time_part(hybrid, c(1, 1, 1, 0, 0, 0, 1, 0))  # Hybrid, path 3
time_part(co, c(1, 0, 1, 0, 1, 0, 1, 0))      # alternating
```

| Design | Switches per path | $a^\top A a$ |
|---|---|---|
| Crossover | 1 | 0.828 |
| Open label plus blinded discontinuation | 1 | 0.649 to 0.664 |
| Hybrid | 2 to 3 | 0.361 to 0.449 |
| Alternating every 2.5 weeks | 7 | 0.165 |

Table: Time part of the contrast variance under AR(1), $\rho = 0.8$ and no
measurement error (`docs/68` Section 6.2. We reproduced the crossover,
Hybrid and alternating rows on 2026-12-12 and obtained 0.828, 0.361 to
0.449 and 0.165. We did not check the open-label row)

The Hybrid has about half the time part of the crossover. The reason is
that its weekly blinded-discontinuation visits place off-drug visits next
to on-drug visits. More switches also create more contaminated windows.
Under AR(1) with 20 percent measurement error and a one-week half-life,
the best attainable power rises from 0.221 with one switch to 0.435 with
seven. Under compound symmetry with a two-week half-life it falls from
0.731 to 0.559 (quoted, `docs/68` Section 6.3). The ranking of designs
reverses with the correlation shape. Measurement error limits the gain
from close spacing.

#### 3.2.6 Worked example: prazosin for PTSD

The trial that motivated the program asked whether standing systolic
blood pressure at baseline predicts the reduction in PTSD symptoms under
prazosin (NCT03539614, `docs/68` Section 7). The onset was slow, with about 2.5 weeks of titration. The pharmacological offset was 0.1 to 0.2 week. The population was symptomatic and reluctant to accept placebo at entry. Improvement was possible over months, and the correlation shape was unknown.

The decisions follow from the facts. Start everyone on drug, open label,
for eight weeks. This answers recruitment and doubles as titration.
Blind from week 8 while everyone remains on drug at week 9. Randomize
whether the drug stops after week 9 or after week 10. At week 10 the two
groups differ only in drug state. Place weekly visits at weeks 9 to 12.
End with a short blinded crossover of two four-week periods, with visits
at weeks 16 and 20. Two randomizations give the four paths of Section
3.1.1. The result is the Hybrid design.

Other facts lead to other designs. These are illustrations and not
evaluated recommendations (quoted, `docs/68` Section 7.3). Consider a fast drug, short carryover, patients who accept placebo and fading correlation. A blinded design that alternates every two to four weeks is then close to the best in every condition of `docs/39`. Running the Hybrid
schedule fully blinded raised power from 0.663 to 0.739 under compound
symmetry with no carryover (quoted, `docs/68` Section 7.3, from `docs/39`
Section 3).

#### 3.2.7 The Hybrid design against the crossover

Both designs have eight visits over 20 weeks. The sources compare them
under two grids of simulations. We give the grids first.

- Grid 1 is paper 01, simrun job 40. It reports G9 only, at $N = 70$,
  $c_{bm}$ in {0, 0.25, 0.35, 0.45} and half-lives of 0, 0.2 and 1 week.
  There are 2,000 replicates per null cell and 1,000 per alternative
  cell.
- Grid 2 is paper 02, simrun job 27. It reports the whole ladder at $N$ of
  35 and 70 with 500 replicates per cell. The null cells use a one-week
  half-life. The power cells use $c_{bm} = 0.45$ and half-lives of 0, 0.5
  and 1 week.

Here $c_{bm}$ is the correlation between the biomarker and the drug
response. Larger values mean a stronger interaction. D4 gives the upper
bound on it.

| Design | 0 wk | 0.2 wk | 1 wk |
|---|---|---|---|
| Hybrid | 0.045 (0.005) | 0.051 (0.005) | 0.051 (0.005) |
| Crossover | 0.059 (0.005) | 0.048 (0.005) | 0.049 (0.005) |

Table: G9 Type I error (MCSE) by carryover half-life, $N = 70$, 2,000
replicates per cell, grid 1 (`docs/68` Table 7, quoted. Regime T3.
Predates the label change)

| Analysis, source label | Final label | Hybrid $N$ 35 | Hybrid $N$ 70 | Crossover $N$ 35 | Crossover $N$ 70 |
|---|---|---|---|---|---|
| E0 | E0 (stored) | 0.070 | 0.060 | 0.150 | 0.128 |
| G1 | `A1` | 0.042 | 0.032 | 0.030 | 0.046 |
| G6 | `A2` | 0.066 | 0.046 | 0.046 | 0.054 |
| G3 | G3 | 0.030 | 0.034 | 0.034 | 0.046 |
| G8 | `A3` | 0.044 | 0.054 | 0.052 | 0.050 |
| G4 | G4 | 0.042 | 0.038 | 0.042 | 0.050 |
| G9 | G9 | 0.060 | 0.058 | 0.058 | 0.056 |
| G5 (E9) | E9 (stored) | 0.052 | 0.056 | 0.054 | 0.038 |

Table: Type I error by analysis at a one-week half-life, 500 replicates
per cell, MCSE about 0.010, grid 2 (`docs/68` Table 8, quoted. Regime T3.
Predates the label change)

G9 held its size in both designs. Its rate was 0.045 to 0.059 in grid 1
and 0.056 to 0.060 in grid 2. The published analysis E0 was liberal in
the crossover, at 0.150 and 0.128, against 0.070 and 0.060 in the Hybrid.
E0 has no residual correlation. The source offers a plausible reason that
it did not test. The on and off visits of the crossover are far apart in
time, where the omitted correlation changes the variance of the contrast
most.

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

Table: G9 power (MCSE) at $N = 70$, 1,000 replicates per cell, grid 1
(`docs/68` Table 9, quoted. The standard error of the difference treats
the two designs as independent. Regime T3. Predates the label change)

| Analysis, source label | Final label | Hybrid 0 wk | Hybrid 0.5 wk | Hybrid 1 wk | CO 0 wk | CO 0.5 wk | CO 1 wk |
|---|---|---|---|---|---|---|---|
| E0 | E0 (stored) | 0.986 | 0.950 | 0.846 | 0.940 | 0.936 | 0.934 |
| G1 | `A1` | 0.992 | 0.960 | 0.790 | 0.880 | 0.874 | 0.832 |
| G6 | `A2` | 0.996 | 0.972 | 0.831 | 0.878 | 0.874 | 0.846 |
| G3 | G3 | 0.992 | 0.960 | 0.886 | 0.880 | 0.874 | 0.852 |
| G8 | `A3` | 0.996 | 0.976 | 0.904 | 0.878 | 0.874 | 0.842 |
| G4 | G4 | 0.990 | 0.962 | 0.876 | 0.878 | 0.874 | 0.844 |
| G9 | G9 | 0.996 | 0.974 | 0.900 | 0.880 | 0.880 | 0.850 |
| G5 (E9) | E9 (stored) | 0.986 | 0.950 | 0.848 | 0.788 | 0.780 | 0.752 |

Table: Power by analysis at $c_{bm} = 0.45$ and $N = 70$, 500 replicates
per cell, MCSE at most 0.022, grid 2 (`docs/68` Table 10, quoted. E0 is
liberal in the crossover, so its power there is not comparable. Regime
T3. Predates the label change)

Four readings follow. We check each against the tables.

1. Without carryover the Hybrid is more powerful. At $c_{bm} = 0.25$ the
   difference is +0.312 with SE 0.021. The extended process uses AR(1)
   correlation, which gives more information when on and off visits are close in time.
2. At a one-week half-life the advantage disappears. The differences are
   +0.031, +0.022 and +0.026 with SE 0.022, 0.021 and 0.016. None exceeds
   two standard errors. The Hybrid fell from 0.663 to 0.418 between 0 and
   1 week at $c_{bm} = 0.25$. The crossover moved from 0.351 to 0.387,
   which is within Monte Carlo error.
3. The analysis matters more in the Hybrid. At one week and $N = 70$ the
   G1 power was 0.790 and the G8 power 0.904, a gain of 0.114. In the
   crossover every analysis of the ladder lay between 0.832 and 0.852.
4. The post-baseline contrast loses most in the crossover. Its power was
   0.752 to 0.788, against 0.832 to 0.880 for the mixed models. Each
   crossover patient supplies one contrast between blocks ten weeks
   apart, and the AR(1) noise does not cancel.

The source text also states that at $N = 35$ and $c_{bm} = 0.45$ in grid 2
the G9 power was 0.85 in the Hybrid and 0.56 in the crossover. We traced
the pair to `analysis/data/tutorial-design/ladder-power-cbm045.csv` at a
half-life of 0. The Hybrid rate is 0.854 over 500 replicates (MCSE 0.016).
The crossover rate is 0.556 over 498 replicates (MCSE 0.022). The file
carries the label G9 (inspected, regime T3, predates the label change).

The verdict of `docs/68` Section 9.2 is that neither design dominates.
The Hybrid gains from interleaving, which exists only if correlation
fades with time. That must be checked for a real outcome. The open-label
start lowers statistical power in exchange for easier recruitment and titration. The
crossover is better when correlation is roughly constant, when the
analysis is simple and when period effects matter most. If patients
accept placebo and correlation fades, a blinded design that alternates
more often than either is likely to beat both (quoted, `docs/39` Section
6). If patients refuse placebo at entry, the open-label start is the
reason the trial can run at all.

### 3.3 Tutorial 3: the interaction as a difference in band width

This tutorial follows `docs/76`. The closed-form theory is in D4, and
the gradual-onset rule is in D4 Section 3.6. Level 1 to 2. Every number
in `docs/76` came from the script `03-band-width-tutorial.R` in
`analysis/scripts/quick-sim/hybrid-design-primer/`. The script stops
unless it reproduces Table 9 of `docs/40` and the closed-form power of
`docs/37`. It uses the published compound-symmetry construct with
correlation 0.8 within components and carryover anchored at the last
on-drug mean. We call these numbers regime T4. We did not rerun the
script.

The source labels its four scenarios A to D. These letters collide with
the ladder labels A0 to A6. We call the scenarios I to IV.

#### 3.3.1 One visit is a regression line

Fix one visit $t$. Let $b$ be the standardized biomarker and $BR_t$ the
drug response, the improvement caused by the drug at that visit. In the
simulation they are jointly normal with correlation $c_{bm}g_t$. Here
$g_t$ is the correlation profile, the share of the full biomarker-response
correlation present at visit $t$. For a jointly normal pair, the
conditional mean is a straight line in the other variable. Therefore

$$
\mathrm{E}(BR_t \mid b) = \mu_t + c_{bm}\,g_t\,\sigma_{BR}\,b .
$$

The slope is in points per standard deviation of biomarker. The band
width is the distance between the expected improvement of a patient one
standard deviation above the mean and one below.

$$
W_t = 2\,c_{bm}\,\sigma_{BR}\,g_t .
$$

With $c_{bm} = 0.25$ and $\sigma_{BR} = 8$ points, the full width is
$2 \times 0.25 \times 8 = 4$ points. At that correlation, the biomarker
explains $0.25^2 = 6\%$ of the variance of the drug response at one
visit. The interaction is therefore a small signal.

#### 3.3.2 Many visits

Level 3. A reader at level 1 to 2 may skip to Section 3.3.3.

A patient contributes 26 jointly normal quantities. They are the
biomarker, baseline, and $TV$, $PB$ and $BR$ at each of eight visits.
These are the natural-course, expectancy and drug responses. The
conditional mean of each quantity given $b$ depends only on its own
covariance with $b$. In the published construct the biomarker correlates
with $BR_t$ and with nothing else. Expectancy and natural course raise
and lower the whole band together. They do not change its width.

#### 3.3.3 The estimand is a difference in band widths

The post-baseline contrast, stored as E9, takes for each patient the mean
score on drug minus the mean score off drug over the eight post-baseline
visits. It regresses that contrast on the biomarker. Baseline cancels. The
expected slope, in points per mmHg, is

$$
\beta_{bm:D} = -\,c_{bm}\,\frac{\sigma_{BR}}{\sigma_{bm}}\,\mathcal G
 = -\,\frac{\bar W_{\text{on}} - \bar W_{\text{off}}}{2\,\sigma_{bm}},
\qquad \mathcal G = \bar g_{\text{on}} - \bar g_{\text{off}} .
$$

Here $\bar g_{\text{on}}$ and $\bar g_{\text{off}}$ are the means of $g_t$
over the on-drug and off-drug visits of a path. The numerator is how much
wider the band is on drug than off drug. The denominator converts 'per
two standard deviations' into 'per mmHg'. With $\sigma_{bm} = 15.36$ mmHg
the scale is $0.25 \times 8/15.36 = 0.130$ (reproduced 2026-12-12). A
patient whose blood pressure is 10 mmHg higher then has an on-minus-off
contrast 1.30 points lower when $\mathcal G = 1$.

#### 3.3.4 Three rules for the off-drug band

All differences among the scenarios lie in $g_t$ off drug.

- The decaying rule sets $g_t = 2^{-t_{sd}/t_{1/2}}$ off drug after
  exposure. The biomarker predicts the size of the drug effect, so as the
  effect fades the biomarker predicts less. NOTATION.md calls it graded
  coupling.
- The constant rule sets $g_t = 1$ wherever the mean drug response is not
  zero. After any positive half-life the mean is positive at every
  off-drug visit. The band stays fully open off drug, $\mathcal G = 0$,
  and the estimand is exactly zero. NOTATION.md calls it step coupling.
  The rule jumps from $\mathcal G = 1$ at a half-life of 0 to
  $\mathcal G = 0$ at 0.01.
- Mean moderation adds $\beta_{bm}\sigma_{BR}b$ to the drug response at
  on-drug visits. The band closes as soon as the drug stops, so
  $\mathcal G = 1$ at every half-life.

The four scenarios are no carryover (I), the constant rule at a 0.1-week
half-life (II), the decaying rule at a one-week half-life (III) and mean
moderation at one week (IV). D2 explains why the published code implies
the constant rule.

#### 3.3.5 Worked example: path 1, visit by visit

Path 1 has on-drug visits at weeks 4, 8, 9, 10 and 16. Its off-drug
visits are at week 11 ($t_{sd} = 1$), 12 (2) and 20 (4). The next table
gives the band width in points at each visit.

| Week | State | $t_{sd}$ | I: none | II: constant, 0.1 | III: decaying, 1 | IV: mean, 1 |
|---|---|---|---|---|---|---|
| 4, 8, 9, 10 | on | 0 | 4 | 4 | 4 | 4 |
| 11 | off | 1 | 0 | 4 | 2 | 0 |
| 12 | off | 2 | 0 | 4 | 1 | 0 |
| 16 | on | 0 | 4 | 4 | 4 | 4 |
| 20 | off | 4 | 0 | 4 | 0.25 | 0 |
| $\bar W_{\text{off}}$ | | | 0 | 4 | 1.083 | 0 |
| $\mathcal G$ | | | 1 | 0 | 0.729 | 1 |
| $\beta_{bm:D}$ | | | $-0.130$ | 0 | $-0.095$ | $-0.130$ |

Table: Band width $W_t$ and expected slope on path 1 (`docs/76` Table 3,
quoted and combined across the four identical on-drug weeks. Regime T4,
$c_{bm} = 0.25$)

For scenario III, $\bar W_{\text{off}} = (2 + 1 + 0.25)/3 = 1.083$. The
difference from the on-drug width is $4 - 1.083 = 2.917$. The slope is
$-2.917/(2 \times 15.36) = -0.095$. The same calculation for path 4 uses
off-drug visits at $t_{sd} = 1, 2, 3, 7$. Then $\bar g_{\text{off}} =
(0.5 + 0.25 + 0.125 + 0.0078)/4 = 0.221$, $\mathcal G = 0.779$ and
$\beta_{bm:D} = -0.101$.

| Scenario | Quantity | Path 1 | Path 2 | Path 3 | Path 4 | Pooled |
|---|---|---|---|---|---|---|
| I, none | $\mathcal G$ | 1 | 1 | 1 | 1 | 1 |
| II, constant, 0.1 | $\mathcal G$ | 0 | 0 | 0 | 0 | 0 |
| III, decaying, 1 week | $\mathcal G$ | 0.729 | 0.745 | 0.766 | 0.779 | 0.754 |
| III, decaying, 1 week | $\beta_{bm:D}$ | $-0.095$ | $-0.097$ | $-0.100$ | $-0.101$ | $-0.098$ |
| IV, mean, 1 week | $\mathcal G$ | 1 | 1 | 1 | 1 | 1 |

Table: Per-path and pooled $\mathcal G$ and slope (`docs/76` Table 4,
quoted, reproduced 2026-12-12 for scenario III. Regime T4)

The pooled slope is the average of the path slopes weighted by the
numbers on each path, 18, 18, 17 and 17. We reproduced the pooled
$\mathcal G$ of 0.754 from the four path values.

#### 3.3.6 The half-life

Under the decaying rule, $\mathcal G$ falls strictly as the half-life
rises. It is flat near zero. At the pharmacological half-lives of
prazosin, 0.1 to 0.2 week, it is within about 0.01 of 1. The sample size
for a given power grows roughly as $1/\mathcal G^2$.

| $t_{1/2}$ (weeks) | Path 1 | Path 2 | Path 3 | Path 4 | Pooled $\mathcal G$ | Pooled $\beta_{bm:D}$ | $1/\mathcal G^2$ | Power, $N = 70$ |
|---|---|---|---|---|---|---|---|---|
| 0.1 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | $-0.130$ | 1.00 | 0.721 |
| 0.2 | 0.989 | 0.989 | 0.992 | 0.992 | 0.991 | $-0.129$ | 1.02 | 0.712 |
| 0.5 | 0.895 | 0.896 | 0.917 | 0.918 | 0.906 | $-0.118$ | 1.22 | 0.631 |
| 1 | 0.729 | 0.745 | 0.766 | 0.779 | 0.754 | $-0.098$ | 1.76 | 0.473 |
| 2 | 0.514 | 0.556 | 0.547 | 0.588 | 0.551 | $-0.072$ | 3.30 | 0.278 |

Table: $\mathcal G$ by path and half-life under the decaying rule, with
the sample-size factor and the closed-form power of the post-baseline
contrast (`docs/76` Table 5, quoted. We reproduced the $\mathcal G$
columns and the pooled values. $1/\mathcal G^2$ reproduces to 1.00, 1.02,
1.22, 1.76 and 3.29. Closed form, no MCSE. Regime T4)

A trial planned for 70 patients without carryover needs about
$70 \times 1.76 = 123$ for the same power at a one-week half-life. At a
half-life of 0.5 week, a trial planned for 80% power at $N = 90$ needs
about $90 \times 1.22 = 110$ (reproduced, Exercise 4 of the source). The
factor $1/\mathcal G^2$ is approximate. It uses a residual standard
deviation that changes little, from 6.38 to 6.50 points between
scenarios I and III.

#### 3.3.7 From the slope to power

Level 3. A reader at level 1 to 2 may read only the first paragraph and
the last table.

The slope says what a test looks for. Power also depends on noise. The
variance of the contrast on path 1 is 44.13 in every scenario under the
compound-symmetry construct. It does not depend on $c_{bm}$ under
covariance moderation, because the contrast does not contain the
biomarker. The residual variance given the biomarker is $44.13 - 4\mathcal
G^2$. The biomarker explains part of the variation the contrast already
has. Under mean moderation the shift adds variance 4, so the total
variance is 48.13 and the residual variance stays at 44.13.

| Scenario | $\mathrm{Var}(\Delta)$ | Slope $\times\,\sigma_{bm}$ | Residual variance | $\mathrm{Cor}(\Delta, B)$ |
|---|---|---|---|---|
| I, none | 44.13 | $-2.00$ | 40.13 | $-0.301$ |
| II, constant, 0.1 | 44.13 | 0 | 44.13 | 0 |
| III, decaying, 1 | 44.13 | $-1.46$ | 42.01 | $-0.219$ |
| IV, mean, 1 | 48.13 | $-2.00$ | 44.13 | $-0.288$ |

Table: Variance of the contrast on path 1, compound symmetry (`docs/76`
Table 6, quoted. We reproduced the correlations $-0.301$ and $-0.288$
for I and IV. Regime T4)

Scenarios I and IV have the same expected slope. The residual variance of
IV is 4 points larger. That is the reason covariance moderation gives
more power than mean moderation at the same slope, 0.721 against 0.682.

The normal approximation to the power uses $z = |\bar\beta|/\mathrm{SE}$
with $\mathrm{SE} \approx \sigma_{\text{res}}/(\sigma_{bm}\sqrt{N-3})$.
For scenario I, $\sigma_{\text{res}} = 6.376$ and $\mathrm{SE} = 0.0507$.
The value 6.376 is the residual SD pooled over the four paths. The
residual variance is 44.13 on paths 1 and 2 and 45.02 on paths 3 and 4
(`docs/76`, quoted). The table above lists path 1 only, where scenario I
has variance 40.13 and SD 6.335. We did not recompute the pooled value.
Then $z = 2.57$ and power is $\Phi(z - 1.96) + \Phi(-z - 1.96) = 0.728$
(reproduced). The exact calculation uses a noncentral $t$ distribution
and gives 0.721.

| Scenario | Expected slope | SD, closed form | Simulated mean | Simulated SD | Power, exact | Power, normal | Power, simulated (MCSE) |
|---|---|---|---|---|---|---|---|
| I, none | $-0.1302$ | 0.0507 | $-0.1297$ | 0.0515 | 0.721 | 0.728 | 0.713 (0.006) |
| II, constant, 0.1 | 0 | 0.0532 | $-0.0004$ | 0.0535 | 0.050 | 0.050 | 0.050 (0.003) |
| III, decaying, 1 | $-0.0982$ | 0.0517 | $-0.0971$ | 0.0512 | 0.473 | 0.476 | 0.474 (0.007) |
| IV, mean, 1 | $-0.1302$ | 0.0531 | $-0.1314$ | 0.0531 | 0.682 | 0.689 | 0.694 (0.007) |

Table: Closed form against simulation, Hybrid, $N = 70$, 5,000 simulated
trials per scenario (`docs/76` Table 7, quoted, source marked verified. We
reproduced the normal-approximation power for I, III and IV as 0.728,
0.476 and 0.689. Regime T4)

Every simulated mean and power lay within two Monte Carlo standard errors
of the closed form. The largest discrepancy was 1.7 standard errors, for
the power of scenario IV (quoted).

#### 3.3.8 Misreadings, and the open choice of rule

Two misreadings recur.

1. 'Under the constant rule carryover weakens the interaction.' It
   removes it. At a half-life of 0.1 week the drug effect one week after
   stopping is 0.1% of its on-drug value, yet the band is fully open. The
   loss is a property of the rule and not of carryover.
2. 'The published analysis kept some power, so the interaction was partly
   there.' That analysis counts baseline as an off-drug visit. At baseline
   $g = 0$, so baseline alone keeps a small difference. The baseline-row
   contrast E9b has pooled slope $-0.029$ and power 0.081 (quoted,
   `docs/76` Section 12, from `docs/37` Section 5).

The decaying rule of this tutorial is one of two closed forms in the
sources. The proposal of `docs/92` lets the biomarker scale the amplitude
of the drug response, so that the interaction is small early in
titration. Under it, the closed-form power of the Hybrid design at $N = 70$ and $c_{bm} = 0.25$ is 0.427 with no carryover and 0.110 at two weeks. The values here are 0.721 and 0.278 (quoted, `docs/92`, and inspected in D4 Section 3.6). Decisions 4 and 10 of `docs/96` are open. We state both
values and do not choose. Every number in Section 3.3 is for the decaying
rule. The expectations of Sections 3.3.1 to 3.3.6 hold for any
correlation structure. The variances and the power hold only for the
construct stated.

The decaying rule is Rule 1 of D3 Section 3.6.2. Every closed-form value
of Section 3.3 and the `gxn1` example of Section 3.6.3 depend on decision
4 through that rule. D3 reports that Rule 2 lowers the closed-form power of
the Hybrid mean-shift form at 2 weeks from 0.272 to 0.170. We did not
recompute any value of D9 under Rule 2 and we do not choose a rule. The
Monte Carlo rates of Section 3.4 come from generators whose coupling rule
we did not read.

### 3.4 The recommended analysis F1: recipe and worked examples

This section follows `docs/56`. The derivations, the bias formulas and the
comparison with the other analyses are in D6. Level 2 to 3. All Monte
Carlo numbers are regime T5, the stress test as run on 2026-10-07 with
recursive carryover, fixed allocation and an assumed half-life of 0.5
week. They predate the label change and the 0.2-week policy.

#### 3.4.1 The status of the recommendation

The settled decision of 2026-12-11 is as follows. F1 at a fixed
half-life of 0.2 week is the recommended analysis. F1A0B, which chooses
the half-life from the data and calibrates the test by a bootstrap, is
provisional (`docs/96` Section 7, decisions 1 and 6). The stress test of
`docs/56` used 0.5 week as its base setting. That value is longer than the
pharmacological range of 0.1 to 0.2 week for prazosin. The stored 0.5-week
runs are not carried into D7 or D8 as results. We show them here because
the worked examples use them. Where a number depends on the 0.5-week
setting we say so.

#### 3.4.2 The model

For patient $i$ at visit $t$, baseline included,

$$
\begin{aligned}
Y_{it} = {} & \beta_0 + \beta_B B_i^c + \beta_T w_t
  + \beta_D D_{bc,it} + \beta_{bm:D}\, B_i^c D_{bc,it} \\
& + \beta_\eta \eta_t + \beta_{bm:\eta}\, B_i^c \eta_t
  + u_i + \varepsilon_{it}.
\end{aligned}
$$

Here $B_i^c$ is the biomarker centered at its baseline mean and not
scaled. The drug indicator $D_{bc,it}$ is 1 on drug, $2^{-t_{sd}/t_{1/2}^a}$
off drug after the first exposure and 0 before it. The expectancy $\eta_t$
is 0 at baseline, 1 in the open-label phase and 0.5 when blinded. The
random intercept $u_i$ has variance $\sigma_u^2$. The residuals have
correlation $\rho_a^{|t-s|}$ per week. The fit uses REML in
`nlme::lme`. The test of $\beta_{bm:D} = 0$ uses the CR2 standard error
with Satterthwaite degrees of freedom from `clubSandwich::coef_test`.

Why each term is present follows.

- Centering makes $\beta_D$ the drug effect at an average biomarker.
- $D_{bc,it}$ codes carryover. With the pre-exposure guard, a patient who
  starts on placebo is not coded as exposed. On the placebo-first path of
  the two-period crossover at a one-week half-life, the guarded indicator
  is 0, 0, 0, 0, 1, 1, 1, 1. The unguarded one is 1 at all eight visits.
  In a paired rerun of the crossover cells of paper 02, restoring the guard raised the power of the exposure-weighted analysis from 0.512 to 0.814. The rerun used 500 replicates (quoted, `docs/56` Section 3.2, from report 01, Appendix B.4).
- The expectancy terms exist because the Hybrid design builds in a
  confounding. Every open-label visit is on drug. The correlation of
  $\eta_t$ with the binary drug state is 0.588 over the nine rows (quoted,
  source marked verified, `docs/56` Section 3.3).
- CR2 computes the standard error from the observed residuals and does
  not rely on the working covariance being correct. In the worked example the Satterthwaite degrees of freedom
  were 25.8 to 30.5 at $N = 70$, against 555 to 557 for the model-based
  test. The critical value at 25 degrees of freedom is 2.06 and not 1.96.

The mechanism of the expectancy terms is as follows. Suppose the biomarker
predicts the natural course and not the drug effect. The true slope of the
score on the biomarker is 0 at baseline and $s_{\text{prog}}$ afterwards,
on or off drug. The analysis S, without the expectancy terms, has one
slope for baseline and all off-drug rows. It settles between the two true
values, and the on-drug rows push the remainder into the interaction.
Then $\hat\beta_{bm:D} \approx (1 - f)\, s_{\text{prog}}$. With working
independence and a binary indicator, $1 - f = n_0/(n_0 + n_3) = 0.223$.
Here $n_0 = 70$ and $n_3 = 244$ are the row counts of baseline and
blinded off-drug visits (quoted, source marked verified). The bias is fixed.
The false-positive rate therefore grows with $N$. F1 frees the baseline
slope, and an expectancy-scaled prognostic slope is absorbed exactly. For
a prognostic slope constant after baseline, F1 is approximately and not
exactly unbiased. The residual factor is $-0.051$ with working
independence and a binary indicator, and 0.089 under a random-intercept
CAR(1) working covariance (quoted, `docs/56` Section 3.3).

#### 3.4.3 The recipe

The steps fit F1 to a long data set `dat` with one row per patient and
visit, baseline included. The columns are `ptID`, `t` (weeks from
baseline), `Sx` (score), `bm` (biomarker), `on_drug` (logical), `tsd`
(weeks since discontinuation, 0 on drug and before first exposure) and
`De` (expectancy).

1. Fix $t_{1/2}^a$ before unblinding, from pharmacology. The policy value
   is 0.2 week. Write down the grid for the sensitivity analysis. The
   grid of the policy is {0, 0.2, 0.5, 1, 2} weeks.
2. Build the exposure indicator with the pre-exposure guard. Check that no
   patient who starts on placebo is coded exposed.
3. Center the biomarker at its baseline mean. Do not dichotomize it.
4. Fit the mean model with the expectancy terms by REML.
5. Test with CR2 and Satterthwaite degrees of freedom, clustered on
   patient, two-sided at 0.05.
6. Report the estimate per unit and per standard deviation of the
   biomarker, its CR2 standard error, degrees of freedom, $p$-value and
   95% interval. Report the coefficient of `bmc:De` as an exploratory
   measure. Report S and ES as sensitivity analyses. Report F1 over the
   half-life grid. Report the data's own half-life estimate and state
   that it is weakly identified. State the serial-correlation assumption
   behind the sample size.

```{.r}
library(nlme)
library(clubSandwich)

exposure_decay <- function(on_drug, tsd, t_half) {
  if (t_half <= 0) return(as.numeric(on_drug))
  ifelse(on_drug, 1, ifelse(tsd > 0, 0.5^(tsd / t_half), 0))
}

t_half_a <- 0.2
dat <- dat |>
  transform(bmc = bm - mean(bm[t == 0]),
            Dbc = exposure_decay(on_drug, tsd, t_half_a))
stopifnot(all(dat$Dbc[!dat$on_drug & dat$tsd == 0] == 0))

fit <- lme(Sx ~ bmc + t + Dbc + bmc:Dbc + De + bmc:De,
           random = ~ 1 | ptID,
           correlation = corCAR1(form = ~ t | ptID),
           data = dat, method = 'REML',
           control = lmeControl(opt = 'optim', maxIter = 200,
                                msMaxIter = 200))
coef_test(fit, vcov = 'CR2', test = 'Satterthwaite') |>
  subset(Coef == 'bmc:Dbc')
conf_int(fit, vcov = 'CR2', level = 0.95) |>
  subset(Coef == 'bmc:Dbc')
```

The recipe of `docs/56` set `t_half_a <- 0.5`. We changed it to 0.2 to
match the policy. We did not run the changed recipe. The 0.5-week version
matched the driver of the stress test to all printed digits on one trial
(quoted with source marked verified, a scratch check not kept).

Four warnings follow. Do not choose $t_{1/2}^a$ by AIC with the
interaction in the model and test as if it were fixed. That is F1A. Do
not use model-based standard errors with a compound-symmetry working
covariance. That is R. Do not drop the guard. Do not plan the sample size
for S and analyze with F1. In a fully blinded crossover the expectancy is
constant, and the expectancy terms are unidentified. The driver of paper
02 hit this with its `CO` preset, and every F1 fit returned `NA`
(quoted, `docs/64`).

#### 3.4.4 Worked example 1: one trial

One Hybrid trial of $N = 70$ was drawn from the stress-test cell
`prog-TV-const`. It had 18, 18, 17 and 17 patients per path. The biomarker
correlated 0.3 with the natural-course component at every visit, so it
was prognostic. The true prognostic slope is
$-0.3 \times 10/15.36 = -0.195$ points per unit of biomarker after
baseline (derived, `docs/56` Section 4.1). The seed was 20261009. The
first version has no interaction. The second has $c_{bm} = 0.30$ and a
true interaction of $-0.30 \times 8/15.36 = -0.156$.

| Case | Analysis | $\hat\beta_{bm:D}$ | SE (model) | $\nu$ (model) | $p$ (model) | SE (CR2) | $\nu$ (CR2) | $p$ (CR2) |
|---|---|---|---|---|---|---|---|---|
| $c_{bm} = 0$ | S | $-0.040$ | 0.085 | 557 | 0.636 | 0.085 | 30.5 | 0.637 |
| $c_{bm} = 0$ | F1 | $-0.050$ | 0.097 | 555 | 0.607 | 0.100 | 30.5 | 0.623 |
| $c_{bm} = 0.30$ | S | $-0.296$ | 0.097 | 557 | 0.0024 | 0.072 | 25.8 | 0.0004 |
| $c_{bm} = 0.30$ | F1 | $-0.224$ | 0.108 | 555 | 0.039 | 0.088 | 25.8 | 0.017 |

Table: Interaction test under S and F1 in one trial, F1 at a 0.5-week
half-life (`docs/56` Table 6, quoted with source marked verified, regime T5,
predates the label change)

Three readings follow. With no interaction, neither analysis rejects. The
estimate of S is half a standard error from zero. A single trial cannot
reveal S's bias, which is a fraction of a standard error at $N = 70$. With
the interaction both reject at 0.05. The F1 estimate is closer to the true
$-0.156$ and has the larger CR2 standard error, 0.088 against 0.072. The
model-based and CR2 standard errors differ in both directions, and the
degrees of freedom differ twentyfold.

The bias becomes visible in a large trial. The same construct at
$N = 2{,}000$, with 500 per path and seed 20261010, gave the next table.

| Case | Analysis | $\hat\beta_{bm:D}$ | CR2 SE | Ratio to $s_{\text{prog}}$ | Target |
|---|---|---|---|---|---|
| $c_{bm} = 0$ | S | $-0.0565$ | 0.0150 | 0.289 | 0 |
| $c_{bm} = 0$ | F1 | $-0.0184$ | 0.0170 | 0.094 | 0 |
| $c_{bm} = 0.30$ | S | $-0.1908$ | 0.0140 | | $-0.156$ |
| $c_{bm} = 0.30$ | F1 | $-0.1464$ | 0.0156 | | $-0.156$ |

Table: Interaction estimate against its target at $N = 2{,}000$ (`docs/56`
Table 7, quoted with source marked verified, regime T5, predates the label change)

With no interaction, S reported $-0.057$, which is 3.8 CR2 standard errors
from zero. Its ratio to the prognostic slope, 0.289, is close to the leaked fraction
of 0.276 computed for its working covariance. F1's estimate was
1.1 standard errors from zero. Its ratio, 0.094, is close to the computed
0.089.

#### 3.4.5 Worked example 2: stored Monte Carlo results

The next two tables read the stored stress test. Each size cell has 1,000
trials. Each power cell has 500.

| Null cell | S | F1 | ES | F1A | R |
|---|---|---|---|---|---|
| AR(1) curve | 0.049 | 0.062 | 0.059 | 0.068 | 0.076 |
| $N = 35$ | 0.058 | 0.053 | 0.050 | 0.059 | 0.081 |
| $t_{1/2} = 0$ | 0.036 | 0.049 | 0.042 | 0.043 | 0.072 |
| $t_{1/2} = 1$ week | 0.043 | 0.061 | 0.050 | 0.073 | 0.061 |
| 20% MAR dropout | 0.056 | 0.044 | 0.046 | 0.051 | 0.064 |
| pooled, 11 standard cells | 0.048 | 0.051 | 0.048 | 0.057 | 0.069 |
| prognostic: natural course, constant | 0.099 | 0.047 | 0.049 | 0.059 | 0.107 |
| prognostic: natural course, growing | 0.049 | 0.046 | 0.063 | 0.052 | 0.053 |
| prognostic: placebo response | 0.100 | 0.040 | 0.049 | 0.047 | 0.159 |
| prognostic: baseline severity | 0.050 | 0.040 | 0.050 | 0.045 | 0.075 |

Table: Null rejection rates by cell and analysis, a selection of the 15
cells of `docs/56` Table 8, 1,000 trials per cell (quoted (source:
verified), MCSE 0.0069 per cell and 0.0021 pooled, regime T5, predates the
label change)

Only the analyses that free the baseline slope keep their size in the
prognostic cells. S and R double their false-positive rate when the biomarker tracks
the natural course or the placebo response. F1 and ES do not. F1's
largest cell is 0.062, at the AR(1) curve's null point. It is about 1.7
MCSE above 0.05. F1 is right-sized when its half-life is wrong. With a
true half-life of 0 or 1 week and an assumed half-life of 0.5 week, F1
rejected 0.049 and 0.061.

| Alternative cell | S | F1 | ES | F1A | R |
|---|---|---|---|---|---|
| AR(1) curve, $c_{bm} = 0.30$ | 0.514 | 0.364 | 0.364 | 0.338 | 0.398 |
| CS curve, $c_{bm} = 0.25$ | 0.554 | 0.522 | 0.662 | 0.446 | 0.596 |
| $N = 35$ | 0.222 | 0.192 | 0.206 | 0.218 | 0.208 |
| $N = 150$ | 0.828 | 0.748 | 0.704 | 0.748 | 0.734 |
| prognostic: natural course, growing | 0.516 | 0.378 | 0.192 | 0.386 | 0.448 |

Table: Size-adjusted power, a selection of `docs/56` Table 9, 500 trials
per cell, MCSE at most 0.022 (quoted with source marked verified, regime T5,
predates the label change)

The power loss of F1 depends on the serial correlation. Under AR(1) data F1
loses 29% of S's power at the reference cell, and between 9% and 30% over
ten AR(1) cells. Under compound symmetry the loss is 6%, from 0.554 to
0.522. These values come from regime T5 of this document, the stored run.

The loss also depends on the regime. D7 Section 3.7.6 compares three runs of
the same 20 non-prognostic alternative cells (reproduced there). In the
master identifiers of D10, the stored run is T1, the anchored rerun at 0.5
week is T2 and the rerun at 0.2 week is T5. At the AR(1) reference cell F1
loses 29.2% in T1, 11.1% in T2 and 14.6% in T5. The mean loss over the 20
cells is 16.9% in T1, 12.3% in T2 and 12.5% in T5. The 29% figure is a
single cell of 500 trials and is the largest of the three. We did not
rerun these comparisons for D9 (quoted, D7). The loss comes from no longer using the baseline row as a clean
observation of the off-drug biomarker slope. No robust analysis reached
power 0.80 at $N = 70$ on this grid. At $N = 150$ F1 reached 0.748.

#### 3.4.6 The half-life from the data

F1A chose the half-life by AIC with the interaction in the model and
tested as if it were fixed. It failed the size criterion. Over 10,999
paired null trials, F1A rejected 0.057 and F1 rejected 0.051. When F1A
selected 2 weeks the rates were 0.079 and 0.046 (quoted (source:
verified), `docs/56` Section 6.1). The cause is that selection and test
use the same noise.

Two procedures remove the interaction from the selection. F1A0 chooses
the half-life by AIC on the model without the interaction. F1A0B
calibrates F1A0 by a parametric bootstrap that repeats the selection. The
sources report their power in two evaluations. We give them by cell and
do not reconcile them. D8 holds the full account.

| Source and cell | $N$ | Replicates | F1 | F1A0 | F1A0B |
|---|---|---|---|---|---|
| `docs/57`, $t_{1/2} = 2$, $c_{bm} = 0.45$ | 70 | 500 | 0.352 | 0.428 | 0.500 |
| `docs/57`, $t_{1/2} = 0$, $c_{bm} = 0.30$ | 70 | 500 | 0.488 | 0.500 | 0.550 |
| `docs/57`, $t_{1/2} = 1$, $c_{bm} = 0.30$ | 70 | 500 | 0.282 | 0.272 | 0.264 |
| `docs/57`, mean over 26 cells | 70 | 500 | 0.388 | 0.381 | 0.395 |
| `docs/64`, $t_{1/2} = 2$, $c_{bm} = 0.25$ | 70 | 500 | 0.193 | 0.269 | 0.269 |
| `docs/64`, Hybrid, $t_{1/2} = 0.5$, $c_{bm} = 0.25$ | 70 | 500 | 0.513 | 0.511 | 0.477 |
| `docs/64`, Hybrid, $t_{1/2} = 0.5$, $c_{bm} = 0.45$ | 70 | 500 | 0.950 | 0.954 | 0.944 |

Table: Power of F1 and its data-chosen versions in two evaluations, not
reconciled (`docs/57` Section 8.3, size-adjusted power, F1 fixed at 0.5
week, anchored carryover. `docs/64`, rejection rate, F1 fixed at 0.2 week,
refined process. MCSE 0.022 near 0.5)

The two evaluations differ in the fixed half-life of F1, in the way power
is computed and in the cells. At a true half-life of 2 weeks both show a
gain for the data-chosen versions, 0.148 in `docs/57` and 0.076 in
`docs/64`, at different effect sizes. At a true half-life of 0.5 week with the fixed value at 0.2 week, `docs/64` shows no gain. It shows a loss of 0.036 for F1A0B in the Hybrid cell at $c_{bm} = 0.25$, with an MCSE of
0.022 per rate. The
statement of `docs/67` Section 9.3 that the stronger fixes gained no power
over a well-chosen fixed half-life matches the second pattern. It does not
describe the cell at a true half-life of 2 weeks. We claim neither a
general gain nor its absence.

### 3.5 Real trials: what the sources report

This section is rewritten from `docs/69` and from the real-trial
passages of `docs/68`. It reports what the sources state and does not
extend them. None of the sources of this document reports an analysis of
real aggregated N-of-1 data with the methods of Section 3.4. The only
participant-level data analyzed are those of CSP 563, a parallel-group
trial. Level 3.

#### 3.5.1 The trial that motivated the program

The program began with a planned trial of prazosin for posttraumatic
stress disorder, registered as NCT03539614. The question was whether
standing systolic blood pressure at baseline predicts the reduction in
PTSD symptoms under prazosin (quoted, `docs/68` Section 7). The Hybrid
design of Section 3.1.1 was derived for it. Hendrickson et al. (2020)
reported that the open-label phase let acutely ill patients enroll and
that recruitment then outpaced the budget (quoted, `docs/68` Section 5.2,
from `docs/40`). That statement is a report of the original authors. It is
not a simulated quantity.

The simulation parameters were set from the published code of Hendrickson
et al., which calibrated them to an earlier positive trial of prazosin in
active-duty soldiers. Raskind et al. (2016) reported that higher
pretreatment blood pressure went with greater symptom reduction in that
trial. The size cited in the program is 14 CAPS points per 10 mmHg
(quoted, `docs/69` Section 3.2). CAPS is the Clinician-Administered PTSD
Scale.

#### 3.5.2 The second trial: CSP 563

The VA Cooperative Studies Program trial CSP 563 randomized 304 veterans
with chronic PTSD to prazosin or placebo, blinded throughout. It was
negative on its primary outcomes (Raskind et al., 2018). The CAPS total
was a secondary outcome. It was recorded at screening and at weeks 6, 10,
18 and 26, in 303, 273, 263, 249 and 245 records. `docs/69` analyzed the
participant-level data in a private compendium. Two analysis plans were
committed before any model in them was fitted. A measurement-error
follow-up and the parameter summaries were added afterwards. The studies
are exploratory. Only aggregate results appear here.

The design fixes what can be learned. Everyone was blinded at every
visit, so $\eta_t = 0.5$ throughout. The natural-history and
placebo-response components share one clock and one weight, so they are
not separately identifiable. No one stopped the drug, so there is no
information on carryover. It is a parallel trial, so the drug response
is identified only as a difference between arms. The data export has no
measure of expectancy or treatment guess and no dose records.

#### 3.5.3 The biomarker

A mixed model of the CAPS total change at weeks 6 to 26 included arm,
systolic blood pressure, week and their interactions. It adjusted for
baseline CAPS, the two randomization stratifiers and site. The covariance
was unstructured and inference used CR2. The blood pressure was the mean
of the screening and randomization-day readings.

| Quantity, CAPS points per 10 mmHg | Estimate | 95% CI |
|---|---|---|
| Interaction (prazosin minus placebo slope) | +0.25 | $-2.72$ to 3.21 |
| Prazosin-arm slope | $-0.89$ | $-3.14$ to 1.35 |
| Placebo-arm slope | $-1.14$ | $-3.23$ to 0.95 |
| Interaction, week 10 | +0.09 | $-4.85$ to 5.03 |

Table: Blood-pressure-by-arm interaction on CAPS total, 279 participants
(`docs/69` Table in Section 3.1, quoted. Regime T6)

The result did not depend on the analysis choices. With screening blood
pressure only the interaction was $-0.51$ ($-3.06$ to 2.04). With
randomization-day pressure only it was $+1.22$ ($-1.41$ to 3.86). With
supine pressure it was $-0.25$ ($-3.80$ to 3.29). In a week-10 ANCOVA it
was $+0.35$ ($-3.00$ to 3.70). The published association of $-14$ points
per 10 mmHg is excluded for the prazosin-arm slope. The sample therefore
did not replicate it.

Under the correlation encoding the arm-by-biomarker slope is
$-c_{bm}\,\sigma_{BR}/\sigma_{bm}$ per biomarker unit. With
$\sigma_{BR} = 8$ and the CSP 563 biomarker standard deviation of 14.2
mmHg, the next quantities follow.

| Quantity | Value |
|---|---|
| CSP 563 interval for $c_{bm}$ | $-0.57$ to 0.48 |
| Slope implied by $c_{bm} = 0.25$ | $-1.41$ per 10 mmHg |
| Slope implied by $c_{bm} = 0.45$ | $-2.54$ per 10 mmHg |
| $c_{bm}$ implied by $-14$ per 10 mmHg | about 2.5 |

Table: The interaction on the $c_{bm}$ scale (`docs/69` Section 3.2,
quoted. We reproduced the two slopes, $-1.408$ and $-2.535$, and the
value 2.485 on 2026-12-12. Regime T6)

The project's grid of 0.25 to 0.45 is an order of magnitude below the
published association and lies inside the CSP 563 interval. The published
association cannot be represented by the data-generating process, because
a correlation cannot exceed 1. At $\sigma_{BR} = 5$ the interval widens to
$-0.91$ to 0.77. The source's implication is that manuscripts which cite
the 14-point association as motivation should state that it was not
replicated and that the simulated effects are far smaller. No trial has
yet estimated $c_{bm}$ for blood pressure with useful precision.

The biomarker is not prognostic in this trial. Standing blood pressure
and screening CAPS correlated at $r = 0.02$ (95% CI $-0.09$ to 0.13) in
303 participants. Supine pressure gave 0.01 ($-0.10$ to 0.12). In the
placebo arm, standing pressure and the week-10 CAPS change correlated at
$-0.07$ ($-0.24$ to 0.10) in 132 participants. Correlations above about
0.13 in absolute value are excluded. The assumption $c_{bm,BL} = 0$ is
consistent with these data.

#### 3.5.4 The covariance of the CAPS total

The placebo arm has 152 participants with CAPS at weeks 0, 6, 10, 18 and
26. The empirical correlation matrix is the next table.

| | 0 | 6 | 10 | 18 | 26 |
|---|---|---|---|---|---|
| 0 | 1 | 0.63 | 0.60 | 0.55 | 0.46 |
| 6 | | 1 | 0.82 | 0.77 | 0.64 |
| 10 | | | 1 | 0.84 | 0.73 |
| 18 | | | | 1 | 0.81 |
| 26 | | | | | 1 |

Table: Empirical correlation of the CAPS total, placebo arm (`docs/69`
Section 4.1, quoted. Regime T6)

| Model (REML, week-factor mean) | $\Delta$AIC | Parameters |
|---|---|---|
| Unstructured | 0 | as above |
| Exponential decay plus nugget | 39 | $\nu = 0.10$, $\varphi = 0.975$ per week |
| Random intercept plus exponential | 50 | intercept share 0.40, $\varphi = 0.924$ |
| Exponential (AR(1)) | 52 | $\varphi = 0.959$ |
| Compound symmetry | 110 | intraclass correlation 0.68 |

Table: Covariance models for the CAPS total, placebo arm (`docs/69`
Section 4.1, quoted. The nugget model was added after the plan. Regime T6)

A nugget is visit-specific measurement error, variance that no other
visit shares. Compound symmetry fits worst. The nugget model implies
correlations of 0.88, 0.82, 0.74 and 0.55 at lags of 1, 4, 8 and 20 weeks.
The observed values are 0.82 to 0.84 at 4 weeks, 0.77 at 8 weeks and 0.64
at 20 weeks. Screening correlates less with later visits than follow-up
visits do with each other. Selection on screening CAPS and regression to
the mean are plausible explanations. The source did not test them.

The extended data-generating process has within-component correlation 0.7 and cross-component correlation 0.2. It implies a total-score correlation of 0.87 at 1 week, 0.67 at 4 weeks and about 0.57 from 8 weeks on (quoted, `docs/69` Section 4.2). It decays faster than the CAPS at short
lags and then flattens. Matching the observed correlations within the
structure would need $\rho$ of about 0.87 to 0.91 per week. The standard
deviation of change from baseline is 16.0 at every visit in the process.
In the placebo arm it was 17.0, 19.4, 22.1 and 24.4 at weeks 6, 10, 18 and
26.

#### 3.5.5 Consequence for the design comparison

The time part of the on-minus-off contrast variance is $a^\top A a$ with
$A = (1 - \nu)\varphi^{|w_t - w_s|} + \nu I$. Section 3.2.5 gave the
formula for $\nu = 0$. The next table gives it for three covariance
structures.

| Structure | Crossover | Hybrid paths | Alternating | Hybrid over crossover |
|---|---|---|---|---|
| Extended process, $\rho = 0.7$, no noise | 0.770 | 0.451 to 0.531 | 0.235 | 0.59 to 0.69 |
| `docs/39`, $\rho = 0.8$, 20% noise | 0.763 | 0.389 to 0.466 | 0.232 | 0.51 to 0.61 |
| CSP 563, $\varphi = 0.975$, 10% noise | 0.312 | 0.116 to 0.134 | 0.075 | 0.37 to 0.43 |

Table: Contrast noise by design and covariance structure (`docs/69`
Section 4.3, corrected. Reproduced 2026-12-12 with
`d09-check.R`. Regime T6 and closed form)

The source rows for the first two structures reproduce. The third row of
the source reads 0.311, 0.115 to 0.128, 0.074 and 0.37 to 0.41. We
reproduced the Hybrid time parts of the four paths with
$\varphi = 0.975$ and $\nu = 0.10$ as 0.134, 0.129, 0.116 and 0.121. The
ratios to the crossover value 0.312 are 0.431, 0.415, 0.372 and 0.389.
The range over all four paths is therefore 0.37 to 0.43. The source range
of 0.37 to 0.41 omits Hybrid path 1, whose ratio is 0.431. The same
range appears in `docs/68` Section 11, in the summary of `docs/69` and in
the stored `results.md`. The corrected range does not change the
conclusion. The Hybrid contrast noise is well under half of the
crossover's, a larger advantage than the 0.59 to 0.69 of the extended
process. Our values differ from the source in the third decimal place
(0.312 against 0.311, 0.134 against 0.128 at the upper end). Rounding of
the parameters $\varphi$ and $\nu$ is a plausible reason. We did not
check it.

Two limits apply. CSP 563 assessed the CAPS every 4 to 8 weeks, so
correlations at the one-week lags of the Hybrid design are extrapolated
from the fitted form. The calculation covers the noise of the contrast
only. It does not cover carryover or proportional moderation.

#### 3.5.6 Response components and dropout

The adjusted mean CAPS change in the placebo arm was $-9.7$, $-13.0$,
$-17.7$ and $-17.5$ at weeks 6, 10, 18 and 26. The extended process gives
$-5.3$, $-8.4$, $-9.7$ and $-9.8$ for the natural-course and expectancy
components under blinding (quoted, `docs/69` Section 5.1). A modified
Gompertz curve fitted to the placebo means, with displacement fixed at 5,
gave a maximum of 17.2 (SE 0.9) and a rate of 0.34 per week (SE 0.03).
The process has 9.8 and 0.35. The shape matches and the size is about 1.8
times larger. The split between natural history and placebo response is
not identifiable.

The prazosin-minus-placebo difference was $-1.1$, $+1.1$, $+4.4$ and
$+1.5$ points at the four visits, with 95% intervals that contain 0. The
process assumes a drug response of $-7.3$ to $-11.0$. There is no mean
drug response in this trial. The standard deviation of individual drug
effects, $\tau$, has upper 95% limits of 10.2, 8.3, 7.0 and 11.0 at the
four visits. A longitudinal test of arm-specific variances gave
$\chi^2 = 3.87$ with 4 degrees of freedom and $p = 0.42$. The bound
assumes individual drug effects are uncorrelated with the other
components.

#### 3.5.7 What the source recommends, and what it does not show

The source proposes three arms. The sensitivity arm has a component correlation of about 0.97 per week and 10 percent noise. The second arm treats dropout as missing completely at random. The calibrated arm scales the natural-course and expectancy maxima by 1.8. None has been simulated (quoted, `docs/69`
Section 9, inferred). CAPS worsening did not predict missing the next visit. The odds ratio was 0.96 per 10 points (95% CI 0.82 to 1.13). The process makes dropout depend on worsening.

The limits are those of the source. It is one trial, negative overall,
in chronic veterans. The calibration source enrolled active-duty soldiers.
Visits are 4 to 8 weeks apart. The plans were committed before fitting
and not registered. The nugget models, the parameter summaries and the
dropout analysis were added afterwards.

### 3.6 Software: the package gxn1

This section follows `docs/84` and `docs/94` and adds what we inspected
in the repository on 2026-12-12. Level 3.

#### 3.6.1 Why a new package

The project had several code paths that generate and analyze the same
kind of data. `docs/84` Section 1 lists seven items. They are the frozen reference of the published process, a data.table collection, the `pmsimstats` package and a tidyverse collection. The list continues with a base-R sandbox, a vendored engine for the main-effect paper and a general covariance builder. Three problems
followed. A choice of data-generating process was implemented several
times, and each copy needed its own parity test. The estimand was not an
object. The generalization of paper 01 existed only as scripts.

The plan of `docs/84` was one specification object for the seven choices
of paper 01, with the estimand, the design and the analysis as separate
objects. The four existing implementations differ by about 3% in speed. The model fit is over 99% of the time of a batched run (quoted,
source marked verified, `docs/84` Section 6.1). The package is named `gxn1`, for
generalized crossover and N-of-1. It is separate from the original
`pmsimstats` package of Hendrickson. The code lives in
`~/prj/sfw/20-gxn1/gxn1`. The remote is private.

#### 3.6.2 What it contains

The next table lists the exported functions by role. We took the names
from the file `NAMESPACE` on 2026-12-12 (inspected).

| Role | Functions |
|---|---|
| Data-generating process | `dgp_spec()`, `sigma_spec()`, `process_def()`, `spec_construct()`, `spec_arm()`, `spec_hendrickson()`, `spec_progression()`, `progression()` |
| Design | `design()`, `design_trial()`, `design_paper01()`, `design_parallel()`, `design_alternating()`, `design_clocks()` |
| Covariance and feasibility | `build()`, `build_general()`, `check_pd()`, `coupling_ceiling()`, `link_ceiling()` |
| Estimand and closed form | `estimand()`, `estimand_between()`, `closed_form()`, `n_for_power()`, `path_moments()`, `pooled_slope()` |
| Analysis | `analysis_model()`, `analysis_spec()`, `analysis_preset()`, `modify_analysis()`, `analysis()` |
| Simulation | `simulate()`, `simulate_multi()`, `simulate_grid()`, `sim_performance()`, `sim_trials_needed()` |
| Missing data | `missing_spec()`, `missing_preset()`, `missing_study()`, `ipw_weights()`, `dr_long()`, `missing_tipping()` |
| Diagnostics | `observed_correlation()`, `long_data()`, `draw_paths()` |

Table: Exported functions of `gxn1` by role. The table lists 44 of the 83 exports (inspected)

Four design decisions of `docs/84` Section 10 shape its use. Specifications
are data, so they can be printed, saved and compared. A non-positive-
definite covariance matrix is refused unless the caller sets
`stop_on_nonpd = FALSE`, and `R/build.R` contains no repair step. The plan
of `docs/84` mentions an explicit repair option, and we found none in the
code. Each cell of a grid is one unit of work with its seed set inside the cell. Results therefore do not depend on the number of workers on a given platform. Worker counts come from `parallelly::availableCores()` when that package
is installed, and from `detectCores() - 1` otherwise (`R/simulate.R`, lines
159 and 160). The simulation host limits each job by a cgroup, so
`detectCores()` overstates the cores a job may use.

#### 3.6.3 A short example

The call below reproduces the closed-form interaction power of Section
3.3 for the Hybrid design at $N = 70$ and $c_{bm} = 0.25$. The
specification is the compound-symmetry construct with the decaying rule.
We ran it on 2026-12-12 against the repository head `50a5c53`, using
`pkgload::load_all()` in a host R session. The script is
`analysis/scripts/whitepaper-checks/d09-gxn1-check.R`. It needs the
external `gxn1` repository at `~/prj/sfw/20-gxn1/gxn1` and does not run
from this repository alone.

```{.r}
spec <- spec_construct('CS', rule = 'graded', cbm = 0.25)
des <- design_paper01('Hybrid')
est <- estimand('interaction', target = 'on_drug', variant = 'E9')
closed_form(spec, des, est, n = 70, t_half = 1)
```

| Rule | Half-life | Expected slope | Power | Source value of `docs/76` |
|---|---|---|---|---|
| decaying | 0.1 | $-0.1302$ | 0.7206 | 0.721 |
| decaying | 1 | $-0.0982$ | 0.4735 | 0.473 |
| decaying | 2 | $-0.0717$ | 0.2778 | 0.278 |
| constant (step) | 1 | 0 | 0.050 | 0.050 |

Table: Closed-form output of `gxn1` against `docs/76` (reproduced
2026-12-12, Hybrid, compound symmetry, $N = 70$, $c_{bm} = 0.25$, no
MCSE. Regime T4)

The agreement is to the three decimal places of the source. It is a
structural parity check of the closed form and not a check of the
simulation machinery. The result is consistent with the statement of
`docs/84` Section 7.2 that `closed_form()` equals all 576 stored cells of
paper 01 to within 1e-10. We did not rerun that comparison.

#### 3.6.4 Status against the plan

`docs/84` Section 7.9 and `docs/94` give the state as of 2026-12-09. The
phases of the plan are as follows.

| Phase | State on 2026-12-09 | Evidence |
|---|---|---|
| 0, tag, benchmark, diagnosis | benchmark and diagnosis done. The tag of the code on which paper 01 relies and the license decision are open | quoted |
| 1, specification, design, builder | done | quoted (source: run) |
| 2, estimand and closed form | done | quoted (source: run) |
| 3, analysis and simulation runner | built. The old entry points are not wrapped, so the exit criterion is not met | quoted (source: inspected) |
| 4, migrate paper 02's driver | not started. Decided to follow paper 02's submission | quoted |
| 5, retire the old collections | not started | quoted |

Table: Phases of `docs/84` and their state (quoted)

The suite last ran on 2026-12-09 with 754 checks and no failure. Neither
`docs/84` nor `docs/94` reran it for their updates, and we did not rerun
it. The count is lower than the 1,040 reported on 2026-12-07. The likely
reason is that the Shiny app and its tests moved to a separate package,
`gxn1shiny`. That reason was not confirmed (quoted, `docs/84`).

The question of `docs/94` is whether `gxn1` can replace all of the legacy
code. Its answer is no, not yet. `gxn1` covers the generator, the design
layer, the closed forms, the ladder A0 to A4b, missing data and the
runner for the Hybrid-type designs of papers 01 and 02. It cannot yet
reproduce the prognostic-biomarker terms of paper 15, the
treatment-main-effect engine of papers 04 and 05, and the
selection-aware bootstrap interval of paper 02. The F-family and GEE
analyses are in the driver of paper 02 and not in its manuscript.
Latent-class models and the machinery papers cannot be replaced by a
simulator. Paper 16 is replaceable now. Paper 01 is largely migrated.

#### 3.6.5 The design layer and the `analyzed` field

The design layer of `docs/85` Section 11 stores two fields per visit
beyond the schedule. They are `phase`, a label such as open label or
blinded, and `analyzed`, whether the visit enters the estimand and the
estimator. We inspected `R/design.R` on 2026-12-12 and found both
arguments of `design()`. The default for `analyzed` is `TRUE` for every
visit. The constructor `design_trial()` sets washout visits to `FALSE`
unless `analyze_washout` is true.

We searched every other file of `R/` for the name `analyzed` and found no
match. No analysis, simulation or estimand function reads the flag.
`docs/85` Section 11.2 reports the same finding. A washout visit
therefore still enters the fit. The decision of Section 9.3 of `docs/85`
was that `analyzed` is a design field. That decision is not carried
through to the analysis. The open items of `docs/85` Section 11.5 are two. One is to make the analysis read the flag or to document it as metadata. The other is to add a test that a design with a washout flagged `FALSE` differs in fit from one with it `TRUE`.

#### 3.6.6 The F1 analysis in the package

The recommended analysis F1 needs the term `bmc:De` and a CR2 test.
`docs/84` Section 7.9 states that F1 is not a preset. `docs/94` lists the
bootstrap-calibrated F1A0B and F1 with `De` as not built. The repository
has changed since those notes. We inspected the head on 2026-12-12 and
found the following.

- `analysis_model()` has an `expectancy` argument with values `'none'`,
  `'always'` and `'auto'`. It adds the main effect `De` to the fixed
  effects. We found no code that adds the term `bm:De`.
- The presets of `analysis_preset()` are `published`, `car1`, `contrast`,
  `a0` to `a4`, `a0b` to `a4b`, `a5`, `a5s` and `a4c`. None is F1 or
  F1A0B.
- The argument `fixed` takes a formula. A user may be able to supply the
  F1 formula by hand. We did not test it.
- The preset named `a5` in `gxn1` is the analysis A4 with the baseline
  row. In `NOTATION.md` the label A5 is the analysis A4 plus the
  expectancy terms. This is a label collision and we list it in Section 7.

The package has also grown. The head has 20 files in `R/` with 4,625
lines, 83 exports and 41 tracked test files in `inst/tinytest/`. A forty-second file,
`test-archive-readiness.R`, is untracked, as is a `docker-build.log`.
The counts in `docs/84`
for 2026-12-09 were 17 files, 3,399 lines, 70 exports and 31 test files.
The log shows 11 commits after commit 0198ed0, including the
missing-data extensions. The `DESCRIPTION` still says that estimands and
simulation are not yet implemented, and its date is 2026-12-06. Its
license field now reads GPL-3, where `docs/84` said it was provisional.
We do not know whether the license question of `docs/84` Section 7.1 was
resolved.

### 3.7 The simulation-host workflow

Long runs go to the simulation host with `simrun`. The workflow is
documented in `analysis/scripts/quick-sim/carryover-closed-form/RERUN-anchored.md`,
Section 4.2. We summarize four points and refer the reader to that file
for the commands.

- A job runs the committed tree and not the working tree. `simrun submit`
  refuses while tracked files have uncommitted changes.
- The command runs as an argument vector, so it cannot contain
  redirections or `&&`. The job sets `SIM_CORES` to its core share.
- Results are collected by `simrun fetch` and copied into the project by
  `simrun apply`, which refuses to overwrite a differing file.
- The default host gives each job 8 cores and 24 GB, enforced by a
  cgroup. Size worker pools with `parallelly::availableCores()`. Jobs run
  one at a time per host, and a second host has its own job numbers.
  Results from the container and from a local session are not draw-for-draw identical. Arms that must be paired trial by trial must therefore run on the same platform (`CLAUDE.md`, 'Simulation server').

We note one difference. `RERUN-anchored.md` dated 2026-10-08 names the host
`mercury` and gives the earlier defaults of 3 cores and 12 GB. The project
notes now give 8 cores and 24 GB for the default host. We inspected both
statements and did not reconcile them.

## 4. Limitations where they apply

The limits below repeat those of the sources. We placed each next to the
claim it qualifies in Section 3. This section collects them.

1. **The tutorials are conditional on simulated worlds.** Every number in
   Sections 3.1 to 3.4 comes from a world whose rules the authors wrote.
   A real trial can violate them in ways that no simulation anticipated
   (`docs/67` Section 12).
2. **The design tables mix regimes, and the toy ladder is one case.** Grid 1 and grid 2 of Section
   3.2.7 are stored runs whose carryover form the source does not state.
   Closed forms assume a mean-shift interaction, $N = 70$ and equal
   spacing. The ranking of the Hybrid and the crossover reverses between
   compound symmetry and AR(1). One empirical estimate exists, from CSP
   563, and it extrapolates to one-week lags (Section 3.5.5).
3. **The F1 evidence predates the policy and the remediation.** The stress
   test of `docs/56` used 0.5 week, recursive carryover and fixed
   allocation. It stressed prognostic couplings of 0.3 only, one pathway at
   a time, and no cell combined a prognostic pathway with a wrong
   half-life. F1 is approximately and not exactly unbiased under a
   constant prognostic pathway. The residual factor ranges from $-0.02$ to
   0.17 of the prognostic slope, depending on the working covariance.
4. **The data-chosen half-life is provisional.** Two evaluations differ in
   the fixed half-life, the power measure and the cells. They give a gain
   in some cells and none in others (Section 3.4.6).
5. **The real-trial chapter rests on one negative trial.** CSP 563 enrolled
   chronic veterans. The calibration source enrolled active-duty soldiers.
   CAPS was a secondary outcome. Visits were 4 to 8 weeks apart. The plans
   were committed before fitting and not registered.
6. **The software status is dated.** The suite count of 754 is for
   2026-12-09. The repository has changed since. We inspected it and did not
   run its suite.

## 5. Mathematical annex

The derivations are in the sibling documents. We list here the pointers
and the three short results that this document uses and that CM does not
state in this form.

### 5.1 Where the mathematics lives

| Result used | Where |
|---|---|
| Sandwich variance, CR2, Satterthwaite degrees of freedom | D6, Section 3.6 and Annex A.1 |
| Leak of a prognostic slope into the interaction | D6, Section 3.5 and Annex A.3 |
| Closed-form power of the post-baseline contrast | D4, Section 3.4 |
| Gradual-onset rule and the two closed forms | D4, Section 3.6 |
| Time part of the contrast variance, switches, spacing | D5, Section 3.4 and Annex 5.1 |
| Hybrid against crossover | D5, Section 3.10 |

Table: Pointers to the derivations

### 5.2 Three short results

**The conditional mean of a jointly normal pair.** For $(X, Y)$ jointly
normal, $\mathrm{E}(Y \mid X = x) = \mu_Y + \gamma(x - \mu_X)$ with
$\gamma = \mathrm{Cov}(X, Y)/\mathrm{Var}(X)$. Define the residual
$e = Y - \mu_Y - \gamma(X - \mu_X)$. Then $\mathrm{Cov}(e, X) = 0$. Joint
normality makes $e$ independent of $X$, so $\mathrm{E}(e \mid X) = 0$. This
is the step of Section 3.3.1. It uses $\mathrm{Var}(b) = 1$ and
$\mathrm{Cov}(b, BR_t) = c_{bm}g_t\sigma_{BR}$.

**The pooled slope.** Within path $q$, let
$\mathrm{E}(\Delta \mid B, q) = \mu_q + \beta_q(B - \mu_{bm})$. The
biomarker has the same distribution on every path under randomization.
By the law of total covariance, $\mathrm{Cov}(\Delta, B) = \sum_q
\varpi_q \beta_q \sigma_{bm}^2$, where $\varpi_q = n_q/N$. The differences
among the path means $\mu_q$ add no covariance, because
$\mathrm{E}(B \mid q) = \mu_{bm}$. The pooled slope converges to
$\sum_q \varpi_q\beta_q$. With $n_q = 18, 18, 17, 17$ and the path slopes
of scenario III, it is $-0.0982$ (quoted, `docs/76` Section 8).

**The sample-size factor.** The test statistic is approximately normal
with mean $|\bar\beta|\,\sigma_{bm}\sqrt{N-3}/\sigma_{\text{res}}$. Since
$\bar\beta$ is proportional to $\mathcal G$, holding power fixed requires
$N - 3$ proportional to $\sigma_{\text{res}}^2/\mathcal G^2$. The residual
standard deviation changes little with $\mathcal G$. The factor
$1/\mathcal G^2$ is therefore approximate (derived, `docs/76` Section 9).

### 5.3 Evidence regimes

The simulated numbers in this document come from seven regimes. The regime
decides how far a number carries to the refined process. Each table
carries its regime.

| Regime | Source of the numbers | Carryover | Allocation | Assumed half-life |
|---|---|---|---|---|
| T1, toy laboratory | `docs/67`, script `tutorial-g9/01-toy-ladder.R` | anchored by construction, true half-life 1 week | 10 per path, $N = 40$ | grid 0.25, 0.5, 1, 2 weeks |
| T2, paper 02 | `docs/67` Sections 6 to 9, paper 02 as rendered 2026-10-29 | not stated in `docs/67` | not stated | selected by AIC |
| T3, paper 01 and 02 grids | `docs/68` Section 9.1, simrun jobs 40 and 27 | not stated in `docs/68` | fixed paths | 0 to 1 week |
| T4, closed form | `docs/76`, `docs/68` Section 6 | anchored | 18, 18, 17, 17 | not applicable |
| T5, stored stress test | `docs/56` as run 2026-10-07 | recursive | fixed, 18, 18, 17, 17 | 0.5 week |
| T6, CSP 563 | `docs/69`, private compendium | none, no one stopped drug | parallel arms | not applicable |
| T7, `docs/57` Section 8 | `docs/57` Section 8.1 | anchored | randomized | fixed 2 weeks in the quoted cell, refined process, fresh seeds |

Table: Evidence regimes used in this document. T7 is listed here for the F1A0B evidence of Section 3.4.6

The identifiers T1 to T7 are local to D9. They collide with the identifiers
T1 to T5 of D7. In particular, T5 here is the stored stress test, which is
T1 in D7 and in the master register of D10 Section 3.4. T5 in D7 and D10 is
the rerun at 0.2 week. The map to the master identifiers of D10 is as
follows. T1 here is TOY. T2 is G9B. T3 is G9A for grid 1 and G9B for
grid 2. T4 is the closed-form row CF, which we infer because D10 lists no
D9 T4. T5 is T1. T6 is CSP. T7 is X57. The stored-run values of Section 3.4
are therefore master regime T1.

Closed-form values carry no MCSE and no replicate count. We infer that
T2, T3 and T5 predate the parameter-set remediation, because their
dates precede it. The sources do not say so. The compounding form of
carryover is the published defect of D2. T5 used it. The driver now
defaults to anchored carryover and randomized allocation. The rerun at 0.2
week is recorded in `docs/96` Section 8 as zeus jobs 83 and 84 and mercury
job 60. D7 Section 3.7, D8 Section 3.9 and D1 report its output. We did not
read the output files. The regime T7 of `docs/57` Section 8 uses anchored
carryover, randomized allocation, fresh seeds and the refined process.
Decision 5 of `docs/96` asks which stress-test numbers the program carries
forward. We do not settle it. We report the T5 values as values of that
regime.

### 5.4 The label map

Three label families meet in the sources. The tutorials of `docs/67` and
`docs/68` use the G codes of paper 02 as it was before 2026-11-11. The
manuscripts and `NOTATION.md` now use the ladder A0 to A6, with A0b to
A4b for fits that include the baseline row. The stress test of `docs/56`
uses S, ES, DS, F1 and R. This section maps them. We cite `NOTATION.md`
(Part 'Analysis specifications for carryover') for the ladder and
`docs/96` Section 7 for the decision on the recommended analysis. The
master label map of the series is in D10 Section 3.2. D6 holds no map of its own.

| Old label | Specification | Final label | Note |
|---|---|---|---|
| OLS, toy step A (`docs/67`) | every visit independent, binary drug state | none | teaching step only |
| toy step B | random intercept, binary indicator, `lme4`, no expectancy term | none | a toy model, not the stored E0 |
| E0, stored in paper 02 | random intercept, binary indicator, `lme4`, expectancy term | E0 (stored) | not A0, see below |
| G1 | random intercept, `corCAR1` residuals, binary indicator, model-based | `A1` | stored code E1 |
| G6 | G1 with CR2 and Satterthwaite | `A2` | stored code E1cr2 |
| G3 | G1 with $D_{bc}$ at an assumed half-life | G3 | off the ladder, stored E2 |
| G8 | G3 with CR2 | `A3` | stored code E2cr2 |
| G4 | G3 with half-life by ML AIC, interaction in the model | G4 | off the ladder, stored E7 |
| G9 | G4 with CR2 | G9 | off the ladder, stored E7cr2 |
| G10 | half-life by AIC on the null model, CR2 | A4 | stored `E7null_cr2` |
| G5 | on-minus-off contrast regressed on the biomarker | E9 (stored) | post-baseline contrast |
| E9b | E9 with baseline as a further off-drug visit | E9b (stored) | baseline-row contrast |
| F1 | S plus `De` and `bmc:De` | F1 | recommended, fixed 0.2-week half-life |
| F1A | F1 with half-life by AIC, interaction in the model | F1A | not recommended |
| F1A0 | half-life by AIC without the interaction | F1A0 | equals A5 in `NOTATION.md` |
| F1A0B | F1A0 calibrated by a parametric bootstrap | F1A0B | provisional |
| S | `Sx ~ bmc + t + Dbc + bmc:Dbc`, CR2 | S | stress-test label |
| ES | S plus a biomarker term at baseline | ES | stress-test label |
| DS | S with half-life by AIC | DS | stress-test label |
| R | compound symmetry, binary indicator, model-based | R | stress-test label |

Table: Map from the labels of the sources to the final labels

The first three steps of the ladder carry the display labels `A1`, `A2`
and `A3` in papers 02 and 15 and in `NOTATION.md`. The notation lint
reserves those three names for those files. We therefore print them in
code spans and invent no other label. The toy trial of Section 3.1 uses
its own steps, lettered A to G. They are teaching steps and not ladder
labels. Five points qualify the map.

1. The stored E0 of paper 02 adds the expectancy term and has no
   baseline row. `NOTATION.md` says it must not be called A0 until
   paper 02 reads a refit of the published analysis, called `E0p`. We
   therefore keep 'E0 (stored)'. Toy step B of `docs/67` has no
   expectancy term and is a different model. We call it 'random intercept' in the toy table.
2. G9 is off the ladder and keeps its code. G10 is A4. The tutorial of
   `docs/67` recommended G9. That recommendation is superseded. The
   settled decision of 2026-12-11 is that F1 at a fixed half-life of 0.2
   week is recommended and that F1A0B is provisional. Paper 02
   recommends A4b, which is A4 with the baseline row. G10 maps to A4.
3. The stress-test labels G1 and G2 of `docs/56` name F1 with a residual
   variance that depends on the phase. They collide with the G1 of paper
   02. We write 'stress-test G1' for them. They are equivalent to F1 in
   the standard cells (Section 3.4).
4. Main-effect analyses carry the prefix M-. No table in this document
   reports a main-effect analysis. The prefix therefore never appears
   in a table here. D8 holds the main-effect models.
5. The D6 ladder note says A5 meant A4 with the baseline row until
   2026-12-11. We write A4b for that analysis.

Tables that carry a label from the first column are marked 'predates the
label change' in their captions. The marking means the numbers were
computed and written under the old label. We did not recompute them.

## 6. Reproduce

The table lists, for each table of Section 3, the script, the output and
the run identifier. A dash means the source gives none.

| Table | Script | Output | Run identifier |
|---|---|---|---|
| Toy ladder | `analysis/scripts/tutorial-g9/01-toy-ladder.R` | `analysis/data/tutorial-g9/toy-ladder-summary.csv`, `toy-ladder-reps.rds` | none. Seeds in the script |
| Design grid 1, G9 size and power | `analysis/scripts/tutorial-design/01-co-vs-hybrid-heatmaps.R` reads stored summaries | tables in `analysis/data/tutorial-design/` | simrun job 40, paper 01 |
| Design grid 2, ladder size and power | same script | same directory | simrun job 27, paper 02 |
| Time part, Section 3.2.5 | code in Section 3.2.5 | none | reproduced 2026-12-12, `d09-check.R` |
| Band width, $\mathcal G$, closed-form power | `analysis/scripts/quick-sim/hybrid-design-primer/03-band-width-tutorial.R` | `analysis/data/quick-sim/hybrid-design-primer/band-width/`, `mc-e9-reps5000.csv` | seeds 7601 to 7604 |
| F1 worked example 1 | `analysis/scripts/recommended-analysis/56-example-trial.R`, `56-load-driver.R` | `analysis/data/recommended-analysis/` | seeds 20261009 and 20261010 |
| F1 stored size and power | `analysis/scripts/recommended-analysis/56-stress-summary.R` | `analysis/data/quick-sim/carryover-closed-form/strawman-stress/` | stress test as run 2026-10-07 |
| F1A0B power, `docs/57` | `analysis/scripts/data-chosen-half-life/` | `decision-power-f1-nosym-ext3-anchored.csv` | stress-test extension, 2026-10-10 |
| F1A0B power, `docs/64` | `analysis/scripts/carryover-sensitivity/05-f1a0b-evaluation.R` | `analysis/data/carryover-sensitivity/f1a0b-evaluation/` | 500 replicates per cell |
| CSP 563 tables | scripts `01` to `04` in the private compendium `~/prj/alz/14-murray-nejm/murraynejm/analysis/report/archive/04-sbp-caps-replication/` | `results.md`, `results-components.md` | two analysis plans committed before fitting |
| Contrast noise, CSP 563 row | `analysis/scripts/whitepaper-checks/d09-check.R` | console output | reproduced 2026-12-12 |
| `gxn1` closed form | `analysis/scripts/whitepaper-checks/d09-gxn1-check.R`, needs the external `gxn1` repository | console output | head `50a5c53` |

Table: Scripts, outputs and run identifiers

The scripts of 2026-12-12 are in `analysis/scripts/whitepaper-checks/`,
where the README maps each script to its document. The script `d09-check.R` computes the time parts of Sections 3.2.5 and
3.5.5, $\mathcal G$ by path and half-life, and the CSP 563 translations.
The script `d09-check2.R` computes the normal-approximation power.
The script `d09-gxn1-check.R` calls `closed_form()`.

## 7. Open items

1. **The Hybrid-to-crossover noise ratio of CSP 563.** `docs/68` Section 11
   and `docs/69` give 0.37 to 0.41. The stored `results.md` gives the same
   range with a Hybrid time part of 0.115 to 0.128. We reproduced 0.372 to
   0.431 for the four paths, from time parts of 0.116 to 0.134 and a
   crossover value of 0.312. The sources omit Hybrid path 1. We report
   0.37 to 0.43 in Section 3.5.5. The three source files need the same
   correction. Our values differ from the sources in the third decimal
   place, and we did not find the reason.
2. **F1A0B power.** `docs/57` reports 0.500 against 0.352 at a true
   half-life of 2 weeks and $c_{bm} = 0.45$. `docs/64` reports no gain in
   the Hybrid cells at a true half-life of 0.5 week and a gain of 0.076 at
   2 weeks. `CLAUDE.md` says `docs/64` found no power advantage. The two
   evaluations use different fixed half-lives and cells. We claim neither a
   general gain nor its absence.
3. **The half-life of F1.** The stress test of `docs/56` used 0.5 week. The
   policy is 0.2 week. The tutorial grid is {0.25, 0.5, 1, 2} and the
   stress-test grid is {0, 0.25, 0.5, 1, 2}. The policy grid for new runs
   is {0, 0.2, 0.5, 1, 2}. The rerun at 0.2 week was submitted on
   2026-12-11 and is recorded in `docs/96` Section 8 (quoted). D7 Section
   3.7, D8 Section 3.9 and D1 report its results. The only numbers of D9
   that come from it are the F1 power losses of Section 3.4.5, which we
   quoted from D7.
4. **The gradual-onset rule and the closed form.** The decaying rule gives
   a closed-form power of 0.721 at no carryover and 0.278 at two weeks.
   The correlation encoding of `docs/92` gives 0.427 and 0.110. Decisions 4
   and 10 of `docs/96` are open. We report both. Section 3.3 states its
   rule at every number.
5. **Which stress-test numbers are carried forward.** Decision 5 of `docs/96` is open.
   Section 3.4 reports the T5 numbers as values of that regime.
6. **Decision 7.** The null rate of G10 differs between paper 01 and paper
   15 (`docs/96`, `docs/75`). No G10 rate appears in this document. We did
   not use it.
7. **The recommended analysis of paper 02.** `docs/67` recommended G9.
   Paper 02 recommends A4b according to `docs/95`, `docs/97` and `docs/98`.
   `docs/97` calls A4b 'the analysis paper 02 recommends'. A4b is A4 with
   the baseline row. G10 is A4 under the label map of Section 5.4. D9
   earlier attributed A4 to the `gxn1` documentation. We did not recheck
   that attribution. Decision 1 of `docs/96` selects F1 at 0.2 week for the program, with
   F1A0B provisional. Papers that use G9, G10 or A4b receive the label map.
   We list the three because a reader will meet all of them.
8. **The status of `gxn1`.** The counts of `docs/84` are 17 files, 3,399 lines, 70 exports, 31 test files and 754 checks. The repository we inspected has 20 files, 4,625 lines, 83 exports, 41 tracked test files and 42 on disk. We do
   not know the current check count. The `DESCRIPTION` says estimands and
   simulation are not implemented. The license field reads GPL-3, where
   `docs/84` called it provisional.
9. **A label collision.** The preset `a5` of `gxn1` is A4 with the baseline
   row. `NOTATION.md` defines A5 as A4 plus the expectancy terms. The
   label A4b is the settled name for the baseline-row analysis.
10. **The `analyzed` field.** It is stored and never read. The decision to
    make the analysis read it, or to document it as metadata, is open
    (`docs/85` Section 11.5).
11. **The host defaults.** `RERUN-anchored.md` gives 3 cores and 12 GB.
    `CLAUDE.md` gives 8 cores and 24 GB. We did not reconcile them.
12. **The evidence regimes T2 and T3.** The sources do not state the
    carryover form or allocation. We infer that they predate the
    remediation. We did not confirm it.

## 8. Closing points

1. The tutorials supply the reasoning for each component of the analysis.
   The ladder is a sequence of responses to evidence. Clustering needs a
   random intercept. Fading correlation needs AR(1) in calendar weeks. An
   approximate working covariance needs CR2. Carryover needs an
   exposure-weighted indicator. A possibly prognostic biomarker needs the
   expectancy terms, which define F1.
2. For the interaction in a Hybrid trial, use F1 with the half-life fixed
   at 0.2 week. Report it over a half-life grid, with S and ES as
   sensitivity analyses. Plan the sample size for F1 and not for S. The
   data-chosen half-life is provisional, and the two evaluations of its
   power do not agree.
3. The Hybrid design and the one-cycle crossover each have higher power
   under some conditions. The Hybrid is more powerful when correlation fades with time and the
   half-life is a few days. The advantage fell to +0.031 with SE 0.022 at a
   one-week half-life in the sources. The open-label start is the reason
   the trial can recruit.
4. The interaction is a difference in band width. Its expected slope is
   $-0.130\,\mathcal G$ points per mmHg at $c_{bm} = 0.25$ under the
   decaying rule. The rule decides $\mathcal G$, and the choice of rule is
   open.
5. The sources report no analysis of real aggregated N-of-1 data. CSP 563
   did not replicate the published blood-pressure association. It cannot
   test the effect sizes of the simulations. It supports a baseline
   correlation of zero and a slower decay of correlation than the extended
   process assumes. The Hybrid-to-crossover noise ratio is 0.37 to 0.43 on
   its covariance.
6. The package `gxn1` reproduces the closed forms of the program. It does
   not yet provide F1 or F1A0B, and its `analyzed` field is stored and not
   read. Long runs go to the simulation host by `simrun`.

## Appendix. Number trace

Each row names the table of this document, its source file, the script,
the output file, the run identifier and the evidence regime. 'Quoted'
means we copied the source number. 'Reproduced' means we recomputed it.

| Table of D9 | Source file | Script | Output file | Run id | Regime and evidence |
|---|---|---|---|---|---|
| 1.4 regimes | `docs/56`, `67`, `68`, `69`, `76` | none | none | none | classification, inferred |
| 1.5 label map | `NOTATION.md`, `docs/96` Section 7 | none | none | none | inspected |
| 3.1 paths | `docs/67` Table 1 from `docs/40` | none | none | none | quoted |
| 3.1 toy ladder | `docs/67` Table 2 | `tutorial-g9/01-toy-ladder.R` | `toy-ladder-summary.csv` | none | T1, quoted and file inspected, predates the label change |
| 3.1 $D_{bc}$, path 3 | `docs/67` Table 3 | none | none | none | reproduced |
| 3.1 ladder | `docs/67` Section 10, `docs/56` | none | none | none | quoted |
| 3.2 time part | `docs/68` Section 6.2 | code in Section 3.2.5 | none | none | reproduced three of four rows |
| 3.2 grid 1 size | `docs/68` Table 7 | `tutorial-design/01-co-vs-hybrid-heatmaps.R` | `tutorial-design/` | job 40 | T3, quoted, predates the label change |
| 3.2 grid 2 size | `docs/68` Table 8 | same | same | job 27 | T3, quoted, predates the label change |
| 3.2 grid 1 power | `docs/68` Table 9 | same | same | job 40 | T3, quoted, predates the label change |
| 3.2 grid 2 power | `docs/68` Table 10 | same | same | job 27 | T3, quoted, predates the label change |
| 3.3 path 1 band | `docs/76` Table 3 | `03-band-width-tutorial.R` | `band-width/` | seeds 7601 to 7604 | T4, quoted |
| 3.3 per-path $\mathcal G$ | `docs/76` Tables 4 and 5 | same | same | same | T4, reproduced |
| 3.3 variance | `docs/76` Table 6 | same | same | same | T4, quoted, two correlations reproduced |
| 3.3 closed form against simulation | `docs/76` Table 7 | same | `mc-e9-reps5000.csv` | same | T4, quoted, normal power reproduced |
| 3.4 one trial | `docs/56` Table 6 | `56-example-trial.R` | `analysis/data/recommended-analysis/` | seed 20261009 | T5, quoted, predates the label change |
| 3.4 large trial | `docs/56` Table 7 | same | same | seed 20261010 | T5, quoted, predates the label change |
| 3.4 size | `docs/56` Table 8, selection | `56-stress-summary.R` | `strawman-stress/summary-full*.csv` | run 2026-10-07 | T5, quoted, predates the label change |
| 3.4 power | `docs/56` Table 9, selection | same | `decision-power-ds-nosym-all14.csv` | same | T5, quoted, predates the label change |
| 3.4 F1A0B power | `docs/57` Section 8.3, `docs/64` Results | `05-f1a0b-evaluation.R` | as in Section 6 | none | quoted, not reconciled |
| 3.5 interaction | `docs/69` Section 3.1 | compendium scripts `01` to `04` | `results.md` | none | T6, quoted |
| 3.5 $c_{bm}$ scale | `docs/69` Section 3.2 | `d09-check.R` | console | none | T6, reproduced |
| 3.5 correlation and models | `docs/69` Section 4.1 | compendium | `results.md` | none | T6, quoted |
| 3.5 contrast noise | `docs/69` Section 4.3 | `d09-check.R` | console | none | reproduced, replaces the third source row |
| 3.5 components, dropout | `docs/69` Sections 5 and 6 | compendium | `results-components.md` | none | T6, quoted |
| 3.6 exports | `NAMESPACE` of `gxn1` | none | none | head `50a5c53` | inspected |
| 3.6 closed form | `docs/76` Table 5 | `d09-gxn1-check.R` | console | head `50a5c53` | T4, reproduced |
| 3.6 phases, suite | `docs/84` Section 7.9, `docs/94` | none | none | none | quoted, not rerun |
| 3.6 `analyzed` | `docs/85` Section 11, `R/design.R` | grep | none | head `50a5c53` | inspected |
| 3.7 host | `RERUN-anchored.md` Section 4.2, `CLAUDE.md` | none | none | none | inspected |

Table: Number trace

