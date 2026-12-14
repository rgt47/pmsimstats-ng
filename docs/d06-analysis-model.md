# D6. The analysis model
*2026-12-12 06:55 PST*

Author: pmsimstats team

Status: revised draft. It has passed a referee pass, a correction pass and a
cross-document audit. Written from `docs/41`, `docs/42`, `docs/45`, `docs/48`, `docs/49`, `docs/56`, `docs/77`, `docs/86`,
`docs/87`, `docs/26` and `docs/31` as read on 2026-12-12. For the half-life comparison of
Section 3.9 we also read `docs/64` and Sections 7.2 and 8 of `docs/57`. Decisions 4, 5,
7 and 10 of `docs/96` remain open here. Mathematical results that the mathematics
compendium (CM) already holds are cited to CM and are not repeated.

## 1. Purpose, prerequisites and evidence regime

### 1.1 Purpose

This document describes how we analyze the biomarker-by-drug interaction in a
Hybrid N-of-1 trial. It covers five choices. The first three are the exposure
coding, the time adjustment and the treatment of the baseline measurement. The
last two are the working covariance with its small-sample inference and the
handling of a biomarker that is prognostic as well as predictive. It then
states the analysis we recommend, which we call F1, and the status of that
recommendation. Earlier recommendations are collected in one table of
superseded analyses with the reason each was rejected.

The document also reports two bodies of evidence that bear on the choice
of analysis but have not been reconciled. The first is the comparison of
F1 with data-chosen half-life versions of F1. The second is the baseline
row in the ladder of paper 02. We report both as found and do not settle
either.

### 1.2 Prerequisites

The reader needs the design conventions of D1 and the refined process of
D3. The reader needs only the idea that each response is a sum
$Y_{it} = \mathrm{BL}_i - (TV_{it} + PB_{it} + BR_{it})$ of a baseline
level and three response components. The Hybrid design has eight visits
at weeks 4, 8, 9, 10, 11, 12, 16 and 20 after a baseline at week 0. Every
open-label visit is on drug. All blinded visits carry the same expectancy.
D5 describes the design and D2 describes the published process.

CM is the fixed mathematical reference. We cite it by section title. The
baseline propositions, the exact split of the baseline-row cost, the
leak formulas, the RM-ANOVA derivation, the sign symmetry and the
partitioning results are in CM. This document keeps what CM lacks. That
is the comparison of Kenward-Roger and CR2 inference, the CR2 recipe,
the definition of F1 with the 0.2-week policy, and the argument for
each term of F1.

### 1.3 Evidence labels

We use these labels. 'Inspected' means we read the cited document or code, including the stored output it reports, and did not rerun it. We apply no 'verified' label, because we ran none of the simulations. 'Reproduced 2026-12-12' means we recomputed a closed-form value for this document in R. The script is `analysis/scripts/whitepaper-checks/d06-checks.R`, and Section 6 lists what it checked. 'Derived' means the result follows algebraically from the cited equations. 'Inferred' means the explanation is consistent with the evidence but was not tested. 'Quoted' means a document we read gives a value from a source that we did not check. 'Argued' means the cited source states a reasoned position that no computation checked. 'Unverified' means we could not check it.

The master definitions are those of D10 Section 1.1. The D6 labels map to them as follows.

- D6 'inspected' covers two D10 labels. For stored simulation output it equals D10 'verified', because the source ran the computation and stored the output. For code, files and documents it equals D10 'inspected'.
- D6 'reproduced', 'derived', 'inferred' and 'unverified' equal the D10 labels of the same names.
- D6 'quoted' has the sense of D3 and D9. D1 uses 'quoted' for a value from a document that we did not open. D10 has no 'quoted' label. We read a D6 'quoted' value as D10 'inspected' for the document and D10 'unverified' for the value.
- D6 'argued' has the sense of D1, D3 and D8. D10 has no 'argued' label. We read it as D10 'inferred'.

Monte Carlo standard error (MCSE) is $\sqrt{\hat\pi(1-\hat\pi)/n}$ for a
rate $\hat\pi$ over $n$ replicates. At $\hat\pi = 0.05$ it is 0.0097 for
$n = 500$ and 0.0069 for $n = 1{,}000$. At $\hat\pi = 0.5$ and
$n = 500$ it is 0.022. We reproduced these three values. We state the
replicate count beside every rate. Where a source gives no MCSE, we give
the binomial value and say so.

### 1.4 Evidence regimes

The simulation evidence in this document comes from six regimes. The
regime decides how far a number can be carried into a statement about the
refined process. We stamp every table with its regime.

| Regime | Carryover | Allocation | Assumed half-life | Where used |
|---|---|---|---|---|
| R1, stored covariance study | recursive | fixed | binary $D_{it}$ in the main pass, 0.5, 1 and 2 weeks in the exposure pass | docs/45 Sections 4 to 9 |
| R2, anchored rerun | anchored | fixed | as R1 | docs/42, docs/45 rerun section |
| R3, stored stress test | recursive | fixed | 0.5 week | docs/46 and docs/47 as run 2026-10-07, docs/48, docs/49, docs/56 |
| R4, refined-process rerun | anchored | randomized per docs/57 | 0.5 week and 0.2 week | docs/47 rerun section (jobs 15, 21, 22, D10 T2) and docs/57 Section 8 (job 14, D10 X57) |
| R5, paper 02 ladder | not stated in the source | not stated in the source | selected by AIC in A4 | docs/77, docs/86, docs/87 Sections 2 and 3.1 to 3.8 |
| R6, gxn1 runs | graded construct of gxn1 | Hybrid, own constants | 0.5 week | docs/87 Sections 3.10 to 3.12 |

Table: Evidence regimes used in this document

The ids R1 to R6 are local to D6. They are not the master ids of D10 Section 3.4, and D5, D8 and D9 use other ids for other runs. The map to D10 is as follows. R1 is C1, C2 and C4. R2 is C3. R3 is T1. R4 covers two runs that D10 keeps apart. They are T2 (jobs 15, 21 and 22) and X57 (job 14). R5 is A5F and R6 is GX. The run of docs/64 has no R id in D6, and D10 calls it X64. Wherever R4 is cited below, we add T2 or X57 to say which run applies.

Closed-form and derived results carry no regime. We infer that R1 to R3
predate the parameter-set remediation of D10. The sources do not say so.
Decision 5 of docs/96 asks which stress-test numbers survive after
remediation. We do not settle it. For D6 only, we report the stored
0.5-week values as labeled regime values and not as a choice among
them. Section 7 gives both sides.

Decision 4 of `docs/96` is open. It asks whether the interaction acts at full strength from the first on-drug visit (Rule 1) or in proportion to the drug response (Rule 2), as D1 Section 3.9.2 states. The stress-test regimes R3 and R4 use the graded coupling of configuration C, which is Rule 1 (inferred from the definition in CLAUDE.md). We did not trace which onset rule the other regimes use. The generator values in this document therefore hold under the rule of their regime. We report none of them under Rule 2, and we do not say which rule the refined process should use.

The regimes differ in a second respect. R4 states randomized allocation, while
CLAUDE.md and docs/96 say the refined process keeps the fixed allocation of
Hendrickson et al. We list this as an open item.

For the 0.2-week policy, the
stress-test rerun at 0.2 week (rerun 0b of docs/96 Section 8, regime T5 in
D10) has reported. D7 Section 3.7 and D8 Section 3.9 give the results, and D1
uses them. It ran as zeus jobs 83 and 84 and mercury job 60 on the trials of
the anchored rerun. It uses the driver grid of 0, 0.25, 0.5, 1 and 2 weeks for
the analyses that select the half-life, so it is not a run at the policy grid.
We did not read the rerun files for D6. The T5 values in this document are
quoted from D7 Section 3.7, which reproduced them from the stored replicates.

### 1.5 Analysis labels

The sources use four label families. One table maps them. The authoritative
map is D10 Section 3.2, and D6 follows it.

| Label | Specification | Source |
|---|---|---|
| S | `Sx ~ bmc + t + Dbc + bmc:Dbc`, random intercept, `corCAR1`, CR2, baseline row | docs/46, docs/56 |
| ES | S plus `bmc:bl0` | docs/48 |
| F1 | S plus `De + bmc:De` | docs/49, docs/56 |
| F2 | S plus `bmc:t` | docs/48 |
| C1, C2 | S with residual variance by phase, CR2 and model-based | docs/48 |
| G1, G2 | F1 with residual variance by phase, CR2 and model-based. Stress-test labels only | docs/48 |
| F1A | F1 with the half-life chosen by AIC with the interaction in the model | docs/56 |
| F1A0, F1A0B | AIC without the interaction, and its bootstrap-calibrated test | docs/57 |
| A, EA | unstructured covariance with Kenward-Roger, without and with `bmc:bl0` | docs/48 |
| DS, DA | S and A with the half-life chosen by AIC | docs/48 |
| R | published type, compound symmetry, binary $D_{it}$, model-based | docs/56 |
| `cs-Satt`, `us-KR`, `BL+us-KR`, `RI+CAR1-CR2` | working covariance and inference of the covariance study. The prefix BL+ marks baseline as a covariate | docs/45 |
| A0b to A4b | the rungs of paper 02 with the baseline row. A4b is A4 with the row | NOTATION.md, docs/86 |
| A5 | A4 plus $\eta_t$ and $B^c_i\eta_t$ in NOTATION.md | NOTATION.md |
| G9, G10 | G9 is G4 with CR2 and is off the ladder (stored code E7cr2). G10 is the half-life chosen by AIC on the null model with CR2, which is A4 (stored code E7null_cr2) | D10 Section 3.2, D9 Section 5.4 |

Table: Analysis labels used in the sources

Two collisions need a warning. The stress-test labels G1 and G2 differ
from the paper 02 labels G1 and G2, a collision that docs/96 Section 6.3
records in CM. The label A5 meant A4 with the baseline row in docs/77,
docs/86 and docs/87 until 2026-12-11. It now means A4 plus the
expectancy terms. We write A4b for the baseline-row analysis throughout.

Papers that use G9, G10 or A4b receive the label map of D10 Section 3.2. D9
and D10 define G9 and G10, and the table above repeats the definitions. They
enter D6 only through the ladder of paper 02. The sources we read for D6 do
not define them.

## 2. Summary of findings for a clinician

We report eight findings. Each rests on simulation of Hybrid trials of 70
participants unless we say otherwise.

1. **The analysis described here is F1.** It fits all nine scores of each
   participant, baseline included. It models the drug effect with an
   exposure indicator that decays after the drug stops. It adds the
   expectancy of each visit and its interaction with the biomarker. It
   tests the interaction with a cluster-robust standard error. Section 3.7
   gives the definition and the status.
2. **A prognostic biomarker misleads the simpler analyses.** If blood
   pressure predicts the natural course or the placebo response, the
   strawman analysis S rejects a true null in 9.9% and 10.0% of 1,000
   trials. F1 rejects in 4.7% and 4.0% (docs/56, regime R3).
3. **F1 costs power when the biomarker is purely predictive.** Over the 20
   non-prognostic alternative cells, F1's power is on average 83% of S's in
   the stored run (a deficit of 16.9%) and 88% in the anchored rerun (12.3%).
   It is 88% in the 0.2-week rerun (12.5%). The stored AR(1) reference cell
   shows 0.364 against 0.514, a loss of 29%. The anchored rerun shows 0.448
   against 0.504, a loss of 11%. The 0.2-week rerun shows 0.434 against 0.508,
   a loss of 14.6%. Docs/47 judges the stored 29% larger than the typical
   deficit and plausibly Monte Carlo error in one cell of 500 trials
   (inferred). Under compound symmetry F1 is ahead of S in the rerun, 0.510
   against 0.490. Each value rests on 500 trials per cell with MCSE at most
   0.022, in regimes R3 and R4 (T1 and T2). A sample size calculation should
   state which deficit it assumes.
4. **The standard error matters more than the covariance model.** A
   model-based test under the published random-intercept covariance
   rejects 15% to 16% of null crossover trials when serial correlation is
   present. A cluster-robust test with a simple working covariance
   rejects 4% to 6% (docs/45, 500 trials per cell, regime R1).
5. **A flexible time curve does not help the interaction.** It changes
   the mean interaction estimate by at most 0.0009. It raises the null
   rejection rate to 7.5% and 8.0% under the published covariance
   (1,000 trials, regime R2).
6. **Do not let the data choose the half-life and then test as if it were
   fixed.** That procedure, F1A, rejected 5.7% of null trials against 5.1%
   for F1 on the same 10,999 trials (docs/56, regime R3).
7. **The baseline row raises power in the paper 02 ladder.** It raised
   the power of A4 by 17 points on the base grid when the baseline had no
   visit-level noise (500 replicates per cell, regime R5). The gain falls
   to zero near a baseline error of 1.5 times the visit error in families
   1, 2 and 4. At equal error it is +0.066, +0.026, -0.030, +0.060 and
   +0.015 in the five families. The gain disappears when the biomarker
   effect at baseline is freed. We do not know whether a real trial
   shows it. Section 3.10 gives the status.
8. **Our evidence is exploratory.** It rests on simulation of one design
   family with a Gaussian outcome. A real trial should report the
   estimate with F1, with S and with the freed-baseline analysis ES. A
   material disagreement is itself evidence of a prognostic biomarker.

## 3. Main text

### 3.1 The estimand and the model family

The estimand is the biomarker-by-drug interaction $\beta_{bm:D}$. It is
the extra slope of the symptom score on the biomarker that the drug
produces. We center the biomarker at its baseline mean, so $B^c_i = B_i -
\bar B$. The response components lower the score, so $\beta_{bm:D}$ is
negative and the coupling $c_{bm}$ is positive. The stress-test
construct has $\sigma_{bm} = 15.36$ mmHg, so a slope of $-0.195$ per
unit is $-3.0$ points per SD (docs/56 Section 3.1).

Every analysis in the sources is a linear model of the form
$Y_{it} = \beta_0 + \beta_B B^c_i + f(w_t) + \beta_D X_{it}
+ \beta_{bm:D} B^c_i X_{it} + \cdots + \varepsilon_{it}$.
The regressor $X_{it}$ is either the binary drug state $D_{it}$ or the
exposure-decayed indicator $D_{bc,it}$. The term $f(w_t)$ is the time
adjustment. The remaining terms differ between analyses. We discuss the
parts in the order exposure, time, baseline, covariance and inference,
prognostic terms.

### 3.2 Exposure coding

**The indicator.** The decayed indicator $D_{bc,it}$ equals 1 on drug and
$2^{-t_{sd}/t_{1/2}^a}$ after discontinuation. It is 0 at baseline and
before the first exposure. Here $t_{sd}$ is the time since discontinuation
in weeks and $t_{1/2}^a$ is the half-life that the analysis assumes. With
$t_{1/2}^a = 0$ it reduces to the binary $D_{it}$ (docs/56 Section 3.2).
When $t_{1/2}^a$ equals the true half-life and the biomarker correlation
decays at the same rate, the true biomarker slopes lie in the span of
$(1, D_{bc,it})$. The interaction is then recovered in full under any
working covariance (derived, CM, section on the invariance of the
interaction to the working covariance, as cited in docs/56).

**The pre-exposure guard.** The time since discontinuation is 0 on drug
and before the first exposure. A decay function written
`ifelse(on_drug, 1, 0.5^(tsd / t_half))` therefore codes a participant who
starts on placebo as fully exposed. Manuscript 02 had this defect in its
first driver. In the crossover design the placebo-first path then has
$D_{bc,it} = 1$ at all eight visits and contributes nothing to the
interaction. The Hybrid design starts every path on drug, so the guard
never acts there (inspected, docs/45 Section 8, docs/56 Section 3.2).

We measured the cost on the same trials with 250 replicates per cell,
using manuscript 02's model with CR2 standard errors, and $t_{1/2} =
t_{1/2}^a = 1$ week (inspected, docs/45 Section 8, regime R1).

| Construct, design | Binary $D_{it}$ | $D_{bc,it}$ with guard | $D_{bc,it}$ as in 02 | Participants with constant indicator |
|---|---|---|---|---|
| CS, Hybrid | 0.424 | 0.496 | 0.496 | 0 |
| CS, CO | 0.744 | 0.744 | 0.484 | 35 |
| C07, Hybrid | 0.476 | 0.572 | 0.572 | 0 |
| C07, CO | 0.548 | 0.552 | 0.256 | 35 |

Table: Power under the guarded and unguarded indicator, 250 replicates per cell, MCSE at most 0.032 (docs/45 Section 8, regime R1). CS is compound symmetry at $c_{bm} = 0.25$. C07 is separable AR(1) at $\rho = 0.7$ and $c_{bm} = 0.45$.

In the crossover the defect costs 0.26 to 0.30 in power. It raises the
empirical SD of the estimate by a factor of 1.44 to 1.47, which is close
to the $\sqrt 2$ expected when half the participants lose their contrast.
The corrected coding performs like the binary coding in the crossover.
Docs/45 infers that manuscript 02's reported collapse of the
exposure-weighted analysis in the crossover was an artifact of the coding.
The authors of docs/45 did not rerun manuscript 02's pipeline, so the
inference is unverified. The paper 02 driver now applies the guard
through `exposure_weight()` (inspected, docs/45 Section 8 note).

A second use of the guard comes from docs/56. In a paired rerun of
manuscript 02's crossover cells with 500 replicates, restoring the guard
raised the power of the exposure-weighted analysis from 0.512 to 0.814.
The binary indicator gave 0.810. Docs/56 quotes this from report 01,
Appendix B.4, and we did not check it.

**The assumed half-life.** Two properties govern the choice. First, a wrong
assumed half-life costs power and does not cost size. Under the null a purely
predictive biomarker has no association with $Y$ that depends on exposure
(derived, docs/56 Section 6.2). Second, a longer assumed half-life than the
truth spreads the contrast onto off-drug visits that carry no effect.

The covariance study measured both effects with the unstructured analysis
`us-KR` and 250 replicates per alternative cell (inspected, docs/45
Section 7, regime R1).

| Exposure coding | CS Hybrid, $t_{1/2}=0$ | CS Hybrid, $t_{1/2}=1$ | C07 Hybrid, $t_{1/2}=0$ | C07 Hybrid, $t_{1/2}=1$ |
|---|---|---|---|---|
| Binary $D_{it}$ | 0.700 | 0.436 | 0.944 | 0.812 |
| $D_{bc,it}$, $t_{1/2}^a = 0.5$ | 0.708 | 0.492 | 0.928 | 0.852 |
| $D_{bc,it}$, $t_{1/2}^a = 1$ | 0.632 | 0.504 | 0.892 | 0.884 |
| $D_{bc,it}$, $t_{1/2}^a = 2$ | 0.564 | 0.468 | 0.840 | 0.876 |

Table: Raw power of `us-KR` by exposure coding, 250 replicates per cell, MCSE at most 0.032 (docs/45 Section 7, regime R1)

At $t_{1/2}^a = 0.5$ the trade is favorable in every Hybrid cell. It costs
0.016 or less without carryover and gains 0.04 to 0.06 at $t_{1/2} = 1$.
A longer assumed value costs up to 0.14 without carryover. Null size is
unchanged: 0.058 with the binary coding and 0.057, 0.055 and 0.059 at
assumed half-lives of 0.5, 1 and 2 weeks (docs/45 Section 7). In the
crossover the choice changes power by less than 0.08 across all cells.

The estimand also changes scale. With the binary coding, carryover
attenuates the estimate from $-0.135$ to $-0.100$ in the CS Hybrid cell
at $t_{1/2} = 1$. With $t_{1/2}^a = t_{1/2}$ the estimate recovers
$-0.129$. A longer assumed half-life overshoots to $-0.151$ at two weeks.
The assumed half-life must therefore be fixed in advance. The estimate is
the on-drug interaction only if the assumption is close to the truth
(docs/45 Section 7).

**The policy value.** The pharmacological half-life of prazosin is a few
hours. Report 01 puts the range at 0.1 to 0.2 week, and docs/45 calls a value
of 0.5 week generous. The policy of 0.2 week dates from 2026-10-11
(CLAUDE.md), and docs/96 Section 7 confirmed it on 2026-12-11. It is a fixed
0.2 week with a sensitivity grid. The policy grid is 0, 0.2, 0.5, 1 and 2
weeks (CLAUDE.md). The stored stress-test evidence used 0.5 week. In the
refined-process extension, F1 at 0.2 week (F1h02) rejected 0.050 of 12,000
non-prognostic null trials against 0.053 at 0.5 week. The mean size-adjusted
power was 0.376 against 0.388 (inspected, docs/57 Sections 8.2 and 8.3, regime
R4, X57). F1h02 was behind F1 at 0.5 week in 8 of the 9 cells where the two
differed significantly. The 0.2-week policy therefore rests on pharmacology
and not on a power gain. Neither the stored 0.5-week results nor the F1h02
comparison has been repeated under the policy grid.

**Limits.** The half-life grid of the covariance study had two true
values, 0 and 1 week. The published values 0.1 and 0.2 lie between them.
The claim that an assumed half-life of 0.5 week costs little at short
carryover is interpolated (docs/45 Section 11). The power of
$D_{bc,it}$ crossed with the freed-baseline and covariate codings was not
run. Its size there is inferred from its invariance in the row coding.

### 3.3 Time adjustment

The published analysis adjusts for symptom change unrelated to the drug with
one linear term in calendar time. Docs/42 asked whether a spline in time or a
visit factor does better. The evidence comes from 27,000 fits on alternative
cells and 12,000 on null cells. The cells use the published compound-symmetry
construct at $N = 70$ and strength 0.25 (docs/42 Section 4, regime R2 after the
2026-10-09 update).

**What the time term must absorb.** In the Hybrid design the non-drug
mean is the same on every path. It is the natural-course curve plus an
expectancy curve that halves at week 9, when blinding starts. The sum
rises to 9.58 points at week 8, falls to 7.86 at week 9 and then
flattens to 9.72 at week 20 (inspected, docs/42 Section 2). A straight
line follows neither the rise nor the fall.

| Time adjustment | Linear | Linear plus `De` | Spline, 3 df | Visit factor |
|---|---|---|---|---|
| Root-mean-square misfit of the population mean, points | 3.18 | 3.11 | 1.93 | 0.80 |

Table: Misfit of each time adjustment to the population means, Hybrid design, no carryover (inspected, docs/42 Section 2, closed form, no MCSE)

**The interaction does not depend on the adjustment.** The mean estimates of
$\beta_{bm:D}$ agree to within 0.0009 across the three adjustments in every cell. In the
Hybrid design their empirical SDs also agree at 0.0562, 0.0559 and 0.0558. The
biomarker is unrelated to the natural course and to expectancy in this
construct. Misfit of the time term therefore adds noise to the on-off contrast
and no bias (inspected, docs/42 Section 4). The same limit follows from the
probability limit in CM, cited in docs/56 Section 3.1.

**The drug effect depends heavily on it.** Linear time credits open-label
expectancy to the drug. In Hybrid under graded coupling at $t_{1/2} = 0$ the limiting
drug effect is $-8.21$ with linear time and $-7.28$ with the expectancy term added. It
is $-6.22$ with a spline and $-6.25$ with visit effects. The simulated means were $-8.16$,
$-6.02$ and $-5.99$ for the three analyses that were run, with SDs of 0.86, 0.99 and
1.27 (inspected, docs/42 Section 4). The overstatement is about 2 points.
Visit effects estimate the drug effect only from between-path comparisons at
weeks 10, 16 and 20, which raises its SD by a factor of about 1.5.

**Size and power of the interaction test under the random-intercept
covariance.**

| Design | Cell | Linear time | Spline | Visit factor |
|---|---|---|---|---|
| Hybrid | null, $t_{1/2} = 0$ | 0.049 | 0.055 | 0.059 |
| Hybrid | null, $t_{1/2} = 1$ | 0.056 | 0.075 | 0.080 |
| Hybrid | graded, $t_{1/2} = 0$ | 0.636 | 0.678 | 0.690 |
| Hybrid | graded, $t_{1/2} = 1$ | 0.442 | 0.488 | 0.510 |
| CO | null, $t_{1/2} = 0$ | 0.052 | 0.040 | 0.044 |
| CO | graded, $t_{1/2} = 0$ | 0.734 | 0.750 | 0.772 |

Table: Rejection rates of the interaction test by time adjustment, 1,000 null and 500 alternative replicates per cell, MCSE about 0.007 for nulls and 0.021 for power (inspected, docs/42 Section 4, regime R2)

The flexible forms are anticonservative in Hybrid under carryover. Their
null rates of 0.075 and 0.080 are 3.6 and 4.3 MCSE above nominal, using
the MCSE of 0.0069 at a true rate of 0.05 (docs/42 Section 6). Their
higher power is therefore partly inflation. In the crossover all three
forms hold their size.

Docs/45 repeated the check in a separate run. In the CS Hybrid cell at
$t_{1/2} = 1$ with 500 null replicates per analysis the excess recurred
under three analyses.

| Analysis | Linear | Spline | Visit |
|---|---|---|---|
| `cs-Satt` | 0.054 | 0.070 | 0.072 |
| `us-KR` | 0.056 | 0.068 | 0.072 |
| `BL+us-KR` | 0.056 | 0.060 | 0.064 |
| `cs-CR2` | 0.058 | | 0.058 |
| `csh-CR2` | 0.060 | | 0.060 |

Table: Null rejection rate in the CS Hybrid cell at $t_{1/2} = 1$ by time adjustment, 500 replicates, MCSE 0.0097 (docs/45 Section 4.4, regime R1)

Docs/45 first called this evidence weak, because the eight-cell mean size
was unchanged. Docs/42 and docs/45 both correct that reading. Two
independent runs at 2 to 4 MCSE each make the excess real for model-based
and Kenward-Roger inference. It is absent under CR2. A flexible time
adjustment should therefore be paired with CR2 inference. The mechanism
is inferred and not tested. The sources argue that the random intercept
misrepresents the covariance and that the mean misfit of linear time had
masked this. The refits of docs/45 argue against a purely covariance
explanation, because model-based `cs` and Kenward-Roger `us` both show it
and CR2 does not.

**Our rule.** We keep linear time in F1. It holds its size and gives the
same interaction. For the drug main effect, docs/42 advises visit effects
or at least the expectancy term. We note that the main-effect analysis has
its own document, D8, and that the expectancy term is part of F1 for a
different reason, which Section 3.7 gives. The stress test used linear
time throughout. The combination of visit effects with F1 and CR2 was not
run.

### 3.4 The baseline measurement

The baseline measurement can enter the analysis in three ways. The
published analysis treats it as a ninth outcome row at $t = 0$, coded off
drug. We call this the row coding. The conventional alternative uses it
as a covariate for the eight post-baseline visits. Constrained
longitudinal data analysis, cLDA, keeps the row and constrains its mean
and models the covariance of all nine rows. Docs/41 compared them
analytically and with exact computations from the construct. The five
propositions are in CM. We state the results and keep the numbers.

**Results for the construct.** In the published process $Y_{it} =
\mathrm{BL}_i - S_{it}$ for $t \geq 1$. Baseline is independent of every
response component and of the biomarker. The covariance of every later
visit with baseline therefore equals the baseline variance, 342, and every
baseline slope is exactly 1 (inspected to six decimals, docs/41 Section 3).
The covariate analysis is then a change-from-baseline analysis.

| | Variance | Covariance within phase | Covariance with baseline |
|---|---|---|---|
| Baseline | 342 | | |
| Open label, weeks 4 and 8 | 710 | 605 | 342 |
| Blinded, weeks 9 to 20 | 599 | 527 | 342 |

Table: Exact variances and covariances by phase, path 1, no interaction (inspected, docs/41 Section 3, closed form). The covariance between open-label and blinded visits is 556.

Four consequences follow.

1. *A covariate gives a within-participant contrast nothing when the
   slopes are equal.* The variance reduction from conditioning a contrast
   $\mathbf a'\mathbf Y_{ip}$ on baseline is $\sigma_{00}(\mathbf a'
   \boldsymbol\beta_{BL})^2$. It is zero when every slope is equal,
   because the weights sum to zero. The variance of the paired-difference
   contrast is 44.13 with and without conditioning on paths 1 and 2, and
   45.03 on paths 3 and 4 (inspected, docs/41 Proposition 2).
2. *Between participants the gain is large.* Conditioning lowers the
   variance of a blinded post-baseline value from 599 to 257, a reduction
   of 57.1% (reproduced 2026-12-12). It helps the biomarker main effect
   and path means. It does not help the interaction.
3. *Counting the baseline row as an off-drug visit changes the contrast.* The
   row leaves part of each participant's shared response level in the
   contrast. It raises the contrast variance from 44.13 to 51.04 on paths 1
   and 2 and from 45.03 to 51.77 on paths 3 and 4. The increases are 15.7% and
   15.0% (reproduced from inspected inputs, docs/41 Proposition 4). The exact
   additions are 13.07 and 8.13 for three and four off-drug visits (reproduced
   2026-12-12). The earlier text used the approximation $\sigma_s^2 \approx 200$ and gave 12.5 and
   8.0.
4. *Under the published step rule with carryover the row creates a
   residual interaction.* The step rule gives full coupling off drug, so
   the post-baseline contrast is zero. The row coding keeps $1/(n_{off}
   + 1)$ of the no-carryover value, which is 0.25 and 0.20 for three and
   four off-drug visits. This is the power floor of the published
   analysis. It measures a pre-treatment comparison and not an
   interaction during the trial. D2 explains the step rule.

The paired-difference contrasts have closed-form power. For Hybrid under
compound symmetry at $N = 70$ and strength 0.25, the contrast without the
baseline row has power 0.721 and with the row 0.654, with SDs of 0.0507
and 0.055. Under the step rule with any carryover the figures are 0.050
and 0.081. Under mean moderation they are 0.681 and 0.619 (inspected,
docs/41 Section 6, from docs/37).

**The row and a compound-symmetry covariance.** The baseline row has no
visit-level noise, which a random intercept with a constant residual
variance cannot represent. The model-based standard errors of the
published analysis are not guaranteed correct (docs/41 Proposition 5).
Dropping the row or modeling an unstructured covariance removes the
baseline part of the mismatch. Only an unstructured covariance or a
sandwich estimator removes all of it.

**Equivalence of cLDA and the covariate.** With complete data, an
unstructured covariance and the biomarker effect freed at baseline, cLDA
and the covariate analysis give the same post-baseline estimates. The
likelihood factorizes into the baseline marginal and the conditional of
the later visits. Docs/41 Section 7 states that this was not simulated.
Docs/45 Section 6 later confirmed that the equivalence holds only when
the biomarker main effect $\beta_B$ is freed at baseline. The published
row coding shares $\beta_B$ between baseline and the post-baseline
off-drug visits. That shared form is a different and more constrained
model. We take it up in Section 3.5.

**Superseded recommendation.** Docs/41 recommended an unstructured MMRM
with baseline as a covariate. Docs/45 replaced it with the row coding and
Kenward-Roger inference. The stress test replaced that in turn with F1.
Section 3.11 tabulates the reasons.

### 3.5 The shared biomarker effect

In the row coding one coefficient $\beta_B$ describes the biomarker's
association with the outcome at baseline and at every post-baseline
off-drug visit. Write $s_0$, $s_{off}$ and $s_{on}$ for the true slopes at
baseline, at off-drug visits and on drug. The estimand is $s_{on} -
s_{off}$. The row coding imposes $s_0 = s_{off}$. We call this the
constancy assumption.

**When the constancy assumption holds.** When the biomarker is purely predictive, $s_0 = s_{off}
= 0$. The constraint is correct and the baseline row adds a clean off-drug
observation that sharpens $\beta_B$ and through it $\beta_{bm:D}$.
Docs/45 Section 6 isolated this. It added one term `bmc:bl0` that frees
the biomarker effect at baseline, in the analysis `us-KR-sepbm`. The row
coding's advantage under AR(1) data then vanished.

| Analysis | CS Hybrid $t_{1/2}=0$ | CS Hybrid $t_{1/2}=1$ | C07 Hybrid $t_{1/2}=0$ | C07 Hybrid $t_{1/2}=1$ | C07 CO $t_{1/2}=0$ | C07 CO $t_{1/2}=1$ |
|---|---|---|---|---|---|---|
| `us-KR`, shared | 0.704 | 0.468 | 0.944 | 0.796 | 0.800 | 0.788 |
| `us-KR-sepbm`, freed | 0.720 | 0.460 | 0.780 | 0.504 | 0.592 | 0.528 |
| `BL+us-KR`, covariate | 0.704 | 0.456 | 0.792 | 0.484 | 0.600 | 0.572 |

Table: Raw power with shared and freed baseline biomarker effect, visit-factor time, 250 replicates per cell, MCSE at most 0.032 (docs/45 Section 6, regime R1)

The freed model and the covariate model agree to within Monte Carlo
error in every cell. Their sizes are 0.058 and 0.059. Docs/45 Section 6
reports the mechanism as verified empirically by this arm. No analytic
account exists. Docs/45 Section 12 lists it as open.

**Where it fails.** Suppose the biomarker predicts the natural course
after baseline. Then $s_0 = 0$ and $s_{off} = s_{on} = s_{prog}$. The true
interaction is zero. The shared-slope model fits one $\beta_B$ between 0
and $s_{prog}$, so $\hat\beta_B \approx f s_{prog}$ with $0 < f < 1$. The
on-drug rows have slope $s_{prog}$, and the interaction absorbs the gap:

$$
\hat\beta_{bm:D} \approx (1 - f)\, s_{prog} \neq 0 .
$$

The error is a fixed bias and the false-positive rate grows with $N$.
Under working independence with binary $D_{it}$, $1 - f = n_0/(n_0 +
n_3)$, the weight share of the baseline rows among rows coded off drug.
At the stress-test allocation the row counts are $n_0 = 70$, $n_3 = 244$
and $1 - f = 0.223$ (reproduced 2026-12-12 from docs/56 Section 3.3).
Docs/56 quotes 0.276 for a random-intercept CAR(1) working covariance and
0.629 under the true covariance of configuration C. These come from CM
and we did not check them. Weighting that gives the baseline row more
influence makes the leak larger.

**Evidence.** The stress test coupled the biomarker with correlation 0.3 to
the natural-course component. The coupling was constant over visits (TV
constant) or growing along its curve (TV growing). It also coupled the
biomarker to the placebo component (PB). Each cell has 1,000 null trials, so
the MCSE is 0.0069 (inspected, docs/48 Section 2, regime R3).

| Analysis | Weight on baseline | TV constant | TV growing | PB |
|---|---|---|---|---|
| S | moderate | 0.099 | 0.049 | 0.100 |
| DS, S with AIC half-life | moderate | 0.115 | 0.058 | 0.112 |
| C1, S with phase variances | larger | 0.382 | 0.173 | 0.205 |
| A, unstructured with KR | heavy | 0.416 | 0.195 | 0.222 |
| R, published | moderate | 0.107 | 0.053 | 0.159 |

Table: Null rejection under prognostic-biomarker cells, 1,000 trials per cell (docs/48 Section 2, regime R3)

The weighting account is inferred. The rates are inspected. Baseline
severity does not break the assumption. When the biomarker has correlation
0.3 with the baseline level, its slope is the same at every visit, and
every analysis stays within the cell limit of 0.075. The rates are S
0.050, DS 0.055, C1 0.054, A 0.051 and R 0.075 (inspected, docs/48
Section 2, cell 40).

**The remedy.** Freeing the baseline slope with `bmc:bl0` gives analysis
ES. The interaction is then identified from the post-baseline visits.
The null rates of ES and F1 are in Section 3.7. ES is not immune to every pathway. A
slope that scales with expectancy is larger at the open-label visits,
which are all on drug. It leaks into ES by 0.14 to 0.24 of $s_{prog}$,
depending on the working covariance (inspected in CM, quoted in docs/48
Section 3). Its mean estimate in the PB cell, $-0.027$ against F1's
$-0.001$, shows the leak was not zero (inspected, docs/56 Section 3.3).
Section 3.7 shows how F1 frees the baseline slope implicitly.

### 3.6 Working covariance and small-sample inference

The covariance study of docs/45 compared 63 analyses in 16 cells and 378,000
model fits, with one failed fit. We report the part that decides the
inference. The study used two constructs at $N = 70$. The CS construct has
compound symmetry with $\rho_{cs} = 0.8$ and $c_{bm} = 0.25$. The C07
construct has separable AR(1) at $\rho = 0.7$ and $c_{bm} = 0.45$. Both
used graded coupling, the published allocation of 18, 18, 17 and 17 in
Hybrid and 35 and 35 in the crossover, and half-lives of 0 and 1 week.
Alternative cells had 250 replicates and null cells 500.

**Criterion.** We call an analysis correctly sized if no cell exceeds 0.075
and its mean null rejection over the eight null cells lies in 0.043 to 0.065.
The range 0.043 to 0.057 is nominal and the range 0.057 to 0.065 is slightly
liberal. With 500 replicates per cell the MCSE is 0.0097. Pooled over eight
cells it is 0.0034 (docs/45 Section 2). The cell limit of 0.075 is 2.6 MCSE
above nominal.

**Result.** The table lists a selection of the 16 analyses with the
linear time term.

| Analysis | Mean size | Max, CS | Max, C07 Hybrid | Max, C07 CO | Min $\kappa$ | Class |
|---|---|---|---|---|---|---|
| `cs-Satt`, published | 0.079 | 0.058 | 0.066 | 0.158 | 0.73 | liberal |
| `cs-KR` | 0.079 | 0.058 | 0.066 | 0.158 | 0.73 | liberal |
| `cs-CR2` | 0.051 | 0.064 | 0.044 | 0.060 | 0.95 | nominal |
| `csh-CR2` | 0.054 | 0.064 | 0.054 | 0.056 | 0.93 | nominal |
| `sp_exp-Satt` | 0.042 | 0.062 | 0.048 | 0.034 | 0.95 | conservative |
| `sp_exp-CR2` | 0.048 | 0.064 | 0.050 | 0.044 | 0.92 | nominal |
| `RI+CAR1-CR2` | 0.051 | 0.064 | 0.056 | 0.050 | 0.94 | nominal |
| `us-Satt` | 0.090 | 0.092 | 0.102 | 0.104 | 0.84 | liberal |
| `us-KR` | 0.058 | 0.062 | 0.066 | 0.056 | 0.94 | slightly liberal |
| `us-CR2` | 0.086 | 0.092 | 0.100 | 0.088 | 0.83 | liberal |
| `BL+cs-CR2` | 0.048 | 0.052 | 0.050 | 0.054 | 0.97 | nominal |
| `BL+us-KR` | 0.059 | 0.068 | 0.060 | 0.066 | 0.96 | slightly liberal |

Table: Null size and minimum $\kappa$ over eight null cells, 500 replicates per cell (docs/45 Section 4.1, regime R1). The ratio $\kappa$ is the mean model standard error over the empirical SD of the estimate.

The visit-factor and spline versions fall in the same classes, with mean
sizes within 0.005 of the linear versions. The slight excess of `us-KR`,
0.058, is a little over 2 MCSE of the pooled rate, so a class near a
boundary could change with more replicates (docs/45 Section 11). The rerun
of the main pass with anchored carryover moved no analysis between classes.
The mean size changed by at most 0.001. No null rate at $t_{1/2} = 1$ moved
by more than 0.004, which is two replicates of 500 (inspected, docs/45 rerun
section, regime R2). The follow-up and exposure passes were not rerun.

**Why Kenward-Roger and CR2 are not interchangeable.** Kenward-Roger inflates
the model-based covariance of the fixed effects for the uncertainty in the
estimated covariance parameters. It also matches the denominator degrees of
freedom to the moments of the Wald statistic. Both adjustments assume the
working covariance is correct.

- The unstructured covariance is correct by construction. Its only failure
  is the cost of estimating 45 parameters from 70 participants. Kenward-Roger
  repairs that cost. Mean size falls from 0.090 to 0.058 and $\kappa$ rises
  from 0.84 to 0.94 or more.
- Compound symmetry under AR(1) data is misspecified. Its failure is bias in
  the model-based variance, which Kenward-Roger does not address.
  $\kappa$ stays at 0.73 to 0.75 in the crossover.

CR2 replaces the model-based variance with a sandwich whose residuals are
adjusted by the hat matrix of the working model. It is consistent for any
working covariance. With a parsimonious working model of two to three
parameters the weights are nearly fixed and the bias reduction works, so
$\kappa$ is 0.92 to 1.04. With the unstructured covariance the weights
come from 45 estimated parameters and adapt to the noise in each
replicate. The sandwich does not account for that, and $\kappa$ is 0.83 to
0.89 (inspected for $\kappa$, inferred for the mechanism, docs/45 Section
4.2). The practical rule is to pair the unstructured covariance with
Kenward-Roger and a parsimonious working covariance with CR2. We adopt the
second pairing for F1, which uses a random intercept with continuous-time
AR(1) residuals.

**Why the published model fails in the crossover under AR(1).** The
crossover contrast compares two blocks of four visits. Visits within a
block are 2.5 weeks apart, and the block centers are ten weeks apart.
Under AR(1) at $\rho = 0.7$ per week the average correlation is 0.272
within a block and 0.069 between blocks. A compound-symmetry fit estimates
one common correlation, 0.156 over all 28 pairs. For the difference of
block means, in units of the per-visit variance, the true variance is
0.770 and the compound-symmetry variance is 0.422. The implied $\kappa$ is
$\sqrt{0.422/0.770} = 0.740$ (reproduced 2026-12-12). The observed
$\kappa$ is 0.73 to 0.75. The derivation ignores the baseline row, the time
term and the cross-component structure, so it is approximate. In Hybrid
most off-drug visits lie one week from an on-drug visit, and $\kappa$ is
0.92 to 0.97. The failure depends on the design and would arise in any
design that contrasts long, well-separated blocks under serial correlation.

**Power among the correctly sized analyses.** Size-adjusted power rejects
at the 5% quantile of each analysis's own null p-values, so analyses are
compared at equal size. The critical value comes from 500 null replicates
and adds about 0.02 of uncertainty to the power MCSE of up to 0.032.
Differences under about 0.05 should not be read as real (docs/45 Section 5).

| Analysis | CS, $t_{1/2}=0$ | CS, $t_{1/2}=1$ | C07, $t_{1/2}=0$ | C07, $t_{1/2}=1$ |
|---|---|---|---|---|
| `us-KR` | 0.688 | 0.424 | 0.940 | 0.756 |
| `us-KR`, $D_{bc,it}$ at 0.5 | 0.700 | 0.472 | 0.908 | 0.812 |
| `RI+CAR1-CR2` | 0.616 | 0.456 | 0.940 | 0.692 |
| `cs-CR2` | 0.664 | 0.428 | 0.828 | 0.676 |
| `BL+us-KR` | 0.704 | 0.404 | 0.784 | 0.464 |
| `BL+cs-CR2` | 0.724 | 0.476 | 0.760 | 0.468 |
| `cs-Satt`, published | 0.664 | 0.456 | 0.844 | 0.676 |

Table: Size-adjusted power in the Hybrid design, 250 alternative and 500 null replicates (docs/45 Section 5, regime R1)

Under compound-symmetry data the choice among correctly sized analyses
hardly matters. Under AR(1) data the row-coded unstructured analysis is
the most powerful or tied for it in most cells, and the baseline-covariate analyses lose
0.15 to 0.31. Kenward-Roger costs no power. At equal size `us-KR` and
`us-Satt` agree to within 0.008 in every cell. The anchored rerun changed
size-adjusted power by at most 0.028, and the largest change among the
quoted rows was `us-KR` in CS Hybrid at $t_{1/2} = 1$, 0.424 to 0.408.

**The primary of docs/45.** Docs/45 recommended the row-coded unstructured
analysis with Kenward-Roger inference and $D_{bc,it}$ at 0.5 week. The
stress test then rejected it. Analysis A rejected 0.057 pooled over 11
standard null cells and 0.087 at $N = 35$. It rejected 0.195 to 0.416 in the
three natural-course and placebo prognostic cells (inspected, docs/45
status note and docs/48 Section 2, regime R3). Docs/45 had stated that the
constancy assumption could not be tested by its own null cells, because
both constructs satisfy it by design. The stress test then supplied the
test and the analysis failed it.

### 3.7 The recommended analysis F1

**Definition and status.** F1 is the following model, fitted by REML to
the long data with the baseline measurement as a row at $t = 0$:

$$
\begin{aligned}
Y_{it} = {} & \beta_0 + \beta_B B_i^c + \beta_T w_t
  + \beta_D D_{bc,it} + \beta_{bm:D}\, B_i^c D_{bc,it} \\
& + \beta_\eta \eta_t + \beta_{bm:\eta}\, B_i^c \eta_t + u_i + \varepsilon_{it},
\end{aligned}
$$

with $u_i \sim \mathcal N(0, \sigma_u^2)$ and $\mathrm{Cor}(\varepsilon_{it},
\varepsilon_{is}) = \rho_a^{|w_t - w_s|}$ in weeks. The expectancy $\eta_t$
is 0 at baseline, 1 in the open-label phase and 0.5 when blinded. The test
of $\beta_{bm:D} = 0$ is two-sided at 0.05 and uses the CR2 standard error
with Satterthwaite degrees of freedom, clustered on participant. The
assumed half-life $t_{1/2}^a$ in $D_{bc,it}$ is fixed before unblinding at
0.2 week, with a sensitivity analysis over the grid 0, 0.2, 0.5, 1 and 2
weeks.

The status of F1 is as follows. It is the recommended analysis (docs/96
Section 7, decision 1). The half-life is fixed at 0.2 week, a policy dated
2026-10-11 and confirmed on 2026-12-11. F1A0B, which lets the data choose the half-life, is provisional.
The 'F1' of the main-effect work of D8 is a different model, and D8 renames
it with the prefix M-. This is the only place in D6 where we state the
definition and status. Other sections refer to F1 without restating them.

Every simulation result in this document for F1 used a fixed half-life of 0.5
week, except where Section 3.2 and Section 3.9 say otherwise. The stored
stress-test evidence is regime R3. It was run with the published recursive
carryover and the fixed allocation. The anchored rerun of the same 41 cells
and 14 analyses confirmed F1 (docs/47 rerun section, regime R4, T2). The
0.2-week rerun T5 gives F1 at 0.2 week under the full stress-test grid (D7
Section 3.7, quoted). Its analyses that select the half-life use the driver
grid of 0, 0.25, 0.5, 1 and 2 weeks, which is not the policy grid (docs/96
Section 8). In T5 the mean deficit of F1 against S over 20 cells is 12.5% (D7
Section 3.7.6, quoted).

**How F1 was selected.** The stress test of docs/46 compared 14 analyses in 41
cells with 28,000 simulated trials. The decision rule screened for size, then
for robustness to prognostic cells, then ranked by maximin shortfall in
size-adjusted power. F1 survived every screen and was chosen on the tie rule
with G1 and G2. The three tie within 0.02 on maximin shortfall, none reaches
power 0.80 on the grid, and F1 has fewer covariance parameters (docs/48
Section 5, docs/49 Section 5). The rerun under the refined process kept the
choice. The pooled maximin shortfalls were F1 0.216, G1 0.221 and G2 0.221.
The pool combines the 28,000 rerun trials with the 1,500 fresh trials per cell
of job 37 (docs/47 decision note of 2026-10-15, regime R4, T2 and T3, quoted).
The shortfalls over non-prognostic cells differ by run. On the 28,000 rerun
trials alone (T2) they are F1 0.240, G1 0.236 and G2 0.214, so G2 leads F1 by
0.026, beyond the margin of 0.02. In the 0.2-week rerun (T5) they are F1
0.222, G1 0.210 and G2 0.204, and G2 leads F1 by 0.018. We checked the T2 and
T5 values against the `decision-maximin` files of the stress-test data folders and they agree
with D7 Section 3.7.5 (inspected). F1 is not the lowest in any single run, and
the tie rule selects it.

The selection was exploratory. Docs/46 revised its criteria in two
amendments as results came in. The authors of docs/56 call F1 a
recommendation to be confirmed in an independent simulation. We do not
call any part of this study confirmatory.

**The terms.** Docs/56 Section 3 explains each. We give the argument and
keep the numbers.

*Centering.* The biomarker is centered at the trial's baseline mean and
not scaled. Centering makes $\beta_D$ the drug effect at an average
biomarker. Rescaling changes no test statistic or p-value.

*Linear time.* It absorbs the average drift. It enters only the
non-biomarker block, so it does not change the probability limit of the
interaction. Section 3.3 gives the evidence.

*The exposure indicator.* Section 3.2.

*The expectancy terms.* This is the part of F1 that the other analyses
lack. Every open-label visit is on drug and carries expectancy 1. Every
blinded visit has expectancy 0.5. Baseline has neither. Drug and
expectancy therefore move together. Over the nine rows at the stress-test
allocation the weighted correlation of $\eta_t$ with the binary $D_{it}$ is
0.588. It is 0.611 with $D_{bc,it}$ and 0.507 over the eight post-baseline
rows (inspected, docs/56 Section 3.3, reproduces CM). Anything that scales
with expectancy looks, on average, like something that scales with drug.

The terms $\eta_t$ and $B_i^c\eta_t$ make the biomarker slope differ across
four groups of rows. With $D_{bc,it}$ near 1 on drug and near 0 off drug,
the fitted slopes are as follows (derived, docs/49 Section 3).

| Rows | S | ES | F1 |
|---|---|---|---|
| baseline | $\beta_B$ | $\beta_B + \beta_{B,0}$ | $\beta_B$ |
| open label, on drug | $\beta_B + \beta_{bm:D}$ | $\beta_B + \beta_{bm:D}$ | $\beta_B + \beta_{bm:\eta} + \beta_{bm:D}$ |
| blinded, on drug | $\beta_B + \beta_{bm:D}$ | $\beta_B + \beta_{bm:D}$ | $\beta_B + 0.5\beta_{bm:\eta} + \beta_{bm:D}$ |
| blinded, off drug | $\beta_B$ | $\beta_B$ | $\beta_B + 0.5\beta_{bm:\eta}$ |

Table: Biomarker slope fitted by S, ES and F1 in each group of rows

Two results follow. First, baseline is freed. Because $\eta_0 = 0$, the
baseline slope is no longer tied to the blinded off-drug slope, and
$\beta_{bm:\eta}$ absorbs the difference. Second, a prognostic slope that
scales with expectancy lies in the span of F1's biomarker columns. It is
absorbed exactly under any working covariance (derived, docs/56 Section 3.3
with CM). That case covers a biomarker acting through the placebo
response. The interaction is then identified mainly from blinded on-drug
visits against blinded off-drug visits at the same expectancy. The Hybrid
design was built to make that comparison clean.

*F1 is approximately unbiased and not exactly unbiased.* For a prognostic
slope that is constant after baseline, the weighted projection under
working independence with binary $D_{it}$ gives

$$
\hat\beta_{bm:D} \to s_{prog}\,
  \frac{1/n_3 - 1/n_2}{1/n_0 + 1/n_1 + 1/n_2 + 1/n_3},
$$

where $n_0, n_1, n_2, n_3$ are the row counts of the baseline, open-label on-drug, blinded
on-drug and blinded off-drug groups (derived, CM eq:bp-f1-leak as cited in
docs/56). The leak vanishes only if $n_2 = n_3$. In Hybrid the counts are 70, 140, 176
and 244. The factor is $-0.0507$ under independence (reproduced 2026-12-12). Docs/56
quotes $-0.020$ with $D_{bc,it}$ and 0.089 under a random-intercept CAR(1) working
covariance. It quotes 0.171 under the true AR(1) covariance of the published
construct and 0.162 under the true covariance of configuration C. These come
from CM and we did not recompute them. They are a fifth to a third of S's
factors under the same covariances. The protection is quantitative and not
exact.

*The working covariance.* The random intercept plus CAR(1) residual has
three parameters. It is a weighting device and not a claim about the
structure. In the stress-test construct the true variance has three
phase levels, 341.6 at baseline, 709.6 open label and 598.6 blinded
(docs/56 Section 3.4, quoted from CM). Richer covariances gave no
robustness. Phase-specific variances up-weight the baseline row, whose
variance is smallest. Without F1's terms they made the leak worse, so C1
rejected 0.382 in the natural-course cell. With F1's terms the same
variances are harmless, G1 0.055 and G2 0.062 in that cell, and they add
little power.

*CR2 with Satterthwaite degrees of freedom.* A model-based standard error
trusts the working covariance. The sandwich estimator keeps the working
weights and measures the variability of each participant's contribution
from the observed residuals. CR2 inflates each participant's residuals by
$(I - H_{ii})^{-1/2}$, with $H_{ii}$ that participant's block of the hat
matrix, which removes the bias exactly when the working model is right.
The precision of the sandwich depends on the number of participants and on
how unevenly they inform the coefficient. For $\beta_{bm:D}$ a few
participants with extreme biomarker values carry much of the information.
The Satterthwaite degrees of freedom were 25.8 to 30.5 in the worked
example of docs/56 at $N = 70$, against 555 to 557 for the `nlme`
containment degrees of freedom. Over five verification data sets the
means were 21.2 for S and 20.5 for F1 (inspected and quoted, docs/56
Section 3.5). At $\nu = 25$ the critical value is 2.06 and not 1.96
(reproduced 2026-12-12).

**Size evidence.** Table 8 of docs/56 gives the null rejection rates of F1
and five other analyses in 15 null cells with 1,000 trials each. The MCSE
is 0.0069 per cell and 0.0021 pooled over the 11 standard cells (inspected,
docs/56 Section 5.1, regime R3).

| Null cell | S | F1 | ES | F1A | R |
|---|---|---|---|---|---|
| AR(1) curve | 0.049 | 0.062 | 0.059 | 0.068 | 0.076 |
| CS curve | 0.048 | 0.057 | 0.048 | 0.069 | 0.050 |
| $N = 35$ | 0.058 | 0.053 | 0.050 | 0.059 | 0.081 |
| $N = 150$ | 0.047 | 0.047 | 0.050 | 0.047 | 0.063 |
| $t_{1/2} = 0$ | 0.036 | 0.049 | 0.042 | 0.043 | 0.072 |
| $t_{1/2} = 1$ week | 0.043 | 0.061 | 0.050 | 0.073 | 0.061 |
| Weibull, shape 0.5 | 0.047 | 0.046 | 0.047 | 0.058 | 0.073 |
| 20% MAR dropout | 0.056 | 0.044 | 0.046 | 0.051 | 0.064 |
| **Pooled, 11 standard cells** | **0.048** | **0.051** | **0.048** | **0.057** | **0.069** |
| Prognostic, natural course constant | 0.099 | 0.047 | 0.049 | 0.059 | 0.107 |
| Prognostic, natural course growing | 0.049 | 0.046 | 0.063 | 0.052 | 0.053 |
| Prognostic, placebo response | 0.100 | 0.040 | 0.049 | 0.047 | 0.159 |
| Prognostic, baseline severity | 0.050 | 0.040 | 0.050 | 0.045 | 0.075 |

Table: Null rejection rates, 1,000 trials per cell. Eight of the 11 standard cells are shown (docs/56 Section 5.1, regime R3). The criteria are pooled rate within 0.046 to 0.054 and every cell at most 0.075.

F1's largest standard cell is the AR(1) curve at 0.062, within the cap and
1.7 MCSE above 0.05. Its $\kappa$ there is 0.94. F1 stays right-sized when
its assumed half-life is wrong. With true half-lives of 0 and 1 week and
the assumed value at 0.5 it rejects 0.049 and 0.061. Under Weibull decay it
rejects 0.046 and 0.045. No stress-test cell combined a prognostic pathway
with a wrong half-life in the original run. The extension of docs/57
added such cells (Section 3.9).

**Power cost.** Size-adjusted power at $c_{bm} = 0.30$ ($0.25$ in the CS
curve), $N = 70$ unless stated, 500 trials per cell, MCSE at most 0.022
(inspected, docs/56 Section 5.2, regime R3):

| Alternative cell | S | F1 | ES | G1 | G2 |
|---|---|---|---|---|---|
| AR(1) curve | 0.514 | 0.364 | 0.364 | 0.354 | 0.380 |
| CS curve | 0.554 | 0.522 | 0.662 | 0.546 | 0.528 |
| $N = 35$ | 0.222 | 0.192 | 0.206 | 0.214 | 0.218 |
| $N = 150$ | 0.828 | 0.748 | 0.704 | 0.752 | 0.754 |
| $t_{1/2} = 1$ week | 0.388 | 0.272 | 0.288 | 0.282 | 0.306 |
| 20% MAR dropout | 0.418 | 0.382 | 0.356 | 0.404 | 0.378 |
| Prognostic, natural course constant | (0.606) | 0.482 | 0.370 | 0.520 | 0.524 |
| Prognostic, natural course growing | 0.516 | 0.378 | 0.192 | 0.484 | 0.490 |
| Prognostic, placebo response | (0.652) | 0.446 | 0.498 | 0.428 | 0.424 |

Table: Size-adjusted power of S, F1, ES, G1 and G2, 500 trials per cell. Values in parentheses belong to analyses whose test is biased in that cell. Size adjustment corrects the level and not the bias (docs/56 Section 5.2, regime R3).

At the AR(1) reference cell F1 loses 29.2% of S's power (reproduced
2026-12-12 from 0.364 against 0.514). Over ten AR(1) alternative cells the
loss ranges from 9% to 30%. Under compound symmetry the loss is 5.8%
(0.522 against 0.554).

Docs/47 (lines 679 to 690, regime R4, T2) reads the rerun as follows. Over the
20 non-prognostic alternative cells with $c_{bm} > 0$, F1's power averages 83% of S's
in the stored run and 88% in the rerun. The typical deficit is therefore 17%
stored and 12% rerun. At the reference cell the rerun gives 0.448 against
0.504, a loss of 11%, and F1 rose by 0.084 ($z = 2.7$) while S moved by $-0.010$. Docs/47
judges the stored 29% larger than the typical deficit. It reads the excess as
plausibly Monte Carlo error in one cell of 500 trials (inferred). The two runs
are independent, so they cannot separate the change in the data-generating
process from chance. Under compound symmetry F1 is ahead of S in the rerun,
0.510 against 0.490 (stored 0.522 against 0.554). The set of analyses is the
same in both runs, so it is not a candidate cause. We report the figure we can reproduce and the reading of docs/47. We do not settle which cell value to carry forward.

The 0.2-week rerun T5 adds a third regime. D7 Section 3.7.6 gives the F1 deficit against S by regime in the next table. The values for T1 and T2 reproduce the docs/47 figures.

| Quantity | T1 (R3, stored) | T2 (R4, anchored) | T5 (0.2-week rerun) |
|---|---|---|---|
| Mean deficit over 20 non-prognostic cells | 16.9% | 12.3% | 12.5% |
| Deficit at the AR(1) reference cell, $c_{bm} = 0.30$ | 29.2% | 11.1% | 14.6% |

Table: F1 size-adjusted power deficit against S, 500 trials per cell, MCSE of a cell at most 0.022. The T5 trials are the T2 trials, so T5 is not an independent replicate of T2 (quoted from D7 Section 3.7.6, which reproduced the values from the stored replicates)

Over the three regimes the mean deficit lies between 12.3% and 16.9% and the reference-cell deficit between 11.1% and 29.2%. We do not say which regime a sample size calculation should take.

The cost comes from no longer using the baseline row as a clean observation of
the off-drug slope. None of the robust analyses reaches 0.80 on the grid at
$N = 70$. At $N = 150$, F1 reaches 0.748. A sample size calculation for F1 should state
the serial-correlation structure and the power deficit it assumes. The typical
deficit is 12% to 17% over the three regimes, and the stored reference cell
shows 29%.

**Worked example 1.** Docs/56 Section 4 fitted S and F1 to one simulated
trial of $N = 70$ with a biomarker correlated 0.3 with the natural course.
The true prognostic slope is $-0.3 \times 10 / 15.36 = -0.195$ per unit
(derived). The seed was 20261009. With no interaction ($c_{bm} = 0$) the
estimates of $\beta_{bm:D}$ were $-0.040$ for S and $-0.050$ for F1. The
CR2 p-values were 0.637 and 0.623 with 30.5 degrees of freedom. A single
trial cannot show S's bias, which is a fraction of a standard error at
$N = 70$. It shows as a doubled false-positive rate over many trials. A
second draw with $c_{bm} = 0.30$ gave $-0.296$ for S and $-0.224$ for F1
against a true $-0.156$ (inspected, docs/56 Section 4.3).

The same construct at $N = 2000$ shows the bias (inspected, docs/56 Section
4.4, one trial per case).

| Case | Analysis | $\hat\beta_{bm:D}$ | CR2 SE | Ratio to $s_{prog}$ | Target |
|---|---|---|---|---|---|
| $c_{bm} = 0$ | S | $-0.0565$ | 0.0150 | 0.289 | 0 |
| $c_{bm} = 0$ | F1 | $-0.0184$ | 0.0170 | 0.094 | 0 |
| $c_{bm} = 0.30$ | S | $-0.1908$ | 0.0140 | | $-0.156$ |
| $c_{bm} = 0.30$ | F1 | $-0.1464$ | 0.0156 | | $-0.156$ |

Table: Interaction estimate against its target, $N = 2000$, one trial per case (docs/56 Section 4.4, regime R3)

With no interaction S reports $-0.057$, 3.8 CR2 standard errors from zero.
Its ratio to the prognostic slope, 0.289, is close to the leak factor of
0.276 that CM computes for S's working covariance. F1's ratio, 0.094, is
close to its leak factor of 0.089. The 1,000 stored null trials at
$N = 70$ agree. The mean estimates are $-0.051$ for S, $-0.017$ for F1 and
0.002 for ES (inspected, docs/56 Section 4.4).

**When F1 does not apply.** The expectancy terms need within-participant
variation in expectancy. In a fully blinded crossover the expectancy is
constant, the terms are collinear with the intercept and the biomarker, and
every fit returns `NA`. Docs/64 found this for the CO preset of the paper
02 driver and used OL+BDC instead (inspected, docs/64). In such a design F1
is not identified and S or a crossover-specific analysis applies.

### 3.8 Alternatives to F1 and when to prefer them

Docs/56 Section 7 tabulated the alternatives. The table adds the pooled
size and the largest prognostic-cell size from stored output (inspected,
regime R3).

| Analysis | Prefer it when | Pooled size, worst prognostic cell | Power, AR(1) and CS reference | Caveat |
|---|---|---|---|---|
| F1 | the biomarker may be prognostic, which is the default | 0.051, 0.047 | 0.364, 0.522 | approximately unbiased for a constant prognostic pathway. Costs power under AR(1) |
| G1, G2 | as F1 with phase variances. Effectively equivalent | 0.049, 0.055 and 0.047, 0.062 | 0.354, 0.546 and 0.380, 0.528 | two more covariance parameters. G2 relies on the working covariance |
| ES | the prognostic pathway is constant after baseline and the data resemble CS | 0.048, 0.063 | 0.364, 0.662 | leaks an expectancy-scaled slope. Power 0.192 when the slope grows |
| S | independent evidence shows the biomarker is not prognostic | 0.048, 0.100 | 0.514, 0.554 | doubles its false-positive rate under natural-course or placebo pathways |
| R, published type | not recommended | 0.069, 0.159 | 0.398, 0.596 | liberal in standard and prognostic cells |
| F1A | not recommended | 0.057, 0.059 | 0.338, 0.446 | fails size through post-selection inference |

Table: Alternatives to F1 (docs/56 Section 7, regime R3)

We add three remarks. First, the choice of F1 over G2 was a tie broken by
the number of covariance parameters. If all alternative cells, prognostic
ones included, govern the choice, G1 and G2 lead F1 by about 0.05 in
largest shortfall (quoted, docs/56 Section 7 from docs/47). Either is a
defensible primary analysis. Second, report S as a sensitivity analysis. If
F1 and S agree, the conclusion does not depend on the constancy assumption.
If they disagree materially, the disagreement is evidence of a prognostic
association, and F1 is reported. Third, the coefficient of `bmc:De` is an
exploratory measure of a prognostic or expectancy-linked association. In
the single trial of the worked example it also took part of the predictive
signal ($-0.241$, CR2 SE 0.172), because the open-label visits are on drug.

**ES against F1.** Both pass every size screen. The head-to-head
comparison of docs/48 Section 3 gives ES a mean size-adjusted power of
0.352 against 0.341 over the 22 non-prognostic cells. Their maximin
shortfalls differ with the reference set. Measured against the best nominal
survivor in each cell, F1 has 0.242 and ES 0.278 on the non-prognostic
cells (inspected, docs/48 Section 3, `decision-maximin-ds-nosym-all14.csv`).
Measured against each other, ES has 0.046 and F1 0.140 on the
non-prognostic cells, and 0.186 and 0.140 on all cells. The ranking
depends on whether the prognostic alternatives count. We do not choose.

**The symmetry screen.** The protocol of docs/46 required power at $-c_{bm}$ to lie
within 2 MCSE of power at $+c_{bm}$. Docs/48 Section 4 showed that the identity is
exact in these cells. Reflecting the biomarker about its mean, $B^* = 2\mu_{bm} - B$, maps the
joint distribution at $+c_{bm}$ onto that at $-c_{bm}$. Every analysis uses the centered
biomarker linearly, so negating that column negates the two coefficients and
leaves every standard error, degree of freedom and p-value unchanged
(derived). The screen failed 9 of 22 tests by Monte Carlo error alone, because
the two cells were separately seeded. A rerun with fresh seeds and 1,000
trials per cell gave power of 0.363 and 0.367 for S in the CS construct ($\pm 0.20$).
In the AR(1) construct ($\pm 0.30$) it gave 0.447 and 0.481. The differences are 0.2
and 1.5 SE (inspected, docs/48 Section 4). In the stored run, dropping the
screen leaves ES, EA and F1 as the analyses that are nominal and robust, and
G1 and G2 after the post hoc runs. In the rerun EA fails the size screen
(pooled 0.0575 and 0.076 at $N = 35$ against the cap of 0.075), which leaves F1 and
ES (docs/47). The decision for F1 does not depend on the screen. CM holds the
algebra.

### 3.9 Choosing the half-life from the data

F1 fixes the assumed half-life. A reader can fairly ask why the analysis
should use a value that the data contradict. D8 treats half-life selection
in full. We report here what bears on the choice of the primary analysis.

**F1A fails size.** F1A fitted F1 at each assumed half-life in the grid 0,
0.25, 0.5, 1 and 2 weeks by maximum likelihood. It took the value with the
smallest AIC, refitted by REML and tested $\beta_{bm:D}$ with CR2 as if the
half-life had been fixed. The candidates share a parameter count, so the AIC
rule is the maximum-likelihood estimate of the half-life over the grid
(derived, CM as cited in docs/56). The likelihood includes the interaction
term. A value of the assumed half-life that aligns the exposure regressor
with chance biomarker structure raises the likelihood and the t-statistic
together. The test then ignores the choice (argued, docs/56 Section 6.1).

The paired stored results show the consequence. They use 10,999 null trials
of the 11 standard cells, with complete pairs (inspected, docs/56 Section
6.1, regime R3).

| Selected $t_{1/2}^a$ | Trials | F1 size | F1A size | Mean $\lvert t\rvert$, F1 | Mean $\lvert t\rvert$, F1A |
|---|---|---|---|---|---|
| 0 | 3,148 | 0.051 | 0.053 | 0.812 | 0.848 |
| 0.25 | 1,655 | 0.048 | 0.051 | 0.823 | 0.830 |
| 0.5 | 2,934 | 0.051 | 0.051 | 0.839 | 0.839 |
| 1 | 1,967 | 0.056 | 0.064 | 0.842 | 0.858 |
| 2 | 1,295 | 0.046 | 0.079 | 0.807 | 0.915 |
| All | 10,999 | 0.051 | 0.057 | 0.826 | 0.853 |

Table: F1A against F1 on the same null trials by the half-life F1A selected (docs/56 Section 6.1, regime R3)

When AIC moves the half-life away from 0.5 week, and especially to 2
weeks, F1A rejects more often than F1 on the same trials. F1A alone
rejected 135 trials and F1 alone 68. In the null cell with true half-life
1 week, 77% of selections were 1 or 2 weeks, and F1A rejected 0.073 against
0.061 for F1 (1,000 trials). The extension of docs/57 repeated the failure
on 12,000 fresh trials: pooled 0.060 and 0.077 under MAR dropout (inspected, docs/57 Section 8.2, regime R4, X57).

AIC identifies the half-life coarsely. It picked 0 in 87% of null trials when
the truth was 0, and 1 or 2 weeks in 77% when the truth was 1 week. It picked
the true 0.5 week in 38% of the null trials of the base cell. It picked 1 or 2
weeks in 85% of the compound-symmetry curve's null trials (inspected, docs/56
Section 6.1). A Hybrid trial carries little information about the half-life.

**F1A0 and F1A0B.** F1A0 chooses the assumed half-life by AIC on F1 without
the interaction term, then refits with the interaction and tests with CR2.
F1A0B calibrates the test by a parametric bootstrap from the null model that
repeats the selection in every resample. In the extension of docs/57 on 12,000
null trials, F1A0 rejected 0.053 and F1A0B rejected 0.050, with at most 0.063
in one non-prognostic cell and 0.071 in the prognostic-baseline cell. F1 at
0.5 week rejected 0.053 and F1 at 0.2 week rejected 0.050 (inspected, docs/57
Section 8.2, regime R4, X57). The bootstrap figures are warp-speed estimates
with one resample per trial, pooled within a cell. Their MCSE is 0.0097 to
0.0112 per cell for a rate near 0.05 at 1,000 trials, against the binomial
0.0069. A real analysis needs about 999 resamples per trial. Every bootstrap
arm reached 0.067 to 0.077 in the prognostic-baseline cell, where F1 itself
rejects 0.057. Docs/57 Section 8.5 attributes to Monte Carlo error and not to
a failure of the null model. We did not read Section 8.5 in full and cite it
as quoted.

**The two power comparisons.** Decision 2 of docs/96 asks us to report the
power of F1A0B against F1 by cell, with $N$ and replicate counts. It also asks
us to state that the two results have not been reconciled. We claim neither a
general gain nor its absence. The table sets them side by side. The two
sources differ in construct, in the half-life of F1, in the metric and in
design, so the columns do not describe the same experiment.

| Cell | docs/57: F1 | docs/57: F1A0B | docs/64: F1 | docs/64: F1A0B |
|---|---|---|---|---|
| Base, true $t_{1/2} = 0.5$, $c_{bm} = 0.30$ | 0.438 | 0.464 | | |
| Hybrid, $t_{1/2} = 0.5$, $c_{bm} = 0.25$ | | | 0.513 | 0.477 |
| Hybrid, $t_{1/2} = 0.5$, $c_{bm} = 0.45$ | | | 0.950 | 0.944 |
| OL+BDC, $c_{bm} = 0.45$ | | | 0.849 | 0.844 |
| $t_{1/2} = 0$, $c_{bm} = 0.30$ | 0.488 | 0.550 | | |
| $t_{1/2} = 0$, $c_{bm} = 0.45$ | 0.830 | 0.868 | | |
| $t_{1/2} = 1$, $c_{bm} = 0.30$ | 0.282 | 0.264 | | |
| $t_{1/2} = 1$, $c_{bm} = 0.45$ | 0.564 | 0.584 | | |
| $t_{1/2} = 2$, $c_{bm} = 0.30$ | 0.188 | 0.218 | | |
| $t_{1/2} = 2$, $c_{bm} = 0.45$ | 0.352 | 0.500 | | |
| $t_{1/2} = 2$, $c_{bm} = 0.25$ | | | 0.193 | 0.269 |
| Decay shape misspecified, Weibull $k = 2$, $c_{bm} = 0.25$ | | | 0.629 | 0.615 |
| Mean moderation, $c_{bm} = 0.25$ | | | 0.614 | 0.561 |
| Mean over 26 non-prognostic cells | 0.388 | 0.395 | | |

Table: Power of F1 and F1A0B. The docs/57 columns are size-adjusted power at $N = 70$ with 500 trials per cell, MCSE at most 0.022, F1 at 0.5 week, regime R4 (X57). The docs/64 columns are raw rejection rates with 500 replicates per cell and MCSE about 0.022 near 0.5 and 0.019 near 0.2, with F1 at 0.2 week, in the paper 02 driver on the refined-process DGP (docs/64, regime not matched to R4, called X64 in D10). The F1A0B of docs/64 uses one bootstrap resample per replicate.
Docs/57 reports a gain at the true half-life of 2 weeks and $c_{bm} =
0.45$ (0.500 against 0.352) and at the true half-life of 0 with $c_{bm} =
0.30$ (0.550 against 0.488). It reports 0.395 against 0.388 as the mean
over 26 cells. F1A0B was ahead of F1 in 9 of 12 and behind in 3 of the
significant paired McNemar comparisons. F1A0B has the maximin shortfall
0.076 against F1's 0.148, but the sources note that differences below 0.04
are not resolved (argued, docs/57 Section 8.3). Docs/64 reports a gain
of 7.6 points at the true half-life of 2 weeks (0.193 against 0.269).
It reports the larger F1 against F1A gap of 9.8 points as about 5 MCSE.
It finds no gain in the other cells. Against F1, F1A0B is lower by 3.6
points at $c_{bm} = 0.25$ in Hybrid (0.513 against 0.477, under 2 MCSE). It is lower by 5.3 points under mean moderation (0.614 against 0.561, about 2.4 MCSE). Against F1A the mean-moderation gap is 6.1 points. Its
own interpretation states that F1A0B has no advantage over F1 at the
designs and effect sizes it checked, apart from the half-life
misspecification cell (inspected, docs/64).

Two facts follow. The text of CLAUDE.md, which says docs/64 found no
advantage, omits the half-life misspecification cell in which docs/64 does
find a gain. The two sources agree that a gain, where one exists, appears
where the fixed half-life is far from the truth. They differ at
$t_{1/2} = 0$ and in the cells at the base half-life. They differ in the
construct, so we do not reconcile them.

**What we state.** F1A0B is provisional. It is the primary data-driven
candidate of docs/57 Section 7.2. F1 at a fixed half-life is the validated
fallback. In either case the trial report gives the data's own estimate of
the half-life with a profile-likelihood interval and says that a Hybrid
trial carries little information about it.

### 3.10 The baseline row in the ladder of paper 02

Docs/77 and docs/86 ask a different question from the stress test. They
take the analysis A4 that paper 02 recommends and add one outcome row per
patient at baseline. We call the result A4b. The question is whether power,
size and the estimate change when nothing else changes. Docs/87 reviews the
case for recommending A4b in paper 02. We use only the evidence of docs/87
and not its decision framing, which belongs to paper 02. We report the
status as found.

**Definitions.** A4 chooses the assumed half-life by ML-AIC over 0.25,
0.5, 1 and 2 weeks on the model without the interaction. It refits by REML
and tests with CR2 and Satterthwaite degrees of freedom. The model has a
patient random intercept and `corCAR1` residuals. It has no expectancy term.
A4b adds the row $Y = \mathrm{BL}$ with $t = 0$ and $D_b = D_{bc} = L =
t_{sd} = D_e = 0$. The row enters the half-life selection and the final
fit. A4b is not F1, because A4b has no expectancy terms and F1 does. It is
also not the published analysis, which includes the row and the expectancy
term (docs/87 Section 2.4). The rule set before the run was that A4b is
superior in a family if its paired power gain is positive and its size is
no worse. Docs/87 notes that it found no artifact to confirm the timing.

**Design.** Docs/77 used the 30 cells of job 27 under parameter set 1,
Hendrickson et al.'s values. The cells cover CO, Hybrid and OL+BDC, $N$ of
35 and 70, $c_{bm}$ of 0, 0.30 and 0.45 at $t_{1/2} = 1$ week and
$t_{1/2} \in \{0, 0.5\}$ at $c_{bm} = 0.45$. They have separable AR(1) at
$\rho = 0.7$, complete data, a predictive-only biomarker and 500
replicates per cell. Docs/86 extended this to 92 cells and 47,000 trials
across five scenario families. The sources do not state the carryover form
or the allocation, so we label them regime R5. The guard that the plain
refits reproduce the stored estimates within $10^{-4}$ passed in all 15,000
trials of docs/77 and in 46,996 of 47,000 trials of docs/86. The four
exceptions are $N = 35$ trials where the AIC choice flipped between close
candidates.

**Results with a noise-free baseline.** The simulated baseline row equals
the patient's latent level $\mathrm{BL}_i$. It has no visit-level noise. We
call it noise-free. Docs/87 first called it exact.

| Family | Scenario | Size A4 | Size A4b | Power A4 | Power A4b | Gain (SE) |
|---|---|---|---|---|---|---|
| 1 | Base grid | 0.051 | 0.052 | 0.372 | 0.543 | +0.171 (0.008) |
| 2 | Misspecified half-life and shape | 0.055 | 0.048 | 0.222 | 0.291 | +0.068 (0.008) |
| 3 | Serial correlation | 0.044 | 0.044 | 0.434 | 0.475 | +0.041 (0.009) |
| 4 | Patient-level dropout | 0.042 | 0.040 | 0.507 | 0.631 | +0.125 (0.010) |
| 5 | Patient slope | 0.042 | 0.043 | 0.737 | 0.837 | +0.100 (0.011) |

Table: Size and power of A4 and A4b by family. Size pools the null cells and power pools the reference alternative. The gain is paired on the trial, with 47,000 trials over 92 cells (docs/86 Table 1, regime R5)

On the base grid the pooled size was 0.051 for A4 and 0.052 for A4b with a
paired difference of +0.001 (SE 0.004). The power gain was positive in
every one of the 24 alternative cells, ranging from 0.040 to 0.293 with a
mean of 0.124 (paired SE 0.005). It was largest in OL+BDC. Across the 57
alternative cells of docs/86, 52 gained more than 2 paired SE and none lost
(inspected, docs/77 Section 3, docs/86 Section 2).

A4b also improved the estimate. At $c_{bm} = 0.45$ the target is $\theta = -c_{bm}\sigma_{BR} = -3.6$. The oracle analysis
with the true half-life is unbiased with and without the row. For A4 the row
roughly halves or removes the bias left by half-life selection. At $t_{1/2} = 1$ week
the bias falls from $-0.204$ to $+0.042$ and the empirical SD falls from 2.746 to 1.756.
The ratio of mean SE to SD rises from 0.86 to 0.93 (inspected, docs/77 Section
4). With the row, A4b reaches 0.544 against 0.548 for the oracle with the row,
and leads the binary-indicator analysis with the row by 5.9 points (SE 0.6).
Without the row A4 led the binary analysis by about 2 points (docs/77).

**Why the gain is an upper bound.** In the data-generating process each
outcome is $Y_{it} = \mathrm{BL}_i - (TV_{it} + PB_{it} + BR_{it})$ and the
baseline row records $\mathrm{BL}_i$ with none of the visit-level noise. A
real baseline is a measurement $Y_{i0} = \mathrm{BL}_i + e_i$, with error
of the order of the error at any visit. Docs/86 Section 3 gives a verbal
account. We note that its information argument is approximate, because it
ignores the covariance between visits. The sources did not compute it from
the covariance matrix.

Docs/86 Section 4 replaced the baseline with $\mathrm{BL} + e$, where $e = m\, s_{visit}\, z$. Here $z$ is
standard normal drawn once per trial. The term $s_{visit}$ is the SD of the
visit-level deviations in that trial (mean 16.3). The multiple $m$ was 0.5, 1
and 1.5.

| Family | Power A4 | $m = 0$ | $m = 0.5$ | $m = 1$ | $m = 1.5$ |
|---|---|---|---|---|---|
| 1 Base grid | 0.372 | +0.171 | +0.132 | +0.066 | $-0.012$ |
| 2 Misspecified decay | 0.222 | +0.068 | +0.054 | +0.026 | $-0.011$ |
| 3 Serial correlation | 0.434 | +0.041 | +0.023 | $-0.030$ | $-0.083$ |
| 4 Dropout | 0.507 | +0.125 | +0.109 | +0.060 | $-0.001$ |
| 5 Patient slope | 0.737 | +0.100 | +0.074 | +0.015 | $-0.065$ |

Table: Power of A4b minus power of A4 at the reference alternative, paired, by baseline-noise multiple $m$. The paired SE is 0.008 to 0.013 (docs/86 Table 2, regime R5)

At $m = 1$ A4b keeps about a third to a half of the noise-free gain in families 1,
2 and 4. It keeps little in family 5. It loses 0.030 in family 3, which is
about 2.7 SE. At $\rho = 0.9$ separately, the noise-free baseline adds 0.007 at $N = 35$ and
0.012 at $N = 70$. A baseline with $m = 1.5$ costs 0.111 and 0.180 (500 replicates per
cell, cell-level MCSE about 0.02, docs/87 Section 3.2). The multiple $m$ is
not an instrument error. It is independent of every visit and scaled to the
visit SD. Docs/87 Section 4 withdrew its translation of $m$ into a
reliability.

**Where the gain comes from.** Docs/87 Section 3.9 fitted two variants on
the 47,000 trials. A4bs frees the biomarker main effect at baseline with
`bm:bl0`. A4c enters baseline as a covariate and adds no row. The guard
matched in 1,840 of 1,840 trials. Differences from A4 at the reference
alternative were as follows.

| Family | A4b | A4bs | A4c |
|---|---|---|---|
| 1 | +0.171 | +0.003 | +0.005 |
| 2 | +0.068 | $-0.012$ | 0.000 |
| 3 | +0.041 | $-0.013$ | $-0.003$ |
| 4 | +0.125 | $-0.010$ | +0.006 |
| 5 | +0.100 | $-0.032$ | $-0.007$ |

Table: Power minus the power of A4 with a noise-free baseline. The SEs of the A4bs and A4c differences are 0.002 to 0.007 and those of A4b are 0.008 to 0.011 (docs/87 Table 3b, regime R5)

Freeing the biomarker at baseline removes the gain, and the covariate form
gives none. The gain of A4b therefore appears to come from the restriction
that the biomarker has the same main effect at baseline as at later visits.
That is the constancy assumption of Section 3.5. It holds in the simulation
by construction. Whether it holds in a real trial is an assumption that the
simulation cannot test. Docs/87 states that the mechanism is inferred from
the contrast of A4b with A4bs and from docs/45 Section 6, and that no
further experiment isolated it. We note one consequence that no source
states. F1 frees the baseline slope through the expectancy terms. If the
mechanism holds, F1 does not carry the baseline-row gain, and the cost of F1
against S in Section 3.7 is the same quantity seen from the other side. We
did not test this link, and we label it inferred.

**Further checks.** Four runs of docs/87 examine departures.

- *Persistent natural-course deviation (Section 3.10 of docs/87, gxn1 DGP,
  300 trials per cell).* With 80% to 90% of the natural-course and
  placebo-belief variance fixed per patient, A4b and A4bs lost 5 to 10
  points against A4. The covariate form stayed within 0.01 of A4. The
  losses at $f = 0.9$ were 2 to 4 SE and at $f = 0.8$ with $N = 70$ about 2
  SE. The pattern was not monotone. Docs/87 Section 3.12 repeated the
  Gompertz control and found smaller losses, about $-0.04$ at $f = 0.9$,
  which are within sampling error of the first run. We regard the effect as
  supportive and not decisive. The gxn1 power level of 0.15 to 0.60 is not
  comparable with the ladder runs.
- *Titrated drug response (docs/87 Section 3.11).* With a 2-week or 5-week
  dose ramp A4b was at least as powerful as A4 in all eight cells. The
  largest gain was +0.107 for the 5-week ramp at $N = 70$. The replication
  without persistence gave +0.030 and +0.040 for the same cells. Docs/87
  regards the larger values as partly sampling noise.
- *The ladder with the row (docs/87 Section 3.13).* A0b to A4b, run on the
  same 47,000 trials, kept size at 0.035 to 0.054 for A2b to A4b. A0b stayed
  liberal at 0.057 to 0.097. A1b was conservative at 0.031 to 0.045. The
  ordering of A3b and A4b over A2b held in family 1, with margins of 0.062
  and 0.057, and shrank to within 0.02 in families 3 to 5. Docs/87 Section
  3.14 repeated the ladder in four extension studies with 500 trials per
  cell. The text of docs/87 gives size of 0.046 to 0.053 for A2b to A4b. Its Table 3g gives 0.044 for A4b in the natural-course study, and we did not resolve the difference.
- *A generated baseline (docs/87 Section 4, Table 4a).* The baseline was
  generated as a visit, off drug at week 0. The reduced run used the Hybrid
  design, $N = 70$, $t_{1/2} = 0.5$, $c_{bm} = 0.30$ and 1,000 trials per cell. The gain over A4 was
  +0.040, +0.073 and +0.041 with BR active at baseline, against +0.108, +0.080
  and $-0.002$ with the noise-free row, at $\rho$ of 0.5, 0.7 and 0.9. The SEs were
  about 0.012. The gain therefore survives at $\rho = 0.9$ when the baseline correlates
  with visit 1. The run covers one design and one $N$, a predictive-only
  biomarker and the shared biomarker effect at baseline.

**Status as found.** Docs/87 recommends option D. Run four checks, then make
A4b the recommended analysis for a trial with a pre-exposure baseline
assessment, and keep A4 for a trial without one. If paper 02 goes out first,
docs/87 supplies the wording of option B, which reports A4b as a conditional
sensitivity analysis. The four checks are, in order, a full generated baseline
visit, a separate baseline variance with a harsher baseline, the evidence
standard of paper 02, and a prognostic biomarker. The evidence standard
includes the second parameter set and the large-$N$ size cells. A reduced form
of check 1 is done. Checks 2 to 4 are open. Docs/87 Section 5 lists the
manuscript changes that the substitution would require.

Other documents show that the question is not settled project-wide. The
manuscript plan docs/97 takes A4b as the default analysis and says that paper
02 recommends it. The M2 outline docs/98 says that no fit in paper 10 includes
a baseline row. It also says that M2 is not publishable as calibration of the
recommended analysis until A4b is fitted. The plan docs/96 Section 7 decided
that F1 at 0.2 week is the recommended analysis and that papers using A4b
receive the label map. We found no decision note that reconciles F1 and A4b.
We therefore do not recommend A4b in D6. We report both and list the conflict
in Section 7. The relation between the two analyses is partly settled by the
sources. A4b assumes constancy and is untested under a prognostic biomarker.
F1 does not assume constancy and costs power when the biomarker is predictive.

### 3.11 Superseded analyses

One table collects the analyses that earlier documents recommended or
that earlier simulation used as primary, with the reason for rejection. The
numbers are the reasons. The regime is the regime of the evidence that
rejected the analysis.

| Analysis | Recommended or used in | Reason rejected | Evidence, with replicates | Regime |
|---|---|---|---|---|
| Published analysis, `lmer`, random intercept, binary $D_{it}$, baseline row (`cs-Satt`, R) | Hendrickson et al. | liberal under serial correlation and under prognostic biomarkers | null size 0.15 to 0.16 in the crossover under AR(1), 500 replicates. Pooled 0.069 in 11 stress cells, 0.081 at $N = 35$ and 0.159 in the placebo cell, 1,000 trials | R1, R3 |
| Baseline as covariate, unstructured MMRM | docs/41 Section 8 | no efficiency gain for the interaction. Largest maximin shortfall of the survivors, 0.318 for its nearest relative EA, in the 14-analysis screen | contrast variance 44.13 with and without conditioning. Maximin shortfall quoted from docs/46 | derived, R3 |
| Row-coded unstructured MMRM with Kenward-Roger and $D_{bc,it}$ at 0.5 week (`us-KR`, analysis A) | docs/45 Sections 1 and 9 | failed strict size and the prognostic cells | pooled 0.057, 0.087 at $N = 35$. 0.195 to 0.416 in three prognostic null cells, 1,000 trials | R3 |
| `us-Satt`, `us-CR2` | docs/45 | liberal | mean size 0.090 and 0.086, 500 replicates per cell | R1 |
| `cs-KR`, `csh-KR`, `cs-Satt` | docs/45 Section 9.4 | Kenward-Roger does not repair a misspecified working covariance | mean 0.079 and 0.073. 0.158 in the crossover under AR(1) | R1 |
| `sp_exp` with model-based inference | docs/45 | conservative and loses power | mean size 0.042. Power falls by a third in Hybrid and half in the crossover under CS data | R1 |
| Flexible time (spline, visit) with the random intercept or Kenward-Roger | docs/42 Section 8 recommendation 2, withdrawn | size excess in Hybrid under carryover | 0.075 and 0.080 against 0.056 for linear time, 1,000 null trials. 0.070 to 0.072 in docs/45 with 500 | R2, R1 |
| S, the strawman | docs/46 | doubles the false-positive rate under natural-course and placebo pathways | 0.099 and 0.100, 1,000 trials | R3 |
| DS, S with AIC half-life | docs/46 | same, and post-selection inference | 0.115 and 0.112 | R3 |
| C1, C2, A (phase variances or unstructured covariance, shared slope) | docs/46 | up-weight the baseline row, so the leak grows | C1 0.382, A 0.416 in the natural-course cell | R3 |
| EA (unstructured, baseline slope freed) | docs/46 | not rejected for leakage. Fails the size screen in the rerun | null 0.049, 0.057, 0.050 in the prognostic cells (stored). Pooled 0.0575 and 0.076 at $N = 35$ (rerun) | R3, R4 |
| F2, S plus `bmc:t` | docs/48 | repairs only the growing natural-course case | 0.090 and 0.098 in the constant and placebo cells | R3 |
| F1A, F1 with AIC half-life | docs/56 Section 6.1 | post-selection inference | 0.057 pooled and 0.073 at true half-life 1 in the stress test. 0.060 pooled and 0.077 under MAR dropout in the extension, 12,000 trials | R3, R4 |
| $D_{bc,it}$ without the pre-exposure guard | manuscript 02 first driver | placebo-first participants coded fully exposed | crossover power 0.484 against 0.744 under CS and 0.256 against 0.552 under C07, 250 replicates | R1 |
| Strict RM-ANOVA with a dichotomized biomarker | docs/26 as a sensitivity comparator | lower-power reduction, not invalid | continuous biomarker raises power by 0.08 to 0.21, quoted from paper 08 | quoted |

Table: Superseded analyses and the reason each was rejected

Four remarks qualify the table. First, a row is superseded because a
later source rejected it with evidence, not because it was wrong at the
time. Docs/41 was written before the stress test existed. Second, ES, G1
and G2 are not rejected. They remain alternatives (Section 3.8). Third,
the status of A4 without the baseline row is not in the table. Section 3.10
leaves it unresolved. Fourth, the shared-slope analyses S, DS and R passed
every null cell of the covariance study. Those cells contained no
prognostic biomarker, so the cells could not have rejected them.

### 3.12 The decomposition and its two-component reductions

Docs/31 Part V reports two reductions of the three-component data-generating
process. One drops placebo belief (paper 13) and the other drops natural
history (paper 14). They bear on the analysis model because both keep the
same analysis and change the generator. We state what carries over.

**The omitted-variable identity.** By linearity of covariance the lumped
biomarker-by-treatment slope is $\beta^{lumped}_{bm} = \beta^{BR}_{bm} +
w_{PB}\beta^{PB}_{bm} + w_{TV}\beta^{TV}_{bm}$, with design-dependent weights
$w_{PB}$ and $w_{TV}$ (derived in paper 06, as cited in docs/31 Section 11.1).
The displacement lies in the probability limit and a larger trial converges
on the same biased value. The identity is the general form of Section 3.5.

**Paper 06 results** (docs/31 Section 11.3, as quoted from paper 06). Study A
used 1,000 alternative and 5,000 null replicates per cell with the biomarker
coupled to BR only. The one-component analysis was essentially unbiased across
the grid. The mean absolute bias was 0.016 at $N = 35$ and 0.006 at $N = 300$ against a
true $-2.25$. Null rejection was 0.031 to 0.056. The phase-augmented analysis
reduced no bias and had power 0.35 against 0.59 at $N = 35$. Under an
uncontaminated biomarker decomposition is dominated.

Study B used a balanced-placebo design with $N \in \{70, 150\}$ and 1,000
replicates per cell.

| $c_{bm,PB}$ | $N$ | One-component | Decomposition | Gap |
|---|---|---|---|---|
| 0.0 | 70 | 0.85 | 0.66 | +0.19 |
| 0.1 | 70 | 0.78 | 0.67 | +0.11 |
| 0.2 | 70 | 0.74 | 0.69 | +0.05 |
| 0.3 | 70 | 0.64 | 0.67 | $-0.03$ |
| 0.0 | 150 | 0.99 | 0.93 | +0.07 |
| 0.3 | 150 | 0.93 | 0.93 | $-0.00$ |

Table: Power of the one-component and the decomposition analyses on the balanced-placebo design, 1,000 replicates per cell, paired SE of the gap at most 0.014 (docs/31 Section 11.3, quoted from paper 06, balanced-placebo design)

On the standard Hybrid design the drug-state and belief contrasts are
collinear, with an analysis-stage correlation of about $+0.6$. The
belief-covariate, blinded-stratum and Gompertz-basis decompositions then fail
to recover the pharmacological slope, no better than the one-component
analysis. A balanced-placebo design lowers that correlation to about $-0.66$. The
belief-covariate decomposition then returns the unbiased slope, with bias $-0.022$,
$+0.008$, $+0.021$ and $-0.026$ at $N = 150$ (MCSE about 0.02, coverage 0.94 to 0.96). The
one-component bias reaches $+0.16$, $+0.34$ and $+0.48$ with coverage down to 0.86. These
are the quoted values of docs/31, which we did not recheck.

The relation to F1 is as follows. The stress test of docs/46 added biomarker
links to the natural course, the placebo response and the baseline level.
Docs/31 Section 18.1 states that no biomarker-TV coupling parameter exists in
the software, and its search covered `R/`, `implementations/` and `analysis/scripts/`. That statement is out
of date. The package now has an optional `c.bm.tv` argument. An absent or zero value
leaves the matrix unchanged (inspected, `R/generateData.R` lines 33 and 482 to 490). The
stress-test driver uses a TV coupling (`c_tv`). F1 handles the placebo pathway
exactly and the natural-course pathway approximately (Section 3.7). A full
decomposition for the analysis model would need a balanced-placebo design. We
do not recommend it for the Hybrid design.

**Two reductions.** Papers 13 and 14 reduce the $26 \times 26$ correlation
matrix to $18 \times 18$ by dropping PB or TV. Docs/31 Section 18 compares
them on four axes and finds them split two and two. Dropping TV is safe
under every parameter setting of the software and removes nothing from the
design structure. Dropping PB gives a model better matched to the analysis
that is fitted and more familiar to the N-of-1 community. The expectancy
weight becomes inert when PB is removed, and a flattened model, with the
Gompertz maximum set to zero, retains the blinding contrast. Docs/31 Section
19 records that paper 14 does what Part I warned against in a psychiatric
indication. The model is a methodological device and not a model of PTSD.
Neither reduction should be used for clinical modeling.

**The ceiling and the reductions.** The positive-definiteness ceiling on
$c_{bm}$ is a Schur complement on the biomarker row (derived, Section
A.5). Docs/31 Section 20 reports that the ceiling falls from about 0.81 at
four occasions to 0.58 at twelve (quoted). We derive no link between the
ceiling and the choice of reduction, and we omit the gain that docs/31
quotes for it. This result belongs to D4 and we keep the ceiling here
because docs/31 Section 20 places it with the reductions.

### 3.13 The classical RM-ANOVA analysis

The strict classical repeated-measures ANOVA is a reduction of the
mixed-model analysis and not a competing method. It requires a dichotomized
biomarker, balanced data, equal spacing and the sphericity assumption. For
a $2 \times 2$ split-plot with two biomarker strata and two phases it equals
a two-sample t-test on the within-participant treatment differences, with
$2(n-1)$ degrees of freedom. The test stays exact under any
within-participant covariance once each phase is reduced to its mean.
The annex (Section A.6) states the model with the condition effect
$\vartheta_j$.

The practical use is a planned sensitivity comparator. We would report it
beside the primary analysis and expect the two p-values to lie in the same
order of magnitude. Substantial divergence shows that the dichotomization, the
pre-averaging or the binary phase indicator is doing meaningful work. Docs/26
quotes paper 08 for the cost of dichotomizing. Replacing the dichotomized
biomarker with the continuous one raised power by 0.08 to 0.21 across its
sample sizes. The further step to the full mixed model added at most 0.04. We
read that from the abstract and did not check it.

Two earlier statements were withdrawn by docs/26. The 13% and 17% Type I
error figures from docs/06 belong to a random-intercept mixed model and not
to the RM-ANOVA F test. A median-split power penalty of 30% to 50% had no
script behind it. Docs/26 states that strict RM-ANOVA has no carryover model
and inherits the attenuation of the binary indicator. At $t_{1/2} = 1$ week
the binary indicator attenuates $\hat\beta_{bm:D}$ by 30% to 34% in Hybrid.
It attenuates the estimate by 40% to 42% in OL+BDC. Both figures are for
covariance moderation at $N = 70$ with 500 replicates per cell (inspected for the estimate, argued for RM-ANOVA, docs/26
Section 8).

## 4. Limitations where they apply

We list the limitations that bear on the whole document. Each section above
states its own.

- **One construct.** Every F1 result uses the published component structure
  with the stress-test parameters. We did not rerun F1 under the 0.2-week
  policy. The 0.2-week rerun T5 of D7 used the driver grid and not the policy
  grid, and we quote its values.
- **Exploratory selection.** The criteria of docs/46 were amended twice as
  results came in. The selection of F1 is not confirmatory.
- **One effect size per prognostic form.** All prognostic couplings were
  simulated at 0.3, one pathway at a time. Larger couplings, combined
  pathways and a prognostic pathway with a wrong half-life were not run in
  the original stress test. The strength-0.6 cells of later work produced
  non-positive-definite matrices that were silently repaired. Docs/64
  reports that the repair attenuated the generated contrast by 33% to 45%
  in those cells. Those cells are not evidence about the analyses.
- **Stored regimes.** R1 and R3 used recursive carryover and fixed
  allocation. The anchored rerun of the main pass moved size by at most
  0.004 and power by at most 0.028 size-adjusted. The follow-up and
  exposure passes of docs/45 were cancelled under anchored carryover. We do
  not know that their conclusions hold.
- **Gaussian outcome and one design family.** The construct is multivariate
  normal. A skewed or bounded outcome, or a biomarker that acts on the rate
  of response, is outside the evidence. Only the Hybrid design was stressed
  for F1. The crossover adds no F1 evidence, because F1 is not identified
  there.
- **Missing data.** The stress test included 20% MCAR and MAR dropout of
  participants, with F1 rejecting 0.051 and 0.044. Kenward-Roger with the
  unstructured covariance was not tested with missing visits at smaller
  samples.
- **Small samples.** The Satterthwaite degrees of freedom for $\beta_{bm:D}$
  were 20.5 to 30.5 at $N = 70$. CR2 is slightly small at $N = 70$ in the
  AR(1) curve cell, where F1's $\kappa$ is 0.94 and size 0.062.
- **Baseline noise.** All baseline-row gains depend on a baseline with no
  visit-level noise. Section 3.10 gives the scope.
- **The mechanism of the row-coding gain** is established empirically and not
  derived.
- **Mechanisms are argued, not tested.** This applies to the weighting
  account of the leak, to the CR2 failure with the unstructured covariance,
  and to the flexible-time size excess.

## 5. Mathematical annex

The annex states only what CM lacks. CM is the reference for the baseline
propositions, the exact split of the baseline-row cost, the leak formulas,
the partitioning results and the sign symmetry. We cite CM by section
title. Equation labels are those quoted in docs/56.

### A.1 The cluster-robust variance and CR2

For participant $i$ let $X_i$ be the design matrix, $\hat V_i$ the fitted
working covariance and $\hat\varepsilon_i$ the residual vector. The sandwich
variance of the fixed effects is

$$
\widehat{\mathrm{Var}}(\hat{\boldsymbol\beta}) =
\Big(\sum_i X_i' \hat V_i^{-1} X_i\Big)^{-1}
\Big(\sum_i X_i' \hat V_i^{-1} \hat\varepsilon_i \hat\varepsilon_i'
\hat V_i^{-1} X_i\Big)
\Big(\sum_i X_i' \hat V_i^{-1} X_i\Big)^{-1}
$$

(CM, eq:sandwich, quoted in docs/56 Section 3.5). CR2 replaces
$\hat\varepsilon_i$ by $(I - H_{ii})^{-1/2}\hat\varepsilon_i$, where $H_{ii}$
is the $i$-th diagonal block of the hat matrix of the working model (Bell
and McCaffrey, 2002). The estimator is exactly unbiased when the working
model is correct. The degrees of freedom match the first two moments of the
CR2 variance to a scaled $\chi^2$ and equal

$$
\nu = \frac{\big(\sum_g \ell_g\big)^2}{\sum_g \ell_g^2},
$$

with terms $\ell_g$ given in CM, eq:cr2-df (Pustejovsky and Tipton, 2018).
In `clubSandwich` the call is `coef_test(fit, vcov = 'CR2', test =
'Satterthwaite')`. The interval call is `conf_int(fit, vcov = 'CR2', level
= 0.95)`. D9 holds the full recipe and the R code of docs/56 Section 8. We
state its six steps here. Fix the assumed half-life before unblinding.
Build the exposure indicator with the pre-exposure guard and check that
no participant who starts on placebo is coded exposed. Center the
biomarker at its baseline mean and do not dichotomize it. Fit the F1 mean
model with the working covariance by REML. Test with CR2 and Satterthwaite
degrees of freedom, clustered on participant. Report the estimate per unit
and per SD of the biomarker with its CR2 standard error, degrees of freedom,
p-value and 95% interval. Add the coefficient of `bmc:De`, S and ES as
sensitivity analyses, F1 over the half-life grid and the data's own
estimate of the half-life.

### A.2 Kenward-Roger against CR2 in the crossover

Let the crossover contrast compare two blocks of $k$ visits. Let $\bar r_w$
be the average correlation among the $k(k-1)/2$ pairs inside a block and
$\bar r_b$ the average between blocks. In units of the per-visit variance,
the true variance of the difference of block means is

$$
V_{true} = \frac{2\{1 + (k-1)\bar r_w\}}{k} - 2\bar r_b .
$$

A compound-symmetry fit estimates one correlation $\bar r$ over all pairs
and gives $V_{cs} = 2(1 - \bar r)/k$. The ratio of standard errors is
$\kappa = \sqrt{V_{cs}/V_{true}}$. With $k = 4$, $\bar r_w = 0.272$,
$\bar r_b = 0.069$ and $\bar r = 0.156$ the values are $V_{true} = 0.770$,
$V_{cs} = 0.422$ and $\kappa = 0.740$ (reproduced 2026-12-12). The
derivation ignores the baseline row, the time term and the cross-component
structure. Its agreement with the observed 0.73 to 0.75 is approximate.

### A.3 The prognostic leak in a weighted projection

Under working independence with binary $D_{it}$, the weighted least squares
fit of four slopes to four groups of rows gives the limits of Section 3.5
and Section 3.7. With group weights $n_v$ for $v = 0, 1, 2, 3$,
$1 - f = n_0/(n_0 + n_3)$ for S, and the F1 limit is
$s_{prog}(1/n_3 - 1/n_2)/\sum_v 1/n_v$. The equal-weight condition $n_2 =
n_3$ makes the F1 limit zero. For the Hybrid counts 70, 140, 176 and 244
the factors are 0.2229 and $-0.0507$ (reproduced 2026-12-12). Under a
correlated working covariance the factors change, and CM tabulates them
(tab:bp-leak and tab:invd-leakC, quoted).

### A.4 The baseline propositions, summarized

We state the five results of docs/41 and refer to CM for proofs. Write
$\mathbf Y_i = (Y_{i0}, \mathbf Y_{ip}')'$ with covariance blocks
$\sigma_{00}$, $\boldsymbol\sigma_{p0}$ and $\Sigma_{pp}$. Proposition 1
gives the conditional model with slopes $\boldsymbol\beta_{BL} =
\boldsymbol\sigma_{p0}/\sigma_{00}$. Proposition 2 gives the variance
reduction $Q = \sigma_{00}(\mathbf a'\boldsymbol\beta_{BL})^2$ for a contrast
with $\sum_t a_t = 0$. Proposition 3 gives the three single-visit variances
$\sigma_{tt}$, $\sigma_{tt} + \sigma_{00} - 2\sigma_{t0}$ and $\sigma_{tt} -
\sigma_{t0}^2/\sigma_{00}$. Proposition 4 gives the effect of counting the
baseline row as off drug. The contrast becomes $-\bar S_{on} +
\{n_{off}/(n_{off}+1)\}\bar S_{off}$. The variance rises by
$\mathrm{Var}(\bar S_{off})/(n_{off}+1)^2$ less an offset
$2\,\mathrm{Cov}(\Delta^{E9}, \bar S_{off})/(n_{off}+1)$. The exact additions
are 13.07 and 8.13, the offsets 6.17 (47%) and 1.38 (17%). Proposition 5
gives the model-based and sandwich variances for a working covariance
$V$, namely $\mathcal B^{-1}$ and $\mathcal B^{-1}\mathcal M\mathcal B^{-1}$.
CM holds the exact split under the heading on the construct's outcome
covariance and the cost of the baseline row.

### A.5 The Schur-complement ceiling and the number of components

The correlation matrix with the biomarker row is positive definite if and
only if $1 - c_{bm}^2\, \mathbf v^\top M^{-1}\mathbf v > 0$, where $M$ is the
component block and $\mathbf v$ the unit-scaled coupling pattern. The ceiling
is $c^*_{bm} = (\mathbf v^\top M^{-1}\mathbf v)^{-1/2}$ (derived, papers 13
and 14, Appendix C). Under compound symmetry with within-component
correlation $\rho$, same-occasion cross-component correlation $c_1$ and
different-occasion cross-component correlation $c_\times$, the smallest
eigenvalue of $M$ is

$$
\lambda_{\min}(M) = (1 - \rho) - (c_1 - c_\times).
$$

It involves neither the number of occasions nor the number of components. The
conditions are at least two components, $c_\times \le \rho$ and
$c_1 \ge c_\times$. At the reference values $\rho = 0.7$, $c_1 = 0.2$ and
$c_\times = 0.1$ they hold (derived and inspected in
`check-landmarks-hybrid-ceilings.R`, block 7, docs/31 Section 20). The
smallest eigenvalue governs positive definiteness of $M$. It does not give
the ceiling $c^*_{bm}$, which depends on the number of occasions through
$\mathbf v^\top M^{-1}\mathbf v$. We derive no link between the two here,
and we do not carry the quoted reduction gain of 0.007 to 0.013 into this
annex. At fixed design shape the three-component ceiling falls from about 0.81 at $n = 4$
occasions to 0.58 at $n = 12$ (paper 14, Appendix C, quoted). These ceilings
belong to the parameter set of papers 13 and 14 and do not compare with the
0.256 or 0.480 of D4.

### A.6 The classical RM-ANOVA model with the condition effect $\vartheta_j$

Let $g \in \{1, \ldots, a\}$ index the biomarker stratum, $j \in \{1,
\ldots, b\}$ the treatment phase, $i$ the participant within stratum and $t
\in \{1, \ldots, T\}$ the within-phase timepoint. The strict split-plot
model, with the notation of NOTATION.md (2026-12-11), is

$$
Y_{gjit} = \mu + \xi_g + \vartheta_j + (\xi\vartheta)_{gj} + u_{i(g)}
  + \upsilon_t + (\xi\upsilon)_{gt} + (\vartheta\upsilon)_{jt}
  + (\xi\vartheta\upsilon)_{gjt} + \varepsilon_{gjit},
$$

with sum-to-zero constraints, $u_{i(g)} \sim \mathcal N(0, \sigma_u^2)$ and
$\varepsilon_{gjit} \sim \mathcal N(0, \sigma_\varepsilon^2)$. The symbols
$\xi_g$, $\vartheta_j$ and $\upsilon_t$ are local to this model. Docs/26
wrote the condition effect $\phi_j$. The symbol $\phi$ is the decay family,
so NOTATION.md renamed it $\vartheta_j$. The model implies compound
symmetry. The classical F tests need only sphericity of each
within-participant factor, which compound symmetry implies and a
two-level factor satisfies automatically.

The biomarker-treatment interaction is the term $(\xi\vartheta)_{gj}$. The
test is

$$
F_{AB} = \frac{SS_{AB}/\{(a-1)(b-1)\}}{SS_{B\times S(A)}/\{a(n-1)(b-1)\}},
$$

and for $a = b = 2$ the sample contrast is $\hat L = (\bar Y_{11} -
\bar Y_{12}) - (\bar Y_{21} - \bar Y_{22})$. Then $SS_{AB} = nT\hat L^2/4$
and

$$
F_{AB} = \frac{nT\,\hat L^2}{4\hat\sigma_\varepsilon^2}, \qquad
df_1 = 1,\quad df_2 = 2(n-1).
$$

Define $\Delta_{gi}$ as the within-participant phase difference averaged over
the $T$ timepoints. Then $\hat L = \bar\Delta_1 - \bar\Delta_2$ and $F_{AB} =
t_{AB}^2$, where $t_{AB}$ is the pooled two-sample t-statistic with $2(n-1)$
degrees of freedom. The participant effect cancels in $\Delta_{gi}$. The
identity and the exactness of the test hold for any within-participant
covariance once each phase is reduced to its mean (derived, docs/26 Section
5b).

Under $H_1: L = L_1$ the statistic is noncentral $F$ with
$\Lambda = nT L_1^2/(4\sigma_\varepsilon^2)$. Power is $\Pr[F_{AB} > F_{1,
2(n-1), 1-\alpha} \mid \Lambda]$. The sample size follows by iteration from
$n = 4\sigma_\varepsilon^2\Lambda/(T L_1^2)$, because the critical value
depends on $n$. If the within-phase observations are serially correlated the
variance of $\Delta_{gi}$ is not $2\sigma_\varepsilon^2/T$, and the
noncentrality must use its actual variance. The time-resolved three-way
test $(\xi\vartheta\upsilon)_{gjt}$ needs the Greenhouse-Geisser or
Huynh-Feldt correction when $T > 2$.

The relation to the mixed-model Wald test on `bm:Dbc` is asymptotic
equivalence under three conditions (argued, docs/26 Section 9). The
biomarker enters the mixed model as the stratum indicator, the
within-participant covariance is exactly compound symmetric and the drug
indicator is binary. When one fails the mixed model extracts more
information. CM holds the derivation in its closed-form RM-ANOVA subsection.

## 6. Reproduce

We list the scripts and output for each table. We ran none of the
simulations. The only code we ran is a closed-form check.

| Result | Script | Output | Run identifier |
|---|---|---|---|
| Covariance study, Sections 3.2, 3.4 to 3.6 | `analysis/scripts/quick-sim/carryover-closed-form/08-covariance-study.R` with `--reps-alt 250 --reps-null 500 --cores 8` and arms `followup`, `dbc` | `analysis/data/quick-sim/carryover-closed-form/covariance-study/summary-alt250-null500{,-followup,-dbc}.csv` | docs/45 Section 13 |
| Covariance study tables | `09-covariance-study-tables.R` | `summary-alt250-null500-combined.csv`, `size-adjusted-power-alt250-null500.csv` | docs/45 |
| Anchored rerun of the main pass | `09-covariance-study-tables.R --tag -anchored` | `summary-alt250-null500-combined-anchored.csv` | docs/45 rerun section |
| Pre-exposure check | `10-dbc-preexposure-check.R --reps 250 --cores 4` | `analysis/data/quick-sim/carryover-closed-form/dbc-preexposure/` | docs/45 |
| Time adjustment | `07-time-adjustment.R` | `analysis/data/quick-sim/carryover-closed-form/time-adjustment/summary-reps500.csv`, `summary-reps1000-null.csv` | docs/42 Section 4 |
| Baseline propositions | `analysis/scripts/quick-sim/hybrid-design-primer/02-baseline-propositions.R` | stored in the script output | docs/41 Section 10 |
| Stress test | `11-strawman-stress-test.R --cores 8 --chunk 25`, `--extra`, `--extra2`, decision `12-strawman-stress-decision.R --strawman DS --no-symmetry --with-extras` | `analysis/data/quick-sim/carryover-closed-form/strawman-stress/summary-full.csv`, `replicates-full.rds`, `decision-*.csv` | docs/48 Section 7, docs/49 Section 9 |
| Symmetry check | `13-symmetry-check.R --reps 1000 --cores 8` | `strawman-stress/symmetry/summary-reps1000.csv` | docs/48 |
| Worked examples and F1A tables | `analysis/scripts/recommended-analysis/56-example-trial.R`, `56-stress-summary.R`, `56-aic-illustration.R`, loader `56-load-driver.R` | `analysis/data/recommended-analysis/`, `docs/figures/` | docs/56 Section 10, seed 20261009 and 20261010 |
| Extension, refined process | `11-strawman-stress-test.R --extra3`, decision `12-strawman-stress-decision.R --ext3 --no-symmetry --tag -anchored` | `decision-{screen,screen41,power,maximin,sensitivity}-f1-nosym-ext3-anchored.csv`, `replicates-full-extra3-anchored.rds` | `simrun` job 14, commit e077526, docs/57 Section 8.1 |
| F1A0B first pass | `analysis/scripts/carryover-sensitivity/05-f1a0b-evaluation.R` | `analysis/data/carryover-sensitivity/f1a0b-evaluation/` (`all.rds`, `summary.rds`) | docs/64 |
| A4 with baseline row, base grid | `analysis/scripts/carryover-sensitivity/55-run-a4-baseline.R`, summary `56-a4-baseline-summary.R` | `analysis/data/carryover-sensitivity/published/a4-baseline/` | run of 2026-11-20, docs/77 |
| A4b across families | `59-run-a5-baseline.R`, `60-a5-summary.R` | `published/a5-baseline/` (`a5-family.csv`, `a5-cell.csv`) | run of 2026-12-04, docs/86 |
| Baseline noise | `61-run-a5-noise.R`, `62-a5-noise-summary.R` | `published/a5-noise/` | docs/86 Section 4 |
| Variants and checks | `63-a5-review-tables.R`, `64-run-a5-variants.R`, `65-a5-variants-summary.R`, `68`, `69`, `70` to `73`, `75`, `76`, `77`, `78`, `79`, `80` | see docs/87 Reproducibility | docs/87 |
| Closed-form checks of this document | `analysis/scripts/whitepaper-checks/d06-checks.R` | printed to the console | reproduced 2026-12-12 |

Table: Scripts, outputs and run identifiers

The script `d06-checks.R` reproduced the leak factors 0.2229 and $-0.0507$, the variance ratios
1.157 and 1.150, the 57.1% reduction and the additions 13.07 and 8.13. It also
reproduced the crossover $\kappa$ of 0.740 and the three MCSE values. It reproduced
the relative losses of 29.2%, 5.8% and 11.1% and the critical value 2.06 at 25
degrees of freedom. The script is stored in `analysis/scripts/whitepaper-checks/`. The README there records that
it exited with status 0 from that location and that its output was not
compared with the draft. The `docs/legacy/series/` copies of the sources, which we did not read,
may differ from the numbered documents.

## 7. Open items

Each item states both values and their sources. We do not pick between
them.

1. **Which analysis carries the recommendation for the baseline row.** F1
   is the recommended analysis by decision 1 of docs/96. Paper 02 recommends
   A4b according to docs/95, docs/97 and docs/98. Docs/87 recommends option
   D, which makes A4b the recommendation after four checks, with option B as
   the interim wording. We found no note that reconciles F1 and A4b. The
   status is unresolved.
2. **F1A0B against F1.** Docs/57 reports a size-adjusted power gain of 0.500
   against 0.352 at true $t_{1/2} = 2$ and $c_{bm} = 0.45$, and 0.395 against
   0.388 on average. Docs/64 reports 0.269 against 0.193 at $t_{1/2} = 2$
   and no gain elsewhere, with F1A0B 3.6 and 5.3 points below F1 in two cells.
   Section 3.9 gives the cells. Decision 2 of docs/96 says to claim neither.
3. **Stress-test numbers after remediation.** Decision 5 of docs/96 is open.
   One side is to report the stored R3 numbers with their regime, as we do
   here, because they are the evidence for the F1 choice. The other side is to
   carry no stored 0.5-week run as a result, as decision 6 says, and rely on
   the 0.2-week rerun T5 of D7 Section 3.7. We report the stored numbers, the
   anchored rerun and T5 with their regimes and choose none of them.
4. **Half-life policy.** CLAUDE.md and decision 6 set 0.2 week. Every F1
   simulation in this document used 0.5 week except F1h02 of docs/57 and the
   paper 02 driver of docs/64. CM defines the 0.2-week policy at lines 6612 to
   6619 and 8210, and states that the stress test fits F1 at a fixed 0.5
   week.
5. **Allocation in the refined process.** Docs/57 Section 8.1 states
   randomized allocation. CLAUDE.md states that randomization of path
   allocation is not part of the refined process (2026-10-21). Docs/45 says
   the rerun with fixed allocation is not the refined process in full.
6. **The F1 cost.** Docs/56 and docs/49 report 29% to 30% at the AR(1)
   reference cell in the stored run, and docs/47 reports 11% in the rerun. D7
   reports 14.6% at that cell in the 0.2-week rerun T5. Docs/47 gives the
   typical deficit over 20 non-prognostic cells as 17% stored and 12% rerun,
   and D7 gives 12.5% for T5. Docs/47 reads the stored 29% as plausibly Monte
   Carlo error (inferred). It does not separate that error from the change in
   the data-generating process. We carry every figure with its regime.
7. **Reading of the flexible-time evidence.** Docs/45 first read the
   size excess as weak, and docs/42 and the correction in docs/45 read it as
   real for model-based and Kenward-Roger inference. We follow the
   correction.
8. **ES against F1.** The ranking depends on the reference set and on whether
   the prognostic cells count (Section 3.8). Docs/46 recommends F1. Docs/48
   gives ES the higher power on non-prognostic cells.
9. **The mechanism of the shared-slope gain.** Established empirically
   by the freed-baseline arm in docs/45 and docs/87. Not derived.
10. **Variants of A4b.** A separate baseline residual variance with
    `nlme::varIdent` is not evaluated (docs/87 Section 3.7). The generated
    baseline is run in a reduced form only.
11. **The 'no biomarker-TV coupling parameter' statement.** Docs/31
    Section 18.1 says none exists in `R/`, `implementations/` or
    `analysis/scripts/`. The package now has `c.bm.tv` (`R/generateData.R`
    lines 33 and 482 to 490), and the stress-test driver uses a TV coupling.
    We read the statement as out of date. We did not check whether the
    `implementations/` collections have the argument.
12. **Sources not read in full.** Docs/46 and docs/47, the compendium, docs/43
    and docs/40 were not read. Docs/57 was read only in Sections 7.2 and 8.1
    to 8.3. Docs/58, docs/62 and the series chapters were not read. The
    numbers we quote from docs/47 come through the header notes of docs/48,
    docs/49 and docs/56 and are labeled quoted.
13. **Hybrid reference gain.** Docs/86 and docs/77 report +0.171 pooled over
    CO, Hybrid and OL+BDC on the base grid. Docs/77 gives A4b power 0.544 and
    docs/86 gives 0.543 for the same family, a difference of 0.001 that the
    sources do not explain. The independent check in docs/87
    Section 6 gives +0.167 (SE 0.013) for Hybrid alone. The value of +0.230
    in OL+BDC does not apply to a Hybrid recommendation.
14. **Docs/86 and docs/87 status.** Both are exploratory notes. The file names
    keep the label A5, which now means A4 plus the expectancy terms.

## 8. Closing points

1. The evidence for F1 is exploratory (status in Section 3.7). The simulation
   evidence uses 0.5 week in the stored and anchored regimes. The 0.2-week
   rerun T5 of D7 uses the driver grid and not the policy grid.
2. The standard error and the baseline slope decide validity. Use CR2 with a
   parsimonious working covariance. Free the baseline slope, as F1 does, or
   assume constancy only if independent evidence supports it.
3. Do not choose the half-life from the data and test as if it were fixed.
   F1A0B is provisional and its power advantage over F1 appears in some cells
   and not in others. We have not reconciled the two comparisons.
4. The baseline row gains up to 17 points of power in the ladder of paper 02
   when the baseline has no visit-level noise. The gain depends on assuming
   the same biomarker effect at baseline as later. A trial report should
   state the assumption and report the freed-baseline analysis beside the
   primary one.

## Appendix. Number trace

Each row gives the document table, source file, script, output file, run
identifier and evidence regime. Run identifiers are those the sources give.

| D6 table | Source | Script | Output file | Run identifier | Regime |
|---|---|---|---|---|---|
| 1.4 Evidence regimes | docs/45, 42, 46 to 49, 56, 57, 77, 86, 87 | none | none | none | derived from sources |
| 3.2 Guard check | docs/45 Section 8 | `10-dbc-preexposure-check.R` | `dbc-preexposure/` | 250 replicates per cell | R1 |
| 3.2 Raw power by assumed half-life | docs/45 Section 7 | `08-covariance-study.R --arms dbc` | `summary-alt250-null500-dbc.csv` | exposure pass, 2026-10-06 | R1 |
| 3.3 Misfit | docs/42 Section 2 | `07-time-adjustment.R` | docs/40 Figure 7 data | closed form | none |
| 3.3 Size and power by time form | docs/42 Section 4 | `07-time-adjustment.R` | `time-adjustment/summary-reps500.csv`, `summary-reps1000-null.csv` | 500 and 1,000 replicates | R2 |
| 3.3 CS Hybrid null by time form | docs/45 Section 4.4 | `08-covariance-study.R` | `summary-alt250-null500-combined.csv` | 500 null replicates | R1 |
| 3.4 Variances by phase | docs/41 Section 3 | `02-baseline-propositions.R` | stored in script | closed form | none |
| 3.4 Closed-form power E9, E9b | docs/41 Section 6, docs/37 | `01-e9-closed-form.R` | docs/37 | closed form | none |
| 3.5 Raw power shared, freed, covariate | docs/45 Section 6 | `08-covariance-study.R --arms followup` | `summary-alt250-null500-followup.csv` | 250 replicates | R1 |
| 3.5 Null rates in prognostic cells | docs/48 Section 2 | `11-strawman-stress-test.R` | `strawman-stress/summary-full.csv` | 1,000 trials per cell | R3 |
| 3.6 Size and kappa by analysis | docs/45 Section 4.1 | `09-covariance-study-tables.R` | `summary-alt250-null500-combined.csv` | 500 per null cell | R1 |
| 3.6 Size-adjusted power | docs/45 Section 5 | `09-covariance-study-tables.R` | `size-adjusted-power-alt250-null500.csv` | 250 and 500 | R1 |
| 3.7 Null rates | docs/56 Section 5.1 | `56-stress-summary.R` | `summary-full*.csv`, `decision-screen-ds-nosym-all14.csv` | 1,000 trials per cell | R3 |
| 3.7 Size-adjusted power | docs/56 Section 5.2 | `56-stress-summary.R` | `decision-power-ds-nosym-all14.csv` | 500 trials per cell | R3 |
| 3.7 N = 2000 example | docs/56 Section 4.4 | `56-example-trial.R` | `analysis/data/recommended-analysis/` | seed 20261010 | R3 |
| 3.9 F1A against F1 | docs/56 Section 6.1 | `56-stress-summary.R` | `replicates-full.rds`, `replicates-full-extra2.rds`, `56-f1a-by-selected-h.csv` | 10,999 paired trials | R3 |
| 3.9 Power comparison, docs/57 columns | docs/57 Section 8.3 | `11-strawman-stress-test.R --extra3` | `decision-power-f1-nosym-ext3-anchored.csv` | `simrun` job 14 | R4 (X57) |
| 3.9 Power comparison, docs/64 columns | docs/64 Results | `05-f1a0b-evaluation.R` | `f1a0b-evaluation/summary.rds` | 500 replicates per cell | paper 02 driver |
| 3.10 Family table | docs/86 Table 1 | `59-run-a5-baseline.R`, `60-a5-summary.R` | `a5-family.csv` | run of 2026-12-04, 47,000 trials | R5 |
| 3.10 Noise table | docs/86 Table 2 | `61-run-a5-noise.R`, `62-a5-noise-summary.R` | `a5-noise/` | 47,000 trials | R5 |
| 3.10 Variants table | docs/87 Table 3b | `64-run-a5-variants.R`, `65-a5-variants-summary.R` | `a5-variants-family.csv` | 47,000 trials | R5 |
| 3.10 Table 4a | docs/87 Section 4 | `77`, `78` | `baseline-visit-{diffs,rates}.csv` | 1,000 trials per cell | gxn1 |
| 3.12 Study B table | docs/31 Section 11.3 | paper 06 scripts | `study-b-balanced-summary.rds` | 1,000 per cell | quoted |
| 3.11 Superseded table | docs/45, 42, 48, 49, 56, 57, 26 | as above | as above | as above | mixed, per row |
