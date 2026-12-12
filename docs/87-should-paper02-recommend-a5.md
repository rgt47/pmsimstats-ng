---
geometry: margin=1in
header-includes:
  - \AtBeginDocument{\fvset{fontsize=\footnotesize}}
  - \usepackage{float}
  - \floatplacement{table}{H}
---

# Should Paper 02 Recommend A4b in Place of A4? A Review of the Question {.unlisted .unnumbered}
*2026-12-05 09:10 PST*

**Author.** pmsimstats team

**Purpose.** Paper 02 recommends A4 for the test of the
biomarker-by-treatment interaction in a Hybrid trial. A4b is A4 with one
baseline row per patient added to the outcome data (`docs/77`,
`docs/86`). The proposal is to change the recommendation from A4 to A4b
because the power gain is substantial. This note reviews the evidence
for and against the change and states what the change would require.

**Status.** Exploratory. Paper 02's text is unchanged. This note first
called A4 with the baseline row A5. The label A4b replaced A5 on
2026-12-11, because paper 02 and `NOTATION.md` use A4b and reserve A5
for A4 plus the expectancy terms. The file name keeps the old label.
The variant A5s is now A4bs. The first draft of this note was written
from the author's earlier answer to the same question. It was then checked by an
independent referee review (a separate agent given the question and the
evidence, not the draft or any opinion), and corrected. Section 6 gives
the points of that review. The agent's recomputed numbers are marked
there.

## Position

*Terminology.* A noise-free baseline is one with no visit-level noise: the simulated baseline row equals the patient's latent level $BL_i$, which still varies between patients ($\sigma_{BL}^2$, about 342 in the published set). Earlier drafts called this an exact baseline.

We agree with the direction and not yet with the change.

1. The gain is real and large when the baseline is noise-free. It is
   4 to 17 points of power with an noise-free baseline and 2 to 13 points
   when independent noise of half the visit-level SD is added to it.
2. The gain depends on how the simulation generates the baseline. In the
   data-generating process the baseline is the patient's latent level,
   with no visit-level variation. In a crude test with independent
   noise added, an error equal to the visit SD leaves a small or
   negative gain in two of five families. Under strong serial
   correlation ($\rho = 0.9$) there is no gain even with an noise-free
   baseline. A better test generates the baseline as a visit (Section
   4). In a reduced run (Hybrid, $N = 70$, Table 4a) the gain stayed at
   +0.04 to +0.07 for $\rho$ of 0.5 and 0.7, and was +0.03 to +0.04
   at $\rho = 0.9$, with size at nominal.
3. Freeing the biomarker coefficient at baseline (A4bs) removes the gain,
   and using the baseline as a covariate (A4c) gives none (Section 3.9).
   The gain of A4b appears to come from the assumption that the biomarker
   has the same main effect at baseline as at later visits. That holds
   in the simulation by construction and is untested in real data.
4. When 80 to 90 percent of the natural-course and placebo-belief
   variance is persistent per patient, A4b and A4bs lose 5 to 10 points of
   power against A4 (Section 3.10; supportive, not decisive, with 300
   trials per cell). The covariate version stays level with A4.
5. The evidence for A4b is narrower than the evidence on which paper 02
   recommends A4. Four checks are missing (Section 5).
6. When the drug response is titrated (a 2 or 5 week dose ramp) A4b is at
   least as powerful as A4 in every cell tested, with the largest gain
   (+0.11 at $N = 70$) under the 5-week ramp (Section 3.11). A replication
   gave +0.03 to +0.04 for the same cells without persistence, and the
   ramp did not protect A4b when the deviations were mostly persistent
   (Section 3.12).
7. The row helps every rung of the ladder, not only A4: A0b, A2b, A3b
   and A4b gain 4 to 17 points over A0, A2, A3 and A4 with a noise-free
   baseline, and size is unchanged for A2 to A4 (Section 3.13). A0 stays
   liberal. A0 as run omits a row that the published analysis includes
   (Section 2.4). This argues for carrying the row through the whole
   ladder, in one pass, once the baseline question is settled.
8. Our recommendation is a staged one. Run the four checks. If they
   hold, make A4b the recommended analysis for a trial with a
   pre-exposure baseline assessment, and keep A4 as the analysis for a
   trial without one. Sections 6 and 7 give the wording we would use now and
   the wording we would use after the checks.

## 1. What is being compared

**A4.** The exposure-weighted predictor at the half-life chosen by
ML-AIC over $\{0.25, 0.5, 1, 2\}$ weeks on the model without the
interaction. The model is refitted by REML and the interaction is
tested with a CR2 standard error and Satterthwaite degrees of freedom.

**A4b.** A4 fitted to data that include one extra row per patient:
$Y = BL$, $t = 0$, and $D_b = D_{bc} = t_{sd} = 0$. The row enters the
half-life selection and the final fit.

**The decision rule set before the runs.** A4b is superior in a family
if its paired power gain is positive and its size is no worse.

## 2. The case for A4b

**2.1 Power with an noise-free baseline.** A4b gains in every family covered
(`docs/86`, Table 1): 17.1 points on the base grid, 6.8 under
misspecified decay, 4.1 under serial correlation, 12.5 under dropout
and 10.0 under a patient slope. Of 57 alternative cells, 52 gain more
than 2 paired SE and none lose.

**2.2 Size.** No family shows a size difference from A4 beyond 2 paired
SE with an noise-free baseline. The SE-to-SD ratio is at least as close to 1
for A4b as for A4 in 9 of 10 groupings.

**2.3 The gain is not specific to one design.** Table 1 gives the gain
by design and sample size on the base grid. Every design gains. OL+BDC,
with the fewest off-drug visits, gains most.

| Design | $N$ | Power A4 | $m = 0$ | $m = 0.5$ | $m = 1$ | $m = 1.5$ |
|:--|--:|--:|--:|--:|--:|--:|
| CO | 35 | 0.234 | +0.085 | +0.066 | +0.045 | +0.013 |
| CO | 70 | 0.521 | +0.115 | +0.094 | +0.047 | -0.042 |
| Hybrid | 35 | 0.329 | +0.103 | +0.081 | +0.030 | -0.018 |
| Hybrid | 70 | 0.614 | +0.104 | +0.086 | +0.026 | -0.040 |
| OL+BDC | 35 | 0.246 | +0.131 | +0.091 | +0.026 | -0.027 |
| OL+BDC | 70 | 0.460 | +0.206 | +0.156 | +0.069 | -0.027 |

: Table 1. Family 1 (base grid). Power of A4b minus power of A4, mean
over the four alternative cells of each design and $N$, by baseline
noise multiple $m$. These means are over all alternative cells, not
the reference alternative of `docs/86`, and carry no SE here.

**2.4 Consistency with the published analysis.** The published
analysis of Hendrickson et al. includes the baseline row. We checked
the frozen reference code: `implementations/original/R/lme_analysis.R`,
line 82, adds a `BL` row to the design (`t = 0`, `e = 0`, `tod = 0`,
`tsd = 0`), and the long-format data passed to `lmer` include that
row, with all drug terms and expectancy at zero. That file is a later
modified copy (nlme with `corCAR1`); the analysis at commit 58b32a9
uses `lmer` with no residual correlation structure, and the row is in
both. Paper 02's ladder analyses omit it, including A0, which is
meant to represent the published analysis. A0 as run is therefore not
the published analysis, and A0b is the faithful comparator. We found
no recorded reason for the omission; it appears to have been inherited
from the driver's long-format preparation (`prepare_long_data`), which
pivots only post-baseline time points, and not to have been a design
choice. Paper 02's text also says that the companion paper on
prognostic biomarkers analyzes the baseline visit; we did not check
that in code. We checked only `implementations/original`. The published
model also includes the expectancy term $D_e$, which A4 and A4b do not,
so A4b is not the published analysis. Adopting A4b would remove one
difference, not all.

**2.5 Estimation.** On the base grid, `docs/77` reports that the bias
of the A4 estimate falls when the row is added. That result has not
been checked in the other families.

## 3. The case against changing now

**3.1 The gain depends on how the baseline is generated.** The
simulated outcome is $Y_{it} = BL_i - (TV_{it} + PB_{it} + BR_{it})$.
$BL_i$ is a node of the multivariate normal draw (the patient's latent
level), and the baseline timepoint has no $TV$, $PB$ or $BR$ component
(`implementations/original/R/generateData.R`, lines 144 to 150 and 104).
The baseline row is therefore the patient's intercept, free of visit-level noise. A
real baseline visit would also show natural variation, correlated with
the next visit. The noisy-baseline run is a crude stand-in for that. It
replaced the row with $BL_i + e_i$, where $e_i$ is independent of every
visit and has SD $m$ times the visit-level SD (mean 16.3). Table 2
gives the result.

| Family | Power A4 | $m = 0$ | $m = 0.5$ | $m = 1$ | $m = 1.5$ | Break-even $m$ |
|:--|--:|--:|--:|--:|--:|--:|
| 1 Base grid | 0.372 | +0.171 | +0.132 | +0.066 | -0.012 | 1.4 |
| 2 Misspecified decay | 0.222 | +0.068 | +0.054 | +0.026 | -0.011 | 1.4 |
| 3 Serial correlation | 0.434 | +0.041 | +0.023 | -0.030 | -0.083 | 0.7 |
| 4 Dropout | 0.507 | +0.125 | +0.109 | +0.060 | 0.000 | 1.5 |
| 5 Patient slope | 0.737 | +0.100 | +0.074 | +0.015 | -0.065 | 1.1 |

: Table 2. Power of A4b minus power of A4 at the reference alternative,
paired (SE 0.008 to 0.013). The values describe one artificial
perturbation (independent noise); they are not estimates for a
realistic baseline. Family 1 pools the base grid's three
designs (CO, Hybrid, OL+BDC); the Hybrid-only gains in the independent
check are +0.167, +0.137, +0.059 and -0.014 at $m = 0$, 0.5, 1 and 1.5.
The break-even $m$ is a linear interpolation between the two
neighboring levels and is approximate.

The gain falls steadily with $m$. Beyond the break-even point the row
costs power. A recommendation of A4b without a statement about how the
baseline behaves would therefore be wrong for some trials.

**3.2 Strong serial correlation removes the gain.** Family 3 pools
$\rho = 0.5$ and $\rho = 0.9$. Table 3 separates them.

| Cell | Power A4 | $m = 0$ | $m = 0.5$ | $m = 1$ | $m = 1.5$ |
|:--|--:|--:|--:|--:|--:|
| $\rho = 0.5$, $N = 35$ | 0.164 | +0.040 | +0.044 | +0.026 | -0.008 |
| $\rho = 0.5$, $N = 70$ | 0.314 | +0.104 | +0.068 | +0.007 | -0.032 |
| $\rho = 0.9$, $N = 35$ | 0.451 | +0.007 | -0.007 | -0.070 | -0.111 |
| $\rho = 0.9$, $N = 70$ | 0.806 | +0.012 | -0.012 | -0.080 | -0.180 |

: Table 3. Family 3 by cell (500 replicates each; cell-level Monte
Carlo error is about 0.02).

At $\rho = 0.9$ the noise-free baseline adds about one point, which is
within Monte Carlo error of zero. A baseline as noisy as a visit costs
7 to 8 points. A plausible reason is that the fitted residual model
expects neighboring observations to be highly correlated, and an
independent error at $t = 0$ violates that. We have not verified this
explanation. A related point cuts the other way: the added error was
independent of every visit, whereas the fitted model expects the
$t = 0$ row to correlate with the first visit. A real baseline would
probably share some state fluctuation with visit 1, so the loss at
$\rho = 0.9$ may be overstated. The practical point stands without
either explanation: under strong
serial correlation A4b offers nothing and risks a loss.

**3.3 The baseline row is treated as an ordinary visit.** A4b assumes
that the baseline observation has the same residual variance as the
other visits and lies on the same serial-correlation path. In the
simulation it has none of the visit-level components. A real baseline
is often taken at screening or randomization, under different
conditions and sometimes weeks before the first visit. It lacks the
placebo component, so its residual variance would differ from a visit's.
The noise run tested added independent normal error only. It did not
test a baseline correlated with visit 1, a baseline with its own
variance, or a baseline subject to regression to the mean under an
entry criterion on severity. Section 4 describes the test that would.

**3.4 The evidence is narrower than A4's.** Paper 02 supports A4 with
a size comparison against the oracle in six families, including the
independent-seed run (family S) and the large-$N$ size cells. A4b has
not been run in either. The paper's central size statement (within one
or two paired SE of the oracle at the true half-life) has no
counterpart for A4b, because the oracle with the baseline row was run
on the base grid only (`docs/77`).

**3.5 A prognostic biomarker is untested.** Every cell here has a
predictive-only biomarker. With a biomarker correlated with baseline
severity, the row adds a direct association between the biomarker and
the outcome at $t = 0$. Its effect on size is unknown. The companion
paper handles that case with a different model.

**3.6 The comparison was made after the fact.** A4b was examined
because the first result (`docs/77`) was favorable. The study is
exploratory throughout, so this is not disqualifying. It is a reason
to ask for the same breadth of evidence that A4 received.

**3.7 A4b is the simplest way to add the row, not necessarily the best.**
Adding an unbiased observation to a correctly weighted model cannot
reduce information. The losses at $m = 1$ to 1.5 therefore indicate
that A4b's working model, with one residual variance and a `corCAR1`
structure extended to $t = 0$, cannot down-weight a row whose variance
differs from a visit's. A model with a separate residual variance for
the baseline row (for example `nlme::varIdent`) is the natural
refinement and has not been evaluated. If it never lost to A4, the
case for an unconditional recommendation would be much stronger. This
mechanism is inferred, not tested.

**3.8 The ladder would no longer isolate one change per rung.** The
ladder in paper 02 adds one feature at a time, all without the baseline
row. `docs/77` shows that the row changes the comparison between
rungs: A4 exceeds A2 by 5.9 points with the row and by about 2 points
without it. A4b as a final rung would be compared with rungs that lack
the row. A sound presentation would cross the row with rungs A2 to A4
in every family. That work was done for the base grid only.

### 3.9 Where the gain comes from: freed-biomarker and covariate variants

Two variants separate the information in the baseline from the model
restriction that the row imposes. In the row coding the biomarker main
effect is shared by the baseline row and the post-baseline rows. A4bs
frees it by adding a term for the biomarker at baseline only
(`bm:bl0`), so the baseline row no longer constrains the biomarker
coefficient. A4c does not add a row. It adds the patient's baseline as
a covariate (`Sx ~ bm + t + Dbc + bm:Dbc + bl`). Both use A4's
half-life rule, CR2 standard errors and trials (script 64; 47,000
trials). The guard passed: A4 refit on the same trials matched the
stored A4 draws exactly in 1,840 of 1,840 trials. We ran each variant
with the noise-free baseline and with the independent noise of $m = 1$.

| Family | A4b noise-free | A4bs noise-free | A4c noise-free | A4b $m=1$ | A4bs $m=1$ | A4c $m=1$ |
|:--|--:|--:|--:|--:|--:|--:|
| 1 | +0.171 | +0.003 | +0.005 | +0.066 | +0.001 | +0.002 |
| 2 | +0.068 | -0.012 | 0.000 | +0.026 | -0.005 | -0.003 |
| 3 | +0.041 | -0.013 | -0.003 | -0.030 | -0.009 | -0.006 |
| 4 | +0.125 | -0.010 | +0.006 | +0.060 | -0.006 | +0.002 |
| 5 | +0.100 | -0.032 | -0.007 | +0.015 | -0.020 | -0.008 |

: Table 3b. Power minus the power of A4 at the reference alternative,
by family (paired on the trial). Standard errors of the A4bs and A4c
differences are 0.002 to 0.007; those of A4b are 0.008 to 0.011.

Size of every variant is within 0.015 of the size of A4 in all five
families (largest: A4b at $m = 1$, family 2, $-0.0135$).

Three observations follow.

1. Freeing the biomarker at baseline removes the gain. A4bs is within
   about one standard error of A4 in family 1 and slightly below it in
   families 2 to 5 (by 0.010 to 0.032; the family 5 difference is about
   four standard errors).
2. The covariate version gives no gain either. A4c is within two
   standard errors of A4 in every family, with the noise-free baseline and
   with noise.
3. The gain of A4b therefore appears to come from the restriction that
   the biomarker has the same main effect at baseline as at later
   visits, and not from information in the baseline about the
   interaction. This agrees with `docs/45` Section 6, where freeing the
   biomarker at baseline matched the covariate coding (0.780 against
   0.792, with the row coding at 0.944). The restriction holds in the
   simulation by construction. Whether it holds in a real trial is an
   assumption that the simulation cannot test.

We infer the mechanism from the contrast between A4b and A4bs; we did not
isolate it with a further experiment. The result strengthens the case
against changing now, because the large gain is a gain from an
assumption. It also changes check 2 of Section 5 (below): the variant
to beat is A4bs or A4c, and neither beats A4.

### 3.10 A persistent natural-course deviation (persistent-nuisance run)

Section 3.9 traces the gain of A4b to the assumption that the patient's
level is shared between the baseline row and the later rows. A direct test
makes part of the natural-course (`tv`) and placebo-belief (`pb`)
deviation fixed per patient. All components are zero at baseline, so such a
deviation is a patient offset that the post-baseline visits share and the
baseline row does not. We set a share $f$ of the variance of `tv` and `pb`
(total SD unchanged) to be persistent, with $f$ = 0, 0.5, 0.8 and 0.9
($f = 0$ is the published AR(1) structure; shares above 0.9 are not
feasible, `docs/84` Section 7.8). Scripts 68 and 69, 300 trials per cell,
$N$ = 35 and 70, $c_{bm}$ = 0 and 0.25, Hybrid design, half-life 0.5 week,
the `gxn1` separable-AR(1) graded construct with the published constants.
This is not the paper 02 driver's DGP, and its power level is lower (0.15
to 0.60), so the numbers do not compare directly with Tables 1 to 3b.

| $f$ | $N$ | A4 power | A4b | A4bs | A4c |
|:--|--:|--:|--:|--:|--:|
| 0 | 35 | 0.154 | +0.030 (0.017) | +0.023 (0.015) | +0.003 (0.008) |
| 0 | 70 | 0.390 | +0.037 (0.023) | 0.000 (0.022) | -0.003 (0.009) |
| 0.5 | 35 | 0.150 | -0.003 (0.020) | -0.033 (0.017) | +0.007 (0.005) |
| 0.5 | 70 | 0.337 | +0.007 (0.027) | -0.037 (0.022) | +0.003 (0.007) |
| 0.8 | 35 | 0.240 | +0.003 (0.023) | +0.003 (0.021) | -0.003 (0.003) |
| 0.8 | 70 | 0.490 | -0.053 (0.027) | -0.063 (0.027) | -0.010 (0.009) |
| 0.9 | 35 | 0.353 | -0.087 (0.027) | -0.100 (0.026) | 0.000 (0.005) |
| 0.9 | 70 | 0.597 | -0.057 (0.025) | -0.060 (0.025) | -0.003 (0.003) |

: Table 3c. Power at $c_{bm} = 0.25$: A4, and the paired difference from A4
(standard error) for A4b, A4bs and A4c.

1. With strongly persistent deviations ($f$ = 0.8 to 0.9) A4b and A4bs lose 5
   to 10 points against A4. The losses at $f = 0.9$ are 2 to 4 standard
   errors; at $f = 0.8$ the $N = 70$ losses are about 2.
2. The pattern is not monotone. There is no loss at $f = 0.5$ for A4b, or
   at $f = 0.8$ with $N = 35$. With 24 paired comparisons and standard
   errors of 0.02 to 0.03 we regard it as supportive and not decisive.
3. A4c stays within 0.01 of A4 in every cell.
4. Size stays between 0.03 and 0.06 for every analysis, so we see no
   inflation or systematic loss of size (Monte Carlo SE about 0.01).
5. The row changes the half-life that the AIC rule selects. At $f = 0.5$ A4b
   selects the 2-week candidate in 46 percent of trials against 12 percent
   for A4, and the 0.25-week candidate in 16 percent against 46 percent.
6. The power of A4 rises with persistence (0.15 to 0.35 at $N = 35$). We
   infer that the fixed part of the deviation is absorbed by the random
   intercept, which leaves less transient noise; we did not test this.

The result supports Section 3.9: A4b's advantage depends on the baseline
row carrying the same patient offset as the later visits, and it becomes a
loss when natural-course deviations are mostly persistent. It strengthens
the case for keeping A4, because we have no evidence on the size of the
persistent share in real trials.

### 3.11 A titrated drug response (dose-ramp run)

Sections 3.9 and 3.10 leave the drug response at the published Gompertz
curve. The prazosin trials we have read titrate the dose over 1 to 6 weeks,
so we replace the drug-response (`br`) mean path with a dose-driven one. The
relative dose rises linearly over a ramp of $L$ weeks of time on drug, the
effect is linear in dose and reaches its plateau when the dose does, and the
ramp restarts at each re-exposure. We ran four variants, each calibrated to
the published mean at week 8: the Gompertz reference; a 2-week ramp; a
5-week ramp (the length used in the PACT trial); and the 5-week ramp through
a first-order effect compartment with a 2-week time constant. Scripts 70 and
71, 300 trials per cell, $N$ = 35 and 70, $c_{bm}$ = 0 and 0.25, Hybrid
design, half-life 0.5 week, the `gxn1` DGP of Section 3.10. A4 and A4b code
the drug with the exposure-weighted indicator, which assumes a constant
effect on drug, so a ramp is a misspecification of the mean structure of
both analyses; we did not fit a ramp term.

| Drug response | $N$ | A4 power | A4b power | A4b minus A4 (SE) |
|:--|--:|--:|--:|--:|
| Gompertz | 35 | 0.223 | 0.240 | +0.017 (0.020) |
| Gompertz | 70 | 0.353 | 0.420 | +0.067 (0.021) |
| 2-week ramp | 35 | 0.210 | 0.217 | +0.007 (0.023) |
| 2-week ramp | 70 | 0.350 | 0.427 | +0.077 (0.024) |
| 5-week ramp | 35 | 0.167 | 0.220 | +0.054 (0.019) |
| 5-week ramp | 70 | 0.343 | 0.450 | +0.107 (0.023) |
| 5-week ramp, lag | 35 | 0.178 | 0.223 | +0.047 (0.020) |
| 5-week ramp, lag | 70 | 0.360 | 0.397 | +0.037 (0.022) |

: Table 3d. Power at $c_{bm} = 0.25$ by drug-response shape.

1. A4b was at least as powerful as A4 in all eight power cells. The largest
   gain, +0.107 for the 5-week ramp at $N = 70$, is about 4.6 standard
   errors.
2. A4 lost power under the 5-week ramp at $N = 35$ (0.223 to 0.167), while
   A4b stayed near 0.22. We suspect that the baseline row offsets part of the
   loss from the misspecified drug indicator; we did not test this.
3. The gain is not monotone in the ramp length. Averaged over $N$ it is
   about +0.04 for the 2-week ramp, +0.08 for the 5-week ramp and +0.04 for
   the lagged ramp. At $N = 35$ the Gompertz and 2-week gains are within
   about one standard error of zero.
4. Size stayed between 0.023 and 0.063 for both analyses. No null
   difference exceeds 1.7 standard errors, and we see no inflation or loss.
5. The ratio of the mean model standard error to the SD of the estimate was
   0.87 to 1.01 in every cell.
6. The half-life rule chose longer values under the ramps, and A4b chose
   longer values than A4 in every variant (the 0.25-week candidate: A4 62
   percent under Gompertz and 28 percent under the 2-week ramp; A4b 49 and 14
   percent). The data-generating half-life is 0.5 week in all cells, and we
   did not examine why the rule overshoots at the ramps.

This result runs against Section 3.10. A4b is not harmed by a titrated drug
response and gains a little, whereas it loses power when the natural-course
deviation is mostly persistent. Section 3.12 crosses the two conditions
and replicates the ramp cells without persistence. The ramp gain in
Table 3d (+0.054 and +0.107) did not replicate at that size (+0.030 and
+0.040), and we regard it as partly sampling noise.

### 3.12 The dose ramp crossed with persistent deviations

Sections 3.10 and 3.11 each varied one factor. Scripts 72 and 73 cross the
drug-response shape (published Gompertz or the 5-week dose ramp) with the
persistent share $f$ = 0, 0.5, 0.8 and 0.9 of the `tv` and `pb` variance.
$N$ = 35 and 70, $c_{bm}$ = 0 and 0.25, Hybrid design, half-life 0.5 week,
300 trials per cell, A4 and A4b on the same trials, new seeds. The Gompertz
arm repeats script 68 and serves as the within-script control. The
persistence applies to `tv` and `pb` only, not to the drug response.

| $f$ | Gompertz, $N$ = 35 | Gompertz, $N$ = 70 | 5-week ramp, $N$ = 35 | 5-week ramp, $N$ = 70 |
|:--|--:|--:|--:|--:|
| 0 | -0.003 (0.016) | +0.037 (0.021) | +0.030 (0.021) | +0.040 (0.020) |
| 0.5 | +0.020 (0.020) | +0.003 (0.024) | -0.020 (0.022) | +0.067 (0.024) |
| 0.8 | +0.010 (0.023) | -0.033 (0.024) | -0.017 (0.025) | -0.027 (0.026) |
| 0.9 | -0.037 (0.023) | -0.037 (0.025) | -0.050 (0.025) | -0.103 (0.028) |

: Table 3e. A4b power minus A4 power at $c_{bm} = 0.25$ (paired standard
error).

1. At $f = 0.9$ the A4b minus A4 difference is negative in all four columns.
   The largest loss is the 5-week ramp at $N = 70$: A4 0.667, A4b 0.563, a
   difference of -0.103 (about 3.7 standard errors).
2. The ramp did not protect A4b. At $f$ = 0.8 and 0.9 the ramp columns are
   no better than the Gompertz columns, and at $f = 0.9$ they are somewhat
   worse.
3. We find no systematic interaction. The ramp minus Gompertz contrast of
   the A4b minus A4 gap ranges from -0.067 to +0.063; the two largest are
   about 1.8 and 1.9 standard errors, use an upper-bound standard error
   (the arms have different seeds) and have opposite signs.
4. The Gompertz control shows smaller high-persistence losses than script
   68 (about -0.04 at $f = 0.9$ against -0.06 to -0.09). The two runs are
   within sampling error of each other, but the persistence effect of
   Section 3.10 is less certain than that section reads.
5. Without persistence the ramp gain was +0.030 and +0.040, against +0.054
   and +0.107 in Section 3.11. The $N = 70$ values differ by 0.067, about
   2 standard errors of the difference. Both runs agree on the sign.
6. Size stayed between 0.020 and 0.070 for both analyses in all 16 null
   cells. The largest A4b minus A4 difference is +0.030 (ramp, $f = 0.8$,
   $N = 35$; 2.1 standard errors among 16 comparisons).
7. A4b selected the 2-week half-life more often than A4 in most cells, as in
   Sections 3.10 and 3.11. Under the ramp A4b selected the 0.25-week
   candidate in 11 to 25 percent of trials against 33 to 41 percent for A4.
   We did not examine why.

With standard errors of 0.02 to 0.03, differences under about 0.05 cannot
be distinguished from zero. The combined picture strengthens the reading of
Section 3.10 that the persistent share governs whether A4b loses power, and
it weakens the claim of Section 3.11 that a ramp widens A4b's advantage. We
have no evidence on the persistent share in real trials.

### 3.13 The baseline row across the ladder (scripts 75 and 76)

Sections 3.1 to 3.12 study A4b, which is A4b. Paper 02 reports a ladder of
analyses, so we fitted A0b to A4b to the same 47,000 trials as `docs/86`.
The baseline is the noise-free baseline of Section 2.1, so every power
value below is an upper bound.

| Family | A0b | A1b | A2b | A3b | A4b |
|:--|--:|--:|--:|--:|--:|
| 1 | 0.561 | 0.482 | 0.486 | 0.548 | 0.543 |
| 2 | 0.289 | 0.262 | 0.265 | 0.293 | 0.291 |
| 3 | 0.434 | 0.465 | 0.477 | 0.473 | 0.475 |
| 4 | 0.624 | 0.631 | 0.634 | 0.642 | 0.631 |
| 5 | 0.797 | 0.814 | 0.829 | 0.844 | 0.837 |

: Table 3f. Power at the reference alternative of each family, with the
baseline row.

| Family | A0b | A1b | A2b | A3b | A4b |
|:--|--:|--:|--:|--:|--:|
| 1 | 0.097 | 0.045 | 0.054 | 0.051 | 0.052 |
| 2 | 0.071 | 0.039 | 0.051 | 0.050 | 0.048 |
| 3 | 0.065 | 0.031 | 0.040 | 0.044 | 0.044 |
| 4 | 0.057 | 0.031 | 0.035 | 0.037 | 0.040 |
| 5 | 0.070 | 0.042 | 0.043 | 0.043 | 0.043 |

: Table 3f (continued). Size with the baseline row.

1. *Size.* A2b to A4b are at 0.035 to 0.054 in every family. A0b stays
   liberal (0.057 to 0.097), so the row does not repair the starting
   analysis. A1b is conservative (0.031 to 0.045), as expected for model
   standard errors.
2. *Ordering.* In family 1 A3b and A4b exceed A2b by 0.062 and 0.057,
   in family 2 by 0.028 and 0.026, and in families 3 to 5 the three are
   within 0.02 of one another. The recommendation of A4b over A2b keeps
   its conditional form.
3. *Pairing guard.* The guard of script 75 failed on one A2 trial of
   28,000 in source `gf`; the effect on a family rate is negligible.

Evidence status: items 1 and 2 are verified from
`ladder-baseline-family.csv`. The result carries the same dependence on
a noise-free baseline and a shared biomarker main effect as Sections 3.1
and 3.9; it does not remove it.

### 3.14 The baseline row in the extension studies (scripts 79 and 80)

Section 3.13 left A1b unrun and covered the five families only. Script 79
fits the ladder with the baseline row (A0b to A4b) in four extension
studies, with 500 trials per cell and the published parameters:
MCO (10 cells), natural-course amplitude `tv_mult` of 0.5, 1 and 2 in four
designs (24 cells), RESP dropout at 10, 20 and 30 percent (12 cells), and a
graded block of half-life and decay-shape axes in Hybrid and OLBDC (48
cells). The graded block was run with the baseline row only
(`--baseline-only`). Script 80 checks convergence and size. The baseline is
the noise-free baseline of Section 2.1, so the power values are upper
bounds as before.

| Study | A0b | A1b | A2b | A3b | A4b |
|:--|--:|--:|--:|--:|--:|
| MCO, power | 0.641 | 0.651 | 0.631 | 0.640 | 0.638 |
| MCO, size | 0.050 | 0.053 | 0.046 | 0.046 | 0.047 |
| Natural course, power | 0.730 | 0.685 | 0.695 | 0.749 | 0.744 |
| Natural course, size | 0.077 | 0.042 | 0.046 | 0.046 | 0.044 |
| Dropout, power | 0.602 | 0.599 | 0.609 | 0.626 | 0.618 |
| Dropout, size | 0.077 | 0.045 | 0.052 | 0.052 | 0.052 |
| Graded, power | 0.634 | 0.570 | 0.615 | 0.715 | 0.715 |
| Graded, size | 0.076 | 0.039 | 0.052 | 0.051 | 0.052 |

: Table 3g. Mean rejection rate with the baseline row, over the cells of
each study (power at $c_{bm} = 0.45$, size at 0). 500 trials per cell.

1. *A1b.* A1b is the most conservative analysis in size (0.039 to 0.053)
   and has the lowest power of A1b to A4b in the graded block (0.570
   against 0.715 for A3b and A4b). In the other three studies its power
   is within 0.05 of the others.
2. *Size.* A2b to A4b stay within 0.046 to 0.053 on average in every
   study. A0b stays liberal (0.076 to 0.077) except in MCO. The graded
   block has one flagged cell of 240: the null OLBDC cell of A2b at an
   analysis half-life of 4 weeks, size 0.084, about 3.5 Monte Carlo
   standard errors. A2b does not use the analysis half-life, and about 0.7
   such cells are expected by chance in 240; I did not check the other
   half-life cells of that design.
3. *Natural course.* Sixteen of 120 cell-analysis pairs are flagged by the
   script 80 screen: 15 are power gains above the screening bound of 0.20,
   almost all in OLBDC, and one is a null size cell (OLBDC, A1b, size
   0.014). The OLBDC power is attributed to a variance reduction (in one
   cell the estimates were unchanged and the standard error fell); the
   mechanism is not established, and the bound of 0.20 is
   a screening threshold of mine, not a scientific limit.
4. *Convergence.* The lowest convergence fraction in the graded block is
   0.994 (A3b); no cell fell below 0.95.

Evidence status: tables and items are verified from the family and cell
CSVs of `analysis/data/carryover-sensitivity/published/extensions-baseline/`.
The script 80 family summary had a bug (min and max equal to the mean in
the row-only branch) that is fixed in the working tree. I did not examine
whether the A1b to A4b ordering in the graded block depends on the analysis
half-life axis cell by cell.

## 4. A realistic baseline: what the data-generating process lacks

**What the process does now.** The multivariate normal has nodes for
$bm$, $BL$ and, at each visit, $TV$, $PB$ and $BR$. The outcome is
$BL$ minus the visit components. The baseline timepoint has no
components, so the baseline row is $BL$ itself. The variation at the
visits is natural variation and response heterogeneity, not instrument
error. The process has no measurement-error term at any visit.

**What the noise run was.** Independent noise scaled to the visit-level
SD. It is not instrument error, it is not correlated with visit 1, and
its link to any real outcome scale is undetermined. We therefore do not
translate $m$ into a reliability, and we withdrew the table that did.

**A better test.** Generate the baseline as a visit. Add a week-0
timepoint, off drug, with expectancy zero, whose $TV$ and $BR$ nodes
join the existing AR(1) and cross-process structure. Its $PB$ variance is
zero because expectancy is zero. The outcome is
$Y_0 = BL - (TV_0 + BR_0)$, and A4b uses $Y_0$ in place of $BL$. This
correlates the baseline with visit 1 through the kernel in calendar
weeks and gives the baseline a principled variance.

**Choices that need a decision.**

1. Whether $BR$ acts at baseline. The process gives $BR$ variance at
   every pre-exposure visit already, so consistency says yes (baseline
   SD about 12.8). Excluding it gives 10, about 0.6 of the visit-level
   SD. We would run both.
2. The gap before the first visit, a parameter of the kernel.
3. Whether to also test an entry criterion on baseline severity.

**Routes.**

| Route | What it does | Cost and risk |
|:--|:--|:--|
| 1. Conditional append in the paper 02 driver | Keeps every stored draw. Builds the covariance of the design with the week-0 nodes and draws those nodes from their exact conditional given the nodes already drawn | Medium. Stored A4 stays identical, so the guard and the pairing hold. Needs the component columns, the per-path mean and covariance exposed from the generator (not confirmed), and a moment test of $Y_0$ against the extended matrix |
| 2. A design feature in `gxn1` | Allow a zero first spacing, replace the `BL` row with $Y_0$, add a switch for $BR$ at baseline | Larger. `gxn1` has no A4 analysis yet (CR2 and half-life selection), and the dropout machinery is not ported, so families 2 to 5 would not be covered |
| 3. Prepend a week-0 timepoint to the old designs | Refits everything | Changes every stored draw, so A4 would have to be rerun and could not be paired with the stored results. Not recommended |

: Table 4. Routes to a baseline generated as a visit. The costs are
estimates, not measurements.

**Result of the generated-baseline run (script 77, 78).** We ran route 3
in a reduced form that does not need pairing with stored results: the
Hybrid design with a week-0 timepoint (off drug, expectancy 0, four
weeks before the first visit), $N = 70$, $t_{1/2} = 0.5$, $\rho \in
\{0.5, 0.7, 0.9\}$, $c_{bm} \in \{0, 0.30\}$, 1,000 trials per cell. The
extra node changes every draw, so all four analyses were fitted to the
same new trials and compared within the run: A4 (no row), the old
noise-free row ($Y = BL$), the generated visit with BR acting at
baseline, and the generated visit without BR at baseline ($Y = BL - TV_0
- PB_0$). The baseline SD is 23.1 with BR and 18.4 without.

| $\rho$ | Old row | Visit, BR on | Visit, BR off |
|--:|--:|--:|--:|
| 0.5 | +0.108 (0.012) | +0.040 (0.012) | +0.071 (0.012) |
| 0.7 | +0.080 (0.011) | +0.073 (0.012) | +0.077 (0.012) |
| 0.9 | -0.002 (0.012) | +0.041 (0.011) | +0.027 (0.011) |

: Table 4a. Power of A4 with a baseline row minus power of A4, $c_{bm} =
0.30$, paired on the trial (SE in parentheses). Size at $c_{bm} = 0$:
A4 0.036, 0.049 and 0.051; with the generated visit 0.043, 0.052 and
0.054, at $\rho$ = 0.5, 0.7 and 0.9.

Evidence status: verified, from `baseline-visit-{diffs,rates}.csv`. The
gain does not vanish when the baseline is generated as a visit. At
$\rho = 0.9$, where the old row gave nothing, the visit gives +0.03 to
+0.04 (2.5 to 3.8 SE). At $\rho = 0.5$ and 0.7 the visit keeps 0.04 to
0.07. Size is inside the 0.04 to 0.06 band except A4 at $\rho = 0.5$
(0.036, conservative). The row raises the share of trials that choose a
half-life of 2 weeks or more at $\rho = 0.5$ (0.08 without, 0.31 with)
and at 0.7 (0.01 and 0.07), which the independent check also saw. What
the run does not cover: one design, one $N$, one $c_{bm}$, one gap, no
measurement error at the baseline beyond the process's own visit
variation, a predictive-only biomarker, and the same shared biomarker
main effect at baseline (checks 2 and 4 remain open).

We recommend route 1 first, on the base grid and the serial-correlation
family, with $BR$ on and off. We do not predict the result. A baseline
correlated with visit 1 may reduce the loss at $\rho = 0.9$, and it
shares error with visit 1, so the net effect on power is unknown.
Route 2 is the long-term home and should follow if the result changes
the recommendation.

## 5. What the change would require

**Evidence.** Four checks, in order of importance.

1. *A generated baseline visit* (Section 4; done in a reduced form,
   script 77, Table 4a; the full grid is not run). Run A4 and A4b on the base
   grid and the serial-correlation family, with $BR$ at baseline on and
   off, and a gap before the first visit. Report the gain, the size and
   the loss at $\rho = 0.9$.
2. *Variants of A4b and a harsher baseline.* The freed-biomarker (A4bs)
   and covariate (A4c) variants are done (Section 3.9) and do not beat
   A4. A separate baseline residual variance (`nlme::varIdent`) is still
   untested. Add an entry criterion on baseline severity. Check size as
   well as power. Any A4b recommendation must now say that it rests on
   the shared biomarker effect at baseline, and must test that
   assumption, for example against a DGP in which the biomarker acts
   differently at baseline.
3. *The paper's evidence standard.* Run A4b under the second parameter
   set (all A4b runs used the published set only), in family S on fresh
   seeds and in the large-$N$ size cells. Run the oracle with the row in
   families 2 to 5. Restate the size equivalence for A4b.
4. *A prognostic biomarker.* Check the size of A4b in at least the
   constant-shift prognostic cell that paper 02 discusses.

A fifth item is smaller. Four of 47,000 trials failed the pairing
guard, coverage of the A4b interval was not computed, and the row
changes the half-life selected (at $\rho = 0.5$, the independent check
found the 2-week candidate chosen in 37 percent of trials with the row
and 13 percent without).

**Manuscript.** The change is not a substitution of one label. The
following would need to be redone or rewritten.

- The methods section, which states that no analysis in the paper uses
  the baseline visit.
- The ladder figures and tables, with the row crossed with every rung.
  A0b, A2b, A3b and A4b exist (Section 3.13); A1b does not and would
  need a run. The labels would be the suffix b on each rung, replacing
  the temporary A4b.
- The A0 description, which presents A0 as the published analysis
  although it omits the baseline row (Section 2.4).
- The recommendation section and conclusion 5, including the A4 against
  A2 margins and the advice to use A2 under the crossover design.
- The calibration section (bias, SE ratio and coverage), for A4b.
- The dropout results, with a stated rule for the baseline of a patient
  who later drops out.
- The agreed revision plan (`docs/80`), which does not include this
  change.

## 6. Independent check

A separate agent reviewed the question from the evidence, without this
draft or any stated opinion. Its verdict was the same as ours: keep A4
as the recommended test and add the row as a conditional option. All
figures in this section were computed by the agent from the two
`all.rds` files unless marked otherwise. We did not recompute them.

**Points that agree with this note.** Size is never inflated (Hybrid
null cells, about 16,000 trials: A4 0.050; A4b 0.048, 0.048, 0.045 and
0.041 at $m = 0$, 0.5, 1 and 1.5). The Hybrid power gain with an noise-free
baseline is positive in all 41 alternative cells (36 beyond 2 paired
SE); at $m = 0.5$, in 39 of 41. At $m = 1$ it is +0.059, +0.026,
-0.030, +0.060 and +0.015 in families 1 to 5, and at $m = 1.5$ it is
-0.014, -0.011, -0.083, 0.000 and -0.065, with 10 cells losing beyond
2 SE. At $\rho = 0.9$ the noise-free baseline adds +0.008 and +0.012.

**Points added by the check.**

1. A4b is not the best way to add the row (Section 3.7).
2. The multiple $m$ is not an instrument error (Section 4).
3. The independent noise may overstate the loss at high $\rho$
   (Section 3.2).
4. Family 1 pools three designs. The Hybrid reference gain is +0.167
   (SE 0.013), not +0.171. The largest gain, +0.230 in OL+BDC at the
   reference alternative, does not apply to a Hybrid recommendation.
5. Non-convergence falls from 62 to 6 of 47,000 fits with the row, and
   the alternative SE-to-SD ratio at the Hybrid reference cell rises
   from 0.88 (A4) to 0.92 (A4b, noise-free baseline).
6. Under dropout the first visit is never dropped and the baseline row
   is kept for every patient, so dropout before any post-baseline visit
   is not represented.
7. Family 2 size. A4b is conservative there: 0.048 with an noise-free
   baseline against 0.055 for A4, and 0.039 at $m = 1.5$ (difference
   -0.017, SE 0.006). This does not threaten validity, but part of the
   power loss under noise in that family is a size effect.
8. Mean shape. The row sits at $t = 0$, where the Gompertz mean is
   nonlinear, while the model is linear in $t$. With a predictive-only
   biomarker the interaction estimate is unaffected (relative estimate
   1.00 to 1.04 for A4b against 0.91 to 1.01 for A4). With a prognostic
   biomarker the effect is untested (inferred).
9. The comparison itself was checked. The agent read the pairing, the
   (source, replicate) unit for the paired SE, the sort before CR2, the
   seeds and the order of the noise draw, and found nothing that favors
   either analysis. The plain A4 refit matched the stored result in
   46,996 of 47,000 trials, and the noise-free refit in script 61
   matched the stored A4b in all 1,840 guard trials (maximum difference
   0).
10. The noise scale $s_{visit}$ is estimated in each trial from the same
    data, a minor point.
11. The superiority rule is stated in `docs/86` as set before the run.
   The agent found no artifact to confirm the timing, and neither have
   we.

**Wording the check recommends if the paper goes out now.** Report the
result in place of the limitation that no analysis uses the baseline
visit: size at or below nominal in every family; a Hybrid power gain of
4 to 17 points with an error-free baseline; most of it kept at half the
visit-level SD; roughly a third to a half kept at equal SD in families
1, 2 and 4; none at high serial correlation; and a loss of up to 18
points in one cell at $\rho = 0.9$ with large baseline error. State that
the gain is an upper bound. Do not describe A4b as superior in every
family.

## 7. Options

| Option | Advantage | Cost or risk |
|:--|:--|:--|
| A. Keep A4; no mention | No new work | Omits the largest power gain found |
| B. Keep A4; report A4b as a sensitivity analysis with a conditional recommendation | Supported by current evidence; modest rewriting | The headline understates what a good baseline offers |
| C. Replace A4 with A4b now | Largest stated power | Rests on an untested baseline model; wrong at $\rho = 0.9$ or with a noisy baseline in the crude test; size standard unmet |
| D. Run the four checks, then make A4b the recommendation where a baseline exists | Recommendation matches the evidence | About four further runs and a larger revision |

: Table 5. Options for paper 02.

We recommend option D, with option B as the text if the paper must go
out before the checks are done.

The A1b to A4b results of Section 3.14 do not change this recommendation. They
show that A2b to A4b keep size in all four extension studies. They
do not test the generated baseline, the main open point of option D.

**Wording for option B (supported now).** For a trial with a
pre-exposure baseline assessment, adding the baseline as an outcome row
to A4 raised power by 4 to 17 points when the baseline was noise-free and by
2 to 13 points when independent noise of half the visit-level SD was
added to it. The gain fell to zero at noise of about 0.7 to 1.5 times
the visit-level SD, depending on the scenario, and was absent under
serial correlation of 0.9. The baseline in the simulation has no
visit-level variation. A baseline generated as a visit kept most of the
gain in a reduced run (Table 4a) but has not been tested beyond the
Hybrid design at $N = 70$. When the biomarker coefficient at baseline was freed, or the
baseline was entered as a covariate, the gain was absent (differences
from A4 of $-0.03$ to $+0.006$), so the gain depends on assuming the
same biomarker main effect at baseline as at later visits. When most of the natural-course deviation was persistent per patient, A4b lost 5 to 10 points against A4 (a different
DGP and a lower power level; Section 3.10). Size was unchanged. We have not examined a prognostic biomarker, or a baseline generated
as a visit correlated with the next visit.

**Wording for option D (after the checks, if they hold).** For a Hybrid
trial with a predictive-only biomarker and a pre-exposure baseline
whose variance and correlation with visit 1 fall within the range the
generated-baseline test supports (check 1), we recommend A4 with the
baseline row. For a trial without such a baseline, or with strong serial
correlation, we recommend A4. The range would come from check 1.

## 8. Limitations of this review

- The break-even values in Table 2 are linear interpolations over a
  three-point grid.
- Tables 1 and 3 give cell means of paired differences without standard
  errors.
- The explanation offered for the $\rho = 0.9$ result is not verified.
- The noise run is a crude proxy for a real baseline (Section 4). The
  generated-baseline run (Table 4a) is reduced: Hybrid, $N = 70$, one
  $c_{bm}$, one gap.
- Section 4's route costs are estimates, and the route 1 requirement
  that the generator expose its components and covariance was not
  confirmed.
- All results use the published parameter set and regenerated trials.
  Family S and the large-$N$ cells are not covered.
- Section 6 rests on one independent agent's computations and
  reading, not a second human review.
- The check of the published analysis covers `implementations/original`
  only.
- Section 3.13 uses the noise-free baseline and the published
  parameter set only, omits A1b, and had one unmatched A2 trial in the
  pairing guard. Its cell-level counts and calibration ratios were not
  read.
- Section 3.12 uses the same DGP as Section 3.11, with persistence on
  `tv` and `pb` only, one $c_{bm}$ and one half-life; the contrast standard
  errors are upper bounds.
- Section 3.11 uses the `gxn1` DGP with a linear-in-dose effect, one
  $c_{bm}$ (0.25) and one half-life (0.5 week), 300 trials per cell, and A4
  and A4b with the constant exposure-weighted indicator. The ramp length
  comes from the PACT trial; the effect-compartment time constant has no
  support in the trials read. It was not crossed with Section 3.10.
- Section 3.10 uses the `gxn1` DGP with the published constants, one
  $c_{bm}$ (0.25), persistence applied to `tv` and `pb` together and not
  to `br`, and 300 trials per cell; the persistent share in real trials is
  unknown. Its power level differs from that of the paper 02 runs.
- Section 3.9 compares the variants at the reference alternative and
  with noise at $m = 1$ only, on the published parameter set. The
  mechanism (the shared biomarker restriction) is inferred from the
  contrast of A4b with A4bs and from `docs/45`, not isolated separately.

## Reproducibility

- Results: `docs/86`, from scripts 59 to 62 in
  `analysis/scripts/carryover-sensitivity/`.
- Data: `analysis/data/carryover-sensitivity/published/a5-baseline/`
  and `a5-noise/` (`all.rds` in each).
- `analysis/scripts/carryover-sensitivity/63-a5-review-tables.R`
  computes Tables 1 to 3 and the break-even values from the two
  `all.rds` files (rejection at $p < 0.05$, paired on the trial) and
  writes `a5-review-table{1,2,3}.csv` beside `a5-noise/all.rds`. Its
  output reproduced the tables above.
- Section 3.13: `75-run-ladder-baseline.R` (data in
  `published/ladder-baseline/`, with `all.rds`, `guard.rds` and
  `meta.rds`) and `76-ladder-baseline-summary.R`, which writes
  `ladder-baseline-family.csv` and `ladder-baseline-cell.csv`. The A4b
  rows are the A4b rows of `a5-baseline/all.rds`. The trial files are not
  committed.
- Section 3.12: `72-ramp-persistence-cross.R` (data in
  `analysis/data/carryover-sensitivity/ramp-persistence/`) and
  `73-ramp-persistence-summary.R`, which writes
  `ramp-persistence-rates.csv`.
- Section 3.11: `70-dose-ramp-comparison.R` (data in
  `analysis/data/carryover-sensitivity/dose-ramp/`) and
  `71-dose-ramp-summary.R`, which writes `dose-ramp-rates.csv`. The
  dose-ramp options are specified in `docs/84` Section 7.8.
- Section 3.10: `68-persistent-nuisance.R` (data in
  `analysis/data/carryover-sensitivity/persistent-nuisance/`) and
  `69-persistent-nuisance-summary.R`, which writes
  `persistent-nuisance-{diff,rates}.csv`. The `gxn1` progression presets
  (`persistent_nuisance`) are specified in `docs/84` Section 7.8.
- Section 3.9: `64-run-a5-variants.R` (data in
  `published/a5-variants/`, with `all.rds`, `meta.rds` and the guard
  result) and `65-a5-variants-summary.R`, which writes
  `a5-variants-family.csv`. The trial files are not committed.
- Section 6 figures come from the independent agent's scratch scripts,
  which are in the session scratchpad and not in the repository. We did
  not recompute them, except where they match Tables 1 to 3.
