---
linestretch: 1.2
geometry: 'left=0.5in,right=2in,top=1in,bottom=1in'
header-includes:
  - \usepackage{float}
  - \floatplacement{figure}{H}
---

# D11. The Hybrid design: response components, the biomarker band and the analysis model
*2026-12-15 10:18 PST*

Author: pmsimstats team

Status: first draft, revised from `docs/legacy/40` on 2026-12-15. It has
had no referee pass and no review by a second author. Sections 3.1 to
3.6 were recomputed in gxn1 under the refined process. Section 3.8
quotes the Monte Carlo results of `docs/40` Section 9, which used the
published construct, and they have not been rerun. Derivations are cited
to D4 and to `analysis/report/01-dgp-mean-moderation-vs-mvn/planning/
story-08-closed-form-results.md` and are not repeated.

## 1. Purpose, prerequisites and evidence regime

This document explains how the Hybrid design works, what its
data-generating process assumes, and how the analysis model relates to
that process. The Hybrid design is the open-label, blinded
discontinuation and crossover design of Hendrickson et al. [1]. Its
center is Section 3.4. There the biomarker-by-drug interaction is drawn
as a band on the expected response trajectory, and the estimand becomes
a difference in band width.

The document replaces `docs/40`, which used the published construct. It
adds three things. First, every number of Sections 3.1 to 3.6 comes from
gxn1 under the refined process. Second, the band is drawn under the
proportional correlation profile on the average-matched scale, the
profile adopted for paper 01 on 2026-12-15. Third, the band is compared
across four profiles at the same correlation. The theory of the band is
in D4 Section 3.1.1, and the student tutorial is in D9 Section 3.3. Both
still use the earlier profiles.

The reader needs the interaction estimand $\beta_{bm:D}$ and the paired
contrast E9 (D1, D4), and the anchored carryover rule (D3).

### 1.1 Evidence labels

'Reproduced 2026-12-15' means we computed the value for this document
with the script named in Section 5. 'Quoted (docs/40)' means the value is
taken from `docs/40` and was not rerun. 'Derived' means the value follows
from an equation. Closed-form values are exact and carry no Monte Carlo
standard error (MCSE). Simulated values carry the replicate count of
their source.

### 1.2 Evidence regimes

| Tag | Regime | Where it applies |
|---|---|---|
| H1 | Refined process in gxn1 (`f59de7f` plus the uncommitted average-matched option of 2026-12-15). Separable AR(1) with $\rho = 0.7$ per week, $c_1 = 0.2$, anchored carryover, re-exposure restarts the ramp, stop on non-positive-definite matrices. Proportional profile on the design-wide average-matched scale unless stated. $c_{bm} = 0.25$, $N = 70$, Hybrid allocation 18, 18, 17, 17. Closed form. | Sections 3.1 to 3.6, reproduced 2026-12-15 |
| H2 | Published construct of commit `58b32a9`. Compound symmetry with $\rho_{cs} = 0.8$, step or graded rule, anchored carryover since 2026-10-09, fixed allocation. Monte Carlo with 500 or 1,000 replicates. | Section 3.8 and the mixture result of Section 3.6, quoted (docs/40) |

Table: Evidence regimes used in this document

H1 is regime R5 of D5 with the proportional profile in place of the
graded rule. D10 Section 3.4 should receive it as a new master regime
(Section 6, item 1).

### 1.3 Notation

Notation follows `analysis/report/NOTATION.md`. The symbols used most
are listed below.

| Symbol | Meaning |
|---|---|
| $w_t$ | calendar week of visit $t$: 4, 8, 9, 10, 11, 12, 16, 20 |
| $t_{od}$, $t_{sd}$, $t_{pb}$ | time on drug, time since discontinuation, time under expectancy |
| $\eta_t$ | design expectancy: 1 open label, 0.5 blinded |
| $t_{1/2}$ | carryover half-life, weeks |
| $BR$, $PB$, $TV$ | drug response, expectancy response, natural course |
| $S_{it}$ | total improvement, $TV_{it} + PB_{it} + BR_{it}$ |
| $\mu_{BR,t}$ | mean drug response at visit $t$ |
| $\sigma_{BR}$, $\sigma_{bm}$ | SD of $BR$ (8) and of the biomarker (15.36 mmHg) |
| $z_i$ | standardized biomarker |
| $c_{bm}$ | biomarker-response correlation strength |
| $g_t$ | correlation profile, $\mathrm{Cor}(B_i, BR_{it}) = c_{bm}\,g_t$ |
| $W_t$ | band width at visit $t$, $2\,\mathrm{Cov}(z_i, S_{it})$ |
| $\bar W_{\text{on}}$, $\bar W_{\text{off}}$ | band width averaged over a path's on-drug and off-drug visits |
| $\mathcal G$ | design-wide on-minus-off band difference over $2 c_{bm} \sigma_{BR}$ |

Table: Notation of this document

**Sign convention.** The components are reductions in symptom severity.
They enter the score with a negative sign, so drug effects and the
interaction are negative and $c_{bm}$ is positive.

## 2. Summary for a clinician

1. **The design asks a question about individuals.** The question is
   whether baseline standing blood pressure predicts how much a patient
   improves on prazosin. Every patient is observed on and off drug.
   Each patient therefore supplies an on-minus-off difference
   (Section 3.1).
2. **Only the drug response differs between the four paths.** Natural
   course and expectancy follow the same calendar and blinding in every
   path (Section 3.2, Figure 2).
3. **The drug response builds slowly.** It reaches 3% of its ceiling
   after one week on drug, 39% after four and 84% after eight. It starts
   again from zero at re-exposure (Section 3.3).
4. **The interaction is a band.** Patients with high and low biomarker
   values have expected trajectories that separate on drug and close
   off drug. The estimand is how much wider the band is on drug than
   off drug (Section 3.4, Figure 4).
5. **Under the refined process the band grows with the drug response.**
   It is narrow early in open label and widest at the end of it. It
   narrows again as the carryover fades. At a half-life of 1 week the
   on-minus-off difference keeps 67% of its value without carryover,
   against 76% under the decaying profile. Closed-form power at
   $N = 70$ falls from 0.290 to 0.154 (Section 3.4).
6. **The analysis is deliberately simpler than the process.** Its time
   terms add noise to the interaction but no bias, because the biomarker
   is unrelated to natural course and expectancy (Sections 3.6, 3.7).

## 3. Main text

### 3.1 The trial and its question

Hendrickson et al. designed their simulation to plan a trial of prazosin
for posttraumatic stress disorder, registered as NCT03539614 [1]. The
hypothesis was that standing systolic blood pressure at baseline predicts
the symptom reduction that prazosin produces. A post hoc analysis of an
earlier parallel-group trial had suggested it [1, 2]. The estimand is
therefore a treatment-by-biomarker interaction, not a treatment effect.

A parallel-group trial answers this question poorly. A patient on
placebo carries no information about their own drug response. A design
in which every patient is observed on and off drug supplies a
within-person contrast for each patient. The interaction then becomes a
question about how those contrasts vary with the biomarker.

![The Hybrid design. Each row is a path. Blue intervals are on drug. The figure is unchanged from `docs/40`, since the design is the same.](figures/40-fig1-hybrid-design.png)

The Hybrid design has three phases (Figure 1).

- **Open label, weeks 0 to 8.** Every patient starts on drug and knows
  it. Hendrickson et al. included the phase so that acutely
  symptomatic patients could enroll [1]. Its visits are on drug at full
  expectancy, $\eta_t = 1$.
- **Blinded discontinuation, weeks 8 to 12.** Patients are told they may
  be switched to placebo. Every path is on drug at week 9. The first
  randomization stops the drug after week 9 or after week 10. Expectancy
  is 0.5.
- **Crossover, weeks 12 to 20.** Two 4-week blinded periods, one on drug
  and one on placebo, in an order set by the second randomization.
  Expectancy is 0.5.

The four paths cross the two stopping times with the two crossover
orders. Patients are allocated in fixed numbers, 18, 18, 17 and 17 at
$N = 70$. The gxn1 preset `design_paper01('Hybrid')` reproduces the
clocks below (reproduced 2026-12-15).

| Path | Drug state | $t_{od}$ (weeks) | $t_{sd}$ (weeks) |
|---|---|---|---|
| 1 | 1 1 1 1 0 0 1 0 | 4 8 9 10 0 0 4 0 | 0 0 0 0 1 2 0 4 |
| 2 | 1 1 1 1 0 0 0 1 | 4 8 9 10 0 0 0 4 | 0 0 0 0 1 2 6 0 |
| 3 | 1 1 1 0 0 0 1 0 | 4 8 9 0 0 0 4 0 | 0 0 0 1 2 3 0 4 |
| 4 | 1 1 1 0 0 0 0 1 | 4 8 9 0 0 0 0 4 | 0 0 0 1 2 3 7 0 |

Table: Drug state, time on drug and time since discontinuation by visit
for the four Hybrid paths (H1, reproduced 2026-12-15)

The paths differ in drug state only at weeks 10, 16 and 20. Time on drug
restarts from zero at re-exposure, so it is 4 weeks at the crossover's
on-drug visit.

### 3.2 The three response components

The score is baseline minus the total improvement,

$$
Y_{it} = \mathrm{BL}_i - S_{it}, \qquad S_{it} = TV_{it} + PB_{it} + BR_{it}.
$$

Each component has its own mean trajectory and its own clock.

| Component | Clock | Mean at visit $t$ | SD |
|---|---|---|---|
| $BR$ | time on drug $t_{od}$ | $G(t_{od}; 10.99, 5, 0.42)$, plus carryover | 8 |
| $PB$ | time under expectancy $t_{pb}$ | $\eta_t\,G(t_{pb}; 6.51, 5, 0.35)$ | $10\,\eta_t$ |
| $TV$ | calendar time $w_t$ | $G(w_t; 6.51, 5, 0.35)$ | 10 |

Table: Clock, mean trajectory and SD of each component (parameters of
`spec_hendrickson()` in gxn1, equal to the published `extracted_rp`)

Baseline has mean 83.07 and SD 18.48 CAPS points. The biomarker has mean
124.33 and SD 15.36 mmHg. The $BR$ curve was fitted to the difference
between the prazosin and placebo arms of an earlier trial [2]. The split
of the placebo-arm trajectory into $TV$ and $PB$ is an assumption, the
tabula rasa assumption of equal parameters [1].

Expectancy acts twice. It scales the mean of $PB$ and also its standard
deviation. Blinding at week 9 therefore halves the expectancy response
and its variability.

$TV$ and $PB$ have the same means in every path, because the paths
share the visit weeks and the blinding pattern. Only $BR$ differs
between paths.

| Week | 4 | 8 | 9 | 10 | 11 | 12 | 16 | 20 |
|---|---|---|---|---|---|---|---|---|
| $TV$, all paths | 1.86 | 4.79 | 5.24 | 5.59 | 5.85 | 6.03 | 6.39 | 6.48 |
| $PB$, all paths | 1.86 | 4.79 | 2.62 | 2.79 | 2.92 | 3.02 | 3.19 | 3.24 |
| $BR$, path 1 | 4.28 | 9.22 | 9.79 | 10.19 | 0 | 0 | 4.28 | 0 |
| $BR$, path 2 | 4.28 | 9.22 | 9.79 | 10.19 | 0 | 0 | 0 | 4.28 |
| $BR$, path 3 | 4.28 | 9.22 | 9.79 | 0 | 0 | 0 | 4.28 | 0 |
| $BR$, path 4 | 4.28 | 9.22 | 9.79 | 0 | 0 | 0 | 0 | 4.28 |
| Total, path 1 | 8.01 | 18.80 | 17.66 | 18.57 | 8.77 | 9.05 | 13.86 | 9.72 |

Table: Expected component means by week, no carryover (H1, reproduced
2026-12-15, `component-means.csv`). The values agree with `docs/40`
Section 3 to two decimals.

![Expected component means in each Hybrid path without carryover (top) and with a one-week half-life (bottom). Shaded intervals are on drug. H1, reproduced 2026-12-15.](figures/d11-fig3-component-means.png)

Three features of Figure 2 matter later. The total peaks at the end of
open label, at 18.8 points in week 8. It drops at week 9, although every
patient is still on drug, because expectancy halves. Discontinuation
then produces the largest single change. The crossover's on-drug period
recovers only 4.3 points of drug response, because time on drug restarts
at zero.

**Carryover.** With $t_{1/2} > 0$ the off-drug mean of $BR$ is the mean
at the last on-drug visit times $2^{-t_{sd}/t_{1/2}}$ (anchored
carryover, D3). At $t_{1/2} = 1$ week path 1 has 5.09 at week 11 and
2.55 at week 12. Carryover affects only $BR$. Prazosin leaves plasma with
a half-life of about 2.3 hours [4]. The carryover that matters on a
weekly schedule is therefore persistence of the response, not drug in
the body.

### 3.3 The modified Gompertz curve

Each component mean is a modified Gompertz curve [3],

$$
G(t; m, d, r) = m\,\frac{\exp(-d\,e^{-r t}) - e^{-d}}{1 - e^{-d}},
$$

which passes through zero at $t = 0$ and approaches the ceiling $m$.
The displacement $d$ sets how long the curve waits before it rises. The
rate $r$ stretches or compresses time. Doubling $r$ halves every
landmark time.

![The modified Gompertz curve: the drug-response curve with its landmarks (A) and the effect of each parameter (B to D). The figure is unchanged from `docs/40`, since the curve is the same.](figures/40-fig2-gompertz-anatomy.png)

| Curve | Inflection | Half of $m$ | 90% of $m$ | Share of $m$ at weeks 1, 4, 8 |
|---|---|---|---|---|
| $BR$ | 3.8 wk | 4.7 wk | 9.2 wk | 0.03, 0.39, 0.84 |
| $TV$, $PB$ | 4.6 wk | 5.7 wk | 11.1 wk | 0.02, 0.29, 0.74 |

Table: Landmarks of the curves (quoted, docs/40 Section 4, verified there
against `gompertz-landmarks.csv`; derived from the formula)

Two properties of the curve shape the band of Section 3.4. First, the
start is slow. After one week on drug the response is 3% of its ceiling.
Second, the curve restarts from zero at re-exposure, so the crossover's
4-week on-drug period reaches 39% of the ceiling. The restart is a
modeling choice inherited by the refined process. It is not established
pharmacology (D3).

### 3.4 The interaction as a band on the trajectory

#### 3.4.1 From the correlation to the band

The mean trajectories of Figure 2 do not show the interaction, because
the interaction concerns differences between patients. Conditioning on
the biomarker makes it visible. Under covariance moderation the
biomarker is correlated with $BR$ at visit $t$ with correlation
$c_{bm} g_t$, and with no other component. Under the multivariate
normal model the expected improvement of a patient with standardized
biomarker $z_i$ is

$$
\mathbb E(S_{it} \mid z_i) = \mathbb E(S_{it}) + c_{bm}\, g_t\, \sigma_{BR}\, z_i .
$$

Patients one SD above and one SD below the biomarker mean therefore
differ by the band width

$$
W_t = 2\,c_{bm}\, g_t\, \sigma_{BR}.
$$

With $c_{bm} = 0.25$ and $\sigma_{BR} = 8$, a visit with $g_t = 1$ has a
band 4 points wide. Under mean moderation the draw shifts $BR$ by
$c_{bm}\sigma_{BR} z_i$ at on-drug visits, which gives the same band with
$g_t$ equal to the on-drug indicator.

#### 3.4.2 The estimand is a difference in band width

For one path, E9 regresses each patient's on-drug mean minus off-drug
mean on the biomarker. Its slope has expectation (derived, D4 Section
3.1.1)

$$
\beta_{bm:D} = -\,\frac{\bar W_{\text{on}} - \bar W_{\text{off}}}{2\,\sigma_{bm}}
= -\,c_{bm}\,\frac{\sigma_{BR}}{\sigma_{bm}}\,(\bar g_{\text{on}} - \bar g_{\text{off}}),
$$

where the bars average over the path's on-drug and off-drug visits. The
script checks this identity against gxn1's `path_moments()` in every
cell. They agree to $10^{-8}$ (reproduced 2026-12-15).

#### 3.4.3 Four correlation profiles

The profile $g_t$ decides where the band opens. We compare four
profiles at the same $c_{bm} = 0.25$.

- **Proportional, the refined process.** On drug and off drug,
  $g_t = \mu_{BR,t}/\bar\mu_{\text{on}}$. The divisor $\bar\mu_{\text{on}}$
  is the allocation-weighted average of $\mu_{BR,t}$ over the on-drug
  visits of the whole design. The band therefore follows the drug
  response. It ramps up on drug and fades with the carryover. The
  average on-drug $g_t$ over the design is 1, so the on-drug target
  equals that of the other profiles.
- **Decaying.** $g_t = 1$ on drug and $2^{-t_{sd}/t_{1/2}}$ off drug after
  first exposure.
- **Constant.** $g_t = 1$ at every visit where $\mu_{BR,t} \ne 0$. This is
  the step rule of the published code.
- **Mean shift on drug.** Mean moderation, with the shift only at
  on-drug visits.

Under the proportional profile the ratio of the design-wide peak to the
on-drug average is $10.19/7.224 = 1.410$ (reproduced 2026-12-15, story-09).
On path 1 at week 10 the band is therefore $4 \times 1.410 = 5.64$ points.

![The band on the trajectory under the refined process at a half-life of 0.5 week. Lines: expected total improvement at one SD above, at, and one SD below the biomarker mean. Filled points are on drug, open points off drug. Shaded intervals are on drug. H1, reproduced 2026-12-15.](figures/d11-fig4-band-on-trajectory.png)

Figure 4 shows the band on the trajectory of each path. The band is
narrow at week 4, when the drug response is 4.28 points. It is widest
at the end of the open-label phase. It narrows over the off-drug visits
as the carryover fades. It reopens at re-exposure, but only to the width
of week 4, since the response restarts at zero.

| Week | 4 | 8 | 9 | 10 | 11 | 12 | 16 | 20 |
|---|---|---|---|---|---|---|---|---|
| Drug state | on | on | on | on | off | off | on | off |
| Proportional (refined) | 2.37 | 5.11 | 5.42 | 5.64 | 1.41 | 0.35 | 2.37 | 0.01 |
| Proportional, peak scale | 1.68 | 3.62 | 3.85 | 4.00 | 1.00 | 0.25 | 1.68 | 0.01 |
| Decaying | 4 | 4 | 4 | 4 | 1.00 | 0.25 | 4 | 0.02 |
| Constant | 4 | 4 | 4 | 4 | 4 | 4 | 4 | 4 |
| Mean shift on drug | 4 | 4 | 4 | 4 | 0 | 0 | 4 | 0 |

Table: Band width $W_t$ in CAPS points on path 1 at a half-life of 0.5
week, $c_{bm} = 0.25$ (H1, reproduced 2026-12-15, `band-width.csv`)

![Band width by visit on path 1 under the four profiles, at half-lives of 0, 0.5 and 1 week. The horizontal line is the 4-point band of a visit with $g_t = 1$. Filled points are on drug, open points off drug. At half-life 0 the decaying, constant and mean-shift profiles coincide. H1, reproduced 2026-12-15.](figures/d11-fig5-band-width-path1.png)

Figure 5 shows what each profile does. Without carryover three profiles
coincide. The proportional profile differs only in how the band is
spread over the on-drug visits. With carryover the constant profile
keeps the band fully open off drug. The on-minus-off difference, and
with it the estimand, is then exactly zero. The decaying and
proportional profiles both narrow the off-drug band. The proportional
profile places more of the on-drug band at weeks 8 to 10 and less at
weeks 4 and 16. The mean shift closes the band the moment the drug
stops, so it does not depend on the half-life.

![Band width by visit under the refined process, all paths, at five half-lives. H1, reproduced 2026-12-15.](figures/d11-fig6-band-width-all-paths.png)

#### 3.4.4 Per-path slopes

| Profile | $t_{1/2}$ | Path 1 | Path 2 | Path 3 | Path 4 |
|---|---|---|---|---|---|
| Proportional (refined) | 0 | $-0.136$ | $-0.136$ | $-0.124$ | $-0.124$ |
| Proportional (refined) | 0.5 | $-0.117$ | $-0.117$ | $-0.110$ | $-0.110$ |
| Proportional (refined) | 1 | $-0.089$ | $-0.089$ | $-0.084$ | $-0.085$ |
| Proportional (refined) | 2 | $-0.056$ | $-0.055$ | $-0.051$ | $-0.052$ |
| Decaying | 1 | $-0.095$ | $-0.097$ | $-0.100$ | $-0.102$ |
| Constant | 0.2 to 2 | 0 | 0 | 0 | 0 |
| Mean shift on drug | 0 to 2 | $-0.130$ | $-0.130$ | $-0.130$ | $-0.130$ |

Table: Expected E9 slope by path (H1, reproduced 2026-12-15,
`slopes-by-path.csv`)

Paths 1 and 2 carry larger slopes than paths 3 and 4 under the
proportional profile. Their open-label runs include week 10, where the
drug response is largest. Under the decaying profile the order reverses
with carryover. Path 4 then has the largest slope, because its off-drug
visits lie up to 7 weeks after stopping. Under the refined process the
earlier advantage of path 4 under carryover is therefore smaller. At a
1-week half-life the four paths lie within 0.005 of each other.

#### 3.4.5 Attenuation and power

We summarize the design-wide effect of carryover by
$\mathcal G$, the allocation-weighted on-minus-off band difference
divided by $2 c_{bm}\sigma_{BR}$. It equals 1 without carryover under
every profile except the peak scale.

![Design-wide on-minus-off band difference against the half-life, by profile. H1, reproduced 2026-12-15.](figures/d11-fig7-band-difference-by-half-life.png)

| $t_{1/2}$ | Proportional (refined) | Decaying | Constant | Mean shift | Proportional, peak scale |
|---|---|---|---|---|---|
| 0 | 1.000 | 1.000 | 1.000 | 1.000 | 0.709 |
| 0.2 | 0.987 | 0.991 | 0 | 1.000 | 0.700 |
| 0.5 | 0.871 | 0.906 | 0 | 1.000 | 0.617 |
| 1 | 0.668 | 0.755 | 0 | 1.000 | 0.473 |
| 2 | 0.408 | 0.551 | 0 | 1.000 | 0.289 |

Table: Design-wide on-minus-off band difference $\mathcal G$ (H1,
reproduced 2026-12-15, `band-difference-by-half-life.csv`)

The closed form of D4 and story-08 converts the slope to power. At
$N = 70$ the pooled E9 power is as follows.

| $t_{1/2}$ | Proportional (refined) | Decaying | Constant | Mean shift | Proportional, peak scale |
|---|---|---|---|---|---|
| 0 | 0.290 | 0.290 | 0.290 | 0.283 | 0.168 |
| 0.2 | 0.284 | 0.285 | 0.050 | 0.283 | 0.165 |
| 0.5 | 0.230 | 0.246 | 0.050 | 0.283 | 0.138 |
| 1 | 0.154 | 0.184 | 0.050 | 0.283 | 0.101 |
| 2 | 0.088 | 0.120 | 0.050 | 0.283 | 0.069 |

Table: Closed-form power of the pooled E9 test, Hybrid, $N = 70$,
$c_{bm} = 0.25$ (H1, reproduced 2026-12-15, `slopes-by-path.csv`; the
refined column equals script 91's `int-closed-form.csv`)

The on-drug target is $-0.1304$ for the proportional profile and
$-0.1302$ for the others. The difference is the rounding of the
allocation at $N = 70$ (story-10). The peak scale has target $-0.0924$,
smaller by the factor 1.410. That factor, not the carryover, is why the
peak-scale column has the lowest power at every half-life.

The mean shift has slightly lower power than the covariance profiles
without carryover, 0.283 against 0.290. The shift adds variance to the
drug response, while the covariance profiles leave its variance at
$\sigma_{BR}^2$ (derived).

### 3.5 The correlation structure

The refined process draws each patient's 26 variables jointly from a
multivariate normal distribution. These are the biomarker, baseline,
and $TV$, $PB$ and $BR$ at 8 visits. The correlation matrix has four
parts (Figure 8).

- **Within each component, AR(1) in calendar weeks.** The correlation
  between visits $s$ and $t$ is $0.7^{|w_t - w_s|}$. Adjacent weekly
  visits correlate 0.7, and visits four weeks apart 0.24.
- **Across components, separable.** The cross-correlation is $c_1 = 0.2$
  times the within-component kernel.
- **Biomarker and $BR$: $c_{bm}\,g_t$.** The biomarker is uncorrelated with
  baseline, $TV$ and $PB$.
- **Baseline is uncorrelated with every response component.**

![The correlation matrix of path 1 under the refined process at a half-life of 0.5 week. H1, reproduced 2026-12-15.](figures/d11-fig8-correlation-matrix.png)

**Feasibility.** Under the refined process at $\rho = 0.7$ every Hybrid
cell is positive definite at $c_{bm} = 0.25$. The bound on $c_{bm}$ under
the proportional profile is 0.438 without carryover and rises to 0.570
at a half-life of 2 weeks (H1, reproduced 2026-12-15). Under the
compound-symmetry construct with an on/off profile the bound is 0.256
(D4, `docs/36`).

**The outcome is not compound symmetric.** The covariance of $Y$ on
path 1 without the interaction is computed from the construct below.

| Week | 0 | 4 | 8 | 9 | 10 | 11 | 12 | 16 | 20 |
|---|---|---|---|---|---|---|---|---|---|
| Variance | 342 | 710 | 710 | 599 | 599 | 599 | 599 | 599 | 599 |
| Correlation with next visit | 0.694 | 0.606 | 0.846 | 0.871 | 0.871 | 0.871 | 0.674 | 0.674 | |
| Correlation with baseline | 1 | 0.694 | 0.694 | 0.755 | 0.755 | 0.755 | 0.755 | 0.755 | 0.755 |

Table: Variance and correlation of the outcome $Y$ on path 1, refined
process, $c_{bm} = 0$ (H1, reproduced 2026-12-15,
`outcome-covariance-path1.csv`)

The variance drops at blinding because the $PB$ standard deviation
halves. Baseline carries no noise of its own, so its covariance with
every later visit equals its variance, 342. Correlation falls with the
gap between visits. A random intercept alone cannot represent this
structure. The recommended analysis adds `corCAR1` (Section 3.7).

### 3.6 What the design identifies

$TV$ and $PB$ have the same means in every path at a given visit. A
comparison between paths at the same visit therefore isolates $BR$ and
rests on the randomization alone. The Hybrid design offers such
comparisons at weeks 10, 16 and 20. With carryover it also offers them
at weeks 11 and 12, where the time since stopping differs. Comparisons
within a path are far more numerous but rest on modeling time and
expectancy.

| Comparison | Identifies | Relies on |
|---|---|---|
| Between paths, same visit (weeks 10, 16, 20) | $BR$ | randomization |
| Within a path, open label against blinded, on drug (weeks 8, 9) | the expectancy drop, $G(8) - 0.5\,G(9) = 2.17$ points | the expectancy model and the belief curve |
| Within a path, on drug against off drug | $BR$ plus time and expectancy differences | the time and expectancy terms |
| Any of these by the biomarker | $\beta_{bm:D}$ | the biomarker being unrelated to $TV$ and $PB$ |

Table: Comparisons the Hybrid design makes possible (quoted, docs/40
Section 7; derived for H1, since the means are unchanged)

**The interaction is protected by an assumption, the drug effect by the
randomization.** The interaction is estimated from how the within-person
contrast varies with the biomarker. The biomarker is unrelated to $TV$
and $PB$ in the process. Misfit of the time and expectancy terms
therefore adds noise to the interaction but no bias. The drug main
effect has no such protection.

Under the published construct, putting all 70 patients on one path
changed interaction power by at most 0.04 (quoted, docs/40 Section 7,
from `docs/37` Section 6, H2, 1,000 replicates per cell). This has not
been rechecked under H1. The table of Section 3.4.4 suggests the answer
differs by path under the proportional profile, since paths 1 and 2 carry larger slopes.
With one open-label and one blinded level of expectancy, the data
identify only the product of the expectancy weight and the $PB$ ceiling.
The value 0.5 is an assumption.

### 3.7 Building the analysis model

The process's mean structure, for a patient in path $q$, is

$$
\mathbb E(Y_{it} \mid z_i) = \mu_{\mathrm{BL}} - TV(w_t) - \eta_t\,PB(t_{pb}) - BR_q(t) - c_{bm}\,g_t\,\sigma_{BR}\, z_i .
$$

An analysis model replaces each part with something estimable. The
published model was `Sx ~ bm + Db + t + bm*Db + (1|ptID)` with `lmer`.
Its linear `t` stands in for $TV$ and $PB$. Its expectancy term `De` was
switched off for collinearity with `Db`. Their correlation in the Hybrid
long data is 0.59 (quoted, docs/40 Section 8). The recommended analysis
of this project, F1, is

`Y ~ bmc + t + Dbc + bmc:Dbc + De + bmc:De`,

with a random intercept, `corCAR1(form = ~ t | ptID)`, and CR2
cluster-robust standard errors with Satterthwaite degrees of freedom
(D6). Each term answers a feature of Sections 3.2 to 3.5.

- **`bmc`.** The centered biomarker makes the drug coefficient the effect
  at the average biomarker.
- **`t`.** A linear stand-in for natural course.
- **`Dbc`.** The exposure-decayed drug indicator. It is 1 on drug,
  $2^{-t_{sd}/t^a_{1/2}}$ off drug after first exposure, and 0 before.
  It answers the carryover of Section 3.2.
- **`De` and `bmc:De`.** The expectancy step at blinding, and protection
  against a prognostic biomarker (D6).
- **`corCAR1`.** The serial correlation of Section 3.5.

No term represents the ramp of the drug response within an on-drug run.
Under the proportional profile the band follows that ramp
(Section 3.4). The single `bmc:Dbc` coefficient therefore estimates an
average over on-drug visits whose band widths range from 2.37 to 5.64
points on path 1. Whether a term in $\mu_{BR,t}$ would gain power has not
been examined (Section 6, item 4).

### 3.8 Does the form of the time adjustment matter?

This section quotes `docs/40` Section 9 under regime H2. It has not been
rerun under H1. Three time adjustments were compared on the same
simulated trials: linear `t`, `ns(t, df = 3)` and `factor(t)`. The
setting was compound symmetry, $N = 70$, strength 0.25, and three
profiles at half-lives 0, 1 and 2 weeks. There were 500 replicates per
cell and 1,000 per null cell.

**The drug effect depends on the time adjustment.** Linear time
overstated the drug coefficient by about 2 points against visit as a
factor in Hybrid. With the graded rule the population-mean limits were
$-8.21$ and $-6.25$ without carryover. The simulated means were $-8.16$
(SD 0.86) and $-5.99$ (SD 1.27). Linear time cannot follow the
expectancy drop at week 9, so the extra open-label improvement is
credited to the drug. Adding `De` removed half to four fifths of the
difference.

**The interaction does not depend on it.** In every cell the three mean
interaction estimates agreed to within 0.0009. This is what Section 3.6
predicts.

**Flexible forms traded size for power.** In Hybrid under the null with
a 1-week half-life, the Type I error was 0.056 for linear time, 0.075 for
the spline and 0.080 for visit as a factor. The MCSE is about 0.007.
Their power gains of 0.02 to 0.07 are therefore not clean improvements.
In the crossover all three forms held their size.

![Interaction power by the form of the time adjustment, with 2-SE bars. Published construct, H2, quoted from `docs/40`.](figures/40-fig8-time-adjustment-power.png)

These results predate `corCAR1`, `De` and CR2 in the recommended
analysis. Whether F1's size holds with a spline or visit factor under H1
is not known (Section 6, item 3).

## 4. Limitations

- **Closed form only for H1.** Sections 3.1 to 3.6 are exact for the
  process. The two Monte Carlo cells of gxn1's `test-closed-form-mc.R`
  confirm the proportional profile's closed form. No other cell of this
  document was simulated.
- **Section 3.8 is from another regime.** Its results come from the
  published construct and an older analysis model.
- **The band shows expectations.** Individual trajectories scatter
  around Figure 4 with SDs of 8 to 10 points per component.
- **One design and one strength.** The band was drawn for the Hybrid
  design at $c_{bm} = 0.25$. The figures for CO and the 2-cycle design were
  not drawn.
- **The average-matched option is not yet committed to gxn1.** The H1
  numbers depend on it (Section 5).

## 5. Reproduce

```bash
Rscript -e 'pkgload::load_all("~/prj/sfw/20-gxn1/gxn1");
  source("analysis/scripts/quick-sim/hybrid-design-primer/10-band-figures-refined.R")'
```

Run from the repository root. The script takes about one minute. It
writes Figures 2 and 4 to 8 of this document to
`docs/figures/d11-fig3` to `d11-fig8`, the paper 01 figures
`fig-band-trajectory` and `fig-band-width` to `analysis/figures/paper01/`, and five tables to
`analysis/data/quick-sim/hybrid-design-primer/refined/`. The files `40-fig1`
and `40-fig2` of `docs/40`, the design and the Gompertz anatomy, are
reused unchanged as Figures 1 and 3. The file `40-fig8` is reused as
Figure 9, a quotation of regime H2.

| Item | Source | Script | Output | Regime |
|---|---|---|---|---|
| Path table | gxn1 `design_paper01` | `10-band-figures-refined.R` | console | H1 |
| Component means | gxn1 `build` | same | `component-means.csv` | H1 |
| Band width | gxn1 `observed_correlation` | same | `band-width.csv` | H1 |
| Per-path slopes, power, bound | gxn1 `path_moments`, `closed_form`, `coupling_ceiling` | same | `slopes-by-path.csv` | H1 |
| $\mathcal G$ | derived from band width | same | `band-difference-by-half-life.csv` | H1 |
| Outcome covariance | gxn1 `build` | same | `outcome-covariance-path1.csv` | H1 |
| Landmarks | docs/40 Section 4 | `hybrid-design-primer/01-figures.R` | `gompertz-landmarks.csv` | quoted |
| Time adjustment | docs/40 Section 9 | `carryover-closed-form/07-time-adjustment.R` | `summary-reps500.csv`, `summary-reps1000-null.csv` | H2, quoted |

Table: Number trace for D11

## 6. Open items

1. Add regime H1 to D10 Section 3.4 and the D11 rows to the number trace
   of D10 Section 3.1.
2. Update D4 Section 3.1.1 and D9 Section 3.3 to the proportional profile,
   or point them here.
3. Rerun the time-adjustment comparison of Section 3.8 under H1 with F1.
4. Examine whether an analysis term in $\mu_{BR,t}$ recovers power lost to
   the ramp of the band.
5. Recheck the path-mixture result of Section 3.6 under H1.
6. `docs/40` Section 11 listed corrections to `docs/24`, `docs/25` and
   `docs/31`. They remain in `docs/40` and have not been carried into
   the errata register of D10 Section 3.8.

## 7. Closing points

1. The biomarker-by-drug interaction is a difference in band width. Its
   expected E9 slope is the on-minus-off band difference over
   $2\sigma_{bm}$.
2. Under the refined process the band follows the drug response. It
   ramps up on drug, fades with the carryover, and restarts small at
   re-exposure.
3. On the average-matched scale the on-drug target is unchanged from the
   decaying and constant profiles. Carryover then costs more than under
   the decaying profile: at a 1-week half-life the on-minus-off difference
   keeps 0.668 of its value against 0.755, and power at $N = 70$ is 0.154
   against 0.184.
4. The time adjustment matters for the drug main effect and not for the
   interaction. That conclusion rests on the published construct and
   should be rechecked under the refined process.

## 8. References

1. Hendrickson RC, Thomas RG, Schork NJ, Raskind MA. Optimizing
   aggregated N-of-1 trial designs for predictive biomarker validation:
   statistical methods and theoretical findings. *Frontiers in Digital
   Health* 2020; 2:13. doi:10.3389/fdgth.2020.00013.
2. Raskind MA, Peterson K, Williams T, et al. A trial of prazosin for
   combat trauma PTSD with nightmares in active-duty soldiers returned
   from Iraq and Afghanistan. *American Journal of Psychiatry* 2013;
   170(9):1003-1010. doi:10.1176/appi.ajp.2013.12081133.
3. Gompertz B. On the nature of the function expressive of the law of
   human mortality, and on a new mode of determining the value of life
   contingencies. *Philosophical Transactions of the Royal Society of
   London* 1825; 115:513-583. doi:10.1098/rstl.1825.0026.
4. Hobbs DC, Twomey TM, Palmer RF. Pharmacokinetics of prazosin in man.
   *Journal of Clinical Pharmacology* 1978; 18(8-9):402-406.
   doi:10.1002/j.1552-4604.1978.tb02456.x.
