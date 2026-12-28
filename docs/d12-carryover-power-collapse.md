---
linestretch: 1.2
geometry: 'left=0.5in,right=2in,top=1in,bottom=1in'
---

# Why interaction power collapses under carryover, and how a graded biomarker-response correlation prevents it
*2026-12-16 17:05 PST. Revised 2026-12-27 17:55 PST*

pmsimstats team

**Status.** First draft. It has had no referee pass and no review by a
second author. Every power value in Tables 1 to 4 is a closed form computed
with gxn1 0.3.0 (Section 9). Each Monte Carlo value in Table 5 carries its
replicate count and Monte Carlo standard error (MCSE). Values taken from
earlier project documents are marked as quoted.

**Evidence labels.** *Closed form*: computed exactly by gxn1 for the paired
contrast, with no simulation. *Simulated*: Monte Carlo with gxn1, with the
replicate count and MCSE given. *Derived*: follows from the formulas of
Section 2. *Quoted*: taken from an earlier document, which is named.

## 1. Summary

Hendrickson et al. (Hendrickson et al., 2020) simulated aggregated N-of-1 trials to
plan a test of a predictive biomarker. Their simulations showed a steep loss
of power for the biomarker-by-treatment interaction once carryover was
present. In the Hybrid design the loss appeared at every carryover
half-life they studied.

The loss follows from one modeling choice. In the published process the
biomarker-response correlation takes its full value $c_{bm}$ at every visit
where the expected drug response is not zero. Carryover keeps the expected
drug response above zero at every off-drug visit after the first exposure.
The correlation is therefore as strong off drug as on drug. The analysis
contrasts on-drug with off-drug visits, and that contrast then carries no
biomarker signal.

gxn1 lets the correlation decline off drug. We compare four encodings of the
biomarker in four designs, at $N = 70$ and $c_{bm} = 0.25$. Under the
profile that is constant after the first exposure, Hybrid power falls from
0.290 without carryover to the test size, 0.050, at every positive
half-life. Under the decaying profile it falls smoothly, to 0.285, 0.246,
0.184 and 0.120 at 0.2, 0.5, 1 and 2 weeks. The proportional profile, the
gxn1 default, behaves in the same way from a lower start.

The collapse is specific to designs in which off-drug visits follow an
exposure. Open label followed by blinded discontinuation (OL+BDC) is a
second such design. Its power falls from 0.214 to 0.050 under the constant
profile, and to 0.121 at 1 week under the decaying profile. In the AB/BA
crossover the constant profile removes half of the signal, and power falls
from 0.217 to 0.090. The parallel-group design is not affected. The graded
profiles do not make the test immune to carryover. They make the loss track
how much of the drug effect persists.

This paper concerns how the data are generated. Which analysis to use once
the correlation declines off drug is a separate question, taken up in paper
02 (Section 7.4). The published code itself is examined in
`docs/d02-published-process-and-defects.md` (D2).

## 2. The quantity that carries the interaction

### 2.1 Encodings and profiles

We follow the vocabulary of paper 01, sections 2.2.6 and 2.3. The biomarker
$B_i$ modifies the drug response $BR_{it}$. Under the correlation encoding,

$$
\mathrm{Cor}(B_i, BR_{it}) = c_{bm}\, g_t ,
$$

where the profile $g_t$ states how much of the correlation is present at
visit $t$. gxn1 offers three profiles.

- **Proportional.** $g_t = \mu_{BR,t}/\bar\mu_{BR}$, with $\bar\mu_{BR}$ the
  design-wide peak of the drug-response mean. The profile is zero before
  the first exposure. It rises with time on drug and falls off drug with
  the carryover mean. $c_{bm}$ is the correlation at the peak.
- **Decaying.** $g_t = 1$ on drug, $g_t = 2^{-t_{sd}/t_{1/2}}$ off drug
  after an exposure, and $g_t = 0$ before the first exposure. Here $t_{sd}$
  is the time since discontinuation and $t_{1/2}$ the carryover half-life.
- **Constant after first exposure.** $g_t = 1$ at every visit where
  $\mu_{BR,t} \neq 0$, and $g_t = 0$ elsewhere. We also call it the step
  profile. It reproduces the rule of the published process.

The mean-shift encoding leaves the covariance alone. It adds
$\beta_{bm}\sigma_{BR} b_i$ to $BR_{it}$ at on-drug visits, where $b_i$ is
the standardized biomarker. We set $\beta_{bm} = c_{bm} = 0.25$.

Carryover acts on the mean. Under anchored carryover an off-drug visit has
$\mu_{BR,t} = \mu_{BR,\text{last}}\, 2^{-t_{sd}/t_{1/2}}$. Here
$\mu_{BR,\text{last}}$ is the mean at the last on-drug visit. This mean is
positive for every $t_{1/2} > 0$.

### 2.2 The on/off correlation difference

Let $a_t = 1/n_{on}$ at the on-drug visits of a path and $a_t = -1/n_{off}$
at its off-drug visits. The paired contrast of participant $i$ is
$\Delta_i = \sum_t a_t Y_{it}$. The interaction is estimated by the
least-squares slope of $\Delta_i$ on $B_i$. Only $BR_{it}$ is correlated
with $B_i$. The population slope on path $p$ is therefore

$$
\tilde\beta_p = -\,c_{bm}\,\frac{\sigma_{BR}}{\sigma_{bm}}
  \sum_t a_t g_t
 = -\,c_{bm}\,\frac{\sigma_{BR}}{\sigma_{bm}}
  \left(\bar g_{\mathrm{on},p} - \bar g_{\mathrm{off},p}\right),
$$

where $\bar g_{\mathrm{on},p}$ and $\bar g_{\mathrm{off},p}$ are the means of
$g_t$ over the on-drug and off-drug visits of path $p$ (paper 01, section
2.3.2). We call $\bar g_{\mathrm{on},p} - \bar g_{\mathrm{off},p}$ the
on/off correlation difference. With $\sigma_{BR} = 8$ and
$\sigma_{bm} = 15.36$, a difference of 1 gives a slope of $-0.130$.

The variance of $\Delta$ does not depend on $t_{1/2}$ or on the profile
(paper 01, section 2.3.2). The profile sits only in the biomarker row of
the correlation matrix. Within a path, the half-life therefore reaches the
interaction test only through the on/off correlation difference.

### 2.3 Interaction power

On one path, given the biomarker values, the $t$ statistic of the slope is
noncentral $t$ with $n - 2$ degrees of freedom. Its noncentrality is
$\tilde\beta_p \sqrt{SS_B}/\sigma_{\Delta,p}$. Here
$SS_B = \sum_i (B_i - \bar B)^2$ and
$\sigma_{\Delta,p}^2 = \mathrm{Var}(\Delta) - \tilde\beta_p^2\sigma_{bm}^2$.
Pooled over paths with shares $\varpi_p$, gxn1 uses the mean slope
$\bar\beta = \sum_p \varpi_p \tilde\beta_p$ and the residual variance

$$
\sigma_{r}^2 = \sum_p \varpi_p \left\{ \sigma_{\Delta,p}^2
  + (m_p - \bar m)^2 + \sigma_{bm}^2 (\tilde\beta_p - \bar\beta)^2 \right\},
$$

where $m_p$ is the mean contrast on path $p$. Power is

$$
\pi = \mathbb{E}_{SS_B}\!\left[ \Pr\!\left( |T_{N-2}(\delta)| >
  t_{N-2,\,0.975} \right) \right], \qquad
\delta = \frac{\bar\beta \sqrt{SS_B}}{\sigma_r}, \qquad
SS_B \sim \sigma_{bm}^2 \chi^2_{N-1} .
$$

The pooled form is an approximation (paper 01, section 2.3.3). Two facts
follow (derived). First, if $\bar\beta = 0$ the statistic is central $t$,
and power equals the test size exactly. Second, the path means $m_p$
depend on $t_{1/2}$ through carryover. Pooled power can therefore move
slightly with the half-life even when the on/off correlation difference
does not.

For the parallel-group design the estimator is the difference of the arm
slopes of the change from baseline averaged over visits. Its closed form
is in paper 01, section 2.3.3.

## 3. Why the step profile removes the signal

### 3.1 The mechanism

Under the step profile $g_t = 1$ wherever $\mu_{BR,t} \neq 0$. For
$t_{1/2} > 0$ the anchored mean is positive at every off-drug visit after
an exposure. Those visits therefore receive the full correlation. Consider
a path whose off-drug visits all follow an exposure. On that path
$\bar g_{\mathrm{on},p} = \bar g_{\mathrm{off},p} = 1$. The on/off
correlation difference is zero, and so is $\tilde\beta_p$ (derived).

The size of the half-life plays no role. At 0.1 week the first off-drug
visit of a Hybrid run lies one week after discontinuation. Its mean is
$2^{-10}$ times the last on-drug value, and it still receives the full
correlation. At 2 weeks the same visit receives the same correlation. The
step profile is the limit of the decaying profile as $t_{1/2}$ grows
without bound, applied at every positive half-life (quoted,
`docs/legacy/55`, section 5).

At $t_{1/2} = 0$ the off-drug means are exactly zero, and the step profile
gives $g_t = 0$ there. Power under the step profile is therefore
discontinuous at zero. As $t_{1/2}$ decreases to zero, power stays at its
plateau and does not approach the no-carryover value (derived).
Floating-point underflow restores the no-carryover value only below about 0.007
week under anchored carryover (quoted, `docs/legacy/55`, section 7.2).

### 3.2 The collapse depends on the design

The step profile removes only the part of the contrast that comes from
off-drug visits after an exposure. The size of the collapse therefore
depends on the design.

- **Hybrid.** Every path starts on drug, so every off-drug visit follows an
  exposure. The on/off correlation difference is 0 on all four paths. The
  slope is zero, and power equals the test size, 0.050, at every positive
  half-life (closed form).
- **OL+BDC.** Both paths start on drug and stop once, after week 18 on path
  1 and week 17 on path 2. Every off-drug visit again follows an exposure.
  The on/off correlation difference is 0 on both paths, and power equals the
  test size at every positive half-life (closed form). Power without
  carryover is 0.214, so the fall is smaller than in the Hybrid design.
- **AB/BA.** On the AB path the off-drug visits follow the exposure, and the
  difference is 0. On the BA path the off-drug visits come before the first
  exposure. There $\mu_{BR,t} = 0$ and $g_t = 0$, so that path keeps a
  difference of 1. The pooled difference is 0.5, and power falls from 0.217
  to 0.090 (closed form). It then drifts to 0.088 at 2 weeks through the
  path means of Section 2.3.
- **Parallel-group.** The drug arm is never off drug, and the control arm is
  never exposed. No visit changes its profile with the half-life. Power is
  0.198 at every half-life (closed form).

`docs/legacy/55`, section 8.1, quotes the article's description of its
results. Power declined steeply in the N-of-1 design, less but still
substantially in the open-label plus blinded-discontinuation design, and
much less in the crossover. The design dependence derived above has the
same ordering. We did not recheck the quotation against the article.

### 3.3 What the step profile does not change

The step profile writes only the biomarker row and column of the
correlation matrix. The means, the variances and every correlation among
the processes are the same under every profile. Any summary that does not
use the biomarker therefore has the same distribution under every profile.
The treatment effect is one such summary (quoted, `docs/legacy/55`,
section 8.3). The collapse concerns only the interaction.

## 4. Why graded profiles keep a signal

### 4.1 The decaying profile

Under the decaying profile $\bar g_{\mathrm{on},p} = 1$. At off-drug visits
after an exposure,

$$
\bar g_{\mathrm{off},p} = \frac{1}{n_{off}} \sum_{t\,\in\,\mathrm{off}}
  2^{-t_{sd,t}/t_{1/2}} .
$$

This mean is continuous and increasing in $t_{1/2}$. It tends to 0 as
$t_{1/2}$ tends to 0, and to 1 as $t_{1/2}$ grows without bound (derived).
The on/off correlation difference therefore starts at 1 and falls
smoothly. There is no discontinuity at zero.

The visit schedule sets how fast it falls. In the Hybrid design every
off-drug visit lies at least one week after a discontinuation. At a
half-life of 0.2 week each such visit keeps at most $2^{-5} = 0.031$ of
the correlation. The pooled difference is then 0.991, and power moves
from 0.290 to 0.285. At 1 week the difference is 0.754 and power is
0.184. At 2 weeks they are 0.551 and 0.120 (closed form).

In OL+BDC the off-drug visits come at most three weeks after the
discontinuation. The Hybrid design has later ones. The pooled difference in
OL+BDC is 0.667 at 1 week and 0.438 at 2 weeks, and power is 0.121 and 0.080
(closed form).

### 4.2 The proportional profile

The proportional profile decays off drug at the same rate. It decays from
its value at the last on-drug visit, $\mu_{BR,\text{last}}/\bar\mu_{BR}$,
and not from 1. It also lies below 1 early in each exposure. Table 1 shows
the profiles on path 1 of the Hybrid design. At a half-life of 1 week the
proportional profile has a mean of 0.741 over the on-drug visits of path 1
and 0.259 over its off-drug visits. The difference is 0.483. The decaying
profile gives 1 and 0.271, a difference of 0.729.

| Week | 4 | 8 | 9 | 10 | 11 | 12 | 16 | 20 |
|------------------|------|------|------|------|------|------|------|------|
| Drug state | on | on | on | on | off | off | on | off |
| Proportional, 0.5 | 0.420 | 0.905 | 0.961 | 1 | 0.250 | 0.063 | 0.420 | 0.002 |
| Proportional, 1 | 0.420 | 0.905 | 0.961 | 1 | 0.500 | 0.250 | 0.420 | 0.026 |
| Decaying, 0.5 | 1 | 1 | 1 | 1 | 0.250 | 0.063 | 1 | 0.004 |
| Decaying, 1 | 1 | 1 | 1 | 1 | 0.500 | 0.250 | 1 | 0.063 |
| Step, any $t_{1/2} > 0$ | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 |

Table: The profile $g_t$ by visit on path 1 of the Hybrid design, at
half-lives of 0.5 and 1 week, read from the correlation matrix that gxn1
builds. Closed form.

Two features of the proportional profile follow. First, its interaction
during exposure is smaller at the same $c_{bm}$, because $c_{bm}$ is set
at the peak. In the Hybrid design the slope during exposure is $-0.092$,
against $-0.130$ under the decaying profile. Power without carryover is
therefore 0.168, against 0.290. Carryover plays no part in this
difference. Second, the proportional profile loses a larger share to
carryover. Its shortfall against the interaction during exposure is 13.0%,
33.3% and 59.2% at 0.5, 1 and 2 weeks. The decaying profile loses 9.4%,
24.6% and 44.9% (closed form). The reason is the starting level. At the
last on-drug visit of a Hybrid run the proportional profile can be well
above its on-drug mean.

### 4.3 The mean shift

The mean-shift rule `'mean'` of gxn1 adds the shift at on-drug visits
only. The interaction then stops at discontinuation, even while the drug
response persists. Carryover does not reach the interaction, and Hybrid
power stays at 0.283 at every half-life (closed form). This encoding
states a different assumption about the biology. We show it as a
reference line and not as a remedy for carryover.

## 5. Results

### 5.1 Power by profile, design and half-life

All values in this section are closed forms with gxn1 0.3.0. The settings
are those of paper 01, section 2.5, and OL+BDC is the design of paper 02. $N
= 70$ is divided equally among paths, $c_{bm} = 0.25$, the correlation is
separable with $\rho = 0.7$ per week and $c_1 = 0.2$, and carryover is
anchored. The drug response has no variance before the first exposure. The
crossover and discontinuation designs use the paired contrast. The
parallel-group design uses the change from baseline averaged over visits.
Tests are two-sided at 0.05.

| Design | Encoding | 0 | 0.1 | 0.2 | 0.5 | 1 | 2 |
|--------|--------------|------|------|------|------|------|------|
| Hybrid | Proportional | 0.168 | 0.168 | 0.165 | 0.138 | 0.101 | 0.069 |
| | Decaying | 0.290 | 0.289 | 0.285 | 0.246 | 0.184 | 0.120 |
| | Step | 0.290 | 0.050 | 0.050 | 0.050 | 0.050 | 0.050 |
| | Mean shift | 0.283 | 0.283 | 0.283 | 0.283 | 0.283 | 0.283 |
| OL+BDC | Proportional | 0.168 | 0.168 | 0.164 | 0.133 | 0.092 | 0.063 |
| | Decaying | 0.214 | 0.214 | 0.210 | 0.172 | 0.121 | 0.080 |
| | Step | 0.214 | 0.050 | 0.050 | 0.050 | 0.050 | 0.050 |
| | Mean shift | 0.211 | 0.211 | 0.211 | 0.211 | 0.211 | 0.211 |
| AB/BA | Proportional | 0.120 | 0.120 | 0.120 | 0.119 | 0.113 | 0.100 |
| | Decaying | 0.217 | 0.217 | 0.217 | 0.216 | 0.206 | 0.182 |
| | Step | 0.217 | 0.090 | 0.090 | 0.090 | 0.089 | 0.088 |
| | Mean shift | 0.214 | 0.214 | 0.214 | 0.214 | 0.212 | 0.207 |
| Parallel | Proportional | 0.143 | 0.143 | 0.143 | 0.143 | 0.143 | 0.143 |
| | Decaying | 0.198 | 0.198 | 0.198 | 0.198 | 0.198 | 0.198 |
| | Step | 0.198 | 0.198 | 0.198 | 0.198 | 0.198 | 0.198 |
| | Mean shift | 0.192 | 0.192 | 0.192 | 0.192 | 0.192 | 0.192 |

Table: Closed-form power of the interaction test by design, encoding and
carryover half-life in weeks (columns). Step: constant after first
exposure. $N = 70$, $c_{bm} = 0.25$, $\rho = 0.7$, $c_1 = 0.2$.

![Closed-form power of the interaction test against the carryover half-life, by design (panels) and encoding (lines). The gray horizontal line is the test size, 0.05. $N = 70$, $c_{bm} = 0.25$, $\rho = 0.7$, $c_1 = 0.2$, gxn1 0.3.0.](docs/figures/d12-fig1-power-by-half-life.png)

Figure 1 shows the same values. Three results stand out.

- Under the step profile Hybrid and OL+BDC power drops to the test size at
  the first positive half-life and stays there. It does not depend on how
  long the carryover lasts.
- Under the decaying and proportional profiles power declines smoothly. Up
  to a half-life of 0.2 week the Hybrid loss is at most 0.005. At 2 weeks
  the decaying profile keeps 41% of its no-carryover power. The proportional
  profile also keeps 41%. In OL+BDC the shares are 37% and 38%.
- Without carryover the Hybrid design has the most power of the four designs
  under the decaying, step and mean-shift encodings. Under the proportional
  profile Hybrid and OL+BDC both have 0.168. Under the step profile these
  two designs have the least power at every positive half-life.

### 5.2 On/off correlation difference and feasibility bound

The feasibility bound
$c_{bm}^{\ast} = (\mathbf{g}^\top M^{-1}\mathbf{g})^{-1/2}$ is the largest
$c_{bm}$ for which the joint correlation matrix is positive definite. It
is taken as the minimum over paths (paper 01, section 2.2.7). gxn1
computes it with `feasibility_bound()`.

| Design | Encoding | Diff., 0 | 0.5 | 2 | Bound, 0 | 0.5 | 2 |
|--------|--------------|------|------|------|------|------|------|
| Hybrid | Proportional | 0.710 | 0.618 | 0.290 | 0.618 | 0.702 | 0.804 |
| | Decaying | 1 | 0.906 | 0.551 | 0.480 | 0.518 | 0.561 |
| | Step | 1 | 0 | 0 | 0.480 | 0.513 | 0.513 |
| OL+BDC | Proportional | 0.853 | 0.720 | 0.291 | 0.531 | 0.581 | 0.631 |
| | Decaying | 1 | 0.867 | 0.438 | 0.474 | 0.508 | 0.541 |
| | Step | 1 | 0 | 0 | 0.474 | 0.513 | 0.513 |
| AB/BA | Proportional | 0.658 | 0.654 | 0.570 | 0.784 | 0.791 | 0.841 |
| | Decaying | 1 | 0.996 | 0.912 | 0.616 | 0.620 | 0.643 |
| | Step | 1 | 0.500 | 0.500 | 0.616 | 0.487 | 0.487 |
| Parallel | Proportional | | | | 0.575 | 0.575 | 0.575 |
| | Decaying | | | | 0.487 | 0.487 | 0.487 |
| | Step | | | | 0.487 | 0.487 | 0.487 |

Table: Allocation-weighted on/off correlation difference and feasibility
bound for $c_{bm}$, by half-life in weeks. The difference is not defined
for the parallel-group design, whose arms each stay in one drug state. The
mean shift has no bound, because nothing enters the matrix. Closed form.

Every bound exceeds 0.25, so every cell of Table 2 is feasible. Three
results bear on the collapse.

- Under the separable structure the step profile changes the bound only
  modestly. In the Hybrid design it rises from 0.480 to 0.513, and in OL+BDC
  from 0.474 to 0.513. Each change of the profile between visits adds a term
  to the quadratic form of the bound (paper 01, section 2.2.7). A constant
  profile changes only once, at the first exposure.
- In the AB/BA design the step profile lowers the bound from 0.616 to 0.487.
  Under the step rule the AB path has $g_t = 1$ at all eight visits. That is
  the profile of the drug arm of the parallel-group design, and the AB path
  shares its bound.
- Under the graded profiles the bound rises with the half-life, because the
  profile changes more gradually between visits.

Under compound symmetry the picture differs. There the step profile
raises the Hybrid bound from 0.256 to 0.893 (Table 4). A profile that is
constant over visits aligns with the person-level component of compound
symmetry. The cells that become feasible under carryover are the ones
that have lost their signal (quoted, `docs/legacy/55`, section 8.2, and
reproduced in Table 4).

### 5.3 The published-like configuration

gxn1 builds a configuration close to the published process with
`spec_arm('A', 0.25)`. It uses compound symmetry with $\rho_{cs} = 0.8$, a
constant cross-process correlation with $c_1 = 0.2$ and $c_\times = 0.1$,
and the step profile. Its process parameters are the same as in the main
settings. It is not the published code. Carryover is anchored rather than
compounding (`docs/legacy/53`). The analysis is the paired contrast rather
than the published mixed model. The step profile asks only whether the
mean is zero. The compounding recursion therefore does not change it at
half-lives of 0.1 week or more (quoted, `docs/legacy/55`, section 7.2).

The E9b variant counts the baseline as one more off-drug visit, as the
published model does. `docs/legacy/55` uses it as a proxy for that model.

| Profile | Quantity | 0 | 0.1 | 0.2 | 0.5 | 1 | 2 |
|----------|------------|------|------|------|------|------|------|
| Step | Power, E9 | 0.721 | 0.050 | 0.050 | 0.050 | 0.050 | 0.050 |
| Step | Power, E9b | 0.654 | 0.081 | 0.081 | 0.081 | 0.081 | 0.081 |
| Step | Bound | 0.256 | 0.893 | 0.893 | 0.893 | 0.893 | 0.893 |
| Decaying | Power, E9 | 0.721 | 0.721 | 0.712 | 0.631 | 0.473 | 0.278 |
| Decaying | Power, E9b | 0.654 | 0.653 | 0.647 | 0.586 | 0.472 | 0.327 |
| Decaying | Bound | 0.256 | 0.256 | 0.257 | 0.274 | 0.307 | 0.369 |

Table: Closed-form interaction power and feasibility bound in the Hybrid
design under the published-like configuration, by profile and half-life
in weeks. $N = 70$, $c_{bm} = 0.25$, compound symmetry, $\rho_{cs} = 0.8$.

Table 4 agrees with Tables 6 and 9 of `docs/legacy/55` within 0.001. Those
tables were computed from matrices read out of the published code at commit
`58b32a9`. Two entries differ in the third decimal. They are the E9b powers
under the decaying profile at 1 and 2 weeks, 0.472 and 0.327 here against
0.473 and 0.328 there. The difference comes from the carryover of the mean,
which is anchored here and recursive in the published code. With recursive
carryover gxn1 gives 0.473 and 0.328 (closed form). The agreement confirms,
through an independent implementation, that the gxn1 step profile is the
published rule.

The published-like configuration has more power without carryover than the
main settings, 0.721 against 0.290. Under compound symmetry a large
person-level component cancels in $\Delta$, and the contrast has a much
smaller variance. The collapse under the step profile is the same in both.
Under E9b the baseline row keeps $g_0 = 0$. A remnant slope of
$-0.130/(n_{off}+1)$ survives on each path, and power stays at 0.081
(quoted, `docs/legacy/55`, section 5, and reproduced here).

## 6. Monte Carlo checks

We checked six closed-form values with 2,000 simulated trials each, analyzed
by the paired contrast. We also ran the published mixed model on data from
the published-like configuration. That model is `lmerTest::lmer(Sx ~ bm + Db
+ t + bm * Db + (1 | ptID))` with Satterthwaite tests. The closed-form E9b
value is a proxy for its power, not its exact power.

| Encoding | Design | $t_{1/2}$ | Analysis | Reps | MC | MCSE | CF | $z$ |
|-------------|--------|-----|-------|------|------|------|------|------|
| Proportional | Hybrid | 0.5 | E9 | 2,000 | 0.144 | 0.008 | 0.138 | 0.73 |
| Decaying | Hybrid | 1 | E9 | 2,000 | 0.178 | 0.009 | 0.184 | -0.60 |
| Step | Hybrid | 0.5 | E9 | 2,000 | 0.045 | 0.005 | 0.050 | -0.97 |
| Step | AB/BA | 0.5 | E9 | 2,000 | 0.088 | 0.006 | 0.090 | -0.20 |
| Step | OL+BDC | 0.5 | E9 | 2,000 | 0.045 | 0.005 | 0.050 | -1.19 |
| Decaying | OL+BDC | 1 | E9 | 2,000 | 0.115 | 0.007 | 0.121 | -0.80 |
| PL step | Hybrid | 0 | lmer | 1,000 | 0.681 | 0.015 | 0.654 | |
| PL step | Hybrid | 0.2 | lmer | 1,000 | 0.095 | 0.009 | 0.081 | |
| PL decaying | Hybrid | 0.2 | lmer | 1,000 | 0.675 | 0.015 | 0.647 | |

Table: Monte Carlo against closed form, $N = 70$, $c_{bm} = 0.25$. Reps:
fitted replicates. MCSE: Monte Carlo standard error of the simulated
power. $z$: the difference from the closed form over the MCSE. The seed
is fixed per cell. CF: closed form, for the E9 contrast
in rows 1 to 6 and for the E9b proxy in rows 7 to 9. PL: published-like configuration.
E9: paired contrast. lmer: published mixed model.

The six contrast checks agree with the closed forms within 1.2 MCSE. Under
the step profile in the Hybrid design the simulated rejection rate was 0.045
(MCSE 0.005, 2,000 trials). The mean simulated slope was 0.0002, against an
exact value of zero. In OL+BDC the rate was 0.045 (MCSE 0.005, 2,000 trials)
and the mean slope 0.0011. In the AB/BA design the simulated mean slope was
$-0.066$, against $-0.065$ in closed form.

The mixed model reproduces the collapse. On the published-like configuration
its power was 0.681 (MCSE 0.015) without carryover and 0.095 (MCSE 0.009) at
0.2 week under the step profile, from 1,000 trials each. With the decaying
profile at 0.2 week it was 0.675 (MCSE 0.015). Its mean interaction estimate
under the step profile at 0.2 week was $-0.030$, against the E9b remnant of
$-0.029$. The mixed model had 0.014 to 0.028 more power than the E9b proxy
in these cells. The proxy is therefore close but not exact. All 3,000
mixed-model fits returned a result. These values agree with an earlier run
on the published code itself, which gave 0.670 without carryover and 0.100
at 0.1 week from 500 trials per cell (quoted, `docs/legacy/55`, section 7.3,
run C). D2, section 3.4, tabulates the three runs on the published code.

## 7. Interpretation

### 7.1 What the collapse is

The collapse is a property of the data-generating process, not of the
analysis. The interaction during exposure is the same under every profile.
Under the step profile the off-drug visits carry the same
biomarker-response correlation as the on-drug visits. The on/off contrast
then has no biomarker slope to estimate. Any analysis that identifies the
interaction from the on/off difference loses it. A mixed model with a
binary drug indicator is such an analysis, as Table 5 shows.

The step profile is one reading of a modeling choice. The article does not
state a rule for the correlation off drug (quoted, `docs/legacy/55`, section
3). A test of whether the expected response is nonzero is a natural way to
switch the correlation on at the first exposure. Its effect under carryover
is not visible from the code. A later revision of the published code
replaced the test with a graded ratio of consecutive means (quoted,
`docs/legacy/54`, section 3.3, and `docs/legacy/55`, section 4.5). D2,
section 7, describes that revision. We do not regard the step profile as an
error in the published analysis. It is a specification, and the closed forms
make its implications for power plain.

### 7.2 What the graded profiles assume

The decaying and proportional profiles assume that the biomarker modifies
the drug effect only to the extent that the drug is acting. When the drug
effect has decayed to a quarter of its level, so has the correlation. The
proportional profile adds that the modification also builds up with the
response early in each exposure.

Whether a real biomarker's moderation fades off drug is an empirical
question. A biomarker might mark a lasting change, such as a learned
response, and keep its association after the drug is stopped. The step
profile would then be closer to the truth. The on/off contrast would also
be the wrong estimand for such a biomarker. gxn1 lets each assumption be
stated as a profile, and a user may supply a profile of their own.

### 7.3 Consequences for planning

Under a graded profile, carryover costs power gradually. A trial planned
without carryover can compute the cost from the closed form at the expected
half-life. Two features of a design reduce it. Off-drug visits placed later
after a discontinuation keep less of the correlation. Placebo-first paths
have off-drug visits before any exposure, where the correlation is zero
under every profile. The AB/BA design has both features. Under the decaying
profile it kept 84% of its no-carryover power at 2 weeks. The Hybrid design
kept 41% and OL+BDC 37%. The Hybrid design still had more power up to a
half-life of 0.5 week. The choice of design therefore depends on the
half-life expected for the drug.

### 7.4 From the generating process to the analysis

A graded profile leaves a signal in the data. It does not make an analysis
use that signal well. An analysis with a binary drug indicator still loses
power as the half-life grows, because it treats off-drug visits as free of
drug effect.

Paper 02 (`analysis/report/02-carryover-sensitivity/draft.Rmd`, section 3.2)
simulates mixed models under the decaying profile. It weights off-drug
visits by the residual exposure, $2^{-t_{sd}/t_{1/2}}$. At $c_{bm} = 0.45$
and a half-life of 1 week, with the weight set at the true half-life, this
drug term recovers part of the power lost to carryover. The share is 31 to
34 percent in the Hybrid design and 29 to 38 percent in OL+BDC (quoted, 500
trials per setting, $N = 35$ and 70). Most of the loss remains. Those powers
come from mixed models at a larger $c_{bm}$ and are not comparable with the
closed forms here.

## 8. Limits

- **Closed form and approximation.** The within-path power is exact under
  joint normality. The pooled power is an approximation that treats path
  differences as extra residual variance (paper 01, section 2.3.3). The
  Monte Carlo checks of Section 6 agree with it in the cells tested.
- **What was simulated.** Only the cells of Table 5 were simulated here. No
  other value was checked by Monte Carlo in this paper. The mixed-model runs
  cover the published-like configuration in the Hybrid design only.
- **The paired contrast is not the trial's analysis.** The closed forms are
  for the paired contrast. We did not study a mixed model with a continuous
  drug indicator that decays at an assumed half-life. Paper 02 studies it
  under the decaying profile (Section 7.4). Its power under the step and
  proportional profiles is not covered in either paper.
- **Agreement with paper 01.** Paper 01 does not include OL+BDC. For the
  other three designs, every closed-form power in Table 2 at half-lives of
  0, 0.2, 0.5, 1 and 2 weeks agrees with the values stored for paper 01 to
  within $5 \times 10^{-16}$. The 0.1-week column is new.
- **Settings.** All results are at $N = 70$, $c_{bm} = 0.25$ and the process
  parameters of paper 01. We did not examine other effect sizes, correlation
  structures, carryover families or designs, apart from the
  compound-symmetry configuration of Section 5.3.
- **The published code.** We did not run the published code here. Statements
  about it are quoted from `docs/legacy/53`, `docs/legacy/54` and
  `docs/legacy/55`, which inspected commit `58b32a9`. Table 4 agrees with
  the values those documents computed from that code.
- **The biology.** This paper shows what each profile implies for power. It
  does not show which profile describes a real biomarker.

## 9. Reproduce

The script `analysis/scripts/whitepaper-checks/d12-power-collapse.R`
computes every number and the figure. Run it from the repository root:

```
Rscript analysis/scripts/whitepaper-checks/d12-power-collapse.R
```

It loads gxn1 with `pkgload::load_all('~/prj/sfw/20-gxn1/gxn1')`, or from
the path in `GXN1_PATH`. The stored output is from gxn1 0.3.0 at commit
`d07842d`. The first version of this paper used commit `84da2cc`. The R code
of the package is the same at both, and every value carried over from the
first version is unchanged. The profiles are the rules `'proportional'`,
`'graded'`, `'step'` and `'mean'` of `spec_construct()`. The designs come
from `design_example()` and `design_parallel()`, and the bound from
`feasibility_bound()`. The recursive check of Section 5.3 uses
`spec_hendrickson(carryover = 'recursive')`. The outputs are in
`analysis/data/whitepaper-checks/d12/`, and the figure is
`docs/figures/d12-fig1-power-by-half-life.png`. The script also compares its
values with the stored paper 01 results (`compare-paper01.csv`).

## References

(Hendrickson et al., 2020) Hendrickson RC, Thomas RG, Schork NJ, Raskind MA.
Optimizing aggregated N-of-1 trial designs for predictive biomarker
validation: statistical methods and theoretical findings. *Frontiers in
Digital Health*. 2020;2:13. doi:10.3389/fdgth.2020.00013.
