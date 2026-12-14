---
geometry: left=0.5in,right=1in,top=1in,bottom=1in
---

# Modeling the association of a biomarker with the drug response, on and off drug
*2026-12-09 12:10 PST*

**Author.** pmsimstats team

**Purpose.** A simulation of a biomarker-by-treatment interaction must say
how strongly the biomarker is tied to the drug response at every visit of the
protocol. The choice is easy to overlook, because a single parameter,
$c_{bm}$, seems to settle it. This document treats the choice in general. It
states what a specification has to decide, lists the specifications in use,
reports what each does to the observed correlation, to feasibility and to
power, and gives what a paper should report. The numbers come from the
Hybrid design, and they illustrate the issue. They do not settle it.

**Status of the evidence.** Each result is marked as verified (computed here
with the committed or tested code), inspected (read from source or from an
earlier document) or unverified. The studies are exploratory.

## 1. The question

A predictive biomarker is one that changes how much a patient responds to a
drug. In a crossover or an aggregated N-of-1 trial the drug is present at
some visits and absent at others. The biomarker is measured once, at
baseline. The simulation therefore needs a rule that says how much of the
biomarker's effect appears at each visit.

Three regimes need a statement.

1. Before first exposure, no drug response exists. The association should be
   zero.
2. On drug, the response builds up over the first weeks and then plateaus.
   The association may follow it or may not.
3. Off drug after an exposure, a carryover remains and fades. The
   association may follow the carryover, fade faster, or vanish.

Published simulations of these designs (Hendrickson et al. 2020 for the code
we use as the starting point) give a rule for each regime, but the rules are
rarely stated in a way that a reader can check. In our experience the choice
is not neutral. It changes the observed correlation, the feasible range of
$c_{bm}$ and the power of the interaction test by amounts as large as the
effects that the studies report.

## 2. What a specification must decide

Two things are separate and are often run together.

**The target.** The quantity that varies over visits can be a correlation
between the biomarker and the drug-response component, or it can be the size
of the mean shift that the biomarker produces in that component. We call the
first the correlation encoding and the second the mean-shift encoding. They
are not the same model. Conditional on the biomarker, the correlation
encoding is a mean shift with a smaller residual variance. The two give
different power at the same nominal strength. At no carryover, in the Hybrid
design with compound symmetry, $c_{bm} = 0.25$ and $N = 70$, the closed-form
power is 0.721 for the correlation encoding and 0.681 for the mean-shift
encoding (verified, `docs/91`, section 7.4).

**The profile.** A profile $g_t$ scales the strength at visit $t$. The
correlation encoding sets the correlation of the biomarker with the response
at visit $t$ to $c_{bm}\,g_t$. The mean-shift encoding adds
$c_{bm}\,\sigma_{BR}\,z_i\,g_t$ to the response of patient $i$, where $z_i$
is the standardized biomarker and $\sigma_{BR}$ the standard deviation of the
response component. In both, $g_t$ is the object of choice.

## 3. Profiles in use

Let $\mu_{BR}(t)$ be the mean of the drug-response component. It rises on a
Gompertz curve on drug and, off drug, falls from its last on-drug value as
$\mu_{BR,\text{last}}\,2^{-t_{sd}/t_{1/2}}$ (anchored carryover). Here
$t_{sd}$ is the time since discontinuation and $t_{1/2}$ the half-life.
Write $\lambda = \ln 2 / t_{1/2}$.

- **Constant after first exposure.** $g_t = 1$ at every visit after the first
  exposure. This is the published code in its step form. It keeps the
  association at full strength while the mean is nonzero, which removes the
  interaction signal at any positive half-life in the contrast of paper 01
  (power 0.050 at half-lives of 0.5 weeks or more; verified, `docs/91`,
  section 7.1).
- **Decaying (graded).** $g_t = 1$ on drug and $e^{-\lambda t_{sd}}$ off
  drug. The strength is at its maximum from the first on-drug visit, and it
  fades off drug at the rate of the mean.
- **On drug only.** $g_t = 1$ on drug and 0 off drug. No carryover of the
  interaction.
- **Gradual (trajectory).** $g_t$ is proportional to $\mu_{BR}(t)$, so the
  interaction rises with the response, peaks at the plateau and falls with
  the carryover mean. There is no separate decay factor. The biomarker scales
  the amplitude of the response, $BR_i(t) = \mu_{BR}(t)(1 + b z_i) +
  \varepsilon_{it}$, and the interaction signal is $b z_i \mu_{BR}(t)$.

The gradual profile has a mechanistic reason. A predictive biomarker changes
how much a patient responds, so the interaction cannot exist before the drug
acts and cannot outlast the response. The other rules have a reason only for
the regime in which they were written.

## 4. Two points about the off-drug regime

**The rate and the level.** Off drug, the decaying rule and the gradual rule
fade at the same rate, $\lambda$. They differ in the level from which they
fade. The decaying rule fades from the full strength $c_{bm}$. The gradual
rule fades from the strength reached at discontinuation, which is in
proportion to $\mu_{BR,\text{last}}$ and is therefore tied to how long the
patient was on drug. When the profile is normalized by its on-drug average,
$\mu_{BR,\text{last}}$ is typically above that average, so the gradual rule
keeps more interaction off drug than the decaying rule does (inferred from
the form of the rules; the power results in section 6 are consistent with
it).

**What is subtracted.** The usual estimator of the interaction is a paired
contrast, the on-drug average minus the off-drug average. An interaction that
persists off drug is subtracted from the on-drug interaction. This is the
mechanism by which carryover biases a treatment effect, applied to the
interaction. We take it to be the reason that a rule with more off-drug
interaction gives less power (inferred; not tested, for example by varying the
off-drug share directly).

## 5. Normalization and feasibility

**Normalization.** A profile proportional to $\mu_{BR}(t)$ needs a
denominator, and the choice changes what $c_{bm}$ means.

- Dividing by the on-drug average makes the average strength during exposure
  equal $c_{bm}$. Tables at a given $c_{bm}$ stay comparable with the
  constant and decaying rules. The profile can exceed one, so the peak
  strength exceeds $c_{bm}$.
- Dividing by the largest value of the mean makes the peak equal $c_{bm}$ and
  every other visit smaller. The average strength is then below $c_{bm}$, and
  results at a given $c_{bm}$ are not comparable with the other rules.
- The maximum must be taken over the whole design, not path by path. A
  per-path maximum gives a path with a short exposure a profile that reaches
  one, although its mean never does.

A paper should state which normalization it uses and report the observed
correlation by visit.

**Feasibility.** In the correlation encoding a covariance matrix must be
positive definite. For a single link of strength $c$ and profile $u$ the
condition is $c^2 u^\top M^{-1} u < 1$, where $M$ is the correlation matrix of
the response nodes (Schur complement). A profile bounded by one gives entries
that do not exceed $c$, but it does not by itself guarantee a valid matrix.
The largest feasible $c_{bm}$ must be computed. We computed it for the
decaying rule and for the gradual rule normalized by the design-wide maximum,
under compound symmetry (verified with `coupling_ceiling()` in gxn1).
The power consequence of the design-wide maximum is in docs/91, section 5.3:
at a half-life of 1 week in the Hybrid design the power is 0.217 for the
covariance form against 0.373 for the mean-shift form normalized by the
on-drug average, with the same relative shortfall (verified, script 89).

| Design | $t_{1/2}$ (weeks) | Decaying | Gradual |
|---|---|---|---|
| Hybrid | 0.2 | 0.257 | 0.310 |
| Hybrid | 0.5 | 0.274 | 0.335 |
| Hybrid | 1 | 0.307 | 0.372 |
| Hybrid | 2 | 0.369 | 0.415 |
| Crossover | 0.2 to 2 | 0.256 | 0.323 |
| OL+BDC | 0.2 | 0.265 | 0.288 |
| OL+BDC | 1 | 0.348 | 0.370 |
| OL+BDC | 2 | 0.469 | 0.467 |

Table 1. Largest feasible $c_{bm}$. The gradual rule has the higher ceiling in
every cell computed except OL+BDC at 2 weeks (0.467 against 0.469), and
$c_{bm} = 0.25$ is below both. The result is for the cells shown and has not
been proved in general.

## 6. What the choice does to power

All numbers are for the Hybrid design, compound symmetry, $c_{bm} = 0.25$ and
$N = 70$. Closed-form values are exact for the paired contrast. The Monte
Carlo values use the recommended analysis (A4b, an exposure-weighted drug
indicator at a half-life chosen by AIC, with cluster-robust standard errors
and the baseline row), 1,000 replicates per cell, with a standard error of
about 0.007 for size and 0.015 for power. These are inspected from the
earlier computations in `docs/91`, section 7, and were not rerun for this
document.

| Rule (encoding) | 0 | 0.5 | 1 | 2 |
|---|---|---|---|---|
| Constant after first exposure (correlation) | 0.721 | 0.050 | 0.050 | 0.050 |
| Decaying (correlation) | 0.721 | 0.631 | 0.473 | 0.278 |
| Decaying (mean shift) | 0.681 | 0.599 | 0.454 | 0.272 |
| Gradual (mean shift) | 0.681 | 0.566 | 0.373 | 0.170 |
| On drug only (mean shift) | 0.681 | 0.682 | 0.682 | 0.682 |

Table 2. Closed-form power of the paired contrast by carryover half-life
(weeks, columns).

Three points follow.

1. The encoding matters at no carryover. The correlation encoding is higher by
   0.04 and needs 85 participants against 93 for 80 percent power. This is a
   cost of the encoding, not of the profile.
2. The decaying factor costs little at the half-lives tested (0.599 against
   0.631 at 0.5 week, and 0.272 against 0.278 at 2 weeks).
3. The gradual profile is the one that lowers power at long half-lives. At 2
   weeks it gives 0.170 against 0.272 for the same encoding with the decaying
   factor. The total sample size for 80 percent power rises from 285 to 530
   under compound symmetry, and from 760 to 1,394 under separable
   correlation.

The Monte Carlo with A4b agrees in direction. Power under the decaying and
the gradual rule differs by at most 0.011 up to 0.5 week, and the gradual
rule is lower by 0.05 at 1 week (0.259 against 0.309) and by 0.09 at 2 weeks
(0.175 against 0.263). Size lies between 0.040 and 0.060 in all cells, as it
must, because with $c_{bm} = 0$ the data do not depend on the rule. The
gradual rule in that run was the mean-shift form through an in-memory patch,
and the covariance form was not run.

The rules also differ in the observed correlation. At $c_{bm} = 0.25$ the
mean on-drug correlation of the biomarker with the observed response is 0.115
in the Hybrid design under every rule. Under the gradual rule it varies by
visit. Matching the rules on this average changed power by at most 0.007, so
the differences above come from the off-drug profile and not from one rule
programming in a weaker association (inspected).

## 7. The analysis model

A common analysis fits an indicator that is one on drug and decays off drug
at an analysis half-life. Under the gradual profile the true interaction
also ramps on drug, so the analysis is misspecified on drug as well as,
possibly, in its half-life. The cost of this mismatch is part of the 0.09
loss at 2 weeks, and it has not been separated from the cost of the contrast
(inspected). The carryover decay form adds a further choice. The data
generation can use an exponential or a Weibull decay, with the half-life held
fixed, and the analysis can use another. In the project's tidyverse and
`nof1power` generators the form applies to both the mean carryover and the
biomarker-response correlation, and gxn1 takes a user-supplied decay function
but has no named Weibull option (inspected; a named option is planned).

## 8. What a paper should report

We suggest five items.

1. The profile $g_t$ in a formula and in a figure, by visit and by path.
2. The encoding (correlation or mean shift), and the reason for it.
3. The normalization, and the design-wide denominator if the profile follows
   the mean.
4. The observed-response correlation by visit, and the feasible range of
   $c_{bm}$.
5. The result under at least two profiles, since the answer depends on the
   profile by as much as the effects reported.

## 9. Limits

We have not shown the following.

- No empirical data distinguish the rules. All are modeling choices. The
  gradual rule has a mechanistic argument, and the others do not.
- The mechanism is one of several. A biomarker could change how fast the
  response builds and not its amplitude. That gives a different profile. The
  gradual rule covers amplitude scaling only.
- The gradual rule is the most pessimistic of the rules for the paired
  contrast. An estimator that used the off-drug visits differently might not
  lose as much. We tested no other estimator.
- Rule and encoding are confounded in the comparison of the gradual rule with
  the decaying correlation rule. Without a power study of the covariance form
  of the gradual rule, we cannot say how much a correlation encoding of the
  same rule would lose.
- The evidence is thin: one design in the Monte Carlo, one value of
  $c_{bm}$, and 1,000 replicates. The closed forms cover three designs but
  only the paired contrast.
- The standard deviation of the response is taken as constant over visits.

The covariance form of the gradual rule, which sets the correlation to
$c_{bm}\,\mu_{BR}(t) / D$ with $D$ the design-wide maximum of the mean, is
built in gxn1 and passes its tests, but it has not been run in a power study
and it has no counterpart in the package that serves as the reference for
parity tests. A study of it, with the same A4b analysis and both
normalizations, is the next step (`docs/91`, section 8).

## Sources

- `docs/91-gradual-onset-of-the-biomarker-interaction.md`, sections 5 to 9.
- gxn1, `R/processes.R` (`link_profile()`, `link_denoms()`, `decay_profile()`)
  and `R/build.R` (`moderation_shift()`, `coupling_ceiling()`).
- `docs/53-carryover-recursion-in-published-code.md` and
  `docs/55-step-coupling-in-published-code.md` for the published rules.
- Hendrickson et al. (2020), the original simulation code.
