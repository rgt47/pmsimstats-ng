---
linestretch: 1.0
fontsize: 10pt
geometry: 'left=0.5in,right=2in,top=1in,bottom=1in'
---

\makeatletter
\renewcommand\subsection{\@startsection{subsection}{2}{0pt}{5pt}{1pt}{\normalfont\normalsize\bfseries}}
\makeatother

# Summary of the Methods section, paper 01

*2026-12-22 15:43 PST*

## 2.1 Estimands and performance measures

- **Treatment effect** ($\beta_D$): the mean drug response over on-drug visits.
  It is 8.79 (parallel-group), 6.70 (AB/BA) and 7.23 (Hybrid). It does not
  depend on the carryover half-life.
- **Interaction** ($\beta_{bm:D}$): the slope of the on-drug drug effect on the
  raw biomarker.
- The mean carries the treatment effect. The covariance (a correlation) or the
  mean (a shift) carries the interaction.
- Size, power and bias are assessed for the treatment effect, and size and
  power for the interaction.

## 2.2.1 Overview of the specification

- The outcome is the baseline minus a sum of latent processes:
  $Y_{it} = \mathrm{BL}_i - \sum_\ell U_{\ell,it}$.
- The examples use three: drug response ($BR$), placebo response ($PB$) and
  natural course ($TV$).
- Each process has a clock, a progression curve, a standard deviation and a
  serial correlation. All are drawn jointly from one multivariate Gaussian
  distribution, with no separate error term.
- The four clocks are calendar time, time on drug, time under positive
  expectancy and time since discontinuation.
- The placebo mean and standard deviation scale with expectancy $\eta_t$, the
  known probability of being on drug.

## 2.2.2 Designs

- A design is a set of paths, each listing visit weeks, drug state and expectancy.
- The three example designs each have eight post-baseline visits over 20 weeks:
  parallel-group, AB/BA crossover, and Hybrid (open-label titration, blinded
  discontinuation, brief crossover).
- Every Hybrid path starts on drug, so every off-drug visit follows exposure.

## 2.2.3 Progression curves and 2.2.4 Carryover

- The default curve is a modified Gompertz, rescaled to be zero at the start of
  exposure. Emax, Weibull and other forms are available.
- After withdrawal the drug-response mean decays from its last on-drug value:
  $\mu_{BR,t} = \mu_{BR,\mathrm{last}}\,2^{-t_{sd}/t_{1/2}}$.
- At re-exposure the response restarts from zero (an assumption). Half-lives are
  0, 0.2, 0.5, 1 and 2 weeks.

## 2.2.5 Variances and correlations

- Three correlation settings apply: serial, same-visit cross-process ($c_1$)
  and lagged cross-process ($c_\times$).
- The examples use the separable first-order autoregressive form, with compound
  symmetry as the alternative. The repeatable share, which represents a stable
  individual response, is zero.
- The drug response has no variance before first exposure and full variance
  afterward. Only its mean decays with carryover.

## 2.2.6 Effect modifiers

- **Correlation encoding:** $\mathrm{Cor}(B_i, BR_{it}) = c_{bm}\,g_t$, where the
  profile $g_t$ is proportional to the mean drug response (used here), decaying,
  or constant after first exposure.
- **Mean-shift encoding:** adds $\beta_{bm}\sigma_{BR}b_i$ to the drug response,
  where $b_i$ is the standardized biomarker.
- Under the proportional profile, $c_{bm}$ is the correlation at the peak. The
  same $c_{bm} = 0.25$ gives interactions of size 0.104 (parallel-group), 0.086
  (AB/BA) and 0.092 (Hybrid).
- The correlation with the observed response averages one third of $c_{bm}$ on
  drug (Hybrid, half-life 0.5 week).

## 2.2.7 Gates and the feasibility bound

- Gates refuse values that the data-generating process cannot represent. A matrix that is not positive definite stops the run. It is not repaired,
  because repair weakens the stated correlations and can look like lost power.
- The largest valid $c_{bm}$ has a closed form,
  $c_{bm}^{\ast} = (\mathbf{g}^\top M^{-1}\mathbf{g})^{-1/2}$, where $M$ is the
  correlation matrix of the processes. The minimum over paths applies.
- In the Hybrid design without carryover the bound is 0.618 (separable) and
  0.307 (compound symmetry). At a half-life of 0.5 week it is 0.702 (separable).
- Notes flag what a design cannot identify, such as a placebo term separate from
  time when expectancy is constant.

## 2.3.1 Estimators

- **Paired contrast:** each participant's on-drug mean minus off-drug mean. The
  average estimates the treatment effect, with the sign set so that improvement
  is positive. The slope on the biomarker estimates the interaction.
- **Between arms:** differences in arm means and in arm slopes.
- These contrasts stand in only in part for the mixed model a trial would use.

## 2.3.2 Exact moments

- The mean and variance of each contrast are exact under any covariance that gxn1
  produces.
- The half-life does not enter the variance of the contrast. It acts through the
  means and the profile.
- The profile affects interaction power only through
  $\bar g_{\mathrm{on}} - \bar g_{\mathrm{off}}$, its on-drug mean minus its
  off-drug mean. Under carryover, with a constant profile and every
  off-drug visit after exposure, this difference is zero.

## 2.3.3 Power, sample size and number of simulated trials

- Power comes from noncentral $t$ distributions. It is exact for the interaction
  within a path, and approximate for pooled paths and the treatment effect.
- Bias in the treatment effect splits into carryover, placebo and natural-course
  parts. Only the carryover part depends on the half-life.
- The number of simulated trials is $n_{sim} = \lceil \pi(1-\pi)/\mathrm{MCSE}^2 \rceil$,
  where $\pi$ is the anticipated power. Power of 0.23 and a Monte Carlo standard
  error of 0.005 require 7,084 trials.

## 2.3.4 What the closed forms do not cover

- They do not cover missing data or, in general, mixed models. The exception is
  the last-visit treatment effect in a parallel-group design with complete data.
- They assume carryover that decays from the last on-drug mean.

## 2.4 Special cases

- Special cases include the Gaussian model for the observed response, the standard
  parallel-arm calculation, and three published forms of carryover. The checks
  of the carryover forms were partial.
- No published study was reproduced with its own parameters and code.

## 2.5 Settings of the examples

- $N = 70$ in equal paths, two-sided tests of size 0.05, $c_{bm} = 0.25$,
  $c_1 = 0.2$, $\rho = 0.7$ per week.
- Standard deviations are 8 ($BR$), $10\eta_t$ ($PB$) and 10 ($TV$).
- The process, biomarker and baseline parameters come from the literature. They
  are not calibrated to a trial.

## 2.6 Software

- The R package gxn1 implements the data-generating process, and gxn1shiny is an
  interactive application built on it. Missing data are not evaluated here.
