---
linestretch: 1.2
geometry: 'left=0.5in,right=2in,top=1in,bottom=1in'
---

# Paper 01 white paper: the closed-form results, with derivations
*2026-12-15 08:53 PST*

pmsimstats team

## 1 Purpose and how to read this paper

A simulation study estimates operating characteristics, such as the mean of
an estimator or the power of a test, by drawing many data sets. A closed
form gives the same quantity by algebra, with no draws. Paper 01 uses closed
forms for every cell of its comparisons. They are exact where the algebra is
exact, they cost a fraction of a second per cell, and they show why each
element of the data-generating process (DGP) changes a result.

This paper states the eight closed-form results (R1 to R8) and derives each
one. It is written for a reader who knows the material of a first course in
mathematical statistics and a first course in regression. That reader knows
the mean and variance of a linear combination, the multivariate normal
distribution, least-squares regression, and the $t$ test. Section 2 lists
the few further facts that the derivations use. Each result section has the
same layout: the statement, the derivation, and what the result means.

Section 11 treats the question decided on 2026-12-15, how to scale the
profile of the biomarker-response correlation. It is placed after the
results because it is easiest to follow once the results are known.

The formulas are those of gxn1, `R/estimand.R` (`path_moments()`,
`pooled_slope()`, `treatment_moments()`, `closed_form()`), and of
`draft.Rmd` section 3.1. Section 13 lists what is approximate and what
remains to be checked.

## 2 The setting and the tools

### 2.1 The DGP in one page

A participant $i$ is followed over visits $t = 1, \dots, n$ at calendar
weeks $w_1 < \dots < w_n$. Each participant follows one *path*, a fixed
sequence of on-drug and off-drug visits. A design has several paths, and a
share $w_p$ of the $N$ participants is allocated to path $p$ in fixed
numbers $n_p = N w_p$.

The symptom score is a baseline minus an improvement,

$$
Y_{it} = BL_i - S_{it}, \qquad S_{it} = BR_{it} + PB_{it} + TV_{it}.
$$

The three components are the drug response $BR$, the placebo response $PB$,
and a time-varying component $TV$. Each has a mean curve on its own clock:
$BR$ on time on drug, $PB$ on expectancy time, $TV$ on calendar time. Off
drug, the drug-response mean decays from its last on-drug value with
half-life $t_{1/2}$,

$$
\mu_{BR,t} = \mu_{BR,\mathrm{last}(t)}\; 2^{-t_{sd,t}/t_{1/2}},
$$

where $t_{sd,t}$ is the time since the drug was stopped. Before the first
exposure $\mu_{BR,t} = 0$.

The vector of all components over all visits is multivariate normal. Under
the separable form, its correlation matrix is a Kronecker product,
$M = K \otimes A$. Here $K$ is the $3 \times 3$ correlation of the three
components at one visit, with $c_1$ off the diagonal, and $A$ is the
$n \times n$ autoregressive correlation over visits,
$A_{ts} = \rho^{|w_t - w_s|}$.

The biomarker $B_i$ is normal with standard deviation $\sigma_B$. It is
correlated only with the drug response,

$$
\mathrm{Cor}(B_i, BR_{it}) = c_{bm}\, g_t ,
$$

and with nothing else. The strength is $c_{bm}$. The *profile* $g_t$ says
how much of the correlation is present at visit $t$. Under the proportional
profile of the refined DGP, $g_t = \mu_{BR,t}/\bar\mu_{BR}$, where
$\bar\mu_{BR}$ is a fixed scale (section 11).

### 2.2 The contrast

Each participant is summarized by an on-minus-off contrast. Let $n_{on}$
and $n_{off}$ be the numbers of on-drug and off-drug visits on the path.
The contrast weights are

$$
a_t = \begin{cases} 1/n_{on} & \text{visit } t \text{ on drug},\\
-1/n_{off} & \text{visit } t \text{ off drug.} \end{cases}
$$

They sum to $+1$ over the on-drug visits, to $-1$ over the off-drug visits,
and to $0$ overall. We write

$$
D_i = \mathbf{a}^\top \mathbf{S}_i = \sum_t a_t S_{it}, \qquad
\Delta_i = \mathbf{a}^\top \mathbf{Y}_i = -D_i .
$$

$D_i$ is the mean improvement on drug minus the mean improvement off drug.
The second identity holds because $\sum_t a_t = 0$, so the baseline
cancels: $\mathbf{a}^\top \mathbf{Y}_i = BL_i \sum_t a_t - \mathbf{a}^\top
\mathbf{S}_i = -D_i$.

The treatment effect is estimated by the mean of $D_i$ over participants.
The interaction is estimated by the least-squares slope of $\Delta_i$ on
$B_i$.

### 2.3 Facts used in the derivations

- **F1, linear combinations.** For a random vector $\mathbf{X}$ with mean
  $\boldsymbol{\mu}$ and covariance $\Sigma$, and fixed vectors $\mathbf{a}$
  and $\mathbf{b}$:
  $\mathbb{E}[\mathbf{a}^\top\mathbf{X}] = \mathbf{a}^\top\boldsymbol{\mu}$,
  $\mathrm{Var}(\mathbf{a}^\top\mathbf{X}) = \mathbf{a}^\top\Sigma\mathbf{a}$,
  and $\mathrm{Cov}(\mathbf{a}^\top\mathbf{X}, \mathbf{b}^\top\mathbf{X}) =
  \mathbf{a}^\top\Sigma\mathbf{b}$. No normality is needed.
- **F2, conditional normal.** If $(U, V)$ is bivariate normal, then given
  $V = v$, $U$ is normal with mean
  $\mathbb{E}U + \beta(v - \mathbb{E}V)$ and variance
  $\mathrm{Var}(U) - \beta^2\mathrm{Var}(V)$, where
  $\beta = \mathrm{Cov}(U,V)/\mathrm{Var}(V)$. The conditional variance
  does not depend on $v$.
- **F3, the slope in simple regression.** If
  $y_i = \alpha + \beta x_i + e_i$ with $e_i$ independent
  $N(0, \sigma^2)$ and the $x_i$ fixed, then the least-squares slope
  $\hat\beta$ is $N(\beta, \sigma^2/SS_x)$ with
  $SS_x = \sum_i (x_i - \bar x)^2$. The residual sum of squares divided by
  $\sigma^2$ is $\chi^2_{n-2}$, independent of $\hat\beta$.
- **F4, the noncentral $t$.** If $Z \sim N(0,1)$ and
  $W \sim \chi^2_\nu$ are independent, then
  $(Z + \lambda)/\sqrt{W/\nu}$ has the noncentral $t$ distribution with
  $\nu$ degrees of freedom and noncentrality $\lambda$, written
  $T_\nu(\lambda)$. With $\lambda = 0$ it is the ordinary $t$.
- **F5, the Schur complement.** A symmetric matrix
  $\begin{pmatrix} a & \mathbf{b}^\top \\ \mathbf{b} & M \end{pmatrix}$ with
  $M$ positive definite is positive definite if and only if
  $a - \mathbf{b}^\top M^{-1}\mathbf{b} > 0$.
- **F6, Kronecker products.** $(K \otimes A)^{-1} = K^{-1} \otimes A^{-1}$,
  and $(\mathbf{u} \otimes \mathbf{v})^\top (P \otimes Q)
  (\mathbf{u} \otimes \mathbf{v}) = (\mathbf{u}^\top P \mathbf{u})
  (\mathbf{v}^\top Q \mathbf{v})$.
- **F7, the inverse chi-square.** If $W \sim \chi^2_k$ with $k > 2$, then
  $\mathbb{E}[1/W] = 1/(k-2)$.

## 3 R1: the moments of the contrast

**Statement.** On a path with response mean $\boldsymbol{\mu}_S$ and
response covariance $\Sigma_S$,

$$
\mathbb{E}[D] = \mathbf{a}^\top \boldsymbol{\mu}_S, \qquad
\mathrm{Var}(D) = \mathbf{a}^\top \Sigma_S\, \mathbf{a}.
$$

**Derivation.** $D$ is the linear combination $\mathbf{a}^\top\mathbf{S}$,
so both statements are F1. To compute $\Sigma_S$, note that $S_t$ is itself
a sum, $S_t = \mathbf{1}^\top \mathbf{X}_t$, where $\mathbf{X}_t =
(BR_t, PB_t, TV_t)^\top$. By F1 again,

$$
\mathrm{Cov}(S_t, S_s) = \mathbf{1}^\top \mathrm{Cov}(\mathbf{X}_t,
\mathbf{X}_s)\, \mathbf{1}.
$$

Under the separable form the covariance of component $j$ at visit $t$ with
component $k$ at visit $s$ is $\sigma_{j,t}\sigma_{k,s} K_{jk} A_{ts}$.
Summing over $j$ and $k$,

$$
\mathrm{Cov}(S_t, S_s) = (\mathbf{s}_t^\top K\, \mathbf{s}_s)\, A_{ts},
$$

where $\mathbf{s}_t$ is the vector of the three standard deviations at visit
$t$.

**What it means.** The expected contrast is a weighted sum of the mean
response, and its variance is a weighted sum of covariances. Neither needs a
simulation. Every later result builds on these two lines.

## 4 R2: the half-life does not enter the variance

**Statement.** $\mathrm{Var}(D)$ does not depend on $t_{1/2}$.

**Derivation.** By R1, $\mathrm{Var}(D) = \mathbf{a}^\top\Sigma_S\mathbf{a}$.
The weights $\mathbf{a}$ depend on the drug state of each visit only. The
entries of $\Sigma_S$ are $(\mathbf{s}_t^\top K \mathbf{s}_s) A_{ts}$. In
the refined DGP the standard deviations $\mathbf{s}_t$, the component
correlation $K$, and the serial correlation $A$ are set without reference to
the half-life. The half-life enters the DGP in two places only: the drug
response mean $\mu_{BR,t}$, and the profile $g_t$. The mean does not enter a
variance. The profile enters the covariance of the response with the
biomarker, and $B$ is not part of $S$. Hence no entry of $\Sigma_S$ depends
on $t_{1/2}$.

**Two conditions.** The argument needs two things. First, the standard
deviations must not depend on the half-life. This holds in gxn1 for the
settings of paper 01. It would fail, for instance, if the drug-response
standard deviation were made to decay with the mean off drug. Second, the
matrix must be used as built. If a matrix that is not positive definite were
replaced by a nearby valid matrix, the replacement would change the response
block, and how much it changed would depend on the half-life through the
profile. The stop on an invalid matrix (the gate) keeps R2 true.

**What it means.** The half-life reaches the test statistics only through
means. For the treatment effect it shifts the mean of $D$. For the
interaction it reaches the slope through the profile, which is R3.

## 5 R3: the slope of the contrast and the on-minus-off gap

**Statement.** The population slope of $\Delta$ on $B$ is

$$
\beta = -\,c_{bm}\,\frac{\sigma_{BR}}{\sigma_B} \sum_t a_t g_t
= -\,c_{bm}\,\frac{\sigma_{BR}}{\sigma_B}
\left(\bar g_{\mathrm{on}} - \bar g_{\mathrm{off}}\right),
$$

where $\bar g_{\mathrm{on}}$ and $\bar g_{\mathrm{off}}$ are the averages of
$g_t$ over the on-drug and off-drug visits of the path. The residual
variance of $\Delta$ given $B$ is

$$
\sigma_\Delta^2 = \mathrm{Var}(D) - \beta^2 \sigma_B^2 .
$$

**Derivation.** The population slope of $\Delta$ on $B$ is
$\mathrm{Cov}(\Delta, B)/\sigma_B^2$. Since $\Delta = -\sum_t a_t S_t$ and
$B$ is correlated only with $BR$,

$$
\mathrm{Cov}(\Delta, B) = -\sum_t a_t \mathrm{Cov}(BR_t, B)
= -\sum_t a_t\, c_{bm} g_t\, \sigma_{BR}\, \sigma_B .
$$

Divide by $\sigma_B^2$ to get the first form. For the second form, split the
sum by drug state and use the definition of the weights:

$$
\sum_t a_t g_t = \frac{1}{n_{on}}\sum_{t\ \mathrm{on}} g_t
- \frac{1}{n_{off}}\sum_{t\ \mathrm{off}} g_t
= \bar g_{\mathrm{on}} - \bar g_{\mathrm{off}} .
$$

The residual variance is F2 applied to $U = \Delta$ and $V = B$, with
$\mathrm{Var}(\Delta) = \mathrm{Var}(D)$. If $\sigma_{BR}$ varies by visit,
replace $\sigma_{BR}\, g_t$ by $\sigma_{BR,t}\, g_t$ inside the sum.

**The interaction the paper targets.** The interaction during exposure is
the slope of the drug effect on the biomarker over the on-drug visits only,

$$
\beta_{\mathrm{on}} = -\,c_{bm}\,\frac{\sigma_{BR}}{\sigma_B}\,
\bar g_{\mathrm{on}} .
$$

The contrast estimates $\beta$ and not $\beta_{\mathrm{on}}$. It subtracts
whatever correlation persists off drug. The relative difference
$1 - \beta/\beta_{\mathrm{on}} = \bar g_{\mathrm{off}}/\bar g_{\mathrm{on}}$
is what the paper calls the shortfall.

**Worked example.** In the Hybrid design with $N = 70$, $c_{bm} = 0.25$,
$\sigma_{BR} = 8$, $\sigma_B = 15.36$, and the proportional profile on the
peak scale that gxn1 now uses, the closed form gave
$\beta_{\mathrm{on}} = -0.0924$. At $t_{1/2} = 0.5$ week the pooled contrast
slope was $-0.0804$, a shortfall of 13%. At $t_{1/2} = 1$ week it was
$-0.0617$, a shortfall of 33%. A Monte Carlo run of 4,000 replicates per
cell agreed within two Monte Carlo standard errors (section 12).

**Dependence on the half-life.** Under the proportional profile,
$\bar g_{\mathrm{on}}$ does not depend on $t_{1/2}$. The on-drug mean depends
only on time on drug, and the scale $\bar\mu_{BR}$ is computed from on-drug
means. Off drug after an exposure,

$$
g_t = r_t\, 2^{-t_{sd,t}/t_{1/2}}, \qquad
r_t = \mu_{BR,\mathrm{last}(t)}/\bar\mu_{BR} .
$$

Off-drug visits before the first exposure have $g_t = 0$ at every
half-life. Write $h = t_{1/2}$. Since
$\frac{d}{dh} 2^{-x/h} = 2^{-x/h}\,\ln 2\; x/h^2$,

$$
\frac{d\bar g_{\mathrm{off}}}{dh} = \frac{\ln 2}{n_{off}\, h^2}
\sum_{t\ \mathrm{off,\ after\ exposure}} r_t\, t_{sd,t}\, 2^{-t_{sd,t}/h}
> 0 .
$$

Every term is positive when $r_t > 0$ and $t_{sd,t} > 0$. So on any path
with at least one off-drug visit after an exposure, a longer half-life
raises $\bar g_{\mathrm{off}}$ and shrinks the gap. The decaying profile is
the case $r_t = 1$. This derivation assumes that the last on-drug mean,
$\mu_{BR,\mathrm{last}(t)}$, does not depend on $h$. That holds under
anchored carryover when re-exposure restarts the drug-response ramp, as in
gxn1. It would need rechecking for a form in which carryover accumulates
across exposures.

**What it means.** By R2, $\mathrm{Var}(D)$ is fixed as $h$ changes. A
smaller gap gives a smaller $|\beta|$, a larger $\sigma_\Delta^2$, and a
smaller noncentrality in R4. So, within one path, interaction power falls
strictly as the half-life grows. The profile reaches power only through the
gap $\bar g_{\mathrm{on}} - \bar g_{\mathrm{off}}$. Under the constant
profile in a design in which every off-drug visit follows an exposure,
$g_t = 1$ everywhere after baseline, the gap is zero, and the contrast has
expected slope zero at every positive half-life.

**The baseline-row variant.** If the baseline visit is added as an extra
off-drug visit with $g = 0$, the off-drug weights become $-1/(n_{off} + 1)$
and the gap becomes
$\bar g_{\mathrm{on}} - n_{off}\,\bar g_{\mathrm{off}}/(n_{off} + 1)$. The
derivation is the same with one more term, equal to zero, in the off-drug
sum.

## 6 R4: the power of the interaction test

### 6.1 Within one path, exactly

**Statement.** On a path with $n$ participants, the $t$ statistic of the
least-squares slope of $\Delta$ on $B$ has, conditional on the biomarker
values, the distribution $T_{n-2}(\lambda)$ with

$$
\lambda = \frac{\beta\sqrt{SS_B}}{\sigma_\Delta}, \qquad
SS_B = \sum_i (B_i - \bar B)^2 .
$$

The power of the two-sided level-$\alpha$ test is

$$
\mathrm{power} = \mathbb{E}_{SS_B}\Big[\Pr\big(|T_{n-2}(\lambda)| >
t_{n-2,\,1-\alpha/2}\big)\Big], \qquad SS_B \sim \sigma_B^2\,\chi^2_{n-1}.
$$

**Derivation.** Participants are independent, and $(\Delta_i, B_i)$ is
bivariate normal. By F2, given $B_i$,

$$
\Delta_i = \alpha + \beta B_i + e_i, \qquad e_i \sim N(0, \sigma_\Delta^2),
$$

with $e_i$ independent of $B_i$ and of the other participants. Conditional
on all the $B_i$, this is exactly the model of F3 with $x_i = B_i$. So
$\hat\beta \sim N(\beta, \sigma_\Delta^2/SS_B)$, and the residual mean
square $\hat\sigma^2$ satisfies
$(n-2)\hat\sigma^2/\sigma_\Delta^2 \sim \chi^2_{n-2}$, independently. The
$t$ statistic is

$$
T = \frac{\hat\beta}{\hat\sigma/\sqrt{SS_B}}
= \frac{(\hat\beta - \beta)\sqrt{SS_B}/\sigma_\Delta + \beta\sqrt{SS_B}/
\sigma_\Delta}{\sqrt{\hat\sigma^2/\sigma_\Delta^2}}
= \frac{Z + \lambda}{\sqrt{W/(n-2)}},
$$

with $Z \sim N(0,1)$ and $W \sim \chi^2_{n-2}$ independent. By F4,
$T \sim T_{n-2}(\lambda)$ given the $B_i$. Unconditionally, $\lambda$ is
random through $SS_B$. Because the $B_i$ are a normal sample,
$SS_B/\sigma_B^2 \sim \chi^2_{n-1}$. Averaging the conditional power over
that law gives the stated power. gxn1 computes the average over 400
quantiles of $\chi^2_{n-1}$.

**What it means.** Nothing here is approximate, given joint normality. The
noncentrality is the signal $\beta$ times $\sqrt{SS_B}$, which grows like
$\sigma_B\sqrt{n}$, divided by the noise $\sigma_\Delta$. Everything the DGP
does to interaction power passes through $\beta$ and $\sigma_\Delta$, and
both come from R1 to R3.

### 6.2 Pooled over paths, approximately

**Statement.** The analysis fits one slope with a common intercept to all
participants. Let $\beta_p$, $\tau_p^2$ and $\delta_p$ be the slope, the
residual variance $\mathrm{Var}(D_p) - \beta_p^2\sigma_B^2$, and the mean
of $\Delta$ on path $p$. Then, approximately,

$$
\bar\beta = \sum_p w_p \beta_p, \qquad
\sigma_{\mathrm{res}}^2 = \sum_p w_p \Big[\tau_p^2 + (\delta_p -
\bar\delta)^2 + \sigma_B^2(\beta_p - \bar\beta)^2\Big],
$$

with $\bar\delta = \sum_p w_p\delta_p$, and the power is that of 6.1 with
$\lambda = \bar\beta\sqrt{SS_B}/\sigma_{\mathrm{res}}$, $N - 2$ degrees of
freedom, and $SS_B \sim \sigma_B^2\chi^2_{N-1}$.

**Derivation.** For a participant on path $p$,

$$
\Delta_i = \delta_p + \beta_p(B_i - \mu_B) + e_i
= \bar\delta + \bar\beta(B_i - \mu_B) + \underbrace{(\delta_p - \bar\delta)
+ (\beta_p - \bar\beta)(B_i - \mu_B) + e_i}_{\text{residual of the pooled
fit}} .
$$

The pooled fit treats the braced term as noise. Its three parts are
uncorrelated, because $B_i$ is independent of $e_i$ and has mean $\mu_B$.
So its second moment on path $p$ is
$(\delta_p - \bar\delta)^2 + \sigma_B^2(\beta_p - \bar\beta)^2 + \tau_p^2$.
Averaging over paths with weights $w_p$ gives $\sigma_{\mathrm{res}}^2$. The
approximation is to treat this pooled noise as if it were normal with one
variance for every participant, so that 6.1 applies. It is not exactly
that: the variance differs by path, and the slope term depends on $B_i$. In
the Hybrid design the between-path part was under 0.7% of
$\sigma_{\mathrm{res}}^2$ in the earlier runs, which is why the
approximation was close there [rerun].

## 7 R5: the treatment effect, its power and its size

**Statement.** Let $m_p = \mathbf{a}_p^\top\boldsymbol{\mu}_{S,p}$ and
$v_p = \mathrm{Var}(D_p)$ on path $p$, $\bar m = \sum_p w_p m_p$,

$$
V = \sum_p w_p\big[v_p + (m_p - \bar m)^2\big], \qquad
s^2 = \frac{\sum_p w_p v_p}{V} \le 1 .
$$

The one-sample $t$ test of $\bar D$ has approximate power

$$
\Pr\Big(|T_{N-1}(\lambda)| > t_{N-1,\,1-\alpha/2}/s\Big), \qquad
\lambda = \frac{\bar m\sqrt{N}}{s\sqrt{V}} .
$$

**Derivation.** Because the numbers per path are fixed, $\bar D$ is a fixed
mixture of path means:

$$
\mathbb{E}[\bar D] = \bar m, \qquad
\mathrm{Var}(\bar D) = \frac{1}{N}\sum_p w_p v_p = \frac{s^2 V}{N}.
$$

The sample variance $S^2$ of the $D_i$, however, sees both the spread
within paths and the spread between path means. By the usual
decomposition, $\mathbb{E}[S^2]$ is close to $V$ for moderate $N$. Write
$\bar D = \bar m + s\sqrt{V/N}\,Z$ with $Z \sim N(0,1)$, and approximate
$S^2$ by $V\,W/(N-1)$ with $W \sim \chi^2_{N-1}$ independent of $Z$. Then

$$
T = \frac{\bar D\sqrt{N}}{S}
\approx \frac{\bar m\sqrt{N}/\sqrt{V} + sZ}{\sqrt{W/(N-1)}}
= s\cdot\frac{Z + \lambda}{\sqrt{W/(N-1)}} = s\, T_{N-1}(\lambda).
$$

The test rejects when $|T| > t_{N-1,1-\alpha/2}$, that is, when
$|T_{N-1}(\lambda)| > t_{N-1,1-\alpha/2}/s$.

**Size.** Under the null of no drug effect two cases arise.

- If $\bar m = 0$ but the path means differ, as in a crossover under the
  null, then $s < 1$, the effective critical value is larger than the
  nominal one, and the test rejects less often than $\alpha$. The variance
  estimate includes a spread between paths that the estimator does not
  have.
- If $\bar m \neq 0$ under the null, the test rejects more often than
  $\alpha$. This happens when the placebo or time-varying contrasts do not
  cancel across paths, as in a design whose sequences are not mirror
  images (R6).

**What it means.** Fixed allocation to paths makes the usual $t$ test
conservative when the paths differ in mean. The size of the effect is set
by $s$, which the closed form gives directly. The approximation is the
chi-square form of $S^2$, which ignores that $S^2$ is a mixture over paths.

## 8 R6: the three parts of the treatment-effect bias

**Statement.** Let $\theta_p$ be the mean of $\mu_{BR,t}$ over the on-drug
visits of path $p$, and $\theta = \sum_p w_p\theta_p$ the treatment effect.
Then

$$
\bar m - \theta = \kappa + \pi + \nu ,
$$

with the carryover part $\kappa = -\sum_p w_p\,\overline{\mu}_{BR,p}^{\,
\mathrm{off}}$, the placebo part $\pi = \sum_p w_p\,\mathbf{a}_p^\top
\boldsymbol{\mu}_{PB,p}$, and the time-varying part
$\nu = \sum_p w_p\,\mathbf{a}_p^\top \boldsymbol{\mu}_{TV,p}$. Here
$\overline{\mu}_{BR,p}^{\,\mathrm{off}}$ is the mean of $\mu_{BR,t}$ over
the off-drug visits of path $p$.

**Derivation.** On path $p$, by R1 and the definition of $S$,

$$
m_p = \mathbf{a}_p^\top\boldsymbol{\mu}_{BR} +
\mathbf{a}_p^\top\boldsymbol{\mu}_{PB} + \mathbf{a}_p^\top\boldsymbol{\mu}_{TV}.
$$

Split the first term by drug state as in R3:

$$
\mathbf{a}_p^\top\boldsymbol{\mu}_{BR} = \frac{1}{n_{on}}\sum_{t\
\mathrm{on}}\mu_{BR,t} - \frac{1}{n_{off}}\sum_{t\ \mathrm{off}}\mu_{BR,t}
= \theta_p + \kappa_p .
$$

So $m_p = \theta_p + \kappa_p + \pi_p + \nu_p$. Average over paths with
weights $w_p$ and subtract $\theta$.

**What it means.** The bias has three named sources. Carryover keeps the
drug response above zero off drug and so shrinks the contrast. It is the
only part that depends on the half-life. The placebo and time-varying parts
are contrasts of means on other clocks. They vanish when the design
balances them, and not otherwise. The decomposition uses only means, so it
holds under every covariance and every profile. It needs the three
components: a normal model for the observed score has one mean and cannot
separate them. In the Hybrid design the bias was 18% of $\theta$ at
$t_{1/2} = 0$, so a part of the bias is not carryover at all.

## 9 R7: the feasibility bound on the correlation

### 9.1 The bound

**Statement.** For a profile $\mathbf{g} = (g_1, \dots, g_n)^\top$ on a
path, the joint correlation matrix of the biomarker and the components is
positive definite if and only if $M$ is positive definite and

$$
c_{bm} < c_{bm}^{\ast} = \left(\mathbf{g}^\top A^{-1}\mathbf{g}\right)^{-1/2}
\sqrt{1 - R^2}, \qquad R^2 = \frac{2c_1^2}{1 + c_1} .
$$

The bound of a design is the smallest over its paths.

**Derivation, step 1: the Schur complement.** Put the biomarker first.
Its correlation with the components is $c_{bm}\tilde{\mathbf{g}}$, where
$\tilde{\mathbf{g}}$ is $\mathbf{g}$ in the $BR$ entries and zero in the
$PB$ and $TV$ entries. The joint correlation matrix is

$$
\begin{pmatrix} 1 & c_{bm}\tilde{\mathbf{g}}^\top \\
c_{bm}\tilde{\mathbf{g}} & M \end{pmatrix}.
$$

By F5 it is positive definite if and only if
$1 - c_{bm}^2\,\tilde{\mathbf{g}}^\top M^{-1}\tilde{\mathbf{g}} > 0$, that
is, $c_{bm} < (\tilde{\mathbf{g}}^\top M^{-1}\tilde{\mathbf{g}})^{-1/2}$.

There is a useful reading of this condition. The quantity
$c_{bm}^2\,\tilde{\mathbf{g}}^\top M^{-1}\tilde{\mathbf{g}}$ is the squared
multiple correlation of $B$ on the whole response trajectory. A squared
multiple correlation must be below 1. So the gate is not an arbitrary
rule. It says that the biomarker cannot be predicted from the trajectory
better than perfectly.

**Step 2: the Kronecker factorization.** In the separable form
$M = K \otimes A$ and $\tilde{\mathbf{g}} = \mathbf{e}_{BR} \otimes
\mathbf{g}$, where $\mathbf{e}_{BR}$ picks the drug-response entry of the
three components. By F6,

$$
\tilde{\mathbf{g}}^\top M^{-1}\tilde{\mathbf{g}} =
\big(\mathbf{e}_{BR}^\top K^{-1}\mathbf{e}_{BR}\big)
\big(\mathbf{g}^\top A^{-1}\mathbf{g}\big) =
[K^{-1}]_{BR,BR}\;\mathbf{g}^\top A^{-1}\mathbf{g}.
$$

**Step 3: the component term.** $K = (1 - c_1)I + c_1 J$, with $J$ the
$3\times 3$ matrix of ones. One checks by multiplication that

$$
K^{-1} = \frac{1}{1 - c_1}\left(I - \frac{c_1}{1 + 2c_1}J\right),
$$

using $J^2 = 3J$. The diagonal entry is

$$
[K^{-1}]_{BR,BR} = \frac{1}{1 - c_1}\left(1 - \frac{c_1}{1 + 2c_1}\right)
= \frac{1 + c_1}{(1 - c_1)(1 + 2c_1)} .
$$

A diagonal entry of an inverse correlation matrix equals $1/(1 - R^2)$,
where $R^2$ is the squared multiple correlation of that variable on the
others. Solving gives

$$
R^2 = 1 - \frac{(1 - c_1)(1 + 2c_1)}{1 + c_1} = \frac{2c_1^2}{1 + c_1}.
$$

At $c_1 = 0.2$, $R^2 = 0.0667$ and $\sqrt{1 - R^2} = 0.966$.

**Step 4: the schedule term.** The autoregressive process sampled at weeks
$w_t$ is a Markov chain. With step correlation $\rho_t = \rho^{w_t -
w_{t-1}}$ it can be written

$$
X_1 = \varepsilon_1, \qquad X_t = \rho_t X_{t-1} +
\sqrt{1 - \rho_t^2}\;\varepsilon_t ,
$$

with independent standard normal $\varepsilon_t$. Inverting, the vector
$W\mathbf{X}$ with entries $X_1$ and
$(X_t - \rho_t X_{t-1})/\sqrt{1 - \rho_t^2}$ has identity covariance.
So $W A W^\top = I$, hence $A^{-1} = W^\top W$ and
$\mathbf{g}^\top A^{-1}\mathbf{g} = \lVert W\mathbf{g}\rVert^2$:

$$
\mathbf{g}^\top A^{-1}\mathbf{g} = g_1^2 + \sum_{t=2}^{n}
\frac{(g_t - \rho_t g_{t-1})^2}{1 - \rho_t^2}.
$$

### 9.2 What the bound means

The bound factors into a component term, $\sqrt{1 - R^2}$, and a schedule
term, $(\mathbf{g}^\top A^{-1}\mathbf{g})^{-1/2}$. The schedule term is a
sum with one entry per step of the profile. A step adds little when
$g_t$ is close to $\rho_t g_{t-1}$, that is, when the profile changes about
as fast as the serial correlation allows.

Two small cases show the scale. With weekly visits and $\rho = 0.7$, a
profile that stays at 1 adds $(1 - 0.7)^2/(1 - 0.49) = 0.176$ per step. A
profile that jumps from 0 to 1 in one week adds $1/(1 - 0.49) = 1.96$ for
that step alone, eleven times as much. So a profile that switches on
abruptly lowers the bound, and a profile that ramps up, as the proportional
profile does, lowers it less. The same holds at washout.

The separable matrix $M$ is valid for every schedule. The eigenvalues of $K$
are $1 + 2c_1$ and $1 - c_1$ (twice), so $K$ is positive definite for
$-1/2 < c_1 < 1$, and $A$ is the correlation matrix of a stationary process.
A Kronecker product of positive definite matrices is positive definite.

## 10 R8: the parallel-group design

**Statement.** With two arms, drug on every visit and drug never, each
participant is summarized by $D_i = \mathbf{a}^\top\mathbf{Y}_i - c\,BL_i$,
with weights $\mathbf{a}$ common to both arms. Let $m_p$, $V_p$, and
$\gamma_p = \mathrm{Cov}(D_i, B_i)/\sigma_B^2$ be the mean, the variance,
and the slope on the biomarker in arm $p$, and $\tau_p^2 = V_p -
\gamma_p^2\sigma_B^2$. Then the treatment-effect estimator has mean
$m_2 - m_1$ and variance $V_1/n_1 + V_2/n_2$. The interaction estimator,
the difference of the arm slopes, has mean $\gamma_2 - \gamma_1$ and
variance

$$
\sum_p \frac{\tau_p^2}{(n_p - 3)\,\sigma_B^2} .
$$

**Derivation.** The moments of $D_i$ in each arm are R1 and R3 with the
arm's weights. The arms are independent samples, so the variance of a
difference of arm means is the sum of the two variances. For the slopes,
F3 gives $\mathrm{Var}(\hat\gamma_p \mid B) = \tau_p^2/SS_{B,p}$.
Averaging over $SS_{B,p} \sim \sigma_B^2\chi^2_{n_p - 1}$ with F7 gives
$\mathbb{E}[1/SS_{B,p}] = 1/\{(n_p - 3)\sigma_B^2\}$. The baseline enters
$D_i$ with coefficient $\sum_t a_t - c$, since $\mathbf{a}^\top\mathbf{Y}_i
= (\sum_t a_t) BL_i - \mathbf{a}^\top\mathbf{S}_i$. It cancels for a slope
over weeks, whose weights sum to zero, and for a change from baseline,
where $c = \sum_t a_t$.

## 11 The scale of the profile

### 11.1 The two scales

The proportional profile is $g_t = \mu_{BR,t}/\bar\mu_{BR}$. Only the scale
$\bar\mu_{BR}$ remains to be chosen. Two choices are possible.

- **Peak scale, as gxn1 now implements it.** $\bar\mu_{BR}$ is the largest
  drug-response mean over all visits of all paths of the design. Then
  $g_t \le 1$, the largest correlation is exactly $c_{bm}$, and
  $\bar g_{\mathrm{on}} < 1$.
- **Average-matched scale, adopted on 2026-12-15.** $\bar\mu_{BR}$ is the
  allocation-weighted average of the drug-response mean over the on-drug
  visits of the design. Then $\bar g_{\mathrm{on}} = 1$ for the design, and
  $g_t$ exceeds 1 late in a long exposure.

### 11.2 What the choice changes, and what it does not

Let $k$ be the ratio of the peak to the on-drug average, so that
$g^{\mathrm{avg}}_t = k\, g^{\mathrm{peak}}_t$ with $k \ge 1$. The DGP
depends on $c_{bm}$ and $g_t$ only through the products $c_{bm}g_t$, the
correlations themselves. So the average-matched DGP at strength $c$ is
exactly the peak-scale DGP at strength $kc$. The choice of scale does not
add or remove any process. It changes which process is called
'$c_{bm} = 0.25$'.

Going through the results with $g \to kg$:

- **R1, R2, R6.** Unchanged. They involve no correlation with $B$.
- **R3.** $\beta$, $\beta_{\mathrm{on}}$, and the gap all scale by $k$. The
  shortfall $\bar g_{\mathrm{off}}/\bar g_{\mathrm{on}}$ does not change.
- **R4.** $\mathrm{Var}(D)$ is unchanged, $\beta^2$ grows by $k^2$, and
  $\sigma_\Delta^2 = \mathrm{Var}(D) - \beta^2\sigma_B^2$ falls a little.
  The noncentrality grows by slightly more than $k$, and power rises.
- **R7.** The bound $c_{bm}^\ast$ scales by $1/k$, since
  $\mathbf{g}^\top A^{-1}\mathbf{g}$ grows by $k^2$. The bound on the
  largest correlation, $c_{bm}\max_t g_t$, is the same.

### 11.3 The numbers in the Hybrid design

At $c_{bm} = 0.25$ the peak scale gave $\beta_{\mathrm{on}} = -0.0924$
(closed form) and the average-matched scale gives, by definition,
$\beta_{\mathrm{on}} = -c_{bm}\sigma_{BR}/\sigma_B = -0.25 \times 8/15.36
= -0.130$. The ratio is $k = 0.130/0.0924 = 1.41$ for this design, inferred
from the two targets and not yet computed directly. Under the
average-matched scale the largest correlation is then about
$0.25 \times 1.41 = 0.35$, and the bound on $c_{bm}$ is about 1.41 times
lower than on the peak scale. The contrast slopes of section 5 would scale
by the same factor, to about $-0.113$ at $t_{1/2} = 0.5$ and $-0.087$ at
$t_{1/2} = 1$. These are derived from the scaling argument, not computed.
The Phase 0 rerun will compute them.

### 11.4 Why the paper uses the average-matched scale

The paper compares profiles at a fixed estimand. Under the average-matched
scale every profile has the same interaction during exposure,
$\beta_{\mathrm{on}} = -c_{bm}\sigma_{BR}/\sigma_B$, because
$\bar g_{\mathrm{on}} = 1$ for the decaying and constant profiles as well.
A difference in power between profiles then reflects the shape of the
profile, through the gap of R3, and not a smaller target. On the peak scale
the proportional profile would have a target 29% smaller than the others at
the same $c_{bm}$, and part of its power loss would be that smaller target.

The choice has a cost. On the average-matched scale $c_{bm}$ is no longer
the largest correlation, and the bound of R7 must be checked for each cell,
since it is about $1/k$ times its peak-scale value. The gate does this.

**A consistency point for Phase 0.** gxn1 already scales the mean-shift
channel by the on-drug average of each path separately (`moderation_shift()`
in `R/build.R`). The paper defines the average-matched scale of the
correlation channel as one design-wide average. The two definitions agree
only when all paths have the same on-drug mean. Phase 0 should choose one
definition for both channels.

## 12 Verification against Monte Carlo

The closed form and the Monte Carlo draw use the same builder. Their
agreement therefore checks the algebra, not the process.

- Earlier settings, 5,000 replicates per cell: 11 of 216 interaction cells
  and 4 of 144 treatment-effect cells lay beyond two Monte Carlo standard
  errors, against about 10 and 6 expected by chance [rerun under the
  refined DGP].
- Proportional profile, peak scale, Hybrid design, $N = 70$,
  $c_{bm} = 0.25$, 4,000 replicates per cell (2026-12-14):

| Correlation | $t_{1/2}$ | Mean slope, closed form / MC | Power, closed form / MC |
|---|---|---|---|
| Compound symmetry | 0.5 | -0.0804 / -0.0817 | 0.338 / 0.338 |
| Separable | 0.5 | -0.0804 / -0.0808 | 0.155 / 0.161 |
| Compound symmetry | 1 | -0.0617 / -0.0621 | 0.217 / 0.213 |
| Separable | 1 | -0.0617 / -0.0593 | 0.111 / 0.113 |

  Every mean and power lay within two Monte Carlo standard errors. The
  largest standard score was 1.73. The standard deviations agreed within
  1.1%. The mean slope is the same under both correlation structures,
  as R3 predicts, because $\beta$ does not involve $\Sigma_S$. The power
  differs, because $\sigma_\Delta^2$ does.
- Parallel group, 20,000 replicates in each of 24 cells: 22 of 24 agreed
  within Monte Carlo error. The two exceptions were about 2 standard errors
  apart and came from the same seed.

## 13 What is standard, what is new, and what is open

**Standard tools.** The moments of a linear contrast, the noncentral $t$
power of a regression slope with a random normal covariate, the carryover
and period terms of crossover designs, the Schur complement, Kronecker
algebra, and the precision matrix of an autoregressive process at
irregular times are all textbook material.

**Not found stated elsewhere** (`story-07-closed-form-novelty.md`; a
search that finds nothing does not prove novelty):

1. In a DGP built from separate components, the half-life leaves the
   variance of the contrast unchanged and reaches interaction power only
   through the on-minus-off gap of the profile (R2 with R3).
2. The feasibility bound on the biomarker-response correlation factors into
   a component term and a schedule term, with one closed-form term per step
   of the profile (R7).

**Approximate, not exact.**

- The pooled interaction power (R4, 6.2) treats the pooled noise as
  homoscedastic normal.
- The treatment-effect power (R5) treats the sample variance as a scaled
  chi-square.
- An exact method exists for the parallel-group interaction (Shieh) that
  was not used (R8).

**Open items.**

- Rerun the Monte Carlo checks on the average-matched scale, and add
  `cov_gradual` cells to gxn1's `test-closed-form-mc.R` (Phase 0).
- Confirm the derivative of section 5 under every carryover form gxn1
  offers, not only anchored carryover with a restarted ramp.
- Monotonicity of the pooled power in the half-life is not proved. The
  between-path spread of means also depends on the half-life. It was
  non-increasing in all stored cells under the decaying profile [rerun for
  the proportional profile].
- The closed forms cover the paired contrast, not the mixed model a trial
  would fit.
- Choose one definition of the average-matched scale for both the mean and
  the correlation channels (section 11.4).
