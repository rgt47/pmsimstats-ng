---
linestretch: 1.2
geometry: 'left=0.5in,right=2in,top=1in,bottom=1in'
---

# Paper 01 story discussion, part 7: novelty of the closed-form results
*2026-12-14 17:22 PST*

## 1 Scope and method

This note asks whether the closed-form results of paper 01 (draft.Rmd,
sections 2.2.5, 2.4.1 and 3.1; implemented in gxn1, `R/estimand.R`) have
been stated before, so that the manuscript claims only what is new. Each
result R1 to R8 is stated in section 2, classified in section 3 as (a)
standard or textbook, (b) known in a related form, or (c) no prior
statement found, and the recommended wording follows in section 4.

The search used the web search tool, page fetches of open-access full
texts, keyword search of the project Zotero library, and the project
bibliography (`analysis/report/references.bib`). The Zotero semantic
search failed (the embedding service returned an authorization error),
so only keyword search of the library was possible.

Evidence labels used throughout:

- **verified**: the relevant passage was read in full text, and the
  result or its absence is quoted or paraphrased from it;
- **partial**: full text was opened but extraction was fragmentary;
- **abstract-only**: only the abstract, catalog record or a reliable
  secondary description was read;
- **unverified**: cited from general knowledge or from a citing paper;
  the content was not checked.

The source table (section 5) lists 30 sources screened (titles,
abstracts or search summaries); 9 were read at the level of the relevant
passage: Shieh (2017), Jan and Shieh (2019), Yang, Steingrimsson and
Schmid (2021), Hendrickson et al. (2020), Allevius (2018), Montoya
(2019), Armitage and Hills (1982), Wang and Schork (2019, partial), and
a set of course notes on the AB/BA crossover that reproduce the standard
bias formulas. Of these, only Armitage and Hills (pages 119 to 121) and
Wang and Schork were viewed directly. The other 'verified' web sources
were read through an automated page-fetch tool that returns extracts and
quotations, not the page itself; for Hendrickson et al. and Montoya the
fetch covered only the first 100,000 characters. 'Verified' for those
sources therefore means that the quoted passage was returned by the
fetch, not that the whole paper was read. A failure to find a prior
statement is not proof that none exists, and every (c) classification
below should be read with that limit.

## 2 The results checked

Notation follows the draft. $S_{it} = TV_{it} + PB_{it} + BR_{it}$,
$Y_{it} = BL_i - S_{it}$, $a_t$ the contrast weights on a path ($1/n_{on}$
on drug, $-1/n_{off}$ off drug), $D_i = \sum_t a_t S_{it}$,
$\Delta_i = -D_i$, $g_t$ the profile of $\mathrm{Cor}(B, BR_t)/c_{bm}$.

- **R1.** $\mathbb{E}[D] = \mathbf{a}^\top\boldsymbol{\mu}_S$ and
  $\mathrm{Var}(D) = \mathbf{a}^\top\Sigma_S\mathbf{a}$ for any
  $\Sigma_S$; under compound symmetry $\rho_{cs}$ with cross-component
  correlations $c_1$ (same visit) and $c_\times$ (other visits) and the
  placebo standard deviation scaled by expectancy $\eta_t$, an explicit
  expansion in the moments $m_1, m_2, m_\eta, m_{\eta\eta}, m_{2\eta}$
  of the weights.
- **R2.** The carryover half-life $t_{1/2}$ does not enter
  $\mathrm{Var}(D)$; it enters through $\boldsymbol{\mu}_S$ and, under
  the correlation encoding, through $g_t$ (for unrepaired matrices).
- **R3.** The population slope of $\Delta$ on $B$ is
  $\beta = -c_{bm}(\sigma_{BR}/\sigma_B)\sum_t a_t g_t
  = -c_{bm}(\sigma_{BR}/\sigma_B)(1 - \bar g_{\mathrm{off}})$, so that
  within a path interaction power depends on the profile only through
  the on-minus-off gap $1 - \bar g_{\mathrm{off}}$.
- **R4.** Within a path the slope $t$ statistic is exactly noncentral
  $t_{n-2}$ given $SS_B$, with noncentrality
  $\beta\sqrt{SS_B}/\sigma_\Delta$, and power is the tail probability
  averaged over $SS_B \sim \sigma_B^2\chi^2_{n-1}$. Across paths, an
  approximate pooled power treats between-path differences in means and
  slopes as extra residual variance.
- **R5.** For the treatment effect with fixed allocation to paths, the
  one-sample $t$ statistic is approximated as a scaled noncentral
  $t_{N-1}$ with scale $s^2 = \sum_p w_p v_p / V \le 1$; the test is
  conservative when path means differ and the pooled mean is zero under
  the null, and can be anticonservative when the pooled null mean is
  nonzero (Hybrid design).
- **R6.** The bias of $\bar m$ for the on-drug treatment effect $\theta$
  decomposes as $\kappa + \pi + \nu$ (carryover, placebo contrast,
  time-varying contrast); only $\kappa$ depends on $t_{1/2}$.
- **R7.** The modeling feasibility bound
  $c_{bm}^\ast = (\mathbf{g}^\top M^{-1}\mathbf{g})^{-1/2}$ by the
  Schur complement; under $M = K \otimes A$ it factors as
  $\sqrt{1 - R^2}\,(\mathbf{g}^\top A^{-1}\mathbf{g})^{-1/2}$ with
  $R^2 = 2c_1^2/(1 + c_1)$, and for an AR(1) process at irregular times
  $\mathbf{g}^\top A^{-1}\mathbf{g} = g_1^2 + \sum_{t \ge 2}
  (g_t - \rho_t g_{t-1})^2/(1 - \rho_t^2)$, with per-transition
  contributions for an on/off profile. (Section 2.2.5 also gives an
  eigenvalue criterion for Hendrickson et al.'s non-separable construct;
  it was not part of the brief and was not searched separately.)
- **R8.** For a two-arm parallel design with per-participant summaries
  (mean, last visit, slope; as is or change from baseline), closed-form
  mean and variance of the arm difference and of the difference in arm
  slopes on $B$, the latter using
  $\mathbb{E}[1/S_{xx}] = 1/\{(n_p - 3)\sigma_B^2\}$, with power from a
  rescaled noncentral $t$.

## 3 Findings per result

### R1. Moments of the paired contrast

**Classification: (a) for the general form; (b) for the expansion.**

The mean and variance of a linear combination,
$\mathbf{a}^\top\boldsymbol{\mu}$ and $\mathbf{a}^\top\Sigma\mathbf{a}$,
are textbook results and need no citation beyond a standard reference.
Variance formulas for per-subject summary statistics under general and
compound-symmetry covariance are the subject of Frison and Pocock (1992,
abstract-only), whose abstract supports compound symmetry as 'a
realistic simplification' for planning; Frison's 1994 LSHTM thesis
(abstract-only) describes variance formulas 'under a general covariance
structure and more specific cases (e.g. compound symmetry)'. Wang and
Schork (2019, partial) compute power for a single
N-of-1 series under AR(1) from the information matrix, which is the same
quadratic-form machinery applied to a regression estimator. Yang,
Steingrimsson and Schmid (2021, verified) give the variance of the
average treatment effect in a series of N-of-1 trials as a GLS matrix
expression with AR(1) or exchangeable residuals, but with a single
outcome process and no carryover.

What differs: no source found expands the variance over three latent
components with an expectancy-scaled placebo variance and separate same-
and cross-visit component correlations. That expansion is routine algebra
on a model that is specific to Hendrickson et al.'s DGP; it is useful but
is not a methodological result in its own right.

### R2. The half-life does not enter the variance

**Classification: a property of the DGP, not a result needing prior art.**

The statement follows from the definition of the process: carryover is
placed in the mean of $BR$ (and in $g_t$), while the response block of
the covariance is built without reference to $t_{1/2}$. Any DGP with that
structure has the property. It is worth stating, because it explains why
carryover affects interaction power only through $\beta$, but it should
be presented as a consequence of the construction and not as a finding.
The qualification in the draft (that repair breaks it) is correct and is
the substantive point. In DGPs where carryover enters the variance, such
as models with a random carryover effect, the property fails; no source
was found that states it for any DGP, which is unsurprising given how
direct it is.

### R3. Population slope and the on-minus-off gap

**Classification: (b) for the slope; (c) for the gap consequence.**

Testing a moderator of a within-subject treatment effect by regressing
the within-subject difference on the moderator is the approach of Judd,
Kenny and McClelland (2001, abstract-only), as summarized by Montoya
(2019, verified): the method forms the difference of the two outcome
measures and regresses it on the moderator, and a nonzero slope is taken
as evidence of an interaction between moderator and condition. The slope
as $\mathrm{Cov}(\Delta, B)/\mathrm{Var}(B)$ is elementary.

What differs: the expression of that slope through the
biomarker-response correlation profile $g_t$, and the consequence that
interaction power depends on carryover only through the gap
$1 - \bar g_{\mathrm{off}}$, were not found in any source. Hendrickson et
al. (2020) report by simulation that power of the aggregated N-of-1
design fell faster than that of the crossover design as carryover was
introduced (abstract-level statement, from a search summary); the
fetched portion of the text (verified, first 100,000 characters)
estimates power by simulation only, describes the covariance as
'coerced to be positive definite', and gives no closed form. The gap
result is the most specific and most useful of the paired-contrast
results, and it is the one the paper can most defensibly call its own,
with the caveat that it is a short derivation once the DGP is written
down.

### R4. Exact within-path power and approximate pooled power

**Classification: within a path, (a); pooled, (b).**

Within a path, $(\Delta, B)$ is bivariate normal, so the slope $t$ test
is the test of zero correlation, and its exact unconditional power is
classical. Sampson (1974, unverified; cited in Shieh 2017 for the
unconditional random-covariate setting) and Gatsonis and Sampson (1989,
abstract-only; Psychological Bulletin 106, 516-524) give exact power for
regression with random normal predictors. Shieh (2017, verified) states
the two-group analogue explicitly as a two-stage expectation,
$\Psi = E_K E_B[P\{|t(\nu, \Delta_{KB})| > t_{\nu,\alpha/2}\}]$, with
$K$ a chi-square variable for the covariate sums of squares; Jan and
Shieh (2019, verified) average a noncentral $F$ power over the chi-square
law of the predictor sum of squares in the same way. The within-path
formula of the draft is the one-group special case of this approach and
should be cited, not claimed.

Pooled across paths, the draft's approximation (between-path differences
in means and slopes absorbed into residual variance) was not found in a
source. Its structure resembles the analysis of a stratified or blocked
trial that omits the stratification factor, for which Kahan and Morris
(2012, abstract-only) report inflated standard errors and conservative
tests. What differs: the specific variance decomposition is ad hoc and
is an approximation; the draft's own check (between-path term under 0.7%
of residual variance in the Hybrid design) is the appropriate support. It
should be described as an approximation used in this paper, not as a
result.

### R5. Treatment-effect power with fixed allocation and size distortion

**Classification: (b) known in a related form.**

The bias of a pooled paired analysis that ignores sequence when sequence
groups differ in size is standard for the AB/BA design: the expected mean
difference is $\Delta - \beta(n_{AB} - n_{BA})/(n_{AB} + n_{BA})$ with
$\beta$ the period effect (course notes, verified, citing Senn 2002 and
Jones and Kenward 2014; Armitage and Hills 1982, verified, set out the
period and sequence model and analyze by the between-group comparison of
period differences, which removes the period effect). The conservative
direction when a balanced allocation induces mean differences between
strata that the analysis ignores corresponds to the result of Kahan and
Morris (2012, abstract-only), who report standard errors 'biased
upwards' and 'type I error rates that are too low'.

What differs: the draft's general multi-path statement, the scaled
noncentral-$t$ approximation with $s^2 = \sum_p w_p v_p/V$, and the
observation that an asymmetric design such as the Hybrid has a nonzero
pooled null mean (from placebo and time-varying contrasts) and hence an
inflated size, were not found in this form. The approximation is of
Satterthwaite type (a scaled chi-square for the sample variance); that
general device is standard and the draft should say so. The size
inflation in the Hybrid design follows from R6 and is a useful applied
point, but the underlying mechanism (a design-induced nonzero mean under
the null) is the classical period and expectancy confounding.

### R6. Decomposition of the bias

**Classification: (b), and a direct consequence of the DGP.**

Carryover bias of the within-subject treatment estimate is classical:
in the AB/BA design with carryover $\gamma$ in the second period of one
sequence, $\mathbb{E}(\bar d_{AB} - \bar d_{BA}) = 2\Delta - \gamma$
(course notes, verified; the model with a treatment by period
interaction after Grizzle 1965 appears in Armitage and Hills 1982,
verified; Grizzle 1965 itself was not read). Placebo and time-varying
contrasts as separate bias terms follow by linearity once the response
is written as a sum of components with known means. The decomposition
$\kappa + \pi + \nu$ is therefore a bookkeeping identity for this DGP. It
is valuable for exposition and should be presented as such, with the
classical carryover bias cited.

### R7. The modeling feasibility bound

**Classification: ingredients (a); assembly and the factorized,
per-transition form (c), with the caveat that a failure to find is not
proof of novelty.**

Ingredients and their sources:

- The criterion that a bordered symmetric matrix with positive definite
  block $M$ is positive definite if and only if its Schur complement is
  positive is textbook (Horn and Johnson, Matrix Analysis; unverified as
  to theorem number). The identification of
  $\mathbf{r}^\top R^{-1}\mathbf{r}$ with a squared multiple correlation,
  and the resulting restriction on one row of a correlation matrix, is
  standard and is the subject of Olkin (1981, Psychometrika 46, 469-472;
  metadata only, keywords 'constrained correlations; multiple
  correlation'). The draft should cite one of these.
- $(K \otimes A)^{-1} = K^{-1} \otimes A^{-1}$, eigenvalues of a
  Kronecker product as products of eigenvalues, and the inverse of an
  equicorrelation matrix are textbook.
- The precision matrix of a stationary AR(1) process sampled at
  irregular times is tridiagonal with explicit entries (Allevius 2018,
  arXiv:1801.03791, verified as to the entries; the paper states that
  'Q is thus a tridiagonal matrix'). The continuous-time AR(1) model for
  unequally spaced longitudinal data, with likelihood by Kalman filter,
  is Jones and Boadi-Boateng (1991, Biometrics 47, 161-175;
  abstract-only); the help page of `nlme::corCAR1` cites Jones (1993,
  Longitudinal Data with Serial Correlation) and Pinheiro and Bates
  (2000) (verified, help page only). The
  innovations form of the quadratic form,
  $x_1^2 + \sum (x_t - \rho_t x_{t-1})^2/(1 - \rho_t^2)$ for unit
  variance, follows from the Markov factorization of the density and is
  consistent with Allevius's entries; it was not found stated in that
  form in a source that was read, but it is standard Gaussian Markov
  algebra (Rue and Held 2005, unverified) and should not be claimed.

What appears to be new: the use of these results to bound the
simulation input $c_{bm}$ for a biomarker correlated with one component
of a multi-component response trajectory; the factorization of the bound
into a component term $\sqrt{1 - R^2}$ and a schedule term; the
per-transition contributions for an on/off profile and the resulting
statement that designs with frequent switches between closely spaced
visits support only small correlations; and the comparison of the bound
across compound-symmetry and separable constructions. Hendrickson et al.
(2020) coerce non-positive-definite matrices without describing the
method or its frequency; in the portion of the text that was fetched
(verified) no bound is derived. The general literature on feasible
correlation matrices for simulation (Ghosh and Henderson, Cornell
technical reports on NORTA feasibility; abstract-only via search)
addresses a different question, feasibility
for given marginals, and does not supply this bound. No source was found
that derives a feasibility bound of this kind for trial simulation, but
the search of the simulation and psychometric literature was not
exhaustive.

### R8. Parallel-group closed forms

**Classification: (a) for the treatment effect; (b) for the interaction.**

Variances of summary-measure analyses (mean over visits, change from
baseline, last visit, per-subject slope) for two-arm repeated-measures
trials are standard (Frison and Pocock 1992, abstract-only; Matthews et
al. 1990, BMJ, on summary measures, unverified and listed from general
knowledge). The pooled two-sample $t$
power for a known difference in means is textbook.

For the interaction, Shieh (2017, verified) gives exact and approximate
power for the difference of two regression slopes with normally
distributed covariates, the same estimand as R8's interaction. Shieh's
exact method averages the noncentral-$t$ tail over a chi-square and a
beta variable; his approximation substitutes $E[SS_X]$. The draft
instead uses $\mathbb{E}[1/S_{xx}] = 1/\{(n_p - 3)\sigma_B^2\}$, the
mean of an inverse chi-square with $n_p - 1$ degrees of freedom, which is
correct and standard but does not appear in Shieh (2017) (verified
absent). What differs: the draft's variance uses this exact inverse
mean, and the rescaled noncentral-$t$ power is an approximation that
differs from Shieh's exact two-stage power. The draft should cite Shieh
(2017) for the estimand and test, and either adopt the exact method or
state that its own power is an approximation that agreed with Monte
Carlo in the cells of Table 6. The finding that the slope summary carries
no interaction when $g_t$ is constant on drug is a property of the DGP.

## 4 Recommended novelty claim and results to cite

Recommended wording:

> For the component-sum data-generating process, we derive closed-form
> moments and power for the paired-contrast estimators of the treatment
> effect and the biomarker interaction, and a closed-form bound on the
> biomarker-response correlation that the process can represent. The
> ingredients are standard: moments of linear contrasts, exact power for
> regression on a random normal covariate, the Schur-complement
> criterion for positive definiteness, and the precision matrix of an
> autoregressive process. What the derivations add is their application
> to this process, which shows that the carryover half-life leaves the
> variance of the contrast unchanged and acts on interaction power only
> through the on-minus-off gap of the correlation profile, and that the
> feasibility bound factors into a component term and a schedule term
> in which each change of drug state between closely spaced visits
> lowers the bound.

Avoid 'new closed-form power' without qualification, 'exact' for the
pooled and treatment-effect powers (both are approximations), and any
suggestion that the within-path power formula is original.

Results to cite rather than claim:

- moments of a linear contrast (any standard text) and summary-measure
  variances under compound symmetry (Frison and Pocock 1992);
- exact power of the slope test with a random normal predictor
  (Sampson 1974; Gatsonis and Sampson 1989; Shieh 2017 for the
  two-group form used in R8);
- regression of a within-subject difference on a moderator as the test
  of a moderator by condition interaction (Judd, Kenny and McClelland
  2001; Montoya 2019);
- carryover and period bias of crossover estimates (Grizzle 1965;
  Armitage and Hills 1982; Senn 2002; Jones and Kenward 2014);
- conservative tests when a balancing factor is omitted from the
  analysis (Kahan and Morris 2012), as the analogue of R5;
- the Schur-complement criterion and its multiple-correlation reading
  (Horn and Johnson; Olkin 1981);
- Kronecker product algebra (any standard text);
- the tridiagonal precision of an irregularly sampled AR(1) process and
  its continuous-time model (Jones and Boadi-Boateng 1991; Allevius
  2018);
- Satterthwaite-type scaled chi-square approximation for R5.

Of the eight results, R2 and R6 should be presented as consequences of
the DGP, R1, R4 (within path) and R8 (treatment effect) as applications
of standard results, R4 (pooled) and R5 as approximations with Monte
Carlo support, and R3 and R7 as the derivations that carry the paper's
argument.

## 5 Source table

Status: V verified, P partial, A abstract-only or metadata, U
unverified. Relevance gives the result(s) concerned.

| Source | Venue | St. | Relevance |
|---|---|---|---|
| Armitage, Hills 1982 | Statistician 31:119 | V | R5, R6 |
| Allevius 2018 | arXiv 1801.03791 | V | R7 AR(1) |
| Blackston et al. 2019 | Healthcare 7:137 | A | sim only |
| Chen, Chen 2014 | PLoS ONE 9:e87752 | U | not read |
| Frison, Pocock 1992 | Stat Med 11:1685 | A | R1, R8 |
| Gatsonis, Sampson 1989 | Psychol Bull 106:516 | A | R4 |
| Ghosh, Henderson | Cornell tech. rep. | A | R7 (other) |
| Grizzle 1965 | Biometrics | U | R6 |
| Hendrickson et al. 2020 | Front Digit Health | V | R3, R7 |
| Holford et al. 2010 | review, CTS | U | sim only |
| Horn, Johnson | Matrix Analysis | U | R7 |
| Jan, Shieh 2019 | BMC Med Res Meth 19:54 | V | R4 |
| Jones, Boadi-Boateng 1991 | Biometrics 47:161 | A | R7 |
| Jones, Kenward 2014 | book | U | R5, R6 |
| Judd et al. 2001 | Psychol Methods 6:115 | A | R3 |
| Kahan, Morris 2012 | Stat Med 31:328 | A | R4, R5 |
| Matthews et al. 1990 | BMJ | U | R8 |
| Montoya 2019 | Behav Res Meth 51:61 | V | R3 |
| Olkin 1981 | Psychometrika 46:469 | A | R7 |
| Percha et al. 2019 | JMIR 21:e12641 | U | not read |
| Rue, Held 2005 | GMRF book | U | R7 |
| Sampson 1974 | JASA 69:682 | U | R4 |
| Senn 2002 | book | U | R5, R6 |
| Senn 2019 | SMMR 28:372 | A | R1, R4 |
| Shieh 2017 | PLoS ONE 12:e0177682 | V | R4, R8 |
| Tang, Landes 2019 | arXiv 1904.01622 | A | R1 |
| Wang, Schork 2019 | Healthcare 7:84 | P | R1 |
| Yang et al. 2021 | arXiv 2110.08970 | V | R1, R4 |
| Zucker et al. 2010 | J Clin Epi 63:1312 | U | not read |
| AB/BA course notes | bookdown.org | V | R5, R6 |

Notes on the table. The course notes are a secondary teaching source and
are listed only because they reproduce the standard formulas that were
checked; the manuscript should cite Senn (2002) or Jones and Kenward
(2014) after checking the relevant chapter. Wang and Schork (2019,
Healthcare 7:84) is the paper behind the bibliography key `wang2019`;
it is a different paper from Blackston et al. (2019, Healthcare 7:137),
which is a simulation comparison of aggregated N-of-1, parallel and
crossover trials. Yang et al. (2021) use a normal-approximation Wald
power, not a noncentral $t$, and model neither carryover nor a
treatment by covariate interaction (verified). DOIs where known:
Hendrickson et al. 10.3389/fdgth.2020.00013; Jan and Shieh
10.1186/s12874-019-0697-9; Kahan and Morris 10.1002/sim.4431; Olkin
10.1007/BF02293804; Jones and Boadi-Boateng 10.2307/2532504; Senn
10.1177/0962280217726801; Frison and Pocock 10.1002/sim.4780111304;
Shieh 2017 PMC5435249; Montoya 2019 PMC6420436; Zucker et al.
10.1016/j.jclinepi.2010.04.020; Percha et al. 10.2196/12641; Chen and
Chen 10.1371/journal.pone.0087752. Course notes: bookdown.org/
charlotte_micheloud93/Clinical_Biostatistics/crossover-trials.html.
The table has 30 rows plus the course notes; Matthews et al. and
Horn and Johnson are listed from general knowledge, not screened.

## 6 Gaps and what was not checked

- **Not accessed in full.** Gatsonis and Sampson (1989), Sampson (1974),
  Olkin (1981), Frison and Pocock (1992), Judd, Kenny and McClelland
  (2001), Grizzle (1965), Senn (2002, 2019), Jones and Kenward (2014),
  Kahan and Morris (2012), Jones and Boadi-Boateng (1991) and Horn and
  Johnson. Classifications that rest on them are provisional; the
  Sampson (1974) and Gatsonis and Sampson (1989) texts (on which the
  (a) for R4 within a path rests), and the Olkin, Frison and Pocock,
  and Senn (2019) texts are the most important to check before
  submission.
- **Named in the brief but not read.** Zucker et al. (2010), Percha et
  al. (2019), Chen and Chen (2014), and Schmid's other N-of-1 papers.
  From their titles and the project's prior use, they are simulation
  or analysis comparisons and are unlikely to contain R3 or R7, but
  this was not verified.
- **Pharmacometric trial simulation.** One search only. It found
  model-based power comparisons and a review by Holford, Ma and
  Ploeger (2010) cited secondhand; none was read, and no closed-form
  feasibility bound or contrast power appeared in the snippets.
- **Wang and Schork (2019).** The Zotero text extraction was
  fragmentary, so whether the paper gives an explicit closed form for
  carryover bias under AR(1) was not established.
- **Tool limits.** The Zotero semantic search was unavailable; only
  keyword search of the library was used. Several statements in search
  summaries were the search tool's own derivations (for example the
  AR(1) quadratic form) and are not attributed to the sources here.
- **Code.** `R/build.R` and the function bodies of `R/estimand.R` were
  not read; the results were taken from the manuscript text. Whether
  the code implements exactly the stated formulas (for example the
  inverse chi-square mean in R8) was not checked.
- **Mathematics.** The Markov form of $\mathbf{g}^\top A^{-1}\mathbf{g}$
  in R7 was computed in R for one irregular schedule (six visits,
  $\rho = 0.7$, a mixed on/off/decaying profile): the direct solve and
  the sum agreed (3.876832 both), a single numerical check. The
  per-transition contributions and the inverse chi-square mean of R8
  were inspected against the formulas, not computed. The
  compound-symmetry expansion of R1 and the eigenvalue criterion for
  the non-separable construct were not re-derived.
- **Novelty in general.** No search can show absence. The (c) parts of
  R3 and R7 mean only that no prior statement was found in the sources
  listed above.
