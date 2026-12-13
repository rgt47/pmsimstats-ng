# D8. Choosing the half-life and testing the main effect
*2026-12-12 07:27 PST*

Author: pmsimstats team

Status: revised draft. It passed a referee pass and a correction pass,
and the cross-document audit corrections of 2026-12-12 are applied. No
sign-off by the project lead is recorded. Written from `docs/57`,
`docs/58`, `docs/62` and `docs/64` as read on 2026-12-12, with the stored
output files named in Section 8 read for the tables. Derivations that the mathematics compendium (CM) holds are cited by
equation label and are not repeated.

## 1. Purpose, prerequisites and evidence regime

### 1.1 Purpose

The recommended analysis of a Hybrid trial weights each off-drug visit
by an exposure-decayed drug indicator $D_{bc,it}$. The indicator
depends on an analysis half-life $t_{1/2}^a$ that the analyst sets. This
document asks how that half-life may be set, and what each choice does
to the Type I error and the power of two tests.

Part A treats the biomarker-by-drug interaction $\beta_{bm:D}$. It draws
on `docs/57` Methods 1 to 8, on the catalog of `docs/62` and on the
first-pass evaluation of `docs/64`. Part B treats the drug main effect
$\beta_D$. It draws on `docs/58`, Propositions 1 to 7, the closed-form
power and the randomization tests.

The reader needs the model statement of D6 and the refined process of
D3. The reader does not need any other consolidated document.

### 1.2 The F-family names and the two conclusions

Three naming problems must be settled before the results.

First, the letter F labels a family of analyses of the interaction.
F1 is the recommended model of D6, with the biomarker terms and the
expectancy terms. The suffixes mark how $t_{1/2}^a$ is set. F1 fixes it
in advance. F1A chooses it by AIC with the interaction in the model.
F1A0 chooses it by AIC on the model without the interaction. The suffix
B adds a parametric bootstrap that repeats the selection in every
resample.

Second, `docs/58` used the labels F1, S, VF and F1A for models of the
main effect. Those models have no biomarker terms. The label F1 then
named two different models in two documents. We rename every
main-effect analysis with the prefix 'M-', as `docs/59` decided.
Table 1 gives both sets.

| Label here | Model | Document | Former label |
|---|---|---|---|
| F1 | `Sx ~ bmc + t + X + bmc:X + De + bmc:De`, test of `bmc:X`, $t_{1/2}^a$ fixed | `docs/56`, `docs/57` | F1 |
| F1 (policy) | F1 with $t_{1/2}^a = 0.2$ week | `CLAUDE.md` | F1h02 in `docs/57` |
| F1 (stress base) | F1 with $t_{1/2}^a = 0.5$ week | `docs/47`, `docs/57` | F1 in `docs/57` |
| F1A | F1 with $t_{1/2}^a$ by AIC, interaction in the selection model | `docs/57` | F1A |
| F1A0 | F1 with $t_{1/2}^a$ by AIC on the model without the interaction | `docs/57` | F1A0 |
| F1A0B, F1AB | F1A0 or F1A with bootstrap calibration | `docs/57` | same |
| M-S | `Sx ~ t + X`, linear time, test of `X` | `docs/58` | S |
| M-F1 | `Sx ~ t + X + De`, test of `X` | `docs/58` | F1 |
| M-VF | visit indicators plus `X`, test of `X` | `docs/58` | VF |
| M-F1A, M-VFA | M-F1, M-VF with $h$ by AIC with `X` in the model | `docs/58` | F1A, VFA |
| M-RV, M-RF | randomization test of the M-VF or M-F1 statistic | `docs/58` | RV, RF |
| M-MX-F1, M-MX-VF | maximum of $\lvert T(h)\rvert$ over the grid | `docs/58` | MX-F1, MX-VF |
| G1 to G9 | paper 02 specifications on `Sx ~ bm + t + X + bm:X` | `docs/62` | G1 to G9 |

Table: Analysis labels used in this document

We note one conflict in the labels. The catalog `series/appA` describes
M-VF as a 'vertically-flipped' test. `docs/58` defines VF as visit
effects plus $D_{bc}$. We follow `docs/58` (inspected).

The policy value matters for reading the sources. The project policy of
2026-10-11 fixes $t_{1/2}^a$ at 0.2 week for F1. The text of `docs/57`
was written on 2026-10-09 and 2026-10-10 and calls F1 the model at 0.5
week. It reports the 0.2-week model as F1h02. When we quote `docs/57` we
state which of the two we mean.

Third, and most important, the two parts reach opposite conclusions on
whether a null-model selection exists. In Part A the half-life enters
the model through the regressor $D_{bc,it}$ in two places. One place is
the drug main effect and the other is the interaction. A model without
the interaction still contains the drug main effect, so it still
depends on $t_{1/2}^a$. The data can then choose the half-life without
looking at the tested term. This is F1A0. It held size in the largest
run, with a pooled null rate of 0.053 over 12,000 trials (docs/57
Section 8.2, regime R4).

In Part B the tested term is the drug main effect. It is the only place
where the half-life enters. A model without it does not depend on the
half-life, so no null-model selection exists. Every likelihood-based
choice of the half-life looks at the tested term. AIC selection is then
a maximum of $\lvert t\rvert$ statistics referred to a single-test
critical value. Its closed-form size is 0.088 for M-F1 in the Hybrid
design. The Monte Carlo rate is 0.093 with MCSE 0.012 and 600 trials
(docs/58 Sections 9.1 and 11).

A reader who wants one rule should take the following. For the
interaction, fix the half-life at 0.2 week (F1). This is the recommended
analysis of settled decision 1. Choosing the half-life from the null-model
profile and calibrating the test (F1A0B) is provisional. For the main
effect, fix the half-life in advance or compute the whole select-then-test
statistic inside a randomization test.

### 1.3 Evidence labels and regimes

The master definitions of the evidence labels are in D10 Section 1.1.
'Verified (docs/N)' means the source ran the computation and stored the
output, and we read it without rerunning it. 'Reproduced 2026-12-12' means
we reran closed-form arithmetic for this document. 'Inspected' means we
read code or stored output. 'Derived' means the result follows from an
equation. 'Argued' means a reasoned claim that no computation checked. D10
has no label 'argued'. Its nearest label is 'inferred', which means a
judgment from the pattern of the evidence. We use 'quoted' for a value
that a source gives and that we did not recompute. D10 does not define
that word. Its nearest labels are 'inspected' where we read the source and
'unverified' where we did not check the value.

Closed-form values carry no Monte Carlo error. Monte Carlo values carry
the replicate count and the standard error.

The results come from five regimes. They are not interchangeable.

| Regime | Carryover | Allocation | Fixed $t_{1/2}^a$ of F1 | Source |
|---|---|---|---|---|
| R3, stored stress test | recursive | fixed | 0.5 week | `docs/47`, `docs/57` Sections 1 to 7 |
| R4, refined-process extension | anchored | randomized | 0.5 and 0.2 week | `docs/57` Section 8, `simrun` job 14 |
| R6, paper 02 driver | anchored | 'RH fixed allocation' | 0.2 week | `docs/64` |
| R7, rerun at 0.2 week | anchored | driver default, randomized | 0.2 week | untracked directory `strawman-stress-th02/` |
| RM, main-effect closed form | anchored | randomized | 0.2 week | `docs/58` |

Table: Regimes in this document

The identifiers R3, R4, R6, R7 and RM are local to this document. D5 and
D6 use R3, R4 and R6 for other runs. The master identifiers of D10 Section
3.4 map as follows: R3 is T1, R4 is X57, R6 is X64, R7 is T5 and RM is RM.
D6 R4 covers two runs, T2 and X57. D8 R4 is X57 only. The same section of
D10 lists the master identifiers for every run.

We infer that the simulated values of Part A (R4, R6 and R7) come from
generators that use Rule 1 of D3 Section 3.6. Rule 1 holds the
biomarker-response correlation constant on drug and lets it decay off
drug. We did not read the coupling code of the drivers. Decision 4 of
`docs/96` (the gradual-onset rule) is open. D3 reports that Rule 2 lowers
the closed-form power of the Hybrid mean-shift form at 2 weeks from 0.272
to 0.170. The power levels, the F1A0B gains and the maximin shortfalls of
this document have not been recomputed under Rule 2. We do not choose a
rule. Whether the size results and the Part B closed forms depend on the
rule is unverified.

R3 used the published recursive carryover, which `docs/53` shows to be
an error (D2 Section 5). Decision 6 of `docs/96` (the half-life policy)
excludes the stored 0.5-week runs as results. We therefore use
R3 numbers only to document how F1A fails and how often the data choose
each half-life. We label them 'stored' each time. The F1 arm at 0.5 week
in R4 and the 0.5-week column of Section 3.9 are also 0.5-week values.
We use them only as regime values for contrasts with the 0.2-week arm
and not as results. Section 7 lists the remaining question as an open
item.

R4 and R6 disagree about allocation. `docs/57` states that the
extension used randomized allocation, and `docs/58` lists randomized path
allocation in its definition of the refined process. `CLAUDE.md` states
that the refined process keeps the original fixed numbers per path and
that randomization of path allocation is not part of its definition
(decision of 2026-10-21). `docs/64` follows `CLAUDE.md`. We state the
conflict and do not resolve it. The effect on the comparison of
Section 3.7 is unquantified. For Part B the conflict matters more,
because a randomization test is exact only for the allocation rule that
the trial used (Section 4.9).

R7 is the stress test rerun at the policy half-life of 0.2 week. The
driver grid is 0, 0.25, 0.5, 1 and 2 weeks. It is not the policy grid
of 0, 0.2, 0.5, 1 and 2 weeks. We use R7 only where a question of
`docs/57` or `docs/64` depends on it (Section 3.9).

## 2. Summary for a clinician

A Hybrid trial asks whether a biomarker predicts who benefits from a
drug. The analysis must say how fast the drug effect fades after
stopping. We call that fade the carryover half-life. The true value is
not known. The analyst can fix a value before seeing the data or can
let the data choose.

For the biomarker question, fixing the value works. The test keeps its
nominal 5% error rate even when the fixed value is wrong. Fixed at 0.5
week it rejected 5.3% of 12,000 null trials. Fixed at 0.2 week it
rejected 5.0%. Letting the data choose in the obvious way inflates the
error rate to 6.0%. A choice made without looking at the biomarker term
held the rate at 5.3%. A choice that is calibrated by a bootstrap held
it at 5.0%. The Monte Carlo standard error of each pooled rate is 0.2
percentage point.

The bootstrap choice may add power. In one simulation study it raised
power from 0.352 to 0.500 when the true half-life was 2 weeks. The cell
had 500 trials and each power has a standard error of about 0.02. A second
study found a gain in one of six cells and no gain in the other five.
The two studies used different programs and have not been reconciled. We
therefore keep the fixed value of 0.2 week as the recommended analysis.
The data-chosen version is provisional.

For the question of whether the drug works at all, the situation is
different. The half-life enters the model only through the drug term.
Any choice of it by the data looks at the drug test itself. Such a choice
rejected 8.8% of null trials in a closed-form calculation and 9.3% in a
simulation of 600 trials, with a standard error of 1.2 percentage points.
A fixed value of 0.2 week gives about 5.8% at 70 participants and 6.8%
at 150, both closed-form values without Monte Carlo error. The exact
alternative is a randomization test. It keeps the error rate at 5% by
construction. Its closed-form power is 0.39, against 0.63 for the
model-based test, at one effect size.

In every trial we report the data's own estimate of the half-life with
its profile interval. A Hybrid trial separates a short half-life from
one of a week or more. It does not separate 0 from 0.5 week.

## 3. Part A: the interaction

### 3.1 What the half-life is and what each choice must satisfy

F1 is the linear mixed model of D6. In symbols,
$$
Y_{it} = \beta_0 + \beta_B B^c_i + \beta_T w_t + \beta_D D_{bc,it}(h)
  + \beta_{bm:D} B^c_i D_{bc,it}(h) + \beta_\eta \eta_t
  + \beta_{bm:\eta} B^c_i \eta_t + u_i + \varepsilon_{it},
$$
where $h$ is the analysis half-life and $D_{bc,it}(h)$ equals 1 on drug,
$2^{-t_{sd}/h}$ off drug after first exposure and 0 before it. The
residuals follow a continuous-time AR(1) process in weeks. The test of
$H_0: \beta_{bm:D} = 0$ uses CR2 standard errors with Satterthwaite
degrees of freedom. CM defines the model and its limit (eq:bp-plim).

Four facts about $h$ underlie every later result.

1. In the Hybrid design the half-life changes $D_{bc,it}$ only at the
   off-drug visits. These visits differ by path. Path 1 has weeks 11, 12
   and 20. Path 2 has weeks 11, 12 and 16. Path 3 has weeks 10, 11, 12
   and 20. Path 4 has weeks 10, 11, 12 and 16 (inspected, docs/57
   Section 3.1).
2. The analysis half-life is a working parameter. It need not equal the
   half-life $t_{1/2}$ of the data-generating process. The analysis
   replaces the Gompertz rise on drug by a constant $\beta_D$ and the
   off-drug decay by $\beta_D 2^{-t_{sd}/h}$. The best-fitting $h$ then
   reflects the on-drug shape, the visit schedule and the correlation
   structure as well as the pharmacology (argued, docs/57 Section 3.2).
3. In the stored stress test, AIC chose 1 or 2 weeks in 85% of null
   trials of the compound-symmetry cell. The stated half-life was 0.5
   week (verified, docs/57 Section 3.5, regime R3).
4. A data-chosen $h$ is therefore an estimate of the best-fitting
   regressor. It is not an estimate of the drug's carryover half-life,
   and a report must say so.

### 3.2 Why a fixed half-life keeps its size and why F1A does not

**A fixed half-life.** Suppose $c_{bm} = 0$ and the biomarker is purely
predictive. For any $h$ fixed before the outcome is seen, the probability
limit of $\hat\beta_{bm:D}$ is 0 (derived, CM eq:bp-plim and docs/56
Section 6.2). A wrong $h$ mis-scales the alternative. It lowers power
and does not create false positives.

The stress test agrees. F1 at 0.5 week rejected 0.049 of null trials
when the true half-life was 0 and 0.061 when it was 1 week (quoted,
docs/47 Section 3, regime R3). We know of no cell that combined a
prognostic biomarker with a wrong half-life before the extension of
Section 3.6.

**F1A.** Every candidate model has the same number of parameters. AIC
differences are therefore log-likelihood differences. Write $\ell_1(h)$
and $\ell_0(h)$ for the ML log-likelihoods with and without the
interaction. Then
$$
\ell_1(h) = \ell_0(h) + \tfrac12 \mathrm{LR}(h), \qquad
\mathrm{LR}(h) \approx T(h)^2,
$$
where $T(h)$ is the CR2 $t$ statistic at $h$ (derived here. CM
eq:invd-aic states the AIC selection rule over the grid and not this
identity).
F1A maximizes $\ell_0(h) + \tfrac12 T(h)^2$. It rewards the half-life at
which the interaction looks strongest and then tests as if $h$ were fixed.
This is the post-selection problem of Leeb and Poetscher (2005).

Two limiting cases describe the behavior (derived). If $\ell_0$ is steep
in $h$, the drug main effect determines the half-life, and F1A behaves
like F1A0. If $\ell_0$ is flat, F1A becomes the maximum of $\lvert T(h)
\rvert$ referred to a single-$t$ critical value. The inflation is mild
because the five $T(h)$ are strongly correlated. In the example trial of
Section 3.4 they move smoothly from $-0.80$ to $-0.04$ over the grid.

**Stored evidence.** The next table compares F1A with F1 at 0.5 week on
the same null trials, by the half-life that F1A selected.

| Selected $t_{1/2}^a$ (weeks) | Trials | F1 at 0.5 week | F1A |
|---|---|---|---|
| 0 | 3,148 | 0.051 | 0.053 |
| 0.25 | 1,655 | 0.048 | 0.051 |
| 0.5 | 2,934 | 0.051 | 0.051 |
| 1 | 1,967 | 0.056 | 0.064 |
| 2 | 1,295 | 0.046 | 0.079 |
| all | 10,999 | 0.051 | 0.057 |

Table: Null rejection rates on the same trials of the 11 non-prognostic
null cells, by the half-life F1A selected (verified, docs/57 Section 3.4,
regime R3, stored). Complete pairs only. The MCSE of the pooled rows is
0.002 and of the rows by selection is at most 0.007.

When F1A keeps 0.5 week it is F1. When it moves to 2 weeks it rejects
0.079 of trials, against 0.046 for F1 on the same trials. F1's own rate
in those trials stays near 0.05, so the excess comes from the selection
and not from the trials.

### 3.3 What a trial says about the half-life

The next table gives the share of null trials in which F1A's AIC chose
each grid value, for selected cells.

| Null cell | True $t_{1/2}$ | 0 | 0.25 | 0.5 | 1 | 2 |
|---|---|---|---|---|---|---|
| base, AR(1), $\rho = 0.7$ | 0.5 | 0.232 | 0.230 | 0.379 | 0.121 | 0.038 |
| $t_{1/2} = 0$ | 0 | 0.870 | 0.082 | 0.044 | 0.003 | 0.001 |
| $t_{1/2} = 1$ week | 1 | 0.012 | 0.027 | 0.194 | 0.417 | 0.350 |
| compound symmetry, $\rho_{cs} = 0.8$ | 0.5 | 0.019 | 0.025 | 0.110 | 0.382 | 0.464 |
| $N = 150$ | 0.5 | 0.138 | 0.286 | 0.479 | 0.092 | 0.005 |
| Weibull decay, shape 2 | 0.5 | 0.710 | 0.167 | 0.107 | 0.012 | 0.004 |

Table: Share of null trials in which AIC chose each analysis half-life
(verified, docs/57 Section 3.5, regime R3, stored). Each cell has 1,000
trials, so each share has an MCSE of at most 0.016.

We read the table in three points. The likelihood separates 'little
carryover' from 'a week or more'. It chose 0 in 87% of trials when the
truth was 0, and 1 or 2 weeks in 77% when the truth was 1 week. It chose
the true 0.5 week in only 38% of base-cell trials. The choice also
depends on the correlation structure and on the decay shape, as the
compound-symmetry and Weibull rows show. This is the working-parameter
point of Section 3.1.

### 3.4 Eight methods and the permutation test

Each method of `docs/57` is described by its idea, its validity, its
cost and its status. Table 5 collects the status. We give the reasoning
for each below.

**Method 1, fixed in advance.** Set $h$ before the data are seen and
report F1 over the grid as a sensitivity analysis. No selection occurs,
so the size is that of the CR2 test at a fixed regressor. The sensitivity
grid is descriptive and must not be used to choose the reported value.
The limit of a fixed value is power. At $c_{bm} = 0.30$ and a fixed 0.5
week, size-adjusted power was 0.496 when the true half-life was 0 and
0.272 when it was 1 week (quoted, docs/47 Section 6, regime R3). How much
of that fall comes from the mismatch has not been separated from the
longer fading of the coupling.

**Method 2, selection blind to the interaction (F1A0).** Choose $h$ by
ML on F1 without the interaction. Refit F1 at that $h$ by REML and test
with CR2. Section 6.1 gives the first-order argument. It rests on two
cases. When the biomarker is independent of the whole outcome vector,
any selection that uses only the outcome leaves the test at its nominal
level. When the drug main effect identifies the half-life, the half-life
is asymptotically orthogonal to the interaction. The argument fails for
a prognostic biomarker, for dropout related to the biomarker and for very
small $N$.

A guarded variant, F1G, keeps 0.5 week unless the null-model profile
rejects it at level 0.05. It was defined after the illustration of
Section 3.5 was seen and is therefore post hoc.

**Method 3, sample splitting and cross-fitting.** Choose $h$ on a random
half of the participants within path. Test on the other half. A single
split is exact with respect to the selection and tests on $N/2$
participants, so the noncentrality falls by about $\sqrt 2$. The
cross-fit average and the Cauchy combination of the two $p$ values
recover information and are approximate.

**Method 4, report the half-life.** Report the ML estimate under the
null model, the profile likelihood over a fine grid and a
profile-likelihood interval. The interval is the set of half-lives not
rejected by a likelihood-ratio test at level 0.05. The $\chi^2_1$
reference is not exact. The parameter has a boundary at 0 and another at
infinity, and a flat profile makes the half-life weakly identified. The
interval describes the likelihood. Its coverage has not been evaluated.
Costs are 11 seconds per trial on a 52-point grid (verified, docs/57
Section 5).

**Method 5, parametric bootstrap of the whole procedure (F1AB, F1A0B).**
Fit the null model at its own selected half-life. Simulate resamples
with the observed visits, biomarker values and paths. Repeat the whole
selection and test on each resample. Refer the observed statistic to the
resampled distribution. The procedure is valid by construction up to the
fit of the null model. It does not repair a misspecified analysis model.
A real analysis needs about $M = 999$ resamples, which is about 17
worker-minutes per trial for F1A0B at $N = 70$ (derived, docs/57
Section 8.4). The simulation results below use the warp-speed method of
Giacomini, Politis and White (2013). It draws one resample per trial and
pools them within a cell.

**Method 6, joint estimation.** Treat $\omega = \log t_{1/2}^a$ as a
parameter of a nonlinear mixed model. The cross-information between
$\beta_{bm:D}$ and $\omega$ is $O_p(N^{1/2})$ when paths are assigned
independently of the biomarker, against $O(N)$ for the other blocks. The
half-life is then asymptotically orthogonal to the interaction under the
null (derived, Section 6.2). The condition fails in practice. The ML
estimate was on the boundary at 0.024 week in the example trial, and no
CR2 analog exists for a nonlinear mean parameter. The method is proposed
and was not run.

**Method 7, maximum statistic over the grid.** Test $\max_h \lvert T(h)
\rvert$ against its joint null distribution. Bonferroni is exact and
conservative. A multivariate normal reference is approximate. A
bootstrap reference is valid up to the null model. The method has no
single estimand, which weakens its use for a reader who wants an effect
size.

**Method 8, marginalizing over the half-life.** Average over the grid
with smoothed AIC weights. The weights use $\ell_1$, so they inherit a
damped version of the preference of F1A. A weighting with $\ell_0$ is
post hoc. The Bayesian version needs a custom Stan program and was not
run.

**Permutation tests.** Permuting the biomarker across participants gives
the distribution under the strong null that the biomarker is unrelated to
the outcome in every respect. When the biomarker is prognostic,
permutation destroys an association that remains in the observed data.
It is not valid for the hypothesis of interest. A residual permutation in
the manner of Freedman and Lane (1983) within path is approximate, costs
about as much as the bootstrap and needs more exchangeability
assumptions. We do not recommend it over the bootstrap.

| Method | Validity | Status |
|---|---|---|
| 1. F1 fixed | exact with respect to selection | evaluated in R3 and R4 |
| F1A | none, post-selection | evaluated, fails |
| 2. F1A0 | first order, with conditions | evaluated in R3 and R4 |
| 3. split, cross-fit | exact for the single split, approximate otherwise | illustrated in R3 only |
| 4. profile interval | descriptive, coverage unknown | one trial |
| 5. F1A0B, F1AB | by construction, up to the null model | evaluated in R4 by warp-speed bootstrap |
| 6. joint estimation | fails near boundaries | proposed |
| 7. maximum of $\lvert T\rvert$ | exact (Bonferroni), approximate (normal), by construction (bootstrap) | evaluated in R4 |
| 8. averaging | unknown | AIC-weight version evaluated in R4 |
| permutation | invalid (biomarker), approximate (residual) | not run |

Table: Status of the methods of docs/57 Section 4 (inspected, docs/57
Section 7.1)

### 3.5 The small illustration (regime R3, stored)

`docs/57` Section 6 ran 1,500 replicates on the stored stress-test
trials. It used four cells. The base null and the null at true $t_{1/2} =
1$ week had 500 trials each. The prognostic natural-course null had 250
and the base alternative at $c_{bm} = 0.30$ had 250. F1 and F1A
reproduced the stored estimates exactly in every replicate, with a
maximum absolute difference of 0.

| Method | Pooled null ($n = 1{,}000$) | Power, $c_{bm} = 0.30$ ($n = 250$) |
|---|---|---|
| F1, fixed 0.5 week | 0.061 | 0.400 |
| F1A | 0.074 | 0.428 |
| F1A0 | 0.067 | 0.396 |
| F1G, post hoc | 0.063 | 0.400 |
| AIC-weight average, $\ell_1$ | 0.053 | 0.388 |
| AIC-weight average, $\ell_0$, post hoc | 0.049 | 0.356 |
| single split | 0.044 | 0.208 |
| cross-fit, average | 0.061 | 0.372 |
| cross-fit, Cauchy | 0.050 | 0.292 |
| maximum of $\lvert T\rvert$, Bonferroni | 0.024 | 0.220 |
| maximum of $\lvert T\rvert$, warp-speed bootstrap | 0.048 | 0.384 |

Table: Rejection rates at nominal 0.05 on stored stress-test trials
(verified, docs/57 Section 6.2, regime R3, stored). The pooled-null MCSE
is 0.007 to 0.008. The power MCSE is 0.026 to 0.031. The warp-speed
rows carry a larger error than their binomial MCSE. The pooled-null
column was checked against `57-mc-pooled-null.csv`.

We read four points. F1A0 removed about half of the excess of F1A, which
is 0.067 against 0.074 with F1 at 0.061. A single split lost half the
power, 0.208 against 0.400. Averaging held size at 0.053. The base
alternative has the true half-life at 0.5 week, so no data-chosen rule
could gain power there. The cells where it could gain were not run.

### 3.6 The extension (regime R4)

`simrun` job 14 ran 58 cells and 40,000 fresh trials on the committed
tree of commit e077526. It used anchored carryover and randomized
allocation. There are 22 null cells at 1,000 trials and 36 alternative
cells at 500 trials. Every analysis was fitted to the same trials, so
comparisons are paired. The screens require a pooled null rate within
0.046 and 0.054 over the 12 non-prognostic null cells, no cell above
0.075, and a flag for a prognostic cell above 0.075. We read the tables
from the stored decision files.

| Analysis | Pooled, 12 cells | Worst non-prognostic cell | `prog-BL` | Screens |
|---|---|---|---|---|
| F1, fixed 0.5 | 0.053 | 0.062, Weibull $k = 2$ | 0.057 | pass |
| F1, fixed 0.2 (policy) | 0.050 | 0.058, Weibull $k = 2$ | 0.061 | pass |
| F1A | 0.060 | 0.077, MAR dropout | 0.063 | fails band and cap |
| F1A0 | 0.053 | 0.062, MAR dropout | 0.055 | pass |
| F1G, post hoc | 0.053 | 0.065, Weibull $k = 2$ | 0.057 | pass |
| AIC-weight average, $\ell_1$ | 0.0455 | 0.059, Weibull $k = 2$ | 0.042 | fails band, conservative |
| maximum, Bonferroni | 0.018 | 0.026, Weibull $k = 2$ | 0.024 | fails band, conservative |
| maximum, multivariate normal | 0.072 | 0.088, $N = 35$ | 0.066 | fails band and cap |
| maximum, multivariate $t$ | 0.053 | 0.063, Weibull $k = 2$ | 0.050 | pass, prognostic flag |
| F1, bootstrap | 0.050 | 0.059, $N = 150$ | 0.077 | pass, prognostic flag |
| F1AB | 0.050 | 0.064, MAR dropout | 0.075 | pass, at the cap |
| F1A0B | 0.050 | 0.063, MAR dropout | 0.071 | pass |
| AIC-weight average with bootstrap | 0.048 | 0.061, Weibull $k = 2$ | 0.076 | pass, prognostic flag |
| maximum with bootstrap | 0.051 | 0.063, $N = 150$ | 0.067 | pass |

Table: Null rejection rates at nominal 0.05 (inspected, read from
`decision-screen-f1-nosym-ext3-anchored.csv`, regime R4). The pooled
MCSE is 0.0020 over 12,000 trials and 0.0069 in a cell. The bootstrap
rows have a per-cell MCSE of 0.0097 to 0.0112 because of the warp-speed
method.

The failure of F1A replicates on independent trials, with 0.060 pooled
here against 0.057 in R3. F1A0 rejects at the rate of F1. The excess of
F1A0 in the illustration, 0.067 against 0.061, did not recur. We read it
as Monte Carlo error, which is consistent with the evidence and is not
proved.

**The prognostic-baseline cell.** Every bootstrap arm reached 0.067 to
0.077 in the `prog-BL` null cell, where F1 rejects 0.057. `docs/57`
Section 8.5 shows that this cell is, for every statistic, a
non-prognostic null cell with a 4.6% smaller baseline SD (derived). The
stored rates are consistent with a trial-resampling MCSE of about 0.010
(inspected). A fresh check used 200 trials per cell. It cannot exclude a
difference of about 0.03 between the cells. The caveat remains for
prognostic pathways that vary over visits. The null model reproduces
those only through $B^c_i$ and $B^c_i \eta_t$. In the six prognostic null
cells with a wrong half-life, the bootstrap arms rejected 0.037 to 0.073.

**Power.** The next table reads size-adjusted power from the stored
decision file. Each analysis rejects at the 5% quantile of its own $p$
values in the matching null cell.

| Cell (true $t_{1/2}$, $c_{bm}$) | F1, 0.5 week | F1, 0.2 week | F1A0 | F1AB | F1A0B |
|---|---|---|---|---|---|
| base curve (0.5, 0.30) | 0.438 | 0.428 | 0.424 | 0.478 | 0.464 |
| base curve (0.5, 0.375) | 0.606 | 0.584 | 0.592 | 0.530 | 0.532 |
| base curve (0.5, 0.45) | 0.740 | 0.728 | 0.728 | 0.746 | 0.732 |
| (0, 0.30) | 0.488 | 0.494 | 0.500 | 0.546 | 0.550 |
| (0, 0.45) | 0.830 | 0.834 | 0.828 | 0.860 | 0.868 |
| (1, 0.30) | 0.282 | 0.252 | 0.272 | 0.304 | 0.264 |
| (1, 0.45) | 0.564 | 0.516 | 0.568 | 0.570 | 0.584 |
| (2, 0.30) | 0.188 | 0.176 | 0.206 | 0.226 | 0.218 |
| (2, 0.45) | 0.352 | 0.348 | 0.428 | 0.456 | 0.500 |
| mean over 26 non-prognostic cells | 0.388 | 0.376 | 0.381 | 0.400 | 0.395 |

Table: Size-adjusted power in the extension, $N = 70$, 500 trials per
cell, MCSE at most 0.022 (inspected, read from
`decision-power-f1-nosym-ext3-anchored.csv`, regime R4)

The base-curve rows are in the file under the label `curve-C07`. The row
at 0.375 shows F1A0B at 0.532 against 0.606 for F1 at 0.5 week, a gap of
0.074 in the direction opposite to the gains in the other rows. The cell
is named in docs/57 Section 8.3 as the worst cell of F1AB, whose value of
0.530 shows the same drop. The F1A0B against F1 gap is not tabulated in
D6. The gap is about 2.4 SEs of an unpaired difference of 0.031
(reproduced 2026-12-12). We did not run a paired test on it.

The maximin shortfall over the 26 non-prognostic cells is 0.076 for
F1A0B, 0.078 for F1AB and 0.148 for F1 at 0.5 week (inspected). The
stored file also gives 0.152 for F1 at 0.2 week. The maximum over 26
noisy differences is biased upward. Differences below about 0.04 are not
resolved (argued, docs/57 Section 8.3). The McNemar comparison against
F1 at 0.5 week counted 12 significant cells for F1A0B, of which 9 favored
F1A0B and 3 favored F1.

Three readings follow. No rule gains much on average, because every
retained procedure has a mean between 0.375 and 0.401. The gains are where the fixed
value is far from the truth. As a nominal test F1A0 gains nothing, being
behind F1 in 5 significant cells and ahead in 2. The gain of F1A0B over
F1A0 comes from the critical value. The warp-speed estimate pools the
critical value within a cell. How much of the gain survives a per-trial
bootstrap with $M = 999$ is not known (docs/57 Section 8.3).

The policy half-life of 0.2 week gives a mean power of 0.376 against
0.388 for 0.5 week. The 0.5-week arm of R4 is a regime value that shows
what the policy choice costs. It is not a recommended result, as the
decision of docs/96 on the half-life policy excludes stored 0.5-week
runs from use as results. It is behind in 8 of the 9 cells in which the two
differ significantly. So the policy value is chosen for its
pharmacological meaning and not for power.

### 3.7 F1A0B power: the two results are not reconciled

Decision 2 of docs/96 fixes how we report this. We give each result by
cell with the replicate count and we state that the two sources are not
reconciled. We claim neither a general gain nor its absence.

`docs/57` Section 8 (regime R4) finds a gain at true half-life 2 weeks
and $c_{bm} = 0.45$. The size-adjusted power is 0.500 for F1A0B against
0.352 for F1 at 0.5 week. The unpaired difference has SE 0.0309 from the
two cell rates, so the ratio is 4.79, or 4.8 (reproduced 2026-12-12 from
the rates in Table 9). A check that sets both rates to 0.45 gives SE 0.0316
and a ratio of 4.7. The cell-rate value is the correct one.
`docs/64` (regime R6) finds a gain at true half-life 2 weeks and $c_{bm} = 0.25$. The rejection rate is
0.269 for F1A0B against 0.193 for F1 at 0.2 week. The ratio is 2.9
against the unpaired SE of 0.027 (reproduced).

Table 9 sets the cells side by side.

| Source, cell | $n$ | F1 | F1A0B | Difference |
|---|---|---|---|---|
| docs/57, $t_{1/2} = 2$, $c_{bm} = 0.45$, adjusted | 500 | 0.352 | 0.500 | +0.148 |
| docs/57, same cell, raw | 500 | 0.390 | 0.504 | +0.114 |
| docs/57, $t_{1/2} = 2$, $c_{bm} = 0.30$, adjusted | 500 | 0.188 | 0.218 | +0.030 |
| docs/57, $t_{1/2} = 0$, $c_{bm} = 0.30$, adjusted | 500 | 0.488 | 0.550 | +0.062 |
| docs/57, $t_{1/2} = 1$, $c_{bm} = 0.30$, adjusted | 500 | 0.282 | 0.264 | $-0.018$ |
| docs/57, base, $c_{bm} = 0.375$, adjusted | 500 | 0.606 | 0.532 | $-0.074$ |
| docs/57, base, $c_{bm} = 0.45$, adjusted | 500 | 0.740 | 0.732 | $-0.008$ |
| docs/64, $t_{1/2} = 2$, $c_{bm} = 0.25$, raw | 495 to 498 | 0.193 | 0.269 | +0.076 |
| docs/64, Hybrid, $t_{1/2} = 0.5$, $c_{bm} = 0.45$, raw | 497 | 0.950 | 0.944 | $-0.006$ |
| docs/64, Hybrid, $t_{1/2} = 0.5$, $c_{bm} = 0.25$, raw | 497 to 499 | 0.513 | 0.477 | $-0.036$ |
| docs/64, OL+BDC, $c_{bm} = 0.45$, raw | 494 to 497 | 0.849 | 0.844 | $-0.005$ |
| docs/64, Weibull $k = 2$, $c_{bm} = 0.25$, raw | 496 | 0.629 | 0.615 | $-0.014$ |
| docs/64, mean moderation, $c_{bm} = 0.25$, raw | 497 to 498 | 0.614 | 0.561 | $-0.053$ |

Table: Power of F1 and F1A0B by cell (docs/57 values read from
`decision-power-f1-nosym-ext3-anchored.csv`, F1 at 0.5 week, regime R4.
docs/64 values read from `summary.rds`, F1 at 0.2 week, regime R6). The
MCSE of each docs/57 value is 0.015 to 0.022. The MCSE of each docs/64
value is 0.010 near 0.95, 0.016 near 0.85, 0.022 near 0.6 and 0.020
near 0.27.

Seven facts bear on how far the two sources can be compared. We list them
without ranking them.

1. The metrics differ. `docs/57` reports size-adjusted power. `docs/64`
   reports the raw rejection rate.
2. The reference F1 differs. It is fixed at 0.5 week in `docs/57` and at
   0.2 week in `docs/64`.
3. The drivers differ. `docs/57` uses the stress-test driver
   `11-strawman-stress-test.R`. `docs/64` uses `simulation-core.R` of
   paper 02. `docs/64` notes that the two implementations follow the same
   conventions and have not been cross-validated on shared trials.
4. Allocation differs between regimes R4 and R6 (Section 1.3).
5. The F1A0B decision rule differs in what is stored. In `docs/64` the
   rule is the function `ws_size()` at line 1467 of `simulation-core.R`.
   It rejects when $p^* = (1 + \#\{s \ge a\})/(n + 1)$ is below 0.05, where
   $a$ is the observed F1A0 statistic and $s$ are the stored resampled
   statistics. The file `all.rds` holds these inputs. The referee review
   of this document applied the rule and reproduced the stored rejection
   rates exactly (0.4769, 0.2687, 0.9437 and 0.5614 in four cells,
   inspected). Our earlier reconstruction gave 0.506 against 0.477 at
   the Hybrid cell with $c_{bm} = 0.25$. It used a plain 95% quantile of
   the pooled resampled statistics, which is a different rule from
   `ws_size()`. We did not use that value.
6. The grid differs. `docs/57` used the driver grid $\{0, 0.25, 0.5, 1,
   2\}$ and `docs/64` used the policy grid $\{0, 0.2, 0.5, 1, 2\}$.

7. Absolute power differs in cells that share a nominal setting. F1 at
   0.5 week in the base curve at $c_{bm} = 0.45$ rejects 0.710. F1 at 0.2
   week rejects 0.738 in the 0.2-week rerun (Section 3.9). The cells have
   500 trials, so each has an MCSE of 0.020. F1 at 0.2 week in the paper
   02 driver rejects 0.950 in the Hybrid cell at $c_{bm} = 0.45$ with
   497 trials and an MCSE of 0.010. We infer that these are the same
   nominal cell and did not verify it. A difference of 0.21 to 0.24 is larger than any difference between analyses in
   either source. We do not know whether the $c_{bm}$ scale or another
   input differs.

We take the following as supported by both sources. A gain of F1A0B over
F1 appears in cells where the fixed half-life is far from the truth, and
the cell with true half-life 2 weeks shows it in both. We take the
following as not reconciled. At true half-life 0 the stress-test driver
shows a gain of 0.062 at $c_{bm} = 0.30$ and the other driver was not
run there. At the base half-life the stress-test driver shows a gain of
0.026 in one cell and a loss of 0.074 in another. The paper 02 driver
shows losses of 0.036 and 0.053 in two cells, and its gap of 0.036 is
1.1 SE of an unpaired difference (reproduced). We cannot tell from the
sources whether these differences reflect the drivers or the noise.

**Null behavior.** Consider the half-life misspecification null cell of
`docs/64`, with true half-life 2 weeks and $c_{bm} = 0$. The rates are
0.042 for F1, 0.058 for F1A, 0.054 for F1A0 and 0.060 for F1A0B. The
cell has $n$ of 497 to 499 and MCSE near 0.010. This is the only cell of `docs/64` where F1A0B is
not the lowest-rejecting of the four methods. At $N = 30$ F1A rejects
0.058 and F1A0 rejects 0.052. F1A0B rejects 0.044, matching F1 at 0.044.
No single deviation exceeds 1.1 MCSE. At the prognostic-baseline null
`docs/64` finds F1 at 0.042 and F1A0B at 0.028 with $n = 496$ to 497.
`docs/57` finds F1 at 0.057 and F1A0B at 0.071 with $n = 1{,}000$ and a
warp-speed MCSE of about 0.010. The sources differ here as well, and the
cell does not show a consistent direction.

### 3.8 The G-family and the F-family (docs/62)

`docs/62` catalogs two lines of work. Paper 02 compares nine
specifications `G1` to `G9` on the simple model `Sx ~ bm + t + X + bm:X`.
The F-family uses the richer model with the expectancy terms. `G3` and
`G8` use the same exposure-weighted regressor as F1 and add no expectancy
term. `G4` and `G9` choose the half-life by AIC with the interaction in
the model. That is the F1A pattern. `G9` is `G4` with CR2.

The catalog reports these results for the G-family at paper 02's
reference cell (quoted from `docs/62`, not rechecked).

- `G1` and `G2` are indistinguishable. The largest gap is 0.003 to 0.004
  across every cell.
- `G1` reaches 0.760 against 0.836 to 0.850 for `G3` to `G5` at true
  half-life 1 week. Under the crossover design `G1` is best with 0.834
  and `G3` and `G4` fall to 0.48 to 0.55.
- `G9` has the highest power in the manuscript, 0.870 at the reference
  cell, and is the least validated. Its Type I error claim rests on one
  cell, 0.052.
- `G4` rejected 0.038 at one cell with $n = 2{,}000$. The pooled check of
  F1A over 11 null cells in `docs/62` found 0.067 to 0.074. Whether the
  single cell represents the grid is open.

The catalog states the main gap. No `G` specification has been tested
with an expectancy term or a prognostic biomarker, and no document
compares `G4` or `G9` with F1 or F1A0B on one grid. `docs/64` closes the
F1 side only. The identification problem of the crossover design for F1
is worth recording. The preset CO of paper 02's driver has constant
expectancy, so `De` and `bm:De` are collinear with the intercept and `bm`.
Every F-family fit returned `NA` on it (inspected, docs/64). The
design-robustness arm used OL+BDC instead.

### 3.9 The rerun at 0.2 week (regime R7)

The untracked directory `strawman-stress-th02/` holds the stress test of
`docs/47` rerun with the fixed analysis half-life at 0.2 week. It has 14
analyses of the `docs/47` set, anchored carryover, 11 non-prognostic null
cells of 1,000 trials and the alternative cells of 500 trials. The F1A
grid is 0, 0.25, 0.5, 1 and 2 weeks, which is the driver grid and not
the policy grid. It contains none of the F1A0B arms and no cell with true
half-life 2 weeks. It cannot test the power question of Section 3.7.

It bears on two questions of `docs/57`. The first is whether the 0.2-week
policy changes the size of F1. The second is whether F1A stays liberal
under anchored carryover.

| Analysis | Pooled null, fixed arms at 0.2 week (R7) | Pooled null, same trials, fixed arms at 0.5 week (regime value, stored) | Mean size-adjusted power (R7) |
|---|---|---|---|
| F1, fixed | 0.0495 | 0.0514 | 0.349 |
| F1A | 0.0592 | 0.0592 | 0.335 |
| stress-test analysis S (no expectancy term, not M-S) | 0.0494 | 0.0516 | 0.399 |

Table: Pooled null rates over 11,000 trials (MCSE 0.0021) and mean
size-adjusted power over 22 non-prognostic alternative cells of 500
trials (inspected, read from `decision-screen-ds-nosym-all14-anchored.csv`
and `decision-power-ds-nosym-all14-anchored.csv` in the two directories)

F1 at 0.2 week held size, with a worst cell of 0.062. F1A stayed liberal
at 0.0592, with a worst cell of 0.078. The mean power of F1 at 0.2 week
was 0.349 against 0.350 for the comparison run. The maximin shortfall was
0.222 against 0.240. Both values agree with the finding of `docs/57` that
0.2 week gives no power gain over 0.5 week.

We add a note on the two columns. The driver `11-strawman-stress-test.R`
fits S, F1, F2, C1, C2, A, ES, EA, G1 and G2 at the fixed value `TH_A`.
The default is 0.2 week, and the stored jobs 15, 21, 22 and 37 used 0.5
week (inspected, driver lines 59 to 63 as reported by the referee). Every
arm whose pooled rate differs between the two directories is a fixed arm.
F1A, DS, DA and R choose the half-life from the data or do not use it,
and their pooled rates are identical to seven digits. The two runs
therefore use the same trials and differ in the fixed half-life. The
difference of S (0.0494 against 0.0516) is the effect of 0.2 against 0.5
week. We do not test it. The comparison column is a stored 0.5-week
value. Under the docs/96 decision on the half-life policy we use it only
as a regime value for this contrast and not as a result. We use R7 to
say that the policy value passes the screen and that F1A fails it
again.

### 3.10 Recommendation for the interaction

The decisions of docs/96 Section 7 fix the status. F1 at a fixed
half-life of 0.2 week is the recommended analysis. F1A0B is provisional.
We state the plan in five points.

1. Use F1 with $t_{1/2}^a = 0.2$ week for the primary test. It held size
   at 0.050 pooled over 12,000 trials in R4 and at 0.0495 over 11,000
   trials in R7. It is the validated fallback when no bootstrap is
   feasible.
2. Treat F1A0B as the data-driven candidate. It held size at 0.050 pooled
   in R4 and has the best maximin value among the specified
   procedures. Its power gain is reported in Section 3.7 and is not
   reconciled. Its warp-speed estimate needs a check at $M = 999$ in the
   base null cell, in the cell at true half-life 2 weeks with $c_{bm} =
   0.45$ and in its null twin. The check costs about 17 worker-minutes
   per trial.
3. Do not use F1A with its nominal reference. It rejected 0.060 pooled in
   R4 and 0.0592 in R7.
4. Do not use the maximum statistic with a multivariate normal reference,
   which rejected 0.072. Do not use naive permutation of the biomarker.
5. Report these items in every trial. Give the null-model ML estimate
   $\hat h_0$. Give the profile over a fine grid, with the deviance at 0,
   0.5, 1 and 2 weeks. Give the profile interval and state that its
   coverage is unknown. Give the half-life actually used and F1 over the
   grid as a sensitivity analysis. State that a Hybrid trial separates a
   short half-life from one of a week or more. It does not separate
   values inside 0 to 0.5 week.

## 4. Part B: the main effect

### 4.1 Setting

Paper 04 tests the drug main effect $\beta_D$ in the Hybrid design and in
two comparators, OL+BDC and CO. All numbers below come from the refined
process with $c_{bm} = 0$, $\rho = 0.7$, anchored carryover and equal
expected path shares, unless a table says otherwise (regime RM). Nothing
in Part B is a stress test.

For participant $i$ on path $p$ the outcome is
$$
Y_{i0} = \mathrm{BL}_i, \qquad
Y_{it} = \mathrm{BL}_i - (TV_{it} + PB_{it} + BR_{it}) - v_i \Psi_{pt},
\quad t \ge 1,
$$
with $\mathbb E(BR_{it}) = f_m m_{BR} \Psi_{pt}$. Here $\Psi_{pt}$ is the
unit drug-response profile, which is the $BR$ mean divided by its ceiling
$m_{BR} = 10.986$ points, with anchored carryover included. The drug
effect multiplier is $f_m$. The participant deviation $v_i$ has variance
$\tau^2$ and carries heterogeneity of the drug effect. Then
$\beta_D^{\text{full}} = -f_m m_{BR}$.

Three models are fitted by GLS with a random intercept and CAR(1)
residuals, with CR2 inference and the baseline as a response row. M-S has
linear time and $D_{bc}(h)$. M-F1 adds the expectancy term $\eta_t$.
M-VF has visit indicators and $D_{bc}(h)$. The analysis grid is
$\mathcal T = \{0, 0.2, 0.5, 1, 2\}$ weeks.

The sign convention of NOTATION.md applies. The components are
reductions in symptom severity. A negative $\beta_D$ means the drug helps.
A positive bias is a bias toward no effect.

**Two nulls.** The sharp null has $f_m = 0$ and $\tau = 0$. No participant
has a drug effect, and the outcome vectors are exchangeable across path
labels. The weak null has $f_m = 0$ and $\tau > 0$. Individual effects
average to zero, the means are common to all paths and the covariances
differ by path. A CR2 test remains asymptotically valid under the weak
null, because it is computed from participant residuals.

### 4.2 Estimands

The protocol of paper 04 defines three candidates. They are the full
effect $\beta_D^{\text{full}}$, the exposure contrast $\beta_D^{\text{exp}}$
and the blinded contrast $\beta_D^{\text{bl}}$. The exposure contrast is
$\beta_D^{\text{full}}$ times the mean over paths of the on-drug minus
off-drug profile. The blinded contrast uses blinded visits only.

| Design | $t_{1/2}$ (weeks) | $\beta_D^{\text{exp}}$, anchored | $\beta_D^{\text{exp}}$, compounding | $\beta_D^{\text{bl}}$, anchored |
|---|---|---|---|---|
| Hybrid | 0 | $-7.22$ | $-7.22$ | $-7.56$ |
| Hybrid | 0.2 | $-7.13$ | $-7.13$ | $-7.47$ |
| Hybrid | 0.5 | $-6.29$ | $-6.44$ | $-6.63$ |
| Hybrid | 1 | $-4.82$ | $-5.34$ | $-5.16$ |
| Hybrid | 2 | $-2.95$ | $-3.77$ | $-3.29$ |
| OL+BDC | 0.2 | $-9.20$ | $-9.20$ | $-10.80$ |
| OL+BDC | 1 | $-5.70$ | $-6.47$ | $-7.30$ |
| CO | 0.2 | $-6.70$ | $-6.70$ | $-6.70$ |
| CO | 1 | $-6.43$ | $-6.47$ | $-6.43$ |

Table: Estimands at the published ceiling $f_m = 1$ (points), equal path
weights. Every value scales with $f_m$ (inspected, read from
`58-cf-estimands.csv`, closed form, regime RM)

In the pharmacological range the estimands barely move. They go from
$-7.22$ to $-7.13$ in the Hybrid design between half-lives 0 and 0.2.
At one week or more, the carryover is still present at the off-drug visits and the exposure
contrast shrinks by a third or more. This is a property of the estimand
and not a bias.

### 4.3 What the coefficient of $D_{bc}(h)$ estimates

**Proposition 1 (decomposition, derived).** Let $\boldsymbol\omega_p(h)$
be the row of the GLS projection that gives the drug coefficient on path
$p$. Then
$$
\operatorname{plim}\hat\beta_D(h)
= \underbrace{\sum_p \varpi_p \boldsymbol\omega_p(h)'\boldsymbol\mu^0}_{b_0(h)}
+ \beta_D^{\text{full}}\,
\underbrace{\sum_p \varpi_p \boldsymbol\omega_p(h)'\boldsymbol\Psi_p}
_{\bar\Psi_\omega(h;\,t_{1/2})},
$$
where $\boldsymbol\mu^0$ is the non-drug mean and $\varpi_p$ is the
expected share of path $p$. Section 6.3 states the proposition in full.
The compendium has the working-independence case (eq:bp-fwl).

Three consequences follow. The coefficient is a weighted average of the
drug profile on the scale of $D_{bc}(h)$. Under Gompertz onset the
on-drug profile varies from 0.39 to 0.93 across the Hybrid visits, so
the weighted average is never exactly 1. The scale changes with $h$,
because a larger $h$ codes the off-drug visits as partly exposed. A
comparable quantity is needed. It is the model-implied exposure contrast
$$
\hat\beta_D^{\text{exp}}(h) = \hat\beta_D(h)\,\bar d(h), \qquad
\bar d(h) = 1 - \tfrac1P\textstyle\sum_p \bar x_p^{\,\text{off}}(h),
$$
where $\bar d(h)$ is 1 at $h = 0$, 0.991 at 0.2, 0.906 at 0.5, 0.755 at 1
and 0.551 at 2 weeks in the Hybrid design (inspected). Any comparison or
average across $h$ must use this scale.

**Proposition 2 (variance, derived).** The variance of $\hat\beta_D(h)$
is the sandwich with the mean misfit included. The working covariance
converges to the random-intercept CAR(1) member nearest the truth in
Kullback-Leibler distance. In the Hybrid design under the null the limit
has $\rho_a = 0.646$ per week for M-F1 (inspected).

### 4.4 A fixed half-life does not by itself guarantee size

**Proposition 3 (null limit, derived).** Suppose the non-drug mean lies in the span of the non-drug columns.
Suppose also that those columns are the same on every path. Then $b_0(h) = 0$ for every $h$ and every working covariance.
Visit effects satisfy the condition in every design. Linear time, with
or without $\eta_t$, does not, because the non-drug mean is a sigmoid
natural course plus an expectancy curve that halves at week 9.

This corrects an expectation carried over from the interaction. For the
interaction the null limit is zero for any fixed $h$ because the biomarker
block separates. For the main effect the protection comes only from the
time adjustment or from the symmetry of the design.

| Design | Analysis | $b_0$, $h = 0$ | $b_0$, $h = 0.2$ | $b_0$, $h = 2$ | SE, $h = 0.2$ | Size, $h = 0.2$ |
|---|---|---|---|---|---|---|
| Hybrid | M-S | $-0.58$ | $-0.61$ | $-1.63$ | 1.14 | 0.083 |
| Hybrid | M-F1 | $+0.32$ | $+0.33$ | $+0.13$ | 1.22 | 0.058 |
| Hybrid | M-VF | 0 | 0 | 0 | 1.66 | 0.050 |
| OL+BDC | M-S | $-2.16$ | $-2.23$ | $-3.92$ | 1.18 | 0.473 |
| OL+BDC | M-F1 | $-0.22$ | $-0.22$ | $+0.60$ | 1.42 | 0.053 |
| OL+BDC | M-VF | 0 | 0 | 0 | 2.35 | 0.050 |
| CO | M-S | $-0.26$ | $-0.26$ | $-0.43$ | 1.48 | 0.053 |
| CO | M-F1 | 0 | 0 | $-0.15$ | 1.59 | 0.050 |
| CO | M-VF | 0 | 0 | 0 | 1.59 | 0.050 |

Table: Null bias $b_0(h)$ (points), standard error and normal-approximation
size at $N = 70$, with the random-intercept CAR(1) working covariance at its
limit and true $t_{1/2} = 0.2$ week (inspected, read from `58-cf-null.csv`,
closed form, regime RM)

Four readings follow. M-F1 is nearly right-sized in the Hybrid design. Its
bias of $+0.33$ point is about a quarter of its SE of 1.22. The bias is
fixed, and the SE falls as $N^{-1/2}$, so the size grows with $N$. We
reproduced 0.054 at $N = 35$, 0.058 at 70, 0.068 at 150 and 0.086 at 300
from the normal approximation $\Phi(-1.96 - b_0/\mathrm{SE}) + \Phi(-1.96
+ b_0/\mathrm{SE})$ (reproduced 2026-12-12). The protocol's size screen
would pass M-F1 at $N \le 150$ and fail it at large $N$.

M-S is not usable in OL+BDC, where its size is 0.473, and it is liberal
in the Hybrid design at 0.083. M-VF and CO are protected exactly. The null
bias of M-F1 depends on $h$, so a data-chosen $h$ selects among biased
statistics.

The bias of M-F1 is a sum of four parts that nearly cancel. By row group
they are $-0.52$ for baseline, $+0.61$ for open-label on-drug rows,
$-1.21$ for blinded on-drug rows and $+1.44$ for blinded off-drug rows
(inspected, `58-cf-rowgroups.csv`). Its size is therefore sensitive to the
shape of the natural course and the placebo curve. A real trial does not
know that shape (argued).

### 4.5 Bias and power when $h$ departs from $t_{1/2}$

The next table gives the limit, the exposure contrast and the power of
M-F1 and M-VF in the Hybrid design at $f_m = 0.4$ ($m_{BR} = 4.39$
points).

| True $t_{1/2}$ | $h$ | M-F1 contrast limit | $\beta_D^{\text{exp}}$ | M-F1 SE | M-F1 power | M-VF power |
|---|---|---|---|---|---|---|
| 0 | 0 | $-2.81$ | $-2.89$ | 1.20 | 0.651 | 0.428 |
| 0.2 | 0.2 | $-2.76$ | $-2.85$ | 1.22 | 0.627 | 0.400 |
| 0.2 | 1 | $-2.44$ | $-2.85$ | 1.60 | 0.526 | 0.250 |
| 0.2 | 2 | $-2.00$ | $-2.85$ | 1.96 | 0.455 | 0.192 |
| 0.5 | 0.5 | $-2.35$ | $-2.52$ | 1.37 | 0.473 | 0.251 |
| 1 | 0 | $-1.59$ | $-1.93$ | 1.20 | 0.263 | 0.171 |
| 1 | 1 | $-1.85$ | $-1.93$ | 1.59 | 0.336 | 0.158 |
| 1 | 2 | $-1.71$ | $-1.93$ | 1.96 | 0.353 | 0.142 |
| 2 | 2 | $-1.33$ | $-1.18$ | 1.96 | 0.234 | 0.101 |

Table: Hybrid design, $f_m = 0.4$, $N = 70$. Limit of the model-implied
exposure contrast, standard error and normal-approximation power
(inspected, read from `58-cf-alt.csv`, closed form, regime RM)

In the pharmacological range the half-life hardly matters. At true
$t_{1/2} = 0.2$ every $h \le 0.5$ gives M-F1 power between 0.590 and
0.630. A wrong $h = 1$ lowers it by 0.10 and $h = 2$ by 0.17, because a
long $h$ codes the off-drug visits as exposed and raises the SE from 1.22
to 1.96. Under long carryover the best $h$ is longer than the truth. At
true $t_{1/2} = 1$ the power is 0.263 at $h = 0$, 0.336 at $h = 1$ and
0.353 at $h = 2$. Power peaks near the working value that best fits the
misspecified mean.

M-VF is unbiased under the null and has a larger SE, 1.66 against 1.22.
Its power is 0.40 against 0.63 at $h = 0.2$. It targets the randomized
contrast. In OL+BDC the M-F1 contrast overstates $\beta_D^{\text{exp}}$
by 21% at $t_{1/2} = h = 0.2$, which is $-4.40$ against $-3.68$. The four
open-label visits carry the rising Gompertz response at full expectancy,
and linear time with $\eta_t$ cannot separate the two.

### 4.6 Expectancy and the identification of the drug effect

The open-label visits are all on drug at $\eta_t = 1$, and the blinded
visits have $\eta_t = 0.5$. The correlation of $\eta_t$ with $D_{it}$ over
the nine rows is 0.588. This reproduces the compendium value. M-F1's
weights are orthogonal to the intercept, linear time and $\eta_t$.
Adding $\eta_t$ moves the weight to the blinded rows, from 75% under M-S
to 87% under M-F1. M-VF puts 99% there. The open-label rows enter M-F1
with net negative weight and reduce the drug signal by 1.03 points per
unit of ceiling (inspected, `58-cf-rowgroups.csv`).

With visit effects only, the between-path differences identify
$\beta_D$. A positive $h$ lets M-VF borrow weeks 11 and 12, at the cost
of assuming the shape of the carryover there (argued).

### 4.7 Anchored against compounding carryover

The form of the carryover matters more for the main effect than for the
interaction. For the main effect the off-drug means are part of the
signal. The compounding recursion of the published process lowers the
off-drug drug response from the second off-drug visit of each run, and
that raises the on-minus-off contrast directly. For the interaction the
closed-form power changed by at most 0.002 (quoted, paper 01
Appendix B.3).

| Design | $t_{1/2}$ | $\beta_D^{\text{exp}}$, anchored | compounding | M-F1 power, anchored | compounding |
|---|---|---|---|---|---|
| Hybrid | 0.2 | $-2.85$ | $-2.85$ | 0.627 | 0.627 |
| Hybrid | 0.5 | $-2.52$ | $-2.58$ | 0.473 | 0.487 |
| Hybrid | 1 | $-1.93$ | $-2.14$ | 0.336 | 0.383 |
| Hybrid | 2 | $-1.18$ | $-1.51$ | 0.234 | 0.302 |
| OL+BDC | 1 | $-2.28$ | $-2.59$ | 0.490 | 0.558 |
| OL+BDC | 2 | $-1.28$ | $-1.71$ | 0.180 | 0.258 |
| CO | 1 | $-2.57$ | $-2.59$ | 0.329 | 0.332 |

Table: Anchored against compounding carryover at $f_m = 0.4$, $N = 70$,
$h = t_{1/2}$ (inspected, read from `58-cf-anchored-recursive.csv`, closed
form, regime RM)

At a true half-life of 1 week the compounding form inflates
$\beta_D^{\text{exp}}$ by 11% in the Hybrid design and 14% in OL+BDC. It
raises the power of M-F1 by 0.047 and 0.068. At 2 weeks the inflation is
28% and 34%. Any main-effect result from the stored stress test, which
used the compounding form, should not be carried into paper 04 at
$t_{1/2} \ge 1$ week (argued).

### 4.8 Closed-form power

**Proposition 4 (power, derived).** For a linear analysis with weights
$\boldsymbol\omega_p(h)$ the statistic is approximately normal with
noncentrality
$$
\Lambda(h) = \sqrt N\,
\frac{b_0(h) + \beta_D^{\text{full}}\,\bar\Psi_\omega(h; t_{1/2})}
{\big[\sum_p\varpi_p\boldsymbol\omega_p'(\Sigma + \mathbf r_p\mathbf r_p')
\boldsymbol\omega_p + \tau^2\sum_p\varpi_p(\boldsymbol\omega_p'
\boldsymbol\Psi_p)^2\big]^{1/2}},
$$
and power $\Phi(\Lambda - z_{0.975}) + \Phi(-\Lambda - z_{0.975})$. Here
$\mathbf r_p$ is the mean misfit on path $p$. This is the main-effect
analog of the E9 development in D4.

The normal reference is adequate. Every participant contributes an
exposure contrast. CR2 Satterthwaite degrees of freedom for the drug
coefficient were therefore 64 to 69 at $N = 70$ in the example trial.
For the interaction they were 21 to 30.

| Design | Analysis | $\rho$ | $N = 35$ | $N = 70$ | $N = 150$ | $\tau = 5.49$, $N = 70$ |
|---|---|---|---|---|---|---|
| Hybrid | M-F1 | 0.5 | 0.248 | 0.439 | 0.753 | 0.408 |
| Hybrid | M-F1 | 0.7 | 0.365 | 0.627 | 0.917 | 0.568 |
| Hybrid | M-F1 | 0.8 | 0.507 | 0.798 | 0.983 | 0.717 |
| Hybrid | M-VF | 0.7 | 0.226 | 0.400 | 0.704 | 0.379 |
| OL+BDC | M-F1 | 0.7 | 0.602 | 0.881 | 0.996 | 0.817 |
| OL+BDC | M-VF | 0.7 | 0.261 | 0.462 | 0.779 | 0.435 |
| CO | M-F1 | 0.7 | 0.204 | 0.358 | 0.646 | 0.340 |
| CO | M-VF | 0.7 | 0.205 | 0.360 | 0.650 | 0.342 |

Table: Normal-approximation power at $f_m = 0.4$, $h = t_{1/2} = 0.2$,
$\tau = 0$ unless stated (inspected, read from `58-cf-power-grid.csv`,
closed form, regime RM)

Power rises with $\rho$ in the N-of-1 designs. Heterogeneity lowers
Hybrid M-F1 power from 0.627 to 0.568 at $\tau = 5.49$. The high power of
M-F1 in OL+BDC is partly its bias away from zero (Section 4.5).

### 4.9 Choosing the half-life from the data

**The half-life is not identified under the null.** When $\beta_D = 0$ the
model does not depend on $h$, because $h$ enters only through the column
whose coefficient is zero. The half-life is a nuisance parameter present
only under the alternative. This is the problem of Davies (1977, 1987),
Andrews and Ploberger (1994) and Hansen (1996).

**Proposition 5 (AIC with the tested term, derived).** Let $\ell_0$ be
the maximized ML log-likelihood without any drug term. It does not depend
on $h$. Then
$$
\ell_1(h) = \ell_0 + \tfrac12 \mathrm{LR}(h), \qquad
\hat h_{\text{AIC}} = \arg\max_{h \in \mathcal T} \mathrm{LR}(h).
$$
With the working covariance held fixed, $\mathrm{LR}(h)$ is exactly the
square of the model-based Wald statistic. M-F1A therefore selects the $h$
with the largest model-based $\lvert t\rvert$ and refers the CR2 $t$ at
that $h$ to a single-test critical value. This is the flat-$\ell_0$ limit
of Part A, holding exactly. The remedy of Part A has no analog. Removing
$D_{bc}$ removes every trace of $h$.

A data-chosen half-life for the main effect can be valid in three ways.
The test can be calibrated for the choice. The half-life can be chosen on
data the test does not use. Or the choice can avoid the outcome, as in a
fixed pharmacological value.

**The maximum statistic.** With the working covariance at its limit, the
$T(h)$ are asymptotically jointly normal. Their correlation is estimated
from participant influence contributions. The critical value
$c_{\max}$ is the 95% point of the maximum of a multivariate normal with
that correlation.

| Design | Analysis | cor$\{T(0), T(2)\}$ | $c_{\max}$ | Size of M-F1A-type selection at 1.96 | Size at $c_{\max}$ with null bias | Size at fixed $h = 0.2$ |
|---|---|---|---|---|---|---|
| Hybrid | M-F1 | 0.827 | 2.16 | 0.088 | 0.056 | 0.058 |
| Hybrid | M-VF | 0.848 | 2.14 | 0.077 | 0.051 | 0.050 |
| Hybrid | M-S | 0.867 | 2.14 | 0.185 | 0.138 | 0.083 |
| OL+BDC | M-F1 | 0.783 | 2.19 | 0.095 | 0.057 | 0.053 |
| OL+BDC | M-VF | 0.811 | 2.17 | 0.081 | 0.050 | 0.050 |
| CO | M-F1 | 0.976 | 2.04 | 0.061 | 0.051 | 0.050 |
| CO | M-VF | 0.991 | 2.01 | 0.056 | 0.050 | 0.050 |

Table: Joint null distribution of $T(h)$ over $\mathcal T$ at $N = 70$ and
$t_{1/2} = 0.2$ (inspected, read from `58-tg-maxt-summary.csv`, closed
form, regime RM). The multivariate normal integrals are quasi-Monte Carlo
with an error of about 0.005 in $c_{\max}$.

The five statistics are highly correlated, so the maximum raises the
critical value only a little.
$c_{\max}$ is 2.14 to 2.19 rather than the Bonferroni 2.58. AIC selection
with a one-test critical value is liberal. The size is 0.088 for M-F1 and
0.077 for M-VF in the Hybrid design. Without the null bias the figure for M-F1
would be 0.080, so the selection is most of the excess. Calibration
repairs the selection and not the bias. Calibrated M-F1 has size 0.056,
the same as M-F1 at a fixed $h$. Davies' bound for a continuous range
puts the critical value at 2.168 for M-F1 and 2.151 for M-VF over $[0, 2]$
weeks. The multivariate normal gives 2.165 and 2.150 (inspected, `58-tg-davies.csv`).

**Averaging.** The coefficients of $D_{bc}(h)$ at different $h$ are on
different scales. Averaging must use the exposure contrast
$\hat\beta_D^{\text{exp}}(h)$. The AIC weights equal $\exp\{\mathrm{LR}(h)/2\}$
and see the tested term entirely. Averaging is a smoothed maximum referred
to a single-$t$ reference. It is a way to report $\beta_D^{\text{exp}}$
across half-lives and is not a test with known size.

**Bootstrap.** The null model has no half-life, so the parametric
bootstrap is simpler than in Part A. It calibrates the selection exactly
under the fitted null model. It does not remove a null bias that the null
model reproduces. The bootstrap data have the null model's linear-time and
$\eta_t$ mean, which M-F1 fits exactly. The bootstrap null limit of M-F1
is then 0 while its real null limit is $+0.33$. The bootstrap of M-VF is
not affected.

**Joint estimation.** The information about $h$ is proportional to
$\beta_D^2$ and is zero at $\beta_D = 0$. Below about $h = 0.15$ week
every $h$ gives the same regressor, because the smallest $t_{sd}$ is one
week. The parameter $r_1 = 2^{-1/h}$ removes this singularity. In $r_1$ the
likelihood-ratio statistic for $r_1 = 0$ is asymptotically a 50:50
mixture of $\chi^2_0$ and $\chi^2_1$ (Self and Liang 1987). A one-sided
profile interval then uses the deviance cut 2.71. This is derived
conditional on $\beta_D$ being away from zero.

| True $t_{1/2}$ | $f_m$ | $h^*$ | dev. at 0 | 0.2 | 0.5 | 1 | 2 | $\infty$ |
|---|---|---|---|---|---|---|---|---|
| 0.2 | 0.4 | 0 | 0 | 0.03 | 0.40 | 1.03 | 1.69 | 4.25 |
| 0.2 | 1 | 0 | 0 | 0.24 | 3.19 | 8.52 | 14.01 | 31.47 |
| 0.5 | 0.4 | 0.5 | 0.10 | 0.07 | 0 | 0.12 | 0.41 | 2.63 |
| 1 | 0.4 | 2.4 | 0.71 | 0.67 | 0.40 | 0.13 | 0.01 | 1.46 |
| 1 | 1 | 1.2 | 2.69 | 2.42 | 0.90 | 0.03 | 0.31 | 11.14 |
| 2 | 1 | 6 | 5.15 | 4.98 | 3.70 | 2.11 | 0.78 | 4.93 |

Table: Expected ML deviance of M-F1 against the analysis half-life, Hybrid
design, $N = 70$, and the best-fitting half-life $h^*$ (inspected, first-order
approximation, `58-cf-profile-deviance.csv`)

At $f_m = 0.4$ a trial of 70 says almost nothing about $h$. No finite $h$
is more than 2 deviance units from the best when the truth is short, so
every profile interval would cover 0 to 2 weeks. At the published ceiling
a truth of 0.2 week excludes $h \ge 1$ with deviance 8.5. The best-fitting
$h$ depends on the effect size. For a true one-week half-life $h^* = 2.4$
at $f_m = 0.4$ and 1.2 at $f_m = 1$. A data-chosen $h$ must be reported as
a working value.

### 4.10 Randomization tests

**Exactness under the sharp null (derived).** Let $\mathcal S(\mathbf Y,
\mathbf L)$ be any function of the outcome vectors and the path labels,
including a whole select-then-test procedure. Under the sharp null the
outcome vectors are exchangeable across labels. The randomization
$p$ value is then super-uniform for any number of relabelings. Nothing
about the working covariance, the time adjustment, the half-life or the
carryover form enters the argument.

**The reference set.** It must be the design's own randomization.
With fixed path counts the reference set is the permutations of the
labels. With the allocation of `docs/58`, in which each participant is
assigned to a path at random, one may redraw labels by the same rule or
permute the observed labels. The second is exact conditionally on the
counts, which are ancillary under the sharp null. Section 1.3 records that
`CLAUDE.md` and `docs/58` differ on whether the refined process
randomizes allocation. If allocation is not randomized in a real trial,
the randomization test has no design-based justification.

**A cheap exact version.** Fit the null model $Y \sim t + \eta_t$ once.
Its design is the same on every path, so its covariance does not depend
on the labels. The statistic is then a fixed function of $(\mathbf Y,
\mathbf L)$. The function `perm_stats` of `58-common.R` computes 999
relabelings of ten statistics in about 2 seconds, against about 1 second
per relabeling for a refit (inspected).

**Proposition 6 (what a randomization test uses, derived).** A linear
statistic with label-invariant weights splits as $\hat C + \hat K$. Under
permutation with fixed counts $\hat K$ does not change. The test is a test
of $\hat C$, whose mean depends only on between-path differences of the
drug profile.

| Design | Analysis | Model-based power | Randomization power |
|---|---|---|---|
| Hybrid | M-F1 | 0.627 | 0.392 |
| Hybrid | M-VF | 0.400 | 0.391 |
| Hybrid | M-S | | 0.393 |
| OL+BDC | M-F1 | 0.88 | 0.44 |
| CO | M-F1 | 0.36 | 0.35 |

Table: Closed-form power of the model-based and randomization tests at
$f_m = 0.4$, $h = 0.2$, $N = 70$ (inspected, `58-cf-randomization-power.csv`,
regime RM). The 45% share of the M-F1 limit that lies in $\hat K$ at
$f_m = 0.4$ is removed by randomization, including the null bias $b_0$.

The randomization power is that of the randomized contrast, whatever
statistic is permuted. The extra power of M-F1 is exactly the information
whose validity depends on modeling the natural course and the expectancy
curve. In the Monte Carlo check the M-F1 randomization test had power
0.507, above the predicted 0.392. The statistic $\lvert\hat C + \hat K
\rvert$ behaves as a one-sided test of $\hat C$ in the direction of
$\hat K$, which is chosen by a label-invariant quantity (derived,
docs/58 Section 11.3). This is legitimate and is the one way within-path
information enters an exact test.

**Proposition 7 (weak null, derived).** With heterogeneity, the
permutation distribution of $\hat C$ has the variance of the path mixture,
while its sampling variance uses $\Sigma_p$ on path $p$. The unstudentized
test is liberal when the heaviest-weighted paths have the largest
exposure. With two equally allocated paths the two sums are equal and the
test is exact. In the Hybrid design the variance ratio is 1.007 at
$\tau = 2.75$ and 1.027 at $\tau = 5.49$, which raises the size to 0.051
and 0.053. In OL+BDC and CO the ratio is 1 (verified,
`58-tg-weak-null-permutation.csv`).

A studentized statistic is asymptotically valid under the weak null when
the studentizing variance is consistent (Janssen 1997, Chung and Romano
2013, Wu and Ding 2021). We note two cautions. The studentized M-F1
statistic is not pivotal unless $b_0 = 0$, because $\hat K$ is fixed.
M-VF has $\hat K = 0$ and is the natural statistic. A rejection under the
sharp null says that someone responded, which is weaker than a conclusion
about the mean (argued).

Because exactness holds for any function of $(\mathbf Y, \mathbf L)$, the
AIC choice and the maximum over $\mathcal T$ can be run inside every
relabeling. The randomization $p$ value of the M-F1A procedure is then
exact under the sharp null.

### 4.11 One trial and a Monte Carlo check

**The worked example (regime RM, one trial).** One Hybrid trial was drawn
with $N = 70$, path sizes 14, 18, 18 and 20, $f_m = 0.4$, true
$t_{1/2} = 0.2$ week and no heterogeneity. The truth is
$\beta_D^{\text{exp}} = -2.85$. The seed 5801 was fixed before the trial
was generated.

| Procedure | $h$ used | Statistic | $p$ |
|---|---|---|---|
| M-F1, fixed $h = 0.2$, CR2 | 0.2 | $t = -2.20$ | 0.031 |
| M-F1A, AIC with the tested term, invalid reference | 0 | $t = -2.20$ | 0.031 |
| M-F1, AIC-weight average, exposure scale | mean 0.50 | $t = -2.01$ | 0.048 |
| M-F1, maximum, Bonferroni | 0 | 2.20 | 0.154 |
| M-F1, maximum, multivariate normal ($c_{\max} = 2.19$) | 0 | 2.20 | 0.047 |
| M-F1, maximum, Davies bound on $[0, 4]$ | | 2.20 | 0.049 |
| Randomization, M-F1 at $h = 0.2$, 999 permutations | 0.2 | 2.13 | 0.048 |
| Randomization, M-F1 maximum with selection inside | | 2.14 | 0.056 |
| M-VF, fixed $h = 0.2$, CR2 | 0.2 | $t = -1.63$ | 0.108 |
| M-VF, maximum, multivariate normal ($c_{\max} = 2.15$) | 0 | 1.64 | 0.151 |
| Randomization, M-VF at $h = 0.2$, 999 permutations | 0.2 | 1.53 | 0.121 |
| Randomization, M-VF maximum with selection inside | | 1.53 | 0.182 |

Table: What each procedure reports for one trial (inspected, docs/58
Section 10.3, `58-ex-*.csv`). The null-model-weight statistics use CR0
studentization, so $\lvert t\rvert = 2.13$ and not 2.20. Refit versions
with 49 relabelings gave $p$ of 0.08, which has a resolution of 0.02 and
a Monte Carlo error of about 0.04.

The verdict depends on what the analysis may assume and not on the
half-life. Every M-F1 procedure that relies on the time and expectancy
model rejects at or near 0.05, with $p$ from 0.031 to 0.056. Every
procedure that relies on the randomized between-path contrast alone
gives $p$ from 0.108 to 0.186. The half-life choice moves $p$ by 0.02 at
most within either family. The profile could not locate $h$. The
deviance never exceeded 2.1 at any $h$, and the profile interval was all
of $[0, \infty)$.

**The Monte Carlo check.** Four Hybrid cells at $N = 70$ were run with
600 null and 300 alternative trials. The plan was 1,000 and 500, cut
during the run to respect a time budget. The MCSE of a rate near 0.05 is
0.0089 per null cell and at most 0.029 for a power near 0.5.

| Quantity | Sharp null ($n = 600$) | Weak null ($n = 600$) | Alt., $t_{1/2} = 0.2$ ($n = 300$) | Alt., $t_{1/2} = 1$ ($n = 300$) |
|---|---|---|---|---|
| M-F1, fixed $h = 0.2$ (closed form) | 0.065 (0.058) | 0.060 | 0.653 (0.627) | 0.263 (0.269) |
| M-F1A, AIC with tested term | 0.093 (0.088) | 0.085 | 0.707 (0.666) | 0.400 (0.407) |
| M-F1, AIC-weight average | 0.053 | 0.062 | 0.612 | 0.317 |
| M-F1, maximum, Bonferroni | 0.020 | 0.027 | 0.428 | 0.187 |
| M-F1, maximum, multivariate normal | 0.060 (0.056) | 0.072 | 0.639 (0.590) | 0.340 (0.331) |
| M-VF, fixed $h = 0.2$ | 0.058 (0.050) | 0.055 | 0.400 (0.400) | 0.167 (0.172) |
| M-VFA, AIC with tested term | 0.087 (0.077) | 0.083 | 0.420 (0.423) | 0.197 (0.218) |
| Randomization, M-F1 $\lvert t\rvert$ | 0.063 | 0.053 | 0.507 | 0.200 |
| Randomization, M-F1 maximum, selection inside | 0.065 | 0.062 | 0.417 | 0.180 |
| Randomization, M-VF $\lvert t\rvert$ | 0.065 | 0.052 | 0.393 | 0.163 |
| Randomization, M-VF maximum, selection inside | 0.055 | 0.060 | 0.370 | 0.167 |

Table: Rejection rates at nominal 0.05 in the Monte Carlo check, with the
closed-form value in parentheses (inspected, docs/58 Section 11.2, read
from `58-mc-summary-procedures.csv` and `58-mc-summary-randomization.csv`,
regime RM). The weak null has $\tau = 5.49$.

The closed form held. The mean M-F1 estimate under the sharp null was
0.326 on the exposure scale against the limit 0.327. Its empirical SD was
1.234 against 1.219 (inspected, `58-mc-summary-procedures.csv`).
docs/58 Section 11.2 quotes 0.329 and 1.245 for the raw coefficient.
Power agreed within one to two MCSE in every cell checked. AIC selection
with the tested term was liberal, at 0.093 and 0.087, and its choices
fell mostly at the two ends of the grid. Between 71% and 76% of null
trials chose 0 or 2 weeks. Under the alternative with true half-life 1 week it chose 2
weeks in 52% of trials. The randomization tests rejected 0.055 to 0.065
under the sharp null. That is 1 to 2 MCSE above 0.05, on the same trials
on which the model-based M-VF test rejected 0.058. With 199 relabelings
the exact size is 0.050, so the excess is shared by the trials and does
not show a defect. The checks cannot show exactness more sharply than
0.018.

**Limitation.** The Monte Carlo check covers four Hybrid cells at
$N = 70$. The null cells carry an MCSE of 0.0089. Differences from the
closed form below 0.02 in size or 0.06 in power are not resolved. It is a
check of the closed form and not a size study. The refit randomization
test was run on one trial. Its power under the weak null and with dropout
is not evaluated.

### 4.12 Recommendation for the main effect

The recommendation is provisional. It rests on closed-form results, 1,800
Monte Carlo trials in four cells and one example trial.

1. Use M-F1 with $t_{1/2}^a = 0.2$ week fixed in advance as the primary
   test. A fixed $h$ in the pharmacological range lowers power little when
   the truth is in that range, and no data-chosen rule can gain much where
   the data barely identify $h$. Its null bias of $+0.33$ point in the
   Hybrid design must be reported. Its size must be checked at $N = 150$,
   where the closed form predicts 0.068. If the stress test confirms an
   excess, M-VF becomes the primary analysis.
2. Add a size-exact companion that lets the data choose $h$. It is the
   randomization test of the M-VF statistic with the maximum over
   $\mathcal T$ inside each relabeling, with 999 fixed-count permutations,
   label-invariant null-model weights and CR0 studentization.
3. Report these items in every trial. Give the exposure contrast
   $\hat\beta_D^{\text{exp}}(h)$ over $\mathcal T$ with CR2 intervals.
   Give the AIC-weighted average as a description and not a test. Give
   the profile deviance in $r_1$ with the cut 2.71. State that the
   best-fitting $h$ is a working value.
4. Do not use M-F1A or M-VFA with a nominal reference. Do not use M-S in
   the Hybrid or OL+BDC design. Do not use the bootstrap of M-F1 as a
   correction for its null bias. Do not use joint estimation with a
   $\chi^2_1$ reference near zero.

The choice between a model-based test with power 0.63 and a
randomization test with power 0.39 depends on the estimand of paper 04.
A randomization test answers a question about the randomized contrast.

### 4.13 Relation to the literature

`docs/58` reviews the literature that bears on four issues. We give its
points and cut the rest. The two-stage procedure for the two-period
crossover tests carryover first and then chooses the analysis. Freeman
(1989) showed that its actual significance level exceeds the nominal level
and that a larger sample size makes the problem worse. Senn (1994, 2022)
concluded that the procedure should not be used. It is the main-effect
analog of M-F1A, and Proposition 5 is its mixed-model form. The lag models
of Sheiner and colleagues (1979), Liao and colleagues (2023) and
Gasparrini and colleagues (2010) either fix the lag shape in advance or
choose it. They then treat it as known. None calibrates a test of the main effect for
the choice. Randomization tests that are exact under the sharp null for
any statistic are classical (Edgington and Onghena 2007). The reference
set must follow the actual randomization rule (Rosenberger and colleagues
2019). What `docs/58` adds is specific to the Hybrid design. It adds the
label-invariant null-model weights that make a mixed-model randomization
test cheap, the decomposition of Proposition 6 and the variance ratio of
Proposition 7.

## 5. Limitations

We state limitations where they apply in Sections 3 and 4. We collect the cross-cutting ones here.

1. **Warp-speed bootstrap.** Every bootstrap rate in Section 3.6 rests on
   one resample per trial pooled within a cell. Its per-cell MCSE is
   0.0097 to 0.0112 and not the binomial 0.0069. The method assumes that
   the bootstrap distribution varies little between trials of a cell. That
   assumption was not checked and is less secure under the alternative. No
   per-trial bootstrap with $M = 999$ has been run, except on the single
   trial of `docs/57` Section 5 with $M = 199$. The power gain of F1A0B
   over F1A0 is the part most exposed to this assumption.
2. **Power at 500 trials per cell.** MCSE is up to 0.022. Maximin
   differences below about 0.04 are not resolved.
3. **First-order arguments.** The validity of F1A0 and the orthogonality
   result are first-order arguments. They exclude a prognostic biomarker,
   informative dropout and the boundary at $t_{1/2}^a = 0$. The extension
   found F1A0 at the size of F1 in every null cell run. That is evidence
   for the argument and not a proof.
4. **One design and mostly one sample size.** Part A is Hybrid at
   $N = 70$, with $N = 35$ and 150 in one null and one alternative cell.
   Part B has four Monte Carlo cells.
5. **Post hoc rules.** F1G, averaging with $\ell_0$ weights and their
   bootstrap versions were defined after the illustration of Section 3.5
   was seen. Their rates in R4 are on fresh trials. The leading maximin
   value of the post hoc rule MA0B (0.062) is still the rate of a rule
   chosen after seeing related results, and it is not made primary.
6. **Heterogeneity.** The random drug slope $v_i$ is the protocol's
   proposal and an open decision there. The weak-null results of Part B
   depend on it.
7. **Dropout.** The cheap randomization test needs per-pattern weights
   under dropout. Its power with dropout was not evaluated.
8. **Not implemented.** Joint estimation with a sandwich that includes
   $\partial D_{bc,it}/\partial\omega$, the Bayesian analysis, the
   residual permutation test, the coverage of the profile interval, and
   cross-fitting at scale for the interaction. For the main effect, sample
   splitting, the Andrews-Ploberger average statistics and the coverage of
   any interval beyond the one example.

## 6. Mathematical annex

This annex states what CM lacks. CM holds the closed-form moments
(eq:bp-plim, eq:bp-fwl) and the AIC identity (eq:invd-aic). It lacks the
`docs/57` methods and the `docs/58` propositions. Its main-effect section
uses the older days-based DGP of paper 04 and differs from the model of
`docs/58`. The correction was not applied to CM (docs/96 Section 6.6,
group 10).

### 6.1 The first-order argument for F1A0

Suppose the biomarker is independent of the whole outcome vector $\mathbf Y$
and of the path assignment. Consider a selection $\hat h = g(\mathbf Y)$
that uses $\mathbf Y$ and the design but no biomarker term. Given
$\mathbf Y$ the value $\hat h$ is fixed and the biomarker keeps its
marginal distribution. To first order the CR2 statistic at any fixed $h$
is the self-normalized sum
$$
T(h) \approx \frac{\sum_i B^c_i\, a_i(h, \mathbf Y)}
{\{\sum_i (B^c_i)^2 a_i(h, \mathbf Y)^2\}^{1/2}},
$$
where $a_i(h, \mathbf Y)$ is the contribution of participant $i$ to the
exposure contrast after partialling the other terms. Given $\mathbf Y$ the
$B^c_i$ are exchangeable with mean zero. Then $T(h)$ is approximately
standard normal for every $h$ and every $\mathbf Y$ in which no single
participant dominates the weights. The rejection probability given
$\mathbf Y$ is approximately $\alpha$ whatever $g(\mathbf Y)$ selects. So
the unconditional size is approximately $\alpha$ (derived to first order,
docs/57 Section 4.2).

F1A0 as specified keeps $B^c_i$ and $B^c_i \eta_t$ in the selection
model. Its choice then depends on the biomarker through those terms. Their
contribution to $\ell_0(h)$ changes with $h$ only through the partialling
of $D_{bc,it}(h)$, which we take to be a second-order effect (argued). A
stricter variant drops every biomarker term from the selection model and
satisfies the argument as stated.

### 6.2 Orthogonality of the half-life and the interaction

Under the null the cross-information between $\beta_{bm:D}$ and
$\omega = \log t_{1/2}^a$ is
$$
I_{\beta\omega} = \beta_D \sum_i B^c_i\, D_{bc,i}(e^\omega)^{\top} V_i^{-1}\,
\frac{\partial D_{bc,i}}{\partial \omega},
$$
plus terms with mean-zero residuals. The vectors $D_{bc,i}$ and
$\partial D_{bc,i}/\partial\omega$ are common to all participants on a
path. The sum equals $\beta_D \sum_q c_q \sum_{i \in q} B^c_i$ over paths
$q$. It is $O_p(N^{1/2})$ when paths are assigned independently of the
biomarker, against $O(N)$ for $I_{\beta\beta}$ and $I_{\omega\omega}$.
The half-life is asymptotically orthogonal to the interaction under the
null, and F1A0 is the score test with $\omega$ restricted to a grid
(derived, docs/57 Section 4.6). The result needs randomization independent
of the biomarker, $\beta_D$ and $I_{\omega\omega}$ bounded away from zero,
and $\omega$ in the interior. The last two conditions fail in a Hybrid
trial.

### 6.3 Statements of the main-effect propositions

**Proposition 1.** Let $B = \sum_p \varpi_p X_p' V^{-1} X_p$ and
$\boldsymbol\omega_p(h)' = \mathbf e_D' B^{-1} X_p(h)' V^{-1}$. Then
$\hat\beta_D(h) = N^{-1}\sum_i \boldsymbol\omega_{p(i)}(h)' \mathbf Y_i +
o_p(N^{-1/2})$ and the limit is
$\sum_p \varpi_p \boldsymbol\omega_p' \boldsymbol\mu_p$. The weights
satisfy $\sum_p \varpi_p \boldsymbol\omega_p' \mathbf x_p(h) = 1$ and
$\sum_p \varpi_p \boldsymbol\omega_p' \mathbf z_p = 0$ for every other
column $\mathbf z_p$.

**Proposition 2.** With mean misfit $\mathbf r_p = \boldsymbol\mu_p -
X_p(h)\boldsymbol\xi^*$, the variance is $N^{-1}\sum_p \varpi_p
\boldsymbol\omega_p'(\Sigma_p + \mathbf r_p \mathbf r_p')
\boldsymbol\omega_p$. Under fixed path counts the $\mathbf r_p\mathbf
r_p'$ term drops. The working covariance converges to the member
that minimizes $\sum_p \varpi_p[\log\lvert V\rvert + \mathrm{tr}\{V^{-1}
(\Sigma_p + \mathbf r_p \mathbf r_p')\}]$.

**Proposition 3.** If $\boldsymbol\mu^0 = Z\mathbf a$ for a common
non-drug block $Z$, then $b_0(h) = 0$ for every $h$ and every working
covariance. The proof uses $\sum_p \varpi_p \boldsymbol\omega_p' Z = 0$
from Proposition 1.

**Proposition 4** is the noncentrality of Section 4.8.

**Proposition 5.** $\ell_1(h) = \ell_0 + \mathrm{LR}(h)/2$ with $\ell_0$
free of $h$. So $\hat h_{\text{AIC}} = \arg\max_h \mathrm{LR}(h)$ and the
size of the nominal test is $\Pr(\max_h \lvert T(h)\rvert > t_{0.975})$.

**Proposition 6.** For weights that do not depend on the labels, write
$\hat\beta = \hat C + \hat K$ with $\hat C = N^{-1}\sum_i
(\boldsymbol\omega_{p(i)} - \bar{\boldsymbol\omega})'\mathbf Y_i$ and
$\hat K = \bar{\boldsymbol\omega}' N^{-1}\sum_i \mathbf Y_i$. With fixed
counts $\hat K$ is invariant under permutation. The mean of $\hat C$ is
$\beta_D^{\text{full}} \sum_p \varpi_p (\boldsymbol\omega_p -
\bar{\boldsymbol\omega})'(\boldsymbol\Psi_p - \bar{\boldsymbol\Psi})$.

**Proposition 7.** The permutation variance of $\hat C$ uses the mixture
$\bar\Sigma = \sum_r \varpi_r \Sigma_r$. The difference from the sampling
variance is
$$
\frac{\tau^2}{N}\Big[\sum_p \varpi_p \{(\boldsymbol\omega_p -
\bar{\boldsymbol\omega})'\boldsymbol\Psi_p\}^2 - \sum_p \varpi_p
\sum_r \varpi_r \{(\boldsymbol\omega_p - \bar{\boldsymbol\omega})'
\boldsymbol\Psi_r\}^2\Big].
$$
With two equally allocated paths the two sums are equal.

### 6.4 Davies' bound

For a unit-variance Gaussian process $Z(h)$ the upcrossing argument gives
$\Pr(\sup_h Z(h) > u) \le \Phi(-u) + \mathcal V e^{-u^2/2}/\sqrt{8\pi}$,
where $\mathcal V$ is the observed total variation on a fine grid. For
$\lvert Z\rvert$ the bound is $2\Phi(-u) + \mathcal V e^{-u^2/2}/
\sqrt{2\pi}$. The expected variation is $\sqrt{2/\pi}$ times the arc
length $\sum_j \arccos \mathrm{cor}\{Z(h_j), Z(h_{j-1})\}$. The bound
becomes $2\Phi(-u) + (\text{arc length}) e^{-u^2/2}/\pi$ (derived, docs/58
Section 9.2). Over $h \in [0, 2]$ weeks the arc length is 0.65 for M-F1
and 0.59 for M-VF in the Hybrid design.

### 6.5 Size from a fixed null bias

For a null bias $b_0$ and a standard error SE, the normal-approximation
size is $\Phi(-1.96 - b_0/\mathrm{SE}) + \Phi(-1.96 + b_0/\mathrm{SE})$.
With $b_0 = 0.327$ and SE $= 1.219$ at $N = 70$ and SE scaled by
$\sqrt{70/N}$, we obtained 0.0541, 0.0583, 0.0678 and 0.0860 at
$N = 35$, 70, 150 and 300 (reproduced 2026-12-12).

## 7. Open items

We list the places where the sources conflict or where a result is not
settled. We do not choose among them.

1. **F1A0B power.** `docs/57` shows a gain of 0.148 at true half-life 2
   weeks and $c_{bm} = 0.45$. `docs/64` shows a gain of 0.076 at true
   half-life 2 weeks and $c_{bm} = 0.25$ and no gain in five other cells.
   `docs/57` also shows a loss of 0.074 at the base curve with
   $c_{bm} = 0.375$. The two are not reconciled (settled decision 2).
   Differences of metric, reference half-life, driver and allocation are
   listed in Section 3.7.
2. **Allocation.** `docs/57` and `docs/58` use randomized path allocation.
   `docs/57` Section 8.1 names the refined process with randomized
   allocation. `CLAUDE.md` says randomization of path allocation is not
   part of the refined process (decision 2026-10-21). `docs/64` follows
   `CLAUDE.md`. The effect on power and size is unquantified.
3. **Stress-test numbers (decision 5, open).** One side keeps the stored
   R3 numbers of `docs/57` Sections 1 to 7 as the record of how F1A fails.
   Those runs show the mechanism of the failure and no rerun repeats them.
   The other side drops the stored numbers and reruns at the policy grid.
   Decision 6 states that the stored 0.5-week runs are not carried into D7
   or D8 as results. `docs/96` does not say whether decision 6
   settles decision 5. We do not choose. We used R3 only for mechanisms
   and labeled it. The stress-test driver has not been rerun
   with the F1A0B arms at the policy grid $\{0, 0.2, 0.5, 1, 2\}$. The
   `docs/64` evaluation (R6) already used that grid.
4. **Run R7.** It used the driver grid $\{0, 0.25, 0.5, 1, 2\}$ and holds
   no F1A0B arm and no cell at true half-life 2 weeks. The earlier
   anchored files used the same trials with the fixed arms at 0.5 week.
   The referee read this in the driver. Which job wrote which th02 file
   is still not recorded.
5. **Absolute power across drivers.** F1 at $c_{bm} = 0.45$ rejects
   0.710 to 0.738 in the stress-test driver and 0.950 in the paper 02
   driver, in cells with the same nominal inputs. We did not find the
   cause.
6. **Paired counts for F1 against F1A0B in `docs/64`.** The rule is
   `ws_size()` and `all.rds` holds its inputs, so paired counts can be
   computed. We did not compute them.
7. **The prognostic-baseline null.** `docs/57` reports 0.071 for F1A0B and
   0.057 for F1. `docs/64` reports 0.028 for F1A0B and 0.042 for F1. The
   first is attributed to Monte Carlo error by a derivation and a 200-trial
   check that cannot exclude a difference of 0.03.
8. **Warp-speed against per-trial bootstrap.** Not run at $M = 999$.
9. **Main-effect size at $N = 150$.** The closed form gives 0.068 for
   M-F1. No simulation has checked it.
10. **CM main-effect DGP.** CM still uses the older days-based DGP of
    paper 04. It differs from the model of `docs/58`.
11. **Open decisions of the paper 04 protocol.** `docs/58` Section 12.3
    proposes edits to the protocol, not applied here. They include whether
    the primary test is model-based (power 0.63) or randomization-based
    (power about 0.39) and whether the half-life is fixed at 0.2 week or
    chosen inside a calibrated test.
12. **Label description.** `series/appA` describes M-VF differently from
    `docs/58`.
13. **Sources not read in full.** We did not read `docs/47`, `docs/56` or
    the paper 04 protocol, which `docs/57` and `docs/58` cite for
    quoted results. We did not read `RERUN-ext3.md`, `57-common.R`,
    `58-common.R` or the drivers beyond their headers. We did not read
    the Appendix of `docs/58` that lists symbol sources and the reading
    extent of its references.

## 8. Reproduce

All paths are from the repository root. We give the entry point, the
output and the run identifier for each source table.

The interaction, small illustration and example trial (regime R3):

    Rscript analysis/scripts/data-chosen-half-life/57-example-trial.R \
      --cores 7 --boot 199
    Rscript analysis/scripts/data-chosen-half-life/57-null-illustration.R \
      --cores 7
    Rscript analysis/scripts/data-chosen-half-life/57-posthoc-rules.R
    Rscript analysis/scripts/data-chosen-half-life/57-stored-tables.R

Outputs are in `analysis/data/quick-sim/data-chosen-half-life/`
(`57-mc-pooled-null.csv`, `57-mc-summary.csv`, `57-example-*.csv`).

The extension (regime R4):

    export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    S=analysis/scripts/quick-sim/carryover-closed-form
    Rscript $S/11-strawman-stress-test.R --extra3 --cores 16 \
      --analysis-half-life 0.5
    Rscript $S/12-strawman-stress-decision.R --ext3 --no-symmetry \
      --tag -anchored
    Rscript analysis/scripts/data-chosen-half-life/57-progbl-check.R \
      --reps 1000 --cores 6

Outputs are in `analysis/data/quick-sim/carryover-closed-form/
strawman-stress/` (`decision-{screen,power,maximin}-f1-nosym-ext3-
anchored.csv`, `replicates-full-extra3-anchored.rds`). The run is `simrun`
job 14 on commit e077526 with base seed 57261009. At HEAD the driver
default for `--analysis-half-life` is 0.2 (commit 5b21ed87e). Reproducing
job 14 therefore needs either commit e077526 or the flag shown above. The
flag adds the tag `-ha0.5` to the file names.

We checked the job number against `docs/57`. Its Section 8.1 names `simrun`
job 14 for the extension of the stress test. Its list of decision files
names the same job. `docs/47` credits the
anchored rerun of the stress test to job 15 and to later jobs. Those are
a different run (D10 conflict C-02). D10 entry E-06 records that an earlier
trace row of this document read 'job 15 and later'. The row now reads job
14, which agrees with `docs/57`. D10 conflict C-07 records the check of
2026-12-12. Zeus jobs 14 and 15 are benchmark runs of another project, so
neither job number can be resolved from the host log.

The first-pass evaluation of F1A0B (regime R6):

    Rscript analysis/scripts/carryover-sensitivity/05-f1a0b-evaluation.R

Outputs are in `analysis/data/carryover-sensitivity/f1a0b-evaluation/`
(`all.rds`, `summary.rds`). The script sets the seed $22102600 + r$ for replicate $r$ (line 143 of
`05-f1a0b-evaluation.R`, as reported by the referee). `docs/64` gives no
job identifier.

The rerun at 0.2 week (regime R7) is in `analysis/data/quick-sim/
carryover-closed-form/strawman-stress-th02/`. `docs/96` Section 8 records
the submission as `zeus` jobs 83 and 84 and `mercury` job 60. We do not
know which job wrote which file.

The main-effect closed form and Monte Carlo check (regime RM):

    Rscript analysis/scripts/main-effect-half-life/58-plim-and-power.R
    Rscript analysis/scripts/main-effect-half-life/58-tgrid-correlation.R
    Rscript analysis/scripts/main-effect-half-life/58-mc-check.R \
      --cores 7 --reps-null 600 --reps-alt 300
    Rscript analysis/scripts/main-effect-half-life/58-randomization-example.R \
      --cores 7

Outputs are in `analysis/data/quick-sim/main-effect-half-life/`. The
Monte Carlo seeds are $58{,}000{,}000 + 100{,}000 \times \text{cell} + r$
and the example trial seed is 5801. The refit, bootstrap and inversion
steps use seeds 5802 to 5804 and 5805 + j (inspected, referee report).

The arithmetic labeled 'reproduced 2026-12-12' (sizes from a fixed null
bias, MCSEs and unpaired differences) was run in
`analysis/scripts/whitepaper-checks/d8h.R`. It uses only the numbers
of the tables. The check of the F1A0B rule is in the referee's
script `analysis/scripts/whitepaper-checks/ws.R`. Line 10 of `d8h.R` uses
a common rate of 0.45 for the two docs/57 cells and prints a ratio of
4.70. The ratio in Section 3.7 uses the cell rates 0.352 and 0.500 and is
4.79. The script has not been changed to match.

## 9. Closing points

1. The interaction and the main effect differ in whether the null model
   depends on the half-life. For the interaction it does, so a selection
   blind to the tested term exists. For the main effect it does not, so
   every likelihood-based selection looks at the tested term and the
   nominal test is liberal.
2. For the interaction, use F1 at a fixed 0.2 week as the primary test.
   F1A0B is provisional. Its power gain over F1 is 0.148 in one cell of
   one source (500 trials, MCSE about 0.02). It is 0.076 in one cell of
   another (about 497 trials, MCSE about 0.02). It is a loss of 0.074 and
   0.053 in two other cells with the same replicate counts. These results
   are not reconciled. We recommend a rerun on one driver at the policy
   grid with a per-trial bootstrap before any claim of a general gain.
3. For the main effect, use M-F1 at a fixed 0.2 week with its null bias
   reported, and check its size at $N = 150$, where the closed form gives
   0.068. Add the randomization test of the M-VF statistic with the
   maximum inside when the data are to choose the half-life.
4. Report the profile of the half-life in every trial. A Hybrid trial
   separates a short half-life from one of a week or more and does not
   separate 0 from 0.5 week. A data-chosen half-life is a working value
   and not the drug's carryover half-life.

## Number trace

| Table | Source | Script | Output file | Run | Regime |
|---|---|---|---|---|---|
| 3.2 Selection by half-life | docs/57 Table 2 | `57-stored-tables.R` | `strawman-stress/replicates-full.rds`, `replicates-full-extra2.rds` (non-anchored, before job 15) | no job id in the sources read | R3, stored |
| 3.3 Selection shares | docs/57 Table 3 | `57-stored-tables.R` | same | no job id in the sources read | R3, stored |
| 3.5 Illustration | docs/57 Table 6 | `57-null-illustration.R`, `57-posthoc-rules.R` | `57-mc-pooled-null.csv`, `57-mc-summary.csv` | seed $20261007 + 1000\,\text{cell} + \text{chunk}$ | R3, stored |
| 3.6 Size | docs/57 Section 8.2 | `12-strawman-stress-decision.R --ext3` | `decision-screen-f1-nosym-ext3-anchored.csv` | simrun job 14, commit e077526 | R4 |
| 3.6 Power | docs/57 Section 8.3 | same | `decision-power-f1-nosym-ext3-anchored.csv` | same | R4 |
| 3.6 Maximin, McNemar | docs/57 Section 8.3 | same | `decision-maximin-f1-nosym-ext3-anchored.csv`, `replicates-full-extra3-anchored.rds` | same | R4 |
| 3.7 docs/57 cells | docs/57 Section 8.3 | same | `decision-power-f1-nosym-ext3-anchored.csv` | same | R4 |
| 3.7 docs/64 cells | docs/64 Results | `05-f1a0b-evaluation.R` | `f1a0b-evaluation/summary.rds`, `all.rds` | none recorded | R6 |
| 3.9 Rerun | docs/96 Section 8 | `11-strawman-stress-test.R`, `12-strawman-stress-decision.R` | `strawman-stress-th02/decision-*-ds-nosym-all14-anchored.csv` | zeus 83, 84, mercury 60 | R7 |
| 4.2 Estimands | docs/58 Table 2 | `58-plim-and-power.R` | `58-cf-estimands.csv` | closed form | RM |
| 4.4 Null bias | docs/58 Table 3 | same | `58-cf-null.csv` | closed form | RM |
| 4.5 Alternative | docs/58 Table 4 | same | `58-cf-alt.csv` | closed form | RM |
| 4.7 Anchored, compounding | docs/58 Table 7 | same | `58-cf-anchored-recursive.csv` | closed form | RM |
| 4.8 Power grid | docs/58 Table 8 | same | `58-cf-power-grid.csv` | closed form | RM |
| 4.9 Maximum statistic | docs/58 Section 9.2 | `58-tgrid-correlation.R` | `58-tg-maxt-summary.csv` | closed form | RM |
| 4.9 Profile deviance | docs/58 Table 9 | `58-plim-and-power.R` | `58-cf-profile-deviance.csv` | closed form | RM |
| 4.10 Randomization power | docs/58 Section 9.3 | same | `58-cf-randomization-power.csv` | closed form | RM |
| 4.11 Example trial | docs/58 Section 10 | `58-randomization-example.R` | `58-ex-*.csv` | seed 5801 | RM |
| 4.11 Monte Carlo check | docs/58 Section 11 | `58-mc-check.R` | `58-mc-summary-procedures.csv`, `58-mc-summary-randomization.csv` | seeds $58{,}000{,}000 + \ldots$ | RM |
| 6.5 Size from bias | this document | session script | none | reproduced 2026-12-12 | derived |

Table: Number trace. Paths are under `analysis/data/quick-sim/` unless
stated. 'Closed form' means the output has no run identifier.
