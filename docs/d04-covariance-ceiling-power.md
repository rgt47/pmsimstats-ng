# D4. Covariance, ceiling and closed-form power
*2026-12-12 06:49 PST*

Author: pmsimstats team

Status: revised draft. Written from `docs/35`, `34`, `37`, `65`, `78`, `63`,
`76` and `81` (Sections 6A, 6E to 6J and Appendix L), with the closed-form
output of `docs/92` as stored on disk. Revised after a referee pass, a
correction pass and a cross-document audit on 2026-12-12. No second reader has
signed it off. Formulas are cited to the mathematics compendium (CM) by
section title and are not derived again. Schedule effects on the ceiling
(`docs/34` Section 5) are in D5.

## 1. Purpose, prerequisites and evidence regime

### 1.1 Purpose

This document states what the response covariance does to the
biomarker-treatment interaction in the simulated trials. It covers four
topics. The first is the interaction estimand and its units. The second
is the separable response covariance that replaces the compound-symmetry
construct of the published process. The third is the coupling ceiling,
the largest biomarker-response correlation that a valid covariance
matrix can carry. The fourth is closed-form power of the
paired-difference test, and how carryover acts on it.

We give each number with its source and an evidence label. Where two
sources disagree, we report both values in Section 8 and do not choose.

### 1.2 Prerequisites

The reader needs D1 for notation and the designs, and D2 for the
published process and its two defects, the step rule and silent repair.
D3 specifies the refined process. We use the terms of those documents
without defining them again.

We use these terms throughout. The coupling $g_t$ is the fraction of
$c_{bm}$ present in the correlation of the biomarker with the drug
response at visit $t$. The coupling gap is
$\mathcal G = \bar g_{\text{on}} - \bar g_{\text{off}}$. The coupling
ceiling $c_{bm}^{\ast}$ is the largest $c_{bm}$ for which every path's
joint correlation matrix is positive definite. The step rule sets
$g_t = 1$ wherever the mean drug response is nonzero. Graded coupling
sets $g_t = 1$ on drug, $2^{-t_{sd}/t_{1/2}}$ off drug after first
exposure, and 0 before first exposure. NOTATION.md governs all symbols.

### 1.3 Evidence labels

We use seven labels. 'Verified (docs/N)' means the cited document ran the
computation and stored the output, and that we read the document but did
not rerun it. 'Reproduced' means we reran the computation for this
document, with the script named in Section 6. 'Inspected' means we read
a stored output file or source code. 'Derived' means the result follows
from an equation in CM or in the cited document. 'Inferred' means the
result is consistent with the pattern of the sources and was not
checked. 'Unverified' means we did not check it. 'Quoted' means a document we
read reports a value from a source we did not open. We name that
document.

Closed-form values are exact and carry no Monte Carlo standard error
(MCSE). Every Monte Carlo value carries its replicate count, and the
MCSE where the source gives it.

### 1.4 Evidence regime

The regime differs by result group. The next table states it once, and
each table in Section 3 inherits the row that applies.

| Group | Construct and correlation | Carryover form | Allocation | Parameter set | Status after remediation |
|---|---|---|---|---|---|
| Ceilings (Tables 5 to 8) | as stated per row | none, the ceiling uses correlations only (docs/34 Section 2) | not used | none, correlations only | assumed unaffected, not yet entered in the evidence-regime register of docs/96 Section 6.5 |
| Prognostic boundary (Table 9) | refined, $\rho = 0.7$, $c_1 = 0.2$ | $t_{1/2} = 0.5$ | fixed | paper 02 driver | deterministic, assumed unaffected |
| Closed-form power (Tables 10 to 18) | published construct $\rho_{cs} = 0.8$ unless stated | anchored, closed-form columns of the 2026-12-03 run, identical to the 2026-10-09 rerun | fixed, 18, 18, 17, 17 and 35, 35 | published, SDs 10, $10\eta_t$, 8, biomarker SD 15.36 | not a stress-test result. D10 OI-03 lists D4 among the drafts that touch decision 5, and we do not settle it |
| Monte Carlo checks (Tables 19, 25, 26) | published construct | anchored | fixed | published | 5,000 trials per cell unless stated, 1,000 replicates where the caption says so |
| Published against graded-patch code (Table 24) | published pipeline `58b32a9` with the graded block patched in | recursive, the carryover of the published code (inspected, `14-graded-patch-58b32a9.R` patches the coupling only) | fixed | published | 500 replicates per cell, one seed per half-life |
| Gradual-onset closed form (Tables 20 and 21) | $\rho_{cs} = 0.8$, E9, $N = 70$ | anchored | fixed | published | provisional, decision 4 open |

Evidence-regime table (this table carries no number, so that the table numbers
of Section 3 and the number trace stay aligned)

The regime rows above are draft-local labels. They do not use the R and T
ids of other drafts. They map to the master ids of D10 Section 3.4 as
follows. Closed-form power (Tables 10 to 18) is CF. The gradual-onset rows
(Tables 20 and 21) are GRD. Tables 19, 25 and 26 are MC37. Table 22 is BLD.
Table 24 is PUB. D10 has no row for the ceilings. They are correlation-only
closed forms and we align them with CF only by analogy. They are not yet
entered in the register.

We did not read `docs/70` or `docs/74`. We therefore state only that
the closed-form power uses the parameters of commit `58b32a9`, and not
the driver set whose basis those documents question.

## 2. Summary for a clinician

A biomarker trial asks whether a patient's baseline measurement
predicts how much the drug helps. The quantity of interest is the
interaction. At each visit, patients with a high biomarker value
improve by an expected amount different from patients with a low one.
The gap between them is a band. The interaction is how much wider the
band is while patients take the drug than while they do not.

We report seven findings.

1. At a biomarker-response correlation of 0.25, the band is 4 symptom
   points wide on drug. A patient with a biomarker 10 mmHg higher has
   an on-minus-off contrast 1.30 points lower. This follows from
   `docs/76` Section 5.
2. The published process assumed that a patient's score at any two
   visits is correlated at 0.8, whether the visits are one week or 16
   weeks apart. The refined process assumes the correlation falls by a
   factor of 0.7 for each week. At 16 weeks it is 0.003. Symptom
   scores recorded close in time resemble each other more than scores
   recorded far apart, so the refined assumption is the more plausible.
3. A biomarker cannot be correlated with the drug response beyond a
   limit, because no valid covariance matrix exists above it. The limit
   is 0.256 under the published assumption and 0.440 under the
   separable AR(1) construct at the same correlation of 0.8. Under the
   separable construct at 0.7 it is 0.474 to 0.480 for the Hybrid and
   OL+BDC designs. The published assumption at 0.7 gives 0.346 in the
   Hybrid design. The values at 0.7 and at 0.8 must not be compared
   with each other.
4. A higher limit does not mean higher power. In the Hybrid design with
   $N = 70$ and no carryover, power is 0.721 under the published
   assumption and 0.335 under the separable AR(1) construct at
   $\rho = 0.8$ and the same biomarker strength. We computed no such
   value for the refined process at $\rho = 0.7$.
5. The published rule for off-drug visits keeps the full biomarker
   correlation wherever any drug effect remains. Under it the test
   statistic E9 has power 0.050 at every positive half-life, and
   `docs/37` Section 5.1 shows this is an exact result.
6. If the correlation fades as the drug effect fades, power falls
   smoothly. In the Hybrid design it is 0.721 with no carryover, 0.473
   at a half-life of one week and 0.278 at two weeks. The sample size
   for a given power then grows by 1.76 and 3.30 times.
7. Two closed forms are in use for the fading rule. The refined process
   uses the gradual rule, which lets the correlation follow the gradual
   onset of the drug response. It gives 0.427 at no carryover and 0.110
   at two weeks, and these are the primary values (decisions 4 and 10,
   2026-12-13). The decayed rule gives 0.721 and 0.278. We keep it in
   Section 3.6 as the comparison.

## 3. Main text

### 3.1 The interaction estimand

#### 3.1.1 The interaction as a difference in band width

We follow `docs/76`. At visit $t$ the drug response and the
standardized biomarker are jointly normal with correlation
$c_{bm}g_t$. The conditional mean of the drug response is then linear
in the biomarker. The band at that visit is the expected response at
one SD above the biomarker mean minus the expected response at one SD
below it.

$$
W_t = 2\,c_{bm}\,\sigma_{BR}\,g_t .
$$

At $c_{bm} = 0.25$ and $\sigma_{BR} = 8$ the full width is 4 points
(derived, docs/76 Section 3). Only the drug response correlates with the
biomarker in the published construct. Expectancy, natural course and
baseline shift the band up or down and do not change its width. The
expected slope of the E9 contrast on the raw biomarker is

$$
\beta_{bm:D} = -c_{bm}\frac{\sigma_{BR}}{\sigma_{bm}}\,\mathcal G
= -0.130\,\mathcal G \ \text{points per mmHg}.
$$

The slope is the difference in band width divided by $2\sigma_{bm}$. The
difference is the width on drug minus the width off drug (derived, docs/76
Section 5, and CM, section 'Biomarker coupling under carryover and the
closed-form power').

The next table works path 1 of the Hybrid design through four
scenarios. The values are band widths in points (reproduced for the
coupling gap, verified for the rest, docs/76 Section 5).

| Week | State | $t_{sd}$ | A: no carryover | B: step, 0.1 | C: graded, 1 | D: mean shift, 1 |
|---|---|---|---|---|---|---|
| 4, 8, 9, 10, 16 | on | 0 | 4 | 4 | 4 | 4 |
| 11 | off | 1 | 0 | 4 | 2 | 0 |
| 12 | off | 2 | 0 | 4 | 1 | 0 |
| 20 | off | 4 | 0 | 4 | 0.25 | 0 |
| $\mathcal G$ | | | 1 | 0 | 0.729 | 1 |
| $\beta_{bm:D}$ | | | $-0.130$ | 0 | $-0.095$ | $-0.130$ |

Table 1: Band width $W_t$ on Hybrid path 1 at $c_{bm} = 0.25$ (docs/76
Table 3)

The pooled slope is the allocation-weighted mean of the path slopes.
Under graded coupling at a half-life of one week the path values of
$\mathcal G$ are 0.729, 0.745, 0.766 and 0.779, and the pooled value is
0.754. We reproduced the pooled values at half-lives of 0.1, 0.2, 0.5, 1
and 2 weeks as 1.000, 0.991, 0.906, 0.754 and 0.551.

#### 3.1.2 Units

Papers 01 and 02 put the biomarker in the model on different scales
(docs/78 Section 1). Paper 01 reports the coefficient per raw unit,
with target $-c_{bm}\sigma_{BR}/\sigma_{bm}$. Paper 02 reports it per
biomarker SD, with target $-c_{bm}\sigma_{BR}$. The two differ by the
factor $\sigma_{bm} = 15.4$. At $c_{bm} = 0.25$ the targets are
$-0.130$ and $-2.0$. At $c_{bm} = 0.45$ the per-SD target is $-3.6$.
This document uses the per-unit scale throughout.

The scale does not change the test when the model contains the
biomarker, the drug term and their product with all lower-order terms
(derived, docs/78 Section 2). We confirmed this numerically on 20
synthetic data sets of 70 participants with eight visits each. The
ratio of the interaction estimates was 15.4 in every data set. The
largest differences in $t$, degrees of freedom and $p$ were below
$10^{-9}$ (verified, docs/78 Section 2).

One analysis is an exception. The free-baseline model of paper 01's
stress test has a biomarker-by-baseline term without a baseline main
effect. Its result depends on where the biomarker is centered. The next
table gives the rejection rates and mean estimates from 300 replicates
per setting (verified, docs/78 Section 3).

| Setting | Rejection, raw | Rejection, centered | Mean estimate, raw | Mean estimate, centered |
|---|---|---|---|---|
| Null, baseline on trend | 0.067 | 0.067 | 0.0042 | 0.0053 |
| Null, baseline 5 points off trend | 0.060 | 0.067 | 0.0126 | 0.0053 |
| $\beta = -0.13$, baseline 5 points off trend | 0.947 | 0.923 | $-0.1174$ | $-0.1247$ |

Table 2: Free-baseline model, no output file stored (numbers taken from
docs/78 Section 3 prose), with a raw and a centered biomarker, per
raw unit, 300 replicates per setting (docs/78 Section 3)

The rejection rates differ by less than two MCSE, which is about 0.015
here. The mean estimates differ when the baseline lies off the trend.
The stress test centers the biomarker at the sample baseline mean, so it
fits the intended model. Whether the difference matters under the
stress test's own data-generating process is unknown, because we have
not rerun it with a raw biomarker (unverified, docs/78 Section 7).

#### 3.1.3 The correlation with the observed response

A collaborator asked how $c_{bm}$ relates to the correlation of the
biomarker with the observed response. Section 2.4 of paper 01 now
answers this (docs/92 item 19). At $c_{bm} = 0.25$ the mean on-drug
observed-response correlation, weighted by allocation, is 0.124 in the
single-cycle design, 0.115 in the Hybrid design and 0.109 in OL+BDC.
The stored output gives the three values only under the mean-shift
rule, 0.1238, 0.1149 and 0.1092. Under the step and graded rules the
values are 0.1248, 0.1157 and 0.1098, which round to 0.125, 0.116 and
0.110. Under the gradual mean-shift rule they are 0.1232, 0.1151 and
0.1099 (inspected, `matched-observed-correlation.csv`). The three
designs therefore agree across rules to within 0.002, and docs/92 states
this as 'the same under every rule'. We checked the CSV only for the
rule dependence at the third decimal.

We also compared power at a matched observed-response correlation. Rescaling
$c_{bm}$ changed the correlation by at most 0.0019. The stored power columns
differ by at most 0.0039 under separable correlation. They differ by at most
0.0070 under compound symmetry. Both bounds hold for the graded and step rules
(inspected, the difference of two stored columns, not a recomputation). The
rules agree on drug and differ off drug. The largest off-drug
observed-response correlation was 0.125 under the step rule, 0.081 under the
gradual mean-shift rule and 0.069 under the graded rule in OL+BDC (0.056 in
Hybrid). We read this as evidence that differences between rules arise from
the off-drug profile, and not from one rule programming in a weaker
association.

### 3.2 The response covariance

#### 3.2.1 Three constructs

Three constructs of the correlation among the three response factors
appear in the project. All three are sums of Kronecker products of a
$3 \times 3$ factor matrix and a visit-by-visit time kernel
(derived, docs/35 Section 4.7, and CM, section 'The separable response
covariance').

| | Published, configuration A | `covar`, configurations B and F | Separable, configuration C |
|---|---|---|---|
| Within-factor correlation | $\rho_{cs}$ at every lag | $\rho^{\text{gap}}$ | $\rho^{\text{gap}}$ |
| Cross-factor correlation | $c_1$ same visit, $c_\times$ otherwise | $c_1$ same visit, $c_\times\rho^{\text{gap}}$ otherwise | $c_1\rho^{\text{gap}}$ at every lag |
| Cross-factor parameters | 2 | 2 | 1 |
| Terms | $K_p \otimes J + K_o \otimes I$ | $K_a \otimes A + K_b \otimes I$ | $K \otimes A$ |
| Factor matrices | both positive semidefinite | $K_b$ indefinite | positive semidefinite |
| Valid for every schedule | yes | no | yes |
| Within-factor correlation at 16 weeks | $\rho_{cs}$ | 0.003 | 0.003 |
| Interpretation | person traits plus occasion shocks | fading memory plus an unbacked same-visit excess | fading memory shared by all factors |

Table 3: Three response covariance constructs (docs/35 Table 4.7,
verified by exact reconstruction in docs/35 Section 10)

The published construct is the covariance of $X_{c,t} = T_c + O_{c,t}$,
with person-level effects $T$ and independent occasion-level effects
$O$. It is valid for every schedule when
$(1 - \rho_{cs}) - (c_1 - c_\times) > 0$. This is 0.20 at
$\rho_{cs} = 0.7$ and 0.10 at 0.8 (verified, docs/35 Section 4.5). The
implied cross-factor correlations are 0.143 at the person level and
0.333 at the occasion level at $\rho_{cs} = 0.7$, and 0.125 and 0.500
at 0.8.

The `covar` construct adds a term $K_b \otimes I$ whose factor matrix
has a zero diagonal. It carries correlation without carrying variance.
It is positive definite if and only if

$$
\omega_{\min}(A) > \frac{c_1 - c_\times}{1 - c_\times},
$$

where $\omega_{\min}(A)$ is the smallest eigenvalue of the AR(1) kernel
(verified, docs/35 Section 4.4, eigenvalues to $10^{-15}$ on six schedules).
At $\rho = 0.7$ a sufficient condition for equally spaced visits is a gap of
at least 0.63 weeks at $(c_1, c_\times) = (0.2, 0.1)$. The gap is 0.70 weeks
at $(0.3, 0.2)$ and 0.30 weeks at $(0.1, 0.05)$. We rechecked this arithmetic
as 0.626, 0.705 and 0.295. The condition fails for half-week spacing at the
first two parameter pairs and for quarter-week spacing at the third. Every
production design in the sources satisfies it (inspected, docs/35 Section
4.4).

The separable construct is valid for every schedule. The exponential kernel is
positive definite at any distinct times. The factor matrix $K$ is positive
definite for $-\tfrac12 < c_1 < 1$ (derived, docs/35 Section 4.2).

#### 3.2.2 A plain-language account

`docs/63` gives the motivation for a reader without the project
notation. We take three of its points and one of its numbers.

First, compound symmetry says that a stable patient trait shifts every
visit equally. It is the covariance of a random-intercept-only model.
AR(1) says that deviations from a patient's trend fade with elapsed
time. It is the residual structure that `nlme::corCAR1()` fits. For a
symptom measure recorded over 4 to 20 weeks, the second is the more
defensible claim.

Second, generating data under compound symmetry and analyzing them with
an AR(1) residual structure is an avoidable mismatch between the
generator and the analysis model.

Third, separability asserts that the ratio of cross-factor to
within-factor correlation is the same at every lag. The published
construct does not have this property, because its cross-factor
correlation has no decay at positive lags.

The next table gives the within-factor correlation at four visit pairs
of the Hybrid design (derived, docs/63 Section 4).

| Visit pair | Gap (weeks) | Compound symmetry, $\rho_{cs} = 0.8$ | AR(1), $\rho = 0.7$ |
|---|---|---|---|
| Weeks 11 and 12 | 1 | 0.80 | 0.700 |
| Weeks 4 and 8 | 4 | 0.80 | 0.240 |
| Weeks 4 and 12 | 8 | 0.80 | 0.058 |
| Weeks 4 and 20 | 16 | 0.80 | 0.0033 |

Table 4: Within-factor correlation by visit pair under two structures

At an 8-week gap the cross-factor correlation is 0.1 in the published
construct and $0.2 \times 0.7^8 = 0.0115$ in the separable one (derived,
docs/63 Section 4).

#### 3.2.3 What separability adds and what it removes

The separable form adds four properties. It is valid for every visit schedule.
It needs one cross-factor parameter instead of two. It is the standard
Kronecker model for multivariate repeated measures, with established
estimation and tests of separability. It makes the summed outcome a random
intercept plus an AR(1) process when the factor SDs are constant over visits.
That is the structure that the random-intercept-plus-`corCAR1` analysis fits
(derived, docs/35 Section 4.6).

The last property holds only approximately here. The placebo SD scales
with expectancy, 1 at open-label and 0.5 at blinded visits. The
correlation factor between an open-label and a blinded visit is 0.976
(verified, docs/35 Section 4.6). Under `covar` the summed outcome
carries an additional white-noise term that the `corCAR1` residual does
not include. The effect of that term on test calibration has not been
measured (unverified, docs/35 Section 4.6).

The separable form removes four properties. All three factors share one
persistence, so a faster-fading placebo response is not allowed. There
is no same-visit excess correlation. One factor cannot lead another.
Separability is itself a testable assumption that is often rejected in
applied data, and the latent components cannot be observed to test it
(docs/35 Section 5, docs/63 Section 6). A valid extension adds an
occasion-level or person-level term, at the cost of the closed-form
ceiling (docs/35 Section 8).

Two consequences for results follow. The same-visit prefactor of the
lagged cross-factor correlation doubles at the production values, from
$c_\times = 0.1$ to $c_1 = 0.2$. The lagged correlation itself is
$0.2 \times 0.7^{\text{gap}}$, which is 0.14 at a gap of 1 week, 0.098
at 2 weeks and 0.0115 at 8 weeks. It is below the published 0.1 at every
gap of 2 weeks or more. No result computed under
the published construct reproduces exactly under the separable one.
Within a factor, the 16-week correlation falls from $\rho_{cs}$ to 0.003,
so persistence of the outcome comes only from the baseline term
$\mathrm{BL}_i$.

### 3.3 The coupling ceiling

#### 3.3.1 Definition

For one path, the joint correlation matrix of the biomarker, baseline
and responses has a Schur complement on the biomarker row. The matrix
is positive definite if and only if the response block $M$ is positive
definite and

$$
c_{bm}^{\ast} = \bigl(g^{\top} M^{-1} g\bigr)^{-1/2}
$$

is real, where $g$ is the coupling pattern over the drug-response
positions. The ceiling of a design is the minimum over its paths. The
ceiling is attained, because the smallest eigenvalue of the full matrix
is exactly zero at $c_{bm} = c_{bm}^{\ast}$. CM states and proves this
(section 'Validity of covariance binding: the coupling ceiling', and its
subsection 'The joint correlation matrix and the exact ceiling'). Under
separability the ceiling factorizes into a factor term and a schedule
term. The factor term is $[K^{-1}]_{33}^{-1/2} = \sqrt{1 - R^2}$ with
$R^2 = 2c_1^2/(1 + c_1)$. This is 0.0182, 0.0667 and 0.1385 at
$c_1 = 0.1, 0.2, 0.3$ (reproduced). CM gives the schedule term in its
subsection 'The factorized ceiling and the per-step costs'.

The ceiling bounds which values of $c_{bm}$ a simulation can represent.
It is not a statement about power. Section 3.3.6 returns to this.

#### 3.3.2 The ledger

The ceiling takes at least a dozen distinct values in the project
documents. Each is correct for one construct and one correlation. The
two tables below collect them. Every value carries its construct and
$\rho$. We reran every Hybrid, OL+BDC and CO value marked 'reproduced'
with the script of Section 6, by building the full matrix and taking the
minimum over paths.

| Construct and configuration | $\rho$ or $\rho_{cs}$ | CO | Hybrid | OL+BDC | Source and label |
|---|---|---|---|---|---|
| Published, compound symmetry (A) | 0.8 | 0.256 | 0.256 | 0.262 | docs/37 Section 5.8; reproduced 0.2555, 0.2555, 0.2621 |
| Published, compound symmetry (A) | 0.7 | 0.346 | 0.346 | 0.352 | docs/34 Section 4.1; reproduced 0.3460, 0.3460, 0.3524 |
| `covar`, non-separable (F) | 0.8 | 0.627 | 0.291 | 0.303 | docs/34 Section 4.4; reproduced 0.6273, 0.2906, 0.3025 |
| `covar`, non-separable (F) | 0.7 | 0.619 | 0.456 | 0.452 | docs/34 Section 4.1; reproduced 0.6189, 0.4562, 0.4522 |
| Separable AR(1) (C) | 0.8 | 0.637 | 0.440 | 0.468 | docs/37 Section 5.8; reproduced 0.6366, 0.4400, 0.4683 |
| Separable AR(1) (C) | 0.7 | 0.616 | 0.480 | 0.474 | docs/35 Section 6; reproduced 0.6163, 0.4801, 0.4741 |

Table 5: Coupling ceiling at $t_{1/2} = 0$ by construct, correlation and
design. Step and graded coupling coincide here. Deterministic, no MCSE

Table 5 holds the one block that the compendium reports at both
correlations. Under the published construct the ceiling falls from 0.346
to 0.256 as $\rho_{cs}$ rises from 0.7 to 0.8. Under the separable
construct it falls in the Hybrid design from 0.480 to 0.440 and rises in
CO from 0.616 to 0.637. The two correlations must therefore never be
compared across rows.

| Construct, coupling and design | $\rho$ | 0.2 | 0.5 | 1 | 2 | Source and label |
|---|---|---|---|---|---|---|
| Published, step, Hybrid and OL+BDC | 0.8 | 0.893 | 0.893 | 0.893 | 0.893 | docs/37 Section 5.5; reproduced 0.8933 |
| Published, step, Hybrid and OL+BDC | 0.7 | 0.841 | 0.841 | 0.841 | 0.841 | docs/34 Section 4.6; reproduced 0.8413 at 0.5 |
| Published, step, CO | 0.8 and 0.7 | 0.256, 0.346 | same | same | same | docs/34 Section 4.6; reproduced |
| Published, graded, Hybrid | 0.8 | 0.257 | 0.274 | 0.307 | 0.369 | docs/37 Section 5.5; reproduced 0.2742, 0.3075, 0.3694 |
| Published, graded, OL+BDC | 0.8 | 0.265 | 0.289 | 0.348 | 0.469 | docs/37 Section 5.8; reproduced |
| `covar`, graded, Hybrid | 0.7 | | 0.506 | 0.544 | | docs/34 Section 4.1; verified |
| `covar`, graded, Hybrid | 0.8 | 0.302 | 0.386 | 0.486 | 0.559 | docs/37 Section 5.8; verified |
| `covar`, step, Hybrid | 0.7 | | 0.519 | 0.519 | | docs/34 Section 4.1; verified |
| `covar`, step, Hybrid | 0.8 | 0.595 | 0.595 | 0.595 | 0.595 | docs/37 Section 5.8; verified |
| Separable, step, Hybrid | 0.8 | 0.588 | 0.588 | 0.588 | 0.588 | docs/37 Section 5.8; verified |
| Separable, graded, Hybrid | 0.7 | 0.4852 | 0.5182 | 0.5470 | 0.5611 | reproduced |
| Separable, graded, Hybrid | 0.8 | 0.4463 | 0.4909 | 0.5444 | 0.5808 | docs/37 Section 5.8 gives 0.544, 0.581; reproduced |
| Separable, graded, OL+BDC | 0.7 | 0.4789 | 0.5082 | 0.5327 | 0.5408 | reproduced |
| Separable, graded, OL+BDC | 0.8 | 0.4758 | 0.5261 | 0.5783 | 0.6092 | docs/37 Section 5.8 gives 0.578, 0.609; reproduced |
| Any construct, graded, CO | any | flat | flat | flat | flat | CO: 0.256 (published, 0.8), 0.619 (`covar`, 0.7), 0.616 (separable, 0.7), 0.637 (separable, 0.8); reproduced |

Table 6: Coupling ceiling at positive half-lives (weeks) by construct,
coupling rule, correlation and design. Deterministic, no MCSE. Blank cells
are values that this document does not report. The stored file
`e9-ceilings-designs.csv` holds some of them, and the `covar` OL+BDC and
separable OL+BDC cells at 0.2 and 0.5 weeks are among those we did not
transcribe. The values 0.302, 0.386 and 0.265 come from that file
(inspected through the referee pass)

The value 0.4909 occurs twice in this document and in D3 and D7, for two
different cells. It is the separable Hybrid ceiling at $\rho = 0.8$ and
$t_{1/2} = 0.5$ week, on path 1, which is the minimum over paths. It is also
the separable Hybrid ceiling at $\rho = 0.7$ with no carryover on path 3,
which D3 and D7 call path C. The two values are not a transposition. We
reproduced both with the construct of
`analysis/scripts/whitepaper-checks/d04-ledger-check.R`. The path
values at $\rho = 0.7$ and $t_{1/2} = 0$ are 0.4801, 0.4838, 0.4909 and
0.4949. The path values at $\rho = 0.8$ and $t_{1/2} = 0.5$ are 0.4909,
0.4998, 0.4949 and 0.5072. The agreement to four decimals is a
coincidence of two different cells.

The plan for this document (docs/96 Section 6.1) lists the Hybrid values
0.4801, 0.4852, 0.5182 and 0.547 as recomputed by a compendium reviewer.
Our rerun reproduces them to four decimals and adds 0.5611 at two weeks.

We did not tabulate the two counterfactual combinations of `docs/34`
Section 4.1, compound symmetry with a decaying cross-factor block, and
AR(1) with a constant one. They describe no named process.

#### 3.3.3 Reading the ledger

We draw five findings from the ledger.

First, the ceiling is a property of a construct at a stated
correlation. Quoting 0.256, 0.346, 0.440, 0.474 or 0.480 without the
construct and $\rho$ gives a false comparison. `docs/34` Section 6.2
shows how this happened. The project `CLAUDE.md` once stated a range
'from max 0.25 under CS to 0.49+ under AR(1)', which mixed
correlations. The review note of `docs/34` shows that 0.25 matches the
published construct at its own $\rho_{cs} = 0.8$, where it is 0.256.

Second, the dependence on $\rho$ differs by construct. The next table
gives the sweep without carryover for two constructs (verified, docs/34
Section 4.4, with the 0.8 row added in its review and reproduced here).

| $\rho$ | Compound symmetry, constant cross, CO / Hybrid / OL+BDC | AR(1), decaying cross (`covar`), CO / Hybrid / OL+BDC |
|---|---|---|
| 0.3 | .520 / .504 / .504 | .502 / .475 / .428 |
| 0.5 | .458 / .458 / .458 | .549 / .489 / .448 |
| 0.7 | .346 / .346 / .352 | .619 / .456 / .452 |
| 0.8 | .256 / .256 / .262 | .627 / .291 / .303 |
| 0.9 | not positive definite | .449 / not positive definite / not positive definite |

Table 7: Ceiling at $t_{1/2} = 0$ across $\rho$ for two constructs

Under compound symmetry the ceiling falls steadily with $\rho_{cs}$ and
the response block becomes singular at $\rho_{cs} = 0.9$, where
$(1 - \rho_{cs}) - (c_1 - c_\times) = 0$. Under `covar` the ceiling peaks
near $\rho = 0.5$ in Hybrid and then falls. The statement that AR(1)
widens the feasible range is therefore true at $\rho = 0.7$ and false at
$\rho = 0.3$ (verified, docs/34 Section 4.4).

Third, graded coupling raises the ceiling with the half-life. In the
Hybrid design under the published construct it rises from 0.256 to 0.369
over two weeks. Under the separable construct at $\rho = 0.7$ it rises
from 0.4801 to 0.5611. The mechanism is a smoother coupling pattern,
which makes the on-to-off step smaller under the AR(1) predictor. CO is
flat because its placebo-first path has zero coupling before first
exposure at every half-life (inspected, docs/34 Section 4.5).

Fourth, the step rule reverses the ceiling. Under the published construct with
$\rho_{cs} = 0.7$ the Hybrid and OL+BDC ceiling is 0.346 without carryover and
0.841 with any carryover. A constant coupling vector aligns with the leading
eigenvector of a compound-symmetric block. The higher ceiling is available
because the coupling has stopped carrying any on-off contrast. Two
qualifications apply. The reversal does not occur in CO. It also depends on
compound symmetry, because step coupling with an AR(1) block gives 0.519 and
not 0.841 (verified, docs/34 Section 4.6). The step ceiling also shows a
floating-point artifact. With a Weibull decay of shape 4 the residual
underflows to zero. The step ceiling then falls to 0.384 in Hybrid at a
half-life of 0.5 weeks (verified, docs/34 Section 5.6). That section belongs
to D5, and we cite the result only as a reason to regard the step rule as
fragile.

Fifth, the rise in the separable ceiling comes from the half-life alone.
`docs/65` reports a Hybrid ceiling of 0.518 at half-life 0.5 and
$\rho = 0.7$. It attributes the difference from 0.480 to a cross-lag
constant of 0.1 and a half-life of 0 in `docs/34`. We find a different
cause. The separable construct has no separate cross-lag constant, and
our rerun gives 0.4801 at half-life 0 and 0.5182 at half-life 0.5 with
the same construct. The value 0.480 belongs to `docs/35` and not to
`docs/34`, whose `covar` value is 0.456. The difference between 0.456
and 0.480 is the construct. The difference between 0.480 and 0.518 is
the half-life. We list the attribution in Section 8.

A correction to the compendium follows from the ledger. CM states in two
places that $c_{bm} = 0.6$ is infeasible at every half-life. Its own
table lists 0.609 for OL+BDC. Our rerun gives 0.6092 for OL+BDC under
the separable construct at $\rho = 0.8$ and a half-life of two weeks.
Hybrid reaches 0.5808 there, so the value 0.6 is infeasible for Hybrid
and feasible for OL+BDC at that single cell. The correction was applied
to CM on 2026-12-11 (docs/96 Section 6.6, group 6).

#### 3.3.4 Silent repair near the ceiling

A value of $c_{bm}$ just above the ceiling was repaired without a
message in the published code. `docs/34` Section 4.7 measured the
largest change in any correlation at $0.99\,c_{bm}^{\ast}$ and
$1.01\,c_{bm}^{\ast}$ on each binding path under `covar` at
$t_{1/2} = 0$.

| Design | $c_{bm}$ | Largest change in correlation |
|---|---|---|
| CO | 0.6127 | 0.0000 |
| CO | 0.6251 | 0.0041 |
| Hybrid | 0.4516 | 0.0000 |
| Hybrid | 0.4608 | 0.0008 |
| OL+BDC | 0.4477 | 0.0000 |
| OL+BDC | 0.4567 | 0.0008 |

Table 8: Largest change in correlation after the published repair near
the `covar` ceiling (verified, docs/34 Section 4.7)

The perturbation just above the ceiling is at most 0.004 and would pass
unnoticed. The refined process stops instead of repairing (D3). D2 gives
the repair counts and the larger changes at $c_{bm} = 0.6$ under the
published construct. At the reference value 0.45, the margin to the
separable ceiling at $\rho = 0.7$ is 0.024 in OL+BDC and 0.030 in
Hybrid (derived from Table 5).

#### 3.3.5 Prognostic and baseline couplings

The stress test couples the biomarker to the natural course, the placebo
response or the baseline level as well as to the drug response. Under
separability the ceiling extends to a sum over factor pairs. The
Schur-complement condition becomes $c^{\top} A c < 1$. Here $c$ holds the
couplings. The matrix $A$ is built from $R_0^{-1}$, the inverse of the
response correlation block with baseline (derived, docs/35 Section 4.8,
docs/65 Section 4). CM gives the general form in its subsection 'The
generalized ceiling with prognostic and baseline couplings'. The feasible
region is the interior of an ellipsoid.

For one coupling given the others the boundary is the positive root of a
quadratic, and a design's ceiling is the minimum over its paths
(derived, docs/65 Section 4.3). Baseline is uncorrelated with the
responses, so $c_{bl}$ enters only as $c_{bl}^2$ and the baseline
ceiling given $c_{bm}$ is $\sqrt{1 - c_{bm}^2 A_{gg}}$. The placebo and
natural-course patterns are structurally identical, so their ceilings
coincide.

| Coupling | Alone | Given $c_{bm} = 0.30$ | Given $c_{bm} = 0.45$ |
|---|---|---|---|
| $c_{bm}$ | 0.518 | | |
| $c_{pb}$ | 0.513 | 0.451 | 0.306 |
| $c_{tv}$ | 0.513 | 0.451 | 0.306 |
| $c_{bl}$ | 1.000 | 0.815 | 0.496 |

Table 9: Coupling ceilings on the Hybrid design at $t_{1/2} = 0.5$,
$\rho = 0.7$ and $c_1 = 0.2$ at every lag (verified, docs/65 Section 5, script
31; reproduced from the hard-coded published matrix $A$ of path 1 to three
decimals, as an arithmetic recheck of a quadratic root and not a rebuild from
the driver)

Given $c_{pb}$ or $c_{tv} = 0.3$, the ceiling on $c_{bm}$ is 0.454.
Given 0.6, no $c_{bm}$ is feasible (reproduced). The off-diagonal
elements of $A$ are negative, $-0.400$ between the drug and either
prognostic pattern, and $-0.633$ between the two prognostic patterns.
Couplings of the same sign to correlated factors therefore add less to
the quadratic form than the sum of their separate contributions. The
next figures are for a different configuration, the separable
construct at $t_{1/2} = 0$ and $c_1 = 0.2$ on Hybrid path A, where
$A_{gg} = 4.34$ and the ceiling is 0.480. A coupling of 0.3 to the
drug response alone contributes 0.390 to the quadratic form. A coupling
of 0.3 to natural course alone contributes 0.342. Both together
contribute 0.663, with a cross term of $-0.070$ (verified, docs/35
Section 4.8). At $t_{1/2} = 0.5$ with $A_{gg} = 3.725$, the drug
coupling of 0.3 alone contributes 0.335 (derived).

`docs/65` used this boundary to explain the loss of power that two paper 02
jobs reported at confound strength 0.6. The matrices at that strength were
infeasible on every Hybrid path, with smallest eigenvalues from $-0.11$ to
$-0.85$. The silent repair shrank the population on-off slope contrast from
$-3.5$ to $-2.4$ for the placebo pathway and from $-3.3$ to $-1.8$ for the
natural-course pathway. The fitted estimates matched the repaired values. D7
holds the evidence from those jobs. The consequence for this document is the
boundary itself. A stress cell must be chosen inside the ellipsoid. A stress
cell at strength 0.3 on the placebo or natural-course pathway with $c_{bm} =
0.45$ lies 0.006 inside it (verified, docs/65 Section 5).

#### 3.3.6 The ceiling is a feasibility bound

A design that can test a larger $c_{bm}$ is not thereby more powerful.
At the same $c_{bm} = 0.25$, closed-form E9 power in the Hybrid design
is 0.721 under compound symmetry and 0.335 under the separable
construct (verified, docs/37 Section 5.8). The person-level persistence
of compound symmetry cancels in a within-participant contrast and fading
memory does not. Effect sizes under the two constructs should be
compared on the scale of the implied slope $\beta_{bm:D}$, and not on
the scale of $c_{bm}$ (docs/35 Section 6).

### 3.4 Closed-form power of the paired-difference test

#### 3.4.1 What is computed

The statistic E9 is each patient's on-drug mean minus off-drug mean
over the eight post-baseline visits, regressed on the biomarker with
$N - 2$ degrees of freedom. The variant E9b counts the baseline visit
as one more off-drug observation, as the published analysis codes it.
CM defines both in its section 'Biomarker coupling under carryover and
the closed-form power'. Three results from that section underlie
the tables. We state them in words.

1. The variance of the contrast does not depend on the half-life. The
   half-life enters through the response means and through the coupling
   $g_t$, and neither appears in the variance (docs/37 Proposition 1).
   The variance is 44.13 on Hybrid paths 1 and 2 and 45.03 on paths 3
   and 4 under E9, and 51.04 and 51.77 under E9b (verified, docs/37
   Section 4.1).
2. The slope is $-c_{bm}(\sigma_{BR}/\sigma_{bm})(1 - \bar g_{\text{off}})$
   under E9, and $-c_{bm}(\sigma_{BR}/\sigma_{bm})(1 -
   \tfrac{n_{\text{off}}}{n_{\text{off}}+1}\bar g_{\text{off}})$ under E9b
   (derived, docs/37 Proposition 2). Without carryover $\bar g_{\text{off}} =
   0$ and the slope is $-0.1302$.
3. Under graded coupling the slope shrinks and the residual variance grows
   strictly with the half-life in every path. The power of the path-stratified
   test therefore falls strictly (derived, docs/37 Proposition 3). For the
   pooled E9 statistic, power was non-increasing at every step of a 120-point
   grid from 0.03 to 4 weeks. Only the shortest half-lives had steps too small
   to resolve (verified, docs/37 Section 5.2). The pooled monotonicity is not
   proved (docs/81 Appendix L).

Within a path the slope estimate is exactly normal given the biomarker
values, and its $t$ statistic is exactly noncentral $t$. The pooled
statistic treats differences between path means and slopes as extra
residual variance. This is a first-order approximation, and in the
Hybrid design the path-mean term is under 0.7% of the total residual
variance (verified, docs/37 Section 4.4).

#### 3.4.2 Power by coupling rule

The next two tables give closed-form power and the mean slope for the
Hybrid design under the published construct (verified, docs/37
Section 5).

| Rule | Variant | 0 | 0.1 | 0.2 | 0.5 | 1 | 2 |
|---|---|---|---|---|---|---|---|
| Step | E9 | 0.721 | 0.050 | 0.050 | 0.050 | 0.050 | 0.050 |
| Step | E9b | 0.654 | 0.081 | 0.081 | 0.081 | 0.081 | 0.081 |
| Graded | E9 | 0.721 | 0.721 | 0.712 | 0.631 | 0.473 | 0.278 |
| Graded | E9b | 0.654 | 0.653 | 0.647 | 0.586 | 0.472 | 0.327 |
| Mean moderation | E9 | 0.681 | 0.681 | 0.682 | 0.682 | 0.682 | 0.682 |
| Mean moderation | E9b | 0.619 | 0.619 | 0.620 | 0.620 | 0.620 | 0.620 |
| Decayed mean moderation | E9 | 0.681 | 0.681 | 0.674 | 0.599 | 0.454 | 0.272 |

Table 10: Closed-form power by rule, variant and half-life (weeks),
Hybrid, $N = 70$, $c_{bm} = \beta_{bm} = 0.25$, compound symmetry. The
decayed mean moderation row is from docs/37 Section 5.6

| Rule | Variant | 0 | 0.1 | 0.2 | 0.5 | 1 | 2 |
|---|---|---|---|---|---|---|---|
| Step | E9 | $-0.130$ | 0 | 0 | 0 | 0 | 0 |
| Step | E9b | $-0.130$ | $-0.029$ | $-0.029$ | $-0.029$ | $-0.029$ | $-0.029$ |
| Graded | E9 | $-0.130$ | $-0.130$ | $-0.129$ | $-0.118$ | $-0.098$ | $-0.072$ |
| Graded | E9b | $-0.130$ | $-0.130$ | $-0.129$ | $-0.121$ | $-0.105$ | $-0.085$ |
| Mean moderation | both | $-0.130$ | $-0.130$ | $-0.130$ | $-0.130$ | $-0.130$ | $-0.130$ |

Table 11: Closed-form mean slope by rule, variant and half-life, Hybrid
(points per mmHg)

We read the two tables in five points.

- Under the step rule power is a step function of the half-life. It
  equals its no-carryover value at $t_{1/2} = 0$ and a constant at every
  positive half-life, whether 0.01 week or 10 weeks. The slope is
  exactly zero under E9 and the power is the test size 0.050. Under E9b
  the baseline row alone carries a slope of
  $-0.1302/(n_{\text{off}}+1)$, which gives $-0.029$ pooled and power
  0.081. The published analysis gave $-0.026$ to $-0.032$ in simulation
  (verified, docs/37 Sections 5.1 and 6).
- Under graded coupling the loss is 0.009 at $t_{1/2} = 0.2$ for E9
  (0.721 to 0.712). It reaches 0.248 at one week and 0.443 at two
  weeks. The step rule is the $t_{1/2} \to \infty$ limit of graded
  coupling (derived, docs/37 Section 5.2).
- E9 and E9b cross. E9 has more power while carryover is short because
  its variance is lower. E9b has more beyond about one week because its
  baseline row keeps zero coupling however long the carryover.
- Mean moderation does not depend on the half-life, because the shift
  acts only on drug. At the same slope it has less power than covariance
  moderation without carryover, 0.681 against 0.721, which Section
  3.4.6 explains.
- Decayed mean moderation shares the slope of graded coupling at every
  half-life and has a little less power, by 0.040 without carryover and
  0.006 at two weeks.

At very short half-lives the off-drug mean underflows to zero in double
precision, and the step rule then switches those visits off. Under
anchored carryover this occurs below about 0.0065 weeks, and under the
published compounding recursion below about 0.012 weeks. The curves of
`docs/37` start at 0.03 weeks. This is a floating-point effect and not
a property of the model (computed, docs/37 Section 5.1).

#### 3.4.3 Power as a function of the coupling gap

Power depends on the coupling profile only through the gap, and under
E9 neither the position of the coupled visits nor their spread matters.
Holding the response structure fixed and setting the off-drug coupling
to $1 - \text{gap}$ gives power as a function of the gap alone.

| Coupling gap | 0 | 0.25 | 0.5 | 0.75 | 1 |
|---|---|---|---|---|---|
| Power, E9 | 0.050 | 0.094 | 0.236 | 0.468 | 0.721 |
| Power, E9b | 0.081 | 0.161 | 0.294 | 0.468 | 0.654 |

Table 12: Closed-form power by coupling gap, Hybrid, $N = 70$,
$c_{bm} = 0.25$ (verified, docs/37 Section 5.4)

The rules are points on this curve. The gap is 1 without carryover and 0
under the step rule at every positive half-life. Under graded coupling
it is 0.991, 0.906, 0.754 and 0.551 at 0.2, 0.5, 1 and 2 weeks
(reproduced). The curve is steepest near gap 1. The first 0.1 of gap
lost lowers power by 0.097, from 0.721 to 0.624, and the last 0.1 lowers
it by 0.007 (verified, docs/37 Section 5.4). Short carryover changes power
by less than 0.01 under graded coupling because the gap barely moves,
and not because the curve is flat there.

The noncentrality is approximately proportional to the gap when
$r_{\Delta B}^2$ is small. The sample size for a given power therefore
scales approximately as $1/\mathcal G^2$ (derived, docs/37 Section 5.4,
with the correction of 2026-10-08).

| $t_{1/2}$ (weeks) | Pooled $\mathcal G$ | Pooled $\beta_{bm:D}$ | $1/\mathcal G^2$ | E9 power, $N = 70$ | $N$ for 80% power, $\rho_{cs} = 0.8$ | Ratio to no carryover |
|---|---|---|---|---|---|---|
| 0.2 | 0.991 | $-0.129$ | 1.02 | 0.712 | 87 | 1.02 |
| 0.5 | 0.906 | $-0.118$ | 1.22 | 0.631 | 104 | 1.22 |
| 1 | 0.754 | $-0.098$ | 1.76 | 0.473 | 151 | 1.78 |
| 2 | 0.551 | $-0.072$ | 3.30 | 0.278 | 285 | 3.35 |

Table 13: Gap, slope, approximate sample-size factor and stored sample
sizes under graded coupling. Columns 2 to 5 are docs/76 Table 5. Column
6 is inspected from `table4-gradual.csv`, with 85 at no carryover

The stored sample sizes agree with the approximation to within 0.05 in
the ratio. A trial planned with $N = 70$ without carryover needs about
$70 \times 1.76 \approx 123$ for the same power at a one-week half-life
by the approximation (docs/76 Section 9). The stored 80% power sample
sizes in column 6 are for 80% power and not for 0.721, so the two
quantities are not the same. They agree in ratio only.

#### 3.4.4 Effect size and the feasible region

Closed-form power was also computed on the grid
$c_{bm} \in \{0, 0.1, 0.2, 0.3\}$ against the six half-lives, one
panel per rule. Cells at or above the ceiling are not evaluated, because
no joint distribution exists there. Four results follow (verified,
docs/37 Section 5.5).

- Under the step rule every column after the first is at the test size
  for E9 and between 0.05 and 0.10 for E9b, however large $c_{bm}$. The
  ceiling of 0.893 admits $c_{bm} = 0.3$ at positive half-lives, and
  the coupling carries no signal. E9b at $c_{bm} = 0.3$ gives 0.09 to
  0.10. The published results report 0.12 and 0.10 at half-lives of 0.1
  and 0.2 weeks.
- Under graded coupling the ceiling rises from 0.256 to 0.369, so
  $c_{bm} = 0.3$ becomes feasible from a half-life of one week. Power at
  $c_{bm} = 0.3$ and one week is 0.63. Power at $c_{bm} = 0.2$ without
  carryover is 0.52. The comparison is across effect sizes and is not a
  gain from carryover.
- Under mean moderation every cell is feasible. Power at
  $\beta_{bm} = 0.3$ is 0.83 for E9.
- Under decayed mean moderation at $\beta_{bm} = 0.3$ the power is
  0.83, 0.83, 0.82, 0.75, 0.60 and 0.37 across the six half-lives.

Power at zero strength is the test size 0.05 in every cell.

#### 3.4.5 Other designs

Each path has its own contrast weights and coupling pattern, so the
framework needs no change for other designs. The next table gives E9
power for the single-cycle crossover (CO), the proposed two-cycle
crossover and the Hybrid design. The values are from the stored output
of `89-gradual-onset-tables.R` and agree with `docs/37` and `docs/81`
Section 6H where those report them (inspected).

| Design | Rule | 0 | 0.2 | 0.5 | 1 | 2 |
|---|---|---|---|---|---|---|
| CO | Step | 0.622 | 0.199 | 0.198 | 0.192 | 0.178 |
| CO | Graded | 0.622 | 0.622 | 0.615 | 0.578 | 0.480 |
| CO | Mean shift on drug | 0.590 | 0.590 | 0.588 | 0.572 | 0.531 |
| Two-cycle | Step | 0.738 | 0.096 | 0.096 | 0.095 | 0.093 |
| Two-cycle | Graded | 0.738 | 0.738 | 0.726 | 0.655 | 0.488 |
| Two-cycle | Mean shift on drug | 0.698 | 0.698 | 0.696 | 0.689 | 0.673 |
| Hybrid | Step | 0.721 | 0.050 | 0.050 | 0.050 | 0.050 |
| Hybrid | Graded | 0.721 | 0.712 | 0.631 | 0.473 | 0.278 |
| Hybrid | Mean shift on drug | 0.681 | 0.682 | 0.682 | 0.682 | 0.682 |

Table 14: E9 closed-form power by design, rule and half-life (weeks),
compound symmetry, $N = 70$, $c_{bm} = 0.25$ (inspected, stored output)

The OL+BDC design behaves like Hybrid, because every off-drug visit
follows an exposure. Under graded coupling its power is 0.598, 0.597,
0.586, 0.477, 0.305 and 0.157 at 0, 0.1, 0.2, 0.5, 1 and 2 weeks. It
falls faster than in Hybrid. Its off-drug visits come sooner after
discontinuation (verified, docs/37 Section 5.7).

CO differs in one respect. Its placebo-first path has off-drug visits
before any exposure, so their coupling is zero at every half-life. That
path keeps the full slope $-0.1302$ under every rule. Under the step
rule the pooled E9 slope in CO is $-0.065$ and the E9b slope is
$-0.078$. The published mixed model gave $-0.075$ to $-0.082$ in
simulation (verified, docs/37 Section 5.7). The residual power in the
two-cycle design under the step rule, 0.096, also comes from the
pre-exposure block of the placebo-first sequence (verified, docs/81
Section 6H). The two-cycle schedule is a proposal of `docs/81` and its
paths were not read in code for this document (unverified).

E9 in CO also suffers a period effect. The common intercept assumes the two
sequences share a mean contrast, and they do not. The path-mean term is 19.5
and the within-path variance of the contrast is 35.9. The term is 54% of the
within-path variance and 35% of the total variance $19.5 + 35.9$ (docs/96
Section 1.7, CM line 4623). The next table removes the term, as a
path-specific intercept would (closed form, not simulated).

| CO, E9 | 0 | 0.1 | 1 | 2 |
|---|---|---|---|---|
| Step, as specified | 0.622 | 0.199 | 0.192 | 0.178 |
| Step, path term removed | 0.817 | 0.283 | 0.283 | 0.283 |
| Graded, as specified | 0.622 | 0.622 | 0.578 | 0.480 |
| Graded, path term removed | 0.817 | 0.817 | 0.794 | 0.737 |
| Mean moderation, as specified | 0.590 | 0.590 | 0.572 | 0.531 |
| Mean moderation, path term removed | 0.771 | 0.771 | 0.771 | 0.771 |

Table 15: CO design E9 power by rule and half-life, with and without the
path-mean term (verified, docs/37 Section 5.7)

With the term removed, CO shows the three behaviors of the Hybrid design. The
published mixed model does not suffer the period effect, because its time term
absorbs the trend. A Monte Carlo of that model used 1,000 replicates per cell.
It gave power 0.740 under mean moderation for the 35/35 crossover, against
0.582 for E9 on the same replicates (verified, docs/37 Section 5.7). The CO
rows of Tables 10 to 14 therefore describe E9 without a time adjustment, and
not the crossover design under an adjusted analysis.

#### 3.4.6 What a fading memory does to power

The factor-by-time decomposition shows why the AR(1) constructs cut power.
Under compound symmetry the person-level term is constant across visits, so a
contrast whose weights sum to zero cancels it. Under AR(1) there is no
constant component to cancel. The correlation between visits decays with their
separation. It is 0.8 at one week, 0.57 at 2.5 weeks and 0.33 at five weeks. A
contrast between visits weeks apart therefore keeps most of each factor's
variance. The slope is the same under every construct, so the comparison is at
an identical interaction.

| Design | Compound symmetry | `covar`, $\rho = 0.8$ | Separable, $\rho = 0.8$ |
|---|---|---|---|
| Hybrid | 44.6 | 121.5 | 117.9 |
| OL+BDC | 58.4 | 186.0 | 188.3 |
| CO | 35.9 | 201.7 | 212.9 |

Table 16: Mean E9 contrast variance by design and construct (verified,
docs/37 Section 5.8)

The variance is 2.6 to 2.7 times larger in Hybrid and up to 5.9 times
larger in CO. The next table gives the power that results.

| Design | Construct | Step, 0 / any positive | Graded, 0 / 0.5 / 1 / 2 | Mean moderation |
|---|---|---|---|---|
| Hybrid | Compound symmetry | 0.721 / 0.050 | 0.721 / 0.631 / 0.473 / 0.278 | 0.681 |
| Hybrid | `covar` | 0.326 / 0.050 | 0.326 / 0.276 / 0.205 / 0.130 | 0.317 |
| Hybrid | Separable | 0.335 / 0.050 | 0.335 / 0.283 / 0.210 / 0.133 | 0.325 |
| OL+BDC | Compound symmetry | 0.598 / 0.050 | 0.598 / 0.477 / 0.305 / 0.157 | 0.568 |
| OL+BDC | `covar` | 0.229 / 0.050 | 0.229 / 0.183 / 0.127 / 0.082 | 0.225 |
| OL+BDC | Separable | 0.226 / 0.050 | 0.226 / 0.181 / 0.126 / 0.082 | 0.222 |
| CO | Compound symmetry | 0.622 / 0.199 | 0.622 / 0.615 / 0.578 / 0.480 | 0.590 to 0.531 |
| CO | `covar` | 0.199 / 0.086 | 0.199 / 0.198 / 0.189 / 0.168 | 0.196 to 0.191 |
| CO | Separable | 0.192 / 0.084 | 0.192 / 0.190 / 0.182 / 0.163 | 0.189 to 0.184 |

Table 17: E9 closed-form power by design, construct and rule at
strength 0.25 (verified, docs/37 Section 5.8). The `covar` and separable
rows use $\rho = 0.8$

The shape of the dependence on the half-life is the same under every
construct. Separability changes power by at most 0.009 relative to
`covar` in this table. Its effect is on feasibility.

The same slope also gives different power under covariance and mean
moderation. Under covariance moderation the biomarker explains part of
the variance that the contrast already has, so the residual variance is
$\mathrm{Var}(\Delta) - \beta^2\sigma_{bm}^2$. Under mean moderation the
shift adds variance and the biomarker then explains exactly the part it
added, so the residual variance stays at $\mathrm{Var}(\Delta)$.

| Scenario | $\mathrm{Var}(\Delta)$ | Slope $\times\,\sigma_{bm}$ | Residual variance | $\mathrm{Cor}(\Delta, B)$ |
|---|---|---|---|---|
| A. No carryover | 44.13 | $-2.00$ | 40.13 | $-0.301$ |
| B. Step rule, 0.1 week | 44.13 | 0 | 44.13 | 0 |
| C. Graded, 1 week | 44.13 | $-1.46$ | 42.01 | $-0.219$ |
| D. Mean shift, 1 week | 48.13 | $-2.00$ | 44.13 | $-0.288$ |

Table 18: Variance of the E9 contrast on Hybrid path 1 (docs/76
Table 6, compound symmetry)

Scenarios A and D have the same expected slope. The residual variance in
A is 4 points smaller, which is the whole reason that covariance
moderation gives power 0.721 against 0.682 at the same slope (derived,
docs/76 Section 11). Equal expected slopes therefore do not mean equal
power across ways of generating the data.

The two estimands in the stored output of `docs/81` Section 6J are
worth stating together. The interaction target is
$-c_{bm}\sigma_{BR}/\sigma_B$ times the mean coupling over the on-drug
visits. Because the on-drug coupling is $c_{bm}$ under every rule, the
target is $-0.1302$ at $c_{bm} = 0.25$ in all 216 stored cells
(verified, docs/81 Section 6J). The coupling rule changes what the
estimator returns and not the target. Under the step rule the expected E9
estimate is $-0.065$ in CO, $-0.033$ in the two-cycle design and 0.000
in Hybrid. These are biases toward zero of 50%, 75% and 100% (verified,
docs/81 Section 6J).

### 3.5 Checks against simulation

#### 3.5.1 Direct Monte Carlo

We checked the closed form against direct simulation of the statistic
from the published construct, with 5,000 simulated trials of 70
patients per cell. The MCSE is about 0.007 on power and 0.0007 on the
mean slope. The full validation covers 283 cells and 566
cell-variants, each analyzed with E9 and E9b (verified, docs/37
Section 6).

| Block | Cell-variants | Largest $\lvert z\rvert$ | Mean $z$ | Beyond 2 SE | Largest mean difference |
|---|---|---|---|---|---|
| Hybrid, compound symmetry, strength 0.25, four rules | 48 | 2.37 | 0.00 | 2 | 0.0014 |
| Hybrid, compound symmetry, strengths 0.1, 0.2, 0.3 | 134 | 2.45 | $-0.21$ | 2 | 0.0018 |
| Hybrid, AR(1) constructs | 96 | 2.18 | 0.00 | 2 | 0.0027 |
| OL+BDC, three constructs | 144 | 2.83 | 0.05 | 6 | 0.0038 |
| CO, three constructs | 144 | 2.44 | $-0.09$ | 4 | 0.0044 |

Table 19: Closed-form against Monte Carlo agreement by validation block,
as reported in docs/37 Section 6 before the Monte Carlo file was
overwritten (verified, docs/37 Section 6). The block rows do not
reproduce from the file now on disk

Here $z$ is the simulated minus closed-form power in binomial standard
errors. In the docs/37 version, 16 of 566 cell-variants, 2.8%, lie
beyond 2 SE, against about 5% expected by chance, with deviations of
both signs. The largest $\lvert z\rvert$ is 2.83. Deviations near the
ceiling, at graded coupling with $c_{bm} = 0.3$ and one week, are under
0.6 SE.

The file `e9-closed-form-vs-mc.csv` named in Section 6 is not that
version. A rerun of the driver with the general builder on 2026-12-03
redrew every cell and overwrote it (docs/81 Section 6I). The stored file
has 17 cell-variants beyond 2 SE, a largest $\lvert z\rvert$ of 3.27 and
a largest power change of 0.018, against about 26 expected by chance.
Its blocks differ from Table 19. OL+BDC has a largest $\lvert z\rvert$ of
2.44 with 2 beyond 2 SE. Hybrid AR(1) has 3.27 with 2. CO has 2.39 with
6. Hybrid compound symmetry at strength 0.25 has 2.26 with 1, and the Hybrid
   compound-symmetry heatmap block has 2.73 with 6 (inspected, the referee
   tabulation of the stored file). A second copy in `e9-gxn1/` has 20 beyond 2
   SE and a largest $\lvert z\rvert$ of 3.16 (inspected). We do not choose
   between the docs/37 and the stored block values. The closed form and the
   Monte Carlo share one matrix builder, so their agreement checks the algebra
   and does not check the data-generating process (docs/81 Section 6E).

#### 3.5.2 The published mixed model

The statistic E9b reproduces the mean estimates of the published
`lmer` analysis, with 500 replicates per cell, to within 0.004. The
standard deviations agree to within 0.003. In the Hybrid design power
agrees to within 0.034 in nine of ten cells. The exception is mean
moderation at a half-life of 0.1, where `lmer` gives 0.672 against 0.619.
The MCSE of the `lmer` power is about 0.02, so the difference is about
2.6 MCSE. Under
mean moderation the mixed model is ahead in every cell, 0.63 to 0.67
against 0.62 (verified, docs/37 Section 6). We did not test the reason.

In OL+BDC the mixed model's power is higher than E9b although the SDs
agree. That pattern, equal variability with more rejections, points to
an anticonservative mixed-model test. It is consistent with the
elevated Type I error of 0.06 to 0.11 reported in `docs/36` under
compound symmetry, which we have not read (inferred, docs/37 Section 6).
In CO the mixed model is more efficient because its time term absorbs
the period effect.

Other sources report a different size of gap. `docs/81` Section 6G found that
the closed form gave lower power than the mixed model in 29 of 30 cells. The
gap was 0.06 on average and 0.14 at most. The MCSE was about 0.02. Section 6H
found a mean difference of $+0.03$ against a random-intercept `nlme` fit with
300 replicates and an MCSE of about 0.03. The sources use different fitting
routines. We report all three and do not reconcile them (Section 8).

#### 3.5.3 Single paths against the published allocation

The published code assigns patients to paths in fixed numbers. We
compared that allocation with all 70 patients on one path. The
comparison has 72 cells with 1,000 replicates each, analyzed with
`lmer`, `lmer` plus a path effect and E9. None of the 72,000 fits failed
(verified, docs/37 Section 6).
The MCSE of each power is at most 0.016. Simulated E9 power lies within
2.61 SE of the closed form in all 72 cells, with 1 beyond 2. In Hybrid
the mixture of paths does not affect power. The mixed allocation lies
within 0.038 of every single path under `lmer`. In CO the E9 power under
mixing is 0.18 to 0.25 below the weaker sequence alone where neither
sequence sits at the step floor, and the `lmer` power is not. A fixed
path effect changes `lmer` power by at most 0.002. The annex gives the
tables.

These results concern a process in which the biomarker is associated
only with the drug response. A biomarker associated with the natural
course or the placebo response would confound a single-path estimate
with a biomarker-by-time effect, and path randomization guards against
that. The comparison does not cover that role.

### 3.6 The gradual-onset rule and the choice of closed form

This section states decision 10 and does not settle it. Decision 4,
the gradual-onset rule, blocks decision 10 and is also open.

#### 3.6.1 The two closed forms

Section 3.4 reports the closed form of `docs/37`. In it the coupling is
$g_t = 1$ at every on-drug visit and $2^{-t_{sd}/t_{1/2}}$ off drug.
The peak correlation is $c_{bm}$ at every on-drug visit, including the
first weeks of titration when the mean drug response is small.

`docs/92` item 22 proposes a rule that lets the biomarker scale the
amplitude of the drug response. The interaction then follows the mean
curve of the response. It is small early in titration, largest at the
plateau and declines with carryover on one curve. The rule has two
encodings. In the mean-shift encoding the shift is proportional to the
mean curve, averaged to the nominal strength over the on-drug visits. In
the correlation encoding the correlation is the nominal strength times
the mean curve divided by its largest value over the whole design, so
the peak correlation equals $c_{bm}$. The correlation encoding is the
encoding of paper 01. We did not read `docs/91` or `docs/93`, where the
rule is specified. We took its description from `docs/92` and from the
header of `89-gradual-onset-tables.R`.

`docs/92` states two closed-form values for the correlation encoding in
the Hybrid design at $N = 70$ and $c_{bm} = 0.25$. They are 0.427 with no
carryover and 0.110 at two weeks, against 0.721 and 0.278 under the
rule of `docs/37`. The text of `docs/92` does not name the covariance
construct. The stored output of `89-gradual-onset-tables.R` has
`gradual_cov` values of 0.427 and 0.110 for Hybrid, E9, under compound
symmetry. We therefore infer that the `docs/92` values are those stored
values, from the match in both numbers.

#### 3.6.2 Side by side

| $t_{1/2}$ (weeks) | docs/37 rule, graded | docs/92 correlation encoding, stored `gradual_cov` | docs/92 mean-shift encoding, stored `gradual` | Mean shift on drug, stored |
|---|---|---|---|---|
| 0 | 0.721 | 0.427 | 0.681 | 0.681 |
| 0.1 | 0.721 | 0.427 | 0.681 | 0.681 |
| 0.2 | 0.712 | 0.418 | 0.670 | 0.682 |
| 0.5 | 0.631 | 0.338 | 0.566 | 0.682 |
| 1 | 0.473 | 0.217 | 0.373 | 0.682 |
| 2 | 0.278 | 0.110 | 0.170 | 0.682 |

Table 20: E9 closed-form power in the Hybrid design, compound symmetry,
$N = 70$, $c_{bm} = 0.25$ (docs/37 Table 5.0 and inspected, stored
`table1-gradual.csv`). Closed form, no MCSE

The same stored file gives the sample size for 80% power.

| $t_{1/2}$ (weeks) | 0 | 0.2 | 0.5 | 1 | 2 |
|---|---|---|---|---|---|
| Compound symmetry, graded | 85 | 87 | 104 | 151 | 285 |
| Compound symmetry, gradual correlation encoding | 171 | 176 | 226 | 387 | 1,040 |
| Compound symmetry, gradual mean shift | 93 | 95 | 120 | 201 | 530 |
| Separable, graded | 229 | 233 | 279 | 404 | 760 |
| Separable, gradual correlation encoding | 456 | 469 | 603 | 1,028 | 2,754 |
| Separable, gradual mean shift | 237 | 243 | 310 | 524 | 1,394 |

Table 21: Sample size for 80% power under graded and gradual rules,
Hybrid, E9 (inspected, stored `table4-gradual.csv`). The step rule has no
finite sample size at positive half-lives

The two closed forms differ because the correlation is at its nominal
value only at the peak under the second rule. The average strength
during exposure is therefore lower. `docs/92` states that this has not
been isolated from the effect of carryover.

We state the two sides of decision 10 without choosing.

- A document that reports the closed form of `docs/37` reports values that the
  compendium and `docs/37`, `63` and `76` already carry. They are exact for
  the construct and rule stated. They do not describe the rule that paper 01
  now proposes, and `docs/92` states that the mean-shift rows of Tables 1 and
  4 of paper 01 under the gradual rule are provisional.
- A document that reports the gradual-onset closed form reports the
  rule that paper 01 will use if decision 4 goes that way. Its values
  are provisional until decision 4 is made, the tables are recomputed,
  and the construct of the `docs/92` values is confirmed by its authors.

Sections 3.1 to 3.5 are written so that they stand under either
choice. Their rule is the graded rule of `docs/37`, and Table 20 shows
the other beside it.

### 3.7 Treatment effect

`docs/81` Section 6H computed the closed-form power and bias of the paired
contrast as an estimator of the treatment effect, for three designs. The
treatment effect is the allocation-weighted mean drug response over on-drug
visits. It is 6.70 in the single cycle, 3.88 in the two cycle and 7.23 in the
Hybrid design. docs/81 Section 6H describes this target as the writer's
definition and not paper 04's estimand. Section 6J later adopted it as the
estimand of its tables. The power cells use a one-sample paired contrast and a
random-intercept mixed model without expectancy terms. D2 holds the bias
numbers. We keep the power numbers here because they belong with the closed
form.

| Design | Bias relative to target at 1 week | Power at 2 weeks | Size, contrast test |
|---|---|---|---|
| Single cycle | 4% | 1.00 | 0.016 |
| Two cycle | 12% | 0.91 | 0.032 |
| Hybrid | 51% | 0.54 | 0.356 under compound symmetry, 0.165 separable |

Table 22: Treatment-effect results of `docs/81` Section 6H, compound
symmetry, anchored carryover. Closed form, with Monte Carlo agreement in
140 of 144 cells at 5,000 replicates (verified, docs/81 Section 6H)

Size here is the rejection rate with no drug effect. The size does not
depend on the half-life. The conservative size in the crossover designs
arises because the path means differ with fixed allocation. The excess
in Hybrid arises because the mean of the contrast is nonzero under the
null, from natural history. The first version of the power formula was
wrong and was corrected before these values were used (docs/81 Section
6H). The recommended analysis with an expectancy term was not run.

## 4. Limitations

We state each limitation where it applies. This section collects them.

1. The closed-form power values are for the published compound-symmetry
   construct unless a row states otherwise. Table 17 gives the
   AR(1) constructs at $\rho = 0.8$ only. No table covers the refined
   process at $\rho = 0.7$ with $c_1 = 0.2$, which is the process of
   paper 01 (docs/96 Section 1.7). The gradual-onset values of Table 20
   are for compound symmetry only.
2. The closed form is exact for the paired-difference statistic E9 and
   for E9b. It is not exact for the `lmer` model, the recommended
   analysis F1 or the CR2 inference (docs/81 Section 6G). Section 3.5.2
   gives the agreement.
3. The CO rows describe E9 without a time adjustment (Section 3.4.5).
4. One sample size, $N = 70$, and one strength, 0.25, underlie most
   tables. The structure of the results does not depend on these
   choices and the numbers do (docs/37 Section 8).
5. The pooled power uses a first-order approximation for the differences
   among path means and slopes. Monotonicity of the pooled statistic in
   the half-life is checked on a grid and is not proved.
6. The ceilings were computed for a common $\rho$ across the three
   factors. Unequal values reintroduce a dependence on loop order in the
   package, and the package refuses the unequal-$\rho$ configuration
   under `stopOnNonPD = TRUE` (inspected, docs/81 Section 6I).
7. Two-component data-generating processes have different ceiling
   constants. The numbers here assume all three components (docs/34
   Section 8).
8. The effect of the white-noise term of `covar` on test calibration has
   not been measured. The claim in `docs/35` Section 7 that the
   `corCAR1` miscalibration of paper 10 may come from that term is a
   hypothesis.
9. The ceiling bounds feasibility. It says nothing about Monte Carlo
   behavior of near-singular matrices near the boundary (docs/34
   Section 8).
10. We did not rerun any simulation. The ledger values in Tables 5 and 6
    are reproduced by closed-form matrix computations. All power values
    carry the label of the source.

## 5. Mathematical annex

### 5.1 Where CM supplies the mathematics

| Topic | CM section or subsection |
|---|---|
| Joint correlation matrix, exact ceiling | 'Validity of covariance binding: the coupling ceiling'; 'The joint correlation matrix and the exact ceiling' |
| Published compound-symmetry construct | 'The published compound-symmetry construct' |
| Separable covariance, factorized ceiling, per-step contributions | 'The separable response covariance'; 'The factorized ceiling and the per-step costs' |
| Ceilings by construct and by $\rho$ | 'Ceilings by serial correlation and by cross-component form'; 'Ceilings at the package value'; 'Ceilings at the published $\rho = 0.8$' |
| `covar` spectrum and spacing condition | 'The `covar` spectrum, a spacing condition' |
| Outcome covariance, random intercept plus AR(1) | 'The outcome covariance: a random intercept plus AR(1)' |
| Generalized ceiling, prognostic and baseline couplings | 'The generalized ceiling with prognostic and baseline couplings' |
| Silent repair | 'Silent repair, and why the generator must stop' |
| E9 and E9b moments | 'The paired-difference statistics E9 and E9b, and their moments' |
| Power through the gap, step, graded, anchored against compounding | 'Power through the coupling gap'; 'Step coupling'; 'Graded coupling'; 'Anchored versus compounding means in the closed form' |
| Further moments, power by strength, other designs | 'Further moments of the paired-difference statistic'; 'Power by interaction strength'; 'Other designs' |
| AR(1) factor-by-time decomposition | 'AR(1) response structures: the factor-by-time decomposition' |
| Validation of the closed form | 'Validation of the closed form' |

Table 23: Locations in CM of the formulas that this document cites

### 5.2 What CM lacks

CM has none of the following, so this document keeps them.

The first is the boundary of one coupling given the others. With
couplings $c = (c_{bm}, c_{pb}, c_{tv}, c_{bl})$ and patterns
$(g, p, q, b)$, the matrix $A_{jk} = x_j^{\top} R_0^{-1} x_k$ gives the
condition $c^{\top} A c < 1$. Fixing all couplings but $c_{pb}$ gives the
quadratic

$$
A_{pp}\,c_{pb}^2 + 2\Bigl(\sum_{k \neq p} A_{pk} c_k\Bigr) c_{pb}
+ \Bigl(\sum_{j,k \neq p} c_j A_{jk} c_k - 1\Bigr) = 0 .
$$

Its positive root is the ceiling. A negative discriminant means the fixed
couplings are already infeasible. Take path 1 of the paper 02 configuration,
in the order $(g, p, q, b)$. The diagonal of $A$ is 3.725, 3.797, 3.797 and 1.
The off-diagonals are $A_{gp} = A_{gq} = -0.400$ and $A_{pq} = -0.633$, with
zeros elsewhere (verified, docs/65 Section 5). Each closed-form ceiling was
checked against the smallest eigenvalue of the full matrix in 14 cases. The
eigenvalue was positive at 0.999 times the ceiling and negative at 1.001 times
it (verified, docs/65 Section 4.4).

The second is the refined-process ceiling at half-lives above zero.
Table 6 gives the values. They come from the factorized separable
ceiling with the graded coupling pattern. We reproduced them by building
the full matrix, as the script of Section 6 does.

The third is the code change that turns the published step rule into
graded coupling. The published lines 131 to 138 of `R/generateData.R`
at `58b32a9` are replaced by the following block.

```r
  for(p in 1:nP){
    n1<-paste(trialdesign$timeptname[p],"br",sep=".")
    if(d[p]$tod>0){
      g<-1
    }else if(d[p]$tsd>0 && modelparam$carryover_t1half>0){
      g<-(1/2)^(d[p]$tsd/modelparam$carryover_t1half)
    }else{
      g<-0
    }
    correlations[n1,'bm']<-modelparam$c.bm*g
    correlations['bm',n1]<-modelparam$c.bm*g
  }
```

The block sets $g_t = 1$ on drug, the decay weight off drug after
exposure, and 0 before exposure. A rule written as 'coupling equals the
decay weight', with the weight defined as 1 at $t_{sd} = 0$, would give
pre-exposure visits full coupling (docs/37 Appendix A). We checked the
change on the published pipeline, with both versions loaded at the
published Hybrid design, $N = 70$, $c_{bm} = 0.25$, no censoring, 500
replicates per cell and one seed per half-life.

| $t_{1/2}$ | Published mean | Graded mean | Published power | Graded power |
|---|---|---|---|---|
| 0 | $-0.131$ | $-0.131$ | 0.668 | 0.668 |
| 0.1 | $-0.028$ | $-0.129$ | 0.126 | 0.638 |
| 0.2 | $-0.029$ | $-0.131$ | 0.092 | 0.656 |
| 1 | $-0.033$ | $-0.107$ | 0.094 | 0.462 |

Table 24: Published against graded-patch `58b32a9` code, mean estimate
and power (verified, docs/37 Appendix A, `14-graded-patch-58b32a9.R`).
MCSE of power at most 0.022

The two versions coincide without carryover, as they must. The power of 0.126
at 0.1 weeks, from 500 replicates per cell, differs by 0.046 from the 0.080 of
an independent reconstruction. That reconstruction is the step-rule `lmer`
cell of `docs/37` Section 6, also 500 replicates per cell, with anchored
carryover and other seeds (inspected). The difference is about 2.4 combined
MCSE, which `docs/37` calls larger than expected. Two other comparators for
the same cell exist. One is 0.076 from 250 replicates per cell with other
seeds, at about 2.2 combined standard errors (`docs/51` Feature 5, quoted via
D3). The other is 0.078 from 500 replicates (D2, `docs/53` Section 8.3, quoted
via D2). D2 lists the discrepancy as an open item and D3 open item 8 lists all
three comparators. We do not choose among them.

The fourth is the single-path comparison of Section 3.5.3. The two
tables give power with 1,000 replicates per cell. 'Mix' is the published
allocation. 'One path' is the range over single paths.

| Rule | $t_{1/2}$ | `lmer` mix | `lmer` one path | E9 MC mix | Closed mix | Closed one path |
|---|---|---|---|---|---|---|
| Step | 0 | 0.677 | 0.659 to 0.681 | 0.722 | 0.721 | 0.717 to 0.726 |
| Step | 1 | 0.097 | 0.076 to 0.095 | 0.056 | 0.050 | 0.050 |
| Step | 2 | 0.081 | 0.071 to 0.099 | 0.057 | 0.050 | 0.050 |
| Graded | 0 | 0.682 | 0.644 to 0.673 | 0.742 | 0.721 | 0.717 to 0.726 |
| Graded | 1 | 0.482 | 0.452 to 0.472 | 0.476 | 0.473 | 0.451 to 0.496 |
| Graded | 2 | 0.323 | 0.286 to 0.356 | 0.266 | 0.278 | 0.250 to 0.307 |
| Mean | 0 | 0.642 | 0.636 to 0.668 | 0.679 | 0.681 | 0.678 to 0.686 |
| Mean | 1 | 0.633 | 0.628 to 0.654 | 0.687 | 0.682 | 0.678 to 0.686 |
| Mean | 2 | 0.627 | 0.606 to 0.624 | 0.678 | 0.682 | 0.678 to 0.686 |

Table 25: Hybrid power under the published allocation and single paths
(verified, docs/37 Section 6; the column of E9 Monte Carlo on one path
is omitted)

| Rule | $t_{1/2}$ | `lmer` mix | `lmer` one path | E9 MC mix | Closed mix | Closed one path |
|---|---|---|---|---|---|---|
| Step | 0 | 0.742 | 0.747 to 0.792 | 0.621 | 0.622 | 0.817 |
| Step | 1 | 0.343 | 0.059 to 0.762 | 0.196 | 0.192 | 0.050 to 0.817 |
| Step | 2 | 0.371 | 0.059 to 0.799 | 0.177 | 0.178 | 0.050 to 0.817 |
| Graded | 0 | 0.746 | 0.729 to 0.792 | 0.611 | 0.622 | 0.817 |
| Graded | 1 | 0.716 | 0.708 to 0.787 | 0.585 | 0.578 | 0.769 to 0.817 |
| Graded | 2 | 0.678 | 0.575 to 0.806 | 0.450 | 0.480 | 0.644 to 0.817 |
| Mean | 0 | 0.740 | 0.736 to 0.770 | 0.582 | 0.590 | 0.771 |
| Mean | 1 | 0.738 | 0.725 to 0.778 | 0.554 | 0.572 | 0.771 |
| Mean | 2 | 0.725 | 0.692 to 0.758 | 0.516 | 0.531 | 0.771 |

Table 26: CO power under the published allocation and single paths
(verified, docs/37 Section 6; the E9 Monte Carlo column on one path is
omitted). In CO the step-rule values on one path are 0.046 to 0.811 at
one week and 0.061 to 0.839 at two weeks in the E9 simulation

The fifth is the closed-form power of the treatment-effect statistic. The
estimate $\bar D$ has expected value $\bar m$ and variance
$\sum_p w_p v_p/N$, because the allocation fixes the path means. The
sample variance in the $t$ statistic has expected value
$V = \sum_p w_p[v_p + (m_p - \bar m)^2]$. With $s^2 = \sum_p w_p v_p/V$
the statistic is, to a first approximation, noncentral $t$ with $N - 1$
degrees of freedom and noncentrality $\bar m\sqrt{N}/(s\sqrt{V})$. The
test rejects when $\lvert T_{N-1}\rvert$ exceeds $t_{N-1,1-\alpha/2}/s$
(derived, docs/81 Appendix L). The approximation treats the sample
variance as a scaled chi-square variable. The size at the nominal level
was not checked for designs outside the three of `docs/81` Section 6H.

## 6. Reproduce

Run every script from the repository root. The ceiling and closed-form
scripts are deterministic except where a Monte Carlo column is stated.

| Table | Script | Output file | Run |
|---|---|---|---|
| 1, 18 | `analysis/scripts/quick-sim/hybrid-design-primer/03-band-width-tutorial.R` | `analysis/data/quick-sim/hybrid-design-primer/band-width/` | seeds 7601 to 7604, 5,000 trials |
| 2 | `analysis/scripts/quick-sim/biomarker-scaling/02-free-baseline-check.R` | none stored. The numbers are taken from docs/78 Section 3 | 300 replicates per setting |
| 3, 4 | none, derived | none | none |
| 5, 6 | `analysis/scripts/quick-sim/cbm-ceiling/01-cbm-ceiling.R`, `05-separable-derivations.R` and the check script below | `analysis/data/quick-sim/cbm-ceiling/design.csv`, `path.csv`, `rho.csv`, and `e9-ceilings-designs.csv` for Table 6 | run 2026-10-01 for the first four columns, run 2026-12-12 for the reproduction |
| 7, 8 | `01-cbm-ceiling.R` | `rho.csv`, `design.csv` | 2026-10-07 review |
| 9 | `analysis/scripts/carryover-sensitivity/30-check-prognostic-confound-pd.R` and `31-prognostic-coupling-ceiling.R` | `analysis/data/carryover-sensitivity/g9-prognostic-stress/coupling-ceilings.rds` | seconds, no simulation |
| 10 to 17 | `analysis/scripts/quick-sim/carryover-closed-form/01-e9-closed-form.R --mc-reps 5000 --cores 6` | `analysis/data/quick-sim/carryover-closed-form/` (`e9-closed-form-curves.csv`, `e9-per-path.csv`, `e9-factorization.csv`, `e9-power-vs-gap.csv`) | files dated 2026-12-03, with a copy in `e9-gxn1/` dated 2026-12-04. The closed-form columns agree with the 2026-10-09 anchored rerun to 1e-15. The Monte Carlo columns were redrawn on 2026-12-03 |
| 14 | `analysis/scripts/quick-sim/carryover-closed-form/89-gradual-onset-tables.R` | `.../gradual-onset-tables/table1-gradual.csv` | files dated 2026-12-10 |
| 19 | `01-e9-closed-form.R --mc-reps 5000` | `e9-closed-form-vs-mc.csv`, overwritten 2026-12-03 by the 17-cell redraw. A copy in `e9-gxn1/` | block values of Table 19 are from docs/37 and do not reproduce from the stored file |
| 20, 21 | `89-gradual-onset-tables.R` | `table1-gradual.csv`, `table4-gradual.csv` | files dated 2026-12-10 |
| 22 | `analysis/scripts/quick-sim/carryover-closed-form/30-matrix-cells.R` | `.../matrix-cells/` and `.../matrix-cells-gxn1/` | 5,000 replicates, 300 for the mixed model, 2026-12-03 and 2026-12-04 |
| 24 | `analysis/scripts/quick-sim/hendrickson-problems/14-graded-patch-58b32a9.R --reps 500 --cores 8` | `.../hendrickson-problems/graded-patch/graded-patch-reps500.csv` | 500 replicates |
| 25, 26 | `06-single-path-lme.R` | `summary-reps1000.csv` | as above |

Table 27: Entry points for each table

The checks of this document are in `analysis/scripts/whitepaper-checks/`.
The README of that directory maps each script to its draft.

- `analysis/scripts/whitepaper-checks/d04-ledger-check.R`
  builds the full response matrix for each construct and path, and
  reproduces the ceilings of Tables 5 and 6 and the coupling gaps of
  Section 3.1.
- `analysis/scripts/whitepaper-checks/d04-prog-check.R`
  rechecks the boundary values of Table 9 by arithmetic from the
  hard-coded docs/65 matrix, and rechecks the factor term of Section
  3.3.1 and the spacing thresholds of Section 3.2.1. It does not rebuild
  the matrices from the driver.
- `analysis/scripts/whitepaper-checks/d04-matched2.R`
  reads the stored matched-correlation CSV and subtracts two columns for
  Section 3.1.3. It recomputes nothing.

The first script assumes the visit weeks and drug states of `docs/37`
Section 2 and Section 5.7. It does not call the package. The check of the
two 0.4909 cells in Section 3.3.2 used the same matrix construction and the
same script functions, run once with the path values printed.

## 7. Closing points

1. The coupling ceiling is a property of a construct at a stated
   correlation. Any ceiling should be quoted with both. The ledger of
   Tables 5 and 6 is the single place in the whitepaper set where all
   values are listed.
2. The ceiling is not power. At the same $c_{bm}$ of 0.25, the Hybrid
   design has power 0.721 under compound symmetry and 0.335 under the
   separable construct. Effect sizes across constructs should be
   compared by the slope $\beta_{bm:D}$.
3. Carryover acts on power only through the coupling gap. The step rule makes
   the gap zero at every positive half-life. Graded coupling lowers it
   smoothly. In the Hybrid design it falls to 0.754 at one week and 0.551 at
   two weeks. The sample size for a given power grows roughly as the inverse
   square of the gap.
4. Decisions 4 and 10 were taken on 2026-12-13. The gradual rule is the
   refined process, and the primary closed-form values are 0.427 at no
   carryover and 0.110 at two weeks. The decayed rule, 0.721 and 0.278,
   is the comparison. These are compound-symmetry values and stay
   provisional until the reruns of decisions 5 and 6. The closed form for
   the refined process at $\rho = 0.7$ with $c_1 = 0.2$ is not yet in any
   whitepaper.

## 8. Open items

1. **Which closed form (decision 10, decided 2026-12-13).** The primary
   form is the correlation encoding of `docs/92`. It gives 0.427, 0.418,
   0.338, 0.217 and 0.110 at half-lives of 0, 0.2, 0.5, 1 and 2 weeks in
   the stored output. The comparison is the closed form of `docs/37`,
   which gives 0.721, 0.712, 0.631, 0.473 and 0.278. Table 20 shows them
   side by side. Sections 2 and 3.6 still present the two forms in their
   earlier order. Reordering them is not done.
2. **Gradual-onset rule (decision 4, decided 2026-12-13).** Rule 2 is the
   refined process. The mean-shift and correlation encodings give
   different power and sample size, and the choice between them is not
   recorded as a decision. `docs/91` and `docs/93` were not read for this
   document. Part VI of CM draws on them.
3. **Mean-shift power under the gradual rule.** `docs/92` item 22 reports
   results from 1,000 replicates per cell with the recommended analysis. Power
   is within 0.011 of the current rule up to 0.5 weeks. It is lower by 0.05 at
   one week and 0.09 at two weeks. The current rule in docs/92 is the graded
   (decaying) rule. The stored closed form for the mean-shift encoding gives
   0.566, 0.373 and 0.170 at 0.5, 1 and 2 weeks, against 0.631, 0.473 and
   0.278 for the graded rule. The closed-form differences are 0.065, 0.100 and
   0.108, against the Monte Carlo differences of about 0.011, 0.05 and 0.09.
   The statistics differ, E9 in one and the recommended analysis in the other,
   and we did not reconcile them.
4. **Attribution of the 0.518 ceiling.** `docs/65` attributes the gap
   between 0.480 and 0.518 to a cross-lag constant and a half-life of 0
   in `docs/34`. Our rerun gives 0.4801 at half-life 0 and 0.5182 at 0.5
   with one separable construct. The value 0.480 is in `docs/35` and not
   in `docs/34`, whose `covar` value is 0.456. D4 states the half-life
   explanation. `docs/65` should be corrected.
5. **Closed form against the mixed model.** Three sources give three
   sizes of difference. `docs/37` gives agreement in the Hybrid design
   within 0.034 in nine of ten cells. `docs/81` Section 6G gives lower
   closed-form power in 29 of 30 cells by 0.06 on average. Section 6H gives
   $+0.03$ on average with a different fitting routine.
6. **Contrast variance on paths 3 and 4.** `docs/37` gives 45.03 and
   `docs/76` gives 45.02. The difference is in the second decimal and
   comes from rounding.
7. **Notation in `docs/63`.** `docs/63` writes 'ρ_cs = 0.8' for the
   separable ceiling 0.440. The correlation is $\rho = 0.8$. The
   plan lists the fix.
8. **The `covar` margin of the reference value.** `docs/34` states that
   the reference value 0.45 lies within 0.002 to 0.006 of the `covar`
   ceiling. Under the separable construct the margin is 0.024 in OL+BDC
   and 0.030 in Hybrid at $\rho = 0.7$. We report both and note that the
   first belongs to a construct that paper 01 no longer uses.
9. **Package implementation status.** `docs/35` Section 10 states that
   the separable structure is not implemented in the package. That text
   is from 2026-10-07 and we did not check the code. D3 holds the status.
10. **Two-cycle design.** The paths of the two-cycle design are a
    proposal of `docs/81`. The values in Table 14 are from stored output
    and the schedule was not read.
11. **Paper 01 against paper 15.** The G10 null rate of 0.108 and 0.110
    against 0.038 to 0.062 (decision 7) is outside this document and not
    discussed here.

Sources we did not read in full: `docs/81` outside Sections 6A, 6E to
6J and Appendix L, which is about 80% of the file. `docs/92` outside the
summary and items 19 to 24. `docs/91`, `docs/93`, `docs/36`, `docs/53`,
`docs/55`, `docs/61`, `docs/70` and `docs/74`. The series chapters.

## Number trace

The columns are the table, the source file, the script, the output file,
the run identifier and the evidence regime. 'Not recorded' means that
the source does not give a run identifier or job number. The regime
labels refer to the evidence-regime table of Section 1.4.

| Table | Source | Script | Output file | Run | Regime |
|---|---|---|---|---|---|
| 1 | docs/76 Table 3 | `hybrid-design-primer/03-band-width-tutorial.R` | `band-width/` | seeds 7601 to 7604 | closed-form power, published construct |
| 2 | docs/78 Section 3 | `biomarker-scaling/02-free-baseline-check.R` | none stored, numbers from docs/78 prose | 300 replicates | synthetic data, not the study's process |
| 3, 4 | docs/35 Section 4.7, docs/63 Section 4 | none | none | none | derived |
| 5 | docs/34 Section 4, docs/35 Section 6, docs/37 Section 5.8 | `cbm-ceiling/01-cbm-ceiling.R`; `whitepaper-checks/d04-ledger-check.R` | `design.csv`, `path.csv` | 2026-10-01, reproduced 2026-12-12 | ceilings |
| 6 | docs/34 Section 4, docs/37 Sections 5.5 and 5.8, reproduced | same | `design.csv`, `e9-ceilings-designs.csv` | same | ceilings |
| 7 | docs/34 Section 4.4 | `cbm-ceiling/01-cbm-ceiling.R` | `rho.csv` | 2026-10-07 | ceilings |
| 8 | docs/34 Section 4.7 | `01-cbm-ceiling.R` | not recorded | not recorded | ceilings, repair near boundary |
| 9 | docs/65 Section 5 | `carryover-sensitivity/31-prognostic-coupling-ceiling.R` | `coupling-ceilings.rds` | not recorded | prognostic boundary, paper 02 configuration |
| 10, 11 | docs/37 Section 5 | `carryover-closed-form/01-e9-closed-form.R` | `e9-closed-form-curves.csv` | 2026-12-03, copy in `e9-gxn1/` 2026-12-04 | closed form, anchored, fixed allocation |
| 12 | docs/37 Section 5.4 | `01-e9-closed-form.R` | `e9-power-vs-gap.csv` | same | closed form |
| 13 | docs/76 Table 5; `table4-gradual.csv` | `89-gradual-onset-tables.R` | `gradual-onset-tables/table4-gradual.csv` | files dated 2026-12-10 | closed form, compound symmetry |
| 14 | stored output; docs/37, docs/81 Section 6H | `89-gradual-onset-tables.R` | `table1-gradual.csv` | files dated 2026-12-10 | closed form, anchored |
| 15 | docs/37 Section 5.7 | `01-e9-closed-form.R` | `e9-per-path.csv` | 2026-12-03 | closed form, CO |
| 16, 17 | docs/37 Section 5.8 | `01-e9-closed-form.R` | `e9-factorization.csv`, `e9-closed-form-curves-designs.csv` | same | closed form, AR(1) at 0.8 |
| 18 | docs/76 Table 6 | `03-band-width-tutorial.R` | `band-width/` | seeds 7601 to 7604 | closed form |
| 19 | docs/37 Section 6 (block rows); docs/81 Section 6I (overwrite) | `01-e9-closed-form.R` | `e9-closed-form-vs-mc.csv`, overwritten 2026-12-03, copy in `e9-gxn1/` | 5,000 trials per cell | Monte Carlo, anchored. Block rows do not reproduce from the stored file |
| 20 | docs/37 Table 5.0; `table1-gradual.csv` | `89-gradual-onset-tables.R` | `table1-gradual.csv` | files dated 2026-12-10 | closed form, gradual rule provisional |
| 21 | stored output | `89-gradual-onset-tables.R` | `table4-gradual.csv` | files dated 2026-12-10 | closed form, provisional |
| 22 | docs/81 Section 6H | `carryover-closed-form/30-matrix-cells.R` | `matrix-cells/`, `matrix-cells-gxn1/` | 2026-12-03, 2026-12-04 | closed form with 5,000 trials |
| 23 | none | none | none | none | pointer table |
| 24 | docs/37 Appendix A | `hendrickson-problems/14-graded-patch-58b32a9.R` | `graded-patch-reps500.csv` | 500 replicates | published pipeline, recursive carryover |
| 25, 26 | docs/37 Section 6 | `carryover-closed-form/06-single-path-lme.R` | `single-path-lme/summary-reps1000.csv` | 1,000 replicates, 2026-10-08 | Monte Carlo, anchored |
| 27 | this document | none | none | none | index |
