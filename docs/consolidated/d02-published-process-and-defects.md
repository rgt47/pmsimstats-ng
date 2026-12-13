# D2. The published process and its defects
*2026-12-11 19:20 PST*

Author: pmsimstats team

Status: revised draft. Written from `docs/53`, `docs/55`, `docs/36`,
`docs/37`, `docs/34`, `series/ch03`, `series/ch04` and
`docs/legacy/54` as read on 2026-12-11. It has had a referee pass, a
correction pass and a cross-document audit. It has no second-author
review. Mathematical derivations are cited to the mathematics
compendium (CM) and are not repeated.

## 1. Summary

This document describes the data-generating process of Hendrickson et
al. (2020), which we call the published process. It then states three
defects of its implementation and one revision made in 2024. We give
each result with the document that produced it and with its evidence
label.

We report four findings.

1. The published code couples the biomarker to the drug response at full
   strength at every visit after first exposure whenever the expected
   drug response is nonzero. We call this the step rule. For any
   carryover half-life above zero the coupling is then constant, the
   on-drug minus off-drug contrast of the biomarker slope is exactly
   zero, and power for the interaction is a step function of the
   half-life.
2. Compound symmetry with within-factor correlation 0.8 allows a
   biomarker-response correlation of at most 0.256 in the designs with a
   drug contrast. Both published effect sizes, 0.3 and 0.6, exceed it.
   The published code then repairs the matrix without a message.
3. The carryover recursion multiplies the previous visit's mean by a
   decay factor computed from the cumulative time since discontinuation.
   Elapsed time is counted twice from the second off-drug visit of a run.
   At the half-lives of the published power results the effect on the
   data is below 0.011 points. At a half-life of two weeks it lowers the
   carryover part of the treatment-effect bias by 29%, 17% and 19% in the
   single-cycle, two-cycle and Hybrid designs.
4. The 2024 revision of the upstream repository removes the collapse of
   finding 1 but introduces a scale factor of 2 in the carryover
   exponent and leaves the coupling at visit 1 equal to zero. Its
   coupling rule is correct only while the means compound.

The first two defects share one cause, the step rule. Without carryover
the coupling pattern has an on and off contrast, so the matrix is
invalid. With any carryover the pattern is constant, so the matrix is
valid and the interaction is not identified.

### 1.1 Evidence labels

We use four labels. 'Verified (docs/N)' means the cited document ran the
computation and stored the output, and that we read the document but did
not rerun it. 'Reproduced 2026-12-11' means we reran the computation for
this document. 'Inspected' means we read source code or a commit. 'Derived'
means the result follows from an equation in CM or in the cited document.
Monte Carlo standard errors (MCSE) are given where the source gives them.
Closed-form values are exact and carry no MCSE.

## 2. Provenance

### 2.1 The upstream repository

The upstream repository is `rchendrickson/pmsimstats` on GitHub. Seven
commits matter to this project (inspected, `series/ch03`).

| Commit | Date | Change |
|---|---|---|
| `42ac030` | 2020-02-22 | Initial publication. |
| `58b32a9` | 2020-11-19 | Last commit before publication. Data-generating code identical to `42ac030`. |
| `8609f12` | 2024-05-06 | Edits attributed to Ron Thomas. Adds `scalefactor = 2` and changes the coupling rule. |
| `f70f86d` | 2024-05-06 | Described as 'carryover added'. Touches only `lme_analysis.R`. |
| `f6ee86d` | 2024-05-08 | Index fix in the same-visit cross-factor correlation. One line in `generateData.R`. |
| `325314f` | 2024-05-10 | Changes the index line by whitespace only. Adds the continuous drug indicator $D_{bc}$ in `lme_analysis.R`, with two bugs. |
| `06dac83` | 2024-11-27 | Upstream head, a merge. The two $D_{bc}$ bugs were fixed in `1cbdb39` and `78c8635`. |

Table: Commit history of the upstream repository

The published process is the code at `58b32a9`. A snapshot of its
`R/generateData.R` is archived at
`analysis/data/quick-sim/hendrickson-58b32a9/R/generateData.R`. The
directory `implementations/original/` is not the published code and not
the 2024 head. Its `generateData.R` has no `scalefactor` (inspected, grep
count 0 on 2026-12-12). `docs/legacy/54` Section 7 found that it gates
on `d[p]$onDrug` and uses `c.cfct * rho^tg` for the cross-factor
off-diagonal, and calls it a third variant. The 2024 head is vendored at
`analysis/scripts/quick-sim/hendrickson-original-comparison/vendored-hendrickson-generateData.R`,
which has three uses of `scalefactor` (inspected, same date). The
relationship between `implementations/original/` and the other two
variants has not been studied.

### 2.2 The model

Each participant's score is baseline minus three Gompertz responses
(inspected, `series/ch03`):

$$
Y_{it} = \mathrm{BL}_i - \bigl(TV_{it} + PB_{it} + BR_{it}\bigr),
$$

where $TV$ is the natural course, $PB$ the expectancy response and $BR$
the drug response. The biomarker $B_i$, the baseline and the three
responses at each visit are drawn jointly from one 26-variable
multivariate normal distribution per design path. The interaction is
carried by the correlation of $B_i$ with $BR_{it}$. We call this
covariance moderation. CM defines the model and its moments in the
section on the published compound-symmetry construct.

### 2.3 Published parameters

The next table lists the parameters of the published results (inspected,
`Produce_Publication_Results_1_generate_data.Rmd`, as read in `docs/36`).

| Parameter | Published value |
|---|---|
| Designs | OL, OL+BDC, CO, Hybrid, eight visits over 20 weeks |
| $N$ | 35, 70 |
| $c_{bm}$ | 0, 0.3, 0.6 |
| Carryover half-life $t_{1/2}$ | 0, 0.1, 0.2 weeks |
| Within-factor correlation | $\rho_{cs} = 0.8$ at every lag, for all three responses |
| Cross-factor correlation | $c_1 = 0.2$ at the same visit, $c_\times = 0.1$ otherwise |
| Biomarker-$BR$ correlation | $c_{bm}$ wherever the carryover-adjusted $BR$ mean is nonzero, otherwise 0 |
| Carryover on the $BR$ mean | recursive, with cumulative $t_{sd}$ |
| Positive definiteness | `corpcor::make.positive.definite(sigma, tol = 1e-3)` when the check fails |
| Analysis | `lmer`, random intercept, binary on-drug indicator, test of `bm:Db` |

Table: Parameters of the published simulation

The Hybrid schedule places visits at weeks 4, 8, 9, 10, 11, 12, 16 and
20. All four Hybrid paths and both OL+BDC paths begin on drug. The CO
design has one path that begins on drug and one that begins on placebo.

Each response has its own modified Gompertz curve. The calibration comes
from the package dataset `extracted_rp` (inspected, `series/ch03`).

| Response | `maxr` | `disp` | `rate` (per week) | SD |
|---|---|---|---|---|
| $BR$ | 10.99 | 5 | 0.42 | 8 |
| $TV$ | 6.51 | 5 | 0.35 | 10 |
| $PB$ | 6.51 | 5 | 0.35 | 10 |

Table: Published Gompertz parameters

The $TV$ and $PB$ curves share parameters because no data identify the
expectancy response separately from the natural course. The baseline has
mean 83.07 and SD 18.48 CAPS points. The biomarker has mean 124.33 and SD
15.36 mmHg. The $BR$ curve reaches about 97% of its asymptote by week 12.

We note that this parameter set is specific to the published study. It
must not be confused with the `simcore2026` driver set or with the
unit-test fixture. D1 lists the three sets in one table.

### 2.4 Structural features

The published process has eight features (docs/44 Section 2, as copied
in `series/ch03`).

| Feature | Published process |
|---|---|
| Joint distribution | one 26-variable normal per path |
| Within-component correlation | compound symmetry, $\rho_{cs} = 0.8$ |
| Cross-component correlation | $c_1 = 0.2$ same visit, $c_\times = 0.1$ otherwise |
| Biomarker coupling | step rule |
| Carryover on the $BR$ mean | recursive, cumulative $t_{sd}$ |
| Re-exposure | time on drug restarts at zero |
| Off-drug $BR$ variance | full, SD 8 at every visit |
| Invalid matrices | silently repaired |

Table: Features of the published process

## 3. Defect 1: the step rule

### 3.1 What the code does

Lines 131 to 138 of `R/generateData.R` at `58b32a9` read as follows
(quoted).

```r
131      # correlation with biomarker
132      for(p in 1:nP){
133        n1<-paste(trialdesign$timeptname[p],"br",sep=".")
134        if(means[which(n1==labels)]!=0){
135          correlations[n1,'bm']<-modelparam$c.bm
136          correlations['bm',n1]<-modelparam$c.bm
137        }
138      }
```

The test on line 134 asks whether the expected $BR$ mean at the visit is
nonzero. That mean already includes carryover. For any $t_{1/2} > 0$ it
is positive at every off-drug visit after first exposure. Those visits
therefore receive the full on-drug correlation. In symbols, the coupling
profile is $g_t = \mathbf 1[\mu_{BR,t} \neq 0]$ (inspected, derived,
docs/55 Section 4).

The article states the intent in one sentence. The parameter `c.bm` is
documented as the 'correlation between the biomarker and the biologic
response'. The article does not say what the off-drug coupling should be.
We read the intent as a coupling that fades with the drug response.
Section 8 gives that rule.

### 3.2 The mean is not the defect

One may read the defect as an error in the means, because the test is
written on the means. It is not. At $t_{1/2} = 0.1$ week the drug mean
one week after stopping is 0.0099 points, which is 0.1% of its last
on-drug value of 10.19 (verified, docs/55 Table 3). The defect is that a
quantity of that size switches on a correlation of full strength. The mean
decides whether the visit is coupled. Nothing decides how much.

Correcting the means leaves the switch where it was. The pattern of
nonzero means is identical under the published and the anchored means in
all 40 cases of docs/53 Section 8.2 (verified, docs/55).

Under joint normality the conditional mean of the drug response is

$$
\mathbb E(BR_t \mid B) = \mu_{BR,t} + s^{BR}_t\,(B - \mu_{bm}), \qquad
s^{BR}_t = c_{bm}\, g_t\, \frac{\sigma_{BR}}{\sigma_{bm}}.
$$

Here $s^{BR}_t$ is the number of points by which expected drug response
rises per unit of biomarker (derived). At $c_{bm} = 0.25$ and the
published SDs, $s^{BR}_t = 0.25 \times 8 / 15.36 = 0.130$ at every visit
after first exposure. The value is the same whether the mean drug response
is 10 points or 0.01 (verified, docs/55 Table 3). The drug effect fades.
The biomarker's prediction of it does not.

### 3.3 Consequence for power

With full coupling on and off drug, the coupling gap
$\bar g_{\text{on}} - \bar g_{\text{off}}$ is zero. The slope of the
on-drug minus off-drug contrast on the biomarker is then exactly zero
(derived, docs/37 Section 5.1). Power is a step function of the
half-life. It equals its no-carryover value at $t_{1/2} = 0$ and a
constant at every positive half-life, whether 0.01 week or 10 weeks. For
the paired-difference statistic E9 the constant is the nominal size,
0.050. For E9b it is 0.081, carried by the baseline row alone.

The next table gives closed-form power by coupling rule. The values are exact for
the published compound-symmetry construct and carry no MCSE.

| Rule | Variant | 0 | 0.1 | 0.2 | 0.5 | 1 | 2 |
|---|---|---|---|---|---|---|---|
| Step (published) | E9 | 0.721 | 0.050 | 0.050 | 0.050 | 0.050 | 0.050 |
| Step (published) | E9b | 0.654 | 0.081 | 0.081 | 0.081 | 0.081 | 0.081 |
| Graded | E9 | 0.721 | 0.721 | 0.712 | 0.631 | 0.473 | 0.278 |
| Graded | E9b | 0.654 | 0.653 | 0.647 | 0.586 | 0.472 | 0.327 |
| Mean moderation | E9 | 0.681 | 0.681 | 0.682 | 0.682 | 0.682 | 0.682 |
| Mean moderation | E9b | 0.619 | 0.619 | 0.620 | 0.620 | 0.620 | 0.620 |

Table: Closed-form power by coupling rule and half-life (weeks). Hybrid,
$N = 70$, $c_{bm} = 0.25$, compound symmetry, no dropout (verified,
docs/37 Section 5.1)

We caution that these values belong to the compound-symmetry construct
and to the onset convention of `docs/37`. Under the gradual-onset rule of
`docs/91` and `docs/92` the Hybrid values change. `docs/92` reports 0.427
with no carryover and 0.110 at two weeks, against 0.721 and 0.278 here
(inspected, docs/92). D3 notes that the 0.427 includes the effect of the
design-wide normalization, so the pair is not a clean comparison of two
rules. D4 shows both sets side by side and leaves the choice open
(decision 10). The graded E9b values at half-lives 1 and 2 are 0.472 and
0.327 here and in `docs/37`. `docs/55` gives 0.473 and 0.328.

### 3.4 Consequence in the published code itself

The closed form concerns E9 and E9b. It is not the published mixed model.
Three simulations therefore ran the published `generateData()` and the
published `lme_analysis()` (the `lmer` model with `useDE = FALSE`). Each
used the Hybrid design, $N = 70$, $c_{bm} = 0.25$, no censoring and 500
replicates per cell, with one seed shared by every version at a given
half-life.

| $t_{1/2}$ | Pub. A | Graded A | Pub. B | Graded B | Pub. C | Graded C | 2024 head, C |
|---|---|---|---|---|---|---|---|
| 0 | 0.668 | 0.668 | 0.628 | 0.628 | 0.670 | 0.670 | 0.456 |
| 0.001 | | | | | 0.464 | 0.660 | 0.482 |
| 0.01 | | | | | 0.098 | 0.676 | 0.458 |
| 0.1 | 0.126 | 0.638 | 0.078 | 0.658 | 0.100 | 0.656 | 0.464 |
| 0.2 | 0.092 | 0.656 | 0.082 | 0.670 | | | |
| 1 | 0.094 | 0.462 | 0.088 | 0.486 | 0.076 | 0.448 | 0.368 |
| 2 | | | 0.078 | 0.344 | | | |

Table: Power of the published analysis for the interaction, by version of
the data generator (verified, docs/55 Section 7.3). Run A is
`14-graded-patch-58b32a9.R`, run B is docs/53 Section 8.3 and run C is
`55-power-check.R`. 500 replicates per cell. MCSE at most 0.0224.

We read the table in four points.

- At $t_{1/2} = 0$ the published and graded versions coincide in every
  run. They must, because the matrices and seeds are identical.
- At every practical half-life the published code collapses and the
  graded patch does not. At 0.1 week published power is 0.078 to 0.126
  and graded power is 0.638 to 0.658. At one week the values are 0.076 to
  0.094 against 0.448 to 0.486.
- The transition appears at very small half-lives. At 0.001 week power is
  0.464, between the no-carryover value and the plateau. At 0.01 week it
  is 0.098. The closed form for E9b gives 0.437 and 0.096. Below about
  0.012 week the transition is ragged because of floating-point underflow.
- The three runs differ by up to 0.048 at 0.1 week (0.078 to 0.126). With
  cell-specific MCSEs the combined standard error of runs A and B is about
  0.019, so 0.048 is about 2.5 standard errors (inferred, from the
  referee pass). `docs/37` Appendix A gives 2.4 standard errors for a
  comparable gap. We take 0.078 to 0.126 as the range of published power
  at 0.1 week and do not choose among the runs.

The published saved results show the same pattern. Hybrid power at
$N = 70$ and $c_{bm} = 0.3$ falls from 0.74 to 0.12 at a half-life of 0.1
week (verified, docs/36 Section 5.1). That is a fall of 84% with a residual
carryover of 0.1%.

The step rule also attenuates the estimate. The mean published Hybrid
interaction estimate at $N = 70$ is as follows (verified, docs/36
Section 5.3).

| $c_{bm}$ | $t_{1/2} = 0$ | 0.1 | 0.2 |
|---|---|---|---|
| 0.3 | $-0.151$ | $-0.036$ | $-0.036$ |
| 0.6 | $-0.279$ | $-0.065$ | $-0.081$ |

Table: Mean published Hybrid interaction estimate, $N = 70$

The estimate shrinks by roughly three quarters. The loss of power is
therefore mainly attenuation of the effect and not only inflation of its
standard error.

### 3.5 Designs affected

The collapse is largest in the Hybrid and OL+BDC designs, where every path
begins on drug. The CO design is affected less. Its placebo-first path has
a pre-exposure coupling of zero at every half-life, which preserves part
of the contrast. The OL design has no off-drug visits, so its test does
not rest on a drug contrast (derived, docs/36 Section 5.4).

## 4. Defect 2: the compound-symmetry ceiling and silent repair

### 4.1 The ceiling

Requesting a biomarker-response correlation above a certain value makes
the 26 by 26 matrix indefinite. The largest feasible value is

$$
c_{bm}^{\ast} = \bigl(\tilde g^{\top} M^{-1} \tilde g\bigr)^{-1/2},
$$

where $M$ is the response block and $\tilde g$ is the coupling pattern
over the $BR$ visits, padded with zeros at the $TV$ and $PB$ entries
(derived, CM, section on the coupling ceiling). For the published
construct the ceiling is as follows (verified, docs/36 Section 4.2).

| Design | $t_{1/2} = 0$ | 0.1 | 0.2 |
|---|---|---|---|
| OL | 0.893 | 0.893 | 0.893 |
| OL+BDC | 0.262 | 0.893 | 0.893 |
| CO | 0.256 | 0.256 | 0.256 |
| Hybrid | 0.256 | 0.893 | 0.893 |

Table: Ceiling $c_{bm}^{\ast}$ of the published construct (compound
symmetry, $\rho_{cs} = 0.8$, step rule)

The ceiling is high when the coupling pattern is constant across visits.
This is the case for OL always, and for OL+BDC and Hybrid at any positive
half-life under the step rule. It is low when the pattern has an on and off
contrast. Both published effect sizes exceed 0.256 wherever the low value
applies. The ceiling values of other constructs are in D4, which holds the
single ledger of ceilings. Each ceiling applies to one construct and one
correlation, and should not be quoted without them.

### 4.2 How many matrices fail

The code applies its own check, `corpcor::is.positive.definite()`. Docs/36
counts 40 failures among 162 matrices (verified, docs/36 Section 4.1).

| Design | Matrices | Failures | Where |
|---|---|---|---|
| OL | 18 | 0 | none |
| OL+BDC | 36 | 8 | both paths, $c_{bm} > 0$, $t_{1/2} = 0$ |
| CO | 36 | 16 | both paths at $t_{1/2} = 0$, and the placebo-first path at every half-life |
| Hybrid | 72 | 16 | all four paths, $c_{bm} > 0$, $t_{1/2} = 0$ |
| Total | 162 | 40 | |

Table: Failures of the published check, by design

Every matrix with $c_{bm} = 0$ passes. The response block is positive
definite in every case. Failure always comes from the biomarker row.

The count differs from the '20 of 54' repairs reported in `docs/36`
Section 6.5 for the same code on the Figure 4 grid. The two counts use
different units. The table above has 9 design paths, 3 values of $c_{bm}$
and 3 half-lives, which is 81 matrices. The figure of 162 is twice 81, and
each design total is twice a multiple of the path count. For example, the
Hybrid design has 4 paths, 3 values of $c_{bm}$ and 3 half-lives, which is
36 matrices, and 72 is twice 36. The Figure 4 grid excludes $c_{bm} = 0$
and has 9 paths, 2 values and 3 half-lives, which is 54 matrices. Of these,
20 are repaired. Half of 40 is 20, so the two counts agree if each matrix
is counted once for each of the two sample sizes in the first table
(verified, `docs/36` Section 4.1 states that the counts treat the two
sample sizes separately). We recommend
that readers quote '20 of 54 matrices, 37%' for repairs on the published
grid.

### 4.3 What the repair does

When the check fails, `generateData()` replaces the matrix by a nearby
positive definite one. In the publication code the replacement was silent.
The correlations actually simulated after repair are as follows (verified,
docs/36 Section 4.3).

| $c_{bm}$ specified | On-drug correlation used | Off-drug correlation used | Largest change elsewhere |
|---|---|---|---|
| 0.3 | 0.298 to 0.300 | 0.000 to 0.001 | 0.007 |
| 0.6 | 0.540 to 0.568 | 0.029 to 0.042 | 0.097 |

Table: Correlations simulated after the published repair

At $c_{bm} = 0.3$ the repair is cosmetic. At $c_{bm} = 0.6$ the simulated
effect is materially smaller than specified. Some interaction signal moves
into off-drug visits, and the within-factor and cross-factor correlations
change. The published no-carryover results at $c_{bm} = 0.6$ therefore
describe a process other than the one stated.

The same behavior has a second consequence. A study that reports power at
a coupling above the ceiling without a message cannot be distinguished from
one that reports it correctly. The refined process stops with an error
instead of repairing. Only scripts that study the repair set the option
that permits it (D3).

### 4.4 Repair counts under other constructs

The share of matrices that the published code would repair depends on the
construct. We give the published grid ($c_{bm}$ of 0.3 and 0.6) and the
common grid ($c_{bm}$ of 0.25 and 0.3), one matrix per path, coupling and
half-life (verified, docs/36 Section 6.5).

| Configuration | Published grid | Common grid |
|---|---|---|
| 58b32a9 code | 20 of 54 (37%) | 12 of 90 (13%) |
| AR(1), step rule | 26 of 54 (48%) | 3 of 90 (3%) |
| AR(1), graded, `covar` | 26 of 54 (48%) | 5 of 90 (6%) |
| Separable AR(1), graded | 21 of 54 (39%) | 0 of 90 (0%) |
| Mean moderation, compound symmetry | 0 of 54 | 0 of 90 |
| Mean moderation, separable AR(1) | 0 of 54 | 0 of 90 |

Table: Matrices repaired by the published check, by configuration

Configuration letters used in `docs/36` are given in NOTATION.md. Mean
moderation avoids the problem because the biomarker is uncorrelated with the
responses in the matrix (derived). The separable AR(1) construct reaches zero repairs on the
common grid. It still repairs 21 of 54 on the published grid. We infer that
$c_{bm} = 0.6$ exceeds its ceiling there, which D4 tabulates.

## 5. Defect 3: the compounding carryover recursion

### 5.1 What the code does

The article states that the drug response at the last on-drug visit was
exponentially decayed with a stated half-life. The intended mean at an
off-drug visit is therefore

$$
\mu_{BR,t} = \mu_{\text{last}}\; 2^{-t_{sd,t}/t_{1/2}},
$$

where $\mu_{\text{last}}$ is the mean at the last on-drug visit and
$t_{sd,t}$ is the time since discontinuation. We call this the anchored
form. Lines 83 to 92 of `R/generateData.R` at `58b32a9` compute something
else (quoted).

```r
 83      brmeans<-modgompertz(d$tod,rp$max,rp$disp,rp$rate)
 84      if(nP>1){
 85        for(p in 2:nP){
 86          if(!d[p]$onDrug){
 87            if(d[p]$tsd>0){
 88              brmeans[p]<-brmeans[p]+brmeans[p-1]*
 89                 (1/2)^(d$tsd[p]/modelparam$carryover_t1half)
 90            }
 91          }
 92        }
 93      }
```

Line 88 multiplies the previous visit's expected response by
$2^{-t_{sd}/t_{1/2}}$ with the cumulative $t_{sd}$. The previous value
has already been decayed. Elapsed time is therefore counted again at every
visit. At the $m$-th off-drug visit of a run the mean is

$$
\mu_{\text{last}}\;2^{-(t_{sd,1} + t_{sd,2} + \cdots + t_{sd,m})/t_{1/2}},
$$

and not $\mu_{\text{last}}\,2^{-t_{sd,m}/t_{1/2}}$ (derived, docs/53
Section 1). With equally spaced visits the effective half-life at the
$m$-th visit is $2t_{1/2}/(m+1)$. It is two thirds of the stated value at
the second visit and one half at the third. The code agrees with the
intended formula at every on-drug visit and at the first off-drug visit of
each run. It differs from the second off-drug visit on.

We call this the compounding form. The one-line correction decays by the
increment in $t_{sd}$ since the previous visit. It reproduces the anchored
means to within $1.1 \times 10^{-14}$ in all 40 path and half-life cases
(verified, docs/53 Section 9.3).

### 5.2 Size of the discrepancy in the means

Only the second and later off-drug visits of a run change. The next table gives
the smallest ratio of published to intended mean and the largest shortfall
in points over every off-drug visit of every path (verified, docs/53
Section 8.1).

| Design | $t_{1/2}$ | Smallest ratio | Largest shortfall (points) |
|---|---|---|---|
| Hybrid | 0.1 | $8.7 \times 10^{-19}$ | $9.7 \times 10^{-6}$ |
| Hybrid | 0.2 | $9.3 \times 10^{-10}$ | 0.0096 |
| Hybrid | 0.5 | $2.4 \times 10^{-4}$ | 0.478 |
| Hybrid | 1 | 0.0156 | 1.273 |
| Hybrid | 2 | 0.125 | 2.238 |
| OL+BDC | 0.2 | $3.1 \times 10^{-5}$ | 0.0104 |
| OL+BDC | 1 | 0.125 | 1.370 |
| OL+BDC | 2 | 0.354 | 2.501 |
| CO | 0.5 | $9.3 \times 10^{-10}$ | 0.0096 |
| CO | 1 | $3.1 \times 10^{-5}$ | 0.262 |
| CO | 2 | 0.0055 | 1.044 |

Table: Published against intended off-drug drug-response means (selected
rows of docs/53 Section 8.1)

The ratio can be extreme at short half-lives, but there the intended
carryover is itself almost zero after one week. The shortfall in points
is what reaches the data. It is negligible at the half-lives of the
article's power analyses, 0.1 and 0.2 week. It reaches one to two and a
half CAPS points at half-lives of one to two weeks. The article does not
report those half-lives, but the package accepts them.

On Hybrid path 1 at $t_{1/2} = 1$ week, the mean two weeks after stopping
is 1.273 points where the intended value is 2.547.

### 5.3 Effect on the published power results

The variances and the correlation matrix are unchanged. A paired
simulation of 500 replicates per cell shows no detectable change in power
from correcting the mean alone (verified, docs/53 Section 8.3).

| $t_{1/2}$ | Published | Anchored only | Graded | Graded and anchored |
|---|---|---|---|---|
| 0 | 0.628 | 0.628 | 0.628 | 0.628 |
| 0.1 | 0.078 | 0.078 | 0.658 | 0.658 |
| 0.2 | 0.082 | 0.082 | 0.670 | 0.670 |
| 1 | 0.088 | 0.088 | 0.486 | 0.484 |
| 2 | 0.078 | 0.072 | 0.344 | 0.344 |

Table: Power of the published analysis, Hybrid, $N = 70$,
$c_{bm} = 0.25$, by version of the generator (verified, docs/53 Section
8.3). 500 replicates per cell. MCSE at most 0.0224.

The recursion is the third defect in severity. It is a real
implementation error, but it does not explain the power collapse. The
collapse is a property of the step rule.

### 5.4 Effect on the treatment-effect bias

The recursion matters for a different estimand. The paired on-minus-off
contrast of the symptom reduction estimates a treatment effect that
carryover biases. Under the compounding form the carryover is smaller. We
recomputed this comparison for this document with
`50-matrix-cells-gxn1.R` (reproduced 2026-12-11). The five closed-form
files agreed with the stored files of 2026-12-04 exactly, with a maximum
absolute difference of 0 over 1,260 rows. The Monte Carlo files of the
rerun had not been compared when we wrote this text.

| Design | Anchored | Compounding | Reduction |
|---|---|---|---|
| Single cycle (CO) | $-0.895$ | $-0.637$ | 28.8% |
| Two cycle | $-1.326$ | $-1.099$ | 17.2% |
| Hybrid, carryover part | $-4.282$ | $-3.464$ | 19.1% |
| Hybrid, total bias | $-5.569$ | $-4.751$ | 14.7% |

Table: Treatment-effect bias at a half-life of two weeks, $N = 70$, closed
form (reproduced 2026-12-11 and checked again by the referee pass from
`te-closed-form.csv`, `scenario == 'drug'`, `t_half == 2`). The bias does
not depend on $c_{bm}$. Compound symmetry and separable AR(1) give
identical values, because the contrast does not use the covariance.

The 29%, 17% and 19% quoted in `docs/81` are the reductions in the
carryover part of the bias. The total Hybrid bias also contains the
natural-history part, which carryover does not change, so its reduction is
smaller. These are values of the published process, which uses the
compounding form. The refined process uses the anchored form and does not
produce them. We did not test whether the relative differences depend on
$N$ or $c_{bm}$.

## 6. The common cause and the ceiling reversal

Under the step rule the coupling pattern depends on the half-life as
follows (derived, docs/36 Section 5.4).

| | No carryover | Any carryover |
|---|---|---|
| Coupling pattern, Hybrid and OL+BDC | on and off contrast | constant |
| Matrix at $c_{bm} = 0.3$ and 0.6 | invalid, repaired | valid |
| Interaction identified | yes | no |

Table: Coupling pattern, validity and identification

The rule makes the coupling a discontinuous function of the half-life. Any
positive value, however small, changes the pattern from contrast to
constant. Defect 2 is the cost of the contrast at $t_{1/2} = 0$. Defect 1
is the loss of the contrast at $t_{1/2} > 0$.

A consequence is that the ceiling reverses. Under the step rule with
compound symmetry at $\rho_{cs} = 0.7$ the Hybrid and OL+BDC ceiling is
0.346 without carryover and 0.841 with any carryover (verified, docs/34
Section 4.6). A constant coupling vector aligns with the leading eigenvector of a
compound-symmetric block and raises the feasible value. The ceiling is
higher only because the coupling has stopped carrying a contrast. We make
two qualifications. The reversal does not occur in CO, whose placebo-first
path has pre-exposure zeros at every half-life. The size of the gain also
depends on compound symmetry, since step coupling with an AR(1) block gives
0.519 and not 0.841.

## 7. The 2024 upstream revision

Commit `8609f12` changed two things (inspected, docs/53 Section 4.4 and
docs/55 Section 4.5).

First, it added `scalefactor = 2` to the exponent of the recursion.
```r
brmeans[p]<-brmeans[p]+brmeans[p-1]*
  (1/2)^(scalefactor * d$tsd[p]/modelparam$carryover_t1half)
```

The argument is documented in the code as 'TODO update when understand
what this does?'. Because `generateSimulatedResults()` does not pass it,
the default of 2 applies. At the $m$-th off-drug visit the mean is the
published recursion evaluated at half the stated half-life. The first
off-drug visit of each run is also below the intended value by the factor
$2^{-t_{sd,1}/t_{1/2}}$ (derived).

Second, it replaced the step rule by a ratio rule. Off drug after first
exposure, the correlation is $c_{bm}\,\mu_{BR,t}/\mu_{BR,t-1}$. The
assignment sits inside a block guarded by `if (p > 1)`. Reading the code
(derived, verified in 40 cases to $1.1 \times 10^{-16}$, docs/55) gives
four behaviors.

- On drug from visit 2, $g_t = 1$.
- Off drug after exposure, $g_t$ is the ratio of consecutive means.
  Under the compounding recursion with $s_f = 2$ this equals
  $2^{-2t_{sd,t}/t_{1/2}}$, a graded coupling at half the stated half-life.
- Before exposure, or with $t_{1/2} = 0$, $g_t = 0$.
- At visit 1 the correlation is never assigned and stays zero, even though
  visit 1 is on drug in every Hybrid and OL+BDC path.

The next table compares the three rules on Hybrid path 1 at $t_{1/2} = 1$ week
(verified, docs/55 Section 4.5).

| Visit | On drug | $t_{sd}$ | 58b32a9 (step) | 2024 head (ratio) | Intended (graded) |
|---|---|---|---|---|---|
| OL1 | 1 | 0 | 1 | 0 | 1 |
| OL2 to BD2 | 1 | 0 | 1 | 1 | 1 |
| BD3 | 0 | 1 | 1 | 0.250 | 0.500 |
| BD4 | 0 | 2 | 1 | 0.0625 | 0.250 |
| COd | 1 | 0 | 1 | 1 | 1 |
| COp | 0 | 4 | 1 | 0.0039 | 0.0625 |

Table: Coupling $g_t$ on Hybrid path 1, $t_{1/2} = 1$ week

The 2024 head does not collapse. It loses power at every half-life. Its
power is 0.456 to 0.482 at half-lives up to 0.1 week, against 0.670 for
the published and graded versions without carryover. At one week it is
0.368 against 0.448 for graded coupling (verified, docs/55 Section 7.3,
run C, 500 replicates, MCSE at most 0.0224). The mean interaction estimate
without carryover is $-0.102$ against $-0.131$ for the other two versions.
The closed form gives $-0.101$. Never coupling visit 1 lowers the mean
on-drug coupling to $(n_{\text{on}}-1)/n_{\text{on}}$, which is 0.8 on
Hybrid paths 1 and 2 and 0.75 on paths 3 and 4. Closed-form E9 power falls
from 0.721 to 0.495 as a result.

The ratio rule is correct only while the means compound. If the means are
corrected to the anchored form and the rule is kept, the ratio is a
constant factor per visit. The coupling then falls at the first off-drug
visit and stops falling. On the crossover path with $t_{1/2} = 1$ week and
visits at $t_{sd} = 2.5, 5, 7.5, 10$ weeks, the intended factors are
0.177, 0.031, 0.0055 and 0.0010. The ratio rule on anchored means gives
0.177 at every visit (verified, docs/53 Section 9.5). The two 2024 changes
are therefore entangled. Fixing the recursion alone would leave a
biomarker that stays associated with a drug response that has gone.

The failure count reported for the 2024 commits is 102 of 162 matrices,
or 63.0% (docs/legacy/23, as copied in `series/ch03`), against 40 of 162
for `42ac030`. We did not recheck it. It uses the same unit as the count
of Section 4.2 and belongs to the compound-symmetry construct.

## 8. The intended rule and the refined process

The corrections that follow from Sections 3 to 7 define the refined
process of D3. We list them here because each answers one defect.

1. Replace the step rule by graded coupling. The correlation is $c_{bm}$
   on drug, $c_{bm}\,2^{-t_{sd}/t_{1/2}}$ off drug after first exposure,
   and 0 before first exposure. The coupling is computed from the time
   since discontinuation and not from the means (derived, docs/55 Section
   9). That keeps it independent of the carryover correction. The onset
   rule for this coupling is open decision 4 (D10 OI-02). Every defect
   value in this document is a value of the published process and does
   not depend on that decision.
2. Replace compound symmetry by separable AR(1) at $\rho = 0.7$ with
   $c_1 = 0.2$. The ceiling rises to 0.480 in the Hybrid design and 0.474 in
   OL+BDC at $\rho = 0.7$. The published compound-symmetry construct gives
   0.256 (docs/34, docs/35). These two values come from different
   constructs. D4 forbids comparing ceilings across values of $\rho$, so
   this list compares constructs and not matched cells.
3. Replace the recursion by anchored carryover, $\mu_{\text{last}}
   2^{-t_{sd}/t_{1/2}}$.
4. Stop on a matrix that is not positive definite. The refined process
   does not repair.
5. Keep the published allocation of participants to paths. Randomization of
   path allocation is not part of the definition (decision of 2026-10-21).

Section 9 gives the three processes side by side.

## 9. Differences from the published process

The table below lists each component in the published code, the 2024 head and the
refined process. The refined column states only what the sources support.
D3 holds the full specification.

| Component | 58b32a9 | 2024 head (`06dac83`) | Refined process |
|---|---|---|---|
| Within-factor correlation | compound symmetry, 0.8 | unchanged | separable AR(1), $\rho = 0.7$ |
| Cross-factor correlation | $c_1 = 0.2$, $c_\times = 0.1$ | same, index status reported differently (Section 10) | $c_1 = 0.2$ at the same visit, the later-visit form is in D3 |
| Coupling rule | step: $c_{bm}$ if the mean is nonzero | ratio of consecutive means | graded: $c_{bm}\,2^{-t_{sd}/t_{1/2}}$ off drug |
| Carryover recursion | compounding, cumulative $t_{sd}$ | compounding with $s_f = 2$ | anchored from $\mu_{\text{last}}$ |
| Coupling at visit 1 | $c_{bm}$ on drug | 0 (never assigned) | $c_{bm}$ on drug |
| Scale factor | none | $s_f = 2$ by default | none |
| Repair behavior | silent repair | silent repair | stop with an error |
| Analysis regressor | binary on-drug indicator | $D_{bc}$ added in `325314f`, bugs fixed in `1cbdb39` and `78c8635`. Pre-exposure occasions are coded as fully on drug (`docs/legacy/54`) | $D_{bc}$ with a pre-exposure guard, and design expectancy in the recommended analysis |

Table: Published process, 2024 head and refined process

The table replaces the seven partial lists of earlier documents. The
refined column for the cross-factor correlation is left to D3. The
table has no rows for re-exposure or off-drug variance. We did not verify
the refined column against the package code for this draft.

## 10. Open items

1. **Cross-factor index at the 2024 head, settled.** `series/ch03` says
   that `f70f86d` reverts the index fix of `f6ee86d`. `docs/53` Section
   4.4 is correct and `series/ch03` is not. The referee read the commits
   with `git show --stat` and `git diff` in the upstream clone
   (inspected). `f70f86d` does not touch `generateData.R`. `f6ee86d` makes
   a one-line fix. `325314f` changes that line by whitespace only. The fix
   remains in `06dac83`. The index fix changes no matrix entry, because the
   loop visits every ordered factor pair (inferred from the code, not run).
   The series chapter should be corrected before it is archived.
2. **The 40 of 162 count, settled.** `docs/36` Section 4.1 states that the
   counts treat the two sample sizes separately. The 20 unique failures
   of Section 4.2 give 40 over two sample sizes.
3. **Run A at 0.1 week.** Power of 0.126 in run A and 0.078 in run B differ by
   0.048. The combined standard error with cell-specific MCSEs is about
   0.019, which makes the gap about 2.5 standard errors. Using the largest
   MCSE of 0.0224 for both runs gives 0.032 and 1.5 standard errors. We
   report the range and do not choose a reference value. The earlier plan to
   tabulate one 'reference cell' is met by the table of Section 3.4.
4. **Closed forms under gradual onset.** The values of the table in Section 3.3 belong to
   the onset convention of `docs/37`. D4 and the new part of CM take up the
   gradual-onset values of `docs/91` and `docs/92`.
5. **Monte Carlo files of rerun 0a.** Their comparison with the stored
   files was not complete when we wrote this draft.
6. **Unverified here.** We did not rerun any simulation behind the tables of Sections 3.4,
   4.3, 4.4, 5.3 and 7. Each carries the label of its source document.

## 11. Reproduction

We list one entry point per result.

- Step rule and power: `docs/55` Section 11 and `55-power-check.R`.
- Recursion and means: `docs/53` Section 10.
- Ceilings and repair counts: `docs/36` Section 4 and `10-strawman-58b32a9.R`.
- Closed-form power: `docs/37` Section 5 and `01-e9-closed-form.R`.
- Treatment-effect bias comparison:
  `50-matrix-cells-gxn1.R --out-dir <dir>`, then read `te-closed-form.csv`
  with `carryover` and `scenario == 'drug'` at a half-life of 2.

## 12. Conclusions

We close with three points.

1. The published process has one implementation cause for its two serious
   defects, the step rule. Any statement of its power at a positive
   half-life describes the step rule and not the biology, so those numbers
   should not be used to size a trial.
2. The recursion is a real error with a small effect on the published
   results. Its effect grows with the half-life and with the length of the
   off-drug run, and it matters for the treatment-effect bias.
3. Applying one of the two 2024 edits without the other gives a model
   that is neither the published nor the intended one. Work that cites the
   upstream head should say which edits it includes.
