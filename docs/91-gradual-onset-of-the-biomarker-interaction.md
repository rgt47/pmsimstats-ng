---
geometry: left=0.5in,right=1in,top=1in,bottom=1in
---

# The biomarker interaction should build up with the drug response: a reply to comments 52, 53 and 78 on paper 01
*2026-12-09 07:53 PST*
*Revised 2026-12-09 09:16 PST*
*Revised 2026-12-09 11:40 PST (covariance form)*
*Revised 2026-12-09 12:35 PST (OL+BDC ceilings)*

**Author.** pmsimstats team

**Purpose.** A collaborator questioned the rule that sets the strength of
the biomarker-by-drug interaction in paper 01. This document gives the
comments verbatim, states the reply we propose, sets out the
implementation, reports the computations that were run, and weighs the
options for the paper, with the advantages and disadvantages of each.

**Status (revised).** The rule is implemented in gxn1 with tests, and the
closed-form and Monte Carlo computations of section 7 were run. The
package of pmsimstats-ng and the manuscript text are not changed, apart from
new rows in two tables of paper 01. The authors still have to choose among
the options of section 10.

**Evidence status.** The descriptions of the current rule and of the
existing code come from reading `R/generateData.R` and `R/build.R` of gxn1
(inspected). The closed-form results and the Monte Carlo results of
section 7 were computed (verified, within the limits stated there). The
explanation in 7.5 of why the gradual rule costs power is inferred and was
not tested directly. Statements about paper 02 come from a read-only review
and nothing was run for it (inspected).

## 1. The comments

The text is quoted as it appears in the annotated PDF, including the
garbled mathematical symbols that its text layer produced. Page and line
numbers are those of the November 18 render.

**Comment 52** (p. 27, l. 640).

*Highlighted:*

> Second, the decaying rule is asymmetric. Off drug the moderation fades with
> the drug On drug it is the full 𝑐 𝜎 𝜎 𝑏 𝑏 at every visit. 𝑏𝑚 𝐵𝑅 𝑖

*Comment:*

> is it fair to say it this way? this makes it sound like the full max effect
> of the drug kicks in immediately, when actually there's a gradual building
> built into our BR, right? So we're saying there's a double disontinuation
> curve ( the not exact mirror but match of the on effect, which is really the
> shape of the carryover decay itself, plus the decay in the correlation?),
> versus the single on-effect curve? Also, if it's a limitation that the
> vanishing BR can't be correlated at as high a correlation with the biomarker
> why doesn't this apply to the early points as the drug is just starting to
> have an effect and BR is still really small, also, actually? I still worry
> I'm fundamentally misunderstanding this point...

**Comment 53** (p. 27, l. 641).

*Highlighted:*

> This includes the first weeks of titration, when mean is a small fraction of
> its maximum.

*Comment:*

> ah you do next sentence clarify part of what I was just saying, so that's
> fine; can disregard part of the prior comment

**Comment 78** (p. 50, l. 1076).

*Highlighted:*

> Full moderation during the first weeks on drug is a modeling choice, not a
> consequence of the pharmacology.

*Comment:*

> I know we talked about this last week but I'm not understanding it reading
> this sentence and can't recall how it made sense when we were talking...! I
> think maybe this looks like it's talking about just the first weeks of the
> first time on drug vs later times on drug, but I think what we talked about
> was all on-drug periods the correlation kicks in fully immediately vs fades
> as you get further from drug...?

## 2. What the current rule does

The extended process correlates the biomarker with the drug-response
component $BR$. The correlation $c_{bm}$ applies at full strength at every
on-drug visit, and it fades as $\exp(-\lambda t_{sd})$ off drug after first
exposure, with $\lambda = \ln 2 / t_{1/2}$. It is zero before first
exposure (`buildSigma()` in `R/generateData.R`, lines 451 to 463). The mean
of $BR$ has its own shape. It builds up on a Gompertz curve on drug and
decays with the half-life off drug (anchored carryover).

The collaborator has read the rule correctly. The correlation is at full
strength from the first on-drug visit, although the mean of $BR$ is then a
small fraction of its maximum. Off drug, the interaction signal fades.
During an on-drug period it does not build up.

The collaborator also asks why a vanishing $BR$ is said to limit the
correlation off drug when a still-small $BR$ does not limit it early on
drug. We have no argument that distinguishes the two cases. A correlation
is a property of the standardized component, and a small mean does not bound
it in either place. The rule is a modeling choice, and the paper should say
so and give a reason.

## 3. The proposed reply

We propose to accept the point and change the process so that the
interaction follows the drug response at every visit. The reason is the
meaning of an interaction. A predictive biomarker changes how much a
patient responds to the drug. The interaction is therefore the part of the
drug response that depends on the biomarker. It is absent before the drug
acts, it builds as the effect builds, and it washes out as the effect washes
out.

In symbols, the drug response of patient $i$ at visit $t$ is

$$
BR_i(t) = \mu_{BR}(t)\,\bigl(1 + b\, z_i\bigr) + \varepsilon_{it} ,
$$

where $\mu_{BR}(t)$ is the mean curve of the component (Gompertz on drug,
carryover off drug), $z_i$ is the standardized biomarker, $b$ is the
fractional change in response per standard deviation of the biomarker, and
$\varepsilon_{it}$ is the residual of the component. The biomarker scales
the amplitude of the response. The interaction signal at visit $t$ is
$b\, z_i\, \mu_{BR}(t)$.

Three consequences follow.

1. There is one curve. The interaction rises with $\mu_{BR}(t)$ on drug and
   falls with it off drug. No separate factor $\exp(-\lambda t_{sd})$ is
   applied to the correlation. The 'double discontinuation curve' of
   comment 52 does not arise.
2. The correlation of the biomarker with $BR$ at visit $t$ is no longer
   constant. If the standard deviation of $BR$ is constant over visits, it
   equals $b\,\mu_{BR}(t)$ divided by that standard deviation (inferred
   from the model above). It is small early in titration, near its peak
   when the response plateaus, and it declines with carryover.
3. Comment 78 is answered directly. Within every on-drug period the
   interaction builds with the response, and off drug it fades with the
   carryover mean.

**Relation to the current rule.** Off drug the two rules are close. The
current rule fades the interaction from $c_{bm}$ at discontinuation. The
proposed rule fades it from $\mu_{BR}$ at discontinuation, which is near the
plateau when the previous block was long enough. The rules differ on drug.
The current rule has the full interaction at the first on-drug visit. The
proposed rule has a small interaction there.

## 4. What already exists

The code has most of this. Reading the source shows the following.

- **Package, `R/generateData.R` (lines 196 to 232).** The argument
  `moderation_scaling = 'trajectory'` scales the mean-shift channel by
  $\mu_{BR}(t)/\bar\mu$, where $\bar\mu$ is the mean of $\mu_{BR}$ over the
  on-drug visits. The comment in the code names this the multiplicative form
  $Y = b_1 D (1 + b_{bm} B)$. The shift is applied only at on-drug visits
  (`if(d[tp]$onDrug)`). Off drug it is zero.
- **gxn1, `R/build.R`, `moderation_shift()`.** The same scaling is
  available as `shifts = list(scaling = 'trajectory')`. The argument
  `mean_rule` takes `'on_drug'` (shift on drug only) or `'decayed'` (shift
  on drug, times a decay in the time since discontinuation).
- **gxn1, `link_ceiling()`.** It gives the largest strength of a biomarker
  link for any profile over the visits, by the Schur complement. It applies
  to the covariance form with a trajectory profile.

The combination `scaling = 'trajectory'` with `mean_rule = 'decayed'` is not
the proposed process. Off drug, `scale` already contains the carryover mean,
and the decay profile multiplies it again. The off-drug interaction would
decay as the square of the carryover curve. That is the double decay in its
true form, and it should be avoided.

## 5. Implementation

*Status: 5.1 is done in gxn1 (section 8). 5.2, 5.3 and the parity test are
not done.*

**5.1 A new mean rule.** Add `mean_rule = 'carryover'` to gxn1. The shift
applies at every visit, equals $\text{mean\_c} \cdot \sigma_{BR} \cdot
\mu_{BR}(t)/\bar\mu$, and has no further decay factor. In
`moderation_shift()` the branch for the new value is

```r
shift[ix] <- spec$mean_c * scale
```

and it requires `scaling = 'trajectory'`. `sigma_spec()` must accept the
value (its check is `mean_rule %in% c('on_drug', 'decayed')`) and must
refuse `'carryover'` with constant scaling. Under anchored carryover
$\mu_{BR}$ is zero before first exposure, so the shift is zero there with no
guard. With no carryover ($t_{1/2} = 0$) the off-drug mean is zero, and the
rule reduces to `'on_drug'` with trajectory scaling.

**5.2 The same change in the package.** In `generateData()`, apply the
shift at every visit when `moderation_scaling == 'trajectory'` and the new
rule is selected, with an argument that mirrors `mean_rule`. The package is
the reference implementation for the parity tests, and gxn1 must agree with
it.

**5.3 The covariance form.** The covariance form keeps the encoding of
paper 01, in which the biomarker enters the matrix as a correlation. It adds
a link rule `'trajectory'` with the profile $u_t = \mu_{BR}(t) / D$. The
correlation is $c_{bm}\,u_t$. The denominator $D$ is one value for the whole
design: the largest drug-response mean over all visits of all paths. It is
not the maximum of each path. A per-path maximum would give a path with a
short exposure a profile that reaches one, although its mean never does.
With a common denominator the peak of the profile over the design is one,
so the peak correlation is exactly $c_{bm}$, and every other visit is below
it. This form differs from the mean form in its normalization (the design
maximum, not the on-drug mean) and in the residual variance, as section 3.6
of the paper describes. Both forms should be run.

The form is now implemented in gxn1 (section 8). Four points were examined.

1. *The denominator.* It is the design-wide maximum, as above. `link_denoms()`
   computes it, and `build()`, `coupling_ceiling()` and
   `observed_correlation()` pass it on. A call to `build_general()` that
   omits it stops with an error. Tested.
2. *Comparability.* The maximum normalization makes the average on-drug
   strength lower than $c_{bm}$. Tables at a given $c_{bm}$ are then not
   comparable with the constant rule or with the mean form, which averages
   to $c_{bm}$. Normalizing by the on-drug mean would restore comparability,
   but the profile could then exceed one at the peak. The paper must state
   which normalization it uses. The size of the effect on power was measured
   with script 89 (2026-12-10, closed form, $c_{bm} = 0.25$, $N = 70$,
   separable AR(1) for the sample sizes, compound symmetry for the power). The
   design-wide maximum lowers the Hybrid power at a half-life of 1 week from
   0.373 (mean-shift form, on-drug average) to 0.217 (covariance form), and
   the total sample size for 80% power under separable AR(1) from 524 to 1,028.
   The relative shortfall of the expected value is the same in both forms to
   within 0.1 percentage point (33.2% and 33.3% in the Hybrid design). The
   normalization therefore sets the absolute power and not the shape of the
   loss. Verified (`gradual-onset-tables/table1-gradual.csv`,
   `table4-gradual.csv`, rule `gradual_cov`).
3. *Positive definiteness.* A bound of one on each entry does not by itself
   guarantee a valid matrix, so we computed the ceiling on $c_{bm}$ with
   `coupling_ceiling()` (Schur complement; CS kernel). The ceiling under the
   trajectory rule is above the ceiling under the graded rule in most cases,
   and $c_{bm} = 0.25$ is below both.

   | Design | $t_{1/2}$ | Graded | Trajectory |
   |---|---|---|---|
   | Hybrid | 0.2 | 0.257 | 0.310 |
   | Hybrid | 0.5 | 0.274 | 0.335 |
   | Hybrid | 1 | 0.307 | 0.372 |
   | Hybrid | 2 | 0.369 | 0.415 |
   | Crossover | 0.2 to 2 | 0.256 | 0.323 |
   | OL+BDC | 0.2 | 0.265 | 0.288 |
   | OL+BDC | 1 | 0.348 | 0.370 |
   | OL+BDC | 2 | 0.469 | 0.467 |

   The ceiling under the trajectory rule is above the graded ceiling in
   every cell except OL+BDC at 2 weeks, where it is 0.467 against 0.469.
   The value $c_{bm} = 0.25$ is below both in every cell. The result is for
   the cells shown and was not proved in general.
4. *Closed forms and parity.* The closed forms were not rerun with the
   covariance profile. The package `R/generateData.R` has no trajectory rule
   for the correlation, so the parity test against gxn1 does not cover it.

**5.4 Normalization and comparability.** Normalizing by $\bar\mu$ keeps the
on-drug average of the profile equal to one. The average interaction during
exposure then equals the value at the same $c_{bm}$ under the constant
profile, and results at a given $c_{bm}$ remain comparable with the tables of
the paper. The peak of the profile exceeds one in designs whose response
keeps rising, so the correlation at the peak visit exceeds $c_{bm}$. The
paper should report the observed-response correlation by visit, as section
2.4 already does for its average.

**5.5 Closed forms.** The expected value of the paired contrast is a
weighted sum of the profile, $\sum_t a_t g_t$, with weights that sum to $+1$
over the on-drug visits and to $-1$ over the off-drug visits (section 5.2 of
the paper). It holds for any profile $g_t$. The on-drug sum is one by the
normalization. The off-drug sum is the average of the carryover mean over
the off-drug visits, relative to $\bar\mu$. We expect the closed forms of
gxn1 to take the profile as input, as they do for the decayed rule. This
needs checking. If they do not, the change is to pass the vector $g_t$
instead of a rule name.

**5.6 The analysis half-life.** The analysis indicator $D_{bc}$ decays
exponentially off drug and equals one on drug. Under the proposed process the
true profile ramps on drug. The analysis then has a misspecified on-drug
shape in addition to a possible misspecified half-life. This is a new source
of mismatch that the paper should report, and we do not know its size.

## 6. Tests

Tests belong in `inst/tinytest/` for the package and in the gxn1 test suite.
Each is deterministic.

1. The profile equals $\mu_{BR}(t)/\bar\mu$ at every visit, and its mean over
   the on-drug visits is one.
2. The shift is zero before first exposure, and positive at off-drug visits
   after exposure when $t_{1/2} > 0$.
3. At $t_{1/2} = 0$ the rule equals `'on_drug'` with trajectory scaling.
4. The off-drug shift equals the carryover mean at that visit, with no extra
   decay. The test compares it with `'decayed'` and shows the ratio is the
   decay factor.
5. The package and gxn1 agree to rounding error for the same seed (the
   parity tests of `analysis/scripts/parity/`).
6. The covariance form with the trajectory profile is positive definite below
   `link_ceiling()` and refused above it.

## 7. Computations that were run

All results below were computed with gxn1 after the rule was implemented
(section 5). The closed forms are exact for the paired contrast (E9) with
the Hybrid design unless stated. Scripts: `89-gradual-onset-tables.R`,
`88-matched-observed-correlation.R` and the Monte Carlo scripts named in
7.3. Compound symmetry, $c_{bm} = 0.25$, $N = 70$.

**7.1 Closed form: power of the interaction test.** The rules are the
constant rule (the original code), the decaying rule (the current extended
rule), the gradual-onset rule, and the mean shift on drug only. The decaying
rows reproduce Table 1 of the paper exactly, which checks the pipeline.

| Rule | 0 | 0.5 | 1 | 2 |
|---|---|---|---|---|
| Constant after first exposure | 0.721 | 0.050 | 0.050 | 0.050 |
| Decaying | 0.721 | 0.631 | 0.473 | 0.278 |
| Gradual onset | 0.681 | 0.566 | 0.373 | 0.170 |
| Mean shift on drug only | 0.681 | 0.682 | 0.682 | 0.682 |

Table 1. Power by carryover half-life (weeks, columns).

**7.2 Closed form: total sample size for 80% power (Hybrid).**

| Rule, structure | 0 | 0.2 | 0.5 | 1 | 2 |
|---|---|---|---|---|---|
| Decaying, compound symmetry | 85 | 87 | 104 | 151 | 285 |
| Gradual onset, compound symmetry | 93 | 95 | 120 | 201 | 530 |
| Decaying, separable | 229 | 233 | 279 | 404 | 760 |
| Gradual onset, separable | 237 | 243 | 310 | 524 | 1,394 |

Table 2. Sample size by half-life (weeks, columns). The sample size under
the gradual rule is 1.0 to 1.1 times the current one up to 0.2 week, 1.1 to
1.2 times at 0.5 week, 1.3 times at 1 week, and 1.8 to 1.9 times at 2 weeks.

**7.3 Monte Carlo with the recommended analysis.** The Hybrid design, $N =
70$, separable correlation, 1,000 replicates per cell, analysis A4b (the
exposure-weighted drug indicator at a half-life chosen by AIC, CR2
standard errors, the baseline row). The Monte Carlo standard error is about
0.007 for size and 0.015 for power. The gradual rule here is the mean-shift
form, run before the rule was committed to gxn1, through an in-memory
patch of the shift function. We did not rerun it with the committed code.

| Half-life | 0 | 0.2 | 0.5 | 1 | 2 |
|---|---|---|---|---|---|
| Size, decaying | 0.048 | 0.040 | 0.045 | 0.049 | 0.060 |
| Size, gradual | 0.055 | 0.050 | 0.053 | 0.060 | 0.049 |
| Power, decaying | 0.523 | 0.505 | 0.400 | 0.309 | 0.263 |
| Power, gradual | 0.534 | 0.513 | 0.402 | 0.259 | 0.175 |

Table 3. Size ($c_{bm} = 0$) and power ($c_{bm} = 0.25$) under A4b.

Size cannot depend on the rule, because with $c_{bm} = 0$ the draws are the
same. The ten values lie between 0.040 and 0.060, as expected. Power
agrees to within 0.011 up to 0.5 week and is lower by 0.05 at 1 week and by
0.09 at 2 weeks. The Monte Carlo agrees with the closed form in direction
and in size, apart from the level, which differs because the analyses differ.

**7.4 What separates the rule from the encoding.** The comparison in 7.1
mixes two things. The decaying rule is a correlation encoding. The gradual
rule is a mean-shift encoding. At no carryover the mean-shift encoding gives
0.681 and the correlation encoding gives 0.721, because the correlation
encoding lowers the residual variance of the contrast. To separate the two
effects we also ran the mean-shift encoding with the decaying factor (the
existing `'mean_decayed'` rule).

| Rule, encoding | 0 | 0.5 | 1 | 2 |
|---|---|---|---|---|
| Decaying, correlation | 0.721 | 0.631 | 0.473 | 0.278 |
| Decaying, mean shift | 0.681 | 0.599 | 0.454 | 0.272 |
| Gradual onset, mean shift | 0.681 | 0.566 | 0.373 | 0.170 |

Table 4. Power by half-life (weeks, columns), Hybrid, compound symmetry.

Sample sizes for the same rows at 1 and 2 weeks are 151 and 285 (decaying,
correlation), 159 and 293 (decaying, mean shift), and 201 and 530 (gradual
onset). Three things follow.

- The encoding costs 0.04 in power and 8 participants at no carryover (85
  against 93). This is a cost of the encoding and not of the onset.
- The decaying factor itself costs little at the half-lives tested (0.599
  against 0.631 at 0.5 week, 0.272 against 0.278 at 2 weeks).
- The gradual rule is the one that lowers power at long half-lives. At 2
  weeks it gives 0.170 against 0.272 for the same encoding with the decaying
  factor, a difference of 0.10 with no change of encoding.

**7.5 Why the gradual rule costs power at long half-lives.** The contrast
is the on-drug average minus the off-drug average. Any interaction that
persists off drug is subtracted. The decaying rule removes the interaction
quickly off drug, so little is subtracted. The gradual rule keeps the
interaction at the carryover share of the drug response, so more is
subtracted. This is the same mechanism that makes carryover bias the
treatment effect, applied to the interaction. It is an inference from the
form of the contrast and from the numbers above. We did not test it
directly, for example by varying the off-drug share.

**7.6 Observed-response correlation.** At $c_{bm} = 0.25$ the mean on-drug
observed-response correlation is 0.115 in the Hybrid design under every
rule. Under the gradual rule it varies by visit, from 0.059 at the lowest
on-drug visit to 0.174 at the peak (half-life 1 week), against 0.104 to
0.125 under the decaying rule. The peak exceeds the nominal value because
the profile is normalized by its on-drug average and not by its maximum.
Matching the rules on the on-drug average changed the power by at most
0.007, so the differences in 7.1 come from the off-drug profile.

## 8. What was implemented

- **gxn1.** The mean rule `'carryover'` (`mean_rule`) shifts the drug
  response at every visit by `mean_c` times $\sigma_{BR}$ times
  $\mu_{BR}(t)$ over its on-drug average. It requires trajectory scaling and
  is refused otherwise. The preset is `spec_construct(rule = 'mean_gradual')`.
  Inspected and tested: `inst/tinytest/test-onset.R` has 40 checks (profile,
  zero before first exposure, no-carryover limit, no second decay, refusal,
  closed-form identities). The whole suite passes (733 tests). Commit
  `0198ed0` in gxn1, local only.
- **gxn1, covariance form.** The link rule `'trajectory'` (section 5.3),
  `link_denoms()`, and the `denoms` argument of `build_general()`. The
  profile is the BR mean over the design-wide maximum. Tested in
  `inst/tinytest/test-trajectory-link.R` (18 checks: denominator, correlation
  equals $c_{bm}\,\mu/D$, never above $c_{bm}$, peak equal to $c_{bm}$, zero
  before first exposure, positive definite on every path, ceiling computed,
  refusal without the denominator). The whole suite passes (751 tests). The
  change is not committed.
- **Not implemented.** Monte Carlo and closed-form power under the
  covariance form. The package `R/generateData.R` of pmsimstats-ng (section
  5.2), and so the parity test against gxn1. A draw-level test of the shift.
  The installed copy of gxn1 is the old build, so the scripts load the
  source with `pkgload::load_all()`.
- **Paper.** Rows for the gradual rule were added to Tables 1 and 4 of paper
  01, with one sentence defining the rule. The rest of the text, the
  figures and the abstract were not changed.

## 9. Issues

The first four bear on the decision. The rest are limits of what we have
shown.

1. **Rule and encoding are confounded in the comparison with the current
   rule.** Part of the difference (0.04 of power at no carryover) is the
   encoding. Only the comparison in 7.4 isolates the rule. Without the
   covariance form of the gradual rule we cannot say how much a correlation
   encoding of the same rule would lose.
2. **The gradual rule is the most pessimistic of the three rules for this
   estimator.** It needs about 1.9 times the sample size at 2 weeks. This is
   a consequence of the logic of the rule (interaction persists with
   carryover), and it is also a consequence of choosing the on-minus-off
   contrast. An estimator that used the off-drug visits differently might
   not lose as much. We have not tested another estimator.
3. **No empirical basis for either rule.** Both are modeling choices. The
   gradual rule has a mechanistic rationale (a predictive biomarker scales
   the response, so the interaction cannot exist before the response). The
   current rule has none that answers the collaborator's second question. We
   have no data that distinguish them.
4. **The mechanism is one of several.** A biomarker could change how fast the
   response builds (the rate parameter) and not its amplitude. That would
   give a different profile. The gradual rule covers amplitude scaling only.
5. **Normalization.** The profile is normalized by its on-drug average, so
   the correlation at the peak is higher than $c_{bm}$ (0.174 against 0.125
   at 1 week). Normalizing by the maximum would lower the peak to the
   nominal value and lower the average. The choice changes power at a given
   $c_{bm}$ and should be stated.
6. **The analysis model is misspecified on drug.** A4b uses an indicator that
   is 1 on drug, but the true interaction ramps. The Monte Carlo includes
   this mismatch, and its cost is part of the 0.09 at 2 weeks. It is not
   separated from the cost of the contrast.
7. **Evidence is thin.** One design, $N = 70$, one value of $c_{bm}$, 1,000
   replicates, and the Monte Carlo used the patched rule. The closed form
   covers the three designs and both correlation structures, but only for
   the paired contrast.
8. **Statements to recheck.** Section 3.4 says the shortfall under the
   decaying rule is 'a difference of estimand and not a bias'. Under the
   gradual rule the shortfall is larger (59% in the Hybrid design at 2
   weeks), and the off-drug part is the carryover mean, so the wording
   needs rechecking.
9. **Constant $\sigma_{BR}$.** If the standard deviation of the drug
   response varied by visit, the statement of the observed-response
   correlation would change.

## 10. Options, with advantages and disadvantages

**Option A. Replace the decaying rule by the gradual rule in the paper.**
This is the decision recorded on 2026-12-09.

- Advantages. It answers comments 52, 53 and 78 directly. It has one
  curve, a stated mechanism and no second decay. It is the rule the
  collaborator's questions point toward.
- Disadvantages. It changes about 26 passages and every decaying-rule
  number (Tables 1, 4 and 5, Figures 1 and 5, the abstract, section 6). It
  roughly doubles the sample size at 2 weeks, which weakens the message
  that the refined process recovers power. It rests on issue 1, because the
  covariance form is not implemented. The paper then compares two encodings
  at once. The constant rule would remain as the only comparator for the
  original code.

**Option B. Add the gradual rule as a second extended rule and keep the
decaying rule.**

- Advantages. Smaller rewrite. The paper can say that the two rules bracket
  the answer: power at 2 weeks is 0.17 to 0.28 and the sample size 285 to
  530. That is more honest than one number, because we cannot choose between
  the rules on evidence (issue 3). It shows the reader that the rule matters,
  which is the paper's thesis.
- Disadvantages. It leaves the collaborator's second question partly
  unanswered, since the decaying rule remains and its second decay is still
  unjustified. It adds a row to every table. The paper grows.

**Option C. Keep the decaying rule and present it as a modeling choice.**

- Advantages. No new work. The numbers stay. The paper says plainly that the
  rule is a choice and gives the reason for it.
- Disadvantages. We have no reason that answers comment 52. The decaying
  rule is the more optimistic of the two. A reviewer who accepts the
  collaborator's reading will ask the same question.

**Option D. Replace in the main text and report the decaying rule in a
sensitivity section or supplement.**

- Advantages. The main text has one coherent process. The supplement shows
  how much the answer depends on the choice, which supports the thesis.
- Disadvantages. It is the most work. The supplement needs its own tables and
  text.

**Recommendation.** We favor Option B for this paper, for two reasons. We
cannot choose between the rules on evidence, and the difference between them
is as large as the effects the paper reports. Presenting both shows the
dependence directly. If the authors prefer one process in the main text,
Option D keeps that and retains the comparison. Option A is acceptable only
after the covariance form is implemented, so that the comparison with the
decaying correlation does not mix encodings. Option C is the weakest answer
to the collaborator.

## 11. Effect on paper 01

- Sections 2.2 to 2.5: a description of the gradual rule, a figure of the
  mean and the interaction curves together, and the feasibility bound for
  the covariance form once it exists.
- Sections 3.4 and 3.6: recheck 'a difference of estimand and not a bias'
  (issue 8).
- Section 5.2: the constant rule and its numbers (bias of 50%, 75% and 100%)
  do not change. Rows of Table 1, the sample sizes of Table 4, Figures 1 and
  5 and the sample sizes in section 6 depend on the rule.
- Abstract and conclusions: the sentence on recovered power at 0.1 to 0.2
  week, and the sample sizes 87 and 233. Under the gradual rule these become
  95 and 243 at 0.2 week.
- Item 21 (the half-life grid) interacts with this. The gradual rule
  differs from the decaying rule mainly at 1 and 2 weeks, which the new grid
  puts in the range of interest and the earlier 0.1 to 0.2 grid did not.

## 12. Effect on paper 02

Paper 02 uses the current correlation rule through its simulation driver. We
checked this by reading and have not run anything for it.

- Size results (A0 to A4, the CR2 conservatism, the A4 selection) are
  generated at $c_{bm} = 0$ and do not depend on the rule.
- Power, bias, the gain of A3 and the half-life selection depend on the rule.
  Under the gradual rule the true on-drug profile ramps while the analysis
  indicator is 1 on drug, which adds a mismatch of unknown size to the A4
  results.
- Adopting the rule would change every power and sample-size table of paper
  02 and require reruns with the baseline row.
- Recommendation: do not change the primary process of paper 02. Add one
  sentence to its process section and its limitations stating that
  moderation is at full strength from the first on-drug visit and that the
  gradual alternative is untested there. Run a gradual-onset arm only if the
  authors want it as a sensitivity block. This also answers the paper's
  limitation that the correlation encoding is unvalidated.

## 13. What this document does not cover

- It does not recommend a rule on empirical grounds. None exist.
- It does not give power under the covariance form of the gradual rule
  (it is built and tested, but not run in a power study), other
  estimators than the paired contrast and A4b, other designs than the Hybrid
  design in the Monte Carlo, or a biomarker that changes the rate of the
  response.
- The Monte Carlo used a patched version of the rule and has not been rerun
  with the committed code. The closed forms used the committed code.
- The paper 02 review was by reading, by a subagent, and nothing was run. We
  did not open its simulation driver in full.
- The rendered paper 01 was not read page by page after the table rows were
  added.
