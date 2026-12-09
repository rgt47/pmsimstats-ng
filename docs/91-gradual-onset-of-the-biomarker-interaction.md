---
geometry: left=0.5in,right=1in,top=1in,bottom=1in
---

# The biomarker interaction should build up with the drug response: a reply to comments 52, 53 and 78 on paper 01
*2026-12-09 07:53 PST*

**Author.** pmsimstats team

**Purpose.** A collaborator questioned the rule that sets the strength of
the biomarker-by-drug interaction in paper 01. This document gives the
comments verbatim, states the reply we propose, and sets out how to
implement it in the package and in gxn1. It plans work. No simulation was
run for it, and no manuscript text was changed.

**Evidence status.** The descriptions of the current rule and of the
existing code come from reading `R/generateData.R` and `R/build.R` of gxn1
(inspected). The statements about what the proposal would do to power,
bias and the closed forms are derived by reasoning and have not been
computed (inferred). Each is marked where it matters.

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

**5.3 The covariance form.** To keep the covariance encoding, add a link
rule `'trajectory'` whose profile is $u_t = \mu_{BR}(t)/\max_t \mu_{BR}(t)$.
The correlation is $c_{bm}\,u_t$. The profile is bounded by one, which keeps
the correlation valid, and `link_ceiling()` gives the largest $c_{bm}$. This
form differs from the mean form in its normalization (the maximum, not the
on-drug mean) and in the residual variance, as section 3.6 of the paper
describes. Both forms should be run.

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

## 7. Computations before any text changes

1. Closed-form power and bias of the interaction for the three designs, the
   half-lives 0, 0.2, 0.5, 1 and 2 weeks, both correlation structures, and
   $c_{bm} = 0.25$: the proposed rule beside the current decaying rule and
   the constant rule. These replace the rows of Table 1 and the sample sizes
   of Table 4.
2. Monte Carlo confirmation at 5,000 replicates in the cells of the
   summaries, as the paper does for the current rules.
3. The observed-response correlation by visit and design, for the profile.
4. The feasibility bound under the covariance form with the trajectory
   profile, for both correlation structures.
5. The loss of power from the analysis indicator under the ramped profile
   (section 5.6).

## 8. Effect on the paper

The proposal changes the process, so it changes results. The following would
need revision after the computations.

- **Sections 2.2 to 2.5:** the description of the rule, the figure of the
  mean and the correlation together that docs/89 planned, and the
  feasibility bound.
- **Section 3.4 and 3.6:** the difference of estimand under the decaying rule
  at long half-lives. Under the proposed rule the target on drug is the
  average of the profile, and the off-drug part is the carryover mean. The
  statement that the shortfall is 'a difference of estimand and not a bias'
  must be rechecked.
- **Section 5.2:** the constant rule remains as the comparator that
  reproduces the original code, and its numbers (bias of 50%, 75% and 100%)
  do not change. The decaying-rule rows of Table 1, Figure 1, Figure 5 and
  Tables 4 and 5 would change.
- **Abstract and Conclusions:** the sentence on recovered power at 0.1 to 0.2
  week and the sample sizes of 87 and 233.

If the authors prefer to keep the current rule, the paper should present it
as a modeling choice and give the reason in the text. We do not have a
reason that answers the collaborator's second question, and we would say so.

## 9. Limits and open questions

- The proposal assumes that the biomarker scales the amplitude of the
  response. A biomarker could instead change how fast the response builds
  (the rate parameter of the Gompertz curve). That is a different mechanism
  with a different profile, and it is not covered.
- We assume that $\sigma_{BR}$ is constant over visits. If it is scaled by
  expectancy, the statement of the observed-response correlation in
  section 3, consequence 2, changes.
- The comparison with the current rule on drug is by reasoning. We have not
  computed how much power the ramp costs.
- The closed forms of gxn1 may need the profile as an argument (section 5.5).
- The authors must decide whether the proposed rule replaces the current one
  in the paper, or is added as a second rule that is compared with it.

## 10. What this document does not cover

It does not change code or text, does not run any simulation, and does not
assess how the other comments of the collaborator bear on the same rule. It
does not address paper 02, which uses the current rule through its
simulation driver.
