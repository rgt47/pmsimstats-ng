---
linestretch: 1.2
geometry: 'left=0.5in,right=2in,top=1in,bottom=1in'
---

# Paper 01 white paper: how to scale the effect-modifier profile
*2026-12-15 09:02 PST*

pmsimstats team

## 1 The question

In the refined DGP a biomarker modifies the drug response. The strength of
the modification is a number $c_{bm}$. How much of that strength is present
at each visit is a profile $g_t$, which follows the mean drug response. The
profile has a shape, set by the drug, and a scale, set by us. The scale
answers one question: when we write $c_{bm} = 0.25$, at which point in the
trial is the correlation 0.25?

- **Peak scale.** At the visit where the drug effect is largest. This is
  what gxn1 does now.
- **Average-matched scale.** On average over the on-drug visits. This is
  what paper 01 will use (decided 2026-12-15).

This paper explains the question for a reader with a first course in
statistics. It shows that the two scales describe the same set of
processes, that the choice changes only what the label $c_{bm}$ means, and
why the label matters for the paper's comparisons. All numbers come from
gxn1 closed forms. The script is `planning/story-09-scale-numbers.R`.

## 2 Background: how a correlation makes an interaction

### 2.1 Effect modification

A biomarker is an effect modifier when the size of the drug effect depends
on the biomarker. In a regression of the drug effect on the biomarker, the
slope is the interaction: the change in drug effect per unit of the
biomarker. A slope of zero means the biomarker does not modify the effect.

### 2.2 The correlation encoding

The refined DGP builds the drug response $BR_t$ of a participant at visit
$t$ from a multivariate normal distribution. The biomarker $B$ is part of
the same normal vector, with

$$
\mathrm{Cor}(B, BR_t) = c_{bm}\, g_t .
$$

A correlation is enough to create a slope. For a bivariate normal pair the
regression of one variable on the other is a straight line with slope equal
to the covariance divided by the variance of the predictor:

$$
\mathbb{E}[BR_t \mid B] = \mu_{BR,t} + \frac{c_{bm} g_t\, \sigma_{BR}\,
\sigma_B}{\sigma_B^2}\,(B - \mu_B)
= \mu_{BR,t} + c_{bm} g_t\, \frac{\sigma_{BR}}{\sigma_B}\,(B - \mu_B).
$$

So at visit $t$ the drug response rises by
$c_{bm} g_t\, \sigma_{BR}/\sigma_B$ per unit of the biomarker. That slope
is the interaction at that visit. With the paper's literature values,
$\sigma_{BR} = 8$ and $\sigma_B = 15.36$, so $\sigma_{BR}/\sigma_B = 0.521$.
At $c_{bm} = 0.25$ and $g_t = 1$ the slope is $0.25 \times 0.521 = 0.130$
score points per biomarker unit. The paper reports it as $-0.130$. The
score is a symptom score, and the drug lowers it.

### 2.3 Why the correlation needs a profile

A biomarker can modify a drug effect only while there is an effect to
modify. Before the first dose there is none. Early in a course of the drug
the effect is still building. After the drug is stopped the effect washes
out. The profile $g_t$ encodes this. Under the proportional profile of the
refined DGP it is the mean drug response divided by a constant:

$$
g_t = \frac{\mu_{BR,t}}{\bar\mu_{BR}} .
$$

The shape of $g_t$ is the shape of the mean curve. It is zero before the
first exposure, rises on drug, and falls off drug at the carryover
half-life. The constant $\bar\mu_{BR}$ is the scale. It is the subject of
this paper.

## 3 One path of the Hybrid design

The Hybrid design of paper 01 has four paths, each with a quarter of the
participants. Path 1 has eight post-baseline visits. The drug is on at
visits 1 to 4 and at visit 7. The table gives the mean drug response at a
carryover half-life of 0.5 week, from gxn1.

| Visit | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|
| Drug | on | on | on | on | off | off | on | off |
| $\mu_{BR,t}$ | 4.28 | 9.22 | 9.79 | 10.19 | 2.55 | 0.64 | 4.28 | 0.02 |
| $g_t$, peak scale | 0.42 | 0.91 | 0.96 | 1.00 | 0.25 | 0.06 | 0.42 | 0.00 |
| $g_t$, average-matched | 0.59 | 1.28 | 1.36 | 1.41 | 0.35 | 0.09 | 0.59 | 0.00 |

The mean ramps up over the first four visits, washes out over visits 5 and
6, and restarts its ramp at re-exposure in visit 7. The two rows of $g_t$
have the same shape. They differ by a constant factor of 1.41.

## 4 The two scales

### 4.1 Peak scale

The scale is the largest mean drug response anywhere in the design, here
$\bar\mu_{BR} = 10.19$. Then $g_t \le 1$, and the profile reaches 1 at the
peak. The correlation is never larger than $c_{bm}$. So $c_{bm}$ means 'the
largest biomarker-response correlation in the trial'.

### 4.2 Average-matched scale

The scale is the average of the mean drug response over the on-drug visits,
averaged over paths with the allocation weights. Here that is 7.22. Then
the on-drug average of $g_t$ is exactly 1, and late in a long exposure
$g_t$ exceeds 1. So $c_{bm}$ means 'the biomarker-response correlation on
average while on drug'.

### 4.3 The factor between them

Write $\bar g_{\mathrm{on}}$ for the on-drug average of the peak-scale
profile. On the four Hybrid paths it is 0.741, 0.741, 0.677, and 0.677. The
allocation-weighted average is 0.709. The factor between the scales is

$$
k = \frac{\text{peak}}{\text{on-drug average}} = \frac{10.19}{7.22} =
\frac{1}{0.709} = 1.41 .
$$

Every average-matched profile value is $k$ times its peak-scale value.

## 5 The key fact: same processes, different label

The DGP uses $c_{bm}$ and $g_t$ only through their product, the
correlation $c_{bm} g_t$ itself. Under average matching that product is
$c_{bm} \cdot k g_t^{\mathrm{peak}} = (k c_{bm})\, g_t^{\mathrm{peak}}$. So:

> The average-matched process at strength $c$ is exactly the peak-scale
> process at strength $kc$.

Nothing new can be simulated on one scale that cannot be simulated on the
other. The choice changes only which process carries the label
'$c_{bm} = 0.25$'. This is also how the numbers below were computed: the
average-matched results at $c_{bm} = 0.25$ are gxn1's peak-scale closed
forms at $c_{bm} = 0.25 \times 1.41 = 0.353$.

A familiar analogy is a speed limit. 'No faster than 65' and 'average 46'
can describe the same drive. They are different summaries of one speed
curve. Which summary is printed on the sign does not change the drive, but
it matters a great deal if two drives are compared by the number on their
signs.

## 6 What changes in the numbers

The table gives the closed forms for the Hybrid design at $N = 70$ and
$c_{bm} = 0.25$, separable correlation, for each carryover half-life. The
target is the interaction during exposure. The mean is the expected slope
of the on-minus-off contrast that the paper's estimator uses. The bound is
the largest $c_{bm}$ for which the covariance matrix is valid.

| $t_{1/2}$ (weeks) | Target, peak | Target, average | Mean, peak | Mean, average | Power, peak | Power, average | Bound, peak | Bound, average |
|---|---|---|---|---|---|---|---|---|
| 0 | -0.092 | -0.130 | -0.092 | -0.130 | 0.191 | 0.335 | 0.544 | 0.386 |
| 0.2 | -0.092 | -0.130 | -0.091 | -0.129 | 0.187 | 0.328 | 0.556 | 0.394 |
| 0.5 | -0.092 | -0.130 | -0.080 | -0.113 | 0.155 | 0.265 | 0.645 | 0.458 |
| 1 | -0.092 | -0.130 | -0.062 | -0.087 | 0.111 | 0.174 | 0.751 | 0.533 |
| 2 | -0.092 | -0.130 | -0.038 | -0.053 | 0.072 | 0.095 | 0.836 | 0.593 |

Reading the table row by row:

- **The target** is 1.41 times larger on the average-matched scale, at every
  half-life. The target does not depend on the half-life, because it uses
  on-drug visits only.
- **The mean slope** is also 1.41 times larger. The ratio of mean to
  target, which the paper calls the shortfall, is the same on both scales:
  13% at 0.5 week and 33% at 1 week. The shortfall is a property of the
  shape of the profile, not its scale.
- **Power** rises on the average-matched scale, from 0.155 to 0.265 at 0.5
  week. That is expected: the process is the peak-scale process at a larger
  strength.
- **The bound** falls by the same factor of 1.41. On the peak scale
  $c_{bm}$ could go to 0.645 at 0.5 week. On the average-matched scale it
  can go to 0.458. The bound on the largest correlation, $c_{bm}$ times the
  largest $g_t$, is the same on both scales.

## 7 Why paper 01 uses the average-matched scale

### 7.1 Comparing profiles fairly

Paper 01 compares profiles one at a time. The two other profiles it
studies already have $g_t = 1$ on drug.

- **Decaying profile.** $g_t = 1$ on drug, and it decays off drug at the
  carryover half-life.
- **Constant profile.** $g_t = 1$ at every visit after the first exposure.

Their on-drug average is 1 by construction. Their target is $-0.130$ at
$c_{bm} = 0.25$. On the peak scale, the proportional profile alone has a
smaller target, $-0.092$. So at 'the same' $c_{bm}$ the comparison would
pit a large effect against a small one.

The table shows what that does at a half-life of 0.5 week.

| Profile | Target | Mean slope | Power |
|---|---|---|---|
| Decaying | -0.130 | -0.118 | 0.283 |
| Proportional, peak scale | -0.092 | -0.080 | 0.155 |
| Proportional, average-matched | -0.130 | -0.113 | 0.265 |
| Constant | -0.130 | 0.000 | 0.050 |

On the peak scale the proportional profile appears to lose 45% of the power
of the decaying profile (0.155 against 0.283). On the average-matched scale
the loss is 6% (0.265 against 0.283). Most of the apparent loss was the
smaller target, not the shape of the profile. Average matching holds the
estimand fixed, so that a difference in power reflects the shape alone. The
constant profile has a mean slope of zero because its correlation is the
same on and off drug, and the on-minus-off contrast removes it.

### 7.2 The principle

The paper's rule is to fix the estimand first and then compare processes.
The estimand here is the interaction during exposure. Holding it fixed
across profiles means scaling each profile so that its on-drug average is
1. That is the average-matched scale.

## 8 What average matching costs

- **$c_{bm}$ is no longer the largest correlation.** At $c_{bm} = 0.25$ the
  largest correlation is $0.25 \times 1.41 = 0.353$. A reader who thinks of
  $c_{bm}$ as a ceiling needs to be told this.
- **The feasibility bound is lower,** by the factor 1.41. A setting that is
  valid on the peak scale can be invalid on the average-matched scale. The
  stop on an invalid matrix catches this, but each cell of the paper's grid
  must be checked before the run.
- **The scale depends on the design.** The on-drug average depends on how
  long participants stay on drug. A design with long exposures has a
  higher average, and so a smaller $k$. The same $c_{bm}$ therefore means
  a slightly different largest correlation in different designs. The peak
  scale has the same property, since the peak also depends on the design.

## 9 Choices still open

1. **One average for the design, or one per path.** The paper defines the
   scale as one allocation-weighted average over the design. gxn1 already
   scales its mean-shift channel by each path's own on-drug average. On the
   Hybrid design the two differ: the path averages of $g_t$ are 0.741 and
   0.677. One definition should be used for both channels. The design-wide
   average keeps the correlation at a visit the same on every path with the
   same drug history. The per-path average makes the target the same on
   every path. This is a Phase 0 decision.
2. **The serial correlation.** The numbers here use gxn1's current preset,
   $\rho = 0.8$. The paper will use $\rho = 0.7$. The factor $k$ does not
   depend on $\rho$, because it uses means only. Power and the bound do
   depend on $\rho$, and the Phase 0 reruns will recompute them.
3. **Implementation.** gxn1 needs an option for the average-matched scale,
   with tests. Until then the results can be computed, as here, by running
   the peak-scale code at strength $k c_{bm}$.

## 10 Summary

1. The profile has a shape, fixed by the mean drug response, and a scale,
   fixed by us. The two scales differ by a constant factor, 1.41 in the
   Hybrid design.
2. The scales describe the same processes. The average-matched process at
   strength $c$ is the peak-scale process at strength $1.41c$. Only the
   meaning of the label $c_{bm}$ changes.
3. The label matters because the paper compares profiles at a fixed
   $c_{bm}$. Average matching gives every profile the same target, so that
   differences in power reflect the shape of the profile. On the peak scale
   the proportional profile seemed to lose 45% of the decaying profile's
   power, but at a matched target it loses 6%.
4. The cost is a lower feasibility bound and a $c_{bm}$ that is no longer
   the largest correlation. Both are handled by stating the largest
   correlation and checking the bound for each cell.
