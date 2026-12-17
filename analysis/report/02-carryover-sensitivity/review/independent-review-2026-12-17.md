# Independent referee review of paper 02 (carryover sensitivity)
*2026-12-17 10:46 PST*

**Author:** pmsimstats team

**Material reviewed.** `draft.Rmd` (1,538 lines), the rendered
`draft.pdf` (2026-12-17 10:25, 25 pages), `shared-data.R`,
`supplement.Rmd` and `supplement.pdf` (rendered 2026-12-16 18:05, one
day older than the draft), `STYLE.md` and `NOTATION.md`. The earlier
review in `review/independent-review-2026-12-16.md` was not read, so
that this review is independent of it.

**Scope.** Passages marked `<!-- pending: ... -->` were not reviewed
for numbers or conclusions: the large-N size paragraph (draft.Rmd
710 to 726), Section 3.4.1 Dropout (1085 to 1123), the abstract, and
the size and dropout parts of Section 4.2 and Conclusions 5, 7 and 8.
Their placement and role are commented on where relevant.

**Evidence labels.** *Verified*: checked against the rendered PDF,
against data loaded through `shared-data.R` in R, or by a computation.
*Inspected*: read in the source and confirmed. *Inferred*: follows
from evidence but not checked directly. Locations are given as Rmd
line numbers (L) and rendered page numbers (p).

## 1 Summary and verdict

The manuscript asks which analysis of a biomarker-by-treatment
interaction gives a correctly sized and powerful test when the drug
effect carries over in aggregated N-of-1 trials. It compares an
on/off analysis, a robust on/off analysis, a known-half-life analysis
and a selected-half-life analysis on common random numbers. It
recommends the selected-half-life analysis in all three designs.

The study is careful in many respects. Every number is computed from
stored output, contrasts are paired, the benchmark analysis is
clearly separated from the candidates, the post hoc margin is
disclosed, and the 'partly by construction' caveat (L1238 to 1248) is
honest. The Methods are compact and mostly in ADEMP order.

The main weaknesses are in how the central result is stated and
supported, not in the simulation itself.

- The headline contrast, selected-half-life against robust on/off,
  is reported with three different poolings that give 5.9, 3.1 and
  1.1 points for what reads as the same quantity (Section 2, K7). The
  1.1-point average is driven by the composition of the grid: 29 of
  the 40 Hybrid settings have a true half-life of 0.5 week or less,
  where the gain is about zero. The gain is 4 to 7 points at a
  half-life of 1 week or longer (Verified). The figure that would
  show this is missing.
- The claim 'carryover costs power, not size' (L202, L1221) is not
  tested at $N = 35$ and 70. The base grid has null settings only at
  $t_{1/2} = 1$ week, and families 2 to 4 have none at
  $t_{1/2} = 0$ (Verified).
- Several conclusions are stated more broadly than the evidence:
  Conclusion 1 attributes the liberal random-intercept test to the
  missing residual correlation, though the supplement says three
  differences are confounded. Conclusion 2 says the model-based test
  rejects below nominal, though it rejects at 0.056 to 0.060 under
  the crossover design. 'Upper bounds' for power is contradicted by
  the paper's own baseline-visit check at $\rho = 0.9$.
- Four simulation runs used in Results (baseline visit, five further
  studies, large-$N$ null run in part, sample size in part) are not
  set up in Methods or in Table 4.
- A null rate of 0.077 to 0.080 for the robust analyses (multiple
  crossover, $\rho = 0.9$, $N = 70$) is folded into a range in
  Section 3.4.2 without comment (Verified).

**Submission-readiness grade, excluding the pending parts: C**
(major revision). No new simulation is required for most of the
remedies below. The work is to restate the main result by half-life
and design, align the conclusions with the evidence, move the size
check at large $N$ and the extra runs into Methods, and tighten the
floats. Once these are done and the rerun is in, the paper would be a
credible B.

## 2 Key features: articulation and justification

**K1. The question.** Which analysis gives a correctly sized test
with the most power for the interaction under carryover of unknown
half-life. First stated at L183 to 185 and, more precisely, in the
pending abstract (L106 to 107). Clearly articulated. The Introduction
states the question once and then the gap (L204 to 212). *Inspected.*

**K2. The four analyses as a ladder.** Stated at L232 to 245 and in
Table 3. The ladder idea, each analysis changing one thing, is clear
and is the paper's strongest organizing device. Two weaknesses. (a)
The decisive comparison for the recommendation, selected-half-life
against robust on/off, is not a step of the ladder. It appears only
as the diamond in Figure 4 and in prose at L1030 to 1048. Table 5
does not contain it. (b) The prose names ('selected-half-life
analysis') are never mapped to the float labels ('Weighted, AIC
$t_{1/2}$'). Table 3 lists only the float labels (p10). *Verified.*

**K3. Carryover is a question of power, not of size.** Asserted from
a heuristic argument at L195 to 202 and repeated as the first
sentence of the Discussion (L1221). The argument is sound for the
point estimate under $H_0$: with $c_{bm} = 0$ the true coefficient of
$bm_i X_{it}$ is zero for any $X$. It does not cover the standard
error, which depends on the residual structure that a misspecified
drug term leaves behind. The simulation does not test the claim at
$N = 35$ and 70. The base grid has nulls only at $t_{1/2} = 1$
(L536 to 537; Table 6 caption L885 to 887), and families 2 to 4 have
nulls at 0.2 to 4 weeks only. The only $t_{1/2} = 0$ nulls are in the
pending large-$N$ run. The claim should be stated as an argument plus
evidence from that run, or a $t_{1/2} = 0$ null setting should be
cited if one exists elsewhere. *Verified* (cell listing from
`lad_long`).

**K4. The robust standard error fixes size.** Stated at L662 to 677,
L1224 to 1228 and Conclusion 2. The supporting evidence ($\kappa$ of
1.05 to 1.10 for the model-based SE, 0.97 to 1.02 for CR2) is
clear. Two problems. (a) 'The model-based test is conservative' is
design-specific. Under the crossover design it rejects at 0.060 and
0.056 (Table S2), inside the band and above 0.05, and has higher raw
power than the robust analysis (0.525 against 0.476, L1326 to 1330).
Conclusion 2 ('rejects below its nominal rate') is therefore wrong
for the crossover design. (b) The robust analyses are themselves
conservative in the Hybrid families at $t_{1/2} = 0.5$: pooled size
0.036 to 0.046 in families 2 to 4, with a pooled MCSE of about 0.003
at 6,000 trials. 'Brings the pooled size of every analysis to 0.036
to 0.054' is presented as a success but the lower end is several
MCSEs below 0.05. *Verified* (family-level `lad_fam` values; Table
S2).

**K5. Modeling carryover recovers about a third of the loss.** Stated
at L900 to 902 and L1230 to 1232 (31 to 34 percent under Hybrid, 29
to 38 percent under OL+BDC). This is an important and under-discussed
result. Even a correctly specified drug term at the true half-life
recovers only a third of the loss. The paper never says why. The
likely reason is that carryover reduces the on/off contrast in
exposure itself, which is design information that no analysis can
restore. That reading has a design implication (spacing of the first
off-drug visit, as the crossover's 2.5-week spacing illustrates,
L339 to 342) that the Discussion does not draw. *Inspected*; the
explanation is *Inferred*.

**K6. Selection costs little.** Stated at L946 to 966 and Table 7.
Well supported: paired power changes of $-0.010$ to $+0.002$, size
changes of $-0.001$ to $+0.003$, and Table S4 showing that selection
does not recover the half-life. The equivalence device is weak: the
margin was chosen after the results (disclosed), and the same claim
is stated as '3 of 4 families within $\pm 0.01$' (L963, Conclusion 5)
and as 'within one paired SE in 4 of the four' (L1276). Use one
criterion. *Verified* (Table 7, p16).

**K7. The gain over the robust on/off analysis.** This is the result
on which the recommendation rests, and it is the least clearly
articulated. The same contrast appears as:

- $+0.059$ 'in the base grid' (L1032). This pools the six settings at
  $c_{bm} = 0.45$, $t_{1/2} = 1$ week over three designs (the
  'reference alternative').
- 3.1, 4.1 and 0.1 points 'by design' (L1034 to 1039), 'pooled over
  the alternative settings of the base grid'. This pools all eight
  alternative settings per design, including $t_{1/2} = 0$ and 0.5.
- 1.1 points over 40 Hybrid settings of families 1 to 4 (L1043 to
  1048, Section 4.2, Conclusion 5, abstract).

A reader sees 'in the base grid' attached to both 5.9 and 3.1/4.1/0.1
points and cannot reconcile them. The 1.1-point mean is an unweighted
average over a convenience grid: 29 of its 40 settings have
$t_{1/2} \le 0.5$ week (mean gain $-0.2$ to $-1.0$ point), and 12
are the pending dropout settings. At $t_{1/2} = 1$ week the mean gain
is 6.6 points (4 settings), at 2 weeks 5.3 and at 4 weeks 3.9
(Verified, `hy_cells` grouped by half-life). Excluding family 4 the
mean is 1.6 points. The phrase 'reaches 8.6 points at long
half-lives' refers to a setting at $t_{1/2} = 1$ week ($N = 35$,
$c_{bm} = 0.45$), not to the 2- or 4-week settings. The honest and
more persuasive statement is conditional: no gain at half-lives of
0.5 week or less, a gain of about 4 to 9 points at 1 week or more in
the designs with a discontinuation phase, none under the crossover
design. *Verified.*

**K8. The recommendation.** Stated at L1265 to 1333 and Conclusion 5.
Settled by the authors; comments are on execution only. (a) The two
properties offered (no pharmacokinetic input; size matching the
benchmark) do not distinguish the selected-half-life analysis from
the robust on/off analysis, which also needs no half-life and holds
size. The real argument is a risk profile: a bounded loss (at most
3.0 points, at $t_{1/2} \le 0.5$) against a gain of 4 to 9 points
when the half-life is 1 week or longer. State it that way. (b) 'It
also spares the analyst a decision, made before the data, on whether
carryover matters' (L1316 to 1317) is not a property that the robust
on/off analysis lacks. (c) The case for the crossover design rests
partly on the model-based on/off analysis 'rejecting at 0.056 to
0.060' (L1329); those rates are within the paper's own band, so the
argument should rest on the robust on/off comparison alone. (d) The
estimation caveat says the coefficient 'does not in general estimate
$\theta$', yet Table 6 shows a bias of only $-0.02$ to $-0.15$ on
$\theta = -3.6$ (at most 4 percent). The real shortfall is the
standard error ($\kappa = 0.90$) and coverage (0.922) in the
reference setting, and the supplement (S, 'The calibration ratio')
says the mean-SE $\kappa$ is biased downward and rises to 0.98 to
1.02 with the root mean square. The caveat should be restated around
coverage, with the RMS figure. *Verified* (Table 6, p14; supplement
p2 to 3).

**K9. Sample size.** Section 3.6 and Table 9 are clear. The
$1/c_{bm}^2$ scaling is correctly flagged as a property of the
fitted curve (L576 to 580, L1174 to 1175). The required $N$ (68 to
490) lies well above the $N$ at which size was studied (35, 70); the
paper sees this (L711) but places the check in Section 3.1, before
sample size is introduced. *Inspected.*

**K10. The baseline row and 'upper bounds'.** Introduced in the Terms
table and in one sentence at L466 to 467, examined in Section 3.5,
and invoked as making all power values 'upper bounds' (L423 to 424,
L1350 to 1355, Conclusion 8, abstract). The paper's own check
contradicts the general claim. With a generated baseline visit, power
was 0.342 against 0.410 at $\rho = 0.5$, 0.456 against 0.463 at 0.7,
and 0.838 against 0.795 at 0.9 (Table S11). At $\rho = 0.9$ the
noise-free row gives the lower power, so it is not an upper bound.
The main text reports these as ranges across $\rho$ (L1159 to 1162),
which hides the comparison, and omits the check's half-life (0.5
week). The size of the row's contribution to power is not reported
in the main text, although the setup chunk computes it (L68 to 94:
`bl_pow`, `bl_cell`, `bl_pow_rng` are never used). *Verified* (R,
`baseline-visit-rates.csv`; supplement p5 and p7).

**K11. Conditionality.** The dependence on the correlation encoding
and the 'partly by construction' point are stated clearly and often
(L227 to 230, L1238 to 1248, L1357 to 1360, Conclusion 8). Good. The
repetition could be reduced to Introduction, Discussion and one
Conclusion. *Inspected.*

## 3 Flow and order

**What works.** The Introduction moves from design to carryover to
the gap to the estimand. Methods follow designs, data-generating
mechanism, estimand and analyses, grid and performance measures.
Results 3.1 to 3.3 follow the ladder.

**Problems.**

1. *Terms before Aims.* Section 2.1 (a 16-row table) precedes Section
   2.2 Aims. ADEMP puts aims first. The aims also omit the sample-size
   and baseline-row work that appear as Results 3.5 and 3.6.
   *Inspected.*
2. *Results without Methods.* The baseline-visit check (3.5), the five
   further studies (3.4.2) and their designs (multiple crossover, with
   and without randomized order; dropout on the previous outcome;
   block-dependent dropout from 'a second implementation'; natural
   course amplitude) are described only in Results and the
   supplement. Table 4 lists none of them. *Verified.*
3. *Large-$N$ size check in the wrong section.* L710 to 726 sits in
   3.1 Size but is motivated by Section 3.6. Pending text aside, its
   place is after the sample-size table. *Inspected.*
4. *Concepts used before definition.* 'Reference alternative' is used
   in the Figure 4 caption (L620), L745 and Conclusion 8, and is never
   defined. 'Hybrid reference setting' is used at L663 before Table 6
   defines it (L883). The 0.04 to 0.06 tolerance appears first in the
   Figure 3 caption (L617) and is not in Methods. *Verified.*
5. *The random-intercept analysis has no settled role.* The
   Introduction and Methods say it is in the supplement (L119, L244).
   It is then the abstract's first result, appears in 3.1 and 3.4.1,
   and is Conclusion 1. Either promote it to rung 0 of the ladder in
   Methods, or remove it from the Abstract and Conclusions.
   *Verified.*
6. *Discussion order.* 'Related approaches not evaluated' comes after
   Limitations and is mostly a list. Comparison with the literature
   should follow the principal findings.
7. *Conclusions duplicate the Discussion.* Eight numbered conclusions
   of about 1,000 words restate Results with numbers. A journal
   Conclusions section is usually one paragraph.

**Proposed order.**

1. Introduction (unchanged, but move this study's own loss figures at
   L221 to 224 to Results).
2. Methods: 2.1 Aims (including sample size and the baseline row);
   2.2 Designs; 2.3 Data-generating mechanism; 2.4 Estimand and
   analyses (Table 3 with both names); 2.5 Scenarios and runs (one
   table listing every run: families 1 to 4, sample-size run,
   large-$N$ null run, baseline-visit run, five further studies);
   2.6 Performance measures (define the reference alternative, the
   reference setting, and one size criterion). Terms table at the end
   of 2.4 or as a glossary before the Introduction.
3. Results: 3.1 Size at $N = 35$ and 70; 3.2 Power and the loss to
   carryover; 3.3 Gain of the selected-half-life analysis over the
   robust on/off analysis by half-life and design (new figure); 3.4
   Cost of selection, including coverage; 3.5 Robustness (families
   2 to 4, further studies); 3.6 The baseline row; 3.7 Sample size
   and size at large $N$.
4. Discussion: principal findings; comparison with literature;
   recommendation; implications for design; strengths; limitations;
   future work.
5. Conclusions: one paragraph.

## 4 Mathematics

**Equation 1** (L350 to 353). Clear. The sign convention is stated.
NOTATION.md writes the outcome $Y_{it}$ and flags $\mathrm{Sx}$
outside code as a lint category (`bare-Sx`); the draft uses
$\mathrm{Sx}_{it}$ in Equations 1 and 5. The lint passed, so the rule
is apparently not enforced in display math. *Inspected* (NOTATION.md
L130, L322; `notation-lint.pl` returned clean).

**Gompertz mean curves.** Not given. Table 2 lists 'max, rate,
displacement' without the formula or the clock of each process (time
on drug, expectancy clock, calendar week). The parameters are
uninterpretable without it. Add the one-line formula $G(t; m, d, r)$
and the clocks, or cite the supplement. *Inspected.*

**Equation 2** (L361 to 369). Clear. It should state that $B_i$ is
independent of $BL_i$, $PB$ and $TV$ (the predictive-only condition).
*Inspected.*

**Equation 3** (L374 to 378) and **Equation 6** (L456 to 464). The
same decay is written as $\exp(-\lambda t_{sd})$ in one and
$2^{-t_{sd}/h}$ in the other. NOTATION.md writes $D_{bc}$ with
$e^{-\lambda t_{sd}}$ at $t^a_{1/2}$. More useful: write
$D_{bc,it}(h)$ as the profile of Equation 2 divided by $c_{bm}$ at
analysis half-life $h$. That makes the 'correct specification by
construction' point of L1238 to 1243 visible at a glance.
*Inspected.*

**Equation 4** (L431 to 434). Correct as the slope of the on-drug
outcome on the standardized biomarker (Inspected). NOTATION.md
reserves $\theta$ for a generic coefficient and writes the calibrated
value as $\theta_{\text{true}}$. The text calls the 'target of
inference' a correlation and then evaluates a test, not an estimator
(L519 to 525). Say once that the target is the test of
$H_0: c_{bm} = 0$ and that $\theta$ is used for bias and coverage of
the exposure-weighted analyses.

**Equation 5** (L441 to 445). Three notation departures from
NOTATION.md: $bm_i$ for the standardized biomarker (NOTATION $b_i$),
$\beta_t$ for the time coefficient (NOTATION $\beta_T$, 'not
$\beta_t$'), and $\beta_{bm}$ for the biomarker main effect. The last
is a collision: NOTATION.md reserves $\beta_{bm}$ for the
mean-moderation multiplier and uses $\beta_B$ for the main effect.
The working CAR(1) parameter is not named ($\rho_a$ in NOTATION).
*Inspected* (NOTATION.md L171, L176, L226, L227, L232).

**Equation 7** (L501 to 507). Correct and concise. Two points. (a)
The candidate set excludes $h = 0$, although the text notes that
$D_{bc}(h) \to D_{it}$ as $h \to 0$ (L466). Including 0 would let
selection fall back to the on/off term and would nest the robust
on/off analysis, which strengthens the dominance argument of K8. The
reason for excluding it should be stated. (b) The upper edge of the
grid (2 weeks) is below the family 2 value of 4 weeks; this is noted
(L547) but its consequence for the 4-week results is not discussed.
*Inspected.*

**Symbol $h$.** Introduced for the analysis half-life alongside
$t^a_{1/2}$ and $\hat t^a_{1/2}$. NOTATION.md retired $h_t$ because of
a collision with the drug-response time course $h(t)$. Minor.
*Inspected.*

**Inline mathematics.** $\theta$, $\kappa$ and the bands are used
consistently. The $(c_{bm}\sigma_{BR})^2 \approx 13$ at L421 is
correct ($0.45^2 \times 64 = 12.96$). *Verified.*

## 5 Floats

### Main text

**Figure 1** (schedules, p7). Necessary and clear. Placed at first
citation. Two improvements: draw the baseline row at week 0, since
every analysis includes it; and mark the first off-drug occasion
spacing (1 week against 2.5 weeks), which carries the design argument
at L339 to 342. *Verified.*

**Figure 2** (process means, p8). Useful but the weakest figure. The
legend says 'Natural history' and the axis 'Component mean', while
the text says 'natural course' and 'process'. The grey shaded bands
are not explained in the caption. The lines join occasions across
gaps, so the dashed no-carryover line appears to rise between weeks
12 and 16. The drop of the on-drug mean from 10.2 at week 10 to 4.2
at week 16 (re-exposure restarting the Gompertz curve) is unexplained
and will puzzle readers. Fix the labels and caption, or merge it into
Figure 1 as a second panel, or move it to the supplement. *Verified.*

**Figure 3** (size by family, p12). Clear. Problems: a second
tolerance (0.04 to 0.06) is introduced in the caption that Methods
never define; the rotated axis labels are small; family 4 is
pending. Consider showing the two-MCSE band for the pooled MCSE
instead, so one criterion governs the paper. *Verified.*

**Figure 4** (power by family, p14). Dense but informative. The
families have different reference alternatives ($c_{bm} = 0.45$ at
1 week; 0.25 at 0.5 week and others), so the upper panel invites a
cross-family comparison that is not meaningful. The caption should
state each family's reference alternative. The decisive contrast is
the diamond; it deserves its own figure (below). *Verified.*

**Figure 5** (power against half-life, p15). The most informative
figure in the paper. It stops at 1 week and shows only $N = 70$.
Extend it, or add a companion figure, showing the paired gain of the
selected-half-life over the robust on/off analysis against the true
half-life (0, 0.2, 0.5, 1, 2, 4 weeks; families 1 and 2), by design,
with paired-SE bars. That figure would carry the main result (K7).
*Verified.*

**Table 1** (terms, p6). Necessary (settled). The caption's mention of
'older codes, such as A0 to A4' is housekeeping that belongs in the
data availability statement or the supplement. 'Repeatable share' and
'Decaying profile' are used once each. The table defines the
two-MCSE band but not the 0.04 to 0.06 tolerance, the reference
alternative or the reference setting. *Verified.*

**Table 2** (parameters, p9). Clear. The caption and L415 say the
values are those of Hendrickson et al. NOTATION.md describes the
published process as compound symmetry with $\rho_{cs} = 0.8$ and a
constant cross-component correlation; the AR(1) $\rho = 0.7$ and the
separable $c_1 = 0.2$ rows are therefore not theirs. Restrict the
attribution to the Gompertz, SD, baseline and biomarker rows.
*Inferred* (NOTATION.md L635; not checked against the publication).

**Table 3** (analyses, p10). Necessary. It lists only the short float
labels; add a column with the prose name. It cites Equation 7 before
Equation 7 is displayed (forward reference). *Verified.*

**Table 4** (families, p11). The Trials column is 500 in every row
and carries no information. The table omits the number of settings
per family, the designs and $N$ of families 2 to 4, and every run
outside families 1 to 4. Recommend replacing it with a complete run
table (see Section 3). *Verified.*

**Table 5** (paired steps, p13). Clear and well captioned. Add a row
for the robust on/off to selected-half-life contrast, which is the
one the recommendation rests on. Negative values print with a
hyphen rather than a minus sign. *Verified.*

**Table 6** (Hybrid reference setting, p14). Informative. Empirical
SD, mean SE, $\kappa$ and bias carry no MCSE, although Section 2.7
promises one for every measure (L589). The Type I column has values
only in the last block, which is explained. 'Bias' for the
selected-half-life analysis is small and contradicts the prose that
the coefficient 'does not in general estimate $\theta$' (K8d).
*Verified.*

**Table 7** (size equivalence, p16). Correct but could be one
sentence plus a row in Table 5. Four decimals overstate the precision
of a 500-trial rate. *Verified.*

**Table 8** (coverage, p16). Necessary for the estimation caveat. The
degrees of freedom are recovered from stored $t$ and $p$, giving a
lower and upper bound. This reconstruction should be explained as a
limitation of the stored output, and coverage MCSE should be shown
(about 0.0045 per 500-trial setting near 0.95; *Inferred*).
*Verified* (table content).

**Table 9** (sample size, p18). Clear, with Monte Carlo intervals.
It floats above the Section 3.6 heading; acceptable. The caption is
complete. *Verified.*

**Missing main-text float.** The gain-by-half-life figure described
under Figure 5. Table S3 (size-adjusted power) is also a candidate
for the main text: it is the standard fair comparison between tests
with different sizes, and the main text never cites it. *Inspected.*

### Supplement

**Table S1** (notation). Clear; follows the main-text symbols, so it
inherits the departures listed in Section 4. *Verified.*

**Table S2** (base-grid nulls). Necessary; cited. *Verified.*

**Table S3** (size-adjusted power). Important and uncited in the main
text. It shows, for example, the selected-half-life analysis above
the random-intercept analysis by 0.096 to 0.114 at $N = 70$,
$c_{bm} = 0.45$ in all designs. *Verified.*

**Table S4** (selected half-life). Necessary; cited. *Inspected.*

**Tables S5 and S6** (single settings of family 2). Could be merged
into S7 and S8. *Inspected.*

**Tables S7 to S9** (families 2 to 4). Cited. S9 is pending.
*Inspected.*

**Table S10** (large $N$). Pending. Its role in the argument is
essential (K9). *Inspected.*

**Table S11** (baseline visit). Cited only as '(supplement)'. Cite by
number. Its content contradicts 'upper bounds' (K10). *Verified.*

**Tables S12 to S14** (further studies). Not cited by number in the
main text. S14 contains the 0.080 null rate (multiple crossover,
$\rho = 0.9$). *Verified.*

**Table S15** (sample size, robust on/off). Cited. *Inspected.*

**Figures S1 and S2** (heat maps). Not cited in the main text; they
overlap Figure 5. *Inspected.*

**Figure S3** (calibration ratio). Not cited in the main text; it
supports K4 and K8d and should be cited. *Inspected.*

**Figure S4** (power curves). Cited as 'the supplement'. Cite by
number. *Inspected.*

The supplement PDF predates the draft PDF by a day; re-render both
together before submission. *Verified* (page footers).

## 6 IMRaD element checklist

**Introduction**

- Background on aggregated N-of-1 trials and carryover: present.
- Gap (no study tests the interaction under carryover): present
  (L204 to 212).
- Objective: present (L183 to 185), but the aims are in Methods and
  incomplete.
- This study's own results quoted in the Introduction (L221 to 224):
  misplaced.

**Methods (ADEMP)**

- Aims: weak (after Terms; omit sample size and baseline row).
- Data-generating mechanisms: present for families 1 to 4; missing for
  the baseline-visit run and the five further studies; Gompertz form
  missing.
- Estimand: present but blurred between correlation, $\theta$ and a
  test (Section 4).
- Methods (analyses): present and clear (Table 3, Equations 5 to 7).
- Performance measures: present; MCSE promised for every measure but
  not shown for $\kappa$, bias, empirical SD or coverage.
- Number of repetitions: present (500); justification is limited to
  the MCSE of a single rate (L591 to 592). There is no statement of
  the precision targeted for the key paired contrast (paired SE about
  0.009 to 0.013 against a gain of a few points).
- Monte Carlo error handling for correlated settings: present
  (shared streams disclosed, L594 to 597).
- Random-number generation, seeds and stream design: weak (shared
  streams mentioned; generator and seeding not described).
- Software (R version, `nlme`, `clubSandwich`, simulation package):
  missing from the main text; only 'the supplement lists the
  software' (L1515).
- Non-convergence handling: present for the selected-half-life
  analysis (L597 to 602); not stated for the others, nor how failed
  fits enter the rates.
- Definitions of reference alternative, reference setting and size
  criterion: missing.

**Results**

- Each subsection set up by Methods: weak (3.4.2 and 3.5 are not).
- Size: present; the $t_{1/2} = 0$ comparison at small $N$ is
  missing.
- Power and its loss to carryover: present.
- Main comparison stated once with a clear pooling: weak (K7).
- Monte Carlo error shown: present for rates; missing for other
  measures.

**Discussion**

- Principal findings: present (4.1).
- Comparison with literature: weak (a list in 4.4, after Limitations;
  one substantive contrast with Blackston et al.).
- Strengths: missing.
- Limitations: present and candid.
- Implications for practice: present (4.2); implications for design
  (spacing of the first off-drug visit, K5): missing.
- Future work: missing as a paragraph (selection-aware intervals,
  validation of the correlation encoding against data, a fresh-seed
  confirmation are each mentioned only in passing).

**Conclusions**

- Present but long; duplicates Discussion; Conclusions 1 and 2 contain
  statements not supported as written (Section 7).

**Declarations**

- Present. Competing interests, contributions and acknowledgements are
  placeholders, as expected at this stage.

## 7 Other clarity and correctness issues

1. **Conclusion 1 misattributes the cause** (L1398 to 1403). It says
   the random-intercept analysis 'lacks the residual correlation that
   the on/off analysis adds'. The supplement says the two analyses
   differ in three respects at once (software and degrees of freedom,
   residual correlation, expectancy term with exclusion of never-
   exposed patients) and that 'We did not separate the three'. L655
   makes the same attribution. Its last sentence compares power with
   a liberal test, which the supplement itself calls 'not like for
   like'. *Verified* (supplement p3).
2. **Conclusion 2 is wrong for the crossover design** (L1404 to 1405);
   see K4. *Verified.*
3. **Unflagged size excess in further studies** (L1146 to 1148).
   'The robust analyses reject at 0.028 to 0.080 under the null'
   includes 0.077 to 0.080 for all three robust analyses in the
   multiple crossover at $\rho = 0.9$, $N = 70$. L1129 says the
   multiple crossover 'keeps its size'. Name the setting and discuss
   it. *Verified* (R, `fc_n`).
4. **Rounding hides band excursions** (L648 to 651). Ranges printed to
   two decimals ('0.03 to 0.06') conceal 0.064 for the
   selected-half-life analysis at Hybrid $N = 70$. Use three decimals
   as elsewhere. *Verified.*
5. **Rendering artifacts.** '1% to 1%' (L899 to 900, p13). 'A
   negative loss is a gain' (L224) is orphaned, since no loss is
   negative. Mixed '%' and 'percent', and mixed '3 of the four' and
   'the 4 families'. Hyphen-minus in tables. *Verified.*
6. **'At the half-lives studied, about half the drug effect persists'**
   (L340 to 342). True at 1 week; at 0.5 week a quarter persists
   after one week. *Verified* by computation ($2^{-2} = 0.25$).
7. **'By design it gains'** (L1034). Ambiguous ('by design' reads as
   'intentionally'). Write 'In each design'. Also mixed signs:
   '3.1', '4.1', '+0.1'. *Inspected.*
8. **'Which has the same inference'** (L1030). Unclear; say 'which
   uses the same robust standard error'. *Inspected.*
9. **Measurement-error framing** (L197 to 199). The Introduction says
   the interaction estimate is 'biased toward zero'. The Methods say
   the on/off coefficient is 'the coefficient of a different term'
   and does not target $\theta$ (L523 to 524). Reconcile: the
   attenuation statement is about the test's noncentrality, not an
   estimator's bias. *Inspected.*
10. **Severity-dependent dropout framing** (L1362 to 1364, not pending
    as written). It says dropout 'depends on a variable that the
    analyses do not include'. Dropout rises with baseline severity,
    and the baseline row includes the baseline score as an outcome, so
    the mechanism is missing at random given observed outcomes. The
    statement may be wrong; check and restate. *Inferred.*
11. **Dead code in the setup chunk** (L68 to 94). `bl_pow`, `bl_cell`,
    `bl_pow_rng`, `bl_size_with_rng`, `blv` are computed and never
    used except `blv_rates`. Either report the baseline-row
    contribution to power (with and without the row) in Section 3.5,
    which is what the code prepares, or delete it. *Inspected.*
12. **Conclusion 5 and the HTML comment** (L1459 to 1463). The comment
    refers to a withdrawn claim. Make sure it does not survive into a
    submission copy. *Inspected.*
13. **Abstract role (pending).** At about 600 words it is two to three
    times the length allowed by *Statistics in Medicine* or *Trials*.
    Its Results lead with the random-intercept analysis, which the
    Methods place in the supplement, and its Conclusions are framed
    for Hybrid while recommending all three designs. When finalized,
    it should lead with K7 stated by half-life. *Verified* (word
    count of the rendered abstract, about 600).
14. **Length.** The rendered text from Introduction to Conclusions,
    including captions, line numbers, footers and axis text, is about
    9,300 words. The true count is below that and within the 10,000
    word target. *Verified* (upper bound by `wc`).
15. **Results opening** (L606 to 608). 'A difference smaller than
    0.022 should not be read from one setting' belongs in Section 2.7.
    *Inspected.*
16. **'At 4 weeks the margin is similar'; 'within Monte Carlo error of
    each other'** (L1065 to 1067). STYLE.md requires the number beside
    each characterization. *Inspected.*

## 8 Prioritized recommendations

1. **Restate the central result by half-life and design.** Replace the
   three poolings of the selected-half-life against robust on/off gain
   (L1030 to 1048, L1306 to 1317, Conclusion 5, abstract) with one
   statement conditional on the true half-life: about zero at 0.5
   week or less, 4 to 9 points at 1 week or more under Hybrid and
   OL+BDC, about zero under the crossover design. Report the 40-setting
   mean only as a secondary summary, with its composition stated, or
   drop it. Add a figure of the paired gain against true half-life
   (families 1 and 2) by design, next to Figure 5.
2. **Define the poolings.** In Section 2.7, define 'reference
   alternative' (per family), 'reference setting' (Hybrid, $N = 70$,
   $c_{bm} = 0.45$, 1 week) and the meaning of 'in the base grid'.
   Use them consistently in L745 to 757, L1032 to 1042, Figure 4 and
   Conclusion 8.
3. **Fix Conclusions 1 and 2.** Conclusion 1: drop the causal
   attribution to residual correlation (or separate the three
   differences), and drop the power comparison with a liberal test.
   Conclusion 2: restrict 'conservative' to the designs with a
   discontinuation phase and report the crossover rates. Then reduce
   the Conclusions to one paragraph.
4. **Qualify 'carryover costs power, not size'.** In L195 to 202 and
   L1221, state it as an argument about the estimate, note that the
   base grid has no null at $t_{1/2} = 0$, and point to the large-$N$
   rerun (pending) for the direct comparison.
5. **Correct the 'upper bounds' claim.** In L423 to 424, L1350 to
   1355, Conclusion 8 and the abstract, say that a noise-free baseline
   row raised power at $\rho = 0.5$ and lowered it at $\rho = 0.9$.
   Report Table S11 by $\rho$ in Section 3.5, with the half-life, and
   report the contribution of the row itself (code at L68 to 94).
6. **Put every run in Methods.** Replace Table 4 with a run table
   (families 1 to 4 with designs, $N$, $c_{bm}$, $t_{1/2}$ and number
   of settings; sample-size run; large-$N$ null run; baseline-visit
   run; the five further studies). Add the corresponding aims to
   Section 2.2 and move Aims before Terms.
7. **Report the size excess in the multiple crossover at
   $\rho = 0.9$** (L1146 to 1148, Table S14) and reconcile with 'keeps
   its size' (L1129).
8. **Rework the estimation caveat** (L1281 to 1294, Conclusion 5).
   Base it on coverage and the RMS calibration ratio, not on bias,
   which Table 6 shows is at most 4 percent.
9. **Strengthen the recommendation's rationale** (L1271 to 1279). State
   the risk profile (bounded loss, larger gain at long half-lives);
   delete 'spares the analyst a decision' or show what it adds over
   the robust on/off analysis; rest the crossover case on the robust
   on/off comparison only. Explain why $h = 0$ is not a candidate in
   Equation 7.
10. **Use one size criterion.** Choose between the two-MCSE band, the
    0.04 to 0.06 tolerance and the $\pm 0.01$ margin, define it in
    Section 2.7, and use it in Figure 3, L653, L963, L1276 and
    Conclusion 5.
11. **Map the names.** Add the prose name to Table 3 and use the same
    names in figure legends, or define the short labels once.
12. **Align notation with NOTATION.md**: $Y_{it}$ for the outcome,
    $b_i$ for the standardized biomarker, $\beta_T$ for time,
    $\beta_B$ for the biomarker main effect, one form for the decay,
    and $t^a_{1/2}$ rather than $h$. Add the Gompertz formula and the
    clock of each process.
13. **Show MCSE for every reported measure** (Tables 6 and 8) and state
    the software, versions and seeding in Section 2.7.
14. **Add Discussion elements**: a paragraph comparing findings with
    Blackston et al., Gärtner et al. and Liao et al. after Principal
    findings; a strengths paragraph; a design implication from K5
    (spacing of the first off-drug visit); a future-work paragraph.
15. **Fix Figure 2** (labels, shading, re-exposure) or move it to the
    supplement; draw the baseline row in Figure 1.
16. **Promote or cite Table S3** (size-adjusted power), and cite
    Tables S11 to S14 and Figures S3 and S4 by number.
17. **Correct small errors**: '1% to 1%' (L899), the orphan sentence at
    L224, 'about half' at L340, 'by design' at L1034, two-decimal
    ranges at L648 to 651, hyphen-minus in tables, mixed '%' and
    'percent', the Hendrickson attribution of $\rho$ and $c_1$ in
    Table 2, and the dead setup code.
18. **When the rerun lands**, restate the large-$N$ paragraph in the
    sample-size section, rewrite the abstract to about 250 words
    around recommendation 1, and recheck every family-4-dependent
    number (the 40-setting mean, Table 5 column 4, Table 7 row 4, the
    0.036 lower bound of pooled size).
