---
linestretch: 1.2
geometry: 'left=0.5in,right=2in,top=1in,bottom=1in'
---

# Paper 02: independent review of concepts, order, mathematics and floats
*2026-12-16 17:05 PST*

pmsimstats team

## Conventions of this review

Line numbers are source lines of `draft.Rmd` (written 'L123') or of
`supplement.Rmd` ('S-L123'). The rendered PDF carries its own line
numbers. Those are not used here. Page numbers ('p. 25') refer to
`draft.pdf` as rendered on 2026-12-16 10:16 PST (57 pages).

Evidence labels:

- **Verified**: I checked the value against the rendered PDF, a stored
  CSV, or by hand calculation.
- **Inspected**: I read the source (Rmd, `shared-data.R`, a script) and
  confirmed the point.
- **Inferred**: the point follows from the surrounding evidence but I
  did not test it.

Statements about where text, symbols or floats appear (Sections 2, 3
and 5) are inspected unless marked otherwise. Numbers printed by inline
R agree with the stored summaries by construction. I checked the stored
data directly only for the graded
null rates, the baseline-visit rates and the extension-study labels.
Other numbers were checked for internal consistency between text,
tables, figures and supplement.

Word counts come from converting the knitted `draft.tex` to Markdown
with pandoc and counting words per heading. Table text and captions are
included. The total is about 22,700 words, of which 691 are references
and 218 are Declarations. The main text proper is therefore about
21,800 words, more than twice the 10,000-word target (verified).

## 1. Summary and verdict

The manuscript is more than twice the 10,000-word target, one main
figure is empty, several summary claims contradict its own tables, and
size above $N = 70$ is not settled in the two designs with a
discontinuation phase. The underlying study is sound in outline: paired
fits, honest Monte Carlo error, and a clear message that CR2 is needed
for size and that modeling carryover recovers only part of the lost
power.

**Verdict: major revision.**

## 2. Concept inventory

Each entry gives the first mention, the definition, the current
carriers, the minimal need and the placement.

**C1. Three designs that differ in post-discontinuation information.**
First mentioned L253 ('Hybrid design'). Defined L543-L589. Carried by
Section 2.3 text, Table 2 entries L485-L487 and Figure 1 (one Hybrid
path only). Minimal need: one paragraph plus a small schematic of the
on/off schedules of every path of the three designs. No such schematic
exists, and the design paragraph has to carry it in prose. Main text.

**C2. The correlation encoding with the decaying profile.**
First mentioned L256-L260. Defined L593-L606 and Table 2 (L480-L481).
Carried by text in the Introduction, Section 2.4, Table 2 and the
Discussion (L2876-L2882). Minimal need: one numbered piecewise equation
(on drug, off drug after exposure, before exposure). Main text.

**C3. Carryover as a decay function with a half-life.**
First mentioned L207-L213. Defined L673-L701 (two displays). Carried by
Section 2.4. Minimal need: the exponential form as one equation. The
Weibull form can be inline or in the supplement, because it serves only
family 2 and the graded study. Main text, Weibull to supplement.

**C4. The estimand and the test target.**
First mentioned L251. Defined L706-L729. Carried by Section 2.5 text,
Table 7 (Bias column) and Table 13. Minimal need: one equation for
$\theta = -c_{bm}\sigma_{BR}$ and three sentences on the difference
between testing $c_{bm} = 0$ and estimating $\theta$. The estimand is
named two ways: $c_{bm}$ as the target (L706, Table 2 L479) and $\theta$
on the calibrated scale (L709). Name one and derive the other. Main
text.

**C5. The analysis model and the exposure-weighted predictor.**
First mentioned L319-L321. Defined L731-L747 (as R code) and L893-L917.
Carried by Table 4, Section 2.5 and the Section 4.2 display. Minimal
need: one numbered model equation and one numbered equation for
$D_{bc}$, with the binary indicator as its limit. Main text.

**C6. The baseline row and what it assumes.**
First mentioned L139-L140 and L290. Defined L742-L747 and Table 2
(L501-L504). Carried by Section 3.6 (L2375-L2433), Table 12, and
'upper bound' statements at L180, L670, L1976, L2431 and L3263.
Minimal need: four sentences in Methods and one Results paragraph with
the key contrast. Main text (short). Table 12 to the supplement.

**C7. Working-covariance mismatch and the CR2 remedy.**
First mentioned L302-L312. Defined L839-L891. Carried by Sections 2.5.3
and 3.2, Figure 2, Table 6 and Figure 8. Minimal need: a short
paragraph and the size figure. Main text.

**C8. Carryover costs power, not size.**
First stated L226-L235. Carried by the Introduction, the Discussion
(L2909-L2922) and Section 4.4 (L3150-L3156). Minimal need: a
three-sentence argument. Main text. Note that Table S9 (Section 6
below) puts this claim under strain at large $N$.

**C9. Exposure weighting at the true half-life recovers about a third
of the loss, and nothing under crossover.**
Defined and shown L1480-L1695. Carried by Table 7, Figures 4, 5 and 6,
the Discussion and Conclusion 3. Minimal need: one figure (power by
half-life) and a few sentences. Main text.

**C10. Choosing the half-life on the interaction-free model (A4b).**
First mentioned L325-L332. Defined L919-L975. Carried by Sections 2.5.5,
2.5.6, 3.3.2, Table S2 and Conclusion 4. Minimal need: one equation and
a paragraph on post-selection risk. Main text. Table S2 stays in the
supplement.

**C11. Selection inflates sampling variance, so the interval is too
narrow while the test holds.**
Defined L2435-L2556. Carried by Figure 8, Table 13, Section 3.3.2 and
the Discussion. Minimal need: one paragraph with the reference-setting
numbers. Main text (short). Figure 8 and Table 13 can go to the
supplement.

**C12. Robustness under stress scenarios and extension designs.**
Defined L999-L1081 and L1787-L2373. Carried by Sections 3.4 and 3.5,
Tables 8 to 11, Figure 7 (empty), Tables S3 to S6. Minimal need: one
summary table or figure of A4b minus A2b and size, by scenario. Main
text (brief). Details to the supplement.

**C13. The recommendation depends on design and half-life.**
Stated L163-L187, L2708-L2714, L2956-L3030 and Conclusion 5. Minimal
need: one paragraph in the Discussion. Main text.

**C14. Sample size for 80 percent power.**
Defined L1083-L1105 and L2757-L2858. Carried by Table 16 and Figure 9.
Minimal need: one of the two floats, not both. Main text.

**C15. Monte Carlo design: common random numbers, paired standard
errors, shared streams, bands.**
Defined L420-L428, L1107-L1150 and Table 2. Minimal need: about 150
words. Main text.

**C16. The starting analysis (A0b) is liberal.**
First mentioned L138. Defined in the supplement (S-L63-S-L116). Carried
also by Figures 2 and 8, Tables 11 and 14 and Section 3.2. Minimal need:
one main-text sentence. Supplement.

**C17. Size-adjusted power.**
Defined L2716-L2755 and Table S8. Supplement.

**C18. Scope: a predictive-only biomarker.**
L338-L351, L2997-L3006 and Conclusion 6. Minimal need: three sentences.
Main text.

**C19. Corrections to the simulation code.**
L353-L357 and L1152-L1195. Minimal need: one sentence in Methods.
Supplement.

## 3. Order and readability

### Used before defined (inspected)

- $c_{bm}$ at L227, defined at L259 and L450.
- A3b at L234, defined at L320.
- 'Hybrid', 'OL+BDC', 'crossover' at L253-L270, defined at L543-L589.
- 'base grid' at L267, defined at L1010.
- `corCAR1` at L301, explained at L843.
- AIC, ML and REML are never expanded.
- Table 1, Table 2 and Table 4 are first cited in the Introduction
  (L293, L364-L365), and the reader meets 40 term definitions before
  the Aims.

### Introduced and never used again (inspected)

- 'behavioral scenarios' (L214).
- 'proportional profile' (L605).
- 'parameter set 1' (L2763, L2845, L3242, L3254). There is no set 2 in
  this draft.
- 'The Hybrid run uses 1,000 to 5,000 repetitions with independent
  seeds' and 'the supplementary size diagnostic uses 2,000' (L416-L418).
  Neither run appears later.
- `bm:L` and `bm:t_{sd}` (L991). $L$ is never defined.
- 'Kenward-Roger' (L883-L886), mentioned and set aside.
- 'Repeatable share' (Table 2, L478, and L658-L670). It is used to say
  that it is zero.
- The patient-specific linear trend of 0.3 units per week (L2942-L2944).
  No Methods or Results section reports this run (verified by search).

### Results whose purpose is not stated in advance

- The extension studies are motivated as answers to 'a request from a
  reviewer of an earlier draft' (L1969-L1970) and 'a collaborator'
  (L2065). A journal reader needs the scientific question.
- The baseline-visit check (L2390-L2418) and size-adjusted power
  (L2716-L2755) appear without a forward pointer from the Methods.
- Methods sections report results: the RMS variant of $\kappa$
  (L858-L868) and the non-convergence count (L1115-L1123).

### Repeated explanations (inspected)

- A3b is 'a true-half-life benchmark, not a candidate analysis', or no
  analyst knows the half-life: L323, L498, L791, L820, L911, L1223,
  L1694, L2714.
- A0b is liberal so its power is not comparable: L1244, L1305, L1419
  (caption), L1585, L1593 (caption), L2614, L2716, supplement captions.
- 'Each analysis changes one thing from the one before': L289, L789,
  L817, L1221.
- The two groups of analyses are defined five times: Abstract, L295-L332,
  L520-L534, L806-L825, L1219-L1226.
- CR2 is defined three times: L307-L310, L873-L881, Table 2 (L506).
- The baseline row is defined at L290, L501, L742-L747 and L2378-L2385.
  'Upper bound' appears five times in prose.
- ML selection then REML refit: L947-L952, Table 4, L2929-L2930,
  L2969-L2973, L3192-L3194.
- Common random numbers and paired errors: L420-L423, L1135-L1149,
  L492.
- The recommendation is stated in full four times: Abstract,
  L2708-L2714, L2956-L2979 and Conclusion 5.
- 'In plain terms' occurs eight times. Each restates the preceding
  paragraph.
- Conclusions 1 to 8 (860 words) repeat Section 4.1 almost line for line.

### Breaks in the line of argument

- Section 3.1 'at a glance' reports the whole ladder over all families
  before Sections 3.2 and 3.3 build it step by step. The same numbers
  then appear twice more (L1350-L1363 and L1461-L1472).
- Half-life and shape misspecification are split across Section 3.3.3,
  Section 3.4.1, Section 3.5.2 and Section 3.5.5.
- Dropout is split between Section 3.4.2 and Section 3.5.3.
- Calibration is split across Sections 3.2.1, 3.3.1, 3.3.2, 3.7 and 3.9.
- The 'four analyses' frame is broken by A0b, which the text says
  belongs in the supplement but which appears in Figures 2 and 8,
  Tables 11 and 14, and Section 3.2.
- Text and figures use 'groups' for the two sets of analyses. Figures 2
  and 3 label them 'Part 1' and 'Part 2', and L1225 and the heading at
  L2862 say 'part'.

### Proposed outline and word budget

The budget counts prose, captions and table text. References are
excluded.

- **Abstract** (250). Background, Methods, Results with three numbers,
  Conclusions conditional on design and half-life.
- **1 Introduction** (850). Aggregated N-of-1 trials and the
  interaction estimand. Why carryover costs power but not size (C8).
  Prior work in one paragraph. Aims.
- **2 Methods** (2,300 prose, 500 table text).

    - 2.1 Designs (300) with a schedule schematic as Figure 1.
    - 2.2 Data-generating process (650): the outcome equation, the
      decaying correlation (C2), the decay function (C3), Table 1
      (parameters, merged with a short notation list).
    - 2.3 Estimand and analyses (800): model equation, $D_{bc}$,
      selection rule, CR2. Table 2 (the four analyses, short columns).
    - 2.4 Scenarios (300): Table 3 (families, including the extension
      designs as rows).
    - 2.5 Performance measures and Monte Carlo design (250).

- **3 Results** (3,200 prose, 1,000 figure and table text).

    - 3.1 Size (700): A1b to A2b, Figure 2 (size by family). Large-$N$
      size stated here, not after the sample size.
    - 3.2 Power from modeling carryover (800): A3b and A4b, Figure 3
      (power by half-life and design), Table 4 (reference setting).
    - 3.3 Cost of selection and interval coverage (450).
    - 3.4 Robustness (750): one summary table across families 2 to 4
      and the extension designs.
    - 3.5 Baseline row (200).
    - 3.6 Sample size (300): Table 5.

- **4 Discussion** (1,500). Principal findings and the
  design-conditional recommendation (500). Relation to prior work
  (350). Limitations (650).
- **5 Conclusions** (200). One paragraph.
- **Declarations and data availability** (200).

Total: 10,000.

## 4. Mathematics

### Display equations

The main text has five displays. The supplement has no display
mathematics. None of the five is numbered.

**E1. Exponential decay (L677-L681).**
$\phi_{\exp}(t_{sd}) = \exp(-\lambda t_{sd})$, $\lambda = \ln 2 /
t_{1/2}$. Correct (verified). Unnumbered and never referenced by number.
It supports C3. Keep in the main text, numbered.

**E2. Weibull decay (L686-L690).**
$\phi_{\text{weib}} = \exp(-(\lambda_w t_{sd})^k)$ with $\lambda_w =
(\ln 2)^{1/k}/t_{1/2}$. Correct: at $t_{sd} = t_{1/2}$ the exponent is
$\ln 2$ and $\phi = 0.5$ (verified). The tail statement for $k < 1$ is
correct. Unnumbered. Supports family 2 and the graded study only. Move
to the supplement or reduce to one inline formula.

**E3. Calibration ratio (L849-L851).**
$\kappa = \overline{\widehat{SE}} / SD(\hat\beta_{bm:X})$. Correct as a
definition. The Jensen argument that the mean SE understates the root
mean square SE (L858-L860) is correct (inspected). Unnumbered. Supports
C11. Keep the definition inline. Move the RMS sensitivity paragraph
(L858-L868) to
the supplement.

**E4. Half-life selection (L927-L931).**
$\hat t^{a}_{1/2} = \arg\min_{h \in \mathcal{T}} \text{AIC}(M_0(h))$.
Correct as stated. Every candidate model has the same number of
parameters. The AIC penalty is therefore constant across
$\mathcal{T}$, and the rule is maximum likelihood over a grid, that is
a profile-likelihood choice of $h$ (inferred from the model forms in
Table 4). Saying so is shorter and more precise. Unnumbered. Supports
C10. Keep, numbered, and rename the rule.

**E5. Recommended model (L2961-L2964).**
Written in R formula notation inside a display (`~`, `:`). It repeats
the Section 2.5 content. It omits the intercept, the random intercept
and the residual structure, which the next sentence adds. Unnumbered.
Supports C13 by restating C5. Delete and refer to a numbered model
equation in Section 2.

### Important inline formulas

**F1. The correlation encoding (L259, L596).**
$\text{Cor}(B_i, BR_{it}) = c_{bm}\,\phi(t_{sd})$. Incomplete. The
decaying profile is piecewise: $c_{bm}$ on drug, $c_{bm}\phi(t_{sd})$
off drug after first exposure, 0 before first exposure (Table 2, L481).
The inline form leaves $t_{sd}$ undefined before exposure. The text
also uses $B_i$ here and $bm_i$ elsewhere. Write one numbered piecewise
equation with an exposure-state indicator.

**F2. Estimand (L709).**
$\theta = -c_{bm}\sigma_{BR}$. Correct for a standardized biomarker,
because $\mathbb{E}(BR_{it} \mid bm_i) = \mu_{BR,t} +
c_{bm}\sigma_{BR}\,bm_i$ on
drug, and the outcome is baseline minus the process sum (inspected).
The per-raw-unit value $\theta/15.4$ (L736) is correct. Promote to a
numbered equation with that one-line derivation.

**F3. Exposure-weighted predictor (L897-L900, L2967, Table 2 L500).**
Written as $(1/2)^{t_{sd}/t^{a}_{1/2}}$ and as
$2^{-t_{sd}/t^{a}_{1/2}}$. Both equal $\phi_{\exp}(t_{sd})$ at
$t^{a}_{1/2}$. Write $D_{bc,it} = \phi_{\exp}(t_{sd,it} \mid
t^{a}_{1/2})$ off drug after exposure, so that the link to E1 is
explicit. The limit $D_{bc} \to D$ as $t^{a}_{1/2} \to 0$ (L906-L908)
is correct for $t_{sd} > 0$ (verified).

**F4. Analysis model (L732).**
Given as an R call. Replace by a numbered equation:
$\text{Sx}_{it} = \beta_0 + \beta_b\,bm_i + \beta_t t + \beta_X X_{it}
+ \beta_{bm:X}\,bm_i X_{it} + u_i + \varepsilon_{it}$, with
$\text{Corr}(\varepsilon_{it}, \varepsilon_{is}) =
\varphi^{|t - s|}$ (continuous-time AR(1)). Note the symbol clash: the
`corCAR1` parameter and the decay function $\phi$ need different
letters.

**F5. Grid endpoints (L937-L943).**
$2^{-4} = 0.06$ and $2^{-1/2} = 0.71$. Correct (verified).

**F6. Dropout hazard (L1053-L1056).**
Per-occasion hazard $1 - (1 - r)^{1/7}$ gives 0.015, 0.031, 0.050 for
$r = 0.1, 0.2, 0.3$. Expected retention $\{1 + \sum_{k=1}^{7}(1 -
h)^k\}/8$ gives 0.949, 0.896 and 0.842 (verified by hand, matching 95,
90 and 84 percent). The MAR rescaling 'by twice the rank' preserves the
mean hazard only approximately, since the mean of $2\,\text{rank}/N$ is
$(N+1)/N$ (inferred). Move to the supplement.

**F7. Band and miss probabilities (L1125-L1133, Table 2 L510).**
Two-MCSE bands $[0.031, 0.069]$, $[0.036, 0.064]$ and $[0.040, 0.060]$
at 500, 1,000 and 2,000 replicates are correct. The probabilities 0.64
and 0.31 of a true size of 0.065 or 0.075 landing in the band are
correct (verified by normal approximation). The maximum MCSE on power
at 500 replicates is 0.0224, so 'does not exceed 0.022' (L1125,
L1211) is slightly low. Keep the band, move the miss probabilities to
the supplement.

**F8. Variance decomposition (L652-L671).**
$18.5^2 \approx 342$, $8^2 = 64$ and $0.45^2 \times 64 \approx 13$ are
correct (verified). The paragraph is useful context for C6 but can be
cut to two sentences.

**F9. Sample-size curve (L1091-L1100).**
Probit in $c_{bm}\sqrt{N}$. The required $N$ in Table 16 is exactly
proportional to $1/c_{bm}^2$ within each row (for example Hybrid,
$t_{1/2} = 1$: $388 \times (0.2/0.3)^2 = 172.4$ and $388/4 = 97$,
printed 173 and 97, verified). The statement 'halving the effect
roughly quadruples $N$' (L2763, L3241) is therefore the curve model,
not a finding. Say so. The residual variance of the drug response
given the biomarker is $\sigma_{BR}^2(1 - c_{bm}^2\phi^2)$, so the
noncentrality is not exactly proportional to $c_{bm}\sqrt{N}$, which
L1096-L1099 acknowledges.

**F10. Equivalence test (L2629-L2645, Table 15).**
A 90 percent interval inside $\pm 0.01$ is two one-sided tests at 5
percent (correct). The claim that the replicate-weighted mean of
setting SEs is an upper bound on the SE of the pooled difference is
correct for any correlation between settings, by the Cauchy-Schwarz
inequality (verified by derivation). The margin is post hoc, which the
text states.

**F11. Size-adjusted power (L2716-L2726).** Correct as defined.
Supplement.

### Consistency of notation (inspected)

- Biomarker: $B_i$ (L251, L259), $bm_i$ (Table 1, L2962), `bm` (L733,
  Table 4).
- Binary indicator: $D_{it}$ (text), 'Db' (Table 4), 'binary drug
  indicator' (Abstract).
- Expectancy: $\eta_t$ and $D_e$. $D_e$ is listed in Table 1 and the
  Table 4 caption but enters no main-text analysis.
- The 'analysis model is close to the conditional mean of the
  data-generating process' (L2869-L2871, L3070-L3071, L3263-L3264) is
  true only for the biomarker-dependent part. The time trend is linear
  while the processes follow Gompertz curves, and the placebo response
  scales with expectancy while A1b to A4b omit $D_e$. Restrict the
  claim.

### What the main text lacks

There is no equation for the outcome ($\text{Sx}_{it} = Y_{0i} -
TV_{it} - PB_{it} - BR_{it}$), for the Gompertz mean, for the anchored
carryover of the drug-response mean, or for the covariance. A SIM
reader needs the outcome equation and the decaying correlation as
numbered displays. The Gompertz form and the covariance can be cited
to the companion tutorial.

### Proposed set of numbered displays for the main text

- (1) outcome equation
- (2) decaying correlation, piecewise
- (3) exponential decay
- (4) estimand $\theta$
- (5) analysis model with $X$
- (6) $D_{bc}$
- (7) selection rule as maximum likelihood over $\mathcal{T}$

Weibull, $\kappa$ RMS, dropout hazards and band probabilities move to
the supplement.

## 5. Floats

Size is the approximate share of a page in the rendered PDF. 'First
cited' is the Rmd line of the first reference.

### Main text

**Figure 1** (`fig-components`, p. 10, 0.45 page, first cited L387).
One patient, three latent process means on one Hybrid path. Supports C2
and C3 weakly. It shows means only and says so. It does not show the
designs (C1). Rework: replace with a two-panel figure, the on/off
schedules of all paths in the three designs and this panel reduced.
**Rework.**

**Table 1** (`tab-notation`, p. 11, 0.45 page, first cited L364 in the
Introduction). 21 rows. Supports reading only. It duplicates Table 2
for half its rows. **Rework:** merge with Table 3 or reduce to a short
symbol list in the supplement.

**Table 2** (`tab-terms`, pp. 11-13, about 1.7 pages, about 1,250
words with Table 1). 40 terms. It contains code vocabulary (`mvn`,
`c_bm`, `coupling`, `gap-fill`, `tv`) and points to 'parts listed in
Section 2.5' that do not exist (L501, verified). **Supplement**, as a
short glossary without code names. This is the largest single saving.

**Table 3** (`tab-params`, p. 15, 0.3 page, first cited L607). Supports
the DGP. Caption contains the code label `published` (L641). **Keep**,
shorten caption.

**Table 4** (`tab-spec-summary`, p. 17, 0.35 page, first cited L293 in
the Introduction). Supports C5 and C10. Formula column is R syntax. The
caption defines $D_e$, which no row uses. **Rework:** symbols instead
of R code, three columns.

**Table 5** (`tab-families`, p. 22, 0.2 page, first cited L490 inside
the Table 2 body, then L537 in prose).
Supports C12. **Keep**, and add rows for the extension designs so that
one table indexes all scenarios. Abstract says 'five scenario families'
(L132), the table lists four (verified).

**Figure 2** (`fig-ladder-size`, p. 25, 0.6 page, first cited L1270).
Size by family. Supports C7. Defects (verified):

- The caption says A0b is omitted, but the figure plots A0b.
- Panels are labeled 'Part 1' and 'Part 2', not the groups of the text.
- The vertical axis starts at 0, so 60 percent of the panel is empty.

**Rework.**

**Table 6** (`tab-ladder-inc`, p. 25, 0.25 page, first cited L1314).
Paired increments. Supports C7, C9 and C10. Its numbers are restated
in prose at L1350-L1363 and L1461-L1467. **Rework:** keep the table
and cut the prose restatement, or fold into Figure 3.

**Figure 3** (`fig-ladder-power`, p. 26, 0.7 page, first cited L1298).
Power and paired changes by family. The caption says heights 'can be
compared between panels' (L1253-L1254). They cannot, because each
family has a different reference alternative (family 2 power 0.24,
family 4 power 0.63, verified from the figure). The 'gray diamond' is
dark. 'Part 1/Part 2' again. **Rework:** drop the cross-panel claim,
or plot change only.

**Figure 4** (`fig-hendrickson-a`, p. 28, 0.55 page, first cited
L1414). Heatmap of power by design, $N$ and $c_{bm}$ at $t_{1/2} = 1$.
The axis title says 'Biomarker moderation', a term the text avoids.
Panel title 'A:' duplicates the caption. **Supplement.**

**Figure 5** (`fig-hendrickson-b`, p. 29, 0.55 page, first cited
L1414). Heatmap by half-life. Its $N = 70$ half is Figure 6 again in
another form. **Supplement** (or delete).

**Table 7** (`tab-ref-cell`, p. 30, 0.45 page, first cited L1419 in
the Figure 4 caption, then L1485 in prose).
Reference setting with power, size, SD, SE, $\kappa$, bias. Supports
C9, C10 and C11. It is the single best table in the paper. **Keep.**
It shows that A2b and A3b have $\kappa = 0.96$ in this setting, which
the text does not discuss.

**Figure 6** (`fig-power-by-half-life`, p. 31, 0.4 page, first cited
L1486). Power against half-life by design. Supports C1 and C9 directly.
**Keep** as the main power figure.

**Table 8** (`stage4-dropout`, p. 34, 0.3 page, first cited L1856). It
renders before the Section 3.4.2 heading. Its rows contradict
Conclusion 5 (Section 6 below). **Supplement.**

**Figure 7** (`fig-graded`, p. 36, 0.5 page, first cited L2085).
**Empty**: axes, grid and the dotted reference line only, no data
(verified on the rendered page and in
`analysis/figures/02-graded-misspecification.png`). Cause: script 82
reads `summary-cells.csv` with base `read.csv`, where the analyses are
labeled `A1` to `A4`, while its color, shape and line scales are keyed
on `A1b` to `A4b` (inspected). The manuscript relabels on input in
`shared-data.R` (L234-L241 there), the script does not. The text at
L2096-L2130 describes curves that the reader cannot see.
**Rework**, then **supplement**.

**Table 9** (`tab-block-dropout`, p. 38, 0.2 page, first cited L2186).
Rendered before Table 10 but cited after it (Table 10 first cited at
L2063). No standard errors. **Supplement.**

**Table 10** (`tab-extensions`, p. 39, 0.5 page, first cited L2063).
Extension studies. Supports C12. **Rework** into the single robustness
table, then **keep** a reduced version.

**Table 11** (`tab-famco`, p. 39, 0.3 page, first cited L2337). Ranges
only. The text quotes A1b and A3b values that the table does not
contain (L2358-L2361). **Supplement.**

**Table 12** (`tab-baseline-visit`, p. 40, 0.15 page). **Never cited**
(verified by search for both `@ref` and `\ref` forms of its label). It
omits the no-row column that
shows how much the latent-level row adds. **Supplement**, add that
column.

**Figure 8** (`fig-ladder-calibration`, p. 41, 0.6 page, first cited
L2441). $\kappa$ by family. The caption says coverage 'was not
recomputed with the baseline row' (L1265-L1266), while Table 13 and
L2532 say it was (verified contradiction). The A4b shortfall it is
meant to show is not visible at family level (0.96 to 1.01 against
A2b 0.97 to 1.02). **Supplement.**

**Table 13** (`stage3-coverage`, p. 42, 0.3 page, first cited in the
Figure 8 caption at L1266, which precedes its section). Caption names
the script `85-coverage-baseline.R`. **Supplement**, quote two numbers
in the text.

**Table 14** (`tab-ladder-score`, p. 43, 0.4 page, first cited L2561).
Scoreboard. The Coverage column is all dashes although the caption
describes coverage for A3b and A4b (verified). A cell reads '(Stage
4)', a code label (verified). 'Families in band' is described by its
own caption as not separating the analyses. **Delete** or reduce to
two columns in the supplement.

**Table 15** (`tab-size-equiv`, p. 43, 0.2 page, first cited in the
Table 14 caption). Equivalence of A4b and A3b size. **Supplement**,
with one sentence in the text.

**Table 16** (`tab-sample-size`, p. 45, 0.35 page, first cited L2760).
Supports C14. **Keep.**

**Figure 9** (`fig-sample-size`, p. 46, 0.6 page, first cited L2761).
Same information as Table 16 plus A2b. **Supplement.**

### Supplement

Pages refer to `supplement.pdf` (6 pages). Main-text first citations
are Rmd lines of `draft.Rmd`.

- **Table S1** (`stage3-null`, p. 2, 0.2 page, main text first cites it
  at L1403). Type I error of the five analyses at the six base-grid
  nulls. Supports C7 and C16. **Keep.**
- **Table S2** (`stage3-selection`, p. 3, 0.3 page, first cited L1711).
  Selected half-life. Supports C10. **Keep.** The main-text claim 'at 1
  week the choice is spread over all four candidates' (L1717) is
  inaccurate: 2 weeks is chosen in 57 to 61 percent of replicates
  (verified).
- **Table S3** (`stage4-null`, p. 3, 0.1 page, first cited L1762-L1763)
  and **Table S4** (`stage4-alt`, p. 3, 0.1 page, first cited L1763).
  Captions say 'four null scenarios' and 'five alternative scenarios',
  the tables have two rows each (verified). **Rework:** merge into S5
  and S6.
- **Table S5** (`stage4-grid-null`, p. 4, 0.3 page, first cited L1805)
  and **Table S6** (`stage4-grid-alt`, p. 4, 0.3 page, first cited
  L1806). Scenario grids. Support C12. **Keep**, merged with S3 and S4.
- **Table S7** (`ss-a2`, p. 5, 0.25 page, first cited L2784). A2b sample
  size. Supports C14. **Keep.**
- **Table S8** (`sap-table`, p. 6, 0.3 page, first cited L2722-L2723).
  Size-adjusted power. Supports C17. **Keep.** Cited before Table S7, so
  the numbering is out of order.
- **Table S9** (`ss-null`, p. 6, 0.2 page, first cited L2790). Size at
  $N = 300$ and 600. **Keep**, and promote its message to the main-text
  size section (Section 6, item 1).

The supplement has no figures. Figures 4, 5, 7, 8 and 9 and Tables 2,
8, 9, 11, 12, 13 and 15 would move there. Renumber in order of first
citation.

## 6. Other issues of clarity and correctness

### Correctness

1. **Size above $N = 70$ is not settled (verified from Table S9).**
   In OL+BDC the null rejection rates are 0.072 to 0.076 at $N = 300$
   and 0.068 to 0.092 at $N = 600$, for every one of A2b, A3b and A4b.
   In Hybrid, A2b and A3b reach 0.074 to 0.076 at $N = 300$ with a
   1-week half-life, while A4b stays in band (0.066 at $N = 300$, 0.054
   at $N = 600$). A2b and A3b leave the band in 4 settings each, A4b in
   2, so this is not a selection effect. The Abstract (L164-L167) and
   Conclusion 7 attribute the problem to A4b 'in the two designs with a
   discontinuation phase', which is wrong for A4b in Hybrid. The
   largest A4b rate (0.092) is at $N = 600$, above the largest entry of
   Table 16 (490), and about 4.3 binomial standard errors above 0.05.
   Under an exact null with a biomarker independent of every process,
   a CR2 test with 300 to 600 clusters should be close to nominal
   (inferred). I could not establish whether these null settings have
   their own seeds or share streams (L1088 gives the power settings
   their own seeds, L1102-L1105 says nothing about the null run). If
   the seeds are independent, the pattern is systematic and points to
   a dependence of the biomarker on another component at $c_{bm} = 0$.
   It coincides with the unexplained 0.01 null-rate gap between the
   stored runs and gxn1 (L1868-L1871). Rerun the nulls at $N = 300$ and
   600 with independent seeds and at least 2,000 replicates before
   submission.
2. **Conclusion 5 misstates the dropout result (verified from
   Table 8).** L3225-L3227 says A4b keeps 'in all but one setting, its
   power advantage over the binary indicator'. A4b is below A2b in 8 of
   12 settings, including all six at $N = 70$, and above A1b in only 6
   of 12 (L1946). Discussion L2941 ('nor their ordering') has the same
   problem.
3. **A false 'largest gain' example (verified from Table S6).**
   L1838-L1841 gives 0.458 against 0.474 for A1b at $\rho = 0.9$,
   $N = 35$ as a case where the margins over A1b are largest. A4b is
   below A1b there.
4. **The side analysis is claimed but not shown (inspected).** L973-L974
   says the interaction-in-selection variant 'rejected the null more
   often than A4b in every scenario family (supplement)'. The supplement
   says it was not refit (S-L140-S-L141). Discussion L2936-L2937 agrees
   with the supplement. Aim 1 (L533-L534) still promises it. Either
   report it or remove the claim and the aim.
5. **The shape and half-life summary contradicts its own numbers
   (verified from Table S4).** L1783-L1785 says the misspecified
   settings show 'no gain from exposure weighting'. In the 2-week
   half-life setting A3b and A4b exceed A2b by 7.0 and 6.6 points
   (0.252 and 0.248 against 0.182). Also, this setting is not a
   misspecification for A3b or A4b: A3b uses the true 2 weeks, and 2 is
   in A4b's grid. Rename family 2 accordingly.
6. **'Within about half a point of nominal' (L2899, L3176) is false
   (verified from Figure 2 and L2694).** Pooled CR2 sizes in family 4
   are 0.036 to 0.040.
7. **'Similar power' with a generated baseline (L3060) understates the
   evidence (verified from the stored CSV).** At $\rho = 0.5$ power is
   0.342 with the generated visit against 0.410 with the latent-level
   row. At $\rho = 0.9$ the generated visit is higher (0.838 against
   0.795), so 'upper bound' is not strictly true either. The stored CSV
   has a column `A4` with 0.302 and 0.383 at $\rho = 0.5$ and 0.7. If
   that column is A4b without the row, as its name suggests (inferred,
   not confirmed from the script), the noise-free row adds 8 to 11
   points. That is the number a reader needs to judge the 'upper bound'
   caveat.
8. **Three different 'A4b minus A2b in Hybrid' figures (inspected).**
   The Abstract gives 1.1 points (mean over 40 alternative settings of
   families 1 to 4, `hy_cells`). L1745 gives 3.1 points (all family 1
   alternative settings of the design, `cell_pw`). L1741 gives 5.9
   points (family 1 at the reference alternative, all designs).
   Extension Table 10 gives 8 to 9 points. These are different
   poolings, not errors, but none is labeled. The family-level 'power
   at the reference alternative' is a single ($c_{bm}$, $t_{1/2}$) per
   family. Figure 3 family 1 (A1b 0.48) matches the mean over the six
   $c_{bm} = 0.45$, $t_{1/2} = 1$ cells of Figure 4 (verified). State
   this once in the Methods and report the gain stratified by half-life.
9. **The A1b 'conservative' narrative is weaker than stated.** In the
   base grid A1b rejects at 0.045 (MCSE 0.004) and the A1b-to-A2b
   paired change is +0.009 (SE 0.008) (verified). Under crossover A1b
   is at 0.06 and reaches 0.104 in the serial-correlation family
   (L2358-L2360). A1b is conservative in families 2 to 4 and liberal in
   crossover. Say that.
10. **Calibration claims.** A2b and A3b have $\kappa = 0.96$ at the
    reference setting at every half-life (Table 7, verified). The text
    says the CR2 standard error without selection is calibrated
    (L2499-L2500). The A4b shortfall is clear only at the reference
    setting (0.90). Family-level values are 0.96 to 1.01 for A4b
    against 0.97 to 1.02 for A2b. L2479-L2481 prints 'about 23 percent'
    extra variance, while the rounded SDs give 22 percent. L2985 gives
    an 11 percent shortfall, L2483 a minimum $\kappa$ of 0.90.
11. **Unsupported results.** The linear-trend run (L2942-L2944). The
    selection-aware bootstrap from 'separate unpublished work of the
    authors' (L2550-L2554). The 'technical note of the project'
    (L2425). A journal reader cannot check these. Report them in the
    supplement or remove them.
12. **Bias.** Conclusion 5 says 'the A4b estimate is biased when the
    selected half-life is wrong' (L3220-L3221). Table 7 shows A4b bias
    of $-0.15$ on $\theta = -3.6$ (4 percent) at the reference setting.
    Quote it.

### Counts and labels

- 'five scenario families' (L132) against four (Table 5).
- 'Five studies' (L1969) against 'four studies' (L2290, L3044).
- '1% to 1%' (rendered from L1650 for CO at 0.5 week).
- '3.0 point' (L150, singular).
- 'Part 1/Part 2' in Figures 2 and 3, 'either part' (L1225), heading
  'What each part changed' (L2862).

### Drafting traces

- Earlier drafts and withdrawals: L901-L902, L990-L997, L1186-L1195,
  L2917-L2919 ('We withdraw it'), L3105-L3106, L3132-L3134, L3398-L3399.
- Reviewer and collaborator requests: L1969-L1970, L2065.
- 'We have no explanation' (L1871) and 'We did not examine the cause'
  (L2109). Both mark open problems that belong in Limitations with a
  plan.
- Declarations: 'To be completed by the authors' (L3290, L3296,
  L3298) and an instruction about disclosure (L3290-L3292).
- Reproducibility states the PDF was rendered outside the container
  (L3311-L3313).
- The HTML comment block at L35-L73 is fine in source but should not
  survive into a submitted `.tex`.

### Code and file vocabulary in prose

- R calls and packages: `nlme::lme(...)` (L732), `corCAR1` (Abstract
  and passim), `lme4::lmer` (L496), `censordata()` (L2137), `gxn1`
  (L1858-L1877, L2185).
- Scripts and jobs: `26-co-dbc-fix-paired.R` (L1166),
  `85-coverage-baseline.R` (L2528), 'job 27', 'simrun job 82'
  (Reproducibility).
- Data labels: `mvn`, `c_bm`, `coupling`, `gap-fill`, `tv` (Table 2),
  `published` (L641), '(Stage 4)' (Table 14), 'G10' (S-L58).
- Keep code names in the Reproducibility section and the data
  availability statement only.

## 7. Prioritized recommendations

Length effects are approximate, in words of the rendered main text.

1. **Resolve size above $N = 70$.** Rerun the $N = 300$ and 600 nulls
   with independent seeds and at least 2,000 replicates, and check the
   biomarker's independence at $c_{bm} = 0$. Report the result in the
   size section, not after the sample size, and correct the Abstract
   and Conclusion 7, which attribute the problem to A4b in both
   discontinuation designs. Length: +50.
2. **Fix the claims that contradict the tables** (Section 6, items 2 to
   8, the count errors). Rewrite Conclusion 5 on dropout, the $\rho =
   0.9$ example, the side-analysis claim, the family-2 summary, the
   half-point claim, and the baseline-visit wording. Length: about
   $-100$.
3. **Regenerate Figure 7** after relabeling `A1`-`A4` in script 82, and
   move it to the supplement. Length: $-200$ in the main text.
4. **Move the Terms table and most of the Notation table to the
   supplement** and merge the rest into Table 3. Length: about $-1,100$.
5. **Collapse the Results to six sections** on the outline of Section 3
   of this review. Merge the stress and extension studies into one
   robustness section with one summary table, and move Tables 8, 9, 11,
   12, 13 and 15 and Figures 4, 5, 8 and 9 to the supplement. Length:
   about $-4,500$.
6. **Move A0b to the supplement completely.** One sentence in Methods,
   one in Results. Remove A0b from Figures 2 and 8 or fix the captions.
   Move size-adjusted power (L2716-L2755) to the supplement. Length:
   about $-900$.
7. **Write the mathematics as seven numbered displays** (Section 4) and
   delete the R-formula display at L2961-L2964. Restrict the
   'conditional mean' claim. Length: about $-150$.
8. **Delete repetitions**: the A3b benchmark sentence (keep one), the
   A0b caveat (keep one), the group definitions (keep one), 'In plain
   terms' (all eight), the restatements of Table 6. Length: about
   $-1,200$.
9. **Replace Conclusions 1 to 8 by one paragraph** and shorten the
   Discussion to principal findings, prior work and limitations.
   Length: about $-1,800$.
10. **Remove drafting traces and code vocabulary** from the prose,
    the corrections section (one sentence plus supplement) and the
    Reproducibility detail (to the supplement or repository README).
    Length: about $-1,300$.
11. **State the design-conditional recommendation once**, stratified by
    half-life: A4b where a half-life near or above one week is
    plausible in Hybrid or OL+BDC, A2b otherwise and in crossover
    designs. Report A4b minus A2b by half-life with one pooling rule.
    Length: about $-300$.
12. **Add a design schematic** (all paths of the three designs) as the
    new Figure 1 and shrink the current Figure 1. Length: +80.
13. **Renumber floats in order of first citation** and cite Table 12 or
    move it. Fix the Table S3 and S4 captions. Length: none.

The estimates for items 3 to 10 sum to about 11,150, but items 5, 6
and 8 overlap (A0b and repeated text sit inside the moved Results
sections). The net saving is closer to 10,000 to 10,500 from about
22,000 (main text plus Declarations). That leaves the draft near 11,500
to 12,000 words. Reaching 10,000 also needs the Discussion and
Introduction cut to the outline budgets of Section 3 (about $-1,500$
beyond item 9). Follow the outline budgets rather than the item
estimates.
