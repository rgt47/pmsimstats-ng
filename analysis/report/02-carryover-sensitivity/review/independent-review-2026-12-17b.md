# Independent referee review of paper 02 (carryover), second pass
*2026-12-17 12:23 PST*

**Author:** pmsimstats team

**Material reviewed.** `draft.Rmd` (1,674 lines), the rendered
`draft.pdf` (render stamp 2026-12-17 12:14 PST), `supplement.Rmd` and
`supplement.pdf`, `shared-data.R`, the six main-text figure PNGs in
`analysis/figures/`, `NOTATION.md`, `STYLE.md`, the planning notes in
`planning/`, and the stored outputs read by `shared-data.R`. Line
numbers (L) refer to the current `draft.Rmd`. Page numbers (p) refer
to the current `draft.pdf`.

**Evidence labels.** *Verified (R)*: recomputed by sourcing
`shared-data.R` in R and printing the quantity. *Verified (PDF)*: read
in the rendered PDF or a figure PNG. *Inspected*: read in source code,
data files or planning notes, not recomputed. *Inferred*: a reasoned
conclusion not checked directly.

**Settled decisions respected.** The numbered Conclusions, the
recommendation of the selected-half-life analysis in every design, the
exclusion of the graded study, the voice rules and the word ceiling
are not questioned below. Comments on them concern execution only.

**Order of work.** This review was formed from the draft, the PDF, the
figures and the R checks. The earlier review
(`independent-review-2026-12-17.md`) was read afterwards, and Section
9 below records the status of each of its recommendations.

## 1 Summary and grade

The manuscript asks which analysis of a biomarker-by-treatment
interaction gives a correctly sized and powerful test when drug
carryover of unknown half-life attenuates the interaction in
aggregated N-of-1 trials. It compares four analyses on common random
numbers in four scenario families and recommends the
selected-half-life analysis. The scientific argument is coherent and
much clearer than in the previous draft. The gain of the recommended
analysis is now stated by design and true half-life (Figure 6), the
large-$N$ size check uses separate seeds, and the 'upper bounds'
claim about the baseline row has been withdrawn. Almost every inline
number I recomputed matched the stored output (Section 6).

The remaining problems are of four kinds.

1. **Visible defects in the rendered PDF.** A sentence renders as 'In
   family it reaches -Inf, just outside the margin' (p17, L1033 to
   1036). Figure 3 shows the random-intercept analysis although its
   caption says it is omitted. Figures 3 and 4 both label the
   analyses with the internal codes A0b to A4b and 'Part 1/Part 2',
   with facet titles that differ from the family names, although the
   paper uses descriptive names throughout. *Verified (PDF).*
2. **Claims stronger than the evidence.** 'Held its size at $N = 35$
   and 70' (L1621) and 'appears to be a correctly sized test'
   (Abstract, L163 to 164) sit beside a dropout setting at 0.066,
   outside the paper's own band. 'Gains several points where it is
   long' (L172 to 173, L1441 to 1442) is false at $N = 35$ for the 2-
   and 4-week settings (+1.2 and +0.4 points). The dropout paragraph
   compares the relative cost of dropout at $N = 35$ and 70 although
   the two costs are not distinguishable. Robust null rates above the
   band in the crossover repeats of families 2 to 4 are attributed to
   $\rho = 0.9$ alone, but three of the five excursions are at other
   settings. *Verified (R).*
3. **Inconsistent Monte Carlo error for the same quantity.** The
   pooled dropout gain of the selected-half-life analysis over the
   robust on/off analysis is reported with SE 0.2 points in the text
   (L1196 to 1197, Conclusion 5) and is drawn with SE 0.8 points in
   Figure 4. The family-level paired SEs of Table 5, Table 7 and the
   lower panel of Figure 4 are weighted means of per-setting SEs,
   which is very conservative for family 4 now that its settings have
   separate seeds, and the captions give the wrong reason. In the
   other direction, the binomial MCSE bars of Figure 3 understate the
   error of pooled rates in families 1 to 3, whose settings share
   streams. *Verified (R); inspected (script
   37, L536 to 549).*
4. **Unstated dependence on modeling choices.** The process is
   described as 'that of our tutorial' (L232 to 236, L363), but the
   tutorial's examples use the proportional profile, and this paper
   uses the tutorial's decaying profile. The baseline row, which adds
   about 8 to 11 power points at $\rho \le 0.7$, is never justified in
   Methods and its contribution is never reported. *Inspected (paper
   01 `draft.Rmd` L636 to 655; `baseline-visit-diffs.csv`).*

**Grade: C (major revision).** Basis: the design, the paired
comparison and the honesty of the caveats are at the level of a
publishable simulation study, and the central result is now well
supported. The grade is held at C by the rendered defects (which a
referee would see on the first read), the size and gain claims that
exceed their evidence, the Monte Carlo error inconsistency, and the
unstated choice of correlation profile. None of the fixes needs new
simulation except, optionally, a separate-seed rerun of families 2 and
3 or a clustered standard error for their pooled rates
(recommendation 10). With recommendations 1 to 9 done, the paper
would be a credible B.

**Length.** `wc` over the rendered text from the Introduction to the
Conclusions gives about 10,500 tokens, including line numbers (about
550), page footers, float text and axis labels. The prose is
therefore near, and probably just under, the 10,000-word ceiling.
Every addition recommended below is paired with a cut. The Abstract
is about 590 words, two to three times what most journals allow.
*Verified (upper bound by `wc`).*

## 2 Key features and contributions

Each feature is listed with where it is stated, whether the statement
is clear, and whether the evidence justifies it.

**F1. The question and the gap.** Which analysis gives a correctly
sized, powerful interaction test under carryover of unknown
half-life; no previous study tests the interaction under carryover.
Stated at L198 to 200 and L221 to 229. Clear and justified by the
literature cited. One flaw: L238 to 241 quote this study's own
results (28 to 47 percent loss) in the Introduction, and the sentence
'A negative loss is a gain' (L241) refers to nothing, since no loss
in the quoted range is negative. *Verified (R): losses 0.28 to 0.47
and 0.03 to 0.06.*

**F2. The four analyses as a ladder on common random numbers.** Stated
at L249 to 262, L283 to 285 and in Table 3. This remains the paper's
strongest organizing device. Each step changes one element, and every
contrast is paired. Clear and justified. The decisive contrast
(selected-half-life against robust on/off) is not a ladder step but
now has its own figure (Figure 6), which is the right remedy.

**F3. Carryover costs power, not size.** Argued at L210 to 218 and
L1332 to 1345. The argument (no interaction at any exposure under the
null) is sound for the point estimate. The evidence is the large-$N$
null run: selected-half-life size 0.049 without carryover and 0.054
at 1 week, difference +0.005 (SE 0.003); in Hybrid +0.009 (SE 0.005).
*Verified (R).* The Discussion states this honestly ('not excluded').
The Introduction does not: 'we check size in every scenario' (L218)
is false, because no null setting at $t_{1/2} = 0$ exists at
$N = 35$ or 70. The Hybrid difference is 1.9 standard errors, close
enough to two that the hedge should also reach Conclusion 8.

**F4. The robust standard error corrects a misspecified working
covariance.** Stated at L512 to 520, L725 to 741 and Conclusion 2.
Justified in OL+BDC (model-based null rates 0.036 and 0.020, power
gain from CR2 of 1.2 to 6.2 points, mean 4.8). Weakly justified in Hybrid: the
model-based test rejects at 0.048 at both $N$ in the base grid, CR2
changes power by +0.6 points, and the robust analyses reject at 0.060
and 0.062. Under the crossover design CR2 costs 3 to 7 points of power
(mean $-4.9$). *Verified (R).* The strongest evidence for CR2 in all
three designs is unused: at $N = 300$ and 600 the model-based test
rejects at 0.053 to 0.068 under CO (two of four settings above the
band), 0.029 to 0.039 under OL+BDC (all four below) and 0.038 to
0.047 under Hybrid (three of four at or below the lower limit 0.040).
*Verified (R).* L733 ('The size problem therefore belongs to the
assumed covariance, not to carryover') does not follow from the
preceding sentences, which report $\kappa$, not size.

**F5. An exposure-weighted term at the true half-life recovers about
a third of the power lost to carryover.** Stated at L970 to 972,
L1354 to 1356 and Conclusion 3 (31 to 34 percent in Hybrid, 29 to 38
percent in OL+BDC). Clear. Why only a third is recovered is never
explained, although it is one of the paper's most useful results for
design: the loss is mostly in the exposure contrast itself, which no
analysis can restore (*Inferred*). The 'partly by construction'
paragraph (L1362 to 1372) is honest and should stay.

**F6. Selecting the half-life by AIC on the model without the
interaction costs little in size and power.** Stated at L1016 to
1036, Table 7 and Conclusion 4. Well justified: paired size changes
$-0.001$ to $+0.001$, power changes $-0.006$ to $+0.002$, and Table S4
shows the selection does not recover the half-life. *Verified (R).*
The cost that remains is in the standard error: $\kappa$ 0.90 and
coverage 0.922 in the reference setting. The paper reports this, but
attributes it to bias of the coefficient (L1405 to 1418, L1589 to
1590), whereas Table 6 shows bias of $-0.15$ on $-3.6$ (4 percent).
The shortfall is in the standard error, not the estimate.

**F7. The gain over the robust on/off analysis depends on design and
true half-life.** Stated at L1100 to 1122, Figure 6, Section 4.2 and
Conclusion 5. Now clear and well supported. Two gaps. (a) In Figure 6
the 2- and 4-week points are at $c_{bm} = 0.25$ only; at $N = 35$
power there is 0.08 to 0.12 and the gain is +1.2 and +0.4 points, so
the small values reflect a power floor, not the half-life. The text
says only 'with the smaller values at $N = 35$' (L1110 to 1111), and
the Abstract and L1441 to 1442 generalize to 'gains several points
where it is long'. (b) At $t_{1/2} = 0$, $N = 35$ in Hybrid the gain
is $-1.6$ points with paired SE 0.7, a detectable cost. *Verified
(R).*

**F8. The recommendation (settled).** Stated at L1389 to 1403,
L1430 to 1443 and Conclusion 5. The execution improved: the
asymmetric risk is now the stated rationale. Remaining execution
problems: the two 'properties' at L1396 to 1401 (no pharmacokinetic
input; size matching the benchmark) do not distinguish the
recommended analysis from the robust on/off analysis; the crossover
case (L1445 to 1467) should rest on the large-$N$ model-based excess
(F4) rather than on base-grid rates inside the band; and at
$\rho = 0.9$, $N = 70$ in both crossover designs no analysis has
verified size (model-based 0.082 to 0.104; robust fits failed in 173
to 218 of 500 trials). That last point belongs in Conclusion 5, not
only in Section 3.4.2. *Verified (R).*

**F9. Sample size.** Section 3.6 and Table 9. Clear, with Monte Carlo
intervals and an honest statement that the $1/c_{bm}^2$ scaling is a
property of the curve. *Verified (R): 97, 173 and 388; ratios 1.22
and 1.24; separate-curve factor 0.94 to 1.04.* The large-$N$ size
check that justifies using these $N$ sits in Section 3.1 (L784 to
796), before sample size is introduced.

**F10. The baseline row.** Every analysis includes a noise-free
baseline row (L310, L492 to 493). This is a material design choice.
In the baseline-visit run the row raised power by +0.108 (paired SE
0.012) at $\rho = 0.5$ and +0.080 (0.011) at $\rho = 0.7$, and by
$-0.002$ at $\rho = 0.9$. *Verified (R and `baseline-visit-diffs.csv`;
column `A4` is the fit without the row, script 78 header).* Methods
never say why the row is included, and Results never report what it
contributes. The setup chunk prepares this (L68 to 89) but its
outputs are unused.

**F11. Conditionality on the correlation encoding.** Stated at L231
to 247, L1362 to 1372, Section 4.3 and Conclusion 8. Clear and
repeated. The statement is incomplete: the paper uses one of the
tutorial's three profiles, the decaying profile, which makes the
exposure-weighted term at the true half-life correctly specified. The
tutorial uses the proportional profile in its examples, and the
planning note (`plan-01-carry-paper01-improvements.md`, Section 4.2)
records that the ranking may change under it. The paper should name
the profile and say why it was chosen.

## 3 Flow and order of presentation

**What works.** The Introduction moves from N-of-1 trials to
carryover, to the gap, to the estimand and the analyses. Methods
follow designs, data-generating mechanism, estimand and analyses,
scenarios and performance measures. Results follow the ladder: size,
power, cost of selection, robustness, baseline row, sample size. The
Discussion leads with principal findings and states the
recommendation with its qualifications. A reader who knows the ADEMP
structure can find each element.

**Where the reader gets lost.**

1. *Terms before Aims (L292 to 329).* A 16-row glossary is the first
   thing in Methods; the three aims follow it and are vague ('measure
   how each analysis changes size and power'). The aims do not name
   the sample-size work or the baseline-row check, both of which
   appear in Results and in the Abstract. Move Aims to the end of the
   Introduction or the start of Methods and make them specific.
2. *The random-intercept analysis.* The Methods and Introduction
   assign it to the supplement (L133 to 134, L260 to 262). It is then
   the Abstract's first result (L137 to 139), appears in Section 3.1
   (L717 to 719) and Section 3.4.1 (L1185 to 1187), and is Conclusion
   1. Its figure presence contradicts its caption (Section 4). Either
   define it in Table 3 as rung 0 or remove it from the Abstract
   Results and from Figure 3.
3. *Large-$N$ size before sample size (L784 to 796).* The paragraph
   opens 'A required $N$ is useful only if...' before any required
   $N$ has been shown. Move it to Section 3.6, after Table 9.
4. *The central comparison is a subsection of 'cost of selection'
   (L1100 to 1126).* Figure 6 is the result on which the
   recommendation rests, but it appears as the last paragraph of
   Section 3.3, whose subject is selection against the benchmark.
   Give it its own subsection, 3.4 'Gain over the robust on/off
   analysis by design and half-life', placed before Robustness.
5. *Figure 5 and Figure 6 overlap.* Figure 5 shows the four analyses
   against half-life at $N = 70$; Figure 6 shows the paired
   difference of two of them over the same half-lives plus family 2.
   A reader sees the same contrast twice without being told why.
   Keep both only if the text says Figure 5 shows levels and Figure 6
   the paired contrast; otherwise move Figure 5 to the supplement.
6. *The baseline row appears as a Results subsection (L1256 to 1275)
   but is never set up in Methods.* The reader meets the
   noise-free row as a Terms entry (L310) and again only in Results.
   Add two sentences to Section 2.5 stating why the row is included
   and that a visit-generated baseline is checked separately.
7. *Comparison with the literature comes last and is a list (L1511 to
   1529).* It follows Limitations. Move a short comparison with
   Blackston, Gärtner and Liao to follow Principal findings, and cut
   the list of approaches not evaluated to two sentences.
8. *Discussion elements missing.* There is no strengths paragraph, no
   design implication (the first off-drug occasion spacing drives the
   loss, L356 to 359 and F5), and no future-work paragraph
   (selection-aware intervals, the proportional profile, a fresh-seed
   confirmation). Each can be two or three sentences.

**Is the argument compelling?** Mostly yes. The paired ladder, the
benchmark, the post hoc margin disclosed, and the 'partly by
construction' caveat make the paper credible. It would be more
compelling with three changes: report the gain by half-life once and
consistently (F7), base the crossover case on the large-$N$ evidence
(F4), and state that the decaying profile is assumed (F11).

**Proposed order (no net growth).** Introduction (cut L238 to 247 to
two sentences; end with specific aims). Methods: designs; process
(name the profile); estimand and analyses (Table 3, the baseline row
justified); scenarios and runs (Table 4 extended to every run);
performance measures; Terms table moved to the end of Methods or to
the supplement if the settled glossary may live there. Results: size
at $N = 35$ and 70; power and the loss to carryover; cost of
selection; gain over the robust on/off analysis (Figure 6); robustness;
baseline row; sample size and size at large $N$. Discussion:
principal findings; comparison with literature; recommendation;
implications for design; strengths and limitations; future work.
Conclusions as the numbered list.

## 4 Tables, figures and displayed equations

### Figures

**Figure 1** (schedules, p8, L337 to 339). Necessary, clear and
placed at first citation. Two defects. The legend uses an open circle
for both 'Off drug' and 'Blinded', so the glyphs are ambiguous.
The baseline occasion (week 0), which every analysis uses, is not
drawn. The figure also shows that L353 to 354 are imprecise: Hybrid
paths B and D have one discontinuation each (on at week 9 or 10, off
to week 16, on at week 20); only paths A and C discontinue twice.
Hybrid is the only design in which some patients discontinue twice,
not one in which every patient does. *Verified (PNG).*

**Figure 2** (process means, p10, L414 to 416). Useful but weak. The
legend says 'Natural history' and the axis 'Component mean'; the
paper and the paper 02 vocabulary plan use 'natural course' and
'process'. The grey bands are not explained. The drug-response mean
falls from 10.2 at week 10 to 4.3 at the week-16 re-exposure, which
implies the Gompertz clock restarts at re-exposure. L382 to 383 say
the drug response runs on 'the cumulative time on drug', which a
reader will read as continuing, not restarting. State the
re-exposure rule or fix the text. If space is needed, this figure is
the first candidate for the supplement. *Verified (PNG); the restart
is inferred from the plotted values.*

**Figure 3** (size by family, p14, L721 to 723). The rendered PNG
shows five analyses including A0b, labeled A0b to A4b with 'Part 1'
and 'Part 2', and facet titles '2 Misspecified decay' and
'3 Autocorrelation'. The caption says 'the four analyses' and 'the
random-intercept analysis is omitted'. The paper uses 'half-life and
decay shape' and 'serial correlation' for these families, and never
defines 'Part 1' or 'Part 2'. The build note at L42 to 44 names the
flags that produce descriptive names without A0
(`LADDER_NAMES=1 LADDER_DROP_A0=1`). The figure on disk was
regenerated at 12:11, apparently without them; script 37 is also
modified in the working tree, so the cause may instead be a change to
the script. The shaded 0.04 to 0.06 band is a
third size criterion (see Section 5). Fix by regenerating with the
flags and using the paper's family names. *Verified (PNG, file
timestamps).*

**Figure 4** (power by family, p16, L829 to 831). It correctly omits
the random-intercept analysis but has the same label problems as
Figure 3 (codes A1b to A4b, 'A4b vs A2b', 'Part 1/2', facet titles).
The upper panel invites comparison across families whose
reference alternatives differ ($c_{bm}$ 0.45, 0.25, 0.30, 0.45); the
caption should list them. The error bars for family 4 use the
weighted-mean SE (0.8 points for the diamond), which conflicts with
the text's 0.2 points. Table 5 already carries the lower panel's
numbers, so the lower panel and Table 5 are redundant: keep one.
*Verified (PNG, R).*

**Figure 5** (power by half-life, p17, L982 to 984). Clear and well
labeled with descriptive names. Overlaps Figure 6 (Section 3, item
5). Its first citation (L963 to 964) is close to it. Keep, or move to
the supplement if Figure 6 is promoted.

**Figure 6** (gain by half-life, p19, L1124 to 1126). The key figure.
First cited at L665 in Methods, two pages before Results begin;
acceptable as a forward reference, but it should be first discussed
in its own subsection. The caption should state that the 2- and
4-week points are at $c_{bm} = 0.25$ and that gains are bounded by the
power level. The legend uses '$c_{bm}$' with shapes for 0.25, 0.30 and
0.45 and colors for $N$; clear.

### Tables

**Table 1** (terms, p7). Settled as a glossary. Its caption's remark
about 'older codes, such as A0 to A4' now conflicts with Figures 3 and
4, which show such codes; once the figures are fixed the remark can
move to the data availability statement. The table defines the
two-MCSE band but not the 0.04 to 0.06 tolerance used in Figure 3 and
L716. 'Repeatable share' is used twice (L299, L445 and L1486). Keep.

**Table 2** (parameters, p9). Clear. The caption attributes all values
to Hendrickson et al., including the AR(1) $\rho = 0.7$ and the
separable $c_1 = 0.2$; NOTATION.md describes the published process as
compound symmetry with a constant cross-process correlation. Restrict
the attribution to the Gompertz, SD, baseline and biomarker rows.
*Inferred* from NOTATION.md; not checked against the publication.

**Table 3** (analyses, p11). Necessary and clear. It gives only the
short labels ('On/off, robust SE'); the prose names ('robust on/off
analysis') appear nowhere in a float. Add a column with the prose
name. It cites Equation 7 before Equation 7 is displayed; harmless.

**Table 4** (families, p12). Necessary but incomplete. It omits the
sample-size run, the large-$N$ null run, the baseline-visit run and
the five further studies, which are described only in prose (L603 to
631). Adding rows for them would let the prose shrink by about 150
words.

**Table 5** (paired steps, p15). Clear and well placed. Problems: the
family-level SE is a weighted mean of per-setting SEs (script 37,
L545), conservative by roughly $\sqrt{12}$ for family 4, where
settings have separate seeds; the caption's reason ('settings within
a run share random-number streams') is wrong for that column. Minus
signs render as hyphens. The robust on/off to selected-half-life
contrast, on which the recommendation rests, is not a row; add it.
*Verified (R); inspected (script 37).*

**Table 6** (Hybrid reference setting, p16). Informative. The
'Non-conv' column is 0.000 in all twelve rows; replace it with one
sentence. The Type I column has values only in the last block; the
caption explains why. Empirical SD, mean SE, $\kappa$ and bias carry
no MCSE although L638 to 639 promise one for every measure.

**Table 7** (size equivalence, p18). Correct, but four decimals
overstate the precision of 500-trial rates, and the margin is post
hoc. The table could be one sentence plus a 'Selection' size row in
Table 5, saving about a third of a page. If kept, its row for family
4 should use the independent-settings SE.

**Table 8** (coverage, p18). Necessary for the estimation caveat. The
lower and upper bounds arise from reconstructing degrees of freedom
from stored $t$ and $p$; say once that this is a limitation of the
stored output. Show the coverage MCSE (about 0.01 per 500-trial
setting near 0.95; *Inferred*).

**Table 9** (sample size, p21). Clear and self-contained. It floats
after the Section 3.6 text on the next page; acceptable.

### Displayed equations

Equations 1 to 7 are numbered, consistent with NOTATION.md and
concise. The Gompertz curve is now given with each process clock.
Three points.

- Equation 2 should say, or the text should, that $B_i$ is
  independent of $\mathrm{BL}_i$, $PB$ and $TV$ (the predictive-only
  condition), since the Discussion relies on it.
- Equation 7 excludes $t^a_{1/2} = 0$ although L491 to 492 note that
  $D_{bc} \to D$ as $t^a_{1/2} \to 0$. Including 0 would nest the
  on/off term in the selection. State why it is excluded.
- Equation 4 calls the target 'the on-drug biomarker-response
  correlation' and then gives a coefficient; L549 to 553 then say the
  analysis is evaluated as a test, not an estimator. One sentence at
  Equation 4 saying that the estimand of interest is the test of
  $H_0: c_{bm} = 0$, with $\theta_{\text{true}}$ used for bias and
  coverage of the exposure-weighted analyses, would remove the
  ambiguity.

### Supplement

I read the rendered supplement through (`pdftotext`) and inspected
Tables S1 to S15 and Figures S1 to S4 in that text rendering; the
supplementary figure PNGs were not opened.

- **Citation.** Tables S1, S3, S12, S13 and S14 and Figures S1 to S4
  are never cited by number in the main text (`grep`, *Verified*).
- **Table S3** (size-adjusted power). The standard fair comparison
  between tests of different size. Under CO at $N = 70$ it shows the
  model-based on/off analysis no longer ahead of the robust one once
  sizes are equal (0.388 against 0.410; 0.722 against 0.736). At
  $N = 35$ it stays ahead (0.222 against 0.182; 0.402 against 0.334),
  with bootstrap SEs of 0.02 to 0.04. The crossover discussion at
  L1445 to 1467 should cite this table and report both halves.
  *Verified (PDF).*
- **Table S10** (large $N$). Its caption and columns cover the robust
  analyses only, but the main text (L794 to 795) quotes the
  model-based analysis from the same run, which therefore appears in
  no table. Add the model-based column; it carries the CO excess that
  recommendation 7 relies on.
- **Tables S5 and S6** (single family 2 settings) could be merged into
  S7 and S8. **Table S7** shows the model-based on/off analysis at
  0.026 to 0.032 in every Hybrid null setting of families 2 and 3,
  several below the band; the main text does not mention this, and
  it is further support for Conclusion 2. Repeated values (0.038 at
  $N = 35$ in six of seven rows for the robust on/off analysis)
  display the shared streams directly.
- **Figures S1 and S2** (heat maps) duplicate Table S2, Figure 5 and
  the base-grid prose; candidates for deletion. **Figure S3** uses the
  codes A0b to A4b. **Figure S4** and **Table S15** are clear.
- **Table S12** gives differences without standard errors (stated in
  its caption); acceptable for an unpaired second engine, but the
  main text (L1225 to 1227) reports its ranges alongside paired ones
  without saying so.
- **Software.** The supplement names nlme, clubSandwich, lme4 and
  lmerTest but no versions or seeding scheme. The main text does not
  say that the block-dropout study (`gxn1-block-dropout.csv`) came
  from a second engine (supplement: 'a second implementation').
  `engine-null-rate-gap.md` shows the two engines draw from the same
  law and give identical analysis output on the same trials, which
  is worth one sentence. *Inspected.*

## 5 IMRaD and ADEMP completeness

| Element | Status | Location and comment |
|---|---|---|
| Background | Present | L192 to 218 |
| Gap | Present | L221 to 229 |
| Objective | Present | L198 to 200 |
| Aims | Weak | L322 to 329; after Terms; omit sample size and baseline row |
| Data-generating mechanisms | Mostly present | L361 to 449; profile choice unstated (F11); re-exposure rule unstated (Figure 2); further runs only in prose |
| Estimands | Present, blurred | L453 to 462 and L547 to 553 (test against coefficient) |
| Methods compared | Present | L463 to 558, Table 3; baseline row unjustified |
| Performance measures | Present | L635 to 665 |
| MCSE for every measure | Not executed | Promised at L638 to 639; absent for $\kappa$, bias, empirical SD, coverage |
| Number of trials justified | Weak | MCSE of a single rate only (L641 to 642); no target precision for the paired gain |
| Size criterion | Three criteria | Two-MCSE band (L641 to 643), 0.04 to 0.06 tolerance (Figure 3, L716), $\pm 0.01$ margin (Table 7), plus 'within one paired SE' (L1399) |
| Random numbers and seeds | Partly | Shared streams disclosed (L583 to 585, L645 to 649); generator and seeding scheme not stated |
| Non-convergence | Partly | L649 to 654 gives 6 of 57,000 selected-half-life fits, which reads as a global rate; robust fits failed in 173 to 218 of 500 trials at $\rho = 0.9$ in the crossover designs (L1239 to 1243) |
| Software | Supplement only | No versions; engines not named |
| Results by aim | Present | Sections 3.1 to 3.6 |
| Principal findings | Present | Section 4.1 |
| Comparison with literature | Weak | Section 4.4, after Limitations, a list |
| Strengths | Missing | |
| Limitations | Present, candid | Section 4.3 |
| Implications | Practice present (4.2); design missing | |
| Future work | Missing as a paragraph | |
| Conclusions | Present (numbered, settled) | L1531 to 1638; long, partly duplicate Discussion |
| Declarations | Present | Placeholders expected at this stage |

## 6 Correctness spot-checks

All numbers below were recomputed by sourcing `shared-data.R` in R
(script in the scratchpad, output read directly). *Verified (R)*
unless stated.

**Matched the text (22 checks).** Base-grid pooled size 0.097,
0.045, 0.054, 0.051, 0.052 (Abstract, L705 to 710). Base-grid pooled
power 0.482, 0.485, 0.548, 0.544 (L817 to 822). Gains at 1 week +4.2
to +8.6 (Hybrid) and +4.6 to +10.0 (OL+BDC); largest loss 3.0 points;
10 of 40 Hybrid settings below zero; 31 of 40 at $t_{1/2} \le 0.5$.
Relative losses 28 to 47 percent and 3 to 6 percent (L239 to 241).
Large-$N$ selected-half-life range 0.042 to 0.058; one robust on/off
excursion, 0.061 in OL+BDC at $N = 600$, 1 week. Size difference with
carryover +0.005 (0.003) and Hybrid +0.009 (0.005). Family $\kappa$
ranges 1.05 to 1.09, 0.97 to 1.01, 0.96 to 1.01. Selection frequencies
43 to 45, 22 to 30 and 57 to 61 percent. Coverage 0.940 to 0.951 and
0.922. Dropout: 11 of 12 inside the band, the excursion 0.066 at 30
percent severity-dependent dropout, $N = 70$; random-intercept above
the band at 9 of 12; on/off below at 2. Pooled dropout gain +1.1
points (SE 0.23 treating settings as independent). Non-convergence 6
of 57,000. Sample size 97, 173, 388; 121 and 173; 132 and 218; ratios
1.22 and 1.24; separate-curve factors 0.94 to 1.04. Baseline-visit
rates 0.342/0.410, 0.456/0.463, 0.838/0.795. Crossover $\rho = 0.9$
model-based 0.082 to 0.104; robust failures 213 to 218 (CO) and 173
to 193 (MCO). Equivalence: 4 of 4 families inside $\pm 0.01$.

**Contradictions and overstatements.**

1. **'In family it reaches -Inf'** (p17, L1033 to 1036). After the
   rerun all four families are inside the margin, so `eq_out` is
   empty and the sentence renders with an empty family and
   `max(numeric(0))`. Make the sentence conditional or delete it.
   *Verified (PDF and R).*
2. **Figure 3 against its caption; codes in Figures 3 and 4**
   (Section 4). *Verified (PNG).*
3. **Two SEs for the dropout gain.** Text: +1.1 points, SE 0.2
   (L1196 to 1197, L1598 to 1599). `lad_An`, step G6>G10, family 4:
   +0.0105, SE 0.0079, which is what Figure 4 draws. The settings
   have separate seeds, so 0.23 is the appropriate value; the figure
   and Table 5 use a bound about 3.4 times larger. *Verified (R);
   script 37 L545 inspected.*
4. **'Held its size at $N = 35$ and 70'** (Conclusion 7, L1621) and
   'a correctly sized test under this process at $N = 35$ and 70'
   (Abstract, L163 to 164). One family 4 setting is at 0.066, above
   the 1,000-trial band [0.036, 0.064]. The Hybrid reference null,
   0.064 at 500 trials, is inside its band [0.031, 0.069] but well
   above 0.05. 'Holds its size' is also on STYLE.md's
   banned list (L1588, L1621; 'keeps its size' at L784 and L1218).
   *Verified (R).*
5. **'Gains several points where it is long'** (Abstract L172 to
   173; L1441 to 1442). Hybrid, $c_{bm} = 0.25$, $N = 35$: +1.2 points
   at 2 weeks and +0.4 at 4 weeks. Qualify by $N$ and power level.
   *Verified (R).*
6. **Dropout relative cost** (L1197 to 1212). Selected-half-life power
   at $N = 35$ is 0.461 and 0.468 at rate 0.1, 0.473 and 0.475 at
   0.2, and 0.443 and 0.450 at 0.3, so it is not monotone in the rate.
   Averaged over the two mechanisms, the fall from rate 0.1 to 0.3 is
   0.018 at $N = 35$ (unpaired SE about 0.016, 1.1 SE) and 0.026 at
   $N = 70$ (SE about 0.013, 2.0 SE). A loss of power with heavier
   dropout is plausible, but the comparison between $N = 35$ and 70
   ('a similar absolute amount', 'a larger share at $N = 35$') cannot
   be resolved from these data. Only the selected-half-life analysis
   was checked here; Conclusion 5's 'costs every analysis power' was
   not checked for the other analyses. *Verified (R).*
7. **Conclusion 2 for Hybrid** (L1540 to 1543). 'The model-based
   standard error is too large, and the test rejects at 0.020 to
   0.048': the Hybrid values are 0.048 at both $N$, which is nominal.
   The conservative evidence in the base grid is OL+BDC only; the
   Hybrid evidence is the large-$N$ run (0.038 to 0.047). Cite it.
   *Verified (R).*
8. **Conclusion 7 cites the wrong table** (L1620): the 22 percent
   figure is in Table S15, not Table 9. *Verified (PDF).*
9. **Conclusion 8** (L1627 to 1629) says size at $N = 300$ and 600
   was evaluated 'for the robust analyses'; Section 3.1 (L794 to 795)
   also reports the model-based analysis from that run. *Verified
   (PDF).*
10. **'Only design with more than one discontinuation per patient'**
    (L353 to 354). Imprecise: Hybrid paths B and D discontinue once;
    say 'the only design in which some patients discontinue twice'.
    *Verified (PNG).*
11. **'About half the drug effect persists at that occasion'** (L357
    to 359). True at 1 week; at 0.5 week one week after the switch
    0.25 persists. *Verified by computation.*
12. **'1% to 1%'** (p17, L969 to 970; `rl_txt` does not collapse equal
    ends). *Verified (PDF).*
13. **Abstract coverage 'about 0.940'** (L168 to 169) quotes the lower
    bound of 0.940 to 0.951. *Verified (R).*
14. **'The null rates reach 0.070'** (L1222 to 1223) in the
    randomized multiple crossover is the model-based on/off analysis
    at $N = 35$; the robust analyses there are 0.042 to 0.058. Name
    the analysis. *Verified (R).*
15. **Baseline row comparison** (L1272 to 1273) uses unpaired SEs
    ('3.1 and 2.5 unpaired standard errors'), but the latent-level row
    and the generated visit were fitted to the same trials. Script 78
    pairs each of them against the fit without the row, not against
    each other, so the paired SE of the visit-against-latent contrast
    must be computed from `baseline-visit/all.rds`. It will be smaller
    than the unpaired value. *Inspected.*
16. **'Each measure carries its MCSE'** (L638 to 639) is not executed
    for $\kappa$, bias, empirical SD or coverage. *Verified (PDF).*
17. **Section 2.7 non-convergence** (L649 to 654) reports 6 of 57,000
    fits as if global; the robust fits fail in about 40 percent of
    trials in the crossover designs at $\rho = 0.9$, $N = 70$. Scope
    the sentence. *Verified (R).*
18. **Reference 6 title is stale.** The bib entry
    `pmsimstats_dgp_architectures2026` gives 'Two architectures for
    simulating biomarker-treatment interactions...'; paper 01 is now
    'Generating data for simulated clinical trials: a tutorial, with
    N-of-1 trials as a focused case'. *Verified (files).*
19. **Crossover repeats of families 2 to 4** (L1234 to 1238). 'The
    upper end comes from serial correlation $\rho = 0.9$ at $N = 70$'
    is true of the maximum (0.080), but 5 of the 52 null settings have
    a robust analysis above the band [0.031, 0.069], and three of
    them are not at $\rho = 0.9$: multiple crossover with 10 percent
    dropout at $N = 35$ (MAR, up to 0.076) and $N = 70$ (MCAR, up to
    0.074), and multiple crossover at a 2-week half-life, $N = 70$
    (selected-half-life 0.074). Name them. *Verified (R, `fc_n`).*
20. **Families 1 to 3 pooled size and its MCSE.** The robust
    analyses' pooled sizes in families 2 and 3 are 0.040 to 0.046.
    Shared random-number streams do not bias a pooled rate, but they
    make its variance larger than the binomial MCSE. The planning note
    `engine-null-rate-gap.md` (Section 3, test 2) measured a design
    effect of about 4.3 for the stored dropout settings, which shared
    streams in the same way, and found that the old shortfall was
    chance. Section 5 of that note asks for clustered standard errors
    wherever settings share seeds and says this applies to the B
    grids (families 2 and 3). The binomial MCSE used for the pooled
    rates in Figure 3 (script 37, L469 and L477) is therefore a lower
    bound for families 1 to 3, and the pooled rates 0.040 to 0.046
    show neither conservatism nor nominal size with the precision the
    bars suggest. Note the contrast: Figure 3's size bars are too
    narrow for families 1 to 3, while Table 5's paired SEs are too
    wide for family 4. *Inspected (note, script 37); the application
    to families 2 and 3 is inferred.*

## 7 Notation and terminology

`notation-lint.pl` reports the draft clean. *Verified.* Equations use
$Y_{it}$, $b_i$, $B_i$, $\beta_B$, $\beta_T$, $w_t$, $\rho_a$,
$D_{bc,it}$, $t^a_{1/2}$, $t_{sd}$, $t_{od}$, $t_{pb}$, $\eta_t$,
$\theta_{\text{true}}$ and $\kappa$ as in NOTATION.md. *Inspected.*
Remaining inconsistencies:

- **Analysis names.** Prose uses 'robust on/off analysis'; tables use
  'On/off, robust SE'; Figures 3 and 4 use A2b; Figure 5 uses
  'On/off, robust SE'; Table 1's caption mentions A0 to A4. Use one
  float label per analysis and map it to the prose name in Table 3.
- **Family names.** Table 4 and text: 'half-life and decay shape',
  'serial correlation'. Figures 3 and 4: 'Misspecified decay',
  'Autocorrelation'.
- **Process names.** Figure 2: 'Natural history', 'Component mean';
  text: 'natural course', 'process' (the paper 02 vocabulary plan
  adopts paper 01's terms).
- **Units.** NOTATION.md gives $\beta_{bm:D}$ in points per biomarker
  unit; with standardized $b_i$ it is points per biomarker SD, as
  L461 says. Note the scaling once.
- **Percent.** Mixed '%' (L969 to 972, L1355) and 'percent'
  (elsewhere). Mixed '4 of the four families' (L1034, L1400, L1579)
  and '4 of 4' (Abstract).
- **Minus signs.** Tables 5 and 7 print hyphens for negative values.
- **STYLE.md.** 'Holds size', 'held its size', 'keeps its size'
  (L784, L1218, L1588, L1621). Unqualified characterizations without
  a number: 'At 4 weeks the margin is similar' (L1143) and 'within
  Monte Carlo error of each other' (L1144 to 1145). The numbers are
  +7.4 points at 4 weeks, $N = 70$ (0.210 against 0.136), and the
  Weibull settings are within 0.014 of the known-half-life analysis
  (*Verified (R)*).
- **Severity-dependent dropout** (L1498 to 1500) is said to depend 'on
  a variable that the analyses do not include'. The baseline score is
  an outcome row in every analysis, so the mechanism is missing at
  random given observed data, and the stored data label it 'MAR'.
  Restate. *Inspected.*

## 8 Prioritized recommendations

1. **Fix the rendered defects.** L1033 to 1036: delete the sentence
   or make it conditional on `nrow(eq_out) > 0`. Regenerate Figures 3
   and 4 with `LADDER_NAMES=1 LADDER_DROP_A0=1` and the paper's family
   names; drop 'Part 1/Part 2' or define them. L969 to 970: collapse
   equal ends ('about 1%'). L241: delete 'A negative loss is a gain'.
2. **Align size claims with the evidence.** Abstract L163 to 164,
   L1588 and L1621: replace 'correctly sized' and 'held its size'
   with the numbers: pooled 0.043 to 0.052 by family, single settings
   0.034 to 0.066, one of 12 dropout settings above its band. Remove
   the banned phrases.
3. **Use one Monte Carlo SE for pooled contrasts.** In script 37,
   compute family SEs for family 4 as independent settings
   ($\sqrt{\sum n_s^2 se_s^2}/\sum n_s$), keep the bound for families
   1 to 3, and correct the captions of Table 5, Figure 4 and Table 7.
   The text's 0.2 points and Figure 4 will then agree.
4. **Qualify the gain by power level.** Abstract L172 to 173, L1110
   to 1111, L1441 to 1442: say the gain at 2 and 4 weeks is 7 to 8
   points at $N = 70$ and about 1 point at $N = 35$, where power is
   near 0.1. Add to the Figure 6 caption that those points are at
   $c_{bm} = 0.25$.
5. **Name the correlation profile.** L232 to 236 and L363: 'We use
   the decaying profile of the tutorial, in which the correlation is
   full on drug and decays at the carryover half-life.' Add one
   sentence in Section 4.3 that under the tutorial's proportional
   profile neither drug term is correctly specified and the ranking
   is untested. Update reference 6's title.
6. **Justify and quantify the baseline row.** Add two sentences to
   Section 2.5 on why every analysis includes it. In Section 3.5
   report the row's contribution (+0.108, +0.080 and $-0.002$ at
   $\rho$ = 0.5, 0.7, 0.9) with paired SEs, and replace the unpaired
   SEs at L1272 to 1273 with paired SEs of the visit-against-latent
   contrast computed from `baseline-visit/all.rds`. Use or delete the
   setup code
   at L68 to 89. Cut Section 3.5's range sentence (L1263 to 1267) to
   pay for it.
7. **Rest Conclusion 2 and the crossover case on the large-$N$
   evidence.** L1540 to 1545 and L1445 to 1467: cite the model-based
   rates at $N = 300$ and 600 (CO 0.053 to 0.068, two of four above
   the band; OL+BDC 0.029 to 0.039; Hybrid 0.038 to 0.047). Drop the
   Hybrid range from 'rejects at 0.020 to 0.048'. Rewrite L733 as a
   statement about $\kappa$. Cite Table S3.
8. **Carry the crossover $\rho = 0.9$ caveat into the conclusions.**
   Conclusion 5 and the Abstract should say that at $\rho = 0.9$,
   $N = 70$ in both crossover designs the robust fits failed in about
   40 percent of trials and the model-based test was liberal, so size
   was not established there. Scope Section 2.7's '6 failed' to the
   families.
9. **Restate the estimation caveat around the standard error.** L1405
   to 1418 and L1589 to 1590: replace 'the estimate is biased when the
   selected half-life is wrong' with the bias (at most $-0.15$ on
   $-3.6$), $\kappa$ (0.90 in the reference setting; 0.97 to 1.02 by
   family with the root mean square, supplement), and coverage. Report
   the RMS $\kappa$ in the main text, since `ladder-kappa-rms.csv`
   exists, and drop the corresponding limitation at L1506 to 1508.
10. **Address shared streams in families 1 to 3.** Either rerun
    families 2 and 3 with a separate seed per setting, as for family
    4, or report clustered standard errors for their pooled rates (as
    `engine-null-rate-gap.md` Section 5 recommends) and say in the
    Figure 3 caption that the binomial bars understate the error for
    families 1 to 3. Also name the five robust excursions in the
    crossover repeats (L1234 to 1238; my item 19).
11. **Reorder Results.** Move L784 to 796 into Section 3.6 after
    Table 9. Move L1100 to 1126 and Figure 6 into a new subsection
    before Robustness. Move Aims before Terms and make them specific.
12. **Complete Methods.** Extend Table 4 with the sample-size,
    large-$N$, baseline-visit and five further runs (designs, $N$,
    $c_{bm}$, $t_{1/2}$, trials, seeds, engine) and cut the prose at
    L603 to 631 accordingly. State R and package versions and the
    seeding scheme in Section 2.7, and that the block-dropout study
    used a second engine. Explain the exclusion of 0 from
    $\mathcal{T}$ at L532.
13. **One size criterion.** Define the two-MCSE band as the criterion
    in Section 2.7, drop the 0.04 to 0.06 shading from Figure 3 (or
    define it there), and state the $\pm 0.01$ margin only in Table 7.
14. **Correct factual slips.** L353 to 354 ('some patients
    discontinue twice'),
    L357 to 359 ('about half'), L1620 (Table S15), L1627 to 1629 (all
    analyses at large $N$), L1222 to 1223 (name the analysis), L1498
    to 1500 (dropout mechanism), L382 to 383 against Figure 2
    (re-exposure rule), Table 2 caption (attribution of $\rho$ and
    $c_1$), Figure 1 legend glyphs, Figure 2 labels.
15. **Rewrite the dropout paragraph** (L1197 to 1212): leave the rates
    to Table S9, report the fall from rate 0.1 to 0.3 averaged over
    mechanisms with its SE (0.018, SE 0.016 at $N = 35$; 0.026, SE
    0.013 at $N = 70$), and drop the comparison of relative cost
    between $N = 35$ and 70. Tie Conclusion 5's 'Heavier missingness
    costs every analysis power' to those numbers, after checking the
    other analyses in Table S9.
16. **Add Discussion elements at no net cost.** A three-sentence
    strengths paragraph, a two-sentence design implication (the
    spacing of the first off-drug occasion governs the loss, F5), and
    a three-sentence future-work paragraph. Pay for them by cutting
    Section 4.4 to two sentences and Table 6's Non-conv column.
17. **Shorten the Abstract** to about 300 words: one sentence each on
    the question, the process and analyses, size, the gain by half-life
    and design, selection cost and coverage, sample size, and the
    recommendation with its conditions. Drop the random-intercept
    result and the baseline-visit detail.
18. **Show MCSE where promised.** Add MCSE for $\kappa$ and coverage
    in Tables 6 and 8, or narrow the promise at L638 to 639 to
    rejection rates.

## 9 Status of the earlier review's recommendations

The earlier review's line numbers refer to a 1,538-line draft; the
current locations are given here.

| No. | Earlier recommendation | Status | Current location and note |
|---|---|---|---|
| 1 | Restate the central result by half-life and design; add a gain figure | Resolved | Figure 6, L1100 to 1122, Abstract, Conclusion 5. New gap: power-floor at $N = 35$ (my item 4) |
| 2 | Define the poolings | Mostly resolved | L656 to 665. Figure 4 caption still omits each family's reference alternative |
| 3 | Fix Conclusions 1 and 2 | Partly resolved | Conclusion 1 resolved (three differences named). Conclusion 2 reports crossover rates but still calls Hybrid conservative (my item 7). One-paragraph Conclusions is superseded by the settled numbered list |
| 4 | Qualify 'carryover costs power, not size' | Mostly resolved | L1332 to 1345 use the large-$N$ run. L218 still says 'we check size in every scenario' |
| 5 | Correct the 'upper bounds' claim; report the row's contribution | Partly resolved | Claim corrected (Abstract, L1273 to 1274, L1484 to 1491, Conclusion 8). Contribution not reported; dead code remains (L68 to 89) |
| 6 | Put every run in Methods; Aims first | Partly resolved | Runs described in prose (L603 to 631). Table 4 not extended. Aims still after Terms and incomplete |
| 7 | Report the multiple-crossover size excess at $\rho = 0.9$ | Resolved | L1234 to 1254 now give failures and conditional rates. Carry into Conclusion 5 (my item 8) |
| 8 | Rework the estimation caveat around coverage and RMS $\kappa$ | Open | L1405 to 1418, L1589 to 1590 still attribute the shortfall to bias |
| 9 | Strengthen the recommendation's rationale; explain excluding 0 | Partly resolved | Asymmetric risk stated (L1430 to 1443). The two 'properties' remain non-distinguishing; exclusion of 0 not explained |
| 10 | One size criterion | Open | Band, 0.04 to 0.06 tolerance, $\pm 0.01$ margin and 'one paired SE' all remain |
| 11 | Map the names | Partly resolved, partly regressed | Prose and Figure 5 use descriptive names; Figures 3 and 4 now show codes A0b to A4b |
| 12 | Align notation with NOTATION.md; add Gompertz formula | Resolved | L367 to 383, L463 to 493; lint clean |
| 13 | MCSE for every measure; software and seeding in Methods | Open | Tables 6 and 8 unchanged; software only in the supplement, without versions |
| 14 | Discussion elements (literature, strengths, design, future work) | Open | Section 4.4 still a list after Limitations; no strengths, design or future-work paragraphs |
| 15 | Fix Figure 2; draw the baseline row in Figure 1 | Open | Labels, shading and re-exposure unchanged; no week-0 mark |
| 16 | Cite Table S3 and Tables S11 to S14, Figures S3 and S4 | Partly resolved | S11 cited (L1272). S3, S12 to S14 and all supplementary figures uncited |
| 17 | Small errors | Partly resolved | 'By design' fixed. Open: '1% to 1%' (L969 to 970), orphan sentence (L241), 'about half' (L357 to 359), two-decimal ranges (L711 to 713), hyphen minus signs, mixed '%' and 'percent', Table 2 attribution, dead code |
| 18 | After the rerun: move the large-$N$ paragraph, shorten the Abstract, recheck family 4 numbers | Partly resolved | Family 4 numbers rechecked and consistent with the rerun (Verified R). Large-$N$ paragraph still in Section 3.1; Abstract still about 590 words |

Items from the earlier review's Section 7 and Section 2 not covered
by its list:

| Earlier item | Status | Current location |
|---|---|---|
| Sec. 7 item 1, Conclusion 1 causal attribution | Resolved | L1533 to 1539 |
| Sec. 7 item 8, 'which has the same inference' | Open | L1100 |
| Sec. 7 item 9, measurement-error framing against 'a different term' | Open | L213 to 215 against L551 to 553 |
| Sec. 7 item 10, severity-dependent dropout framing | Open | L1498 to 1500 |
| Sec. 7 item 12, HTML comment in Conclusion 5 | Resolved | No comment remains in L1572 to 1599 |
| Sec. 7 item 15, Monte Carlo rule at the Results opening | Open | L669 to 671; belongs in Section 2.7 |
| Sec. 7 item 16, 'margin is similar', 'within Monte Carlo error' | Open | L1143 to 1145 |
| K5, why only a third of the loss is recovered | Open | L970 to 972, L1354 to 1356 |

## 10 Scope of this review

- Not re-derived: the closed-form claims (Equation 4 as the on-drug
  slope, the predictor values 0.06 and 0.71 at L542 to 544) were
  inspected, not recomputed; 0.06 and 0.71 match
  $2^{-1/0.25}$ and $2^{-1/2}$ by hand.
- Supplement: read through as text; its tables were compared with the
  main text where the main text quotes them; its figure PNGs were not
  opened.
- Not checked: the supplement's internal numbers beyond those the
  main text quotes, the bibliography against the published sources,
  the Hendrickson parameter values against the publication, and
  whether the abstract has sentences over 30 words (inspected
  visually; none found).
- Not run: any simulation. The proposed rerun of families 2 and 3 is
  a recommendation, not a finding.
- The STYLE.md grep and `notation-lint.pl` were run on `draft.Rmd`
  only, not on `supplement.Rmd`.
