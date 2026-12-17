# Independent review of paper 02 (third pass): flow, presentation, IMRaD
*2026-12-17 15:10 PST*

pmsimstats team

Manuscript: `analysis/report/02-carryover-sensitivity/draft.Rmd`
(rendered `draft.pdf`, 2026-12-17 15:02), with `supplement.Rmd`
(`supplement.pdf`, 2026-12-17 14:45) and `shared-data.R`. Line numbers
below are those of `draft.Rmd` unless marked 'PDF'. The review was
drafted from the manuscript alone. Review 2026-12-17b was read only
after the draft was complete (Section 10). After reading it I made
these changes to Sections 1 to 9: M5 and recommendation 4 now respect
the settled numbered format of the Conclusions; minors 31 and 32 were
added (both are also 17b items); M2 was corrected (the known-half-life
bias at 2 weeks is 3.3 percent, not below 3) and given MCSEs; minor 12
was reworded; minor 17 was withdrawn; M6 notes that 17b raised it
first. M3 and minor 33 were added after a check of the project notes
that 17b prompted indirectly.

How each claim was established is marked as follows. *Verified*: I ran
code against the stored data and observed the value. *Inspected*: I
read the source, the rendered text or a stored summary and confirmed
it. *Inferred*: consistent with what I read but not checked directly.

## 1. Summary and overall grade

The paper asks which mixed-model analysis to use for a
biomarker-by-treatment interaction in aggregated N-of-1 trials when the
drug effect carries over and the half-life is unknown. It compares an
on/off analysis with a model-based or CR2 standard error, a
known-half-life benchmark with an exposure-weighted drug term, and a
selected-half-life analysis that picks the half-life by AIC on the
model without the interaction. It recommends the selected-half-life
analysis for a predictive-only biomarker under the correlation
encoding.

The numbers are sound. All 22 values I recomputed from the per-trial
fits, read from the stored summaries or checked by arithmetic matched
the rendered text (Section 7). The size evidence is careful: paired contrasts,
pooled rates, an equivalence check with a declared post hoc margin and
a large-$N$ null run with separate seeds. The limitations are stated
openly, including that the comparison favors the exposure-weighted term
by construction (lines 1343-1356).

The presentation has four problems that a referee would raise first.
(1) The Methods say the selected-half-life analysis is evaluated as a
test and not as an estimator (lines 516-520). The abstract, Discussion
and Conclusions then recommend its estimate (lines 141-143, 1373-1375,
1412-1419, 1601). (2) The bias caveat for that estimate, 'up to 9
percent', comes from the base grid only. In family 2 at a true
half-life of 4 weeks it reaches 15 percent (verified). (3) The
practical gain exists only at true half-lives of 0.5 to 1 week or more
in the two designs with a discontinuation phase. The paper never
states which half-lives are plausible, so a reader cannot judge how
often the gain applies. (4) The Discussion and the eight Conclusions
restate the Results at length. The headline gain appears four times.
The Conclusions are a second Discussion rather than a summary.

**Grade: C (major revision).** The evidence is reproducible and
honestly qualified. The estimation recommendation contradicts the
Methods, one caveat understates its own evidence, and the closing
sections are too long and repetitive for the main message to land.

## 2. Major issues

**M1. The estimation recommendation contradicts the stated evaluation
target.** Lines 516-520 state: 'We evaluate this analysis as a test of
$c_{bm} = 0$, not as an estimator of $\theta_{\text{true}}$. The
coefficient targets $\theta_{\text{true}}$ only for the known-half-life
analysis.' The abstract (line 143), Section 4.2 (lines 1373-1375,
1412-1419) and Conclusion 5 (lines 1600-1609) recommend the estimate
'with the coverage stated'. A reader meets the opposite claim six pages
apart. The bias comparison at lines 1407-1412 also sets the robust
on/off analysis (mean absolute bias 0.40, up to 1.16) against
$\theta_{\text{true}}$, although line 518-519 says its coefficient is
'the coefficient of a different term'. That comparison is not like for
like (inspected, `shared-data.R` `est_bias`). The estimation
recommendation is the newest text (commit 14c7c5c95), so lines 514-520
are most likely a stale Methods passage. Fix (preferred): rewrite
lines 514-520 to say the selected-half-life coefficient is evaluated
as an estimator of $\theta_{\text{true}}$ under the correlation
encoding, with bias, empirical SE and coverage as the measures, and
relabel the on/off bias at lines 1410-1412 as the attenuation of a
different coefficient. Alternative: keep lines 516-520 and remove the
estimation recommendation from the abstract, Section 4.2 and
Conclusion 5. Review 2026-12-17b raised the test-or-estimator
ambiguity at Equation 4 before the estimation recommendation existed.

**M2. The bias caveat understates the stored evidence.** Line 1414-1415
states that the estimate 'may be off by up to 9 percent of the
interaction'. The helper `eb_rel()` filters `source == 't1'`, the base
grid, where the true half-life lies inside the candidate grid. I
recomputed the bias of the selected-half-life analysis from `row_all`
in family 2 (verified). At a true half-life of 4 weeks and
$c_{bm} = 0.25$ ($\theta_{\text{true}} = -2.0$), the bias is $+0.30$
(MCSE 0.09) at $N = 35$ and $+0.24$ (MCSE 0.07) at $N = 70$, or 15 and
12 percent. At 0.2 week it is $-0.14$ and $-0.15$ (MCSE 0.07 and 0.05,
7 percent). The known-half-life analysis has bias of 1.9 to 3.3
percent at 2 and 4 weeks, within 1.5 MCSE of zero. The absolute bias
at 4 weeks (0.24 to 0.30) is no larger than the base-grid maximum
(0.31, MCSE 0.06, OL+BDC). Only the relative figure exceeds 9 percent,
because $\theta_{\text{true}}$ is smaller at $c_{bm} = 0.25$. Fix:
report the bias in outcome points and as a percentage over every
exponential-decay alternative of families 1 and 2, and state that the
relative bias grows when the true half-life lies above the candidate
grid.

**M3. The clinical range of the half-life is never stated.** The gain
over the robust on/off analysis is near zero at half-lives of 0.5 week
or less under Hybrid and at every half-life under the crossover design
(lines 1077-1085, verified for the 1-week settings). It is 4 to 10
points only at 1 week or more under Hybrid and OL+BDC. Line 171 says
'Half-lives above the pharmacological range are read as behavioral
scenarios', but the range is never given. A reader cannot tell whether
the 1-week setting, on which the headline rests, is typical or extreme.
The project notes give 0.1 to 0.2 week for prazosin (`CLAUDE.md`,
'Statistical parameterization'; inferred from project notes, not from
the manuscript). On that range the gain under Hybrid is $-0.2$ to
$+0.6$ points at 0.2 and 0.5 week (line 1081), so the benefit lies
almost entirely in the behavioral scenarios. If that is the intended
reading, the paper should say so plainly. Fix: add one sentence to
the Introduction (after line 171) giving the pharmacological range
for a representative drug class and the source,
and one sentence in Section 4.2 stating which of the studied half-lives
fall inside it.

**M4. The data-generating profile is not justified where it is
chosen.** Line 197-199 adopts 'the tutorial's decaying profile'. Paper
01 uses the proportional profile in its examples (paper 01 lines
650-653, inspected) and reports that the Hybrid design loses more power
under it (paper 01 lines 1340-1345). Paper 02 states only in the
Discussion (lines 1354-1356) that the ranking is untested under the
proportional profile. The reader learns at the end that the companion
paper's own default was not run. Fix: in the Introduction paragraph at
lines 194-211, give the reason for the decaying profile (it makes the
known-half-life term correctly specified for the biomarker-dependent
mean, line 1344-1348) and state there that the proportional profile is
not studied.

**M5. The Discussion and Conclusions repeat the Results.** The gain at a
1-week half-life ('+4.2 to +8.6 ... +4.6 to +10.0') appears in the
abstract (lines 129-131), Results (lines 1081-1084), Section 4.2 (lines
1434-1436) and Conclusion 5 (lines 1590-1592). The CR2 pooled size
range appears at lines 1331-1332, 1420-1421 and 1554-1555. Conclusion 5
alone is 36 lines and contains its own estimation, crossover and
dropout paragraphs. Conclusion 1 concerns the random-intercept
analysis, which the main text never evaluates (line 225-226 sends it
to the supplement). The planning notes record the numbered list as a
settled decision (review 2026-12-17b, preamble), so the fix concerns
length, not format. Fix: keep the numbered list but limit each item to
one to three sentences that state the conclusion and its condition,
with no number that is not in the Results. Move the crossover statement
(lines 1449-1474, 1594-1600) into Section 4.2 only. Move Conclusion 1
to the supplement.

**M6. Power comparisons between analyses of different size are not
size-adjusted in the main text.** The headline gains compare the
selected-half-life analysis with the robust on/off analysis, both near
nominal, which is fair. The comparison with the model-based on/off
analysis under the crossover design (lines 1455-1460: 0.525 against
0.477) is not, and the supplement has a size-adjusted table (Table S3)
that the main text never cites for this purpose. Table S3 shows that
under CO at $N = 35$ the model-based on/off analysis keeps a
size-adjusted lead (0.402 against 0.344 at $c_{bm} = 0.45$), while at
$N = 70$ the selected-half-life analysis leads (0.772 against 0.722)
(inspected, supplement PDF). Both differences are within about one to
two bootstrap SEs (0.02 to 0.04), so this is a presentation gap rather
than evidence against the recommendation. Review 2026-12-17b raised it
first. Fix: cite Table S3 at line 1460 and state the size-adjusted
comparison. This also answers the obvious referee
question about whether the robust standard error simply buys power by
being less conservative (lines 792-797).

## 3. Minor issues

1. Lines 345-346 say the drug response 'runs on the cumulative time on
   drug'. Figure 2 shows the drug-response mean at week 16 (4.3) equal
   to its value at week 4, so the clock restarted at re-exposure.
   Paper 01 states the same rule (paper 01 lines 371, 378, 473). I
   inverted the Gompertz mean at week 16 to a clock value of about 4
   weeks (inferred by hand from Table 2 values). Replace 'cumulative
   time on drug' with 'time on drug, which restarts at re-exposure',
   here and in Table S1.
2. Line 205: 'where a negative value is a gain' is vestigial. The CO
   losses are +3 to +6 percent (verified, `rl_i`). Delete the clause.
3. Lines 320-323: 'about half the drug effect persists' holds only at a
   1-week half-life ($2^{-1} = 0.5$). At 0.5 week it is 0.25. Say 'at a
   1-week half-life'. Lines 317-318 call Hybrid 'the only design with
   more than one discontinuation per patient'. Paths B and D
   discontinue once (Figure 1, inspected). Say 'the only design in
   which some patients discontinue twice'.
4. Table 2 caption (lines 395-399) and line 404 attribute all values to
   Hendrickson et al. The project notes record that the serial
   correlation $\rho = 0.7$ in separable form and $c_1 = 0.2$ belong to
   the recommended process, not the published one (inferred from
   `CLAUDE.md`, 'Named processes'). Attribute the Gompertz, SD,
   biomarker and baseline rows only.
5. 'Band' has two meanings. The two-MCSE band is $[0.031, 0.069]$ at
   500 trials (line 276, 609). Figure 3 shades a fixed 0.04 to 0.06
   tolerance (line 647), and line 680-682 counts families 'in the 0.04
   to 0.06 band'. Call the second one 'tolerance' throughout.
6. Rendered '4 of the 4 families' (line 680-682) and '4 of the four
   families' (lines 1385, 1587-1588). Use 'all four families'.
7. Table 5 prints '-0.000' in family 4 (PDF line 746). Format to
   '0.000'.
8. Gains are given in points with SEs in proportions in the same
   sentence (lines 893-894 '8.8 points (SE 0.016)', line 946). Use one
   scale.
9. Lines 1396-1399: 'the calibration ratio is a few percent below one
   pooled over a family'. At the alternative, $\kappa$ of the
   selected-half-life analysis is 0.96, 1.00, 1.00 and 0.94 in
   families 1 to 4 (verified, `ladder-kappa-rms.csv`). Say 'in families
   1 and 4'. The root-mean-square $\kappa$ (line 1400-1402) is
   introduced only in the Discussion. Define it in Section 2.7.
10. Line 1032: 'Selection widens the sampling distribution, and the
    robust standard error does not fully follow.' The pooled $\kappa$
    on the next line (0.96 to 1.01 against 0.97 to 1.01) does not show
    this. Only the reference setting (0.90) and the median (0.97) do.
    Lead with those.
11. Line 1445: 'a trial with a long one gains up to 8 points'. OL+BDC
    gains 10.0 points at 1 week (verified). Say 'up to 10 points'.
12. Line 1553 places the citation of Table S3 after the model-based
    on/off rejection rate of 0.082 to 0.104 at $\rho = 0.9$ under CO,
    so it reads as the source of that rate. Table S3 is size-adjusted
    power and belongs with the power comparison (M6). Table S14 does
    not show the model-based analysis either (inspected), so the rate
    is not tabulated anywhere. Move the citation and add a column to
    Table S14.
13. Lines 765, 1462 and 1547-1548 quote model-based on/off rates at
    $N = 300$ and 600. Table S10 shows only the robust analyses
    (inspected). Add the model-based column.
14. Lines 1449-1453 say a model with expectancy terms is not identified
    under the crossover design because expectancy is constant after
    baseline. Every analysis here includes a baseline row with
    expectancy zero (line 274, 456-459). With that row, an expectancy
    column is 0 at baseline and 0.5 afterward and is not collinear with
    the intercept, the week or the drug term (inferred by algebra, not
    tested by a fit). Check whether the statement still holds with the
    baseline row, and reword or delete it.
15. The abstract (line 134) says 'both crossover designs' before the
    multiple crossover is introduced. It also uses MCSE, OL+BDC and
    $c_{bm}$ undefined. The abstract has about 345 words (inspected,
    PDF word count). *Statistics in Medicine* allows about 250
    (`planning/plan-03-length-to-10000-words.md`).
16. Abstract lines 132-133: 'Its 95 percent interval covered at 0.940
    to 0.951' reads as a range over settings. It is the lower and upper
    bound of one mean coverage over the 24 base-grid settings. The
    reference setting covers at 0.922 and the lowest setting 0.920
    (verified, `coverage-summary.csv`). Say 'covered at 0.94 to 0.95 on
    average and 0.92 in the worst setting'.
17. Withdrawn. Section 3.4.2 says 'five further studies' (line 1191),
    and the supplement has five headed studies, with the two
    multiple-crossover versions under one heading. The count is
    consistent.
18. Line 1191-1192 says each further study fits every analysis 'on the
    same trials'. Supplement lines 123-129 (PDF) say the block-dropout
    trials 'come from a second implementation ... and are not paired
    with the others' and have no paired SE. Qualify line 1191.
19. Line 1474 ends Section 4.2 on a dangling sentence ('We state the
    recommendation for the correlation encoding.'), already said at
    line 1376-1377. Delete.
20. Conclusion 8 (lines 1645-1652) says 'Every analysis includes the
    baseline visit as an outcome row', then 'The power values are
    conditional on both'. 'Baseline visit' conflicts with the
    latent-level 'baseline row' of Section 3.5, and 'both' has no clear
    antecedent. Rewrite as two sentences naming the two conditions.
21. Lines 1427-1429 ('Where the biomarker may predict the natural-course
    trend, that study also analyzes the baseline visit. In this paper
    every analysis includes the baseline row.') read as a contradiction.
    State what the other study does differently in one sentence.
22. Figure 2: legend says 'Natural history' and the axis 'Component
    mean'. The text uses 'natural course' and 'process' (Table 1). The
    grey shading is not explained in the caption (inspected, PNG).
23. Figure 6 mixes $c_{bm} = 0.25$ (Hybrid at 0.2, 2 and 4 weeks) with
    0.30 and 0.45 elsewhere, so the size of the gain partly reflects
    effect size. The Hybrid panel spaces 0, 0.2, 0.5, 1, 2, 4 evenly,
    while the other panels use a linear axis (inspected, PNG). State
    the uneven axis in the caption or use a log scale for all panels.
24. Figure 6 is first cited in Section 2.7 (line 631-632), before
    Figures 3 to 5. Remove the forward reference or cite it as 'see
    Section 3.3'.
25. 'Type I error', 'size' and 'null rejection rate' are used
    interchangeably (for example lines 426, 669, 1155). Pick one term
    for the measure and one for the nominal level.
26. Percent formatting: '31% to 34%' (lines 942-943, 1336) against
    'percent' elsewhere. Use one form.
27. Non-convergence handling is in the supplement and in code
    (`valid = converged & !is.na(p_value)`), not in Section 2.7. State
    there that failed fits are excluded from the denominators, which
    matters for the $\rho = 0.9$ crossover settings with 35 to 44
    percent failures.
28. The number of trials (500, 1,000, 2,000) is given but not justified.
    Add one sentence: 500 trials give an MCSE of at most 0.022 for
    power and a two-MCSE band of $\pm 0.019$ for size.
29. Software (nlme, clubSandwich, lme4, lmerTest) appears only in the
    supplement. Name it in Section 2.5, with the R version.
30. `supplement.pdf` (14:45) is older than the last edit to
    `shared-data.R` (15:01). Some supplement numbers may be stale
    (unverified). Re-render before submission.
31. Line 605-606 promises that 'Each measure carries its Monte Carlo
    standard error'. Tables 6 and 8 give no MCSE for $\kappa$,
    empirical SD, bias or coverage. Add them or narrow the promise to
    rejection rates.
32. Figure 1 legend uses an open circle for both 'Off drug' and
    'Blinded' (inspected, PNG). Use a separate key for the shape.
33. Line 1339 and Conclusion 4 (lines 1578-1579) state that leaving
    the interaction out of the selection 'keeps the size of the
    known-half-life analysis'. The paper has no comparator in which
    the interaction is in the selection model. The stored code E7cr2
    exists, but neither the main text nor the supplement reports it
    (inspected by grep). Lines 1386-1388 hedge correctly ('the likely
    reason'). Either report the with-interaction selection or cite the
    project evidence for it, or reword lines 1339 and 1578-1579 to
    match lines 1386-1388. This also qualifies my favorable comment on
    the selection rule in Section 4.
34. The Declarations follow the BMC template (lines 1658-1681), while
    `planning/plan-03-length-to-10000-words.md` targets *Statistics in
    Medicine*. Align them with the target journal.

## 4. Section-by-section comments

**Title and abstract (lines 1-151).** The title is accurate. The
abstract is too long (minor 15) and packs 15 numbers into Results.
Keep the base-grid size, the large-$N$ size, the 1-week gain by design,
the worst loss and the sample size. Drop the '34 single settings'
count and the crossover failure sentence from the abstract. The
Conclusions paragraph states the recommendation first, which is right,
but 'It needs no half-life' (line 143) is ambiguous. Say 'It needs no
half-life from the analyst'. The estimation clause conflicts with the
Methods (M1).

**Introduction (lines 153-239).** The order is logical: the design, the
problem (carryover), the mechanism (attenuation and extra variance),
the gap (no study of the interaction), the encoding, the analyses, the
stresses and the framework. The mechanism paragraph (lines 173-181)
is the best in the paper. It states the expectation (power, not size)
before the evidence. Three gaps. The aim is stated as a question at
lines 161-163 but not restated as a numbered aim, which appears only in
Section 2.2. The pharmacological half-life range is missing (M3). The
choice of the decaying profile is not justified here (M4). Lines
200-206 quote this study's own result in the Introduction ('the on/off
analysis of this study loses 28 to 47 percent'). Results belong in
Results. Replace with the tutorial's finding and a forward reference.

**Methods, 'Simulation design' (lines 241-632).** ADEMP elements are all
present. Aims (286-293), data-generating mechanisms (295-413, 527-598),
estimand (415-427), methods (428-525) and performance measures
(600-632). The order differs from ADEMP: a 16-row glossary (Table 1)
comes before the aims. STYLE.md section 4 asks for a glossary before
the Abbreviations, not as the first Methods subsection, so the aims
should come first and the glossary can move to the end of the Methods
or to the supplement. The Terms table repeats definitions given again in the
text (exposure-weighted predictor in Table 1 and Equation 6; $\kappa$
in Table 1 and line 606-608). The paragraph on 'Further runs' (lines
583-598) lists six studies in one paragraph of 16 lines. A small table
(run, design, settings, trials, seed) would be clearer. The large-$N$
null run is described under 'Sample size' (lines 578-581) but reported
under 'Size' (lines 753-766). That is acceptable, but the Results
sentence 'A required N is useful only if the test has nominal size at
that N' (line 753) refers to Section 3.6, which the reader has not yet
seen. Move the large-$N$ paragraph to Section 3.6.

The justification of the selection rule is good: equal parameter
counts make AIC equal to maximum likelihood, ML rather than REML is used
for comparison, and the interaction is left out (lines 503-512). The
benefit of leaving the interaction out is asserted, not shown (minor
33). The sentence 'The grid was not tuned to these results' (line
511-512) is an assertion. State when the grid was fixed relative to
the runs.

**Results (lines 634-1307).** The order is size, power from modeling
carryover, cost of selection, robustness, baseline row, sample size.
That follows the ladder logic of the analyses and is sound. STYLE.md
section 1 asks each Results subsection to open with what was done and
what was found. Most subsections open with a pointer to a figure or
table instead ('Figure 3 shows ...', line 669; 'Table 6 gives ...',
line 884). Problems:

- Section 3.1 (lines 667-766) mixes three topics: pooled size, the
  calibration ratio, and the large-$N$ check. The sentence 'The
  departure from nominal size therefore comes from the assumed
  covariance' (lines 700-701) is a causal claim from a correlation
  between $\kappa$ and size. Soften to 'is consistent with'.
- Section 3.2 (lines 768-955) is clear. The reference-setting
  paragraph (lines 884-895) and Table 6 duplicate Figure 5 at
  $N = 70$.
- Section 3.3 (lines 957-1101) carries the core argument (selection
  costs little) and is convincing for the test. Its last paragraph
  (lines 1075-1097) is the most important finding of the paper (where
  the gain exists) and is buried at the end of a subsection titled
  'The cost of selecting the half-life'. Make it its own subsection,
  'Where the selected half-life gains'.
- Section 3.4 (lines 1103-1232) has a bold run-in paragraph and two
  numbered subsections, an inconsistent hierarchy. Make the first
  paragraph Section 3.4.1. Section 3.4.2 is 44 lines of numbers. Most
  belong in the supplement. Keep the multiple-crossover result and the
  robust-fit failures at $\rho = 0.9$.
- Section 3.5 (lines 1234-1256) is clear and honest. The final sentence
  'A noise-free baseline row therefore does not bound power from above'
  is the right conclusion.
- Section 3.6 (lines 1258-1307) is clear. The statement that $N$ scales
  as $1/c_{bm}^2$ by construction (lines 576-578, 1265-1267) is
  correctly disclosed.

**Discussion (lines 1309-1534).** Principal findings come first (good).
The 'by construction' paragraph (lines 1343-1356) is the most important
caveat and is well placed. Missing elements: there is no strengths
paragraph (paired design, separate-seed null reruns, large-$N$ check,
equivalence check). The comparison with the literature (Section 4.4,
lines 1516-1534) follows the Limitations and mainly lists papers. It
should come before the Limitations and say how this paper's findings
relate to Blackston et al. and Gärtner et al. in one or two sentences
each. Implications for practice are spread over Sections 4.2 and 5.
The Limitations are complete and frank. The 'Status' paragraph (lines
1478-1480) is correct and consistent with the exploratory framing.

**Conclusions (lines 1536-1656).** See M5. This section is 120 lines,
about as long as the Discussion. It introduces new numbers (Conclusion
2: model-based rates at large $N$; Conclusion 8: power range 0.23 to
0.63). Conclusions should contain no number that is not in the
Results.

**Declarations (lines 1658-1681).** Complete for a BMC-style journal.
The repository URL is given. Competing interests and contributions are
placeholders.

## 5. Flow and the scientific argument

The key features and where they first appear:

- *Question* (lines 161-163): clear. Justified by the gap at lines
  191-192.
- *Analyses compared* (lines 213-226, Table 3): clear. The ladder logic
  'each changes one thing' (line 472-473) is a strength. The benchmark
  status of the known-half-life analysis is stated at first mention.
- *Main findings*: (a) carryover costs power, not size (expected at
  lines 176-181, shown at lines 1313-1326); (b) the robust SE fixes the
  conservative model-based test in the discontinuation designs (lines
  690-701); (c) exposure weighting recovers about one third of the loss
  (lines 941-943); (d) selection costs almost nothing in power or size
  (lines 987-1008); (e) the net gain depends on design and half-life
  (lines 1075-1097). Findings (a) to (d) are clearly articulated. (e)
  is the finding that decides whether the recommendation matters, and
  it is stated last and with no clinical anchor (M3).
- *Recommendation* (lines 1373-1389): clearly stated, with conditions.
  The test recommendation is justified. The estimate recommendation is
  not consistent with the Methods (M1, M2).

The argument is compelling for the narrow claim: under this process,
choosing the half-life on the model without the interaction keeps size
and nearly all of the benchmark's power. It is less compelling for the
practical claim that analysts should switch. The gain is zero in the
crossover design, zero at short half-lives, and up to 10 points only at
a 1-week half-life in two designs. The robust on/off analysis is
simpler and loses at most a few points. The asymmetric-risk argument
(lines 1440-1447) is the right one, but it needs the half-life range
to carry weight.

A reader would get lost at three places: the switch between
'selected-half-life analysis as test' and 'as estimator' (lines 516 to
1601); the two bands (lines 609 and 647); and Section 3.4.2, where 20
numbers from six studies arrive in one paragraph.

## 6. Tables, figures and displayed equations

| Item | Lines | Needed | Placed | Verdict |
|---|---|---|---|---|
| Tab 1 Terms | 256-284 | yes | first | trim 4 rows |
| Tab 2 Params | 382-402 | yes | ok | fix caption |
| Tab 3 Analyses | 462-477 | yes | ok | good |
| Tab 4 Families | 554-568 | yes | ok | add $c_{bm}$ |
| Tab 5 Steps | 711-741 | partly | ok | overlaps Fig 4 |
| Tab 6 Ref cell | 897-932 | partly | ok | overlaps Fig 5 |
| Tab 7 Equiv. | 1010-1030 | partly | ok | merge into text |
| Tab 8 Coverage | 1055-1073 | yes | ok | add ref setting |
| Tab 9 Sample N | 1284-1307 | yes | ok | good |
| Fig 1 Schedules | 301-303 | yes | ok | good |
| Fig 2 Means | 378-380 | partly | ok | legend, shading |
| Fig 3 Size | 686-688 | yes | ok | rename band |
| Fig 4 Power | 799-801 | yes | ok | dense, see note |
| Fig 5 Power/HL | 953-955 | yes | ok | good |
| Fig 6 Gain/HL | 1099-1101 | yes | cited early | axis, $c_{bm}$ |
| Eq 1 Outcome | 331-334 | yes | ok | good |
| Gompertz (unnum.) | 339-341 | yes | ok | number it |
| Eq 2 Cor profile | 350-358 | yes | ok | good |
| Eq 3 Decay | 363-367 | yes | ok | good |
| Eq 4 Estimand | 420-423 | yes | ok | see M1 |
| Eq 5 Analysis | 430-434 | yes | ok | good |
| Eq 6 $D_{bc}$ | 445-453 | yes | ok | merge with Eq 3 |
| Eq 7 Selection | 494-501 | yes | ok | simplify |

Notes on the table above.

- **Table 1.** Sixteen rows is long for a main-text glossary. 'Setting',
  'Common random numbers', 'Repeatable share' and 'Model-based and
  robust standard errors' are each defined again in the text. The
  caption's mention of codes 'such as A0 to A4' belongs in the
  supplement's crosswalk.
- **Table 4.** The $c_{bm}$ values of each family are in the text
  (lines 538-548) but not in the table. Add a column. The table does
  not show the two single settings of family 2 or the $N$ values.
- **Table 5 and Figure 4.** The power rows of Table 5 are the lower
  panel of Figure 4. Keep the figure and move the table's power rows to
  the supplement, or keep the table and drop the lower panel.
- **Table 6.** Its power column at $N = 70$ is Figure 5's Hybrid panel.
  The non-convergence column is all zeros. Keep the $\kappa$, empirical
  SD and bias columns, which are new information, and drop the
  duplicated power and the zero column.
- **Table 7.** Four rows that say 'yes'. One sentence with the widest
  interval ($-0.0085$ to $+0.0079$) carries the same information.
- **Table 8.** Mean coverage hides the worst setting. The reference
  setting (0.922 to 0.928) is quoted in the text but not shown. Add it,
  or a minimum-coverage column for both bounds.
- **Figure 2.** The y-axis label and legend use 'Component' and
  'Natural history' (minor 22). The figure dates from 2026-12-14,
  before the vocabulary change (inspected, file time).
- **Figure 3.** Clear. The shaded 0.04 to 0.06 tolerance competes with
  the two-MCSE band used in the text (minor 5).
- **Figure 4.** The lower panel mixes paired SEs that are upper bounds
  (families 1 to 3) with exact ones (family 4), so the bar lengths are
  not comparable across panels. The caption says so, but the figure
  invites the comparison. The x-axis labels of the lower panel are
  blank except 'AIC minus robust'.
- **Figure 6.** See minor 23 and 24.
- **Equation 6.** It repeats Equation 3 at the analysis half-life.
  Writing $D_{bc,it}(t^a_{1/2}) = \phi(t_{sd,it}; t^a_{1/2})$ off drug
  saves a display.
- **Equation 7.** The second equality (argmin AIC = argmax
  log-likelihood) is explained in the next sentence. Keep one form.
  The rendered subscripts are cramped (PDF lines 270-275).
- **Main text against supplement.** Table 9 and Table S15 are the same
  layout for two analyses. The 22 to 24 percent difference is the
  message. One combined table with a ratio row would be shorter.
  Supplement text lines 86-87 (PDF) and Table S10 duplicate main-text
  lines 753-766. Table S2 duplicates the six null values quoted at
  lines 676-679.

## 7. Numeric spot checks

All checks ran `Rscript` with `source('shared-data.R')` in the paper
folder. 'Verified (raw)' means recomputed from per-trial fits in
`row_all`, independent of the paper's helper functions. 'Verified
(summary)' means read from a stored summary through the helpers.

| # | Line | Claim in text | Stored value | Status |
|---|---|---|---|---|
| 1 | 671 | on/off size 0.045 (0.004) | 0.0447 (0.0038) | raw |
| 2 | 672 | robust on/off size 0.054 | 0.0540 | raw |
| 3 | 673 | known-HL size 0.051 | 0.0510 | raw |
| 4 | 675 | selected-HL size 0.052 | 0.0524, n 2,999 | raw |
| 5 | 787-792 | power .482/.485/.548/.544 | same | raw |
| 6 | 889-895 | ref .658/.746, 8.8, 54/10 | same | raw |
| 7 | 1038-1043 | ref kappa 0.90, SD 1.48/1.34 | .900, 1.485/1.341 | raw |
| 8 | 617-621 | 57,000 fits, 6 failed | 57,000, 6 | raw |
| 9 | 1082 | Hybrid 1-wk gain 4.2 to 8.6 | 4.2/5.4/8.0/8.6 | raw |
| 10 | 1084 | OL+BDC 1-wk gain 4.6 to 10.0 | 4.6/5.4/6.4/10.0 | raw |
| 11 | 1393 | selected-HL bias -0.15, +0.31 | -0.147, +0.314 | raw |
| 12 | 1411 | on/off bias 0.40, max 1.16 | 0.397, 1.160 | raw |
| 13 | 758 | large-N selected-HL .042-.058 | .042, .058 | summary |
| 14 | 1462 | CO model SE, 2 of 4 above | .068, .065 > .064 | summary |
| 15 | 203 | relative loss 28 to 47 pct | .282 to .474 | summary |
| 16 | 1263-1265 | Hybrid N 97/173/388 | 96.8/172.1/387.2 | summary |
| 17 | 1171 | dropout gain 1.1 (SE 0.2) | .0105 (.0023) | summary |
| 18 | 1242 | row +.108/+.080/-.002 | same | summary |
| 19 | 1093-1097 | worst -3.0; 10 of 40; 31 | -.030; 10; 31 | summary |
| 20 | 125-126 | 1 of 34 nulls above band | 34, 1 | summary |
| 21 | 609-610 | two-MCSE bands | .0305-.0695 etc. | arithmetic |
| 22 | 510-511 | weight 0.06 and 0.71 | .0625, .707 | arithmetic |

Rows 1 to 12 are verified (raw). Rows 13 to 20 are verified (summary):
the stored summaries were not recomputed from per-trial data. Rows 21
and 22 are verified by hand arithmetic. Coverage (Table 8) was
inspected only; the degrees of freedom are recovered from stored $t$
and $p$ and I did not repeat that step. No claim failed. The family 2
bias values in M2 were verified (raw) as an additional check.

One method claim was checked in code. The pooled paired SE in families
1 to 3 is the trial-weighted mean of the setting SEs
(`37-ladder-tables-figures.R`, lines 544-551). The SD of a weighted sum
is at most the weighted sum of the SDs, so the label 'upper bound' is
correct (inspected).

## 8. Internal consistency and STYLE.md

**Consistency.**

- Estimation target: Methods against abstract, Discussion and
  Conclusions (M1).
- Bias range: base grid only, presented as general (M2).
- Coverage: abstract '0.940 to 0.951' (line 132-133) against Discussion
  '0.940 to 0.961' (line 1402-1404). Both are correct for their pools
  (base grid against all families), but the reader sees two ranges for
  the same claim.
- Gain: 'up to 8 points' (line 1445) against '+4.6 to +10.0' (line
  1436).
- Worst loss: 'Where it was behind, it lost at most 3.0 points' (lines
  131, 1592-1593) is computed over Hybrid settings only (`hy_min`). The
  abstract presents it without that scope. It also holds in the other
  designs I checked (CO base grid at least $-0.6$, Table S14 at least
  $-1.6$, inspected), so the number is safe, but the scope should be
  stated.
- Drug-response clock: text against Figure 2 and paper 01 (minor 1).
- Expectancy identifiability against the baseline row (minor 14).

**Claims stronger than the evidence.**

- Lines 700-701 (cause of non-nominal size; see Section 4).
- Line 1407: 'These shortfalls are modest.' STYLE.md section 1 forbids
  characterizing a number without the number. The numbers follow, but
  'modest' depends on M2.
- Line 1443-1445: 'The risk is therefore asymmetric' is fair for the
  power of the test. It does not extend to the estimate, whose
  relative bias reaches 12 to 15 percent when the true half-life lies
  above the candidate grid (M2).

**STYLE.md.**

- No em dashes, no 'coupling', 'ceiling', 'graded', 'anchored',
  'pre-specified' or 'pre-registered' in prose (inspected by grep).
  The study is called exploratory (lines 115, 238-239, 1478-1480).
- Semicolons: none join clauses in prose. They appear only in the
  keywords and citation lists (inspected by grep).
- US spelling throughout (inspected by grep for common British forms).
- Characterizing words without a number beside them: 'costs little'
  (line 143, 1341), 'small' (line 1315, 1326, 1440), 'modest' (line
  1407), 'little residual exposure' (line 951). Each needs the number
  in the same sentence.
- Sentence length: the abstract has no sentence over 30 words (longest
  about 29, lines 141-143, counted by hand). A scan of the rendered
  text (a Perl sentence splitter; mathematical symbols count as words,
  so counts are approximate) found about ten sentences over 30 words
  outside the abstract, among them lines 320-323, 585-588, 1092-1095,
  1437-1439, 1494-1497, 1580-1584 (Conclusion 5 opener, about 37
  words), 1597-1601, 1637-1641 and 1642-1645. Split each.
- Phrases close to STYLE.md's banned list: 'keeps the size' (lines
  1339, 1579) is near 'holds its size'. 'Costs' (lines 143, 1313,
  1341, 1610) is used figuratively for a loss of power. Prefer
  'loses N points of power'.
- Vocabulary: paper 02 follows paper 01's 2026-12-16 vocabulary
  ('process', 'natural course', 'repeatable share') in the text, as the
  STYLE.md note allows. Figure 2 does not (minor 22).

## 9. Prioritized recommendations

1. **Resolve the estimation target** (lines 514-520 against 141-143,
   1373-1375, 1390-1419, 1600-1609). Rewrite lines 516-520 to evaluate
   the selected-half-life coefficient as an estimator of
   $\theta_{\text{true}}$, with bias, empirical SE and coverage, or
   remove the estimate recommendation. Relabel the on/off bias at lines
   1410-1412 as attenuation of a different coefficient.
2. **Extend the bias range to family 2** (lines 1392-1395, 1414-1415,
   1601-1603). Report the selected-half-life bias over every
   exponential-decay alternative, including 12 to 15 percent at a true
   half-life of 4 weeks, and state that bias grows above the candidate
   grid.
3. **Anchor the half-life range** (after line 171 and in Section 4.2 at
   lines 1431-1447). Give the pharmacological range with a source and
   state which studied half-lives fall in it.
4. **Shorten each numbered Conclusion to one to three sentences**
   (lines 1536-1656). Move Conclusion 1 to the supplement, move the
   crossover, estimation and dropout material of Conclusion 5 into
   Section 4.2, and keep only numbers that appear in the Results.
5. **Justify the decaying profile in the Introduction** (lines
   194-211). Say why it was chosen and that the tutorial's proportional
   profile is not studied.
6. **Cite the size-adjusted comparison** (line 1455-1460, and 792-797).
   Bring the CO result of Table S3 into the main text.
7. **Give the 'where it gains' result its own subsection** (lines
   1075-1101) and move the large-$N$ size check (lines 753-766) to
   Section 3.6.
8. **Fix the drug-response clock** (line 346, Table S1). Say the clock
   restarts at re-exposure.
9. **Check the expectancy identifiability statement with the baseline
   row** (lines 1449-1453, 1594-1595), by fitting the model with
   expectancy terms to one crossover trial.
10. **Reduce duplication between tables and figures.** Drop the power
    rows of Table 5 or the lower panel of Figure 4. Drop the power and
    non-convergence columns of Table 6. Replace Table 7 by one sentence.
    Add a $c_{bm}$ column to Table 4.
11. **Fix the supplement references.** Line 1553 (Table S3 is wrong).
    Add the model-based on/off rates to Tables S10 and S14.
12. **Shorten the abstract to 250 words** (lines 106-147). Define
    OL+BDC and MCSE or remove them, drop 'both crossover designs',
    report coverage as mean and minimum.
13. **Rename the fixed 0.04 to 0.06 band** (lines 647, 680-682) and fix
    '4 of the four' (lines 680-682, 1385, 1587-1588), '-0.000'
    (Table 5), 'up to 8 points' (line 1445), the stale clause at line
    205, and the half-life qualifier at lines 320-323.
14. **Add the missing Methods items** (Section 2.7, lines 600-632): the
    root-mean-square $\kappa$, the exclusion of failed fits from
    denominators, the reason for 500 trials, and the software.
15. **Add a strengths paragraph and move Section 4.4 before the
    Limitations** (lines 1476-1534), with one sentence each relating the
    findings to Blackston et al. and Gärtner et al.
16. **Fix Figures 2 and 6** (legend vocabulary and shading; uneven
    axis and mixed $c_{bm}$; remove the early citation at line 631-632).
17. **Correct the Table 2 attribution** (lines 395-399, 404).
18. **Re-render the supplement** after the last `shared-data.R` edit.

## 10. Comparison with review 2026-12-17b

This section was written after Sections 1 to 9 were complete. It takes
the 18 prioritized recommendations of review 2026-12-17b (its Section
8) in order. Status was established by inspecting the current
`draft.Rmd`, the rendered PDFs and the figure PNGs. Line numbers are
those of the current `draft.Rmd`.

**Count: 6 resolved, 8 partly resolved, 4 open.**

1. *Fix the rendered defects.* **Partly resolved.** The '-Inf'
   sentence is now conditional (line 1007). Figures 3 and 4 show the
   descriptive names. 'About 1%' now collapses (PDF, Section 3.2). The
   stale clause on negative losses remains in reworded form (line 205).
2. *Align size claims with the evidence.* **Resolved.** 'Held its size'
   and 'correctly sized' are gone from the claims. The abstract gives
   0.043 to 0.052 by family and 1 of 34 settings above the band (lines
   125-126). Line 214 keeps 'seek a correctly sized test' as an aim,
   which is acceptable.
3. *One Monte Carlo SE for pooled contrasts.* **Resolved.** Script 37
   treats family 4 as independent and keeps the bound for families 1
   to 3 (lines 544-551 of the script). The captions of Table 5,
   Figure 4 and Table 7 say so (lines 655-657, 735-737, 1024-1026).
4. *Qualify the gain by power level.* **Resolved.** Lines 1437-1439
   give 7 to 8 points at $N = 70$ and about 1 point at $N = 35$. The
   Figure 6 caption states $c_{bm} = 0.25$ for those points.
5. *Name the correlation profile.* **Partly resolved.** The decaying
   profile is named (lines 197-199), and the proportional profile is
   noted (lines 1353-1356), but in the Discussion rather than the
   Limitations, and the choice is not justified (my M4).
6. *Justify and quantify the baseline row.* **Resolved.** Lines
   456-460 give the purpose. Section 3.5 reports the row's contribution
   with paired SEs and the paired visit-against-row contrasts (lines
   1241-1254), and the setup code at lines 68-102 is now used.
7. *Rest Conclusion 2 and the crossover case on large-$N$ evidence.*
   **Partly resolved.** Conclusion 2 and Section 4.2 now cite the
   large-$N$ rates (lines 1460-1463, 1546-1551). The citation of
   Table S3 at line 1553 points to the wrong table (my minor 12), and
   the model-based large-$N$ rates are not tabulated (my minor 13).
8. *Carry the $\rho = 0.9$ caveat into the conclusions.* **Resolved.**
   Abstract lines 133-135 and 145-146, Conclusion 5 lines 1597-1600.
   Section 2.7 scopes the 6 failures to families 1 to 4 (line 617).
9. *Restate the estimation caveat around the SE.* **Resolved** as
   asked: bias, $\kappa$, RMS $\kappa$ and coverage are at lines
   1390-1406. It has created the new inconsistency of my M1, and the
   bias range is base-grid only (my M2).
10. *Address shared streams in families 1 to 3.* **Partly resolved.**
    No rerun. The pooled SEs are labeled upper bounds and line 612-616
    says counts in a band are not independent. The Figure 3 caption
    does not say that its binomial bars understate the error for
    families 1 to 3.
11. *Reorder Results.* **Open.** The large-$N$ paragraph is still in
    Section 3.1 (lines 753-766). The gain-by-half-life result is still
    inside Section 3.3 (lines 1075-1101). Aims still follow Terms
    (lines 256-293).
12. *Complete Methods.* **Partly resolved.** Seeds are now stated per
    run (lines 550-552, 580-581, 583). Table 4 is not extended, R and
    package versions are not in the main text, the second
    implementation of the block-dropout study is not stated in the
    main text, and the exclusion of 0 from $\mathcal{T}$ (line 499) is
    not explained.
13. *One size criterion.* **Partly resolved.** Section 2.7 defines the
    two-MCSE band (lines 608-611), and the Figure 3 caption calls the
    shading 'a fixed tolerance ... not a test'. Line 680-682 still
    counts families 'in the 0.04 to 0.06 band', and the $\pm 0.01$
    margin appears in the text and Conclusion 5 as well as Table 7.
14. *Correct factual slips.* **Partly resolved.** Fixed: Table S15 in
    Conclusion 7 (line 1636), the large-$N$ scope in Conclusion 8
    (lines 1645-1647, now 'the on/off and robust analyses') and the
    analysis named at line 1199-1201. Open: the discontinuation count
    (line 317-318 still says 'the only design with more than one
    discontinuation per patient', while Hybrid paths B and D
    discontinue once, Figure 1), 'about half' (lines 320-323), the
    re-exposure rule against Figure 2 (line 346), the Table 2
    attribution (lines 395-399), the Figure 1 legend glyphs and the
    Figure 2 labels. The dropout framing (17b's L1498 to 1500, now
    lines 1505-1508) still says only that the severity-dependent form
    'depends on a variable that the analyses do not include'. I could
    not tell from 17b's text what wording it wanted, so I leave that
    sub-item undecided.
15. *Rewrite the dropout paragraph.* **Open.** Lines 1172-1185 still
    list ranges by $N$ and compare relative cost between $N = 35$ and
    70. No averaged fall with SE is given. Conclusion 5's 'Heavier
    missingness costs every analysis power' (lines 1611-1612) is not
    tied to numbers.
16. *Add Discussion elements.* **Open.** There is no strengths,
    design-implication or future-work paragraph. Section 4.4 is
    unchanged in length and place. Table 6 keeps the all-zero Non-conv
    column.
17. *Shorten the Abstract to about 300 words.* **Partly resolved.** It
    fell from about 590 to about 345 words. The random-intercept and
    baseline-visit details are gone. It is still above both 300 and
    the journal's 250.
18. *Show MCSE where promised.* **Open.** Tables 6 and 8 have no MCSE
    for $\kappa$ or coverage, and line 605-606 still promises one for
    every measure (my minor 31).

Points in this review that review 2026-12-17b did not raise, checked
by grep of its full text: the family 2 bias (M2), the missing clinical
half-life range (M3), the expectancy-identifiability statement with
the baseline row (minor 14), the scope of 'at most 3.0 points' and
'up to 8 points' (Section 8, minor 11), the unsupported claim that
leaving the interaction out keeps size (minor 33) and the possibly
stale supplement (minor 30). M1 is new in its present form, a direct
contradiction with the estimation recommendation added after 17b, but
17b had flagged the test-or-estimator ambiguity at Equation 4 and the
'different term' tension. M6 (Table S3) was raised by 17b first.

I read 17b's Sections 1, 6, 8 and 9 and the relevant parts of Section
4. I did not read its Sections 2, 3, 5 and 7 in full, so some items I
list as new may appear there in other words.

## 11. Scope of this review

Done: the full `draft.Rmd` and rendered `draft.pdf`; the rendered
supplement; all six main-text figure PNGs; STYLE.md; targeted greps of
paper 01; 22 numeric checks plus the family 2 bias and the pooled-SE
code in script 37.

Not done: NOTATION.md was not read and `tools/notation-lint.pl` was not
run. Coverage was not recomputed (the degrees-of-freedom recovery was
not repeated). No number in the supplement was spot-checked against
data. Paper 01 was searched by grep, not read. The expectancy
identifiability point (minor 14) was not tested by a fit. The
supplementary figure PNGs were seen only through the PDF text. The
references were not checked against their sources.
