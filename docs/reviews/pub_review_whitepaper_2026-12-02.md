# Referee review of paper 02: carryover sensitivity of the biomarker-by-treatment interaction test
*Review date: 2026-12-02 11:11 PST*

Scope: `analysis/report/02-carryover-sensitivity/report.Rmd` (rendered
from commit `5bb309af9`), with the supplement consulted for the claims
the main text delegates to it. Evidence labels used below: **verified**
(I ran code or recomputed), **inspected** (I read the source or the
rendered text), **inferred**, **unverified**. I did not rerun any of the
stored simulations. I did not read the four prior referee reports in the
paper's folder (`referee-report-2026-10-27.md` to `2026-11-15.md`), the
companion papers, or the supplement in full. Items those documents
already settled may therefore be re-raised here.

## 1. Summary of the work under review

**`report.Rmd` (paper 02).** An exploratory Monte Carlo study of how
drug carryover affects the test of a biomarker-by-treatment interaction
in aggregated N-of-1 trials. The data-generating process (DGP) is the
correlation encoding of Hendrickson et al., in which the biomarker
correlates with the drug-response component on drug and the correlation
decays off drug. Four analyses are compared in two parts. Part 1 seeks a
correctly sized test that ignores carryover: A1 (binary on-drug
indicator, `corCAR1` residuals, working-covariance standard error) and
A2 (A1 with CR2 cluster-robust inference). Part 2 puts carryover in the
model: A3 (exposure-weighted predictor at the true half-life, an
oracle) and A4 (half-life chosen by AIC on the model without the
interaction, CR2). A fifth analysis, A0, the analysis used with the
starting DGP, is relegated to the supplement. Scenarios cover the base
grid in three designs (crossover, OL+BDC, Hybrid), misspecified
half-life and decay shape, serial correlation, dropout, a patient slope
variance, and an independent-seed Hybrid run. The paper concludes that
A4 is a correctly sized test for a Hybrid trial with a predictive-only
biomarker, that its gain over A2 is modest except at long half-lives,
and that its interval is not valid. It also tabulates the total N for
80 percent power. Four reviewer-requested extensions (a fourth design,
graded misspecification, response-dependent dropout, a natural-history
factor) are running and appear only as a TBD paragraph (Section 4.3 of
the paper).

There is one report. Coherence with the companion papers (the DGP paper
01, the prognostic-biomarker paper 15, and the calibration study the
text cites) is assessed only where the text states a dependency.

## 2. Major issues

**M1. The headline recommendation (use A4) is weakly supported against
the simpler A2, and the paper's own numbers show it.**
Location: Abstract; Results 3.3.2, 3.7; Conclusions.
*Problem (inspected, arithmetic verified).* In the Hybrid design A4
exceeds A2 by 0.4 points on average over 40 alternative cells (abstract),
is below A2 in 13 of them, and the size-adjusted comparison gives
A4 minus A2 of +2.3 points with bootstrap SE 1.6 (Section 3.7). The
paired A4 minus A2 contrast in the base grid is +0.022 (SE 0.013), and
about zero in families 2 to 4 (new Figure 3, inspected). At the
reference cell A4 has power 0.553 against 0.519 for A2 and 0.588 for the
oracle (Table 5), a gain of 3.4 points at 500 replicates, MCSE 0.022
per arm. Against this, A4 requires a data-driven selection step, an
invalid Wald interval (M2), and a candidate grid that contains the true
half-life (M4).
*Why it matters.* A referee will ask why an analyst should adopt a
selection procedure whose benefit over a one-line CR2 fix is within noise
in most cells and whose standard error is too small. The 15 to 18
percent sample-size saving (Section 3.8) is the only place the benefit is
stated in practical units, and it applies only to a 1-week half-life in
two designs.
*Remediation.* State A2 as the default for a trial whose half-life is
unknown or short, and A4 as the option when a long half-life is
plausible, with the cells where each wins. Add the A4 minus A2 contrast
with its SE to the abstract. Re-title the recommendation as conditional
on a half-life of about 1 week or longer.

**M2. The recommended analysis has no valid interval and, by design,
does not estimate the quantity of interest.**
Location: Section 2.4.5 (last two sentences), 3.5, Abstract.
*Problem (inspected, verified arithmetic).* A4 is declared a test, not an
estimator of theta (Section 2.4.5). Its CR2 interval covers at 0.906 to
0.920 at the reference cell (Section 3.5). The selection adds about 27
percent to the sampling variance (empirical SD 1.85 against 1.64 for A3;
1.85^2 / 1.64^2 = 1.27, recomputed). The paper's own bootstrap repair
was checked at one cell only and costs about 200 refits per trial.
*Why it matters.* The stated purpose of the biomarker analysis in
aggregated N-of-1 work is to say how large the moderation is and for
whom. A test without an interpretable coefficient or interval answers a
narrower question than the Introduction motivates. The abstract's phrase
that the p-value 'is reliable' is supported under the null only (size
0.048 to 0.053). Calibration under the alternative is not (kappa 0.85 at
the reference cell).
*Remediation.* Either extend the bootstrap or a selection-aware interval
to the full scenario set, or state in the abstract and Discussion that
the recommended analysis supports testing only. Restrict 'reliable' to
the null.

**M3. The conclusions depend on a DGP that matches the analysis model by
construction, and the one test of that dependence reverses the sign.**
Location: Section 2.4.4 (correctly specified regressor), 4.1.
*Problem (inspected).* The paper states that the analysis model is close
to the conditional mean of the Gaussian DGP and that 'part of what the
comparisons show is that a correctly specified regressor outperforms a
misspecified one'. Under the mean-moderation encoding, run under
parameter set 2 only, exposure weighting changes power by -6.6 points
(Hybrid) and -5.0 (OL+BDC), against gains under the correlation
encoding. The sign of the A3 benefit therefore depends on an encoding
that the text calls 'a modeling assumption, not a validated description
of any trial'.
*Why it matters.* The central quantitative claims (power recovered,
sample-size saving) are properties of the encoding, not of carryover.
A reader cannot tell which parts transfer.
*Remediation.* Report the mean-moderation comparison under parameter set
1 in the Results, not only in the Discussion, and show the sign reversal
in a figure. Add a clinical argument or a data example for which
encoding is plausible, or restrict the title to 'under the correlation
encoding'.

**M4. The stress tests are thin where the recommendation is most at risk:
the half-life grid contains the truth and misspecification is sampled at
a few points.**
Location: Sections 2.4.5, 2.6, 3.4.1; Table 3.
*Problem (inspected).* A4 selects from {0.25, 0.5, 1, 2} weeks.
The factorial grid's true half-lives are 0, 0.5, 1, and family 2 adds
0.2, 2, 4, so most cells place the truth on or next to a candidate.
Misspecification is a few cells on Hybrid at N of 35 and 70, not a graded
curve. Family 5 (slope variance) fits only A3 and A4, so A1 and A2 are
not compared there. The graded-misspecification study that addresses
this is still running.
*Why it matters.* The A4 recommendation rests on 'no half-life needed'.
That claim is only as strong as the behavior when the grid is wrong.
*Remediation.* Complete the graded study (job 81) and report power and
size as functions of the mismatch. Include a grid-misplacement
experiment for A4 (true half-lives between candidates, and a grid
shifted by a factor of 2). Fit A1 and A2 in family 5.

**M5. Size claims rest on a mixture of 500-replicate cells and an
equivalence margin that is not justified and is not met in half the
families.**
Location: Sections 2.7, 3.7, Table 9.
*Problem (inspected).* The paper states the limitation correctly: a
500-replicate cell with true size 0.075 falls inside the two-MCSE band
about 31 percent of the time (recomputed: 0.312; 0.065 gives 0.65). The
equivalence margin of 0.01 is not tied to a regulatory or practical
criterion, and the A4-minus-A3 interval lies inside it in 3 of 6
families (just outside in families 1, 2 and 5, at 0.0102 to 0.0127). At
the Hybrid reference cell both A3 and A4 reject at 0.062 (MCSE 0.011).
*Why it matters.* The abstract says A4 'is a correctly sized test' and
that equivalence holds, without the family-by-family qualification.
*Remediation.* Justify the margin or drop the claim. Report the number
of families meeting it in the abstract. Rerun family 1 null cells at
2,000 or more replicates (they exist for four cells only).

**M6. Estimands differ across analyses, so the power comparison is a
comparison of tests of different coefficients.**
Location: Section 2.4 and Table 5.
*Problem (inspected).* Under carryover the coefficient of the binary
indicator in A1 and A2 differs from theta, A3 targets theta, and A4
targets theta only when the selected half-life equals the true one. Bias
is shown for A3 and A4 only. The paper acknowledges this but then ranks
the analyses on power as if they tested the same hypothesis.
*Why it matters.* Under the null all coincide. Under the alternative
they are different tests of 'a non-zero interaction' with different
effective effect sizes. That is legitimate, but it limits 'recovered
power' language and the sample-size comparison in Section 3.8.
*Remediation.* State the hypothesis tested by each analysis, and say
explicitly that power is power to reject the null of no moderation
under each analysis's own model.

**M7. A standard practitioner comparator is missing.**
Location: Section 2.5.
*Problem (inspected).* The paper lists unevaluated approaches (Bayesian
hierarchical, GEE, randomization tests, splines, state-space, two-stage
meta-analysis) but not the most common practical response to carryover:
discarding the first off-drug occasions (a washout exclusion) or adding
a carryover covariate. An earlier draft's carryover terms were dropped.
*Why it matters.* A reader deciding between A2 and A4 needs to know
whether simply excluding the early washout data achieves the same.
*Remediation.* Add a washout-exclusion analysis (exclude occasions with
Dbc above a threshold) as an A2 variant in at least the base grid.

**M8. Sample-size results are reported with false precision and a model
that fails its own goodness-of-fit check.**
Location: Abstract; Section 3.8; Table 10.
*Problem (inspected).* The abstract reports 154 and 613 patients, but
6 of 36 probit curves fail goodness of fit at 5 percent (about 3 times
the expected rate), changing the curve per c_bm moves N by a factor of
0.95 to 1.06, and the text says the values are accurate to about 6
percent. The simulation-based N also depends on the unvalidated c_bm
scale. The mapping from c_bm to a clinically readable interaction (theta
= -3.6 outcome points per biomarker SD at c_bm = 0.45) is given only in
a table note.
*Remediation.* Round to the precision the model supports, report the
interval in the abstract, and add a sentence mapping c_bm to an
interaction in outcome units.

**M9. The study is exploratory and its analysis sequence is post hoc,
and the paper does not control the resulting selection effects.**
Location: Introduction (last paragraph); Section 2.6.
*Problem (inspected).* The paper states the study is exploratory, the
sequence of analyses was not planned, a dropout convention was changed
after a first run, two code defects were corrected during the study, and
each run was first made under parameter set 2 and then repeated under
set 1. The recommendation is 'the end of a documented sequence of
choices'. The text is honest about this. It does not say how many
configurations were examined before the reported ones.
*Why it matters.* Referees at a methods journal will treat a
post hoc-selected comparison as hypothesis generating.
*Remediation.* Report the number of analyses and scenarios examined in
earlier drafts, and label the recommendation as hypothesis generating
with a confirmatory run on fresh seeds (the independent-seed family S
does some of this for A3 and A4 only).

## 3. Minor issues

**m1. Pending extensions.** The TBD paragraph in the Limitations lists
four extensions that are running (jobs 80, 81, 58, 59). The submitted
draft cannot be assessed on them (unverified: no results seen).

**m2. Reporting of kappa.** The calibration ratio uses the mean SE, which
the text says biases kappa downward; the RMS version raises family-level
kappa by 0.01 to 0.04 and can reorder A2, A3 and A4. Report the RMS
version as primary (Section 2.4.3).

**m3. Degrees of freedom.** Median Satterthwaite df is 12 at N = 35 and
24 at N = 70. Say whether CR2 intervals use these in the reported
coverage and whether the Kenward-Roger comparison, which the paper
declines to run, would change the A1 conclusion.

**m4. Unsupported interpretation.** The explanation for why the
biomarker-by-carryover terms underperformed (Section 2.5) is labeled
untested. Either test it or move it to a footnote.

**m5. Literature claim.** 'None of these studies tests a
biomarker-by-treatment interaction' (Introduction) is a universal
negative that I could not verify from the manuscript. Inferred risk:
related work on treatment-effect heterogeneity in series of N-of-1
trials and on carryover in two-stage N-of-1 analyses may bear on it.
Add a search statement.

**m6. Sign of a loss.** The Introduction reports a relative loss of -14
to 20 percent under the crossover design, a negative loss being a gain.
A gain of power with carryover needs one sentence of explanation or a
note that it is within Monte Carlo error.

**m7. Length and structure.** The main text is about 50 pages with 18
supplementary tables. Sections 2.6 and 3.4 read as a catalog of cells.
Move cell-level detail to the supplement and keep the family-level
summary.

**m8. Convention drift.** The first dropout run used a per-occasion
rate that produced heavy missingness. It is retained as a stress case
but its tables are not printed. Print it or drop it.

**m9. A0 results remain in the main text** (size-adjusted comparison,
sensitivity, first Conclusion). This is deliberate but conflicts with
the statement that A0 is described only in the supplement.

**m10. Software environment.** The rendered manuscript used host R 4.6,
not the container, and results differ across simulation hosts (stated).
Report the BLAS and R versions of each stored run.

## 4. What remains to be done

**(a) Required for correctness**

- Restrict 'p-value is reliable' and 'correctly sized' to what was
  shown (M2, M5).
- Rerun or confirm family 1 null cells at 2,000 or more replicates (M5).
- Collect results of jobs 80, 81, 58 and 59, check convergence and
  seeds, and verify them before adding to the paper (M1, M4).
- State each analysis's tested hypothesis (M6).

**(b) Required for acceptance**

- Add the washout-exclusion comparator (M7).
- Add the graded misspecification and grid-misplacement experiments
  (M4).
- Present the mean-moderation comparison under parameter set 1 and
  decide the scope of the title (M3).
- Provide a valid interval for A4 across scenarios, or restrict the
  claim to testing (M2).
- Reframe the recommendation as conditional (M1).
- Round and qualify the sample-size results (M8).
- Disclose the number of configurations examined (M9).

**(c) Desirable polish**

- Shorten the main text and move catalogs to the supplement (m7).
- RMS version of kappa as primary (m2).
- Resolve the A0 placement (m9).
- Print or drop the heavy-missingness stress case (m8).
- Report BLAS and R versions per stored run (m10).

## 5. Recommended framing

**Paper 02.** Plausible framings: (i) a new analysis method (A4, the
data-chosen half-life); (ii) a computational comparison of analyses
under a stated DGP; (iii) a methodological synthesis that turns the
size and carryover findings into guidance for planners.

*Recommendation: (ii), a comparison study with explicit guidance, in the
ADEMP form the paper already follows.* The reasons follow from what I
inspected. A4 is an AIC-selection wrapper around standard components
(an exposure-weighted regressor, CR2), its benefit over A2 is within
Monte Carlo error in most cells (M1), and it has no valid interval (M2).
It is therefore hard to sell as a method. The durable contributions are
the findings that (a) the working-covariance test is conservative while
the starting analysis is liberal, (b) CR2 corrects size under a
misspecified working covariance at N of 35 and 70, and (c) modeling
carryover gains power only where the DGP encodes persistent moderation
(M3). These are comparison results conditional on the DGP.

*Implications.* Title: 'Comparing analyses of the biomarker-by-treatment
interaction under drug carryover: a simulation study' (drop 'staged').
Abstract: lead with size, then power, state A4 minus A2 with SE, and
state the conditioning on the correlation encoding. Introduction: keep
the carryover and the estimand gap, shorten the history of the DGP.
Comparators: add washout exclusion (M7). Keep A0 in the supplement, as
the collaborators asked (docs/79 item 13).
Target journal: a statistics-in-medicine or Pharmaceutical Statistics
level venue for simulation studies (the repository's CSL already
targets Statistics in Medicine). A JASA or Biometrics submission would
need the confirmatory and theoretical elements this study does not
have.

*Emphasize:* Part 1 (size), the CR2 result, the paired contrasts, the
sample-size table with its caveats. *De-emphasize or move to the
supplement:* the cell-level scenario catalog, the A0 isolation chain,
the side analysis, the probit-curve details. *Move into the main text:*
the mean-moderation reversal (M3).

## 6. Assessment

**Major revision.** The study is carefully documented, reproducible from
stored output in design (inspected: all tables are computed from stored
summaries, and I regenerated the three figures from stored data with no
CSV changes), and unusually candid about its limits. What would draw a
referee's objection is the gap between the recommendation and the
evidence. The recommended analysis has a benefit over the simpler
alternative that is within Monte Carlo error in most cells, an invalid
interval, a candidate grid that contains the truth, and a conclusion
that depends on an encoding whose alternative reverses the sign.
Correct size claims, additional stress tests (already in progress),
a washout-exclusion comparator and a more conditional recommendation
would move this to minor revision. I did not rerun the stored
simulations, so correctness of the stored numbers is unverified beyond
the checks listed.

## 7. Disposition of issues (updated 2026-12-02 11:17 PST)

Rule applied: make a referee change when it does not conflict with a
collaborator comment in `docs/79` and can be made without a new
simulation. Evidence for the changes: the manuscript rendered with no
undefined references, and I read the rendered abstract. The prose
changes were not read by anyone else.

**Made (commit pending at the time of writing).**

- M1. Abstract Conclusions now say the gain of A4 over A2 is within
  Monte Carlo error in most cells, appears at half-lives of about one
  week or longer, and that A2 is the simpler choice when the half-life
  is short or unknown. Section 4.2 has a new paragraph stating the
  recommendation of A4 over A2 as conditional.
- M2. 'Its p-value is reliable' replaced by 'holds its size under the
  null'. The abstract states that the standard error is too small under
  the alternative and that A4 is for the test only (the Discussion
  already said this). The bootstrap repair is still checked at one cell
  only; no extension was made.
- M5 (text part). The abstract says the 0.01 margin was chosen after the
  results were seen and gives the count of families inside it (3 of 6,
  computed in `shared-data.R`). The Limitations section now has a
  'hypothesis-generating status' paragraph (also M9, text part).
- M6. Section 2.4 states that all analyses test the same null under the
  null and test their own coefficients under the alternative.
- M8 (text part). Abstract sample sizes rounded to the nearest 10 with
  the roughly 6 percent model error, and the interaction in outcome
  units (3.2 and 1.6 points per biomarker SD) added.
- Framing (Section 5). Title changed to 'Comparing analyses of a
  biomarker-by-treatment interaction under drug carryover in aggregated
  N-of-1 trials: a simulation study'.

**Not made because it conflicts with, or competes with, a collaborator
request.**

- M7 (washout-exclusion comparator) and M3 (mean-moderation comparison
  in the Results): both add complexity against `docs/79` item 13, and
  neither was requested. Decision for the authors.
- m7 (shorten the main text, catalog to the supplement): competes with
  the requested additions (items 9, 19, 20, 21, 24, 25).
- m9 (A0 remains in the main text) and the earlier 'A0 reference row'
  suggestion: contradict item 13. The suggestion was removed.
- M9 (count of configurations examined): the label was added, but the
  count was not, because the pending extensions change it.

**Not made because it needs a new run or unavailable information.**

- M4 (graded misspecification, grid misplacement, A1 and A2 in family
  5): the graded study is running (zeus job 81); the grid-misplacement
  and family 5 runs are not started.
- M5 (rerun family 1 null cells at 2,000 or more replicates).
- M8 (curve model) beyond rounding: no refit was done.
- m1, m2 (RMS kappa as primary), m3 (degrees of freedom statement), m5
  (literature search statement), m6 (negative loss note), m10 (BLAS and R
  versions per run): need recomputation or information I do not have.
- m4: the interpretation is already labeled as untested in the text.
- m8 (print or drop the heavy-missingness case): not decided.

**Tension noted.** The abstract's first sentence of the Conclusions still
calls A4 'a correctly sized test'. The new sentence on families inside
the margin qualifies it, but a stricter wording would say 'holds its
size in the families checked'. I left it, because the size evidence
(2,000 to 5,000 replicates, N up to 1,012) supports it where it was
checked.

## 8. Revision history

- 2026-12-02 11:11: first review of paper 02 `report.Rmd` (commit
  `5bb309af9`). Nine major and ten minor issues identified. No prior
  `pub_review_whitepaper_*` existed in `docs/`, so no issues are carried
  forward as resolved.
- 2026-12-02 11:17: applied the referee changes that do not conflict with
  collaborator comments (M1, M2, M5 text, M6, M8 text, title; M9 label);
  documented the rest in Section 7. No issue is resolved by simulation.
