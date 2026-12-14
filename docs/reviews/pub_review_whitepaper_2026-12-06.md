# Referee review of paper 01: choices in the data-generating process for crossover-type designs with carryover
*Review date: 2026-12-06 19:10 PST*

Scope: `analysis/report/01-dgp-mean-moderation-vs-mvn/report.Rmd` as
edited in the working tree on 2026-12-06 (HEAD is `28aa92d82`; the
edits of the day are uncommitted). I read the manuscript in full,
apart from the long cells of Tables 7 and 8 and the tail of section
3.7, which I read in part. I consulted `docs/88` (the 81 collaborator
comments on the November 18 draft and their responses), the figure
driver `analysis/scripts/quick-sim/carryover-closed-form/43-paper01-figures.R`,
the bibliography, and the gxn1 package (commit `3051bd0`).

Evidence labels: **verified** (I ran code or recomputed), **inspected**
(I read the source or the rendered text), **inferred**, **unverified**.
I did not rerun any stored Monte Carlo simulation. I did not read the
supplement PDFs S1 to S7, the five referee reports in the paper's
folder (`referee-report-2026-06-13.md` to `2026-11-05.md`), or the
companion papers. Items those documents settled may therefore be
raised again here.

The file `docs/pub_review_whitepaper_2026-12-02.md` reviewed paper 02,
not this paper. This review is therefore a first review of paper 01,
and no issue is carried forward as resolved.

## 1. Summary of the work under review

**`report.Rmd` (paper 01).** The paper treats the data-generating
process (DGP) of a simulation of a crossover-type or N-of-1 design with
anticipated carryover as a set of seven choices: how the response is
divided into components, where carryover enters, how visits are
correlated, how an effect modifier is encoded, what the software does
with an invalid covariance matrix, the design, and the estimand. It
builds on the process of Hendrickson et al., in which the response is a
baseline minus the sum of a drug-response, a placebo-response and a
time-varying component, each with a Gompertz mean and its own clock. A
builder with the seven choices as arguments is said to reproduce the
original code, a package, and a second generator to rounding error.
Two estimands are considered, the treatment effect and the
biomarker-by-treatment interaction, in three designs (single-cycle
crossover, two-cycle crossover, Hybrid), with paired-contrast
estimators whose mean, variance and power are given in closed form and
checked by Monte Carlo. The main findings are that holding the
biomarker-response correlation constant after first exposure (the
original rule) removes the interaction signal from the paired-contrast
estimator in the Hybrid design (power 0.050), that the treatment-effect
contrast in the Hybrid design is biased by 18% from the time-varying
and placebo components with no carryover and rejects a true null in 36%
of replicates, that sample sizes depend strongly on the correlation
structure, and that an invalid matrix is silently repaired by the
original code in 37% of the cells counted. The paper closes with an
18-item reporting checklist. It is an exploratory, uncalibrated study
at one parameter set, one interaction strength and N = 70.

**Supporting material.** Seven supplementary PDFs, a figure driver, and
closed-form and matrix drivers under `analysis/scripts/`. The text is
marked as an assembled working draft, not for circulation.

## 2. Major issues

**M1. The evidence base is narrower than the claim of generality.**
*Location:* abstract; sections 1, 4.1, 4.8, 5.5, 7.3 (items 1, 2).
*Problem.* The paper presents seven choices as determining what any
simulation of a crossover-type design can show. The results are for one
published parameter set, one interaction strength (0.25), one sample
size (70), three designs, no dropout, and, for the headline results,
one family of estimators. The largest single finding, power of 0.050 in
the Hybrid design, is the consequence of one rule in one code (the step
rule of the original DGP), seen through one estimator, in a design in
which every off-drug visit follows an exposure. *Why it matters.* A
referee will read the title and abstract as a general result and the
section 4 matrix as a case study. The limitations section concedes this
(item 2), but the abstract and the conclusions do not. *Remediation.*
Either narrow the claim to what is shown (a case study of the published
process with a checklist) or widen the evidence: at least one more
value of $c_{bm}$, a second parameter set that differs materially in
the response variances, and one design that is not a derivative of the
published ones. gxn1 can produce the closed-form cells cheaply. The
Monte Carlo checks of the larger cells are the expensive part.
*Status:* inspected; the limitation is stated by the authors.

**M2. The headline bias and size results belong to the estimator, not to
the process, and the recommended analysis was not run.**
*Location:* sections 3.7, 4.3, 4.7, 5.4, 7.3 (item 3).
*Problem.* All matrix results use a paired on-minus-off contrast. The
paper states that this is not the analysis it would recommend (section
4.7, 5.5). The 18% bias and the 36% null rejection in the Hybrid design
are properties of a contrast that ignores expectancy. Section 4.3
concedes that the recommended analysis includes an expectancy term that
'would remove part of the Hybrid bias, and we did not run it.' If an
expectancy-adjusted mixed model removes most of the bias and the size
inflation, the failure mode called 'design asymmetry' is a failure of a
naive estimator and not of the design, and the checklist item that
guards against it (item 8) is overstated. The mixed-model arm that was
run (300 replicates, random intercept, no expectancy term, 0.25 to 0.27
rejection under the null) is too small to settle the question.
*Why it matters.* This is the central scientific uncertainty of the
treatment-effect half of the paper. *Remediation.* Run the analysis
ladder (the paper 02 analyses A0 to A4, available as presets in gxn1)
on the three designs at the null and at the stated effect, at 2,000
replicates or more, and report size, bias and power beside the contrast.
State in the abstract which results hold under which analysis.
*Status:* inspected. The remedy is feasible with existing code
(inferred; I did not run it).

**M3. The definition of the interaction target is internally
inconsistent, and the 'bias' of the decaying rule is partly a mismatch
of estimand.**
*Location:* sections 3.4, 4.2, 6.2.
*Problem (units).* Section 3.4 defines the interaction as the on-drug
slope of the drug effect 'on the standardized biomarker' and gives its
value as $-c_{bm}\sigma_{BR}/\sigma_B\,\bar g_{\mathrm{on}} = -0.130$.
The value $0.25 \times 8 / 15.36 = 0.130$ is the slope per unit of the
raw biomarker. Per standard deviation of the biomarker the value would
be $-c_{bm}\sigma_{BR} = -2.0$. Section 6.2 repeats the error ('outcome
units per standard deviation of the biomarker'). Section 2.4, which
writes the mean shift as $\beta_{bm}\sigma_{BR}z_i$ with $z_i$
standardized, uses the other unit. *Status:* verified (arithmetic
recomputed; text inspected).
*Problem (estimand).* The target is the on-drug slope, but the
estimator is a contrast that averages on-drug and off-drug visits. The
paper itself says that under the decaying rule the correlation, and so
the interaction, fades off drug by design. The estimator then returns
less than the target because the process says the effect fades, and
the 9% to 45% 'bias' reflects the choice of target. Section 4.2
acknowledges this ('a property of the contrast and not of the process')
but Tables 1 and 3 and the abstract still label it bias. *Why it
matters.* A reader will take the decaying rule to be flawed at long
half-lives, which is not what the process implies. *Remediation.* Fix the
units throughout. Report two targets for the interaction (the on-drug
slope, and the slope of the weighted contrast the estimator targets) and
state which is used for which claim. Relabel the decaying-rule result as
a difference of estimand.
*Status:* inspected; the second point is partly inferred from the
paper's own statements.

**M4. The verification is largely circular, and reproducibility is
not established for several tables.**
*Location:* sections 4.1, 4.2 ('Independent check'), 4.6, 7.3 (item 9);
Tables 2, 5, 7, 9; abstract (Methods).
*Problem.* The closed forms were checked against Monte Carlo that draws
from the same builder, as section 4.1 states. The builder was matched to
the original code and the package in stated numbers of cells, but those
comparisons are not documented in the manuscript beyond counts (288,
120). The independent evidence about the published process is one
Hybrid cell at three half-lives. The text states that 'the stored runs
could not be reproduced draw for draw, even with the original script,'
with a `[verify]` and no cause. The count of repaired matrices (37% of
54) 'comes from an earlier analysis and we did not rerun it here.' The
banner on the draft says that numbers 'are from the closed forms and
Monte Carlo checks recorded in docs/81,' that is, from a working log
and not from a single driver per table. I could confirm one figure
driver (script 43, which depends on matrix files from script 50). I did
not locate drivers for Tables 2, 5 and 9 or for the parallel-group
checks.
*What I verified.* I recomputed with gxn1 (commit `3051bd0`) the
feasibility bounds for the Hybrid design (0.256 compound symmetry, 0.480
and 0.340 for separable correlation at serial correlation 0.7 and 0.9),
the closed-form interaction power at N = 70 (0.721, 0.050, 0.631 and
0.473 for the cells of Table 1), and the sample sizes of Table 4 (85, 87,
104, 151, 229, 233, 279, 404, 93, 237, 236). All agreed with the text.
This confirms the arithmetic of the tables against the current builder
and not the builder against the original process, and it is not
independent of the code that produced them.
*Why it matters.* A reader cannot regenerate Tables 2, 5, 7 and 9 from a
stated driver. *Remediation.* Add a code and data availability section
that names a driver for every table and figure. Resolve the `[verify]`
on the draw-for-draw mismatch (a different BLAS is the documented
cause elsewhere in the project, but I did not confirm that here).
Rerun the repair count under the builder. Document the negative-control
check mentioned in section 7.2, which the text asserts ('detected at
once') but does not show.
*Status:* verified for Tables 1 and 4 and the three bounds; unverified
for the rest.

**M5. Novelty and positioning are not secured.**
*Location:* sections 1, 1.1, 2.8, 7.2.
*Problem.* The novelty claim ('no other simulation framework combines
mechanism-specific processes, carryover on the drug process and a
predictive biomarker') rests on a search of two databases whose limits
are 'in the supplement' with a `[verify]`. The ten reviewed studies are
a convenience sample from the authors' library. The first finding is a
defect in one published code (the step rule), so the paper reads
partly as an audit of that code while it is framed as a general
treatment. The part that is plausibly new is the estimand-by-design
matrix, the closed forms for the paired contrasts, and the reporting
checklist. The classic literature on carryover in crossover trials is
thin in the paper: I found no citation of Freeman's 1989 demonstration
that the two-stage carryover test inflates type I error, and the
bibliography has no entry for Burton et al. (2006) on the design of
simulation studies. (The shared bibliography does contain Senn,
Zucker, Jones and Kenward, and Morris et al. entries. I did not check
which of those the paper cites; it cites 16 keys.)
*Remediation.* Position the paper against three bodies of work: the
statistics of carryover in crossover designs (Senn, Freeman, Jones and
Kenward), simulation-study design and reporting (Morris et al.,
Burton et al., and a recent review of reporting practice), and
aggregated N-of-1 analysis (Zucker, Schmid). State the gap in one
sentence and test the claim with a documented search protocol.
*Status:* inspected (bibliography keys); the literature gaps are
inferred from my knowledge and unverified here.

**M6. The reporting checklist is untested and carries the paper's
claim to practical value.**
*Location:* section 6, abstract (Conclusions).
*Problem.* The 18 items are said to follow from the failure modes. The
text states that they were not derived from a survey of reports and not
tried with authors or reviewers. Several items restate general ADEMP
practice (items 2, 10, 13). Section 7.2 offers advice for planners
and simulator authors on the strength of the same single case.
*Why it matters.* A checklist is a contribution only if it is shown to
discriminate. *Remediation.* Apply the checklist to the ten reviewed
studies and report how many items each satisfies. That scoring is
inexpensive, turns the review in section 1.1 into evidence, and would
show which items matter in practice. Separate items that are specific to
carryover (4, 6, 7, 8, 11, 14, 15) from general ones that ADEMP already
covers, and cut the latter to a citation.
*Status:* inspected.

**M7. Conclusions depend on a parameter range that the collaborator
rejects.**
*Location:* sections 5.1, 5.3, 5.5, 7.1; docs/88 items 21 and 22.
*Problem.* Section 5.3 concludes that 'the plausible pharmacological
range of 0.1 to 0.2 week therefore costs almost nothing.' That range
was chosen in the earlier publication so that power did not collapse,
and the collaborator notes that the look-back window of a symptom
assessment makes the effective carryover longer (docs/88, item 21;
this is the collaborator's account and not independently verified). If
the plausible half-life is 0.5 to 2 weeks, the sample size changes from
87 to 104 to 285 under compound symmetry and 233 to 279 to 760 under
separable correlation (verified for 0.2 and 0.5 and 1; the 2-week
values are from Table 4 and not recomputed). The statement that the
interaction is 'nearly harmless' at pharmacological half-lives is then
a statement about an assumption. Likewise, $c_{bm} = 0.25$ lies just
below the compound-symmetry ceiling of 0.256, and corresponds to a
correlation of about 0.12 with the observed response (verified, gxn1
`observed_correlation()`), so the planning numbers describe a weak
biomarker. *Remediation.* Present the half-life as a grid, drop the
label 'plausible' for 0.1 to 0.2 week, and give the observed-response
correlation beside $c_{bm}$ in every table (the added paragraph in
section 2.4 is a start).
*Status:* verified for the figures cited; the pharmacological argument
is the collaborator's.

**M8. Some comparisons are made at unmatched strength.**
*Location:* sections 3.6, 5.3, 7.3 (item 6).
*Problem.* The covariance form and the mean-shift form are compared at
the same $c_{bm}$, and Table 4 places 93 (mean shift) beside 85
(decaying) at zero carryover. The two forms have the same on-drug
slope but a different residual variance (the covariance form reduces the
conditional variance of the response), so the same $c_{bm}$ does not
mean the same effect size on the scale a trial would use. Section 7.3
says the comparison at matched strength was not rerun and makes no claim
about preference, yet Table 4 invites one. *Remediation.* Report both at
a matched observed-response correlation or a matched standardized
slope, or remove the side-by-side comparison. gxn1's
`observed_correlation()` makes the matching deterministic. On drug the
two forms give 0.125 and 0.124 at 0.25 (verified), so the difference
in power at zero carryover comes from the residual variance and not the
slope.
*Status:* verified (the correlations); the interpretation is inferred.

**M9. The draft is not in a submittable state.**
*Location:* whole manuscript; docs/88; docs/89.
*Problem.* The manuscript carries a banner 'not for circulation,' 11
`[verify]` marks, a numbered list of ten limitations, unresolved
collaborator comments (docs/88: 22 items agreed, 6 partly addressed, 3
needing a decision), and terms that are used before they are defined.
The labels A0 and A4 first appear in the caption of Figure 3 and in
Table 8 and are never defined in the text (verified by search). The
tables are numbered 7, 8, 9 and then 1 to 6 in order of appearance. The
collaborator found the text hard to follow without repeated lookup of
labels (comment 75) and without orienting sentences (comment 1). *Why it
matters.* Readability decides whether the substance is seen.
*Remediation.* Follow docs/89 (workstreams W1 to W8), resolve the
`[verify]` items one by one, and renumber the tables.
*Status:* inspected; the counts are verified by search.

**M10. Some mathematical statements need support or qualification.**
*Location:* sections 3.7, 4.2.
*Problem.* (a) 'The half-life does not enter the variance' holds for the
covariance encoding with matrices that are not repaired. Under the
mean-shift encoding with a decaying mean rule the draw adds the term
$\beta^2\sigma_B^2$ to the variance of $D$, and that term depends on the
half-life through the rule. The paper states the claim without this
condition (inferred from the draw rule in gxn1; not tested).
(b) Monotonicity of power in the half-life is proved per path and
'not proved' for the pooled statistic; the text then says the stored
closed-form power was non-increasing in six combinations, which is a
check and not a proof. That is acceptable if said once and not used as
an argument. (c) The pooled-path power is an approximation that ignores
unequal residual variance between paths; the paper states this and
reports that the between-path term is under 0.7% in the Hybrid design,
but gives no bound for the other designs. (d) The parallel-group
interaction variance uses $E[1/S_{xx}] = 1/\{(n-3)\sigma_B^2\}$, which
is the exact inverse chi-square mean for $n - 1$ degrees of freedom and
requires $n > 3$; the paper does not state the condition. (e) The
equation for the mixed model that the A analyses fit is not stated in
the paper, so the 'recommended analysis' cannot be written down from the
text. *Remediation.* Add the conditions, state the analysis model in one
display, and move the unproven pooled monotonicity to a remark.
*Status:* inspected; (a) inferred.

## 3. Minor issues

1. **Table numbering** runs 7, 8, 9, 1 to 6. Renumber in order of
   appearance (section 2.8 onward).
2. **Undefined analysis labels.** A0 and A4 (caption of Figure 3, Table
   8) need a one-sentence definition or a pointer to paper 02.
3. **The unit slip in the new section 2.4 paragraph.** It gives the
   observed-response correlation by visit but not the standard
   deviations it divides by. A short table of $\sigma_{BR}$, the
   standard deviation of the summed response and the ratio, per design,
   would let the reader check it. The simulation check was run for the
   Hybrid design only.
4. **Percent bias with a near-zero target.** Where the target is near
   zero the relative bias is unstable. Report absolute bias too.
5. **'Equals the test size' versus 'falls to near the test size'.**
   The qualification in section 4.2 is correct, but the abstract still
   says power 'fell to 0.050'. Say 'to 0.05, the test size, for the
   contrast that excludes the baseline.'
6. **Monte Carlo sizes.** The mixed-model arms use 300 replicates, the
   power Monte Carlo 5,000, the parallel-group check 20,000. State the
   standard error beside each reported rejection rate, as the paper's
   own checklist item 13 asks.
7. **'In our experience the repair is problematic [verify]'**
   (section 2.5). Either document the experience (section 4.6 counts
   do) or delete the clause.
8. **Section 7.3 is a numbered list of ten.** Rewrite as grouped
   paragraphs (comment 76).
9. **Terminology.** 'DGP choice' is defined in the introduction but
   the later sections still use 'choice' alone; the time-varying
   component rename is applied in the text but the package, the figures
   and some table cells still use 'natural history' or `tv`.
10. **Section 5.3, 'the single-cycle design needed 4% more than the
    Hybrid under compound symmetry and 64% more under separable.'**
    Recomputed from the quoted sizes (108/104 and 458/279): 3.8% and
    64%. Consistent. Give the sizes, not only the ratios.
11. **Table 1, 'Constant after first exposure, 0.20 to 0.18 / 50%.'**
    Reverse the order to match the half-life order and give the
    half-life at each end.
12. **Supplements S1 to S7** are barely cited in the main text. Cite
    each where its content is used. S5 and S6 are now named in
    sections 2.1, 2.5 and 3.7.
13. **'Hybrid' is used in the abstract before it is defined.** Define it
    in one phrase at first use.
14. **Figure 3 caption** is long and contains a caution ('not a
    controlled comparison') that belongs in the text.
15. **Parallel-group material** (section 3.7 and Table 9) is a
    different design from the rest and is checked at one parameter
    setting. Consider moving it to a supplement or labeling it
    preliminary.

## 4. What remains to be done

**(a) Required for correctness**

1. Fix the units of the interaction target in sections 3.4, 4.2 and 6.2
   (M3).
2. Define the estimand against which the decaying-rule 'bias' is
   scored, and relabel it (M3).
3. Run the recommended analysis (expectancy term, CR2) on the three
   designs at the null and at the stated effect, at 2,000 replicates or
   more, and restate the design-asymmetry finding accordingly (M2).
4. Resolve every `[verify]` mark, in particular the draw-for-draw
   mismatch, the repair count, and the E9(R1) mapping (M4, M9).
5. Add the conditions to the variance and monotonicity statements
   (M10a, b, d).

**(b) Required for acceptance**

6. Widen or narrow the claim of generality: add a second value of
   $c_{bm}$ and a second parameter set, or retitle as a case study
   (M1).
7. Add a code and data availability section naming a driver for each
   table and figure, and supply drivers for Tables 2, 5 and 9 (M4).
8. Position the paper against the carryover, simulation-design and
   aggregated N-of-1 literatures, with a documented search (M5).
9. Apply the checklist to the ten reviewed studies (M6).
10. Present half-lives as a grid with the observed-response correlation
    beside $c_{bm}$ (M7).
11. Match the two encodings by observed-response correlation or remove
    the side-by-side comparison (M8).
12. Carry out the revision plan of docs/89, including the new settings
    section, the take-home opening of the discussion and the paragraph
    form of the limitations (M9).
13. Answer or close the three open collaborator questions in docs/88
    (the comparator of comment 49 awaits the reviewer).

**(c) Desirable polish**

14. Renumber tables; define A0 to A4; define 'Hybrid' at first use
    (minor 1, 2, 13).
15. Add absolute bias beside relative bias; add Monte Carlo standard
    errors to each rate (minor 4, 6).
16. Extend the figure legends so that figures can be read in sequence
    (comment 58).
17. Move the parallel-group results and the longer derivations to the
    supplement (minor 15).
18. Restore the mixed-model equation and, if wanted, the random-
    coefficient alternative in a supplement (M10e).

## 5. Recommended framing

**Paper 01.**

(a) *Plausible framings.* (i) A methodological synthesis: an
estimand-first framework and reporting checklist for simulation studies
of crossover-type designs with carryover, using the published process as
the worked case. (ii) A cautionary audit of the published process
(Hendrickson et al.), showing what its step rule and silent repair do.
(iii) A software and tools paper for the builder (gxn1) with the
failure modes as demonstrations.

(b) *Recommendation: (i), with (ii) as its evidence.* What the surveyed
literature does not appear to contain, on the evidence of the ten
studies reviewed and the unverified search, is a statement that the
estimand decides which DGP choices matter, together with closed forms
that show it and a checklist that records it. Practitioners already use
ADEMP for reporting, so a checklist that only repeats ADEMP adds little.
A checklist whose items are tied to quantified failure modes and scored
against published studies adds something. Framing (ii) alone is
narrower and would read as a comment on one code. Framing (iii) is
better placed in a software journal and would turn the closed forms
into a footnote.

(c) *Implications.* *Title:* keep the general title, and avoid
'recommended' and 'optimal.' *Abstract:* lead with the estimand-first
claim, state the analysis under which each result holds (M2), and state
the single parameter set. *Introduction:* open with the biomarker
motivation only if the biomarker stays the leading application (see
docs/89, decision on the framing). Otherwise open with carryover in
crossover designs. *Comparators:* the other published processes in
Table 7, scored by the checklist (M6). *Target journal:* a general
biostatistics journal that takes methodological work with software
(Statistics in Medicine, Pharmaceutical Statistics, or Trials as a
methodology article). The length and supplement policy of the target
were not checked in this review; docs from 2026-12-04 record a
Statistics in Medicine length check that I did not read.

(d) *Emphasize:* sections 3 and 4.2 to 4.3 (estimand dependence), the
checklist with its scoring of existing studies, and the feasibility
bound. *De-emphasize or move to the supplement:* the parallel-group
closed forms, the carryover-form comparison table (7), the longer
derivations, and the worked illustration beyond the Hybrid case.
*Reframe:* the section on the original code as evidence of why details
matter, as the collaborator advised (docs/88, item 28).

## 6. Assessment

A referee for a statistical journal would render **major revision**.
The question is useful, the estimand-first structure is sound, and the
closed forms are a real strength: the arithmetic of the headline tables
reproduced exactly in my recomputation (verified for Tables 1 and 4 and
the three feasibility bounds). The reasons for the verdict are that the
evidence is one parameter set and one estimator family, that the
headline treatment-effect findings depend on an analysis the authors say
they would not use and did not run, that the interaction target is
defined inconsistently in its units and scored against an estimator that
targets something else, that most tables cannot be traced to a driver,
and that the manuscript is not yet in a form that a reader can follow
without flipping back to definitions. None of these is fatal. The first
three can be addressed with existing code (the analysis ladder and the
closed forms in gxn1). The fourth is bookkeeping. The checklist, scored
against the ten reviewed studies, could become the paper's strongest
contribution.

## 7. Revision history

- 2026-12-06 19:10: first review of paper 01 `report.Rmd` (working tree
  at HEAD `28aa92d82` plus uncommitted edits of the day). Ten major and
  fifteen minor issues identified. I recomputed the feasibility bounds,
  the interaction power at N = 70 and the sample sizes of Tables 1 and 4,
  and the observed-response correlation, and all agreed with the text.
  No issue is carried forward as resolved, because no prior review of
  paper 01 exists in `docs/`.
- Prior file in this directory (not a prior review of paper 01):
  `pub_review_whitepaper_2026-12-02.md` reviewed paper 02. Its history
  reads: 2026-12-02 11:11 first review of paper 02 (nine major and ten
  minor issues); 2026-12-02 11:17 referee changes applied that did not
  conflict with collaborator comments.
