---
linestretch: 1.2
geometry: 'left=0.5in,right=2in,top=1in,bottom=1in'
---

# Paper 02: finishing the text and ordering what it teaches
*2026-12-16 10:29 PST*

pmsimstats team

## 1 Purpose and scope

This document reviews the paper 02 manuscript (`draft.Rmd`, 3,410 lines)
and its supplement (`supplement.Rmd`, 321 lines) as they stood on
2026-12-16 at 10:16, with the rendered `draft.pdf` and `supplement.pdf`
of that time. It answers two questions. The first is whether the text
reads as a finished scientific report. The second is what the paper
teaches and in what order. It changes no manuscript, supplement,
bibliography or code file. It complements
`plan-01-carry-paper01-improvements.md`, which covers the alignment with
paper 01 and the rerun in gxn1. Items already listed there are cross
referenced and not repeated.

Line numbers are those of `draft.Rmd` unless prefixed by S, which marks
`supplement.Rmd`. Section, table and figure numbers are those of the
rendered PDF. The rendered main text runs 55 pages. The body from the
Introduction to the Conclusions occupies pages 6 to 53.

## 2 Summary

The text does not yet read as a finished report. It contains no
bracketed placeholders such as '[verify]' or 'TODO'. It does contain
three 'To be completed by the authors' entries, more than 20 sentences
about how the draft was produced, script names and commit hashes in captions,
and five different names for sets of simulation runs. More seriously,
it contains at least 12 places where the text, a table, a caption or a
figure disagree. One figure, Figure 7, renders with empty panels. Five
results are cited that the paper does not show (F2, F3 and F8).

The paper teaches its concepts in roughly the right order within
Methods. Results is ordered by the provenance of the runs rather than by
the question each answers. The central quantity, the power that
carryover removes, is reported only in the third Results subsection and
in the Introduction. The recommendation is split between A4b and A2b,
and the abstract states both.

## 3 Part 1: finishing problems

### 3.1 Items that need a decision, a recomputation or a rerun

Each item states the problem, the evidence and the action. Items marked
'figure' need a figure regenerated from stored data. Items marked
'compute' need a new summary from stored per-replicate output. Items
marked 'rerun' need new simulation.

**F1. Figure 7 is empty (figure).** The graded-misspecification figure
(L2092 to L2094, PDF page 36) shows axes and grid lines but no points or
lines. The cause, found by reading the script, is a label mismatch.
`summary-cells.csv` stores the analyses as `A1` to `A4`. The manuscript
relabels them on input through the `read.csv` override in
`shared-data.R` (line 234). The figure script
`82-extensions-figure.R` reads the file with `utils::read.csv` and
keys its manual color, shape and line scales to `A1b` to `A4b`. Every
value then maps to no level, and nothing is drawn. Fix: relabel in the
script, regenerate and inspect the image.

**F2. The side analysis has no result (decision).** Section 2.5.6
(L965 to L975) says the variant that selects the half-life with the
interaction in the model 'rejected the null more often than A4b in
every scenario family (supplement)'. The supplement (S139 to S141) says
'We did not refit the variant that selects with the interaction in the
model.' The Discussion (L2936 to L2937) says the same. The claim in 2.5.6
therefore rests on fits without the baseline row that the paper no
longer reports. Action: either refit the variant with the row and add a
supplement table, or delete 2.5.6 and state in the Methods of A4b why
the selection model excludes the interaction.

**F3. The selection-aware interval (decision).** Section 3.7 (L2550 to
L2554) reports a selection-aware bootstrap 'with the row, run in
separate unpublished work of the authors' with coverage of 0.906 and
0.948. Section 4.2 (L2995 to L2996) and the Limitations (L3082 to L3083)
say 'We did not examine a selection-aware interval with the row.' The
two statements contradict each other. The bootstrap result also has no
replicate count and no method. Action: either add the bootstrap to the
supplement with its method and replicate count and revise 4.2 and the
Limitations, or delete L2550 to L2554.

**F4. A3b at the true half-life is not the best case (compute).** The
Results (L1656 to L1659) state that A3b 'is the best case' and conclude
that 'most of the loss is information that the off-drug visits no
longer carry. A better analysis cannot recover it.' The graded study
(Section 3.5.2, L2105 to L2109) shows A3b fitted at half-lives above the
true value exceeding A2b by up to +0.154 in Hybrid and +0.233 in
OL+BDC. At the true half-life the excess is +0.084 (0.015) and +0.159
(0.018). The text says 'We did not examine the cause.' The claim that
the analysis cannot recover the loss is therefore not supported by the
paper's own data. The same claim recurs in the abstract (L180 to L182),
the Discussion (L2914 to L2916) and Conclusion 3. Action: examine the
graded output, for example the size of A3b at those half-lives and the
bias of its estimate. Then either explain the excess or weaken the
claim to what the base grid shows.

**F5. Equal-size comparison of A4b and A0b under the crossover design
(recheck).** The Discussion (L2891 to L2892) says 'A4b is ahead of A0b
under Hybrid and OL+BDC but not under CO (Table S8).' Table S8 shows
A4b minus A0b under CO at $N = 70$ of +0.106 (0.032) and +0.114
(0.025). Section 3.8 (L2744 to L2748) reports this range correctly.
Action: rewrite L2891 to L2892 and the end of L2753 to L2755 to say that
the CO difference depends on $N$.

**F6. Dropout result in Conclusion 5 (recheck).** Conclusion 5 (L3224 to
L3229) says that under dropout A4b keeps 'in all but one setting, its
power advantage over the binary indicator'. Section 3.4.2 (rendered line
943 to 944) reports A4b more powerful than A1b in 6 of 12 settings, with
differences from $-0.050$ to $+0.032$. The Discussion (L2939 to L2941)
also says dropout changed neither the size nor the ordering of the CR2
analyses. A4b is below the band in 3 of 12 null settings (0.026 at the
lowest). Action: rewrite Conclusion 5 and L2939 to L2941 from the
numbers of 3.4.2, and name which binary-indicator analysis is meant.

**F7. Stress settings reported from the single-setting scenario runs
(recheck and rewrite).** Section 2.7 (L1014 to L1026) says the paper
reports nine settings of 'the scenario study (family 2)', 'all on
Hybrid at $N = 70$', and then lists OL+BDC settings under b). Tables S3
and S4 are captioned 'four null scenarios' and 'five alternative
scenarios' but each has two rows. The source chunk `scen-setup` in
`shared-data.R` defines only the two half-life and two shape settings,
which are the only ones with a baseline-row fit. The label 'family 2'
also conflicts with Table 5, where family 2 is the misspecified
half-life and decay-shape grid. Action: describe the four settings that
are reported, fix the two captions, and drop the family label.

**F8. Results cited but not shown (decision).** Three results appear
without a table, a figure or a replicate count in this paper.

- L2942 to L2944: 'A patient-specific linear trend of 0.3 outcome units
  per week ... left size and power unchanged.' No Results section
  reports it.
- L2428 to L2430: 'In a supportive run with 300 trials per setting, the
  power of A4b fell by 5 to 10 points when 80 to 90 percent of that
  variance was persistent.'
- L2424 to L2426: the effect of freeing the baseline biomarker
  coefficient, cited to 'a technical note of the project'.

Action: either add each to the supplement with its settings and
replicate count, or delete it. The second bears directly on the
repeatable-share paragraph of Section 2.4 and should be kept if it can
be documented.

**F9. Replicate counts of runs that are no longer reported (rewrite).**
L415 to L418 state that 'The Hybrid run uses 1,000 to 5,000 repetitions
with independent seeds. The supplementary size diagnostic uses 2,000.'
Neither run appears in the baseline-row results. `shared-data.R`
(lines 421 to 434) confirms that the independent-seed family has no
baseline-row fits. L1750 to L1752 adds 'We did not raise the number of
replicates in families 1 to 4.' Action: delete L415 to L418 and the
two-MCSE band values for 1,000 and 2,000 replicates in Table 2 unless
they are used.

**F10. The cross-engine comparison and the unexplained null-rate
difference (decision, rerun).** Section 3.4.2 (L1858 to L1877) names
the `gxn1` package, reports a gxn1 rerun of the dropout settings, and
states a null-rate difference of 0.009 (0.003) without the row and
0.010 (0.003) with it, followed by 'We have no explanation.' Table 9
(L2224) and L2184 report that the block-dependent dropout variants were
'run in gxn1'. This is plan-01 item 4.2.1 and decision f. Until it is
resolved, the paper reports results from two engines whose null rates
differ by two to three standard errors. Action: resolve the difference.
Then describe the dropout runs by mechanism only, and move any
engine comparison to the supplement or the software section.

**F11. Block-dependent dropout has no paired standard errors
(compute).** L2203 to L2205 and the Table 9 caption say the differences
'are between rates from the same trials, but we did not compute paired
standard errors.' If per-replicate output exists, compute them. If it
does not, the comparison stays descriptive and the text should say so
once.

**F12. Dropout limitation is stale (recheck).** The Limitations (L3086
to L3089) say the severity-dependent mechanism is missing at random
given the analyzed data 'only to the extent that early outcomes proxy
for it', because baseline severity is not an analysis variable. Every
analysis now includes a baseline row whose outcome equals the
participant's latent baseline level (Table 2, 'Latent-level row'). The
mechanism therefore appears to depend on a quantity in the analyzed
data. This is inferred from the definitions, not checked in code.
Action: confirm in the simulation code and rewrite the sentence.

**F13. 'Corrections to the simulation code' (decision).** Section 2.9
(L1152 to L1195), the Introduction (L353 to L358), L901 to L902, L2917
to L2919 and L3105 to L3106 narrate two code defects, their dates, a
script name and the withdrawal of an earlier finding. A finished report
need not narrate defects corrected before any result was reported.
Every reported number comes from the corrected code (L1194). Action
recommended in decision B.

**F14. Two engines and paper 01 alignment.** The process, the value of
$c_{bm}$ and the engine are plan-01 decisions a, b and f. They are not
repeated here. Every number in Part 2 below depends on them.

### 3.2 Numbers that disagree, to be fixed by rewording

These need no computation. Each is a disagreement between two places
that already hold the correct number.

- **Abstract, five families.** L132: 'across five scenario families'.
  Table 5 and every figure have four. Fix: 'four'.
- **Extension studies, five or four.** L1969: 'Five studies'. L3044:
  'The four studies of Section 3.5'. The section has five subsections.
  Fix: 'five' at L3044.
- **Figure 2 and A0b.** The caption (L1235 to L1236) says A0b 'is
  omitted'. The image plots A0b as a gray square in every panel. Fix:
  drop the clause, or drop A0b from the figure.
- **Figure 8 and coverage.** The caption (L1265 to L1267) says
  'Coverage was not recomputed with the baseline row'. Section 3.7
  (L2442 to L2443) and Table 13 report coverage with the row. Fix:
  delete the caption sentence.
- **A0b against A1b at equal size.** L1389 to L1391 says 'within 0.07
  of each other in all 12 settings'. The supplement (S113 to S115) says
  'within five points ... in 6 of the 12 settings and within 7.4 points
  in all'. The Discussion (L2890) says 'within a few points'. Fix: give
  7.4 points in all three places, in points.
- **Negative loss.** L270 to L271: 'A negative loss is a gain'. The
  losses quoted in the same sentence are positive under every design
  (28 to 47 percent and 3 to 6 percent). Fix: delete the sentence.
- **Terms table, baseline row.** L501: 'The parts of the study listed in
  Section 2.5 were fitted without it.' Section 2.5 lists none. Fix:
  delete, or list the parts fitted without the row.
- **A4b against A2b, four summaries.** The abstract (L145 to L150)
  gives a mean of 1.1 points over 40 Hybrid settings, with 17 below
  zero. Section 3.3.2 (L1744 to L1756) gives 3.1 points under Hybrid in
  the base grid and says 'modeling carryover gains a few points'.
  Section 4.2 (L3009 to L3010) says 'a mean within Monte Carlo error'.
  Table 7 gives 8 points at $t_{1/2} = 1$ week. The numbers agree with
  their sources, but the reader cannot tell which summary is the
  finding. Fix: report the gain by half-life in one table and summarize
  it once in each section.
- **Two meanings of MAR.** L1050 to L1051 call severity-rank dropout
  'MAR'. L1860 calls dropout on the previous outcome 'MAR'. Fix: name
  each mechanism by what it depends on and use 'missing at random'
  only as a property.
- **The A1b band count.** L2703 to L2704: 'A1b lies in the band in 1 of
  4.' Fix: '1 of the 4 families'.
- **Supplement 'cells'.** S106 renders as 'below nominal at 4 of the six
  cells'. Fix: 'settings'.

### 3.3 Pure wording: history, editorial and planning language

- L35 to L73 (HTML comment, not rendered): build notes with job numbers.
  Harmless in the PDF. Move to the README before the source is shared.
- L138: 'the analysis of the starting process (A0b)'. L142: 'the
  starting analysis (A0b)'. Fix per decision C, for example 'a
  random-intercept analysis without residual correlation (A0b)'.
- L156: 'In a separate study, also fitted with the baseline row'. Fix:
  'In a sample-size study'.
- L274: 'the starting DGP also uses it'. L296 and L581: 'the starting
  DGP'. L497 defines 'Starting DGP' as 'the starting point of the
  companion study'. Fix per decision C.
- L275 to L277: 'Earlier work under this encoding fixed the decay shape
  at exponential and evaluated only one analysis specification'. Fix:
  state what this paper adds, without characterizing the earlier work.
- L606 to L610: 'the starting values of Hendrickson et al. at commit
  58b32a9' and 'differs from the starting DGP in four respects'. Fix:
  'Table 3 gives the parameter values, taken from Hendrickson et al.'
  Then state the four features as properties of this process.
- L641: caption '(`published`)'. Fix: delete.
- L860 to L861: 'We keep the mean because every stored simulation output
  uses it.' Fix: 'We report the ratio of the mean standard error.'
- L901 to L902: 'This pre-exposure rule was absent in earlier drafts'.
  Fix: delete.
- L933 to L935: 'The grid $\mathcal{T}$ is the default of the simulation
  code. It was not tuned to these results.' Fix: 'The grid was fixed
  before any result was seen.' Confirm this is true.
- L971 to L972: 'The real-data routine of the project's software selects
  in this way'. Fix: delete, or move to the software section.
- L990 to L997: 'An earlier draft also tested carryover terms
  interacted with the biomarker'. Fix: report it as a model that was
  considered and why it was not carried forward, or delete.
- L1028 to L1030: 'A supplementary study was specified in a working
  protocol after those runs ... It addressed the questions they left
  open.' Fix: describe the settings only.
- L1058 to L1061: 'The study also ran prognostic settings ... Every
  setting passed a pre-flight check'. Fix: 'Every covariance matrix
  was checked for positive definiteness before simulation.' Drop the
  prognostic settings sentence.
- L1135: 'No simulation runs while this manuscript renders.' Fix:
  delete.
- L1375 and S96: 'the corrected grid'. Fix: 'the base grid'.
- L1419, L1423: figure captions 'corrected simulation code'. Fix:
  delete.
- L1969 to L1970: 'Each answers a request from a reviewer of an earlier
  draft.' Fix: state the question each answers.
- L2065: 'A collaborator asked for the version ...' Fix: 'We also
  simulated the version ...'.
- L2864 to L2866: 'The sequence of analyses was not planned in advance.
  Each step answered the question the previous one raised.' This is a
  fair disclosure of an exploratory study. Keep one sentence in the
  Limitations and delete it here.
- L2876 to L2878: 'We did not run the mean-moderation encoding with the
  baseline row.' The term is banned by STYLE.md section 3, and the
  sentence implies an earlier run. Fix: 'We did not simulate the
  mean-shift encoding.'
- L2917 to L2919: 'The earlier finding that it failed under a crossover
  design was a coding defect. We withdraw it.' Fix: delete.
- L2929 to L2930: 'This holds once the selection compares ML fits and
  the predictor is coded correctly before first exposure.' Fix: delete.
- L3105 to L3106: 'The effect-size curve of earlier drafts was not
  rerun under the corrected code.' Fix: delete.
- S70 to S76: 'We did not use this project's vendored copy, which had
  acquired a residual correlation structure at some later point.' Fix:
  delete. Describe A0b by its model only.
- S94 to S95: 'We did not separate the three with the baseline row.'
  Fix: 'We did not separate the three.'
- The phrases 'In plain terms' (7 times) and 'In sum' (8 times) each
  introduce a sentence that restates the paragraph. Fix: delete those
  sentences, or keep the restatement and delete the preceding detail.

### 3.4 Pure wording: code, files, labels and commit hashes in prose

- L133, L302, L732, L810, L843, L2966: `corCAR1`, `lme`, `nlme::lme(...)`
  in prose. Fix: write the model as an equation and name the software
  once in the software section.
- L1166: script name `26-co-dbc-fix-paired.R`. Delete with Section 2.9.
- L2137: 'This is the rule of `censordata()` in rank form.' Fix:
  delete.
- L2528, S289, S316: captions end 'From `85-coverage-baseline.R`',
  'From `86-size-adjusted-power-baseline.R`', 'From
  `84-sample-size-baseline-curves.R`'. Fix: delete.
- L1842 to L1843: 'are in the summary file but not in that table'. Fix:
  report the two values or delete the sentence.
- L2763, L2845, L2851, L2856, L3242, L3254, L3320: 'parameter set 1'.
  There is only one parameter set in this paper. Fix: 'the parameter
  values of Table 3'.
- L493 and L3397: 'The crosswalk is in the README of this manuscript.'
  Fix: move to the software section.
- S58: 'Code and data files label A4b G10.' Fix: delete.
- L3304 to L3399, the Reproducibility section: job numbers, commit
  hashes, dates, host names, script names and the note that the
  rendered version used the host R rather than the container. See
  decision H.
- L1416: 'The layout follows Figure 4 of Hendrickson et al.' Keep only
  if decision C permits a design citation. Otherwise delete.

### 3.5 Pure wording: workflow vocabulary and shorthand

The paper uses five names for overlapping sets of runs: 'the scenario
study' (L1015, L1761, S162), 'the supplementary study' (9 times), 'the
graded study' (L1779, L2084), 'the scenario grids' (L1798 and later)
and 'the dropout block' (L1949, L2487, L3093). The reader needs only
'the base grid', 'the scenario families' and the name of each extension
study. Fix: describe each set by its settings and delete the run names.
The terms-table entry 'Supplementary study' (L491), which says 'A later
simulation study ... label it gap-fill', goes with them.

- 'block' for a set of runs (L1851, L1855, L1949, L1960, L2523, L3093).
  Fix: 'these settings'. Keep 'treatment block' for the design.
- 'run' for a simulation (L1083, L1102, L1143 to L1148, L2398, L2428,
  L2820, L3060). Fix: 'simulation' or 'settings'.
- 'Part 1' and 'Part 2' are printed in the images of Figures 2 and 3.
  The caption of Figure 3 (L1251 to L1252) repeats them. L1225: 'is
  not part of either part'. L2862: heading 'What each part changed'.
  Fix: regenerate both figures with 'ignore carryover' and 'model
  carryover', and rename the heading.
- Figure 1 legend reads 'Natural history' and the axis 'Component
  mean'. The text says 'natural course' and 'process'. Fix: regenerate.
- Figures 2 and 3 panel titles read 'Misspecified decay' and
  'Autocorrelation'. Table 5 says 'Misspecified half-life and decay
  shape' and 'Serial correlation'. Fix: regenerate with Table 5 names.
- Figure 4 x axis reads 'Biomarker moderation ($c_{bm}$)'. Fix:
  'Biomarker-response correlation'.
- 'reference alternative' (L176, L1245, L1339, L3057, L3259) is never
  defined. 'reference setting' is defined only in the Table 7 caption
  but used first at L1408. Fix: define both in Section 2.7.
- L2394: 'treatment-independent and drug-response nodes'. Fix:
  'processes'.
- L2430: 'persistent'. The terms table calls this the repeatable share.
  Fix: use 'repeatable share'.
- 'patient' appears 80 times and 'participant' 4 times (L555, L484,
  L1661, L3188). Fix: one word throughout, matching paper 01.
- 'DGP' appears 6 times in the rendered text. Fix: 'data-generating
  process'.
- L1411 to L1412: 'The setting sizes here do not resolve $\kappa$ more
  finely.' The meaning is unclear. Fix: give the Monte Carlo standard
  error of $\kappa$ or delete.
- L1949 to L1959: 'At $N = 70$ it falls from a to b to c to d.' The
  sentence chains two ranges with 'to'. Fix: 'from a to b at a rate of
  0.1 and from c to d at 0.3'.
- L2471 to L2472 and L2985: 'a few percent' without the number. Fix:
  give the range of $1 - \kappa$.
- L2780: 'within a few percent'. Fix: give the largest ratio.
- L1650 to L1652: 'carryover removes up to half or more of the power'.
  The largest loss reported is 47 percent. Fix: 'up to 47 percent'.
- L1649 to L1650 render the crossover loss at 0.5 week as '1% to 1%'.
  Fix: collapse equal bounds in `rl_txt`, as `rec_txt` already does.
- L3016 to L3017: 'where A4b and A3b lead in the same near-tie'. Fix:
  give the numbers or delete.
- The list of figures prints every full caption. Fix: add short
  captions (`fig.scap`).

## 4 Part 2: what the paper teaches

### 4.1 The main message as the text now reads

Under the correlation encoding, carryover lowers the power of the
biomarker-by-treatment test but not its size. The size problems come
from the working covariance and are fixed by a CR2 cluster-robust
standard error. In a Hybrid trial, choosing the carryover half-life by
AIC on the model without the interaction (A4b) keeps the size and
recovers part of the lost power. Its average gain over the CR2 binary
indicator (A2b) is about one point, and most of the loss has to be made
up by the design.

The text then hedges this into two recommendations. The abstract
recommends A4b for the test (L171 to L172) and A2b 'when the half-life
is short or unknown' (L174 to L175). The Background states that the
half-life is unknown when the analysis is planned (L125 to L126). Read
together, these sentences recommend A2b in every case the paper
addresses. Decision A asks which message the paper should carry.

### 4.2 Key concepts

- **K1. The estimand.** The interaction is a correlation $c_{bm}$
  between the biomarker and the drug response, present on drug and
  decaying after discontinuation, tested through the coefficient of the
  biomarker by the drug term.
- **K2. Carryover is mismeasured exposure.** It biases the interaction
  coefficient toward zero and inflates its variance, so it costs power
  and not size.
- **K3. How much power carryover removes depends on the design.** The
  loss follows from how much drug effect remains at the first off-drug
  visit, which the visit schedule sets.
- **K4. Size problems come from the working covariance.** The working
  covariance test is conservative on average, and a CR2 standard error
  with Satterthwaite degrees of freedom restores nominal size.
- **K5. Exposure weighting at the true half-life recovers part of the
  loss.** At a one-week half-life it recovers 31 to 34 percent of the
  loss of A2b under Hybrid and 29 to 38 percent under OL+BDC, and
  nothing under the crossover.
- **K6. The half-life can be chosen from the data without losing
  size,** provided the selection model leaves out the interaction.
- **K7. The selection does not recover the half-life.** The exposure
  weight is insensitive to the half-life over the candidate range, which
  is why selection costs little power.
- **K8. Selection makes the standard error too small under the
  alternative,** so the A4b interval undercovers while the test keeps
  its size.
- **K9. The conclusions hold under stress.** Misspecified half-life or
  decay shape, serial correlation, dropout and the natural-course
  amplitude change power but not the ranking.
- **K10. Designs without an early discontinuation gain nothing from
  modeling carryover.** For the crossover and the multiple crossover,
  A2b suffices.
- **K11. The power values are upper bounds.** They assume a noise-free
  baseline row, a biomarker effect shared with the baseline, and no
  repeatable share in any process.
- **K12. Sample size.** The total $N$ for 80 percent power scales as
  $1/c_{bm}^2$, and carryover raises it in the designs with a
  discontinuation phase.
- **K13. Paired comparisons on common random numbers** are the evidence
  for every difference between analyses.

The ranges in K5 are read from the rendered text of Section 3.3.1
(rendered lines 829 to 830).

### 4.3 Where each concept is introduced, defined, used and evidenced

- **K1.** Introduced in Section 1 (L256 to L260). Defined in 2.4 and
  2.5 with the equation for $\theta$ and Tables 1 and 2. Used
  throughout. Evidenced by construction.
- **K2.** Introduced and argued in Section 1 (L206 to L235). Not
  restated in Methods. Evidenced in 3.3.1 (A3b changes size by a paired
  amount near zero, Table 6) and Figure 6.
- **K3.** Introduced in Section 1 through the on/off correlation
  difference (L262 to L271) and in 2.3 (L559 to L565). The quantity is
  never used again. Evidenced in 3.3.1 (L1645 to L1662), Figure 6 and
  the heatmaps of Figures 4 and 5.
- **K4.** Introduced in Section 1 (L295 to L312). Defined in 2.5.3 with
  $\kappa$. Evidenced in 3.1, 3.2, 3.2.1, Figure 2, Figure 8, Table 6
  and Table S1. Restated in 3.1, 3.2 and 3.2.1 with the same numbers.
- **K5.** Introduced in Section 1 (L314 to L322). Defined in 2.5.4.
  Evidenced in 3.3.1 and Table 7. Restated in 4.1 and Conclusion 3.
  Qualified by F4.
- **K6.** Introduced in Section 1 (L322 to L332). Defined in 2.5.5.
  Evidenced in 3.3.2, Table 15 (in 3.8) and Table 6.
- **K7.** Not introduced. First appears in 3.3.2 (L1711 to L1720) with
  Table S2. Restated in 4.1 and Conclusion 4.
- **K8.** $\kappa$ is defined in 2.5.3. The shortfall is first stated
  in 3.3.2 (L1730 to L1732), quantified in 3.7 with Figure 8 and
  Table 13. The abstract also states it.
- **K9.** Introduced in Section 1 (L334 to L336) and 2.2. Defined in 2.7
  and Table 5. Evidenced in 3.3.3, 3.4, all of 3.5 and Tables 8 to 11
  and S3 to S6. Spread over three Results sections.
- **K10.** Implied in 2.3. Evidenced in 3.3.1, 3.5.1, 3.5.5 and Table 11.
  Stated as a recommendation only in 4.2 (L3024).
- **K11.** Introduced in 2.4 (L652 to L671) and 2.5 (L742 to L747).
  Evidenced in 3.6 and Table 12. Restated in the abstract, 3.5, 4.3 and
  Conclusion 8.
- **K12.** Methods in 2.7 (L1083 to L1105). Evidenced in 3.9, Table 16,
  Figure 9, Tables S7 and S9.
- **K13.** Introduced at the opening of Section 2 (L420 to L423).
  Defined in 2.8 and Table 2. Used throughout.

### 4.4 Problems with the order

**Concepts used before they are defined.**

- 'base grid' and 'setting' in the abstract and Section 1 (L142, L267).
  Defined in Table 2 and 2.7.
- 'A3b' in Section 1 (L234), four paragraphs before it is introduced.
- 'family 2' in 2.4 (L695) and 2.5.5 (L944). Families are defined in
  2.7.
- 'Hybrid reference setting' in 3.2.1 (L1408). Defined in the Table 7
  caption in 3.3.1.
- 'reference alternative' in the abstract and in Figure 3. Never
  defined.
- $\kappa$ is defined in 2.5.3, the section on CR2, rather than in the
  performance measures of 2.8.

**Concepts introduced but never used.**

- The on/off correlation difference (L262 to L266). It explains K3 but
  is not used in Results.
- The factor of four for an interaction test (L277 to L280).
- The side analysis of 2.5.6 (F2).
- 'Separable form' in Table 2. It is used once, in 2.4.

**Results without a stated purpose.**

- The size-adjusted comparison (3.8, L2716 to L2755, Table S8). Its
  stated purpose is to show that the raw power of A0b is not all excess
  rejection. A0b is not a candidate analysis, so the comparison does
  not bear on the recommendation.
- The natural-course amplitude study (3.5.4). It asks whether the
  amplitude 'changes the results' but states no reason to expect it
  would.
- The generated-visit check (3.6). It changes $\rho$ as well as the
  baseline form, and its result is stated only as 'higher' and
  'somewhat lower' power.
- The scoreboard (Table 14). It repeats Table 6 in another form.

**Sections whose order breaks the line of argument.**

- Section 3.1 gives every headline number before the sections that
  develop them. Sections 3.2 and 3.2.1 then repeat the CR2 numbers
  twice (L1350 to L1363, L1461 to L1472).
- The power that carryover removes (K3) is the problem the paper
  solves, but Results first quantifies it in 3.3.1, after the size
  results.
- Section 3.3.3, a stress scenario, sits under the analyses that model
  carryover. Section 3.4 then notes that the first family was reported
  earlier.
- Section 3.5 is organized by how the studies arose. Three of its five
  studies repeat stresses already in 3.4: graded misspecification,
  dropout on the previous outcome, and the families on the crossover
  designs.
- Section 3.6, on the baseline row, qualifies every power value but
  comes after all of them.
- Section 3.7, on the A4b standard error, belongs with A4b in 3.3.2.
- Section 3.8 is a synthesis and belongs in the Discussion.
- Section 2.9, the corrections, sits between the performance measures
  and Results.

### 4.5 Proposed outline

The outline teaches the problem first, then each remedy in the order
the analyses change, then the limits. Numbers in parentheses are the
current rendered pages.

- **Front matter.** Notation and terms tables, moved before Section 1
  as in paper 01. The terms table loses the run names.
- **1 Introduction** (3.5 to 2.5 pages). Carryover as mismeasured
  exposure (K2), the gap in the literature, the aims. Delete the
  corrections paragraph and the factor of four. Keep the on/off
  correlation difference only if Results uses it.
- **2 Methods** (15 to 11 pages). 2.1 Aims. 2.2 Designs, with the
  timing of the first off-drug visit. 2.3 Data-generating process, with
  Figure 1, Table 3 and the repeatable-share paragraph. 2.4 Estimand.
  2.5 Analyses A1b to A4b and the baseline row, with Table 4. 2.6
  Settings: base grid, four scenario families, extension designs and
  the sample-size settings, each named once. 2.7 Performance measures:
  size, power, $\kappa$, coverage, Monte Carlo error, paired standard
  errors and the equivalence margin, stated as chosen after the
  results. Delete 2.6 (current) into the Discussion, 2.5.6 per F2, and
  2.9.
- **3.1 What carryover costs** (moved from 3.3.1 and Section 1). The
  relative loss of A2b from $t_{1/2} = 0$ to 1 week by design, with
  Figure 6. This makes K3 the opening result.
- **3.2 A correctly sized test** (K4). A1b against A2b, Figure 2, Table
  S1. A0b in two sentences that point to the supplement.
- **3.3 Exposure weighting at the true half-life** (K5). Table 7,
  Figures 4 and 5, the design dependence. Resolve F4 first.
- **3.4 Choosing the half-life** (K6, K7, K8). Size against A3b with
  Table 15, power against A3b and A2b with Figure 3 and Table 6, the
  selected half-lives with Table S2, then the standard error and
  coverage with Figure 8 and Table 13.
- **3.5 Robustness** (K9). One subsection per stress, merging the base
  scenario families with the matching extension study: decay
  misspecification (with Figure 7), serial correlation, dropout (all
  mechanisms), natural-course amplitude.
- **3.6 Other designs** (K10). The crossover and the multiple
  crossover, from 3.5.1 and 3.5.5.
- **3.7 Sample size** (K12). Table 16, Figure 9, then the size check at
  $N = 300$ and 600.
- **4 Discussion** (4 to 4 pages). 4.1 Principal findings, as three or
  four numbered points. 4.2 Recommendation by design. 4.3 What the
  power values assume (K11, from current 3.6, with Table 12). 4.4
  Limitations. 4.5 Related approaches, absorbing current 2.6.
- **5 Conclusions** (2 to 1 page). Four numbered points.
- **Supplement.** Add A0b and the size-adjusted comparison (current
  3.8 text and Table S8), the scoreboard if kept, and the software and
  data section (current Section 7).

The estimated length impact is a reduction of the body from about 48
pages to about 38. The main savings are Section 2.9 (one page), the
repeated CR2 and A4b numbers across 3.1 to 3.3 (one page), 3.8 to the
supplement (1.5 pages), Section 7 to the supplement (two pages), the
merged robustness sections (1.5 pages) and the shortened Conclusions
(one page). The estimate is from the rendered page ranges and has not
been checked by drafting.

### 4.6 The abstract against the message

The abstract has about 500 words. *Trials* allows 350 and *Statistics
in Medicine* about 250. It does not yet carry one message.

- **Background.** It is consistent with the message. It states that the
  half-life is unknown, which later conflicts with the advice to prefer
  A2b when the half-life is unknown.
- **Methods.** It says five families instead of four. It names
  `corCAR1` and the 'starting process'. It omits the three designs, the
  values of $N$, $c_{bm}$ and the half-life, and the replicate count.
- **Results.** It opens with A0b, which is not a candidate analysis.
  It does not report the power that carryover removes, which is the
  problem. It reports the A4b gain only as a mean of 1.1 points with 17
  of 40 settings below zero, which reads as no gain. It reports that the
  equivalence margin was chosen after the results, which belongs in
  Methods.
- **Conclusions.** It introduces numbers absent from the Results
  paragraph: size at $N = 300$ and 600, coverage of 0.940, and power
  of 0.23 to 0.64. It contains two recommendations and a pointer to
  another paper.

A rebuilt abstract should state K3, K4 and K5 with one number each,
then the recommendation by design and its conditions. It should be
written after decisions A and D and after F4.

## 5 Decisions needed

A) **The message and the recommendation.** Option one: recommend A4b
for designs with a discontinuation phase, because it keeps size, needs
no half-life and gains up to about 8 points at a one-week half-life.
Option two: recommend A2b as the default and A4b when a long half-life
is plausible. Recommendation: option one, with the message that
carryover costs power, CR2 fixes size, and the analysis recovers only
part of the loss. Delete 'or unknown' from the advice on A2b.

B) **Section 2.9 and the correction narrative.** Recommendation:
delete Section 2.9 and every sentence about earlier drafts, defects and
withdrawn findings. Keep the statement that non-positive-definite
matrices are refused in the data-generating section.

C) **Hendrickson et al. as a reference only.** This is plan-01 decision
c. Recommendation: extend paper 01's rule. Describe A0b by its model
and cite Hendrickson et al. for the parameter values and the Hybrid
design. Remove 'starting', 'published' and the commit hash.

D) **The A3b best-case claim (F4).** Recommendation: examine the graded
output before rewriting Results 3.3 or the abstract. If A3b at longer
analysis half-lives keeps its size, the claim that analysis cannot
recover the loss must be withdrawn.

E) **The side analysis (F2).** Recommendation: delete Section 2.5.6.
Keep one sentence in 2.5.5 on why the selection model excludes the
interaction.

F) **The selection-aware bootstrap (F3).** Recommendation: delete it
from the main text unless the work can be added to the supplement with
its method and replicate count.

G) **Unreported results (F8).** Recommendation: delete the linear-trend
sentence. Add the repeatable-share run to the supplement with its
settings, because it supports the upper-bound caveat. Cite the baseline
biomarker variant only if it is reported in this paper or a citable
document.

H) **The Reproducibility section.** Recommendation: move it to the
supplement as a software and data section. Keep the software, the
repository and an archived release identifier. Remove job numbers,
host names, dates and commit hashes of intermediate runs.

I) **Names of run sets.** Recommendation: use 'base grid', 'scenario
family 1 to 4' and the name of each extension design or stress. Retire
'scenario study', 'supplementary study', 'graded study', 'scenario
grids' and 'dropout block'.

J) **Engine and the null-rate difference (F10).** This is plan-01
decisions a, b and f. Recommendation: resolve the difference before any
text is finalized, because Results and the abstract depend on it.

K) **Placeholders in the Declarations.** The authors must supply
competing interests, contributions and acknowledgments, and the
archived release identifier.

## 5a Decisions (2026-12-16)

The user decided A to J as follows. K remains with the authors.

A) **Recommend A4b everywhere.** The paper recommends A4b for every
design, not only for designs with a discontinuation phase. The advice to
use A2b 'when the half-life is short or unknown' is deleted from the
abstract and the Discussion. Two points must be checked before the text
is written. First, the gain of A4b over A2b is about 1.1 points on
average and is near zero in some designs, so the text must state where it
gains and where it does not. Second, an earlier note found the crossover
preset unidentifiable for the expectancy model of A4b, because its
expectancy is constant. The recommendation must say what A4b does in such
a design.

B and C) **Remove all history.** Section 2.9 and every sentence about
earlier drafts, defects, withdrawn findings, reviewers and collaborators
are deleted. Hendrickson et al. are cited only as an ordinary reference,
for the parameter values and the Hybrid design. 'Starting', 'published'
and the commit hash go.

D) **Drop the graded study.** Its section, Figure 7, its supplement
material and every sentence that cites it are deleted. The claim that A3b
at the true half-life is the best case, and that no analysis recovers the
loss, must also go or be reworded. The graded output contradicts it, and
dropping the study does not make the claim true.

E, F and G) **Delete every result that is not shown.** This covers the
side analysis of Section 2.5.6, the selection-aware bootstrap, the
linear-trend check, the 300-trial repeatable-share run and the internal
technical note. The upper-bound caveat that the repeatable-share run
supported is then stated without that evidence, or is removed.

H) **Move the Reproducibility section to the supplement,** as a software
and data section. Keep the software, the repository and one archived
release identifier. Remove job numbers, host names, dates and the commit
hashes of intermediate runs.

I) **Names of run sets.** Use 'the base grid', defined once,
'scenario family 1 to 4', and each extension named by its stress, such
as 'the dropout settings'. Retire 'scenario study', 'supplementary
study', 'graded study', 'scenario grids' and 'dropout block'.

J) **Investigate the null-rate difference now.** The two engines are to
be compared on the same settings, and the source of the difference of
0.009 (0.003) found, before Results or the abstract are rewritten.

## 6 Evidence status

Verified by reading the source and the rendered PDFs on 2026-12-16:
every quotation and line number in Part 1, the four-family structure of
Table 5, the two-row content of Tables S3 and S4, the S8 values under
the crossover design, the dropout counts of Section 3.4.2, the abstract
numbers, the empty Figure 7 and its label mismatch, the absence of
'TODO', '[verify]' and similar placeholders, and the labels printed in
Figures 1 to 4 and 8.

Inspected but not run: the figure script `82-extensions-figure.R` and
the `read.csv` override in `shared-data.R`. The diagnosis of F1 follows
from them, but the figure was not regenerated.

Inferred: the stale dropout limitation (F12), which rests on the
definitions in Table 2 and not on the simulation code. The length
estimate in 4.5.

Not checked: whether stored per-replicate output exists for F11 and
for the side analysis of F2. Whether the candidate grid was fixed before
any result was seen. The heatmap of Figure 5 and the sample-size curves
beyond their labels. The bibliography entries, beyond the absence of
unresolved citations in the rendered PDF. Phrases that may still be
shorthand in this document: 'stress', 'run set', 'engine'.
