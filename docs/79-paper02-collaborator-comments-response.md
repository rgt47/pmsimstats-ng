---
geometry: margin=1in
header-includes:
  - \AtBeginDocument{\fvset{fontsize=\footnotesize}}
---

# Paper 02: Collaborator Comments on the 2026-11-18 Draft and Authors' Responses {.unlisted .unnumbered}
*2026-12-02 10:05 PST*

**Author.** pmsimstats team

**Purpose.** This document lists every comment that two collaborators
left on the 2026-11-18 working draft of paper 02 (carryover
sensitivity), and gives the authors' response to each. It is meant to
be sent back to the collaborators and to serve as the work list for
the next revision.

**Source.** The annotated draft is
`analysis/report/02-carryover-sensitivity/collab-edits/02-carryover-sensitivity-2026-11-18-1116-whitepapers-pre-series-203-gc976d2e1b-wip.pdf`
(53 pages, built from commit `c976d2e1b`). It carries 26 annotations
from two reviewers, identified here by their PDF author labels:
Reviewer 1 (`afane`, 11 annotations, pages 5 to 9) and Reviewer 2
(`vhapughendrr`, 15 annotations, pages 9 to 31). One sticky note on
page 6 has no text and is not listed. The comments were extracted
with PyMuPDF; highlighted passages are reproduced as they appear in
the draft, including its line numbers.

**How the responses were prepared.** Each response was checked
against `report.Rmd` at commit `90d3981bb` (2026-12-02), which
postdates the annotated draft by eight commits to the manuscript.
Where the current text already answers a comment, the response says
so and gives the section. Where a comment asks for new analysis, the
response states what would be required. Responses marked
**Decision needed** are proposals: they change the scope or structure
of the paper and need agreement among the authors before work
starts. No manuscript text or simulation has been changed in
preparing this document.

**Status key.** *Addressed*: the current text answers the comment.
*Partly addressed*: the current text answers part of it. *Agreed*:
the change is accepted and not yet made. *Decision needed*: a
proposal for the authors. *Noted*: a note the reviewer addressed to
themself, or an endorsement.

## Summary of responses

| No. | Page | Reviewer | Topic | Status |
|---|---|---|---|---|
| 1 | 5 | 1 | Abstract needs rewriting | Agreed |
| 2 | 5 | 1 | Biomarker validation is one use of aggregated N-of-1 trials | Agreed |
| 3 | 5 | 1 | Standard error too small under the alternative | Agreed |
| 4 | 6 | 1 | Restructure the Introduction | Agreed |
| 5 | 6 | 1 | Carryover has non-pharmacological components | Agreed |
| 6 | 7 | 1 | "Both size and power" | Agreed |
| 7 | 8 | 1 | Lead with a schematic of the response components | Agreed |
| 8 | 9 | 1 | Table does not track the text | Agreed |
| 9 | 9 | 1 | Hybrid-only setting is narrow | Decision needed |
| 10 | 9 | 1 | Second aim | Noted |
| 11 | 9 | 2 | Aims are uneven in size | Agreed |
| 12 | 9 | 2 | Introduce the designs by the goals they serve | Agreed |
| 13 | 13 | 2 | Drop Rung 0 or move it to the supplement | Agreed (2026-12-02) |
| 14 | 13 | 2 | Replace the rungs with two sections | Agreed (2026-12-02) |
| 15 | 15 | 2 | Side analysis is unclear | Partly addressed |
| 16 | 16 | 2 | "Single true decay parameter" | Agreed |
| 17 | 17 | 2 | Sample size for 80 percent power as a metric | Noted |
| 18 | 22 | 2 | Two brown points per panel | Agreed |
| 19 | 22 | 2 | Misspecified decay results; compare A4 with A2 | Partly addressed |
| 20 | 22 | 2 | Scenarios should be families, not fixed points | Decision needed |
| 21 | 25 | 2 | Vary the time-varying component | Noted |
| 22 | 26 | 2 | Figure 4 shows no reliability | Agreed |
| 23 | 26 | 2 | Reliability is in a later table | Agreed |
| 24 | 28 | 2 | Four designs, including a multiple crossover | Decision needed |
| 25 | 31 | 2 | Dropout that depends on the response profile | Decision needed |

The numbering below follows the page order of the draft. The five
decisions are collected in the last section. Decision 2 (items 13 and
14) was adopted on 2026-12-02; the other four remain open.

## Reviewer 1 (`afane`)

### 1. Abstract (p. 5)

> **Highlighted:** "Abstract"
>
> **Comment:** needs rewriting

**Response (Agreed).** We will rewrite the Abstract after the
structural decisions below are settled, since items 9, 13, 14 and 24
each change what the Abstract has to say. The current Abstract
describes the five rungs one by one in the Methods paragraph and
reports several numbers whose role is not clear without the body of
the paper. The rewrite will state the question (how should a
biomarker-by-treatment test handle carryover it cannot observe), the
designs and scenarios compared, the recommended analysis and its
conditions, and the practical cost in patients.

### 2. Framing of aggregated N-of-1 trials (p. 5, l. 161)

> **Highlighted:** "Aggregated N-of-1 trials pool repeated
> within-patient on/off contrasts to validate predictive biomarkers."
>
> **Comment:** Validating predictive biomarkers just one subset of agg
> n of 1 trials need to frame more clearly

**Response (Agreed).** The sentence is wrong as written: it states as
the purpose of aggregated N-of-1 trials what is only one of their
uses. The sentence is unchanged in the current Abstract
(`report.Rmd`, Background paragraph). It will be replaced by a
statement that aggregated N-of-1 trials are used chiefly to estimate
average and individual treatment effects, and that this paper
concerns one further use, testing whether a baseline biomarker
modifies the treatment effect.

### 3. Standard error under the alternative (p. 5, l. 180)

> **Highlighted:** "Its standard error is too small under the
> alternative, so it should be used for the test, not for an
> interval."
>
> **Comment:** ?

**Response (Agreed).** The sentence compresses a finding that the
body explains (Section "Rung 4", calibration and coverage, and Table
`stage3-coverage`). When there is no interaction, the reported CR2
standard error of the A4 estimate matches the spread of the estimates
across simulated trials, so the test has the right size. When there
is an interaction, the reported standard error is somewhat smaller
than that spread, so a 95 percent confidence interval built from it
covers the true value less often than 95 percent of the time. A
$p$-value for "is there any interaction?" is therefore trustworthy,
but an interval for "how large is it?" is not. A related point is
that A4 does not in general estimate the true interaction, because
the selected half-life is not the true one; it is evaluated as a test
only. The Abstract will say this in plain terms or leave it to the
Discussion.

### 4. Structure of the Introduction (p. 6)

> **Highlighted:** "Introduction"
>
> **Comment:** Would frame with note re crossover/agg n-of-1 design
> goals, then issue of crossover, then notes re: how addressed in
> trials focused on evaluating drug effect (incl or then idea of
> simulations to test concepts), then narrow to trials with
> predictive biomarker, maybe?

**Response (Agreed).** The proposed order is better than the current
one. The current Introduction defines the estimand in its first
paragraph, then turns to carryover, then to the companion paper, and
reviews how other studies handle carryover only in the middle of its
fourth paragraph. We will reorder it as proposed:

1. What crossover and aggregated N-of-1 designs are for.
2. Carryover as the central threat to them.
3. How trials of the average drug effect deal with carryover
   (washout, design, modeling), including the simulation studies
   already cited (Chen 2014, Blackston 2019, Gärtner 2023, Liao
   2023, Percha 2019).
4. The narrower case of a predictive biomarker, where no published
   simulation tests the interaction under carryover.
5. The analysis questions this paper answers.

### 5. Components of carryover (p. 6, l. 197 to 198)

> **Anchored at:** "...does not stop at discontinuation. It decays as
> a function of the drug's half-life. Observations taken after
> discontinuation therefore still carry part of the treatment
> effect."
>
> **Comment:** Just one component; also lagged assessment/recall,
> accumulated positives (eg better sleep), etc

**Response (Agreed).** Correct. The paragraph treats carryover as
purely pharmacological. The project's own notation separates the
data-generating half-life in the pharmacological range (0.1 to 0.2
week for prazosin) from longer values labeled behavioral scenarios,
so the longer half-lives in the grid (0.5 and 1 week, and 2 and 4
weeks in the misspecification scenarios) already stand in for the
non-pharmacological mechanisms the reviewer lists. The text does not
say this. We will name the mechanisms (lagged assessment or recall
windows, accumulated secondary benefits such as improved sleep,
behavioral change) and state that the exponential and Weibull decay
forms are a reduced description of all of them, not a
pharmacokinetic model.

### 6. "Both size and power" (p. 7, l. 235)

> **Highlighted:** "both size and power."
>
> **Comment:** ?

**Response (Agreed).** The phrase is unexplained at that point. Size
is the rate at which a test rejects when there is no interaction
(the false-positive rate, nominally 5 percent); power is the rate at
which it rejects when there is one. The ladder changes both: the
starting analysis rejects too often under the null, the next rung too
rarely, and CR2 corrects that, while exposure weighting recovers
power. The previous paragraph of the current text says that carryover
itself affects only power, so the sentence also reads as a
contradiction. We will define size at first use and say that the
size problems come from the working covariance, not from carryover.

### 7. Schematic of the response components (p. 8, l. 291 to 292)

> **Highlighted:** "For each patient we draw a pre-treatment
> biomarker together with three latent response components. These
> are the drug-response component, the natural-history component,
> and the placebo-response component."
>
> **Comment:** maybe lead with conceptualization of response
> components and schematic like prior article then get to
> implementation?

**Response (Agreed).** We will open the Simulation design section
with a conceptual figure in the style of Hendrickson et al. (2020):
the three response components over time for one patient on one
randomization path, with on-drug and off-drug periods shaded and the
carryover tail marked. The implementation paragraph (multivariate
normal draw, Gompertz means, covariance structure) follows it.

### 8. Table placement (p. 9)

> **Highlighted:** "Table"
>
> **Comment:** this doesn't seem to track what's been introduced in
> text...?

**Response (Agreed).** The table is the list of six scenario
families (Table `tab-families`). It appears in the Aims, before the
designs, the data-generating process, the decay forms, dropout and
the patient slope variance are defined, so most of its entries refer
to things the reader has not yet met. We will move it to the end of
the Factorial grid section, where every term in it has been defined,
and keep only a one-sentence description of the families in the
Aims.

### 9. Hybrid-only setting (p. 9, l. 315)

> **Highlighted:** "setting is a Hybrid aggregated N-of-1 trial"
>
> **Comment:** looking at only the hybrid model may be a bit niche?
> How overwhelming/difficult is it to pull the other design options,
> incl standard cross over, through as well?

**Response (Decision needed; see item 24).** The current text
already carries three designs (crossover, OL+BDC and Hybrid) through
the factorial grid and the 30-cell base grid, and the results report
the ladder by design. What is Hybrid-only is the recommendation and
most of the scenario families (2, 5 and S, and the supplementary
study). The Aims sentence the reviewer highlighted overstates the
restriction and will be corrected regardless.

Extending the scenario families to the other designs is feasible
with the existing drivers: the designs are a parameter, and the
paper's own results show the gain from exposure weighting differs
by design (under the crossover design the binary indicator loses
little or no power to carryover). The cost is simulation time and
manuscript length. Item 24 proposes the design set; we recommend
settling the two items together.

### 10. Second aim (p. 9)

> **Highlighted:** "second aim"
>
> **Comment:** I like this

**Response (Noted).** The second aim (to find where a rung does not
help) will be kept and given more prominence in the restructured
Aims (item 11).

## Reviewer 2 (`vhapughendrr`)

### 11. Uneven aims (p. 9)

> **Highlighted:** "A fourth aim"
>
> **Comment:** The aims seem very discordant in size, which is
> slightly disorienting; could eg this one actually be integrated
> into the others?

**Response (Agreed).** The first aim is a paragraph; the fourth
("to document the evidence for each rung so that a reader can check
it") is a reporting commitment, not a scientific aim. We will reduce
the aims to three of comparable scope: (1) how each change to the
analysis alters size and power; (2) where a change does not help;
(3) a recommended analysis with its conditions. The reporting
commitment moves to the last paragraph of the Introduction, where
the ADEMP framework is already mentioned.

### 12. Introducing the designs (p. 9, Section 2.2)

> **Anchored at:** "2.2 Trial designs. The three designs differ in
> how on-drug and off-drug occasions are arranged."
>
> **Comment:** I see they are here after all; should introduce in
> context of how they serve the overall stated goals

**Response (Agreed).** The current section describes each design's
schedule but not why it is in the study. We will open the section by
stating the role of each: the crossover design as the conventional
reference with the least post-discontinuation information, OL+BDC as
a design with a single late discontinuation, and Hybrid as the
design with the most on/off transitions and so the most exposure to
carryover. The closing paragraph on time from discontinuation to the
first off-drug visit already makes this argument and will move up.

### 13. Rung 0 (p. 13, Section 2.4.2)

> **Anchored at:** "2.4.2 Rung 0: the starting analysis (A0). A0 is
> the starting analysis, the analysis published with the starting DGP
> (1)."
>
> **Comment:** This is only meaningful for people who are trying to
> line this up with the previous publication, which is prob almsot
> exactly nobody -- do we really need it here, since it makes things
> more complex? What's the cost of either dropping it or pushing it to
> supplementary material if needed?

**Response (Agreed, 2026-12-02).** A0 moves to the supplement, with
a short statement of its finding kept in the main text. The analysis
that led to this decision follows. The cost of moving A0 to the
supplement is small. What A0
contributes is one finding: an analysis with a random intercept, a
binary indicator and no residual correlation rejects the null too
often in this setting, and the isolation analyses attribute this to
the missing residual correlation. That finding matters to any reader
who would fit such a model, not only to readers comparing with the
earlier paper, so it should survive as one or two sentences in the
main text with the evidence in the supplement. What would go: the
Rung 0 subsection, the A0 column in the size figures and tables, and
the three-step isolation chain (E0n, E0nc, E1nc). Two constraints:
the project rule that paper 02 describes extensions, not a critique
of the earlier work, favors the shorter treatment; and the size
figures would lose the one analysis that falls outside the band,
which currently shows why the later rungs are needed. This item
interacts with item 14.

### 14. Two sections instead of rungs (p. 13, Section 2.4.4)

> **Anchored at:** "2.4.4 Rung 2: CR2 cluster-robust inference (A2
> to A4)."
>
> **Comment:** If we were to drop rung 0, would it then make sense to
> have 2 sections: one is the development and description of the
> right "null" analysis model (ie, getting us to Rung 2), and the
> second is the development and description of the right "with
> carryover incorporated into the analysis" model (ie, getting us to
> the idea of including it as a term and testing how much guessing
> wrong costs you)? I'm wondering if this would be a more intuitive
> division than the idea of "rungs"?

**Response (Agreed, 2026-12-02).** The five rungs are replaced by the
two parts proposed. The implementation is planned in `docs/80`. We
think the proposed division is clearer. The rungs already fall into two
groups that answer different questions: Rungs 1 and 2 make the test
correctly sized (residual correlation, then CR2), and Rungs 3 and 4
recover power by representing carryover (exposure weighting at the
true half-life, then at a half-life chosen from the data). The
"ladder" vocabulary is pervasive (Abstract, Aims, Methods, Results
headings, figure captions, tables, glossary), so the change is a
substantial rewrite, though not a reanalysis: every number stays.
The labels A1 to A4 can be kept. The paired step-to-step contrasts
remain valid within each part; the contrast that matters most across
the parts is A4 against A2 (item 19).

### 15. Side analysis (p. 15, Section 2.4.7)

> **Anchored at:** "2.4.7 Side analysis: selecting on the interaction
> model. The obvious alternative makes the same choice with the
> interaction term in the selection model..."
>
> **Comment:** I don't understand this yet...?

**Response (Partly addressed).** The subsection was rewritten after
the annotated draft and is now shorter (`report.Rmd`, Section
`sec-comparators`), but it still assumes the reader follows the
post-selection argument. In plain terms: A4 tries several candidate
half-lives and keeps the one that fits best. The question is whether
the model used for that choice should include the interaction being
tested. If it does, the choice can favor half-lives that make the
interaction look larger, and the test then rejects too often; the
simulation confirms this in every scenario family. A4 therefore
chooses the half-life on the model without the interaction. The
package's real-data routine `characterize_carryover()` uses the
other variant, which is why it is reported at all. We propose to
reduce the subsection to these three sentences in the main text and
move the numbers to the supplement.

### 16. "A single true decay parameter" (p. 16, l. 524)

> **Highlighted:** "We attribute this to the data-generating
> process, which has a single true decay parameter."
>
> **Comment:** what does this mean

**Response (Agreed).** The passage (now in Section `sec-choice`)
concerns an earlier attempt to model carryover with extra terms in
which the biomarker interacts with a carryover variable (`bm:L` and
`bm:t_sd`). These terms gave lower power than the plain binary
indicator. The explanation intended is that in the simulated data
the off-drug effect decays at one fixed rate shared by all patients,
so once a single decay curve is in the model there is nothing left
for a second biomarker-interaction coefficient to explain; estimating
it only adds noise. The sentence will be rewritten in those terms.
The explanation is our interpretation of the result, not something
the simulation tested directly, and the text will say so.

### 17. Sample size for 80 percent power (p. 17)

> **Highlighted:** "total N that A4 needs for 80 percent power."
>
> **Comment:** I like this as a metric

**Response (Noted).** The metric will be kept. It now appears in the
Abstract and in the sample-size figure, which shows power against
total $N$ for A4 and A2 by design and half-life with fitted probit
curves. If the paper is restructured (item 14), we propose making it
the headline summary of each design.

### 18. Two brown points per panel (p. 22)

> **Anchored at:** the power-ladder figure, panels "1 Base grid, 2
> Misspecified decay, 3 Autocorrelation, 4 Dropout"
>
> **Comment:** why 2 brown points here and prior?

**Response (Agreed).** Both brown (vermilion) points are A4. Each
panel has two rows: the upper row is power, and the lower row is
the paired change in power from the analysis to its left. The A4
point in the lower row is therefore the change from A3 to A4, not a
second A4 estimate. The figure explains this only in its caption.
We will label the rows directly ("Power" and "Change from previous
analysis") and consider showing the change row as differences with
named endpoints (for example "A3 to A4").

### 19. Misspecified decay; A4 against A2 (p. 22)

> **Anchored at:** the power-ladder figure
>
> **Comment:** So this seems highly discouraging w/r/t this being
> useful for misspecified decay shape, is that right? Is it worth
> increasing repititions to get smaller error bars (this is SE not SD
> right?)? Should we should the A4 compared to the A2 instead of A3,
> since that's what matters most - is it better vs worse vs no diff
> comparepd to not including the term?

**Response (Partly addressed).** Three parts.

*Is it discouraging?* In the misspecified-decay family, A2, A3 and A4
have the same power within Monte Carlo error. Modeling carryover
neither helps nor hurts there. The low absolute power (about 0.2) is
mainly because the family's alternatives use a smaller interaction
($c_{bm} = 0.25$ in most cells) than the base grid, not because of
the misspecification. The more accurate reading is that a wrong
decay shape costs A4 nothing relative to ignoring carryover, but the
gain from modeling it is small at the half-lives tested. The gain
appears where carryover is long (true half-life 2 weeks) and serial
correlation is strong, which the Results report.

*Error bars.* The bars are 2 times the Monte Carlo standard error of
the estimated rejection rate, that is, an uncertainty about the
simulated power, not a spread of the data. With 500 replicates this
is at most 0.022 at a power of 0.5. More replicates would narrow the
bars by the square root of the increase (four times the replicates
halves them). Since the A2, A3 and A4 differences are small and
paired, a targeted run on the alternative cells of families 2 to 4
at 2,000 replicates would show whether they are zero or merely
small. We recommend that run if item 20 is not adopted; if it is,
the replicates go into the new graded grid instead.

*A4 against A2.* Agreed: that is the comparison that answers the
practical question (does modeling carryover beat ignoring it?). The
text already reports it (the Abstract and the Hybrid results give
A4 minus A2 by cell), but the figure shows only step-to-step
changes, so A4 is compared with A3. We will add A4 minus A2 to the
change row, or replace the change row with it.

### 20. Fixed scenarios versus families (p. 22)

> **Anchored at:** the power-ladder figure
>
> **Comment:** how are the scenarios fixed? wouldn't they be entire
> families of results, ie, you'd have a line for each model to see how
> its power changes as a function of the degree of mismatch, or
> something?

**Response (Decision needed).** The scenarios are a small number of
fixed points, pooled within each family for the figure. The
misspecification family has true half-lives of 0.2, 2 and 4 weeks
(below, at the edge of and above the candidate grid A4 chooses from)
and Weibull shape 0.5 and 2 against an exponential analysis; the
autocorrelation family has two values of $\rho$; the dropout family
three rates. The reviewer's design is better: power of each analysis
plotted against the degree of mismatch, one line per analysis. The
existing points are a start on that plot for the half-life and shape
dimensions; a graded version needs more mismatch levels (for example
true half-lives of 0.2, 0.5, 1, 2, 4 and 8 weeks and Weibull shapes
from 0.5 to 2.5) at one or two $c_{bm}$ values. This is new
simulation. We recommend it, run on the designs chosen under item
24.

### 21. Varying the time-varying component (p. 25)

> **Anchored at:** the power table for the three designs at
> $N = 35$
>
> **Comment:** Note to myself to consider whether it makes sense to
> vary the time-varying component here, since it ?presumably affects
> the relative value of the CO vs hybrid designs (along with biased
> carryover)

**Response (Noted).** We agree that the natural-history component
should affect the design comparison: designs differ in how
treatment periods line up with calendar time, so a stronger time
trend penalizes them differently. The two parameter sets in the
paper differ in the natural-history parameters among others, which
gives some evidence (the ranking of the analyses was unchanged), but
the paper does not vary that component on its own. If the design set
is extended (item 24), a two-level factor for the natural-history
amplitude could be added to the design comparison at modest cost.

### 22. Reliability in Figure 4 (p. 26)

> **Anchored at:** Figure 4 (power across half-lives at
> $c_{bm} = 0.45$)
>
> **Comment:** as much as I love this format it doesn't have an
> indication of reliability of these numbers, is there a way we
> shoudl add that?

**Response (Agreed).** The figure (now `fig-hendrickson-b`) prints
power without uncertainty. We will add one sentence to the caption
giving the largest Monte Carlo standard error (0.022 at 500
replicates) and pointing to the table with cell-level values. Adding
intervals to every number would crowd the figure.

### 23. Reliability in a later table (p. 26)

> **Comment:** actually this is in the later table yes?

**Response (Agreed).** Only in part. The table that follows (Table
`tab-ref-cell`, the reference cell) reports the Monte Carlo standard
error, but for one cell only (Hybrid, $N = 70$, $c_{bm} = 0.45$).
The other cells of Figures 3 and 4 have no printed standard error.
Since each is a rejection rate from 500 replicates, its standard
error follows from the rate itself, $\sqrt{p(1 - p)/500}$, and the
caption in item 22 will give that formula and the 0.022 bound.

### 24. Four designs (p. 28)

> **Anchored at:** the CO / OL+BDC / Hybrid figure
>
> **Comment:** Now that I'm here, I think we should do 4 designs: CO,
> multiple CO (basically, the stimulant study design - two cycles each
> of which has 2 blocks and the order of drug/placebo is randomized
> within each cycle), OL+BDC, and hybrid - so it's to more
> traditional designs and two boutique designs, but the impact of the
> carryover adjustment will still be larger for the new 2nd design
> than the original single crossover, plus then later two illustrate
> how you can do more unusual designs as well

**Response (Decision needed).** We support adding the multiple
crossover. It is the design most readers will recognize as an
N-of-1 trial, and it has more on/off transitions than the single
crossover, so it is where the carryover adjustment should matter
for a conventional design. `buildtrialdesign()` takes arbitrary
paths and on-drug schedules, so the design itself can be specified
without package changes; with two cycles and the order randomized
within each, it has four paths. What it requires:

- A design specification with timing, eight or more occasions,
  blinding throughout and expectancy weights of one half, agreed
  with the reviewer so that it matches the stimulant study.
- Rerunning the base grid and the scenario families for the new
  design. Families 1 to 4 are about 30 to 60 cells per design at 500
  replicates each.
- Checking that the four designs are compared at matched total $N$
  and number of occasions, or stating where they are not.
- Restating the recommendation by design rather than for Hybrid
  alone.

One technical point: for the companion paper's analysis, a design
with constant expectancy cannot separate the expectancy terms
(`docs/64`), which is why OL+BDC replaced CO in that paper's
design-robustness arm. A blinded multiple crossover has constant
expectancy too. This does not affect paper 02's analyses, which have
no expectancy terms, but it limits how far the new design can be
carried into the companion paper.

### 25. Dropout that depends on the response (p. 31, l. 922)

> **Anchored at:** "The scenarios so far use complete data. The last
> block of the supplementary study imposes monotone dropout ... on
> 10, 20 and 30 percent of patients. Dropout is either completely at
> random or a function..."
>
> **Comment:** I think the most interesting case is if dropout
> (censoring I think is the term we used in the prior pub?) is a
> function of response profile - eg non responders dropout more than
> responders during a study drug block, responders drop out more
> during placebo blocks, etc - see the original pub for cases?

**Response (Decision needed).** The current dropout mechanisms are
completely at random and a hazard that rises with baseline severity.
Neither depends on how the patient responds during the trial. The
reviewer's case is the one most likely to bias the interaction test,
because dropout then depends on the very drug response the biomarker
moderates. The package already has the earlier paper's mechanism:
`censordata()` (`R/censordata.R`) combines a flat rate over time with
a rate that rises when the symptom trajectory shows little
improvement or worsening, and carries dropout forward. Using it is
mostly driver work. Two choices are needed:

- Which mechanism. The `censordata()` rule depends on the observed
  trajectory (patients who are not improving leave). The reviewer's
  example also depends on the treatment block (responders leave
  during placebo blocks), which would need a small extension. We
  propose the existing rule as the primary case and the
  block-dependent rule as a second.
- Terminology. "Censoring" in the earlier paper and "dropout" here
  refer to the same thing; we will use "dropout" and note the
  earlier term once.

## Decisions for the authors

The five items below change the scope or structure of the paper.
They are listed in the order we recommend settling them, since the
later ones depend on the earlier.

1. **Design set (items 9 and 24).** Add the multiple crossover and
   carry all four designs through the base grid and the scenario
   families, with the recommendation stated by design.
   *Recommendation:* adopt. This is the largest new simulation.
2. **Structure (items 13 and 14).** Replace the five-rung ladder
   with two parts: a correctly sized test (A1, A2) and carryover in
   the model (A3, A4). Move A0 and its isolation chain to the
   supplement, keeping a short statement of its finding in the main
   text. **Adopted 2026-12-02**; plan in `docs/80`.
3. **Graded misspecification (item 20).** Replace the fixed
   misspecification points with a graded grid plotted as power
   against mismatch. *Recommendation:* adopt, on the designs from
   decision 1.
4. **Response-dependent dropout (item 25).** Add the `censordata()`
   mechanism, with a block-dependent variant if wanted.
   *Recommendation:* adopt the existing mechanism; decide on the
   variant.
5. **Natural-history component (item 21).** Add a two-level factor
   to the design comparison. *Recommendation:* optional; adopt if
   decision 1 is adopted, since the cost is then small.

The remaining items (1 to 8, 10 to 12, 15 to 19, 22, 23) are text,
figure and caption changes that do not depend on new simulation,
except the optional replicate increase in item 19. They can proceed
once decision 2 is made, since it sets the section structure.

## What this document does not cover

- Responses were checked against `report.Rmd` only. The supplement,
  the figure scripts and the shared data file were not re-read except
  for the power-ladder figure (item 18) and `R/censordata.R`
  (item 25).
- Statements about current numbers (the power of about 0.2 in the
  misspecified-decay family, the 0.022 Monte Carlo bound) were read
  from the rendered figure and the manuscript text, not recomputed.
- Simulation cost estimates (cells and replicates) are approximate
  and assume the existing drivers; no run time was measured.
- No manuscript, code or simulation was changed.
