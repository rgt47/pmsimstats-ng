---
geometry: margin=1in
header-includes:
  - \usepackage{fancyvrb}
  - \AtBeginDocument{\fvset{fontsize=\footnotesize}}
---

# Paper 02: Collaborator Comments on the 2026-11-18 Draft and Authors' Responses {.unlisted .unnumbered}
*2026-12-09 13:10 PST*

**Author.** pmsimstats team

**Purpose.** This document lists every comment that two collaborators left
on the November 18 draft of paper 02 (carryover sensitivity) and gives our
response to each. The annotated draft has 26 annotations. Reviewer 1 left 11
and Reviewer 2 left 15. One sticky note has no text and is not listed, so the
document has 25 items.

**How the paper changed.** The paper now uses only the analyses fitted with
the baseline row, labeled A0b to A4b, in every table, figure and sentence.
The five rungs became two parts. Part 1 is a correctly sized test (A1b and
A2b), and Part 2 is carryover in the analysis (A3b and A4b). The starting
analysis (A0b) is in the supplement. A new section, 'Extension studies', adds
the multiple crossover, a graded set of mismatches, dropout that depends on
the response and a change in the natural-history component. Section numbers
and values in our responses refer to the revised manuscript.

**Status.** *Changed*: the change is in the revised manuscript. *Partly
changed*: part of it is in, and we say what remains. *Noted*: the
comment was a remark, and we say what we kept.

**What remains.** Item 24 asks whether the four-path multiple crossover,
which we have now run, should replace the two-path version in the main text.

## Summary of responses

| No. | Page | Reviewer | Topic | Status |
|---|---|---|---|---|
| 1 | 5 | 1 | Abstract needs rewriting | Changed |
| 2 | 5 | 1 | Biomarker validation is one use of aggregated N-of-1 trials | Changed |
| 3 | 5 | 1 | Standard error too small under the alternative | Changed |
| 4 | 6 | 1 | Restructure the Introduction | Changed |
| 5 | 6 | 1 | Carryover has non-pharmacological components | Changed |
| 6 | 7 | 1 | "Both size and power" | Changed |
| 7 | 8 | 1 | Lead with a schematic of the response components | Changed |
| 8 | 9 | 1 | Table does not track the text | Changed |
| 9 | 9 | 1 | Hybrid-only setting is narrow | Changed |
| 10 | 9 | 1 | Second aim | Noted |
| 11 | 9 | 2 | Aims are uneven in size | Changed |
| 12 | 9 | 2 | Introduce the designs by the goals they serve | Changed |
| 13 | 13 | 2 | Drop Rung 0 or move it to the supplement | Changed |
| 14 | 13 | 2 | Replace the rungs with two sections | Changed |
| 15 | 15 | 2 | Side analysis is unclear | Changed |
| 16 | 16 | 2 | "Single true decay parameter" | Changed |
| 17 | 17 | 2 | Sample size for 80 percent power as a metric | Noted |
| 18 | 22 | 2 | Two brown points per panel | Changed |
| 19 | 22 | 2 | Misspecified decay results; compare A4b with A2b | Changed |
| 20 | 22 | 2 | Scenarios should be families, not fixed points | Changed |
| 21 | 25 | 2 | Vary the time-varying component | Changed |
| 22 | 26 | 2 | Figure 4 shows no reliability | Changed |
| 23 | 26 | 2 | Reliability is in a later table | Changed |
| 24 | 28 | 2 | Four designs, including a multiple crossover | Partly changed |
| 25 | 31 | 2 | Dropout that depends on the response profile | Changed |

## Reviewer 1 (`afane`)

### 1. Abstract (p. 5)

> **Highlighted:** "Abstract"
>
> **Comment:** needs rewriting

**Response.**

We agree, and we rewrote the Abstract. It now states the question, the four
analyses in two parts, the designs compared, the recommended analysis and its
conditions, and the practical cost in patients. We edited it sentence by
sentence and not from a blank page. A second reader has not yet read the
result.


### 2. Framing of aggregated N-of-1 trials (p. 5, l. 161)

> **Highlighted:** "Aggregated N-of-1 trials pool repeated
> within-patient on/off contrasts to validate predictive biomarkers."
>
> **Comment:** Validating predictive biomarkers just one subset of agg
> n of 1 trials need to frame more clearly

**Response.**

You are right. The sentence gave one use of aggregated N-of-1 trials as their
purpose. The Abstract now says that aggregated N-of-1 trials pool repeated
within-patient on and off contrasts, chiefly to estimate treatment effects,
and that they can also test whether a baseline biomarker modifies the effect.
The Introduction no longer opens with the biomarker estimand. It states the
purpose of the designs first.


### 3. Standard error under the alternative (p. 5, l. 180)

> **Highlighted:** "Its standard error is too small under the
> alternative, so it should be used for the test, not for an
> interval."
>
> **Comment:** ?

**Response.**

The sentence compressed a finding that the body explains. With no interaction,
the CR2 standard error of A4b matches the spread of the estimates across
simulated trials, so the test has the right size. With an interaction, the
standard error is somewhat smaller than that spread, so a 95 percent interval
covers the true value less often than 95 percent of the time. A p-value for
'is there any interaction?' is therefore trustworthy. An interval for 'how
large is it?' is less so, and A4b does not estimate the true interaction when
the selected half-life differs from the true one. The Abstract now says that
the p-value is reliable and that the interval is somewhat too narrow when an
interaction exists.

We recomputed the coverage with the baseline row. Over the 24 alternative cells of the 30-cell grid the
A4b interval covers at 0.940 to 0.951 on average, and the lowest single cell is
0.920. At the reference cell it covers at 0.922 to 0.928, against 0.938 to
0.944 for A3b. The shortfall is small. We did not rerun the selection-aware
bootstrap interval with the row, and the paper says so.


### 4. Structure of the Introduction (p. 6)

> **Highlighted:** "Introduction"
>
> **Comment:** Would frame with note re crossover/agg n-of-1 design
> goals, then issue of crossover, then notes re: how addressed in
> trials focused on evaluating drug effect (incl or then idea of
> simulations to test concepts), then narrow to trials with
> predictive biomarker, maybe?

**Response.**

The proposed order is better, and the Introduction now follows it. It first
says what crossover and aggregated N-of-1 designs are for. It then names
carryover as the central threat, describes how trials of the average drug
effect deal with it, and narrows to the predictive biomarker, where no
published simulation tests the interaction under carryover. The later
paragraphs introduce the analyses as Part 1 and Part 2. We added no
references.


### 5. Components of carryover (p. 6, l. 197 to 198)

> **Anchored at:** "...does not stop at discontinuation. It decays as
> a function of the drug's half-life. Observations taken after
> discontinuation therefore still carry part of the treatment
> effect."
>
> **Comment:** Just one component; also lagged assessment/recall,
> accumulated positives (eg better sleep), etc

**Response.**

You are right that the paragraph treated carryover as purely pharmacological.
The carryover paragraph of the Introduction now names lagged assessment or
recall, accumulating benefits such as better sleep, and behavioral change as
further sources. It says that the exponential and Weibull forms are a reduced
description of all of them and not a pharmacokinetic model, and that longer
half-lives stand in for the non-pharmacological sources. The added statement
has no citation. We can add one if you know a suitable source.


### 6. "Both size and power" (p. 7, l. 235)

> **Highlighted:** "both size and power."
>
> **Comment:** ?

**Response.**

The phrase was unexplained at that point. The Introduction now defines size
(the rejection rate when there is no interaction, nominally 5 percent) and
power (the rate when there is one) before it describes the analyses. It also
says that the size problems come from the working covariance and not from
carryover, which costs only power. The phrase 'both size and power' no longer
appears in that form.


### 7. Schematic of the response components (p. 8, l. 291 to 292)

> **Highlighted:** "For each patient we draw a pre-treatment
> biomarker together with three latent response components. These
> are the drug-response component, the natural-history component,
> and the placebo-response component."
>
> **Comment:** maybe lead with conceptualization of response
> components and schematic like prior article then get to
> implementation?

**Response.**

We adopted the suggestion. A new figure opens the Simulation design section.
It shows the three response components for one patient on one Hybrid path over
the eight occasions, at the published parameter set and a half-life of 1 week.
Off-drug occasions are shaded and the drug-response mean without carryover is
dashed. The caption says that only means are shown and that the
biomarker-response correlation is not drawn. The figure shows one path and one
parameter set.


### 8. Table placement (p. 9)

> **Highlighted:** "Table"
>
> **Comment:** this doesn't seem to track what's been introduced in
> text...?

**Response.**

The table of scenario families now sits at the end of the grid section, after
every term in it is defined. The Aims point forward to it.


### 9. Hybrid-only setting (p. 9, l. 315)

> **Highlighted:** "setting is a Hybrid aggregated N-of-1 trial"
>
> **Comment:** looking at only the hybrid model may be a bit niche?
> How overwhelming/difficult is it to pull the other design options,
> incl standard cross over, through as well?

**Response.**

We agree that a Hybrid-only study is narrow. The Aims sentence now says that
three designs are compared and that the recommendation is made for the Hybrid
design. The base grid and the factorial grid already carried the crossover,
OL+BDC and Hybrid designs.

The new section 'Extension studies' adds the multiple crossover (item 24) and
varies the natural-history amplitude in all four designs (item 21). With the
baseline row, A4b exceeds A2b at $N = 70$, $c_{bm} = 0.45$ and a half-life of
1 week by +0.078 to +0.094 in Hybrid and by +0.076 to +0.134 in OL+BDC, across
amplitudes 0.5, 1 and 2. In the crossover the difference is -0.016 to +0.016,
and in the multiple crossover it is +0.010 to +0.032. The recommendation is
therefore stated by design: A4b for Hybrid and OL+BDC, and A2b for the
crossover and the multiple crossover.

We ran the scenario families (decay shape, half-life, serial correlation and
dropout) on the crossover and the multiple crossover, with the baseline row
and 500 trials per cell (112 cells). The paper reports them in a new
subsection of 'Extension studies', with Table 9.

The starting analysis A0b is liberal in the crossover, with null rejection
rates of 0.082 to 0.210. It is close to nominal in the multiple crossover. A2b
to A4b range from 0.030 to 0.080 over all null cells. In the alternative cells
A4b is close to A2b. The paired difference ranges from -0.010 to +0.024 in the
crossover and from -0.016 to +0.044 in the multiple crossover. The largest
gain is +0.044 (SE 0.012), in a half-life cell of the multiple crossover. The
recommendation by design is unchanged: A2b is the simpler choice for these two
designs, and A4b costs little. About 0.9 percent of the fits did not converge.

### 10. Second aim (p. 9)

> **Highlighted:** "second aim"
>
> **Comment:** I like this

**Response.**

Thank you. We kept the second aim, which is to find where an analysis does not
help, and gave it more prominence in the rewritten Aims.

## Reviewer 2 (`vhapughendrr`)

### 11. Uneven aims (p. 9)

> **Highlighted:** "A fourth aim"
>
> **Comment:** The aims seem very discordant in size, which is
> slightly disorienting; could eg this one actually be integrated
> into the others?

**Response.**

We agree that the aims were uneven. The Aims are now three: how each analysis
changes size and power, where an analysis does not help, and a recommended
analysis with its conditions. The commitment to report the evidence so that a
reader can check it moved to the closing paragraph of the Introduction, where
it states that every table is computed from stored simulation output.


### 12. Introducing the designs (p. 9, Section 2.2)

> **Anchored at:** "2.2 Trial designs. The three designs differ in
> how on-drug and off-drug occasions are arranged."
>
> **Comment:** I see they are here after all; should introduce in
> context of how they serve the overall stated goals

**Response.**

The Trial designs section now opens with the role of each design in the study.
The crossover is the conventional reference with the least
post-discontinuation information. OL+BDC has a single late discontinuation.
The Hybrid design has the most on and off transitions and so the most exposure
to carryover. The paragraph on the time from discontinuation to the first
off-drug occasion follows.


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

**Response.**

We agree, and we moved the starting analysis (A0b) to the supplement. The main
text keeps one finding: an analysis with a random intercept, a binary
indicator and no residual correlation rejects the null too often in this
setting. The specification table, the size figures and the three main-text
tables no longer carry A0b. The supplement defines it and gives its size
evidence (Table S1). We removed the isolation analyses that attributed the
excess to the missing residual correlation, and the comparison with the
analysis exactly as published, so the main text states the attribution without
that evidence.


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

**Response.**

We agree that two sections are clearer than five rungs. The paper now has Part
1, a correctly sized test (A1b and A2b), and Part 2, carryover in the analysis
(A3b and A4b). The words 'rung' and 'ladder' no longer appear in the
manuscript text.

On your second point, the results on a wrong half-life or decay shape now sit
in Part 2, in a subsection titled 'What a wrong half-life or decay shape
costs'. It reports the half-life and decay-shape cells of the scenario run.
The graded study (item 20) remains in the section 'Extension studies'. The
stress scenarios keep the serial-correlation and dropout families.

### 15. Side analysis (p. 15, Section 2.4.7)

> **Anchored at:** "2.4.7 Side analysis: selecting on the interaction
> model. The obvious alternative makes the same choice with the
> interaction term in the selection model..."
>
> **Comment:** I don't understand this yet...?

**Response.**

In plain terms, A4b tries several candidate half-lives and keeps the one that
fits best. The question is whether the model used for that choice should
include the interaction being tested. If it does, the choice can favor
half-lives that make the interaction look larger, and the test then rejects
too often. A4b therefore chooses the half-life on the model without the
interaction. The real-data routine of the package uses the other variant,
which is why we report it. The main text now has one short paragraph on this
without numbers. The size of the variant is in Table S2 of the supplement. We
did not add its coverage or calibration.


### 16. "A single true decay parameter" (p. 16, l. 524)

> **Highlighted:** "We attribute this to the data-generating
> process, which has a single true decay parameter."
>
> **Comment:** what does this mean

**Response.**

The passage concerned an earlier attempt to model carryover with extra terms
in which the biomarker interacts with a carryover variable. These terms gave
lower power than the plain binary indicator. The passage now says that the
off-drug effect decays at one rate shared by all patients, so a second
coefficient for the biomarker interacted with carryover adds only noise. It
labels this as our interpretation, which the simulation did not test directly.


### 17. Sample size for 80 percent power (p. 17)

> **Highlighted:** "total N that A4 needs for 80 percent power."
>
> **Comment:** I like this as a metric

**Response.**

Thank you. We kept the metric. It appears in the Abstract and in the
sample-size figure. We reran the sample-size study with the baseline row (135
cells of 500 trials). At a half-life of 1 week the total $N$ for 80 percent
power of A4b is 97, 173 and 388 in Hybrid and 123, 218 and 490 in OL+BDC, at
$c_{bm}$ of 0.4, 0.3 and 0.2. A2b needs 22 percent more in Hybrid and 24
percent more in OL+BDC. In the crossover the two are equal (115, 205 and 460).
Size at $N = 300$ and 600 is slightly liberal in the two designs with a
discontinuation phase. A4b is outside the band of 0.031 to 0.069 in 2 of 12
cells, with a highest rate of 0.092. The crossover stays inside the band.


### 18. Two brown points per panel (p. 22)

> **Anchored at:** the power-ladder figure, panels "1 Base grid, 2
> Misspecified decay, 3 Autocorrelation, 4 Dropout"
>
> **Comment:** why 2 brown points here and prior?

**Response.**

Both brown points are A4b. Each panel has two rows. The upper row is power.
The lower row is the paired change in power from the analysis to its left, so
the A4b point in the lower row is the change from A3b to A4b and not a second
A4b estimate. We labeled the rows 'Power' and 'Change from previous analysis'.
A dashed line and a bracket under the axis now mark Part 1 (A1b, A2b) and Part
2 (A3b, A4b), in families 1 to 4.


### 19. Misspecified decay; A4 against A2 (p. 22)

> **Anchored at:** the power-ladder figure
>
> **Comment:** So this seems highly discouraging w/r/t this being
> useful for misspecified decay shape, is that right? Is it worth
> increasing repititions to get smaller error bars (this is SE not SD
> right?)? Should we should the A4 compared to the A2 instead of A3,
> since that's what matters most - is it better vs worse vs no diff
> comparepd to not including the term?

**Response.**

*Is it discouraging?* In the misspecified-decay family, A2b, A3b and A4b have
the same power within Monte Carlo error. A wrong decay shape costs A4b nothing
relative to ignoring carryover, and the gain from modeling it is small at the
half-lives tested. The low absolute power (about 0.2) is mainly because this
family uses a smaller interaction than the base grid. In the graded study the
gain of A4b over A2b is present in every cell (+0.054 to +0.142) and is larger
where carryover is long.

*Error bars.* The bars are 2 times the Monte Carlo standard error of the
estimated rejection rate, which is an uncertainty about the simulated power
and not a spread of the data. With 500 replicates it is at most 0.022. We did
not raise the replicates. The paired standard error of A4b minus A2b is 0.014
to 0.018 per cell in the graded study, so a single cell cannot resolve a
difference of a few points. The pooled estimates can, and the text says so.

*A4b against A2b.* We agree that this is the comparison that matters. The
figure now shows A4b minus A2b in the change row as a gray diamond, in
addition to the step from A3b.


### 20. Fixed scenarios versus families (p. 22)

> **Anchored at:** the power-ladder figure
>
> **Comment:** how are the scenarios fixed? wouldn't they be entire
> families of results, ie, you'd have a line for each model to see how
> its power changes as a function of the degree of mismatch, or
> something?

**Response.**

We agree that families of results are better than fixed points. The graded
study varies the mismatch on a grid for the Hybrid and OL+BDC designs at $N =
70$ and $c_{bm} = 0.45$. The true half-life is 1 week and A3b is fitted at
half-lives of 0.1 to 8 weeks. The true decay is also Weibull with shape 0.25
to 4, analyzed as exponential. It is reported in 'Extension studies' with a
figure of power against the degree of mismatch.

A3b matches A2b at an analysis half-life of 0.1 week (difference +0.000). Its
gain over A2b at the true half-life is +0.084 (SE 0.015) in Hybrid and +0.159
(0.018) in OL+BDC. The gain rises to +0.154 and +0.233 at 4 weeks, and we did
not examine why. A3b is never below A2b. A4b exceeds A2b in every cell, by
+0.094 to +0.122 (Hybrid) and +0.090 to +0.142 (OL+BDC) on the half-life axis,
and by +0.060 to +0.126 and +0.054 to +0.140 on the shape axis. One null cell
is high (A2b, OL+BDC, A3b half-life 4 weeks: 0.084, about 3.5 Monte Carlo
standard errors above 0.05).


### 21. Varying the time-varying component (p. 25)

> **Anchored at:** the power table for the three designs at
> $N = 35$
>
> **Comment:** Note to myself to consider whether it makes sense to
> vary the time-varying component here, since it ?presumably affects
> the relative value of the CO vs hybrid designs (along with biased
> carryover)

**Response.**

We agree that the natural-history component should affect the comparison of
designs. The natural-history study scales its amplitude by 0.5, 1 and 2 in the
four designs, at $N = 70$, $c_{bm} = 0.45$ and a half-life of 1 week. The
power of A2b changes by at most 0.046 within a design across the amplitudes.
The designs rank as the multiple crossover, the crossover, Hybrid and OL+BDC
at amplitudes 0.5 and 1. At amplitude 2 Hybrid (0.684) and the crossover
(0.666) exchange places. A4b minus A2b is +0.078 to +0.094 in Hybrid, +0.076
to +0.134 in OL+BDC and -0.016 to +0.032 in the crossover and the multiple
crossover. The null rejection rates of A1b to A4b range from 0.014 to 0.062.


### 22. Reliability in Figure 4 (p. 26)

> **Anchored at:** Figure 4 (power across half-lives at
> $c_{bm} = 0.45$)
>
> **Comment:** as much as I love this format it doesn't have an
> indication of reliability of these numbers, is there a way we
> shoudl add that?

**Response.**

The captions of both power figures now say that each value is a rejection rate
from 500 replicates. They give the Monte Carlo standard error $\sqrt{p(1 -
p)/500}$ with its bound of 0.022, and they point to the reference-cell table.
We drew no intervals on the figures, which would crowd them.


### 23. Reliability in a later table (p. 26)

> **Comment:** actually this is in the later table yes?

**Response.**

Only in part. The reference-cell table gives the standard error for one cell
only (Hybrid, $N = 70$, $c_{bm} = 0.45$). The other cells have no printed
standard error. Each is a rejection rate from 500 replicates, so its standard
error follows from the rate itself, and the captions now give the formula and
the 0.022 bound.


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

**Response.**

We support adding the multiple crossover, and it is in the base-grid cells. It
has 8 occasions 2.5 weeks apart, blinding throughout and expectancy weights of
one half. It has two fixed paths: drug on occasions 1, 2, 5 and 6 (path A),
and on occasions 3, 4, 7 and 8 (path B). The order of drug and placebo is
therefore not randomized independently within each cycle, as you described.
That version has four paths. We have now run it on the same cells (500 trials
each, baseline row, 2026-12-10). The null rejection rates of A1b to A4b range
from 0.042 to 0.070. At a half-life of 1 week and $c_{bm} = 0.45$, A4b exceeds
A2b by +0.004 (SE 0.007) at $N = 70$ and by -0.002 (0.009) at $N = 35$. At
half-lives of 0 and 0.5 week the difference ranges from -0.010 to +0.010. The
gain from the carryover adjustment is therefore not distinguishable from zero
in the four-path design, and is smaller than in the two-path design
(+0.022 and +0.028). We now report both in the paper. Do you want the
four-path design to replace the two-path one in the main text?

With the baseline row (10 cells of 500 trials), the null rejection rates of
A1b to A4b range from 0.038 to 0.056. At a half-life of 1 week and $c_{bm} =
0.45$, A4b exceeds A2b by +0.022 (SE 0.009) at $N = 70$ and by +0.028 (0.011)
at $N = 35$. The values for A3b are +0.022 (0.008) and +0.030 (0.010). At
half-lives of 0 and 0.5 week the difference of A4b from A2b is -0.010 to
+0.008. The carryover adjustment gains less here than in Hybrid (+0.082, SE
0.016, at the same cell). The scenario families on this design are reported
under item 9.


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

**Response.**

We agree that dropout that depends on the response is the case most likely to
bias the interaction test. We ran the mechanism of the earlier paper's
censoring code, in which the hazard at an occasion rises with the worsening
observed at the previous occasion. Dropout is monotone and patient-level, at
10, 20 and 30 percent, in the Hybrid design at a half-life of 0.5 week and $N
= 35$ and 70. The mechanism depends on an observed outcome, so it is missing
at random given the data. A4b minus A2b ranges from -0.002 to +0.022, and A3b
minus A2b from -0.004 to +0.034, across the six alternative cells. The power
of A2b at $N = 70$ falls from 0.786 at 10 percent to 0.747 at 30 percent. The
null rejection rates of A2b to A4b range from 0.042 to 0.070.

We also ran your two block-dependent cases with the same cells and the
baseline row: responders leave in placebo blocks, and non-responders leave in
drug blocks. The hazard depends on the previous outcome in one kind of block
and is flat in the other, at one logit unit per standard deviation. Both are
missing at random. With responders leaving in placebo blocks, A4b minus A2b
ranges from -0.006 to +0.018 and A3b minus A2b from +0.016 to +0.022, with
null rejection rates of 0.028 to 0.058 for A1b to A4b. With non-responders
leaving in drug blocks, A4b minus A2b ranges from -0.010 to +0.036 and A3b
minus A2b from +0.004 to +0.050, with null rates of 0.034 to 0.066. A0b
rejects up to 0.088 under the null. These are differences of rates from the
same trials without paired standard errors, and one rate has a standard error
of up to 0.022.

We did not simulate dropout that depends on the current, unobserved outcome.
We ran one strength and the Hybrid design only. We use the term 'dropout' for
what the earlier paper called censoring.

## What this document does not cover

It does not respond to line edits that you may have made on other drafts.

We rechecked the following numbers against the stored results on 2026-12-09:
the natural-history, graded, multiple-crossover and response-dependent dropout
results of items 9, 19, 20, 21, 24 and 25 (from the extension summaries), the
coverage values of item 3, and the scenario-family results of item 9 (from
the stored fits of the new run). We did not recheck the sample sizes of item
17 or the block-dependent dropout results of item 25 (run in a separate
software package) against the stored output. The statements about what the
revised manuscript contains were checked against its text. The rendered
pages have not been read. The derived summaries of the paper
(`two-page-summary.md` and `summary.Rmd`) still describe the earlier
five-rung structure.
