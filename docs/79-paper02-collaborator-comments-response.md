---
geometry: margin=1in
header-includes:
  - \usepackage{fancyvrb}
  - \AtBeginDocument{\fvset{fontsize=\footnotesize}}
---

# Paper 02: Collaborator Comments on the 2026-11-18 Draft and Authors' Responses {.unlisted .unnumbered}
*2026-12-02 10:05 PST (status of changes last updated 2026-12-09 07:30 PST)*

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
starts. This document was first written before any manuscript
change; the status lines were added after the first revision phase and
are updated as work proceeds.

**Manuscript status.** The last column of the summary table, and a
status line under each item, record what has been done in
`report.Rmd`, `supplement.Rmd` and script 37. Phase 1 is committed
(`dbf7a216d`). The restructuring and the items that depend on it are
were made in the working tree on 2026-12-02 and committed later (see the
update of 2026-12-09 below). The remaining items
are listed under "What was not made or not addressed".

**Status key.** *Addressed*: the current text answers the comment.
*Partly addressed*: the current text answers part of it. *Agreed*:
the change is accepted and not yet made. *Decision needed*: a
proposal for the authors. *Noted*: a note the reviewer addressed to
themself, or an endorsement.

## Summary of responses

| No. | Page | Reviewer | Topic | Response | Manuscript |
|---|---|---|---|---|---|
| 1 | 5 | 1 | Abstract needs rewriting | Agreed | Made |
| 2 | 5 | 1 | Biomarker validation is one use of aggregated N-of-1 trials | Agreed | Made |
| 3 | 5 | 1 | Standard error too small under the alternative | Agreed | Made |
| 4 | 6 | 1 | Restructure the Introduction | Agreed | Made |
| 5 | 6 | 1 | Carryover has non-pharmacological components | Agreed | Made |
| 6 | 7 | 1 | "Both size and power" | Agreed | Made |
| 7 | 8 | 1 | Lead with a schematic of the response components | Agreed | Made |
| 8 | 9 | 1 | Table does not track the text | Agreed | Made |
| 9 | 9 | 1 | Hybrid-only setting is narrow | Answered (2026-12-08): A4 for Hybrid and OL+BDC, A2 for CO and the multiple crossover | Partly made; families 2 to 4 not run on the crossover designs; family S removed |
| 10 | 9 | 1 | Second aim | Noted | No change needed |
| 11 | 9 | 2 | Aims are uneven in size | Agreed | Made |
| 12 | 9 | 2 | Introduce the designs by the goals they serve | Agreed | Made |
| 13 | 13 | 2 | Drop Rung 0 or move it to the supplement | Agreed (2026-12-02) | Made |
| 14 | 13 | 2 | Replace the rungs with two sections | Agreed (2026-12-02); placement of the misspecified-decay results open | Partly made |
| 15 | 15 | 2 | Side analysis is unclear | Partly addressed | Made |
| 16 | 16 | 2 | "Single true decay parameter" | Agreed | Made |
| 17 | 17 | 2 | Sample size for 80 percent power as a metric | Noted | No change needed |
| 18 | 22 | 2 | Two brown points per panel | Agreed | Partly made |
| 19 | 22 | 2 | Misspecified decay results; compare A4 with A2 | Answered (2026-12-08) | Partly made; replicates not increased |
| 20 | 22 | 2 | Scenarios should be families, not fixed points | Answered (2026-12-08); graded grid run | Made |
| 21 | 25 | 2 | Vary the time-varying component | Answered (2026-12-08); amplitude varied | Made |
| 22 | 26 | 2 | Figure 4 shows no reliability | Agreed | Made |
| 23 | 26 | 2 | Reliability is in a later table | Agreed | Made |
| 24 | 28 | 2 | Four designs, including a multiple crossover | Answered (2026-12-08); base grid run | Made for the base grid |
| 25 | 31 | 2 | Dropout that depends on the response profile | Answered (2026-12-08); previous-outcome rule run in the main driver, two block-dependent rules run in gxn1 | Made, at one strength and in Hybrid |

The numbering below follows the page order of the draft. The five
decisions are collected in the last section. Decision 2 (items 13 and
14) was adopted on 2026-12-02. Decisions 1, 3, 4 and 5 were carried out on
2026-12-08, in the form described under items 9, 20, 25 and 21. The
updates under items 9, 14, 19, 20, 21, 24 and 25 give the numbers. They
come from the fits with the baseline row (script 79), which the paper
uses.

**Update (2026-12-09).** Paper 02 now uses only the analyses fitted with
the baseline row (A0b to A4b), in every table, figure and sentence. The
change is committed (`a9433a254`). The changes made on 2026-12-02 that
this document lists as 'not committed' were committed in the commits
from 2026-12-07 to 2026-12-09. That is inferred from the history of
`report.Rmd`, and each status line below keeps its original date. The
sample-size study, the coverage and the size-adjusted power were rerun
with the row. Family S, parameter set 2, the isolation analyses, the
2,000-replicate size cells, per-occasion dropout and the selection-aware
bootstrap interval were removed from the paper. The supplement now has
Tables S1 to S9. The updates dated 2026-12-09 below give the effect on
each item.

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

**Status (2026-12-02 10:49 PST).**
**Change made, not committed.** Phase 1 changed the first
sentence of the Background (commit `dbf7a216d`). The restructuring then
rewrote the Methods paragraph around the four analyses in two parts,
labeled the Results sentence's first analysis as the starting analysis
(A0), and replaced the standard-error sentence (item 3). Every inline
computed value in the Abstract is unchanged. **Limits.** The Abstract
was changed by editing sentences, not rewritten from a blank page; its
Conclusions paragraph is otherwise as before. The changed Abstract has
not been read by a second person.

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

**Status (2026-12-02 10:42 PST).**
**Change made (commit `dbf7a216d`).** The Abstract's Background now reads:
"Aggregated N-of-1 trials pool repeated within-patient on/off
contrasts, chiefly to estimate treatment effects. They can also test
whether a baseline biomarker modifies the effect. Drug carryover
attenuates that biomarker-by-treatment interaction." The Introduction
no longer opens with the biomarker estimand; it states the purpose of
the designs first.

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

**Status (2026-12-02 10:49 PST).**
**Change made, not committed.** The sentence now reads: "Its
$p$-value is reliable. A confidence interval built from its standard
error is too narrow when an interaction exists, so A4 should be used
for the test and not for an interval." The Discussion's wording on the
standard error was not changed.

**Update (2026-12-09).** Coverage was recomputed from the stored
per-replicate fits with the baseline row (script 85). In the 30-cell
grid the A4 interval covers at 0.940 to 0.951 on average, and the
lowest single cell is 0.920. At the reference cell it covers at 0.922
to 0.928, against 0.938 to 0.944 for A3. The shortfall is small. The
Abstract says that the interval covered at about 0.940 and still asks
the reader to keep the shortfall in mind. The selection-aware
bootstrap interval was not rerun with the row, and the paper says so.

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

**Status (2026-12-02 10:49 PST).**
**Change made.** The first four paragraphs were reordered in
commit `dbf7a216d`. The later paragraphs, which introduced the
analyses, were rewritten after the restructuring (not committed). They
now describe Part 1 and Part 2, and they no longer use "rung" or
"ladder". The cited literature is unchanged, and no reference was
added.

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

**Status (2026-12-02 10:42 PST).**
**Change made (commit `dbf7a216d`).** The carryover paragraph of the
Introduction now names lagged assessment or recall, accumulating
benefits such as better sleep, and behavioral change as further
sources. It states that half-lives above the pharmacological range are
read as behavioral scenarios. **Limit.** The added statement is not
supported by a citation.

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

**Status (2026-12-02 10:49 PST).**
**Change made, not committed.** The Introduction now defines
size (the rejection rate when there is no interaction, nominally 5
percent) and power (the rate when there is one) before the analyses
are described. It states that the size problems belong to the working
covariance and not to carryover, which costs only power. The phrase
"both size and power" no longer appears in that form.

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

**Status (2026-12-02 10:42 PST).**
**Change made (commit `dbf7a216d`).** A new figure opens the Simulation design
section. It shows the three response components for one patient on
Hybrid path A over the eight occasions, at the published parameter
set and a half-life of 1 week, with off-drug occasions shaded and the
drug-response mean without carryover dashed. It is computed by a new
script (`analysis/scripts/carryover-sensitivity/57-response-components-
schematic.R`) from the means function of the implementation that the
simulations use. The caption states that only means are shown and that
the biomarker-response correlation is not drawn. **Limits.** It shows
one path and one parameter set. The figure file was inspected, but the
rendered page was not.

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

**Status (2026-12-02 10:42 PST).**
**Change made (commit `dbf7a216d`).** The scenario-family table now sits at the
end of the grid section, after every term in it is defined. The Aims
point forward to it.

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

**Status (2026-12-02 10:42 PST).**
**Change made (commit `dbf7a216d`).** The Aims sentence now says that three
designs are compared and that the recommendation is made for the
Hybrid design. **Not addressed.** The scenario families and the
supplementary study were not extended to the crossover and OL+BDC
designs; that depends on decision 1 (item 24).

**Update (2026-12-08).** The manuscript has a new Results section,
'Extension studies'. It adds the multiple crossover to the base-grid
cells and varies the natural-history amplitude in all four designs. With
the baseline row, A4 exceeds A2 at $N = 70$, $c_{bm} = 0.45$ and a
half-life of 1 week by +0.078 to +0.094 in Hybrid and by +0.076 to
+0.134 in OL+BDC, across amplitudes 0.5, 1 and 2. In the crossover the
difference is -0.016 to +0.016. In the multiple crossover it is +0.010
to +0.032. The recommendation is therefore stated by design: A4 for
Hybrid and OL+BDC, and A2 for the crossover and the multiple crossover.
**Not done.** The scenario families 2 to 5 and S were not run on the
crossover and multiple crossover designs. The graded study covers
Hybrid and OL+BDC only.

**Update (2026-12-09).** Family S and the parameter-set-2 study were
removed from the paper, so they no longer belong to this item. Family 5
(patient slope variance) was removed on 2026-12-08. Families 2 to 4
remain, and they were not run on the crossover or the multiple
crossover.

### 10. Second aim (p. 9)

> **Highlighted:** "second aim"
>
> **Comment:** I like this

**Response (Noted).** The second aim (to find where a rung does not
help) will be kept and given more prominence in the restructured
Aims (item 11).

**Status (2026-12-02 10:42 PST).**
**No change needed.** The second aim is kept. It is
strengthened in the rewrite of the Aims (`docs/80`, WP6).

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

**Status (2026-12-02 10:49 PST).**
**Change made, not committed.** The Aims are now three: how each
analysis changes size and power, where an analysis does not help, and
a recommended analysis with its conditions. The commitment to report
the evidence so that a reader can check it moved to the closing
paragraph of the Introduction, where it states that every table is
computed from stored simulation output.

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

**Status (2026-12-02 10:42 PST).**
**Change made (commit `dbf7a216d`).** The Trial designs section now opens
with the role of each design in the study, and the paragraph on the
time from discontinuation to the first off-drug occasion was moved up
to follow it.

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

**Status (2026-12-02 10:49 PST).**
**Change made, not committed.** A0 is out of the main text's
analysis sequence. In the main text:

- The specification table lists A1 to A4 with a Part column. The Rung
  0 subsection of the Methods was removed.
- A short paragraph at the start of the Part 1 results states the
  finding: the starting analysis is liberal, the isolation analyses
  attribute this to the missing residual correlation, and A1 is then
  conservative.
- The table of paired increments no longer has the A0 to A1 step.
- The size and calibration figures were regenerated without A0 (script
  37 with the new opt-in switch `LADDER_DROP_A0=1`). The CSV outputs
  were compared with the tracked ones and are identical.

In the supplement, the first section is now "The starting analysis
(A0)". It holds the definition, the size evidence, the isolation
analyses, the comparison with the analysis exactly as published, and
the baseline-row finding, with Tables S1 and S2.

A0 was also removed from the three main-text tables that carried it
(reference cell, dropout, scoreboard); the dropout caption points to the
supplement.

**Not done.** The size-adjusted power comparison, the sensitivity
section, the Discussion and the first Conclusion still state A0 results
in the main text; these are short comparative statements, kept on
purpose because they are the finding that motivates Part 1. The supplement has no
A0-inclusive size figure; A0 size is in Table S1 and the tables of the
scenario families. The two derived summaries
(`two-page-summary.md`, `summary.Rmd` and its template) still describe
the five-rung ladder.

**Update (2026-12-09).** The supplement no longer holds the isolation
analyses, the comparison with the analysis exactly as published, or the
baseline-row finding for A0. The A0 size evidence is in Table S1. The
main text says that A0 has no residual correlation and that its test is
liberal. It no longer has the isolation evidence for the attribution
of the excess to the missing residual correlation. `summary.Rmd` does
not knit with the current shared data file and was not converted.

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

**Status (2026-12-02 10:49 PST).**
**Change made, not committed.** The five rungs are replaced by
Part 1 (a correctly sized test: A1, A2) and Part 2 (carryover in the
analysis: A3, A4). This applies to the Abstract, Introduction, Aims,
Methods headings, Results headings, Discussion, Conclusions and
Glossary. The words "rung" and "ladder" no longer appear in the
manuscript text, apart from names of scripts, files and chunk labels.
The rendered manuscript has no undefined references.

**Not done.**

- The misspecified half-life and decay-shape results stay under
  "Stress scenarios". I had proposed moving them into Part 2, since the
  reviewer's second section includes the cost of guessing wrong. This
  was not done, and needs your decision.
- The Part 1 results have one subsection (A2). The A1 results are
  carried by the opening paragraphs of Part 1.
- Chunk labels, figure file names and script names still contain
  "ladder" (for example `02-ladder-fig1-size`). They are visible only in
  the Reproducibility section.
- Other documents that use the old wording were found but not
  edited: `two-page-summary.md`, `summary.Rmd`, `summary-template.Rmd`.
  The two referee reports and the split plan are dated records and
  were left alone.

**Update (2026-12-08).** No change. The graded study (item 20) is
reported in the new Results section 'Extension studies', not in Part 2.
The fixed-point misspecified-decay results are still under 'Stress
scenarios'. The decision is open. Either the fixed points move into
Part 2 next to the graded figure, or they stay. The graded study covers
two designs, so replacing the fixed points would lose the crossover.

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

**Status (2026-12-02 10:55 PST).**
**Change made, not committed.** The side analysis in the main text is one short paragraph without numbers. Its size contrast, a range over families, moved to the supplement with the other A4 material. **Not done.** The standard-error calibration remark for the variant was moved with it; its underlying table was not added.

**Update (2026-12-09).** The size of the variant is in Table S2 of the
supplement (renumbered from S4). The coverage and calibration of the
variant were not added.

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

**Status (2026-12-02 10:42 PST).**
**Change made (commit `dbf7a216d`).** The passage was rewritten. It now says
that the off-drug effect decays at one rate shared by all patients, so
a second coefficient for the biomarker interacted with carryover adds
only noise, and it labels this as our interpretation, which the
simulation did not test directly.

### 17. Sample size for 80 percent power (p. 17)

> **Highlighted:** "total N that A4 needs for 80 percent power."
>
> **Comment:** I like this as a metric

**Response (Noted).** The metric will be kept. It now appears in the
Abstract and in the sample-size figure, which shows power against
total $N$ for A4 and A2 by design and half-life with fitted probit
curves. If the paper is restructured (item 14), we propose making it
the headline summary of each design.

**Status (2026-12-02 10:42 PST).**
**No change needed.** The metric stays. Its use as the
headline summary by design depends on the restructuring (`docs/80`).

**Update (2026-12-09).** The sample-size study was rerun with the
baseline row (simrun job 82, 135 cells of 500 trials, parameter set 1)
and is reported for A4 and A2 only. At a half-life of 1 week the total
$N$ for 80 percent power of A4 is 97, 173 and 388 in Hybrid and 123,
218 and 490 in OL+BDC at $c_{bm}$ of 0.4, 0.3 and 0.2. A2 needs 22
percent more in Hybrid and 24 percent more in OL+BDC. In the crossover
the two are equal (115, 205 and 460). The null size at $N = 300$ and
600 (500 replicates, 12 cells per analysis) is slightly liberal in the
two designs with a discontinuation phase. A4 is outside the band of
0.031 to 0.069 in 2 of 12 cells, with a highest rate of 0.092 (OL+BDC,
$N = 600$, half-life 1 week). A2 and A3 are outside it in 4 of 12 cells
each. The crossover stays inside the band.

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

**Status (2026-12-02 10:55 PST).**
**Change made, not committed.** The change row of the power figure is labeled 'Change from previous analysis' (it said 'rung'). The size and power figures carry a dashed line between Part 1 (A1, A2) and Part 2 (A3, A4) with the words 'Part 1' and 'Part 2' above or below each side, in families 1 to 4. I viewed the size, power and calibration figures after the last regeneration. **Not done.** The grouping is not a bracket under the axis.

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

**Status (2026-12-02 10:55 PST).**
**Partly made, not committed.** A paired A4 minus A2 step was added to script 37 (optional step G6>G10), is drawn as a gray diamond in the change row of the power figure (families 1 to 4), and the Part 2 results report it: +0.022 (paired SE 0.013) in the base grid, -0.002 to +0.022 across families 1 to 4. **Not done.** The number of replicates was not increased. The sentence concluding that Part 2 buys little power at the reference alternatives is my reading of that contrast, not yet checked against the A3 gain reported earlier.

**Update (2026-12-08).** The A4 minus A2 contrast is drawn in the
figure (commit `5bb309af9`). The replicate increase was not made for
families 1 to 4. In the graded study (500 trials per cell, with the
baseline row) the paired SE of A4 minus A2 is 0.014 to 0.018 per cell,
and A4 exceeds A2 in every cell (+0.054 to +0.142). The Part 2 text on
the misspecified-decay family has not been rechecked against these
values.

**Update (2026-12-09).** The figures of families 1 to 4 and the
paired contrasts come from the fits with the row. The values quoted in
the status line of 2026-12-02 above (+0.022 and -0.002 to +0.022) were
not rechecked against them here. The replicates were not increased.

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

**Status (2026-12-02 11:06 PST).**
**Superseded by the update of 2026-12-08 below (status as of 2026-12-02): simulation submitted, results pending.** Study `graded` of `58-run-reviewer-extensions.R` (decision 3) is queued or running as zeus job 81, 500 replicates per cell, A1 to A4 on the same trials. The manuscript has a TBD paragraph at the start of the Limitations section and no results from this study. The driver was smoke-tested locally with 2 replicates per cell (all fits converged); no production result has been inspected.

**Update (2026-12-08).** **Change made.** The graded study (script
58, `graded`) was refitted with the baseline row (script 79, 48 cells,
500 trials each) and is reported in the manuscript with a new figure
(script 82, `02-graded-misspecification`). It covers Hybrid and OL+BDC
at $N = 70$ and $c_{bm} = 0.45$. The true half-life is 1 week. A3 is
fitted at half-lives of 0.1 to 8 weeks. The true decay is also Weibull
with shape 0.25 to 4, against an exponential analysis. Results with the
row: A3 matches A2 at 0.1 week (difference +0.000). Its gain over A2 at
the true half-life is +0.084 (SE 0.015) in Hybrid and +0.159 (0.018) in
OL+BDC. The gain rises to +0.154 and +0.233 at 4 weeks. We did not
examine why A3 gains more above the true half-life. A3 is never below
A2. A4 exceeds A2 in every cell. The gain is +0.094 to +0.122 (Hybrid)
and +0.090 to +0.142 (OL+BDC) on the half-life axis. It is +0.060 to
+0.126 and +0.054 to +0.140 on the shape axis. One null cell is high
(A2, OL+BDC, A3 half-life 4 weeks: 0.084, about 3.5 Monte Carlo
standard errors above 0.05). The earlier run without the row (zeus job
81, 2026-12-02) is not used in the paper. It showed the gain of A3
peaking at the true half-life, so the two versions differ in shape.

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

**Status (2026-12-02 11:06 PST).**
**Superseded by the update of 2026-12-08 below (status as of 2026-12-02): simulation submitted, results pending.** Study `nathist` of `58-run-reviewer-extensions.R` (decision 5) is queued or running as mercury job 59, 500 replicates per cell, A1 to A4 on the same trials. The manuscript has a TBD paragraph at the start of the Limitations section and no results from this study. The driver was smoke-tested locally with 2 replicates per cell (all fits converged); no production result has been inspected.

**Update (2026-12-08).** **Change made.** The natural-history study
was refitted with the row (script 79) and is reported in the manuscript.
The amplitude is scaled by 0.5, 1 and 2 in the four designs, at
$N = 70$, $c_{bm} = 0.45$ and a half-life of 1 week. The power of A2
changes by at most 0.046 within a design across the amplitudes. The
designs rank as the multiple crossover, the crossover, Hybrid and OL+BDC
at amplitudes 0.5 and 1. At amplitude 2 Hybrid (0.684) and the crossover
(0.666) exchange places. A4 minus A2 is +0.078 to +0.094 in Hybrid,
+0.076 to +0.134 in OL+BDC and -0.016 to +0.032 in the crossover and
multiple crossover. The null rejection rates of A1 to A4 range from
0.014 to 0.062.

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

**Status (2026-12-02 10:42 PST).**
**Change made (commit `dbf7a216d`).** The captions of both power figures
(Figures 3 and 4 of the 2026-11-18 draft) now state that each value
is a rejection rate from 500 replicates, give the Monte Carlo standard
error $\sqrt{p(1 - p)/500}$ and its bound of 0.022, and point to the
reference-cell table. **Limit.** No intervals were drawn on the
figures.

### 23. Reliability in a later table (p. 26)

> **Comment:** actually this is in the later table yes?

**Response (Agreed).** Only in part. The table that follows (Table
`tab-ref-cell`, the reference cell) reports the Monte Carlo standard
error, but for one cell only (Hybrid, $N = 70$, $c_{bm} = 0.45$).
The other cells of Figures 3 and 4 have no printed standard error.
Since each is a rejection rate from 500 replicates, its standard
error follows from the rate itself, $\sqrt{p(1 - p)/500}$, and the
caption in item 22 will give that formula and the 0.022 bound.

**Status (2026-12-02 10:42 PST).**
**Change made (commit `dbf7a216d`).** The same caption change as item 22. The
statement in the first version of this document, that a later table
gives the standard error of every cell, was wrong and was corrected;
the table covers one cell.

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

**Status (2026-12-02 11:06 PST).**
**Superseded by the update of 2026-12-08 below (status as of 2026-12-02): simulation submitted, results pending.** Study `mco` of `58-run-reviewer-extensions.R` (decision 1) is queued or running as zeus job 80, 500 replicates per cell, A1 to A4 on the same trials. The manuscript has a TBD paragraph at the start of the Limitations section and no results from this study. The driver was smoke-tested locally with 2 replicates per cell (all fits converged); no production result has been inspected. The scenario families (items 9, 24) are not repeated on the fourth design; only the base grid.

**Update (2026-12-08).** **Change made for the base-grid cells.** The
multiple crossover has 8 occasions 2.5 weeks apart, blinding throughout
and expectancy weights of one half. It has two fixed paths: drug on
occasions 1, 2, 5 and 6 (path A), and on occasions 3, 4, 7 and 8
(path B). The order of drug and placebo is therefore not randomized
independently within each cycle, as the reviewer described. That version
has four paths and was not run. Results with the row (script 79, 10
cells, 500 trials each): the null rejection rates of A1 to A4 range from
0.038 to 0.056. At a half-life of 1 week and $c_{bm} = 0.45$, A4 exceeds
A2 by +0.022 (SE 0.009) at $N = 70$ and by +0.028 (0.011) at $N = 35$.
The values for A3 are +0.022 (0.008) and +0.030 (0.010). At half-lives of
0 and 0.5 week the difference of A4 from A2 is -0.010 to +0.008. The
carryover adjustment gains less here than in Hybrid (+0.082, SE 0.016, at
the same cell). **Not done.** The scenario families were not repeated on
this design, and the four-path version was not run.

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

**Response (Decision adopted 2026-12-08; text of 2026-12-02).** The current dropout mechanisms are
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

**Status (2026-12-02 11:06 PST).**
**Superseded by the update of 2026-12-08 below (status as of 2026-12-02): simulation submitted, results pending.** Study `dropout` of `58-run-reviewer-extensions.R` (decision 4) is queued or running as mercury job 58, 500 replicates per cell, A1 to A4 on the same trials. The manuscript has a TBD paragraph at the start of the Limitations section and no results from this study. The driver was smoke-tested locally with 2 replicates per cell (all fits converged); no production result has been inspected. Only the existing-rule variant (dropout depends on the previous outcome) is run; the block-dependent variant is not.

**Update (2026-12-08).** **Change made for the existing rule.** The
dropout study was refitted with the row (script 79, 12 cells, 500 trials
each). The hazard at an occasion rises with the worsening observed at
the previous occasion (`censordata()` in rank form; mechanism `RESP` of
`apply_dropout()`). Dropout is monotone and patient-level, at 10, 20 and
30 percent, in the Hybrid design at a half-life of 0.5 week and
$N = 35$ and 70. The mechanism depends on an observed outcome, so it is
missing at random given the data. A4 minus A2 ranges from -0.002 to
+0.022, and A3 minus A2 from -0.004 to +0.034, across the six
alternative cells. The power of A2 at $N = 70$ falls from 0.786 at 10
percent to 0.747 at 30 percent. The null rejection rates of A2 to A4
range from 0.042 to 0.070. **Update (2026-12-08, later).** **Change made for the block-dependent
cases.** Two variants were run in gxn1 (script 08 of that repository,
presets `responders_off` and `nonresponders_on`) with the same 12 cells,
500 trials each and the analyses with the baseline row: responders leave
in placebo blocks, and non-responders leave in drug blocks. The hazard
depends on the previous outcome in one kind of block and is flat in the
other, at one logit unit per standard deviation. Both are missing at
random. With responders leaving in placebo blocks, A4 minus A2 ranges
from -0.006 to +0.018 and A3 minus A2 from +0.016 to +0.022, with null
rejection rates of 0.028 to 0.058 for A1 to A4. With non-responders
leaving in drug blocks, A4 minus A2 ranges from -0.010 to +0.036 and
A3 minus A2 from +0.004 to +0.050, with null rates of 0.034 to 0.066. A0
rejects up to 0.088 under the null. These are differences of rates from
the same trials without paired standard errors, and one rate has a
standard error of up to 0.022. The manuscript reports both variants in
its dropout subsection, with a table. **Not done.** Dropout that depends
on the current, unobserved outcome was not simulated. Only one strength
and the Hybrid design were run. The gxn1 cells are not paired with the
stored paper 02 cells. The `censordata()` patterns of the original
publication were not run with the baseline row for this item.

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

**Update (2026-12-08).** Decisions 1, 3, 4 and 5 were carried out as
follows. Decision 1 added the multiple crossover to the base-grid cells
only (item 24). Decision 3 ran the graded grid on Hybrid and OL+BDC
(item 20). Decision 4 ran the existing mechanism and two block-dependent variants
(item 25). Decision
5 ran a three-level amplitude in all four designs (item 21).

The remaining items (1 to 8, 10 to 12, 15 to 19, 22, 23) are text,
figure and caption changes that do not depend on new simulation,
except the optional replicate increase in item 19. They can proceed
once decision 2 is made, since it sets the section structure.

## What was changed

**Committed (`dbf7a216d`, 2026-12-02).**

- Abstract, first sentence (items 1 and 2).
- Introduction: first four paragraphs reordered (item 4); carryover
  sources named (item 5); the estimand moved to the narrowing
  paragraph (item 2).
- New figure of the response components and its script,
  `57-response-components-schematic.R` (item 7).
- Scenario-family table moved to the end of the grid section (item 8).
- Aims sentence on the setting corrected (item 9, agreed part).
- Trial designs section opened by the role of each design (item 12).
- Decay-parameter passage rewritten (item 16).
- Captions of the two power figures extended with the Monte Carlo
  standard error (items 22 and 23).

**Made, not committed (2026-12-02 10:49 PST).** The two-part restructuring
(items 13 and 14), with the items that depended on it.

- Methods: overview of the four analyses and two parts, "Part 1" and
  "Part 2" headings, the specification table without A0, and the Rung 0
  text removed.
- Results: new opening, "The four analyses at a glance", "Part 1: a
  correctly sized test" and "Part 2: carryover in the analysis"; the
  A0 evidence block removed; the increments table without the A0 step.
- Introduction and Aims rewritten for the two parts (items 4 in part,
  6 and 11). Abstract rewritten (items 1 and 3).
- Discussion, Conclusions, Glossary and Reproducibility wording
  changed from rungs to analyses and parts.
- Supplement: first section is now the starting analysis (A0), with
  the definition and the moved evidence; the other section titles lost
  the rung wording.
- Script 37: opt-in `LADDER_DROP_A0` switch. Size, power and
  calibration figures regenerated without A0.

**How the changes were checked.** Both documents rendered without
errors, and the text of both PDFs has no undefined references. The
decimal numbers of the old and new PDFs were compared over the main
text and the supplement together. Nothing computed changed. The
differences are the A0-to-A1 row of the increments table (removed on
purpose), axis ticks of the regenerated figures, section numbers, and
A0 numbers that now appear in both the main text and the supplement.
The notation linter reports both files clean. The regenerated CSV
outputs equal the tracked ones. This is a structural check. The
rendered pages were not read, the figures other than the new schematic
and the size figure were not inspected, and the prose was not tested
against the reviewers' intent.

**Paper 02 restricted to the analyses with the baseline row
(2026-12-09, `a9433a254`).**

- Rerun with the row: the sample-size study (job 82), the coverage
  (script 85), the size-adjusted power (script 86) and the 30-cell grid.
  The sample-size curves are script 84.
- Removed from the paper: family S, parameter set 2, the isolation
  chain, the 2,000-replicate size cells, per-occasion dropout, the
  selection-aware bootstrap interval and the paper 01 reconciliation
  tables.
- Supplement: Tables S1 to S9. The old S2, S3, S5, S6, S11, S12, S14 and
  S17 and Figure S1 were removed, and the rest were renumbered.
- Checks: both documents knit with no error marker, and the new size
  and coverage numbers were compared with the CSV files. The rendered
  PDFs were not read page by page.

## What was not made or not addressed

**Agreed but not yet made** (planned in `docs/80`):

- Item 15, the shortened side analysis, with its numbers moved to the
  supplement (WP7).
- Items 18 and 19: a labeled axis bracket by Part, the A4 minus A2 contrast drawn in the figure, and more replicates.

**Restructuring items left open.**

- The misspecified-decay results are still under "Stress scenarios"
  (item 14; needs a decision).
- The derived summaries (`two-page-summary.md`, `summary.Rmd`,
  `summary-template.Rmd`) still describe the five-rung ladder.

**Not addressed** (as of 2026-12-02; items 20, 21, 24 and 25 and the
extension of item 9 were addressed on 2026-12-08, see the updates under
those items):

- Item 24 and the extension of item 9: a fourth design and the
  scenario families on all designs (decision 1).
- Item 20: a graded misspecification grid (decision 3).
- Item 25: response-dependent dropout (decision 4).
- Item 21: the natural-history factor (decision 5).
- The increase in replicates suggested under item 19.

**No change needed:** items 10 and 17.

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
- Status lines describe the working tree at the time stamped on each
  line. Edits made later are not reflected until the line is updated.
- No simulation was rerun for any item.
- The updates of 2026-12-08 use the stored summaries of the fits with the
  baseline row (`published/extensions-baseline/summary-cells.csv` and
  `summary-paired.csv`, script 81). The numbers were checked against the
  manuscript text by knitting `report.Rmd` to Markdown. The PDF of the
  manuscript was not rendered, and the PDF of this document was not
  regenerated.
- The updates of 2026-12-09 describe the committed manuscript
  (`a9433a254`). The numbers in them were read from the stored CSV
  files of the with-row runs. The PDF of this document was not
  regenerated.
