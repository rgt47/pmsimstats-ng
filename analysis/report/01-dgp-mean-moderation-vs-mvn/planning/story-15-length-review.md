---
linestretch: 1.2
geometry: 'left=0.5in,right=2in,top=1in,bottom=1in'
---

# Story 15: what paper 01 needs in the main text to reach 25 pages
*2026-12-16 10:12 PST*

pmsimstats team

## 1 Purpose and summary

The target is a *Statistics in Medicine* tutorial of about 25 typeset
pages (story-11, section 4). This review asks, for each key concept of
story-13 (K1 to K9), which text, equations and floats the main text needs
to convey it. Everything else is a candidate for the supplement or for
deletion.

The draft is about 3 to 5 pages over the target. The plan below moves or
cuts about 2,900 words of prose and three table-equivalents. It adds no new
results. The estimate is about 22 to 24 typeset pages afterwards, which
leaves room for one code block.

## 2 How long the draft is

The rendered draft runs to 51 pages, but at 1.5 line spacing, 11 pt type, a
5 cm right margin and line numbers. That count does not measure typeset
length. Two estimates were used instead.

a) *Recompiled.* We recompiled the LaTeX of the 10:07 render at 10 pt,
single spacing and a 16.6 cm text width, without line numbers or a table of
contents. It ran to 28 pages. References began on page 26 and filled about
1.5 pages.

b) *By words.* That copy holds 16,690 words before the references, tables,
captions and equations included, and 850 words of references. At the
575 words per typeset page measured in story-11 for four SIM tutorials,
17,540 words is about 30.5 pages.

The two estimates bracket the length at 28 to 31 pages. Reaching 25 pages
needs a reduction of about 3,000 to 3,500 words or their equivalent in
floats, roughly one fifth of the main text.

The prose of each section, without floats and display equations, is:

| Section | Words | Floats | SIM pages, recompiled |
|---|---|---|---|
| Abstract | 300 | 0 | 0.5 |
| 1 Introduction | 1,050 | 2 tables | 2 |
| 2.1 Estimands | 650 | notation, estimands | 1.5 |
| 2.2.1 Overview | 980 | pipeline figure | 1 |
| 2.2.2 to 2.2.4 Designs, curves, carryover | 790 | designs, clocks | 1.5 |
| 2.2.5 Variances and sources of variation | 660 | sources | 0.5 |
| 2.2.6 Effect modifiers | 650 | profile figure | 1 |
| 2.2.7 Gates | 530 | 0 | 2 |
| 2.3 Estimators and closed forms | 1,720 | 0 | 2.5 |
| 2.4 to 2.6 Special cases, settings, software | 1,070 | usual process, settings | 2 |
| 3.1 Verification | 350 | 0 | 0.5 |
| 3.2 Parallel-group example | 1,320 | parallel-group table | 1.5 |
| 3.3 N-of-1, all subsections | 3,320 | 5 tables, bias figure | 5.5 |
| 4 Discussion | 870 | 0 | 1.5 |
| References | 850 | | 1.5 |

The main text has 14 tables and 3 figures. Story-11 set a guide of at most
seven of each.

## 3 What each key concept needs

The *core* column is what the main text must keep for a reader to follow the
concept. The last column names what can go, with its destination.

**K1. The data-generating process limits what a simulation can answer.**
Core: the first Introduction paragraph and the abstract. Nothing to move.

**K2. Fix the estimand first.** Core: the estimand-first Introduction
paragraph, the treatment-effect and interaction definitions of 2.1 with the
interaction equation, and the estimand table. Can go: the opening paragraph
of 2.1, which repeats the Introduction (60 words, delete). The paragraph on
strategies after discontinuation (110 words) describes targets this paper
does not study. Move it to Supplement S-D beside the capability table.

**K3. Latent processes on their own clocks.** Core: the outcome equation,
the pipeline figure, the paragraph on $n_c$ processes with different
curves, the clock paragraph, the designs table and the clocks table. The
clocks table is the one place where a reader sees a clock stop and restart,
so it stays. Can go: the separate clock-reset paragraph, which can shrink
to its citation in one sentence (60 words). The paragraph 'The division
into processes adds no information' is repeated in 4.3, so delete the copy
in 4.3 (60 words). In 2.2.3, the paragraph on the two defaults that match
the curve forms moves to Supplement S-D (60 words). In 2.2.4, the state,
dose-ramp and distributed-lag sentences move to S-D (70 words). The main
text does not use these forms.

**K4. Sources of variation and the repeatable share.** Core: the three
correlation settings, the Kronecker paragraph (needed for the bound), the
repeatable-share definition, the sources-of-variation table, and section
3.3.5 as the result. Can go: the numerical walk through the variance in
2.2.5 (the 598.6 against 530.6 outcome variance, the $0.7^6$ example). The
new sources table now gives the values. About 150 words.

**K5. Two encodings and the profile.** Core: the two encodings, the three
profiles, the profile figure, the observed-correlation paragraph (shortened),
and the on/off correlation difference with its equation in 2.3.2. Can go:
in 3.3.3, the two paragraphs on rescaling $c_{bm}$. Keep their conclusion in
two sentences: most of the lower power of the proportional profile at a
short half-life comes from a weaker on-drug association at the same peak
$c_{bm}$. Move the numbers to a new Supplement S-H (about 200 words). The
sentence on the baseline counted as an off-drug visit also moves (40
words). Trim the prognostic-correlation paragraph to one sentence.

**K6. Gates and the feasibility bound.** Core: the stop on an invalid
matrix, the bound and its separable factorization with the closed form for
each step. This factorization is one of the two results the paper claims as
new, so its equations stay. Also core: the Hybrid illustration, the
identification notes and the pre-exposure rule. Can go: the last paragraph
of 3.3.4 on the smallest eigenvalue and the constant-profile check (70
words). It moves to S-H.

**K7. Closed forms.** Core: the contrast, its moments, the slope with the
on/off correlation difference, the noncentral $t$ statements, the bias
split, $n_{sim}$, and the paragraph naming the standard tools and the two
new results. Can go:

- In 2.3.3, the paragraph on the distribution used to compute power
  repeats 3.2. Delete it (60 words).
- In 2.3.4, the analysis-of-covariance and mixed-model checks go to
  Supplement S-C, which is still a placeholder. Keep two sentences: the
  last-visit exception, and that the checks agreed (200 words).
- Section 3.1 keeps its counts in one paragraph. The Hybrid check and the
  decay-family check go to S-C (200 words).

**K8. Special cases.** Core: the definition of a checked form, the usual
process as the one-process case with its comparison table, longpower as a
special case, and the three carryover forms in short. Can go: the paragraph
on building designs repeats 2.2.2. Delete it (100 words). The numbers of
the `spec_conventional()` check go to S-C, and one sentence remains (80
words).

**K9. The example results.** These sections hold the most prose. Core:

- 3.2: the longpower agreement, and the finding that the best summary
  depends on the correlation structure.
- 3.3.1: the AB/BA estimate, bias and power, and why the sequences differ.
- 3.3.2: the bias split, the 18% Hybrid design bias, and the size result
  with the mixed-model check.
- 3.3.3: interaction power by profile and design.
- 3.3.4 to 3.3.6: as written, apart from the cuts named here.

Can go:

- 3.2, the analysis without the baseline subtracted, to S-H (120 words).
- 3.2, the progression-curve and correlation-structure paragraphs, reduced
  to their two findings: the shape of the curve sets power for the mean
  over visits, and the slope gains under compound symmetry where the mean
  loses. Their other numbers are in the tables (300 words).
- 3.3, the ten-studies paragraph shortened to three sentences (100 words).
- 3.3.1, the period-term paragraph to S-H (120 words). The correlation
  paragraph repeats 3.3.4, so it is deleted (110 words).
- 3.3.2, the split of the placebo part into an expectancy part and a
  timing part to S-H. One sentence remains: the two parts nearly cancel
  (170 words).
- 4.1 shortened. It restates the results that 4.5 also states (80 words).

**Section 2.6.** The paragraph listing nine option categories repeats
Supplement Table S-D1. Keep two sentences: the closed forms cover the
contrasts and not missing data, discontinuation strategies or mixed models
(180 words).

## 4 Floats

| Float | Concept | Recommendation |
|---|---|---|
| Features of N-of-1 trials (Intro) | K1, K3 | Merge with the table comparing the usual process to this one (2.4) into one table in the Introduction. Columns: feature, usual process, this paper. Both compare the same two processes element by element |
| Terms | all | Keep. It is the glossary that STYLE.md asks for |
| Notation | all | Move to the supplement and merge with Table S-N1. Each symbol is defined where it first appears |
| Estimands | K2 | Keep |
| Pipeline figure | K3 | Keep |
| Designs, clocks | K3 | Keep both |
| Sources of variation | K4 | Keep |
| Profile figure | K5 | Keep |
| Usual process against this | K8 | Merged into the Introduction table (above) |
| Settings | K9 | Keep |
| Parallel-group table | K7, K9 | Keep panel (a). Move panel (b), the progression-curve changes, to S-H |
| AB/BA table | K7, K9 | Keep panel (a). Move panel (b) to S-H, beside the parallel-group panel |
| Bias figure | K9 | Keep |
| Interaction power and shortfall | K5, K9 | Keep |
| Structure across designs | K4, K6, K9 | Keep |
| Sample size | K9 | Keep |

The result is 11 tables and 3 figures in the main text, against 14 and 3.
The two panels of curve changes would sit together in the supplement, where
a reader can compare the parallel-group and AB/BA designs directly.

## 5 Budget

| Change | Words or equivalent |
|---|---|
| Prose moved to the supplement | about 1,500 |
| Prose deleted as repetition | about 1,400 |
| Notation table to the supplement | about 0.5 page |
| Two tables merged into one | about 0.35 page |
| Two panels of curve changes to the supplement | about 0.4 page |
| **Total** | **about 3,600 word-equivalents, 5.5 to 6 pages** |

At 28 to 31 pages now, the main text would run to about 22 to 25 pages,
references included.

## 6 Supplement destinations

- S-C, verification details: the content of 3.1 beyond its counts, the checks
  of 2.3.4, and the `spec_conventional()` check. This also fills the
  present placeholder.
- S-D, capability catalog: the strategies after discontinuation, the
  curve-matching defaults, and the state, dose-ramp and distributed-lag forms.
- New S-H, further results: the rescaling of $c_{bm}$, the analysis without
  the baseline, the period term, the placebo split, the eigenvalue check, and
  the two panels of curve changes.
- S-N1: the notation table, merged.

## 7 Decisions (2026-12-16)

The user chose the recommended option in each case.

a) **Notation table.** It moves to the supplement and merges with Table
S-N1. The terms table stays in the main text.

b) **The two comparison tables.** They merge into one Introduction table,
with the columns feature, usual data-generating process and this paper.

c) **A code block.** One block of about 12 lines goes into the planning
example of 3.3.6. It builds the Hybrid design, checks the bound, computes
the power and calls `n_for_power()`. The rest of the code stays in S-F.

d) **Rescaling of $c_{bm}$.** The numbers move to the new S-H. Section 3.3.3
keeps a two-sentence conclusion.

## 8 Evidence status

- The page estimates come from one recompiled copy and from the story-11 word
  rate. They are estimates. The journal's own layout was not available.
- The word counts are from the draft source and include inline mathematics
  as words.
- The savings per item were estimated from the source and not measured after
  the edits.
- While reading for this review we found and fixed one defect. Item f) of
  section 4.4 ended with a stray '\\1' in place of 'center component.' It
  was left by the story-13 restructure script.

## 9 Implementation record (2026-12-16 10:21 PST)

Every change of sections 3 and 4 was made, with the decisions of section 7.

a) Main text. The notation table is merged into Supplement Table S-N1, as
part (a). The features table and the usual-process table are one Introduction
table (Table 1). The progression-curve panels of the parallel-group and AB/BA
tables are Supplement Table S-H1. The code block of 3.3.6 was run against
the gxn1 working tree. It returned 0.702, 0.138 and 716, as its comments
state.

b) Supplement. S-C now holds the Hybrid, decay-family, last-visit and
usual-process checks in place of its placeholder, which is kept below them
for the full tables. S-D holds the curve-matching defaults, the other
carryover forms and the strategies after discontinuation. The new S-H holds
Table S-H1 and the moved results.

c) Length. The draft renders at 44 pages (51 before) and the supplement at
25 (20 before). Recompiled at the density of section 2, the draft runs to 25
pages, with references from page 23. It holds 14,130 words before the
references and 810 words of references, about 26 pages at 575 words per page.

d) Checks. The notation lint is clean on both files. Neither PDF has an
unresolved reference. The supplement cites the AB/BA table as main Table 9 by
number, because a cross-reference cannot reach the main text. That number
must be checked whenever the main text changes.
