---
linestretch: 1.2
geometry: 'left=0.5in,right=2in,top=1in,bottom=1in'
---

# Story 14: review of the tables and figures of paper 01
*2026-12-16 10:00 PST*

pmsimstats team

## 1. Purpose

We reviewed each of the 21 floats of `draft.Rmd` (15 tables, 6 figures)
after the restructuring of story-13. For each float we asked whether it
carries one or more of the key concepts K1 to K9 of story-13 Part B,
whether it sits where the concept is introduced, and whether it should be
kept, reworked, moved or removed. The draft rendered at 52 pages against a
target of about 25, so the floats are the main place to save space.

## 2. Findings

Three results appeared twice, as a table and as a figure: interaction power
and shortfall, the sample size for 80% power, and the bias of the treatment
contrast. The Hybrid bias appeared a third time. Five floats were not cited
in the text: the bias table, the interaction-power table and its figure,
and both sample-size displays. Two key concepts had no display: how the
outcome variance divides among the sources of variation (K4), and the
special cases (K8). The figures used a different color and name for the
same profile from one figure to the next.

Story-13 planned to gather Tables 8(c) and 9(c) into section 3.3.4. That
step was not carried out in the restructuring, and 3.3.4 had no table.

## 3. Float by float

Numbers are those of the draft rendered on 2026-12-16 at 09:56.

| # | Float | Section | Concept | Decision |
|---|---|---|---|---|
| T1 | Notation | 1 | all | Move to the start of Methods |
| T2 | Terms | 1 | all | Keep in the Introduction (STYLE.md) |
| T3 | Where each estimand is carried | 2.1 | K2 | Keep; add a column 'Studied here' |
| F1 | Pipeline | 2.2.1 | K3, K6, K7 | Keep; add an estimand box; 'kernels' becomes 'serial correlation' |
| T4 | Clocks, Hybrid path 1 | 2.2.1 | K3 | Move after the designs table |
| T5 | Three designs | 2.2.2 | design | Keep |
| T6 | Progression curves | 2.2.3 | K3 | Move to Supplement S-D |
| F2 | Biomarker band, four paths | 2.2.6 | K5 | Rework into panel (a) of a profile figure, path 1 only |
| T7 | Parameters | 2.5 | settings | Extend into a settings table |
| T8 | Parallel group (a) to (c) | 3.2 | K8, K9 | Keep (a) and (b); move (c) to the new table of 3.3.4; shorten caption |
| T9 | N-of-1 features | 3.3 | motivation | Move to the Introduction |
| T10 | AB/BA (a) to (c) | 3.3.1 | K7, K9 | Keep (a) and (b); move (c); fix the standard deviation statement |
| T11 | Bias by design | 3.3.2 | K9 | Remove (repeats F3, not cited) |
| F3 | Bias split into parts | 3.3.2 | K7, K9 | Keep; cite; add a half-life 0 panel |
| F4 | Spread by profile | 3.3.3 | K5 | Move to 2.2.6 as panel (b) of the profile figure |
| T12 | Interaction power and shortfall | 3.3.3 | K9 | Keep; cite |
| F5 | Interaction power and shortfall | 3.3.3 | K9 | Move to the supplement |
| T13 | Sample size for 80% power | 3.3.6 | K9 | Keep; add the design comparison at 0.5 week |
| F6 | Sample size for 80% power | 3.3.6 | K9 | Move to the supplement |
| T14 | Expected contrast, Hybrid | 3.3.6 | K9 | Remove (third display of the same bias) |

## 4. Changes across floats

a) One color and one name for each profile in every figure: proportional,
decaying, constant after first exposure, and mean shift.

b) A new table in 3.3.4 gives the feasibility bound and the interaction
power of each design under each correlation structure. It gathers panel (c)
of Tables 8 and 9 and adds the Hybrid design. It is the only display of the
feasibility bound (K6).

c) Captions define what is shown. Findings go in the text.

## 5. New displays

a) K4: a table in 2.2.5 of the sources of variation, the setting that
controls each, and its value in the examples.

b) K8: a short version of Supplement Table S-B1 in 2.4, setting the
data-generating process of this paper beside the usual one.

## 6. Decisions

The review left three questions open. On 2026-12-16 the user asked for the
review to be implemented. We took the recommended option for each.

1. The notation table moves to the start of Methods and stays in the main
   text.
2. The profile figure in 2.2.6 has two panels: the band on path 1 and the
   spread by profile.
3. Where a table and a figure repeated a result, the table stays, because
   the text quotes its numbers, and the figure moves to the supplement.

## 7. Resulting float set

The review gave the resulting set as 13 floats. That count was wrong. Its
own list held 16 floats, and the table of N-of-1 features, kept in the
Introduction, makes 17: 14 tables and 3 figures, against 21 before.
Supplement: the progression curves (Table S-D2) and two figures (S-G1,
S-G2).

## 8. Implementation record (2026-12-16)

a) Scripts. Script 108 computes the bound and the treatment and
interaction power of each design under six correlation structures at a
half-life of 0.5 week. `paper01-palette.R` fixes one name, color and line
type for each profile. Script 93 draws the bias figure with a half-life 0
panel, and the two supplement figures. Script 97 draws the two-panel profile
figure `fig-profiles`. Script 44 adds the estimand box to the pipeline. The
sample-size figure moved from script 105 to script 93.

b) Draft. Every change of sections 3 to 5 was made. The notation table is a
full-width table at the start of Methods. As a wrapped table there it
narrowed the text for many pages and the draft rendered at 69 pages.

c) Corrections made on the way. The AB/BA treatment power at a half-life of
0.5 week is 0.979498, printed before as 0.980. It now reads 0.979. The
period-term paragraph now explains that 1.68 is the standard deviation of
the pooled one-sample test and 1.60 that with the allocation fixed. The
pointer from 2.2.5 to stable responders now reads section 3.3.5. Section
3.3.4 now reports power at a half-life of 0.5 week, to match its table. It
reported values without carryover before.

d) Result. The draft renders at 51 pages (52 before), the supplement at 20,
with no unresolved references. The notation lint is clean on both.
