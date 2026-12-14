---
geometry: margin=1in
header-includes:
  - \AtBeginDocument{\fvset{fontsize=\footnotesize}}
---

# Paper 02: Plan for the Agreed Revisions {.unlisted .unnumbered}
*2026-12-02 10:22 PST (revised 2026-12-02 after decision 2 was adopted)*

**Author.** pmsimstats team

**Purpose.** `docs/79` lists the collaborators' comments on the
2026-11-18 draft of paper 02 and the authors' responses. This
document plans the changes marked there as *Agreed*, the agreed parts
of items marked *Partly addressed*, and the restructuring adopted as
decision 2 on 2026-12-02 (items 13 and 14). Decisions 1, 3, 4 and 5
remain open and are out of scope.

**Baseline.** `analysis/report/02-carryover-sensitivity/report.Rmd`
at commit `90d3981bb`. Line numbers below refer to that commit and
will drift as edits are made; section labels are the stable
reference.

## Decision 2 as adopted

The five-rung ladder (A0 to A4) is replaced by two parts, following
Reviewer 2:

- **Part 1, a correctly sized test that ignores carryover.** A1
  (binary indicator, `corCAR1` residual correlation,
  working-covariance standard error) and A2 (A1 with CR2). It ends at
  a test with the right Type I error that does not model carryover.
- **Part 2, carryover in the analysis.** A3 (exposure-weighted
  predictor at the true half-life, an oracle benchmark) and A4 (the
  half-life chosen by AIC on the model without the interaction), and
  what a wrong guess about the half-life or decay shape costs.

A0, the analysis used with the original data-generating process,
moves to the supplement with its isolation analyses. The main text
keeps one or two sentences stating its finding (its test is liberal,
and the missing residual correlation is the cause) and pointing to
the supplement. The labels A1 to A4 and every reported number are
unchanged. The words "rung" and "ladder" leave the manuscript.

## Scope

| Item (docs/79) | Change | Kind | Work package |
|---|---|---|---|
| 13, 14 | Two-part structure; A0 to the supplement | Text, figures, supplement | WP5 |
| 1 | Rewrite the Abstract | Text | WP9 |
| 2 | Correct the framing of aggregated N-of-1 trials | Text | WP1 |
| 3 | Explain "test, not interval" in plain terms | Text | WP9 |
| 4 | Reorder the Introduction | Text | WP1, WP6 |
| 5 | Name the non-pharmacological carryover mechanisms | Text | WP1 |
| 6 | Define size; separate its cause from carryover | Text | WP6 |
| 7 | Conceptual schematic of the response components | New figure | WP2 |
| 8 | Move the scenario-family table | Text | WP2 |
| 9 (part) | Correct the "Hybrid setting" sentence in the Aims | Text | WP2 |
| 11 | Three aims of comparable scope | Text | WP6 |
| 12 | Introduce the designs by their role | Text | WP2 |
| 15 (rest) | Shorten the side analysis; numbers to the supplement | Text, supplement | WP7 |
| 16 | Rewrite the "single true decay parameter" passage | Text | WP3 |
| 18 | Label the rows of the power figure | Figure code | WP8 |
| 19 (part) | Add A4 minus A2 to the power figure | Figure code | WP8 |
| 22, 23 | MCSE statement in the captions of Figures 3 and 4 | Caption | WP4 |

**Out of scope** (open decisions in `docs/79`): the design set (items
9 and 24), graded misspecification (item 20), response-dependent
dropout (item 25), the natural-history factor (item 21), and the
replicate increase in item 19.

## Order

Phase 1 (WP1 to WP4) touches passages the restructuring leaves alone
and can start at once. Phase 2 begins with the restructuring (WP5),
because WP6 to WP9 rewrite passages it reorganizes and must be
written in its vocabulary. The Abstract (WP9) is last.

## Phase 1: passages the restructuring does not touch

### WP1. Introduction and framing (items 2, 4, 5)

**Where.** Abstract Background sentence (l. 114 to 115); Introduction
paragraphs 1 to 4 (l. 168 to 239).

**Changes.**

1. Item 2. Replace the Abstract's first sentence so that biomarker
   testing is one use of aggregated N-of-1 trials, not their purpose.
   This sentence is edited now; the rest of the Abstract waits for
   WP9.
2. Item 4. Reorder the first four paragraphs: purpose of crossover
   and aggregated N-of-1 designs; carryover as the main threat; how
   trials of the average effect handle it (washout, design, modeling,
   and the existing simulation studies: chen2014, blackston2019,
   gartner2023, liao2023, percha2019); narrowing to a predictive
   biomarker, where no study tests the interaction under carryover.
   Mostly reordering of existing material. The paragraphs from l. 241
   onward, which introduce the analyses, are rewritten in WP6.
3. Item 5. In the carryover paragraph (l. 179 to 192), name lagged
   assessment or recall, accumulated secondary benefits and
   behavioral change as further sources, and state that the decay
   forms are a reduced description of all of them. Tie this to the
   half-life grid: values above the pharmacological range are
   behavioral scenarios (project CLAUDE.md, "Carryover half-life").

**Check.** No new references are planned; every citation key used
must already exist in `references.bib`.

### WP2. Methods order and design rationale (items 7, 8, 9 part, 12)

**Where.** `# Simulation design` opening paragraph (l. 328 to 353);
`## Aims` (l. 365 to 409), including chunk `tab-families`;
`## Trial designs` (l. 411 to 452).

**Changes.**

1. Item 7. New figure at the top of `# Simulation design`, before the
   implementation paragraph: the mean trajectories of the three
   response components for one patient on one Hybrid path over the
   eight occasions, on-drug periods shaded, the carryover tail drawn
   at $t_{1/2} = 1$ week, the base-grid value. The means come from
   the package (`buildtrialdesign()`, `modGompertz()` in
   `R/utilities.R`) at parameter set 1, so the figure is computed,
   not drawn. New script `analysis/scripts/carryover-sensitivity/
   57-response-components-schematic.R`, writing
   `analysis/figures/02-response-components.{pdf,png}`.
2. Item 8. Move chunk `tab-families` from the Aims to the end of `##
   Factorial grid and parameter settings`, after the dropout
   definition. Leave one forward-pointing sentence in the Aims.
3. Item 9 (agreed part). Rewrite the Aims sentence "The setting is a
   Hybrid aggregated N-of-1 trial" to state that three designs are
   compared and the recommendation is made for Hybrid. WP6 rewrites
   the rest of the Aims.
4. Item 12. Open `## Trial designs` with the role of each design
   (crossover as the conventional reference with the least
   post-discontinuation information; OL+BDC with one late
   discontinuation; Hybrid with the most transitions). Move up the
   paragraph on time from discontinuation to the first off-drug
   occasion (l. 446 to 452).

**Check.** `\@ref(tab:tab-families)` is used in the Aims, the
Results and `cap_fig1`; all must resolve after the move.

### WP3. Clarification in Methods (item 16)

**Where.** `## Choice of analysis specifications` (`sec-choice`,
l. 839 to 846).

**Change.** Rewrite: in the simulated data the off-drug effect decays
at one rate shared by all patients, so once one decay curve is in the
model a second biomarker-interaction coefficient has nothing left to
explain and adds only estimation noise. Mark it as the authors'
interpretation, not a tested result. The paragraph's closing pointer
"(rung 4)" becomes "(A4)".

### WP4. Monte Carlo uncertainty in Figures 3 and 4 (items 22, 23)

**Where.** Chunk options `fig-hendrickson-a` (l. 1486) and
`fig-hendrickson-b` (l. 1490).

**Change.** Add to both captions: each value is a rejection rate from
500 replicates; its Monte Carlo standard error is
$\sqrt{p(1-p)/500}$, at most 0.022; Table `tab-ref-cell` gives the
full performance measures for the reference cell.

## Phase 2: the two-part structure and what depends on it

### WP5. Restructure (items 13, 14)

The largest package. At baseline, 201 lines of `report.Rmd` mention
"rung" or "ladder", 157 mention A0 or its stored code E0, and 35
cite a supplement table or figure by hard-coded number.

**Methods (`## Estimand and analysis specifications`, l. 556 to
826).**

1. Replace `### The analysis ladder` (`sec-ladder-def`) with a short
   overview of the four analyses and the two parts.
2. `### Rung 0` (`sec-e0`, l. 655 to 677) moves to the supplement;
   one paragraph remains in the main text.
3. New subsection *Part 1: a correctly sized test*, holding the
   present `### Rung 1` (`sec-g1`) and `### Rung 2` (`sec-cr2-method`).
4. New subsection *Part 2: carryover in the analysis*, holding
   `### Rung 3` (`sec-g3`), `### Rung 4` (`sec-g4`) and the side
   analysis (`sec-comparators`, shortened in WP7).
5. Table `tab-spec-summary`: drop the A0 row and the Rung column;
   add a Part column. The table is built from the ladder CSV
   (`37-ladder-tables-figures.R`), so the column change is made where
   the table is assembled in `report.Rmd`, and A0 is filtered there.

**Results (`# Results`, l. 1068 to 2735).**

1. `## The ladder at a glance` becomes an overview of A1 to A4.
2. `## Evidence rung by rung` is replaced by two sections, *Part 1*
   and *Part 2*. Part 1 opens with the two-sentence A0 finding,
   then holds the A1 and CR2 material now in `sec-rung1` (the parts
   that are not about A0) and `sec-rung2`. Part 2 holds `sec-rung3`
   and `sec-rung4`.
3. The A0 material in `sec-rung1` (the comparison chain E0, E0n,
   E0nc, E1nc and its table, about l. 1234 to 1433) moves to the
   supplement.
4. *Proposed, for confirmation while drafting:* the misspecified
   half-life and decay-shape results (`sec-scen-grids`, first part)
   move into Part 2, since Reviewer 2's second section includes "how
   much guessing wrong costs you". Serial correlation, dropout and
   the patient slope stay under `## Stress scenarios`. If this is not
   wanted, the stress section stays as it is.
5. `## Which analysis to use` and `## Calibration and coverage` drop
   A0 from their comparisons where it appears only as a rung.

**Discussion and back matter.** `## What each rung changed`
(`sec-bought`) becomes *What each part changed*. The Conclusions and
the Glossary lose "rung" and "ladder"; the Glossary gains the two
part names if they are used as terms.

**Figures.** `02-ladder-fig1-size` currently shows A0 to A4. Add an
option to `37-ladder-tables-figures.R` to omit A0 (the script's
`short_list` at l. 67 names the analyses shown) and write an A0-free
version for the main text; the existing version, with A0, goes to the
supplement. The power figure already omits A0. Rename the figure
files away from "ladder" only if the renaming is carried through the
Makefile and `p02_fig()`; otherwise keep the file names and change
only captions. Captions `cap_fig1` to `cap_fig3` lose "rung order".

**Tables.** `tab-ladder-inc` (paired increments) loses the A0 to A1
step. Its remaining steps are A1 to A2 (Part 1), A2 to A3 and A3 to
A4 (Part 2); WP8 adds A2 to A4 across the parts.

**Supplement (`supplement.Rmd`).** New section *The starting
analysis (A0)*, receiving the Rung 0 methods, the A0 Results
material and the A0-inclusive size figure. Tables S1 (Type I error of
the five analyses) and S2 (isolation of the A0 to A1 differences)
already live there and move into this section. Renumbering follows
from the new section's position.

**Cross-references.**

1. Section labels containing "rung" (`sec-rung1` to `sec-rung4`,
   `sec-rungs`, `sec-ladder-def`) are renamed (for example
   `sec-part1-size`, `sec-part2-carryover`), and every
   `\@ref()` to them updated in the same commit.
2. The 35 hard-coded "Table S*n*" and "Figure S*n*" citations are
   checked one by one against the renumbered supplement. This is the
   most error-prone step; a list of every citation with its target
   caption, before and after, is the check.
3. Code comments in `report.Rmd` chunks that say "rung" are updated
   only where they describe the manuscript, not where they name
   stored codes.

**Numbers.** No computed value changes. Inline expressions that
report A0 (`lv('E0', ...)`, `inull(..., 'E0n')`) either move to the
supplement with their text or are kept for the two-sentence summary.

**Commits.** Methods; Results; Discussion and back matter; figures
and script 37; supplement and cross-references. Each renders on its
own.

### WP6. Introduction and Aims in the new structure (items 4 part, 6, 11)

**Where.** Introduction l. 241 to 293 (the analysis paragraphs);
`## Aims` l. 367 to 388.

**Changes.**

1. The Introduction's ladder paragraphs become two paragraphs, one
   per part, each stating the question it answers. A0 is mentioned
   once, as the analysis used with the original process, with a
   pointer to the supplement.
2. Item 6. Define size at first use as the rejection rate when there
   is no interaction. State that the size problems belong to Part 1
   and come from the working covariance and the missing residual
   correlation, not from carryover, which costs only power (Part 2).
3. Item 11. Three aims: (1) how each analysis change alters size and
   power, across the two parts; (2) where a change does not help
   (kept and strengthened, per item 10); (3) a recommended analysis
   with its conditions. The reporting commitment (old fourth aim)
   moves to the last paragraph of the Introduction beside the ADEMP
   statement.

### WP7. Side analysis (item 15)

**Where.** `sec-comparators` (l. 813 to 826), now in Part 2;
`supplement.Rmd`.

**Change.** Reduce the main text to three sentences: A4 chooses a
half-life by fit; choosing on the model that contains the tested
interaction lets the choice favor a larger interaction, and the test
then rejects too often (seen in every family); A4 therefore chooses
on the model without it. Name `characterize_carryover()` as the
reason the variant is reported. Move the `inc_rng('G10>G9', ...)`
numbers to the supplement; check whether `shared-data.R` already
provides `inc_rng()` and its data to `supplement.Rmd`.

### WP8. Power figure (items 18, 19 part)

**Where.** `37-ladder-tables-figures.R`, the block ending at the
`ggsave` of `02-ladder-fig2-power` (l. 1123); caption `cap_fig2`
(l. 1100 to 1115).

**Changes.**

1. Item 18. Label the two rows of each panel on the figure itself
   ("Power"; "Change", with endpoint labels such as "A3 to A4").
2. Item 19. Add the paired contrast A4 minus A2 per family, the
   comparison that spans the two parts. The script's
   `paired_family(from, to)` computes paired differences for any
   pair, so this is a new call (`G6` to `G10` in stored codes), not
   new simulation. Show it as a separate marker in the change row or
   as a third row; decide on seeing both drafts.
3. Group the horizontal axis by part (A1, A2 | A3, A4), with a
   visible separation.
4. Update `cap_fig2` and its introducing sentence.

This package and the figure work in WP5 change the same script and
should be done in one session, with one rerun.

**Data.** All inputs the script reads are present locally under
`analysis/data/carryover-sensitivity/published/` (checked 2026-12-02
by listing the folders; the script was not run). Run with
`PAPER02_PARAMS=published`.

**Check.** The rerun rewrites all the script's outputs. Confirm with
`git diff` that the CSVs change only by the added A2-to-A4 rows, and
that figures other than the two intended ones are unchanged in
content.

### WP9. Abstract (items 1, 3)

Last. Rewrite the Methods paragraph around the two parts without
enumerating rungs; mention A0 only if its size is kept as a number;
state the recommended analysis, its conditions and the patient
numbers; replace "Its standard error is too small under the
alternative" with a plain statement that the $p$-value is reliable and
a confidence interval from the same standard error is too narrow when
an interaction exists. Keep every inline R expression that reports a
number, so the Abstract stays computed.

## Verification

After each work package:

1. Render: `bash tools/render.sh
   analysis/report/02-carryover-sensitivity/report.Rmd`, and the
   supplement when it was edited.
2. Search the LaTeX logs for undefined references and citations.
3. Compare the numbers of the rendered PDFs with the baseline render
   (`share/02-carryover-sensitivity-2026-12-02-0919-90d3981bb.pdf`).
   No existing number may change. Numbers may move between the
   manuscript and the supplement (WP5, WP7), and WP8 adds A2-to-A4
   numbers; the comparison therefore runs on the union of both PDFs
   at baseline and after. A `pdftotext` diff filtered to numeric
   tokens is enough.
4. `perl tools/notation-lint.pl` on `report.Rmd` and `supplement.Rmd`.
5. Read the edited passages against `analysis/report/STYLE.md`.
6. After WP5: `grep -ci 'rung\|ladder'` on `report.Rmd` prose returns
   zero outside code comments and stored-code names.
7. For WP2: run the schematic script alone and check its
   trajectories against `generateData()` means for the same path (a
   structural check, not a test of the DGP).

One commit per work package (several for WP5).

## Sequence and effort

| Step | Work package | Rough effort | Blocks on |
|---|---|---|---|
| 1 | WP1 Introduction | 2 to 3 hours | none |
| 2 | WP2 Methods order, schematic | 3 to 4 hours | none |
| 3 | WP3, WP4 | 1 hour | none |
| 4 | WP5 Restructure | 1.5 to 2 days | 1 to 3 (to avoid conflicts) |
| 5 | WP8 Power figure (with WP5 figure work) | 2 to 3 hours | 4 |
| 6 | WP6 Introduction and Aims | 2 hours | 4 |
| 7 | WP7 Side analysis | 1 hour | 4 |
| 8 | WP9 Abstract | 1 to 2 hours | 5 to 7 |

The effort figures are guesses, not measurements. WP5 could start
before Phase 1, but both edit the Methods section; doing Phase 1
first keeps the edits small and reviewable. If decision 1 (adding the
multiple crossover) is adopted later, WP2 item 12 and WP9 need a
second pass once the new design's results exist.

## Risks

- **Hard-coded supplement numbers.** Moving A0 renumbers supplement
  tables and figures, and the manuscript cites 35 of them by typed
  number. A missed one points the reader to the wrong table with no
  build error. The before-and-after citation list in WP5 is the
  safeguard.
- **Loss of the motivating contrast.** With A0 out of the main size
  figure, every analysis shown is inside or near the Type I band
  except A1. The two-sentence A0 summary has to carry the reason
  Part 1 exists.
- **Schematic fidelity.** The schematic shows means only. It cannot
  show the biomarker-response correlation that carries the
  interaction under the correlation encoding; the caption must say
  so.
- **Figure rerun side effects.** Script 37 writes several shared
  outputs. Any change beyond the intended one is an error to resolve
  before the commit.
- **Companion papers.** Other papers or `docs/series` chapters may
  cite paper 02's rung numbers or section labels. These were not
  searched; a `grep -rn 'rung' docs/ analysis/report/` pass belongs
  at the end of WP5.
