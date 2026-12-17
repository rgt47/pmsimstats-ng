---
linestretch: 1.2
geometry: 'left=0.5in,right=2in,top=1in,bottom=1in'
---

# Story 16: plan from the independent review of paper 01
*2026-12-16 10:47 PST*

pmsimstats team

## 1 Purpose

An independent reviewer read draft.Rmd on 2026-12-16 as a referee for
*Statistics in Medicine* would. The reviewer did not see stories 13 to
15. The review is review/independent-review-2026-12-16.md. This plan
turns its recommendations into work items. For each item it says what
the review found, whether new computation is needed, and whether the
item conflicts with an earlier decision.

## 2 The review in brief

The verdict was major revision. The reviewer found the technical content
substantial and correct where it could be checked. The paper does not
yet work as a tutorial.

The reviewer read the main message as follows. A trial simulation is
only as informative as its data-generating process. The paper builds
that process from named latent processes, each on its own clock and with
its own progression curve. Gates check the construction, and closed
forms give power and bias before any simulation.

The reviewer listed 17 concepts, C1 to C17. In order, they are the
merging of effects in the usual process, designs as paths, latent
processes, clocks, progression curves, anchored carryover, a placebo
response scaled by expectancy, the correlation structure and the
repeatable share, the encodings and profiles, gates and the feasibility
bound, estimands, contrasts, exact moments and the on/off correlation
difference, the bias decomposition, power and sample size, special
cases, and verification. They match K1 to K9 of story-13, split finer.

The reviewer named as strengths the clock table, the bias decomposition
figure, the longpower comparison, and the care taken to state what was
not checked.

## 3 Work items

The column 'New work' says whether the item needs computation. The
column 'Conflict' names an earlier decision that the item would change.

| No. | Item from the review | New work | Conflict |
|---|---|---|---|
| R1 | Teach with one running Hybrid trial. Build it step by step with short gxn1 calls and their output. Add a figure of the three process means and their sum on path 1 | New figure, code outputs | Changes the outline of story-13 |
| R2 | Report the bias, size and power of a contrast with a period term, or of a mixed model with serial correlation, in the AB/BA and Hybrid designs. Present the naive contrast as the reference | Closed form or simulation for a new estimator | None |
| R3 | Correct the abstract. Replace the parallel-group example. Restate the 18% as the net of a timing part and an expectancy part | None | Abstract of story-13 |
| R4 | Correct the numbers: the one-week biases in 4.3, the compound-symmetry values and labels, 'four profiles', and the claim that 9 of 96 deviations is a small excess | Check against stored results | None |
| R5 | State in 2.2.5 that the drug-response variance stays at its full value off drug after the first exposure. Justify it and qualify the novelty claim. Possibly show an alternative in the supplement | Alternative is new computation | Novelty claim of 2.3.4 |
| R6 | Define before use: reduce 2.1 to estimands in words, and define 'paired contrast', 'expectancy', 'Hybrid', 'separable' and the compound-symmetry construct before first use | None | None |
| R7 | Move to the supplement the verification detail of 3.1, the factorization and step formula of the bound, the $n_{sim}$ formula, rows 3 to 5 of the estimand table, and the interaction-power table. Move the literature review from 3.3 to the Introduction | None | Story-15 kept the factorization in the main text as a new result. Story-14 kept the interaction-power table and moved its figure |
| R8 | Remove repetition: define clocks and expectancy once, state the 'one Gaussian model cannot separate' point once, do not repeat the Hybrid bias in 3.3.6 | None | None |
| R9 | Number the display equations. Number the tables in order of first citation. Split the profile figure or move its panel (b) | None | Story-14 merged the two panels |
| R10 | One sign for the interaction. Align symbols between main text and supplement. Rename or alias `coupling_ceiling()`, `'cov_gradual'` and `design_paper01()` to the paper's terms | gxn1 change for the aliases | None |
| R11 | Add practical guidance on choosing a profile, a half-life and a repeatable share, and on what the low power of the examples implies. Show a gate refusing a matrix | Example of a refused matrix | None |

The stale references to 'panel (a)' of Tables 8 and 9, part of R9, were
fixed on 2026-12-16.

## 4 Proposed outline

The reviewer proposed the following order. The effect on length was
estimated as neutral or two pages shorter.

1. Introduction, ending with the running question: plan a Hybrid trial
   for a treatment effect and a biomarker interaction.
2. The running example and its estimands in words.
3. Building the data-generating process step by step: design and
   clocks, processes and curves, carryover, variances and
   correlations, the biomarker and its profiles, gates with a failing
   example.
4. Estimands and estimators formally.
5. Closed forms, with the derivations in the supplement.
6. Worked examples: parallel-group against longpower, then AB/BA,
   then the Hybrid planning example.
7. What the closed forms and special cases cover, and a verification
   summary.
8. Discussion with practical guidance.

## 5 Decisions (2026-12-16)

a) **R1, outline.** Keep the IMRaD order. Add short gxn1 calls with their
output to each part of section 2.2, and add the figure of the three
process means and their sum on path 1 of the Hybrid design. The
reviewer's running-example outline is not adopted.

b) **R2, the design bias.** No new analysis. State that the 18% is a
property of the naive on-minus-off contrast in the Hybrid design, and say
what would remove it: a term for the period or for time.

c) **R3, the abstract.** Replace the parallel-group example with the
stable-responder result. A repeatable share for the drug response lowered
the Hybrid sample size from 717 to 555 and raised the parallel-group
sample size from 637 to 916. Restate the 18% as the net of a timing part
and an expectancy part.

d) **R5 and R7, the new results.** State in 2.2.5 that the drug-response
variance stays at its full value off drug after the first exposure.
Qualify the claim that the half-life does not enter the variance as a
property of this specification. Keep the factorization and step formula
of the bound in the main text.

e) **R7, other moves.** All four are adopted:

- the ten-studies paragraph moves from 3.3 to the Introduction;
- 3.1 keeps a one-paragraph summary, and its counts go to S-C;
- rows 3 to 5 of the estimand table go, with one sentence naming those
  estimands;
- the interaction-power table goes to the supplement, and its figure
  returns to the main text.

f) **R10, gxn1 names.** Rename with no alias, as for the repeatable
share. `coupling_ceiling()` becomes `feasibility_bound()`, the rule
`'cov_gradual'` becomes `'proportional'`, and `design_paper01()` gets a
name not tied to the paper. The paper's scripts, gxn1shiny and the gxn1
tests must follow. This needs a new gxn1 version.

g) **R11, guidance.** Add a guidance paragraph to the Discussion on
choosing a profile, a half-life and a repeatable share, and on what the
low interaction power implies. Show one refused matrix, with gxn1's
message, in the planning example.

h) **Items without a question.** R4, R6, R8 and the numbering of
equations and tables in R9 are corrections and are made as the review
proposes. The profile figure stays as two panels, as story-14 decided.

## 6 Evidence status

- The review's numerical findings in R4 were checked by the reviewer
  against the stored CSV files and by arithmetic. We have not yet
  rechecked them.
- The 28% timing part in R3 was inferred by the reviewer from the
  parts of the bias. It is not a stored value.
- The length effects are the reviewer's estimates.
