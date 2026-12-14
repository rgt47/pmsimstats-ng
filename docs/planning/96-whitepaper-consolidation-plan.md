# A Plan to Consolidate the pmsimstats-ng Whitepapers into Ten Documents
*2026-12-11 18:31 PST*

**Author.** pmsimstats team

**Purpose.** This plan reduces the whitepaper corpus to ten documents
that a reader can follow from start to finish. It rests on 17 parallel
reviews. Thirteen read every file in `docs/` in full and four read the
mathematics compendium (CM) in full. It states
what the corpus is, what is wrong with it, the ten target documents,
the disposition of every file, the decisions needed before writing, and
the order of work. It supersedes the unexecuted parts of `docs/59`.

## Notation and evidence

This plan introduces no mathematical symbol. Documents are cited as
`docs/NN`, series chapters as `chNN`, `fmN` and `appX`, and target
documents as D1 to D10.

| Label | Meaning |
|------------|----------------------------------------------------|
| survey | reported by a review agent that read the file in full |
| spot-checked | re-read by the author of this plan |
| computed | produced by a word count or `diff` in a survey or here |
| inferred | a judgment from the pattern of the surveys |

Table: Evidence labels used in this plan

Almost every claim below carries the label survey. The review agents
wrote 13 survey files of about 47,000 words in total. They are in the
session scratchpad and are not part of the repository. The author of
this plan spot-checked the reading guide `fm0`, the old-to-new map in
it, the first 200 lines of `docs/59`, and two survey claims (the `ch25`
numbers and the `ch18` size formula, both confirmed; see Section 9).
Section 9 lists what was not checked.

## 1. Findings

### 1.1 Three layers, not one

The corpus has three layers of unequal quality (computed, word counts
on 2026-12-11).

| Layer | Files | Words | State |
|-------------|-------|---------|-------------------------------------|
| `docs/24` to `docs/95` | 66 | 442,000 | the source texts, last edited as late as 2026-12-10 |
| `docs/series/` | 41 | 203,000 | the October refactor of `docs/59` |
| `docs/legacy/` | 34 | 122,000 | archived `.tex` and `.md` documents |

Table: The three layers of `docs/`

The first refactor was only partly executed (survey 10). The series
exists. The sources it was built from were never archived. Twenty-two
series files still contain empty template sections. `docs/60` to
`docs/95` were written after the refactor and were never planned for.

### 1.2 Most series chapters are pasted copies

Eleven surveys that compared a chapter with its source report the same
pattern. The chapter is the source text inside an empty template, with
inline evidence tags added. Nothing was dropped, shortened or merged
(survey, `diff`).

| Series file | Source | Finding |
|----------------------|----------------|-------------------------------|
| `ch11`, `ch15`, `ch16` | `docs/51`, `37`, `39` | verbatim copy, template empty |
| `ch21`, `ch22`, `ch23`, `ch24` | `docs/47`, `56`, `57`, `58` | verbatim copy, 4 diff lines for `ch24` |
| `ch26`, `ch27`, `appH` | `docs/53`, `55`, `26` | verbatim copy, 0 diff lines for `appH` |
| `ch09`, `ch14` | `docs/35`, `38` | about 7,300 of 7,768 words of `ch09` are `docs/35` |
| `ch20`, `ch17`, `ch01`, `ch02` | `docs/45`, `41` to `45` | 85% or more extract |
| `ch05`, `ch12`, `ch13` | `docs/25`, `31` | real rewrites that drop source material |

Table: Series files by relation to their sources

The copies are not neutral. They doubled the word count and they
introduced errors that the sources lack (survey).

- `ch18` gives size 0.10 at kappa 0.78. The formula it states gives
  0.012, and the correct form 2 Phi(-1.96 kappa) gives 0.126.
- `ch19` reads null rejection rates as power and cites a table that does
  not exist.
- `ch25` quotes F1 power 0.71 and 0.58 from 'docs/58 Table 10'. The
  agent found none of these numbers in `docs/58`, which gives 0.627.
  The example is unsupported (spot-checked) and must not be reused.
- `ch28` states the compounding mechanism backwards.
- `ch02` has an arithmetic slip (1.2e-6 for 9.5e-7), and `ch09` labels
  non-separable ceiling values as separable.

The consequence for this plan is direct. The consolidation builds from
the top-level sources and treats every series chapter as a pointer, not
as a base text. Only `ch05` and `ch12` are used as drafts, after
correction.

### 1.3 Redundancy

The surveys found these clusters of overlap (survey).

- `docs/24` and `docs/31` share about 5,700 words (57% of `docs/24`).
  The `docs/31` copy predates the corrections in `docs/24`.
- Seven different lists of the differences between the package and the
  published process exist (`docs/32`, `legacy/54`, `docs/36`, `ch03`,
  `ch04`, `ch28`, `CLAUDE.md`). No table reconciles them.
- The recommended analysis is stated six ways, with about 24
  'superseded by F1' patch notes across `docs/41` to `docs/49`.
- The coupling ceiling appears as 0.256, 0.291, 0.346, 0.440, 0.456,
  0.474, 0.480 and 0.518. Each is correct for one construct and one
  correlation. Several files compare values at different correlations
  without saying so.
- Package implementation status is kept in at least five files, each
  with its own date, and four of them are now stale.
- `docs/42` and `docs/40` repeat tables. `docs/88` and `docs/92`
  overlap, and `docs/92` supersedes `docs/88`.

### 1.4 Uneven exposition and mathematics

The corpus spans five levels of exposition and mathematics (survey).

| Level | Examples |
|-------|------------------------------------------------------------|
| 1 to 2 (tutorial, exercises) | `docs/63`, `67`, `68`, `76` |
| 3 (working statistician) | `docs/41`, `42`, `45`, `47`, `57`, `58` |
| 4 to 5 (dense derivation) | `docs/35`, `37`, `81` Appendix L, `docs/31` Part V |

Table: Exposition level across the corpus

The unevenness is within documents as well as between them. `docs/81`
mixes durable theory with a revision record. `docs/36` mixes a defect
analysis with a power study. Section 4.3 sets one skeleton for all ten
documents to correct this.

### 1.5 Stale and inconsistent content

Several documents state facts that the project `CLAUDE.md` now
contradicts (survey).

| Statement in the corpus | Current rule | Files affected |
|---------------------------|----------------------|--------------------|
| fixed analysis half-life 0.5 week | 0.2 week (2026-10-11) | `fm1`, `legacy/50`, `docs/46`, `47`, `56`, `57` |
| randomized path allocation is part of the refined process | dropped 2026-10-21 | `fm1`, `fm2`, `appD`, `docs/57` |
| non-PD matrices are silently repaired | stop by default (2026-10-26), repair locked off (2026-10-28) | `docs/38`, `44`, `51`, `35`, `fm1`, `ch10` |
| 15.4% and 6.9% matched-N loss narrated in `fm1` | not narrated in any live manuscript | `fm1`, `ch07` |
| recommended analysis F1 | F1A0B provisional, F1 fallback; papers use G9, G10, A4b | `ch17`, `ch22`, papers 02, 08, 10, 11 |

Table: Statements the current project rules contradict

Two further problems matter more than the stale text.

1. Two of the three response-parameter sets used in the compendium have
   no scientific basis (`docs/70`, `docs/74`). The series never says so.
   `fm1` does not say whether the stress-test numbers survived the
   reruns that followed (survey 12, unresolved).
2. `docs/92` withdraws claims that `docs/81` and `docs/84` still make.
   It removes the recursive carryover form, drops the 0.1-week half-life
   and replaces the correlation rule. Under the new rule Hybrid power
   falls from 0.721 to 0.427, so the tables of `docs/81` are
   provisional.

### 1.6 Content that has no home and must be kept

The surveys identified material that exists in one place only and that
the series omits.

- `docs/61`: the `c.cfct` bug that halves cross-factor correlations at
  lag above 0. It recurs in papers 05, 06, 08, 09, 13 and 14.
- `docs/69`: the CSP 563 calibration data (SBP interaction +0.25 per
  10 mm Hg, 95% CI -2.72 to 3.21).
- `docs/31` Part V and Section 20: the paper 13 and 14 reductions, the
  Schur complement ceiling and 'flattening versus removing'.
- `docs/41` Propositions 1 to 5, the KR versus CR2 comparison, the
  shared-slope result and the $D_{bc}$ pre-exposure defect (`docs/45`
  Sections 4.2, 6, 8).
- `docs/37` Section 6: the only check of closed-form power against
  simulation (283 cells of 5,000 trials, 16 of 566 beyond 2 SE, largest
  absolute z 2.83).
- `legacy/54` Section 3.6.2: the $D_{bc}$ never-treated bug.
- `legacy/09a` Section 5.1: the half-life misspecification bias table
  (-2% to +32%), which bears on the fixed 0.2-week policy.
- `docs/79`: paper 02's extension-study results, which exist only in a
  response letter.

### 1.7 The mathematics compendium

CM is `analysis/report/compendium-mathematics.tex`. It has 8,757 lines
(`docs/59` says 8,723), five parts and 23 sections. Four reviews read
it in full against `NOTATION.md` and the overlapping `docs/` sections
(survey, 2026-12-11). It was not part of the first 13 reviews.

CM is the best copy of most formulas. It holds the notation of
2026-10-09, the exact E9b variance split, the F1 residual-bias formula,
the sign-symmetry proof, the optimal contrast, the cycle-count
derivation and the full ceiling tables. Its ceiling values agree with
`docs/34`, `35`, `36` and `65` on every value the reviewer checked. Its
kappa size formula is correct (line 7663, 2 Phi(-kappa t), spot-checked).
It reproduces the `docs/37` Section 6 validation block value for value,
labeled as quoted.

CM is not current. It stops at `docs/52` and has none of the 2026-12
additions (gradual onset, estimand units, baseline-row labels). Its main
problems are these (survey).

- Lines 541 to 542 still list randomized path allocation in the refined
  process (spot-checked). It was dropped on 2026-10-21.
- The stress-test section states anchored carryover at lines 7865 to
  7868 and compounding at line 7917.
- The F1 of the stress-test section uses a 0.5-week half-life and a
  0.25 grid, where `CLAUDE.md` sets 0.2 week.
- The main-effect section (lines 8291 to 8302) uses the old days-based
  DGP, where `docs/58` uses the refined process in weeks.
- Lines 3317 to 3331 and 3371 to 3374 say the package repairs matrices
  silently.
- Lines 2434 to 2437 and 2787 to 2790 say c_bm = 0.6 is infeasible at
  every half-life. Its own table at line 2758 lists 0.609 for OL+BDC.
- All closed-form tables in Part III use compound symmetry or AR(1) at
  correlation 0.8. None covers the refined process. `docs/92` reports
  0.427 for Hybrid under the new gradual-onset rule, against 0.721 here.
- Line 4623 gives '54%' for the CO path-mean term. The correct figure is
  54% of the within-path variance, about 35% of the residual variance.
- Twenty-two notation differences from `NOTATION.md`, four unassigned
  symbols, and 38 inline dated `\note{}` blocks.
- It misdescribes `docs/57` Section 4 (lines 8099 to 8105) and uses two
  G numberings (line 6657 against line 7999).

CM lacks the following, so documents must keep them: the KR against CR2
result, the `docs/57` methods, the `docs/58` Propositions 1 to 7, the
`docs/65` boundary result, the `docs/61` bug, the step-to-graded patch
code, the treatment-effect power of `docs/81` Appendix L, and the
refined-process ceilings at half-life above 0 for the separable form.
One reviewer computed the last as Hybrid 0.4801, 0.4852, 0.5182 and
0.547 at half-lives 0, 0.2, 0.5 and 1 (survey, recomputed in R, not
independently re-run). This confirms 0.518 in `docs/65`. The explanation
that `docs/65` gives for the gap is wrong, because the rise comes from
the half-life alone.

## 2. Principles

1. Build from the top-level sources. Do not extend the series scaffolds.
2. Edit in place. Do not recopy a source into a template. The copy
   method doubled the word count in October.
3. State each result once, in one document, and point to it from
   elsewhere. Each coupling ceiling, each analysis definition and each
   parameter set has one home.
4. Write the corrected text clean. Move dated correction notes to the
   errata register in D10.
5. Stamp every result with its evidence regime: stored run (recursive
   carryover, fixed allocation), anchored rerun, or refined process, and
   whether it predates the parameter-set remediation.
6. Separate durable knowledge from paper management. Revision plans,
   collaborator responses and readiness assessments leave the
   whitepaper set.
7. Keep one skeleton, one notation and one voice across all ten
   documents (Section 4.3).
8. Do not carry forward any number that a survey found unsupported
   (the `ch25` example, the `ch22` appended subsection, `ch19`, `ch18`).
9. CM is the fixed mathematical reference. A document's annex states
   only what CM lacks and cites CM by section label for the rest. An
   error in CM is corrected once in CM, never separately in the annexes.
   The `ch18` and `ch25` failures show what happens when a formula is
   copied instead of cited.

## 3. The ten documents

The surveys tested the draft ten-part structure. They agreed on the
core and proposed four changes, all adopted below: split the analysis
material into theory and evidence, split half-life selection into
main-effect and interaction parts inside one document, add a home
outside the set for manuscript management, and split the project record
into live registers and a frozen record.

| ID | Title | Target words | Level | Main sources |
|----|----------------------------------|--------|---------|----------------------|
| D1 | Orientation: question, designs, conventions | 8,000 | 1 to 3 | `docs/29`, `NOTATION.md`, `fm2`, `ch01`, `ch02`, `legacy/50` |
| D2 | The published process and its defects | 10,000 | 3 | `docs/53`, `55`, `36` Sections 1 to 5, `ch03`, `ch04`, `legacy/54` |
| D3 | The refined process | 14,000 | 3 | `docs/24`, `25`, `32`, `44`, `51`, `91`, `93`, `ch05` to `ch08`, `ch10` |
| D4 | Covariance, ceiling and closed-form power | 11,000 | 3 to 5 | `docs/35`, `34`, `37`, `65`, `78`, `63`, `76`, `81`; formulas by pointer to CM |
| D5 | Trial design and efficiency | 9,000 | 3 | `docs/39`, `40` Sections 2 to 7, `68`, `85` Section 4 |
| D6 | The analysis model | 14,000 | 3 to 4 | `docs/41`, `42`, `45`, `48`, `49`, `56`, `77`, `86`, `87`, `26`, `31` |
| D7 | Evidence: covariance study and stress test | 12,000 | 3 | `docs/43`, `45`, `46`, `47`, `36` Section 6, `ch13` |
| D8 | Choosing the half-life and testing the main effect | 14,000 | 3 to 4 | `docs/57`, `58`, `62`, `64` |
| D9 | Applied guide: tutorials, real trials, software | 14,000 | 1 to 3 | `docs/67`, `68`, `76`, `69`, `84`, `94`, `56` recipe |
| D10 | Registers and project record | 10,000 | 2 to 3 | `appA` to `appD`, `appG`, `docs/59`, `61`, `70`, `74`, `95` |

Table: Target documents (inferred sizes)

The total is about 116,000 words, against 442,000 in the numbered
sources and 767,000 in all three layers. The target is a cut of roughly
74% from the numbered sources. CM is not counted. It stays as the
fixed reference, and D4 shrinks by 5,000 words because its formulas
become pointers to CM. The new CM Part (decision 11) will take material
from D3 and D4. Their targets of 14,000 and 11,000 words stay as
estimates until that Part is scoped, and the reductions are not yet
quantified. The cut comes from removing copies,
patch notes, planning text and paper management, not from dropping
results. Section 5 lists the sources of the larger cuts.

### 3.1 Scope of each document

**D1, Orientation.** The question, the trial designs and exposure
clocks, a short executive summary written against current evidence, the
reading guide, conventions (notation pointer, evidence labels, Monte
Carlo conventions), and the lexicon. It also holds the one table of
parameter sets (published, `simcore2026`, unit-test fixture, CSP 563).

**D2, Published process.** Provenance of commit `58b32a9`. The two
defects explained in full: step coupling (`docs/55`) and compounding
carryover (`docs/53`). The positive-definiteness analysis. It ends with
the reconciliation table of Section 6.2, which replaces the seven lists.

**D3, Refined process.** The specification, each choice with its
rationale (`docs/32`), the response components and Gompertz curve,
carryover on the mean, the interaction architectures and the estimand
units (`docs/78`), the profile choice for gradual onset, the feature
framework (renamed 'DGP feature framework', seventeen features), the
roadmap table with a status column checked against the code, and the
pharmacodynamic proposal (`docs/38`) as an appendix marked unsimulated.

**D4, Theory.** Estimands first. Then the response covariance, the
separable form, the ceiling ledger (Section 6.1), closed-form power,
the coupling gap, and the check against simulation. `docs/63` supplies
the plain-language section. Schedule effects on the ceiling
(`docs/34` Section 5) move to D5.

**D5, Design.** Design efficiency, schedule choice, the Hybrid design
and why it identifies the interaction, switch counts, and the worked
prazosin derivation. It uses the refined process, so `docs/39` needs
its correlation changed from 0.8 to 0.7 and its mean-moderation
construct restated.

**D6, Analysis model.** Exposure coding, time adjustment, baseline as
covariate and as a row, cluster-robust inference (KR against CR2), the
prognostic biomarker and the shared slope, why F1 works, the
decomposition and reduction results, and the classical RM-ANOVA
equivalent as an annex. It states F1 and its status once. Earlier
recommendations appear in one table of superseded analyses with the
reason for rejection.

**D7, Evidence.** One shared size and power criterion. The protocol of
record for the stress test, results from the rerun with stored values
beside them, the covariance study, the configuration study of
`docs/36`, and the dropout table (F1 0.424, 0.352, 0.319 against S
0.499, 0.455, 0.418, MCSE about 0.021). An evidence-status page opens
the document and states which runs predate the parameter-set
remediation.

**D8, Half-life and main effect.** Two parts with a shared preamble on
the F-family naming. Part A covers the interaction (`docs/57`,
`docs/62`, `docs/64`). Part B covers the main effect (`docs/58`). The
two parts reach opposite conclusions on whether a null-model selection
exists, and the preamble must say so. The main-effect model is renamed
with the `M-` prefix to end the 'F1' collision.

**D9, Applied guide.** Three tutorials (`docs/67`, `68`, `76`) with
their tables regenerated under the final analysis labels. The recipe and
worked examples of `docs/56`. A rewritten real-trial chapter. The CSP
563 calibration data. A software chapter on gxn1 (`docs/84`, `94`), and a
pointer to the simulation-host workflow.

**D10, Registers and record.** Live registers: open items, analysis ID
registry, errata, bibliography, parameter provenance. Frozen record:
decision history, the conflict register CR-01 to CR-56 and the gap list
from `docs/59`, the legacy note (two pages), the literature and novelty
record from `docs/81`, and the builder verification log.

### 3.2 Outside the set

Manuscript management does not belong in the whitepaper set. The
surveys named these files (survey 10, 11, 05).

| Destination | Files |
|--------------------------|------------------------------------------------|
| `analysis/report/01-*/revisions/` | `docs/82`, `83`, `88`, `89`, `91` (collaborator thread), `92` |
| `analysis/report/02-*/revisions/` | `docs/79`, `80`, `87` (decision framing) |
| `docs/reviews/` | `docs/pub_review_whitepaper_2026-12-02.md`, `docs/pub_review_whitepaper_2026-12-06.md`, `docs/95` |
| `docs/ops/` | `docs/71`, `72`, `73`, `74` (host and rerun logs), `docs/60` |
| `docs/proposals/` | `docs/90` |
| delete after harvest | `docs/59`, `docs/66`, `docs/75` |

Table: Files that leave the whitepaper set

Move first, then harvest. Several carry numbers that must survive:
paper 02's extension study (`docs/79`), the correlation and gradual-rule
numbers (`docs/92` items 19, 21, 22), the cross-paper disagreement table
(`docs/95`), the paper 10 published-set rerun (kappa 1.042, CR2 size
0.044) and the host benchmarks (`docs/74`).

### 3.3 What each document cites from CM

Each annex cites CM by section and keeps only what CM lacks (survey).

| Document | Cites CM for | Annex keeps (CM lacks) |
|----|------------------------------------|----------------------------------|
| D2 | recursion identity, ratio-graded coupling, silent repair, published compound-symmetry construct, the 2024 revision | code archaeology and paired simulations (`docs/53`), step-coupling power tables (`docs/55`), `c.cfct` bug (`docs/61`) |
| D3 | Gompertz, clock and exposure, carryover on the mean, two architectures, dual-channel, latent reading, PD model, further features | gradual-onset profile (`docs/91`, `93`), estimand units (`docs/78`), `docs/38` Sections 8 to 10, `docs/51` Sections 20 to 22 |
| D4 | closed-form theory subsections (moments, gap, graded, equivalence, validation), ceiling tables | `docs/65` boundary and prognostic ceiling, refined-process ceilings at half-life above 0, patch code, 72-cell tables, treatment-effect power |
| D5 | design efficiency, search, optimal contrast, cycle count | regime restatement at correlation 0.7, narrative and figures of `docs/39` |
| D6 | baseline propositions, exact E9b split, leak formulas, RM-ANOVA, sign symmetry, partitioning | KR against CR2 (`docs/45` 4.2), CR2 recipe, F1 definition and the 0.2-week policy, `docs/56` Sections 3.3 and 6 |
| D7 | performance definitions, size-adjusted power, McNemar rule, kappa and size formula, dropout mechanisms | run tables, evidence-regime stamps, the dropout table |
| D8 | main-effect and selection derivations, once CM's main-effect DGP is replaced | `docs/57` Methods 1 to 8, `docs/58` Propositions 1 to 7, closed-form power, randomization tests |

Table: Division of mathematics between CM and the documents

## 4. Method

### 4.1 One writer per document, one referee per document

Each document is written from named sources by one agent or author.
A second reader then checks every number against its source, using the
number-trace table of Section 4.4.

### 4.2 Two tiers of mathematics

Each document has a main text at level 3 that a working statistician
can follow without the annex. Derivations at level 4 or 5 go in a
mathematical annex at the end of the document. Tutorials in D9 stay at
level 1 to 2 and point to the annexes. This ends the mixing of levels
inside single documents.

### 4.3 One skeleton

Every document uses the same sections.

1. Purpose, prerequisites and the evidence regime of its results.
2. Summary of findings in one page, written for a clinician.
3. Main text.
4. Limitations stated where they apply.
5. Mathematical annex.
6. Reproduce: script, output file and run identifier for each table.
7. Numbered closing points.

Prose follows `analysis/report/STYLE.md`: short declarative sentences,
no semicolons joining clauses, no rhetorical questions, and every number
with its MCSE or replicate count.

### 4.4 Number-trace table

Every table in D4 to D8 gets one row in a trace table: document, table,
source file, script, output file, run identifier, evidence regime. The
trace table lives in D10. It is the control that was missing in October,
when tags cited tables that did not exist.

## 5. Disposition of every file

'Base' means the source is the starting text. 'Absorb' means selected
sections are merged. 'Out' means the file moves out of the set (Section
3.2). 'Archive' means it moves to `docs/legacy/` after harvest.

### 5.1 Numbered documents

| Doc | Destination | Note |
|-----|-------------|------------------------------------------------|
| 24 | D3 base, D9 | pedagogy and worked examples. Canonical over 31 |
| 25 | D3 absorb | Gompertz literature and alternatives, Sections 2 to 7 |
| 26 | D6 annex | RM-ANOVA derivation. CM has the better copy, so cite it |
| 27, 33 | no action | already in `analysis/report/05-*/planning/` and `01-*/revisions/`. CM cites both. Cycle-count result of `docs/27` is corrected in CM |
| 28 | archive | 40% duplicated in 31. Section 5 to 6 to D5 |
| 29 | D1 base | lexicon. Apply the tau-squared fix held only in `appE` |
| 30 | D10 | execution record only |
| 31 | D6, D3 | Parts I to III dropped. Part V, Section 11, Section 20 kept |
| 32 | D3 | rationale, rewritten against the 2026-10 definition |
| 34 | D4, D5 | formula and ceilings to D4, Section 5 schedule levers to D5 |
| 35 | D4 base | derivation spine |
| 36 | D2, D3, D7, D10 | Sections 1 to 5 to D2, Section 6 to D7, errata to D10 |
| 37 | D4 base (narrative) | formulas and Sections 4 and 5 become pointers to CM. Section 6 validation kept. Appendix A patch code kept, narrative to D2 |
| 38 | D3 annex | proposal, never simulated |
| 39 | D5 base | update correlation to 0.7 |
| 40 | D5, D6 | Sections 2 to 7 to D5, Sections 8 to 10 to D6 |
| 41 | D6 base | Propositions 1 to 5, Sections 2 to 7 |
| 42 | D6 absorb | merge with `docs/45` Section 4.4 |
| 43 | D7, D10 | dimensions table to D7, registry to D10 |
| 44 | D3 | roadmap table. Status verified against code |
| 45 | D6, D7 | Sections 2 to 6, 7, 8 to D6. Covariance study to D7 |
| 46 | D7 base | protocol. Amendments to an appendix |
| 47 | D7 base | rebase on rerun tables, stored values beside |
| 48 | D6, D7 | Sections 1 to 3 to D6. Symmetry screen to D7 |
| 49 | D6 | residual-bias formula, expectancy term |
| 51 | D3 base | rename to seventeen features |
| 53 | D2 base | compounding recursion |
| 55 | D2 base | step coupling. Section 7.2 corrects the 'any half-life' claim |
| 56 | D6, D9 | Sections 3, 7 to D6. Sections 4, 8 recipe to D9 |
| 57 | D8 base | edit in place. Cut to about 8,000 words |
| 58 | D8 base | edit in place. Cut to about 7,000 words |
| 59 | harvest, delete | keep CR register, redundancy map, gap list in D10 |
| 60 | out (`docs/ops/`) | 2026-10-25 and 10-26 findings to D10 errata |
| 61 | D10 errata | with a note in D2 and D3 |
| 62 | D8 absorb | F-family catalog and criteria |
| 63 | D4 | plain-language section. Fix 'rho_cs = 0.8' notation |
| 64 | D8 absorb | fix run-time arithmetic and references line |
| 65 | D4, D7 | boundary result to D4, jobs 28 and 30 to D7. Fix attribution |
| 66 | delete | superseded by 95 |
| 67 | D9 tutorial | update to current A-series and baseline row |
| 68 | D9, D5 | resolve Tables 9 and 10 conflict (0.854 against 0.900) |
| 69 | D9 whole | CSP 563 calibration |
| 70 | D10, out | three parameter sets to D10. Plan out |
| 71, 72, 73 | out | operations. 72 leaves a pointer in D9 |
| 74 | D10, out | provenance facts and benchmarks kept |
| 75 | delete | superseded by 95 |
| 76 | D9 tutorial, D4 | estimand and band-width |
| 77, 86 | D6 | merge into one baseline-row subsection |
| 78 | D4 | estimand units: raw unit against per SD |
| 79 | out, harvest | extension-study numbers to D6 and D7 |
| 80 | out | executed plan |
| 81 | D2 to D5, D10, out | durable parts kept. Appendices B to K cut. Provisional |
| 82, 83 | out | paper 01 |
| 84 | D9 base | gxn1 design, parity ladder, benchmark |
| 85 | D5, D10 | Section 4 to D5. Section 3 to bibliography. Rest out |
| 87 | D6, out | evidence sections to D6, decision framing out |
| 88, 89 | out, archive | superseded |
| 90 | out (`docs/proposals/`) | new-paper proposal |
| 91 | D3, out | Sections 5 to 7 to D3. Collaborator thread out |
| 92 | out, harvest | numbers to D3 and D4 |
| 93 | D3 | profile choice |
| 94 | D9, D10 | design to D9, status table to D10 |
| 95 | out (`docs/reviews/`) | cross-paper disagreement table to D10 |

Table: Disposition of `docs/24` to `docs/95`

Several `docs/` sections that CM duplicates become pointers. These are
`docs/34` (formula, tables), `docs/35` Sections 4.2 to 4.8 and 6,
`docs/36` Appendix A.5 to A.7, `docs/38` Sections 3 to 7, `docs/39`
Sections 3 to 8, `docs/40` Sections 3, 5, 6, `docs/41` Propositions 1
to 5, `docs/42` Section 4, `docs/48` Section 4 and `docs/51` Sections 13
to 18. CM is the better copy for formulas in each case (survey).

### 5.2 Series and legacy

| File | Action |
|----------------------|------------------------------------------------|
| `fm0`, `fm1` | rewrite as D1 reading guide and summary. `fm1` is stale |
| `fm2` | keep conventions in D1. Fix the MCSE error and evidence labels |
| `ch01`, `ch02` | rewrite into D1. Fix `ch02` slips |
| `ch03`, `ch04` | draft for D2. Fill the empty sections |
| `ch05`, `ch12` | drafts for D3 and D6 after correcting the errors listed |
| `ch06`, `ch07`, `ch08`, `ch10` | draft for D3. Deduplicate tables. Fix units |
| `ch09`, `ch14` | drop. Salvage the ceiling table once, relabeled |
| `ch11`, `ch15`, `ch16`, `ch21` to `ch24`, `ch26`, `ch27`, `appH` | delete after the replacement exists |
| `ch13` | keep the dropout table for D7. Remove the unsupported mechanism |
| `ch17`, `ch19`, `ch20` | drop |
| `ch18` | rebuild with the correct kappa formula |
| `ch25` | rewrite. No number from the current text survives |
| `ch28` | rewrite from `docs/53` and `docs/55` Section 9 |
| `appA`, `appB`, `appC`, `appD` | rebuild as D10 registers |
| `appE`, `appF` | drop. `docs/29` and `STYLE.md` are the bases |
| `appG` | verify against the `.bib` files. 23 listed against 50 claimed |
| `appI` | shrink to a two-page note in D10. Delete Section 11 |
| `appJ` | pointer in D9 |
| `legacy/23` | keep until D10 holds Sections 8, 11 and 13 and the lost tables |
| other `legacy/`, `archive/` | stay archived. Legacy of lasting value is in Section 1.6 |

Table: Disposition of the series and legacy layers

### 5.3 The compendium

`analysis/report/compendium-mathematics.tex` stays where it is as the
fixed mathematical reference. It is not moved, split or merged. Its
corrections (Section 6.6) are made in place before any annex cites it.
The `docs/59` description of it (8,723 lines, four parts) is out of
date. It now has 8,757 lines, five parts and 23 sections.

## 6. Ledgers to build first

Five ledgers settle the conflicts that recur across files. A sixth, the
CM correction list (Section 6.6), makes the reference citable. Each is
built once and then cited. They are the first deliverable of the work.

### 6.1 Coupling ceiling ledger

One table. Rows are the construct (published compound symmetry,
non-separable `covar`, separable AR(1)). Columns are the correlation
(0.7, 0.8) and the design (CO, Hybrid, OL+BDC) at half-life 0, with
half-lives 0.5 and 1 as a second block. The survey reconstructed these
entries from `docs/34`, `docs/35` and `docs/65`.

| Value | Construct | Correlation | Source |
|-------|------------------------------|--------|-----------------|
| 0.256 | published, compound symmetry | 0.8 | `docs/34` 4.4 |
| 0.346 | published, compound symmetry | 0.7 | `docs/34` |
| 0.291 | `covar`, non-separable | 0.8 | `docs/34` 4.4 |
| 0.440 | separable AR(1) | 0.8 | `docs/35` 6 |
| 0.456 | `covar`, non-separable | 0.7 | `docs/34` |
| 0.474, 0.480 | separable AR(1), OL+BDC and Hybrid | 0.7 | `docs/35` 6 |
| 0.518 | separable, half-life 0.5, c_1 0.2 | 0.7 | `docs/65` |
| 0.4801, 0.4852, 0.5182, 0.547 | separable, Hybrid, half-lives 0, 0.2, 0.5, 1 | 0.7 | recomputed by a CM reviewer |
| 0.609 | separable, OL+BDC, half-life 2 | 0.8 | CM line 2758 |
| 0.274, 0.307, 0.369 | graded, compound symmetry | 0.8 | CM lines 4962 to 4963 |
| 0.893 | published step coupling | 0.8 | CM lines 4962 to 4963 |

Table: Ceiling values by construct (survey, deterministic, no MCSE)

CM's tables `ce-ceilings`, `inve-config` and `inve-crossed` are the body
of this ledger. The ledger adds three columns to them: half-life,
correlation and source line. The refined-process block (correlation 0.7,
half-life above 0) is the one part CM lacks.

### 6.2 Differences-from-published reconciliation

Rows are components (within-factor form, cross-factor form, coupling
rule, carryover recursion, visit-1 coupling, scale factor, repair
behavior, exposure variable). Columns are `58b32a9`, the 2024 head and
the refined process. It replaces the seven lists of Section 1.3.

### 6.3 Analysis label map

One map from F, G, A, E and M labels to model specifications, with the
status of each. It resolves the six statements of the recommended
analysis and the F1 collision.

The map must also include CM's labels. CM has two G numberings (paper
02 G1 and G2 at line 6657, stress-test G1 and G2 at line 7999). It maps
G9 to E7cr2 where `NOTATION.md` has G10 for the null CR2 analysis. Its
F1 uses a 0.5-week half-life where `CLAUDE.md` uses 0.2 week, so the
map must say which F1 each CM table describes.

### 6.4 Parameter-set table

The published set (TV max 6.506, rate 0.35, SDs 10, 10 eta, 8), the
`simcore2026` set (SDs 6, 2, 8), the unit-test fixture, and the CSP 563
set. Each row says which results used it.

### 6.5 Evidence-regime register

One row per stress-test and covariance-study run. Columns: carryover
form (recursive or anchored), allocation (fixed or randomized),
parameter set, half-life policy, and whether the result survived the
remediation. This answers the open question of survey 12. The CM
stress-test tables are one row: recursive carryover, fixed allocation,
0.5-week analysis half-life, pre-remediation parameter set. The
2026-10-15 rerun is a second row. CM line 719 to 720 (driver set) also
needs a row, because the set has no scientific basis (`docs/70`).

### 6.6 CM correction list

A sixth ledger, to be applied in CM before annexes cite it (survey,
line numbers from the four compendium reviews).

1. Lines 541 to 542: delete 'randomized path allocation'. Line 546:
   restate configurations D and E per `NOTATION.md`.
2. Glossary: add A0 to A6 and A0b to A4b, retire E4 to E6, mark E8
   unassigned. Add missing rows for sigma_BR, d_t, n_on, n_off, mu_last
   and s_f. Remove 'model-based' for kappa.
3. Collisions: w_t, Delta w_t and w_A; h_t and h(t); f at lines 3717 and
   3743; omega, G, R and a; A (amplitude) against the AR(1) matrix A at
   line 6218; rho against rho_cs at line 7066.
4. Lines 628 to 652, 802 to 810, 1707 to 1713: mark as historical.
   `docs/40` is already corrected and commit `8609f12` was inspected in
   `docs/53` and `docs/55`.
5. Lines 706 to 723: note that the driver parameter set has no basis.
6. Lines 2434 to 2437 and 2787 to 2790: scope the infeasibility of
   c_bm = 0.6 to half-lives up to 1, or state 0.609 at half-life 2.
7. Lines 3317 to 3331 and 3371 to 3374: replace the repair status with
   the stop default (2026-10-26) and the repair lock (2026-10-28).
8. Line 3817: 'recursive' contradicts the caption. Lines 4244 to 4249:
   remove or flag the '+0.6' correlation.
9. Line 4506: the local-symbols sentence contradicts `NOTATION.md`.
   Lines 4623 to 4624: '54%' is of the within-path variance. Line
   4680: the displayed mean is the compounding recursion.
10. Lines 6549 to 6559 and 7917 to 7927: state one carryover regime.
    Lines 6572 to 6598: define F1 and F1A0B and the 0.2-week policy.
    Lines 7988 to 8110: update the half-life and grid or label them
    'stored run'. Lines 8099 to 8105: correct the `docs/57` description.
    Lines 8291 to 8302: replace the DGP with the `docs/58` model.
11. Add one sentence to the closed-form section stating that its power
    tables are for the published construct, with the 0.427 value of
    `docs/92` for the new gradual-onset rule.
12. Move the 38 dated `\note{}` blocks in lines 2138 to 4480 to the D10
    errata register and print the clean text. Reconcile '40 of 162'
    (line 2264) with '20/54' (line 2830).

**Status, 2026-12-11.** Groups 1, 2, 4 to 9 and 11 were applied to CM.
Group 3 was applied in part. Group 10 was applied except for the
main-effect DGP. Group 12 was applied for the '40 of 162' count only.

- Group 3. Done: `\Delta w_t` is now `d_t`, `w_A` is now `\chi_A`,
  the stale `f` is `h`, the amplitude `A` of the Paper 12 screen is
  `\operatorname{gap}`, the compound-symmetry passage uses `\rho_{cs}`,
  the exposure profile `h_t` is now `\Pi_t` and the RM-ANOVA effect
  `\phi_j` is now `\vartheta_j` (decided 2026-12-11). All are registered
  in `NOTATION.md`. Update, 2026-12-13: the sensitivity `\omega_i` is
  now `\varsigma_i`, the product `G` is `\Gamma`, the responder label
  `R_i` is `Z_i` and the ceiling scalar `a` is `\mathsf{a}`
  (commit `6dd8a4e79`). The stress-test index `a` stays an index
  (decided 2026-12-13). `\omega` keeps its eigenvalue and
  measurement-error meanings, and D8 keeps its log half-life use.
- Group 8. The '+0.6' correlation is flagged as not reproduced, and not
  removed.
- Group 10. The F1 and F1A0B definitions, the 0.2-week policy and the
  regime of the stress-test figures are stated. The main-effect DGP
  (Paper 04's linear model in days) is not replaced. A scope note says
  it differs from the `docs/58` model, because Paper 04's driver was not
  checked.
- Group 12. The 38 dated `\note{}` blocks were not moved, because D10 does
  not exist yet and deleting them would lose the record. They stay in CM
  until the errata register can receive them.
- Checks. CM compiles with `pdflatex` (110 pages, no errors). The
  notation lint reports the same 25 `bare-E-expect` items as before the
  edits. `compendium-mathematics.pdf` in the repository was not
  rebuilt.

## 7. Decisions needed before writing

These are conflicts that the surveys could not settle from the files.
Each changes what a document says.

1. **Which analysis is recommended.** F1 and F1A0B (`CLAUDE.md`), G9 and
   G10 (papers 08, 10, 11), or A4b (paper 02). D6 cannot be written
   until the label map of Section 6.3 is agreed.
   *Decided 2026-12-11:* F1 at a fixed 0.2-week half-life is the
   recommended analysis, with F1A0B provisional. Papers that use G9, G10
   or A4b receive the label map of Section 6.3.
2. **F1A0B power.** `docs/57` reports a gain (0.500 against 0.352 at
   true half-life 2, c_bm 0.45). `CLAUDE.md` says `docs/64` found no
   power advantage over plain F1. Both may be true at different cells,
   but the text must say which.
   *Decided 2026-12-11:* report both by cell, with N and replicate count,
   and state that the two results have not been reconciled. Claim
   neither a general gain nor its absence.
3. **Compounding defect numbers.** `docs/92` removes the recursive form
   that `docs/81` uses for the 29%, 17% and 19% losses. Decide whether D2
   keeps these numbers.
   *Decided 2026-12-11:* rerun first, then keep. The rerun with
   `50-matrix-cells-gxn1.R` reproduced the stored closed-form files
   exactly (five files, maximum absolute difference 0). At a 2-week
   half-life it gave carryover parts of 0.895 against 0.637 (single
   cycle, 28.8% lower), 1.326 against 1.099 (two cycle, 17.2%) and 4.282
   against 3.464 (Hybrid, 19.1%), anchored against compounding. D2 keeps
   the 29%, 17% and 19% as values of the published process, which uses
   the compounding form, with the rerun as their source. The Hybrid
   figure is the reduction in the carryover part. The reduction in the
   total Hybrid bias is 14.7% (5.569 against 4.751). The Monte Carlo
   files of the rerun were not yet compared when this was recorded.
4. **Gradual-onset rule.** The correlation rule and the 0.1-week
   half-life differ between `docs/81`, `docs/91` and `docs/92`.
   *Decided 2026-12-13:* Rule 2, the correlation proportional to the
   drug-response mean (gradual or trajectory in `docs/91` and `docs/93`).
   Rule 1, the decayed rule, stays in D3 and D4 as the published-process
   comparison. D3 and D4 need edits to state Rule 2 as the refined
   process. Unverified: which stored runs used which rule.
5. **Stress-test numbers after remediation.** Decide whether D7 reports
   stored, anchored or remediated runs, or reruns what is missing.
   *Decided 2026-12-13:* rerun at the grid {0, 0.2, 0.5, 1, 2} weeks with
   committed code. This joins the rerun of decision 6. Stored runs are
   not carried into D7 as results.
6. **Half-life policy.** Confirm 0.2 week throughout, with 0.5 shown only
   as a stress-test value.
   *Decided 2026-12-11:* rerun at 0.2 week with the grid
   {0, 0.2, 0.5, 1, 2} before the stress-test chapters are written. The
   stored 0.5-week runs are not carried into D7 or D8 as results. This
   second rerun also holds D7.
7. **Paper 01 against paper 15.** The G10 null rate is 0.108 and 0.110
   in one and 0.038 to 0.062 in the other (`docs/75`). `docs/95` does
   not resolve it.
   *Decided 2026-12-13:* reconcile by rerun. One driver gives one G10
   null rate with its MCSE and replicate count. The driver is not yet
   chosen. Until the rerun, D3 and D4 state both ranges as unresolved.
8. **`legacy/23`.** Keep it, or move its unique tables into D10 and
   retire it.
   *Decided 2026-12-11:* retire it. Its unique tables move to D10.
9. **Delete or archive.** The plan assumes `git mv` to `docs/legacy/`
   for retired top-level sources and `git rm` for series copies. Git
   history keeps everything.
   *Decided 2026-12-11:* archive, not delete. `docs/series/` stays until
   each consolidated document exists, then moves to `docs/legacy/` with
   a banner. This replaces the `git rm` assumption for series copies.
10. **Which closed form D4 reports.** CM's power tables are for the
    published compound-symmetry construct. `docs/92` reports 0.427
    for Hybrid under the new gradual-onset rule against CM's 0.721.
    Decision 4 blocks D4, and D4 needs this choice too.
    *Decided 2026-12-13:* D4 reports 0.427 and 0.110 as primary, with
    0.721 and 0.278 as the comparison. D4 Sections 2 and 3.6 still list
    the decayed form first and need reordering.
11. **Do the 2026-12 additions enter CM?** Gradual onset, estimand units
    and baseline-row labels exist only in `docs/78`, `91`, `93` and
    the baseline-row files. Either add them to CM, or keep them in the D3
    and D4 annexes. The plan assumes the second, because it needs no CM
    edit before Phase 3. The first gives one reference.
    *Decided 2026-12-11:* extend CM. A new Part of CM takes the gradual
    onset, the estimand units, the baseline-row labels and the closed-form
    power for the refined process. This reverses the plan's assumption.
    It adds a Phase 3 task, and the annex budgets of D3 and D4 shrink by
    the material that moves to CM.
12. **Who corrects CM.** Section 6.6 lists 12 correction groups. CM is
    the user's compendium and the plan treats edits to it as outside
    this work until approved.

## 8. Order of work

The order follows dependence. Stable material comes first and the
summary documents come last.

| Phase | Work | Output |
|-------|----------------------------------------------|----------------|
| 0 | decide the open Section 7 items (4, 5, 7, 10). Freeze new whitepapers in `docs/` | decision note |
| 0a | rerun the published-process defect figures (29%, 17%, 19%) with `50-matrix-cells-gxn1.R`. Closed forms done 2026-12-11, Monte Carlo files pending | `matrix-cells-gxn1-rerun-2026-12-11/` |
| 0b | rerun the stress test at the 0.2-week analysis half-life, grid {0, 0.2, 0.5, 1, 2} | stored run, replicate counts, MCSE |
| 1 | build the ledgers of Section 6 and keep the CM corrections of Section 6.6 (applied 2026-12-11, partly) | one file each, in D10 draft |
| 2 | move files out of the set (Section 3.2) and harvest their numbers, including the 38 dated notes of CM | clean `docs/` |
| 3 | write D5 and D4 (stable design and theory), and extend CM with a new Part (gradual onset, estimand units, baseline-row labels, refined-process closed-form power) | two documents and a new CM Part |
| 3a | write D2, keeping the 0a figures as published-process values | one document |
| 4 | write D3, D6 | two documents |
| 5 | write D7 after rerun 0b, then D8 | two documents |
| 6 | write D9, D10, then D1 | three documents |
| 7 | number trace, notation lint, cross-read, archive `docs/series/` and the retired sources to `docs/legacy/` | release |

Table: Phases

Each phase ends with a referee pass by an agent that did not write the
document. The Phase 3 documents can run in parallel, and so can the pairs in
phases 4 and 5. Rerun 0b is the critical path for D7. It was submitted on 2026-12-11 as
zeus jobs 83 and 84 and mercury job 60, at the 0.2-week analysis
half-life and the driver grid (0, 0.25, 0.5, 1, 2), which is not yet the
policy grid. Rerun 0a no longer holds D2. The new `docs/` directory holds the ten documents, the
`reviews/`, `ops/` and `proposals/` folders, and `legacy/`.

## 9. Limits of this plan

- Every finding carries the label survey unless stated. The author
  spot-checked the reading guide, the old-to-new map and the opening of
  `docs/59`.
- Spot-checked on 2026-12-11 (confirmed). `ch25` lines 202 to 204 cite
  'docs/58 Table 10' for F1 power 0.71 and 0.58. `docs/58` has no such
  table. It gives F1 0.627 and VF 0.400 for the Hybrid cell at half-life
  0.2 (lines 528 and 645). The `ch18` formula 2 Phi(-z/kappa) gives
  0.012 at kappa 0.78 (computed in R), and 2 Phi(-z kappa) gives 0.126.
  The text states 0.10.
- Not yet spot-checked: the `ch22` appended-subsection error (survey 07),
  the `ch19` misreading of null rates, and the `ch28` reversed
  mechanism. Check these before the chapters are deleted.
- No survey ran simulations. The ceiling ledger is a reading of
  published values and was not recomputed.
- Surveys 08 and 09 read `docs/57` and `docs/58` separately. Neither
  compared them with `docs/64` as `CLAUDE.md` does, so decision 2 stays
  open.
- The four CM reviews read the compendium in full. They ran no code.
  One recomputed a ceiling block in R, and I did not re-run it. Two read
  `docs/41`, `45`, `47`, `48` and `56` to `58` only by grep, so the
  overlap claims for those files are weaker than for the rest.
- The manuscripts and `NOTATION.md` were not surveyed. Several surveys
  state that numbers are 'not checked' against them.
- CM is only as current as 2026-10-09 (notation) and `docs/52`. The plan
  cites it for formulas and not for status.
- The word targets in Section 3 are estimates from the surveys' cut
  plans. Only `docs/57` and `docs/58` have section-level budgets
  (about 8,000 and 7,000 words).
- The plan does not fill the computation gaps the surveys found, for
  example no closed-form check against F1, no simulation of the
  `docs/38` model and no McNemar comparison of F1 with G1 and G2.
  Section 3.1 states each gap in the document where it belongs.

## Closing points

1. The October refactor copied sources into templates. The consolidation
   must edit the sources in place and treat every copied chapter as a
   pointer.
2. Five ledgers (ceilings, differences, labels, parameters, evidence
   regimes) remove most of the contradictions without new simulation.
   They should be built before any prose is written.
3. CM is the fixed mathematical reference. Annexes cite it by section
   and keep only what it lacks. It needs the 12 corrections of Section
   6.6 before they can do so.
4. Twelve decisions in Section 7 need the project lead. Items 1, 2, 3, 5
   and 10 block the largest documents (D6, D7, D8, D2 and D4).

