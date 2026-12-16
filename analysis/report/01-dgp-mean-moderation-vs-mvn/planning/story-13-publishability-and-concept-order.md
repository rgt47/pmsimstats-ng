---
linestretch: 1.2
geometry: 'left=0.5in,right=2in,top=1in,bottom=1in'
---

# Paper 01: publishability review and the order of its key concepts
*2026-12-16 09:08 PST*

pmsimstats team

## 1. Purpose and status

This note reviews `draft.Rmd` and `supplement.Rmd` of paper 01 for two
things. The first is whether the text reads as a finished scientific report,
with no working notes and no trace of how the draft was produced. The second
is what the paper is trying to teach, and in what order. Each part ends with
recommended changes. Section 6 orders the work, and section 7 lists the
decisions that remain.

The review covers the draft as of commit `d5a8063bc` plus the uncommitted
edits of 2026-12-16 (decisions e to l of story-12). The rendered draft is 49
pages and the supplement 18. A *Statistics in Medicine* tutorial runs to about
25 pages.

## 2. Method

We read the draft in full and searched both files for bracketed notes, for
references to the history of the project, and for statements that disagree
with each other. We did not recompute any number for this review. Where a
statement below says that two numbers disagree, the evidence is the two
passages cited, not a new run.

## 3. Part A: text that does not read as a finished report

No text names an AI assistant, a conversation, or a user. The problems are of
four other kinds.

### 3.1 Bracketed working notes

Twenty-one bracketed notes remain in the draft and nine in the supplement.
Each must be resolved, not deleted. A note that marks a missing citation
needs the citation. A note that marks a stale number needs the rerun.

| Location (draft) | Note | Resolution |
|---|---|---|
| 2.1.1, clock reset | `[cite: Putter, Fiocco and Geskus 2007; verify]` | Verify in Zotero and cite, or drop the sentence |
| 2.1.6, observed correlation | `[rerun]`; values are for the decaying profile | Rerun under the proportional profile |
| 2.1.7, usual process | `[check to be run]` | Run the check of `spec_conventional()` |
| 2.2.1, E9(R1) | `[verify: guidance text]` | Cite ICH E9(R1) with the passage checked |
| 2.2.3 | `[derivation in S-A to be checked]` | Check S-A and remove |
| 2.2.6 | `[citations to be added: Sampson; ...]`, `[Shieh, to be cited]` | Seven citations |
| 2.3 | `[verify the remaining values against the stored runs]` | Removed by the single-parameter-set rerun (3.2) |
| 3.1 | two `[rerun ...]` notes | Rerun the verification grid and the parity check |
| 3.2 | `[cite: longpower; Lu, Luo and Chen 2008]` | Two citations |
| 3.2 | `[source to be cited and verified]`, `[verify]` | Find the 'published set of curves' or drop the claim |
| 3.2, last paragraph | `[rerun in gxn1shiny ...]` | Rerun; the stated 0.331 is from another schedule |
| 3.3, literature | `[verify]` after 'None varied a decay rate' | Recheck the ten studies |
| 3.3.1 | `[rerun]` | Rerun the rescaling check |
| Figure 7 caption | `[rerun with the proportional profile]` | Rerun the figure |
| 3.3.4 | `[to be written, or dropped]` | Decision (section 7) |
| 4.2 | `[verify: tools review not yet done; ...]` | Do the review of simstudy, faux, SimDesign, longpower, mmrm |
| 4.3 | `[verify]` on release 0.1.0 | Check against the released gxn1 |

The supplement adds `[to do: add the conventional data-generating process as
a gxn1 preset]`, `[verify: each entry against the CRAN release]`, `[verify:
that the streams are distinct]`, five `[rerun]` notes in the table of
comparisons, `[fix n_for_power() in gxn1]`, a placeholder figure for the
gxn1shiny screenshot, and `[verify]` on the DOI.

### 3.2 The history of the project in the prose

The draft reports results under two parameter sets. Section 2.3 says that
'some results were first computed under an earlier parameter set and have not
yet been rerun'. Six later passages then cite 'the earlier parameter set of
section 2.3'. A reader has no use for this history, and it makes the
results hard to compare. The passages are the verification grid (3.1), the
rescaling check (3.3.1), the compound-symmetry size and the mixed-model size
check (3.3.2), and Table 10 with Figure 7 (3.3.4).

Other passages describe the state of the work, not its results:

- 4.2: 'A systematic review of these tools is planned before submission, and
  this section will be revised in light of it.'
- 4.3: 'The paper must describe the released version.'
- 3.3.4: 'A version calibrated to a prazosin trial is planned.'
- 3.1: 'the code of a companion carryover study'. The study is not
  published, and gxn1 is now the only code base. The parity claim either
  needs a citable comparison or should be removed.

Recommended change: rerun every result under the settings of section 2.3,
with `pre_exposure = 'zero'` (decision b), and delete the paragraph on the
earlier parameter set. The rerun also serves decision (b), which changes the
parallel-group and AB/BA results anyway. Remove the four passages above or
restate them as limits.

### 3.3 Statements that disagree

| Passage | Disagreement |
|---|---|
| 4.3 'We examined one parameter set' | The draft uses two (3.2 above) |
| 4.3 'The mixed-model check had 300 trials and a random intercept only' | 2.2.6 reports a mixed model for repeated measures with 2,000 trials and Kenward-Roger degrees of freedom |
| AB/BA period paragraph: standard deviation '1.68 rather than 1.76' | Table 9 gives 1.68 for the estimate without a period term. The 1.76 includes the spread between sequences. The paragraph must say which is which |
| 3.3.4: $N = 717$ | gxn1 `n_for_power()` returns 716 |
| Supplement: 'sections 3.2 to 3.7' (twice) | The Results now have sections 3.1 to 3.3 |
| 'Usual data-generating process' (draft) and 'conventional data-generating process' (supplement, 7 times) | One name for one thing. The draft's terms table defines 'usual' |
| 2.1.6 observed correlation 0.104 to 0.125 | Computed under the decaying profile. The examples use the proportional profile |

### 3.4 Front matter and format

- The author line is 'pmsimstats team'. A submission needs the author list,
  affiliations and a corresponding author.
- The date is set by `Sys.Date()` at render time.
- The table of contents, list of figures and list of tables are not used in
  a *Statistics in Medicine* submission.
- `draft.Rmd` sets 1.5 line spacing and wide right margin for review. The
  journal template should replace these at submission.
- The notation and terms tables float beside the Introduction. The journal
  may require them as ordinary tables.

### 3.5 Claims that need evidence before submission

- 'As far as we have been able to determine, two of the closed-form results
  have not been stated elsewhere' (1 and 2.2.6). This rests on a search that
  is not described. Either describe the search in the supplement or soften
  the claim to what was searched.
- 'None varied a decay rate over a grid' (3.3).
- The availability of gxn1 on CRAN, and release 0.1.0 (4.3, supplement S-F).

## 4. Part B: the key concepts

We read the paper as teaching nine concepts. The first two are its
argument. The next five are the method. The last two are what the examples
show.

| # | Concept | Where it is now |
|---|---|---|
| K1 | A simulation answers only what its data-generating process can represent. The usual process, one Gaussian mean and a stock covariance, hides the assumptions behind a result | 1 |
| K2 | Fix the estimand first. One element of the process may be a nuisance for one estimand and the target of another | 2.2.1; Conclusion 1 |
| K3 | Build the outcome from latent processes. Each has its own clock, progression curve, variance and serial correlation, set from background knowledge | 2.1.1 to 2.1.3, 2.1.5 |
| K4 | The variance and correlation settings fix how the outcome variance divides among Senn's sources of variation. The repeatable share is the setting for a stable individual response | 2.1.3 (repeatable share), 2.1.4 |
| K5 | An effect modifier may enter by correlation or by mean shift. Under the correlation encoding its profile over exposure matters | 2.1.6, 2.2.1 |
| K6 | Gates: refuse a matrix that is not positive definite, and compute the feasibility bound before any draw | 2.2.4 |
| K7 | Closed forms for the contrasts: exact moments and power; the half-life leaves the contrast variance unchanged; the interaction reaches power only through the on/off correlation difference; the treatment bias splits into carryover, placebo and natural-course parts | 2.2.3, 2.2.5 |
| K8 | The usual process, the standard parallel-group calculation and three forms of carryover from the literature are special cases | 2.1.7, 3.2 |
| K9 | In the examples, assumptions that the usual process hides changed the answer: the correlation structure set absolute power and reversed the comparison of designs; carryover and design asymmetry biased the treatment effect; the profile and carryover lowered interaction power | 3.2, 3.3 |

## 5. Part C: the recommended order

### 5.1 Problems with the present order

a) K2 is the first conclusion of the paper, but the reader meets it in
section 2.2.1, after eight subsections of specification. The specification
therefore reads as a list of options, not as answers to the needs of an
estimand.

b) Sections 2.1.7 (special cases) and 2.1.8 (scope of the tool) interrupt the
specification before the estimands. Section 2.1.8 is a description of
software. Section 2.1.7 relies on the longpower agreement, which is shown in
3.2.

c) The repeatable share, a variance setting, is defined in 2.1.3 on
progression curves, which concern means. K4 is split between 2.1.3 and the
end of 2.1.4.

d) The gates (K6) sit under 'Estimands and closed-form properties', but they
concern the validity of the specification.

e) In section 3.3 the interaction (3.3.1) comes before the treatment effect
(3.3.2). Section 2.2 and the abstract treat the treatment effect first, and
it is the simpler case: it depends only on the means.

f) The correlation structure is examined three times: Table 8(c), Table
9(c) and section 3.3.3. The third pass repeats much of the first two.

g) The AB/BA example opens section 3.3 without a heading, so the
subsections of 3.3 begin with the second topic.

h) Section 3.3.4 ends with a paragraph on forms not covered for N-of-1
trials. Section 4.4 covers the same ground.

### 5.2 Proposed outline

The outline keeps IMRaD and the ADEMP order of Morris, White and Crowther,
but states the estimands before the specification. Each line shows the
present location.

1. Introduction (1). Add one paragraph that states K2 as the organizing
   principle, with the example of carryover: a nuisance for the treatment
   effect, the target of a half-life study.
2. Methods
   2.1 Estimands and performance measures (now 2.2.1, with its table).
   2.2 The specification
   - 2.2.1 Overview: latent processes and clocks (2.1.1)
   - 2.2.2 Designs (2.1.2)
   - 2.2.3 Progression curves (2.1.3, without the repeatable share)
   - 2.2.4 Carryover (2.1.5)
   - 2.2.5 Variances, correlations and the sources of variation (2.1.4 with
     the repeatable share and the Senn paragraph; K4)
   - 2.2.6 Effect modifiers (2.1.6)
   - 2.2.7 Gates and the feasibility bound (2.2.4; K6)
   2.3 Estimators and closed-form properties (2.2.2, 2.2.3, 2.2.5, 2.2.6; K7)
   2.4 Special cases (2.1.7; K8), after the closed forms it relies on
   2.5 Settings of the examples (2.3), one parameter set
   2.6 Software (2.4 with 2.1.8 moved here or to Supplement S-D)
3. Results
   3.1 Verification of the closed forms (3.1), shortened, details to S-C
   3.2 A parallel-group trial (3.2)
   3.3 N-of-1 trials
   - 3.3.1 An AB/BA trial (the unheaded example)
   - 3.3.2 The treatment effect and the symmetry of the design (3.3.2)
   - 3.3.3 The interaction and the profile of the correlation (3.3.1)
   - 3.3.4 The correlation structure across designs (3.3.3, with Tables
     8(c) and 9(c) gathered into one table)
   - 3.3.5 Stable responders: the repeatable share (new, decision a)
   - 3.3.6 A planning example (3.3.4)
4. Discussion (4), with 'not covered for N-of-1' merged into 4.4.

Moving the estimands first has one cost. The estimand table refers to the
correlation encoding and the profile before they are defined. A sentence
that names them and points forward to 2.2.6 meets this, but it is a
departure from the rule against undefined terms at the start of a section.
The alternative is to keep the present order and add the K2 paragraph to the
Introduction only. That change is smaller and leaves problem (a) in part.

### 5.3 Length

The draft is 49 pages at 1.5 line spacing with a wide margin. At the journal
format it is probably 30 to 35 pages. We have not measured this. Candidates
to move to the supplement are the detail of 3.1, panel (b) of Tables 8 and
9, the AB/BA period paragraph, and the bias decomposition paragraph of 3.3.2
after its first sentence.

## 6. Work in order

1. Finish the decisions of story-12 already under way: the gxn1 rename and
   its tests, the Galecki citation (added, verified from catalog records
   only), and the figure-label rerun of script 93.
2. Rerun every result under one parameter set, with `pre_exposure = 'zero'`,
   and add the repeatable-share comparison. This removes the earlier
   parameter set and nine of the bracketed notes.
3. Restructure to the outline of 5.2, or the smaller alternative.
4. Add the missing citations and do the tools review of 4.2.
5. Resolve the remaining bracketed notes and the disagreements of 3.3.
6. Check that no bracketed note remains, with a search for `\[[a-z]` in both
   files, run `notation-lint.pl`, and render.

## 7. Decisions for the authors

a) Estimands before the specification (outline 5.2), or only an
   Introduction paragraph.
b) The prazosin calibration in 3.3.4: write it, or drop the sentence.
c) The parity claim of 3.1: keep it with a citable comparison, or remove it.
d) The 'published set of curves' claim of 3.2: find the source or drop it.
e) Whether to move the material listed in 5.3 to the supplement now or
   after the rerun.

## 8. What this review did not do

It did not rerun any number, check the supplement derivations, verify any
citation, or measure the length in the journal format. It did not review
the supplement beyond its bracketed notes and cross-references.
