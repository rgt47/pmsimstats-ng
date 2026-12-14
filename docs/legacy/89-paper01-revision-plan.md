# Paper 01: plan to revise the manuscript in response to the collaborator comments
*2026-12-06 17:40 PST*

**Author.** pmsimstats team

**Purpose.** This plan turns the responses of docs/88 into an ordered set of
changes to `analysis/report/01-dgp-mean-moderation-vs-mvn/report.Rmd`. It is
the counterpart of docs/80 for paper 02. It plans work; none of it has been
done.

**Premise.** The comments were written on the November 18 draft. The December
rewrite (docs/81) removed the 'Stage' structure, the 'recommended DGP', the
glossary and the Hybrid-as-primary framing. This plan therefore revises the
current draft (commit b627f9162, section 1 to 7) and does not restore the
older structure.

## 1. What the comments ask for, in six themes

1. Orientation (items 1 to 5, 7 and 8 of docs/88): the opening, the purpose,
   the relation to Hendrickson et al., and a topic sentence and a plain closing
   sentence for each part.
2. Concepts and vocabulary (items 6, 9, 10, 12, 14 and 30): latent components,
   the time-varying component, one name for the varied choices, one term for the
   feasibility bound, names for the forms compared.
3. Structure (items 11, 15, 29 and 31): a separate settings section, take-home
   points at the start of the discussion, limitations as paragraphs and future
   directions separate.
4. Accuracy as the criterion (items 16, 17 and 23): judge each choice by how
   well it represents real phenomena, not by the power it yields.
5. Technical additions (items 19, 20, 21, 22 and 24): observed-response
   correlation, power grid and comparator, half-life grid, the correlation rule,
   recursive versus anchored carryover.
6. Examples (items 25, 27 and 28): keep prazosin and CSP 563 only where they
   make a general point; extend figure legends.

## 2. Workstreams

### W1. Prose pass (last)

- Give each section and paragraph an orienting first sentence and a plain
  closing sentence (item 1).
- Pair each technical statement in the introduction and discussion with one
  plain sentence (item 4).
- Remove stiff constructions the collaborator flagged (items 4, 9, 18). Apply
  the project style (STYLE.md): short declarative sentences, American spelling,
  no em dashes.
- Check by reading each paragraph aloud for a reader who is not a
  statistician. Run `perl tools/notation-lint.pl`.

### W2. Opening and framing (first)

- Rewrite the abstract and the first two paragraphs of the introduction in the
  order: biomarker rationale, need for simulation, dependence on the DGP,
  purpose of this paper (item 2).
- Replace 'start from' by 'building on' for Hendrickson et al. and state that
  the paper extends and does not criticize it (item 3).
- State the scope: drug against placebo or no drug (item 5).
- Close section 1.1 with two plain sentences: what earlier methods do, and
  what gap remains (item 7).
- Make the closing paragraph of the introduction list every numbered section
  (item 15).

### W3. Vocabulary and the premise of the model

- Add the premise paragraph at the start of section 2: latent components $BR$,
  $PB$ and $TV$, with a plain definition of each, and a statement that this
  decomposition is the basis of the work (item 6).
- Decide the name for $TV$ (decision 6 of docs/88). If renamed, update
  NOTATION.md, the lint rules and the 15 uses of 'natural history'.
- Adopt 'DGP choice' for the seven items and 'component' for the three (item
  14), and define each once.
- Adopt 'modeling feasibility bound' (item 12) and give it a one-sentence
  definition at first use that separates the model from reality.
- Name the two ways of encoding the interaction ('covariance form', 'mean
  form'), and name the form of the usual mixed model (item 9).
- Add a table of defined terms to replace the removed glossary (item 30).

### W4. Structure

- Create a section, after the framework and the estimand, called "Settings
  used to compare the choices", holding the designs, the parameter values with
  reasons, the half-life grid and the look-back window (items 11, 18). Move the
  material of sections 2.9 (as needed), 5.2 and the CSP-related text into it or
  into the supplement.
- Open the discussion with a paragraph of take-home points (item 29).
- Rewrite section 7.3 as paragraphs, and move the comparison with the
  random-coefficient form and the estimation of component split, expectancy
  weight and half-life to future directions (items 28, 31).
- Remove forward references to companion papers from the results (item 23).
- Reframe the section on the earlier code in terms of how much technical
  details matter (item 28).

### W5. Carryover and the correlation rule

- Run a check of whether the recursive form is a rescaled anchored form: for
  each design, fit a half-life of the anchored form to the recursive curve over
  the visit times, and report the maximum difference in the mean (item 24). If
  the fit is close, shorten section 4.4 to a note.
- Separate in the text the two questions: residual response from the previous
  on-drug period, and restart of the onset curve (item 24).
- Rewrite the description of the correlation rule: full strength at every
  on-drug visit, fading off drug, with a figure of the mean curve and the
  correlation curve together (item 22). Derive, or compute from the builder,
  whether the correlation could also be reduced early on drug, when $BR$ is
  small, and record the result.
- Resolve the 0.006 power claim: rerun or remove (item 24).

### W6. Observed-response correlation and matched comparison

- Compute, from the built covariance matrix, the correlation between the
  biomarker and the observed response at on-drug visits. Report it beside
  $c_{bm}$ for every cell in the main tables (item 19). This is a short function
  in gxn1 and can be checked by a deterministic test against the matrix.
- Compare the covariance form and the mean form at matched observed-response
  correlation. This shows whether the difference between them is a difference in
  implied association (item 19).
- Quantify, at matched settings, how much of the power difference the
  feasibility bound may explain (item 12).

### W7. Figures, examples and the half-life grid

- Extend the five captions to say what is shown, why, and how to read it (item
  25).
- Extend the closed-form power grid in sample size so that at least one cell
  exceeds 0.9, and add the observed-response correlation as context (item 20).
- Replace the half-life range in section 5.1 by {0, 0.2, 0.5, 1, 2} weeks, say
  why, and state the look-back window (item 21). If the figures use other
  values, rerun through the closed form first.
- Comparator (comment 49): add nothing until the reviewer says which
  comparator is meant and in which paper (item 20 of docs/88).
- Cut the prazosin and CSP 563 passages unless a general point is made (item
  27).

### W8. Open verify items
The draft carries ten [verify] marks (lines 59, 65, 135, 159, 219, 255, 410,
466 and 650 at commit b627f9162). Resolve each before the revision is final.
The new [verify] marks introduced by docs/88 (journal practice on limitations;
literature on random-coefficient forms; whether the 7.1 summary is the first
paragraph of the discussion) belong to the same list.

## 3. Order

1. W2 and W3 (framing and vocabulary), because every later edit uses the terms
   they fix.
2. W5 and W6 (the checks), which may change the claims; run before rewriting
   the sections they touch.
3. W4 (structure), once the claims are settled.
4. W7 (figures, grid, examples).
5. W1 (prose pass) and W8 (verify items), last.

## 4. Validation

- Render through `bash tools/render.sh
  analysis/report/01-dgp-mean-moderation-vs-mvn/report.Rmd`. Do not call
  `rmarkdown::render()` directly.
- Run `perl tools/notation-lint.pl` on every edited file.
- Every number added by W5 to W7 comes from a stored driver output with its
  path recorded, as in docs/81.
- Check each of the 81 comments against the revised text and record the
  outcome in a final column of docs/88, in the manner of docs/79.
- Ask the collaborator to read the introduction and the figures in order
  (comment 58) and say whether the story can be followed.

## 5. Risks

- W5 may show that the two carryover forms differ in shape, in which case
  section 4.4 stays long.
- W6 may show that the covariance form and the mean form differ even at
  matched observed-response correlation, which strengthens the paper, or that
  they agree, which weakens one of its claims. Either result must be reported.
- Renaming $TV$ and the seven choices touches NOTATION.md and the other
  manuscripts that cite it.
- The journal limit on length (docs/81, open decision 7) may conflict with a
  new settings section.

## 6. What this plan does not include
It does not schedule the work, it does not commit any change, and it does not
cover paper 02 or the gxn1 package apart from the function in W6. Effort
estimates were not made.

