---
linestretch: 1.2
geometry: 'left=0.5in,right=2in,top=1in,bottom=1in'
---

# Paper 01 story discussion, part 1: the current story and options
*2026-12-14 15:23 PST*

First in a series on what the message of paper 01 should be. Part 1
records what `draft.Rmd` argues now, the tensions in that argument,
and three candidate stories. Later parts record the decisions.

## 1. Housekeeping facts that affect the plan

- **`report.Rmd` does not exist in this directory.** Only `draft.Rmd`
  is present, plus `report.tex` and `report.pdf`, which are build
  outputs. The README and the project CLAUDE.md both call `report.Rmd`
  the master. Section 2.1 of `draft.Rmd` carries the placeholder 'This
  section has no counterpart in the original draft. See report.Rmd.'
  The file was probably renamed, moved, or never regenerated. The plan
  must state which file is edited and which is retired.
- **The README scope bullets are stale**, as the README itself notes.
  The CLAUDE.md framing and the draft also disagree. CLAUDE.md says
  paper 01 was narrowed on 2026-10-07 to the specification of the
  refined DGP. The draft's title and abstract tell a framework story:
  DGP choices change what a simulation shows.

## 2. The story the draft tells now

1. A simulation shows only what its DGP allows, so DGP choices deserve
   the same care as analysis choices.
2. Seven DGP choices matter: the division of the response into
   components, where carryover enters, how correlation between visits
   is built, how the effect modifier is encoded, what the software does
   with an invalid covariance matrix, the design, and the estimand.
3. A matrix of three designs and two estimands shows the effects.

    - Under the original constant-correlation rule, the interaction
      estimator is biased by 50%, 75%, and 100%. Hybrid power falls
      from 0.72 to 0.05.
    - The treatment effect is biased by carryover (4%, 12%, 51% at a
      half-life of 1 week) and by design asymmetry.

4. The recommendations are to fix the estimand first, report bias and
   size as well as power, and use an 18-item checklist.

Evidence status: the numbers are closed forms confirmed by Monte Carlo
(5,000 replicates) as recorded in docs/81. The literature claims about
the ten reviewed studies are marked '[verify]' in the draft and rest on
unchecked extractions.

## 3. Tensions

- **Several messages compete.** The draft offers a framework, a
  critique of one rule, a software claim (the `gxn1` builder), a
  literature claim, and a checklist. A reader may not know which one to
  take away.
- **The strongest result is buried.** The constant-correlation rule
  removes the interaction signal in the Hybrid design. That result is
  concrete and surprising, yet it appears under a framework framing.
- **The refined process is only implicit.** CLAUDE.md describes paper
  01 as the specification of the refined process. The draft never names
  a recommended process and shows it beating the published one.
- **Voice conflict.** The draft says its work 'is not a critique' of
  Hendrickson et al., while its headline result is that the published
  rule fails.
- **The literature claim is weak.** It rests on a convenience sample
  and unverified extractions, and the abstract's 'none of the reviewed
  studies' sentence depends on it.
- **The abstract is dense.** It carries about a dozen numbers, and the
  headline is hard to find.

## 4. Candidate stories

| Story | Message | Strength | Risk |
|---|---|---|---|
| A | A DGP rule fails and a decaying rule fixes it | Sharpest and most defensible | Reads as a critique of the published process |
| B | A framework of DGP choices, with the failure as demonstration (the current draft) | Broad and reusable | Reads as a catalog with no single takeaway |
| C | The reference specification of the refined process | Matches CLAUDE.md; constructive | Narrower; needs the refined process shown against the published one |

**Working recommendation (moderate confidence; supporting numbers not
rechecked against stored results).** A hybrid of A and C. The message
is that the rule for correlation after first exposure decides whether a
crossover simulation can see the interaction at all, and the refined
process is the constructive answer. The checklist moves to the
discussion and shrinks as a contribution. The literature-review claim
is trimmed or dropped unless the extractions are verified.

## 5. Open questions for the author

1. Which story is closest to what a reader should remember after one
   pass: A, B, C, or the hybrid?
2. Is the checklist a headline contribution or a by-product?
3. Should the treatment-effect results (carryover bias and design
   asymmetry) stay? They support the point that choices act on
   estimands differently, and they dilute the interaction story.
4. Which file is the master going forward: `draft.Rmd` or a restored
   `report.Rmd`?

## 6. Next step

After these four questions are settled, write the plan to update
`draft.Rmd` and `report.Rmd` to the agreed story.
