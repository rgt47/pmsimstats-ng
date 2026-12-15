---
linestretch: 1.2
geometry: 'left=0.5in,right=2in,top=1in,bottom=1in'
---

# Paper 01 story discussion, part 4: the generalized DGP framing
*2026-12-14 16:08 PST*

Fourth in the series. Part 3 recorded the central message. Part 4
records the author's reframing of the paper's purpose and the
consequences proposed in response. Items in Section 8 are open until
the author answers them.

## 1. The reframing as stated by the author

Early drafts of paper 01 addressed perceived problems with Hendrickson
et al. (2020) concerning power in the presence of carryover. The focus
has since shifted. The paper now describes a generalized DGP approach
that incorporates methods gated against the issues that arose in
Hendrickson et al. The paper does not discuss 'failures' or 'fixes'. It
presents a generalized DGP, applicable across multiple designs and
estimands, that is more refined than the DGPs usually applied in
statistical papers that include simulations.

This removes the tension recorded in part 1 between the project's voice
rule (extension, not critique) and a headline result framed as the
failure of a published rule. The paper becomes a methods paper that
presents a DGP.

## 2. Consequence 1: the evidence for 'refined' needs a comparison

If the paper only presents the DGP, a referee will ask what each
refinement buys. The draft already holds the device: section 2.2.8
shows earlier DGPs, conventional ones included, as special cases of the
generalized process. The results can switch off one element at a time
and show how what a simulation reports changes:

- graded biomarker-response correlation versus a step rule;
- anchored versus compounding carryover;
- the latent partition versus an observed-response model;
- separable AR(1) versus compound symmetry.

This is a sensitivity (ablation) analysis, a standard and neutral form.
It keeps the evidence without the vocabulary of failure. Without it,
'more refined' is an assertion.

## 3. Consequence 2: the reference is a conventional DGP

Under the new framing the natural baseline is the DGP that statistical
papers usually simulate: an observed-response normal model with a stock
covariance (compound symmetry or AR(1)) and carryover as a term in the
mean. Hendrickson's process becomes one special case among several,
not the foil.

## 4. Consequence 3: one result stays, attributed and neutral

Under the step rule of the published process, with constant
biomarker-response correlation after first exposure, the interaction is
not identifiable once carryover is present; Hybrid power falls to 0.05,
the test size. Removing this result would conceal a consequential
property of a widely available method, and readers who know Hendrickson
et al. (2020) will look for it. The proposal is to state it as a
property of that option in the special-cases section, with attribution,
for example:

> With a constant correlation after first exposure, as in the original
> process, the interaction is not identified when carryover is present.

This is description, not critique. Dropping the result would be a
decision about transparency, not only about tone.

## 5. Consequence 4: 'gate' as an organizing term

Proposed glossary definition: a gate is a built-in rule of the DGP that
refuses or prevents a setting the process cannot represent validly. The
existing elements map onto gates as follows.

| Element | Gate |
|---|---|
| Covariance validity | Stop on a non-positive-definite matrix (`stopOnNonPD = TRUE`); proposed floor on the smallest eigenvalue against ill-conditioning (part 3) |
| Biomarker-response correlation | Closed-form feasibility bound on $c_{bm}$ (0.474, Hybrid 0.480, separable AR(1) at rho = 0.7) |
| Drug indicator | Pre-exposure guard: $D_{bc} = 0$ before first exposure |
| Carryover on the mean | Anchored at the last on-drug mean, preventing compounded decay |
| Correlation after exposure | Graded coupling, keeping the correlation in step with exposure |

Paper 01's Table tab:spec could be organized around the DGP elements
and their gates.

## 6. Consequence 5: claims matched to the evidence

- **'Applicable across multiple designs and estimands.'** The evidence
  covers three crossover-type designs (single-cycle crossover,
  two-cycle crossover, Hybrid), one partial check of a parallel-group
  design, and two estimands (the biomarker-by-treatment interaction and
  the treatment effect). The paper should distinguish designs it
  exercised from designs it supports by construction, so that
  'applicable' is not read as 'validated'.
- **'More refined than usually applied.'** This is a claim about the
  literature. The verified support is Burton et al. (2006), in which 34
  of 58 studies gave no justification of parameters, and Morris et al.
  (2019), in which 69 of 97 used no data (part 2). These show weak
  justification of DGPs, not low refinement. The ten studies cited in
  `draft.Rmd` remain unverified. Either they are read, or the claim is
  softened, for example to 'richer than the DGPs of the studies we
  examined'.

## 7. Consequence 6: downstream changes to the draft

- **Title.** Candidate: 'A generalized data-generating process for
  simulating crossover-type and N-of-1 trials: structure, safeguards,
  and consequences'.
- **Results.** The 'failure modes' structure of section 3 and its
  summary Table 9 become 'what each element of the DGP determines'.
- **Calibration.** The gap recorded in part 3 persists: a DGP built
  from background knowledge is best shown by building one, for example
  for prazosin.
- **Checklist.** It becomes the reporting implication of the DGP
  elements.

## 8. Open questions for the author

1. Is a one-element-at-a-time comparison against a conventional DGP
   accepted as the evidence for 'refined'?
2. Does the step-rule property stay, attributed and neutral, or is it
   removed?
3. Is 'gate' the preferred term, defined in the glossary?
4. Carried from part 3: is the worked illustration rebuilt as a
   prazosin calibration from the CSP 563 values?
5. Carried from part 1: which file is the master, `draft.Rmd` or a
   restored `report.Rmd`?
