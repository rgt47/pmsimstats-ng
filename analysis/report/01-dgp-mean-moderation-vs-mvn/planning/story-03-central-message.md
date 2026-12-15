---
linestretch: 1.2
geometry: 'left=0.5in,right=2in,top=1in,bottom=1in'
---

# Paper 01 story discussion, part 3: the central message
*2026-12-14 16:01 PST*

Third in the series. Part 1 recorded the story of `draft.Rmd` and three
candidate stories. Part 2 reviewed the literature on DGP assumptions.
Part 3 records the central message stated by the author and the
refinements proposed in response. Items in Section 6 are open until the
author answers them.

## 1. The central message as stated by the author

Simulations should be conducted with a data-generating process that
harnesses all the available information and background knowledge about
the drug under study and the population or sample being studied. The
DGP should also carry internal constraints on its parameter settings,
so that settings of the correlation parameters cannot produce a
non-positive-definite (or ill-conditioned) covariance matrix.

## 2. Refinement 1: bound the claim about knowledge

As stated, 'all available information' cannot be falsified, and a
referee will ask how a reader can tell that the information was used.
The proposed form is operational:

> Each parameter of the DGP is either tied to a stated source of
> knowledge or labeled as an assumption and varied over a stated range.

Background knowledge comes in three kinds.

- **Drug knowledge:** pharmacokinetic half-life, onset, and whether the
  effect fades after withdrawal.
- **Population or disease knowledge:** natural history, placebo or
  expectancy response, the variance and serial correlation of the
  outcome.
- **Design knowledge:** schedule, blinding, and therefore expectancy;
  the symmetry of the sequences.

Some components cannot be identified even with good knowledge. In
Hendrickson et al. (2020) no data separated the time-varying and
expectancy components of the placebo trajectory, so the two were set
equal (part 2, verified against the source). A DGP should state such
choices as assumptions and should not imply knowledge it lacks.

This refinement also absorbs the main finding of part 2. Partitioning
the response into latent processes adds no information about the
distribution of the observed response: two partitions that yield the
same mean and covariance produce the same data. Its value is that it is
a principled way to construct that mean and covariance, with parameters
tied to mechanisms that a planner can reason about, justify, and vary.
The same holds for a covariance matrix built from components rather
than imposed as a stock structure.

## 3. Refinement 2: the existing results recast under the message

| Result in `draft.Rmd` | Role under the central message |
|---|---|
| Constant biomarker-response correlation after first exposure; Hybrid power 0.72 to 0.05, interaction bias 50%, 75%, 100% | Principal example of drug knowledge not used: pharmacology says the effect fades off drug, and a DGP that ignores this erases the interaction signal |
| Silent repair of non-positive-definite matrices; 20 of 54 matrices repaired in one grid | Principal example of a missing constraint: the repair attenuates the specified effect without notice |
| Carryover bias and design asymmetry in the treatment effect | Example of design knowledge: the symmetry of the sequences decides what carryover does to the estimate |
| Coupling ceiling of $c_{bm}$: 0.256 under compound symmetry, 0.474 (Hybrid 0.480) under separable AR(1) at rho = 0.7 | The feasible region is a property of the DGP and should be reported |

This framing presents the work as an extension of the original process
and not as a critique of it, in keeping with the project's voice rule.

## 4. Refinement 3: the calibration gap

A paper that argues for using the available knowledge, but runs only
the uncalibrated parameter values of Hendrickson et al., contradicts
its own message. The limits section of `draft.Rmd` acknowledges the
values are not calibrated. The project already holds knowledge for
prazosin:

- a pharmacological half-life of 0.1 to 0.2 week;
- from the CSP 563 empirical checks recorded in project memory:
  systolic blood pressure does not moderate prazosin on CAPS; the
  biomarker-baseline correlation is r = 0.02; the CAPS covariance is
  about 10% noise, with a week-to-week correlation of 0.975.

These figures were not rechecked against their sources for this note.
A worked illustration that builds the DGP from such sources would
demonstrate the message and not merely assert it. This is the largest
content change the story implies.

## 5. Refinement 4: terminology and levels of constraint

**Two distinct problems.**

- **Non-positive-definite.** The matrix is not a valid covariance: some
  linear combination of the variables would have negative variance.
  This is a feasibility problem. The draft calls the resulting limit on
  $c_{bm}$ the 'modeling feasibility bound'.
- **Ill-conditioned.** The matrix is valid but close to singular, with a
  large ratio of its largest to its smallest eigenvalue. Cholesky
  factorization and the resulting draws become numerically unstable.

The author's concern is mainly the first. A matrix near the feasibility
bound is also ill-conditioned, so a constraint should guard against
both, for example by a floor on the smallest eigenvalue or a ceiling on
the condition number, and not only by an exact test of positive
definiteness.

**Three levels of constraint, weakest to strongest.**

1. **Refuse.** Check the matrix and stop. This is the current
   `stopOnNonPD = TRUE` default. It is a check, not a constraint, though
   far better than silent repair.
2. **Bound.** Derive the feasible range of each parameter and reject
   settings outside it before any simulation. The closed-form ceiling on
   $c_{bm}$ is an instance.
3. **Construct.** Parameterize the matrix so that it is positive
   definite by construction, for example through separable or Kronecker
   structures or a partial-correlation parameterization.

The code implements refuse and one closed-form bound.

## 6. Candidate one-sentence story

> A simulation of a crossover-type trial should build its
> data-generating process from what is known about the drug, the
> population, and the design, and should constrain its parameters so
> that the process cannot produce an invalid or ill-conditioned
> covariance; a failure of either requirement changes what the
> simulation can show, in some cases entirely.

## 7. Open questions for the author

1. Is the operational form in Section 2 accepted: each parameter tied to
   a source or labeled as an assumption and varied?
2. Should the worked illustration be rebuilt as a prazosin calibration
   from the CSP 563 values, replacing the uncalibrated parameters of
   Hendrickson et al.?
3. At which level should the constraint requirement be stated: bound or
   construct?
4. Carried from part 1: which file is the master, `draft.Rmd` or a
   restored `report.Rmd`; is the checklist a headline contribution or a
   by-product?

## 8. Items carried from part 2

- `references.bib` holds two different entries under the key
  `wang2019`; fix before the next build.
- The ten studies cited in `draft.Rmd` and two possible novelty
  challenges (a 2023 generator paper in a BMC journal, and Percha's
  time-series model) have not been read in full.
