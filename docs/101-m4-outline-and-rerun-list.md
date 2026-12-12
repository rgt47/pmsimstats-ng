# M4 outline and rerun list: structural sensitivity of the DGP
*2026-12-12 06:48 PST*

**Author.** pmsimstats team

**Purpose.** This document outlines manuscript M4 of `docs/97` and lists
the reruns that must finish before its text can be written. M4 merges
papers 13 and 14, takes the dual-channel material of paper 11, and takes
the response-curve comparison of paper 07. It adds the matched-N
comparison of the two interaction encodings as a main result. Nothing
here has been run.

## Evidence

| Label | Meaning |
|-----------|--------------------------------------------------------|
| inspected | I read the passage in the manuscript, script or NOTATION.md |
| agent | reported by a review agent for `docs/97`, not rechecked |
| proposed | a design choice made here, not yet agreed |

Table: Evidence labels

I read the abstracts and section headings of papers 07, 11, 13 and 14,
the diff between papers 13 and 14, Section 3.4 of paper 13, the
Reproducibility section of paper 11, the header of the paper 13 and 14
driver, the header and settings of the paper 11 driver, and
NOTATION.md Part 2. I did not read the Results sections of papers 07
and 11 or any stored `.rds` output. Numbers marked agent were not
recomputed.

## 1. The question and the claim

**Question.** Which structural choices of the simulated data-generating
process change the power and size of the biomarker-by-drug interaction
test, and which do not?

**Decision already made.** M4 reruns the matched-N comparison of the
two encodings and reports it as a main result (docs/97, decision of
2026-12-11).

**Where the matched-N figure stands (inspected).**

- NOTATION.md Part 2 records, for paper 01 at a common total N = 70 in
  the Hybrid design, a carryover loss of 1.4 to 6.9 percent under mean
  moderation and 5.1 to 15.4 percent under covariance moderation.
  CLAUDE.md quotes 15.4 and 6.9 percent.
- No live manuscript narrates the figure. Paper 01 removed it on
  2026-10-07. A referee pass found the absolute-power baselines were not
  comparable across encodings.
- The figure was computed for the pre-restatement version of paper 01.
  It predates the refined process (graded coupling, anchored carryover,
  c_1 = 0.2).

**Claims the stored evidence supports so far.**

- Paper 13 and paper 14 (inspected abstracts). The contrast between the
  encodings survives removal of PB (paper 13) or TV (paper 14).
  Removing PB makes the expectancy weight inert. Removing TV keeps it.
  Both papers state that they should be merged and rerun with
  c_1 = 0.2 at every lag, CR2 standard errors and common seeds.
- Paper 11 (inspected abstract). Under a normal biomarker the two
  channels act on one quantity, the conditional mean slope. They differ
  in how much interaction persists off drug. The dual-channel DGP is a
  two-parameter family of off-drug interaction profiles.
- Paper 11 power contrast (agent, unverified). Mean-shift minus
  correlation power was +0.095 in Hybrid and +0.181 in OL+BDC. I did
  not find the cell or the half-life that these numbers refer to.
- Paper 07 (inspected abstract). Families that coincide at the sampled
  visits give the same decisions. The hyperbolic tangent lost about one
  point of power. The study used OL+BDC only, no carryover and a
  c_cfct of 0.1.

**The gap M4 must close.** Every power value in papers 07, 11, 13 and 14
comes from a driver that predates the refined process. Papers 13 and 14
use A0b with model-based standard errors and c_cfct = 0.1. Paper 13
states that it ran no matched three-component grid under the current
code, so it gives no number for the power that PB accounts for. M4 needs
one grid under the base specification that crosses encoding, component
set and design.

## 2. Proposed outline

Target length is about 9,000 words (proposed). Target journal is the
*Journal of Statistical Computation and Simulation* (docs/97).

| Section | Content | Source | Words |
|---------|--------------------------------|-------------------------|-------|
| 1 | Introduction: the DGP choices that a power study makes | 13 and 14 Intro, 07 Intro | 700 |
| 2 | Setting: base DGP, ladder, estimand | cite 01, 02, BASE-SPEC | 400 |
| 3 | Encodings: mean shift, correlation, dual channel, one Gaussian law | 11 Secs 2 and 3, 13 App A | 1,400 |
| 4 | Matched-N comparison of the encodings under carryover | new rerun R1 | 1,300 |
| 5 | Dual-channel grid and off-drug profiles | 11 Secs 3 to 5 | 1,300 |
| 6 | Component set: dropping PB, dropping TV | 13 and 14 Results | 1,500 |
| 7 | Response-curve family | 07 Results (short) | 700 |
| 8 | Discussion: what a power study may and may not fix | 13 Sec 4, 11 Sec 6, 07 Sec 5 | 1,000 |
| 9 | Conclusions | new | 300 |
| App | Correlation structure under the reduction (13 App B), feasibility bound (13 App C, to M3) | 13 | 400 |

Table: M4 outline

**What to keep from papers 13 and 14.** Paper 14 differs from paper 13 by
about 800 words (agent). The diff I read shows that both share the
driver, the grid (108 cells, 500 replicates), the methods, the
appendices and the glossary. The differences are the title and abstract
numbers, Section 1.1 (the reason for removing the component), Section
4 and the paragraph on which component is kept.

- Keep one copy of the shared text, from paper 13.
- From paper 14, keep Section 1.1 (the expectancy argument), the
  finding that CO power does not fall at N = 70, and its Section 4.
- From paper 13, keep Section 1.1 (the Hrobjartsson and Gotzsche
  argument) and its Appendices A and B.
- Report the two reductions as arms of one grid, not as two papers.

**Cuts and moves.**

- Paper 13 Appendix C (feasibility bound) moves to M3, as in docs/97.
- Paper 07 contributes one section. Its glossary and the earlier
  unpaired run (0.039 spread, which was Monte Carlo noise) reduce to one
  sentence on pairing by common random numbers.
- Paper 11 loses its relation-to-mixture-models subsection to a short
  paragraph.
- Glossaries from the four papers merge into one.

## 3. Decisions needed before the reruns

1. **Matched N under the refined process.** Hold every design at total
   N = 70 (proposed). Paper 11 already uses N = 70 total. Papers 13 and
   14 use N = 35 and 70, and NOTATION.md records that per-path N was not
   matched across designs before 2026-08-08. Which N applies to which
   section needs fixing.
2. **Analysis.** Use A4b as the primary analysis (proposed), with A0b as
   a secondary column to link to papers 13 and 14. Both papers 13 and 14
   used A0b only.
3. **Components kept.** Three-component reference plus both
   two-component reductions (proposed). The reduction needs a matched
   three-component arm, which paper 13 lacks.
4. **Paper 11 scope.** Keep the 3 x 3 weight grid and the validation
   gate (proposed). Dropping the G9 pass reduces cost but loses the
   half-life-selection check.
5. **Paper 07 scope.** One section on curve family at one design
   (proposed), or a repeat across designs. The stored study is OL+BDC
   only.
6. **Journal fit.** The five-paper reduction to one is large for
   a computation-and-simulation journal. The alternative named in
   docs/97 is *BMC Medical Research Methodology*.

## 4. Rerun list

Costs are not estimated. The simulation host gives each job 8 cores and
24 GB. Reference timings: the paper 13 and 14 driver took about 75
minutes at 500 replicates for one removal (stored comment in the driver
header), and the paper 11 driver ran 1,000 replicates per cell. I did
not time any current run.

**Gate to M4.**

| ID | Rerun | Why | Driver | Blocks |
|----|-----------------------------|----------------------------|----------------|--------|
| R1 | Matched-N comparison of mean moderation and covariance moderation under the refined process: Hybrid, CO and OL+BDC at total N = 70, half-lives 0, 0.2, 0.5, 1, 2, c_bm at the base value, A4b and A0b | The 15.4 and 6.9 percent figures predate the refined process. No live driver reproduces them | New cell grid on `simulation-core.R` and `55-run-a4-baseline.R` (add_bl_rows). Possibly `01-run-grid.R` with all three components | Section 4 |
| R2 | Null-cell check for both encodings at c_bm = 0 | The two DGPs should be identical at c_bm = 0. `check-null-architecture-equivalence.R` exists | `check-null-architecture-equivalence.R` | Section 4 |
| R3 | Matched three-component arm for the 13 and 14 grid under the base specification | Paper 13 states no matched grid exists, so the share of power that PB or TV accounts for has no number | `two-component-dgp/01-run-grid.R` with a three-component option | Section 6 |
| R4 | Paper 13 and 14 grid rerun with c_1 = 0.2 at every lag, CR2, common seeds, A4b | Both papers say this in their abstracts. The driver sets c_cfct = 0.1 | `two-component-dgp/01-run-grid.R`, `--drop pb` and `--drop tv` | Section 6 |

**Needed for the text.**

| ID | Rerun | Why | Driver |
|----|-----------------------------|----------------------------|----------------|
| R5 | Paper 11 3 x 3 weight grid and boundary cells under the base specification, with the validation gate, c_cfct matched to the production driver | CLAUDE.md lists the boundary-cell rerun as outstanding. The gate requires draw-for-draw reproduction of the single-channel cells | `dgp-combined/01-run-combined-factorial.R` |
| R6 | Locate and verify the +0.095 (Hybrid) and +0.181 (OL+BDC) contrasts in paper 11 | They are agent-reported. The cell and half-life are unknown to me | read `01-combined-summary.rds` and `02-power-wide.csv` |
| R7 | Analytic super-additivity result for the dual channel | CLAUDE.md lists it as outstanding. `03-analytic-projection.R` exists | `dgp-combined/03-analytic-projection.R` |
| R8 | Add MCSE columns and all three half-life panels to the paper 11 tables | CLAUDE.md lists both as outstanding | `02-summarise-combined.R` |
| R9 | Curve-family sweep with the refined process, carryover on, and at a second design | The stored study had no carryover and used OL+BDC only | `gompertz-evaluation/03-common-random-numbers-sweep.R` |
| R10 | Rerun paper 07 null cells with c_cfct = 0.2 | The stored run used 0.1 | same |

**Cleanup.**

| ID | Rerun | Driver |
|----|-----------------------------|----------------|
| R11 | Test whether results depend on the number of workers | paper 11 Reproducibility states this was not tested |
| R12 | Container rerun with commit, package versions and dirty-tree status recorded | all drivers |

Table: Rerun list

## 5. Order of work

1. R6 first. It needs no simulation and fixes the paper 11 numbers.
2. R2 next. It is the cheapest check that the two encodings agree at
   c_bm = 0.
3. R1 and R3 together on one seed stream, so that the three-component
   and two-component arms are paired.
4. R4 after the driver accepts the base specification.
5. R5 to R8 as one pass, then R9 and R10.
6. R11 and R12, then render through `tools/render.sh`.

## 6. Risks

- The matched-N result may not reproduce 15.4 and 6.9 percent. NOTATION.md
  Part 2 and a 2026-10-07 referee pass already questioned the baseline.
  If the contrast shrinks, Section 4 reports that.
- A three-component arm may fail the positive-definiteness check at the
  base c_bm. Paper 13 Appendix C says the component count barely moves
  the feasibility bound. I have not checked this.
- Two encodings, three designs, five half-lives and three component sets
  multiply the cells. A reduced grid may be needed.
- Papers 11, 13 and 14 compare encodings at the same c_bm. Whether equal
  c_bm means equal interaction strength off drug is the point paper 11
  makes. Section 4 must say which scale it compares on.

## 7. What was not checked

- I did not read the Results sections of papers 07, 11, 13 and 14, or
  any stored output. The word counts and the 800-word difference are
  agent reports. The diff I ran covers the Rmd source and does not
  count words.
- I did not open the full body of any driver. The settings I quote come
  from file headers and grep output.
- Whether `01-run-grid.R` can generate a three-component arm, and
  whether any driver of papers 07, 11, 13 or 14 accepts a baseline-row
  option, is unknown.
- The +0.095 and +0.181 contrasts are agent-reported.
- Journal fit for the *Journal of Statistical Computation and
  Simulation* was not checked against current author instructions.
