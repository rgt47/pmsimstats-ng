# M5 outline and rerun list: a calibrated dropout process
*2026-12-12 06:48 PST*

**Author.** pmsimstats team

**Purpose.** This document outlines manuscript M5 of `docs/97` and lists
the reruns and release steps that must finish before its text can be
written. M5 takes the process definition and validation of paper 16
(its Sections 5 and 6.2 to 6.5 and 6.11). It leaves the bias results to
M6 and the missing-data tutorial to T1. Nothing here has been run.

## Evidence

| Label | Meaning |
|-----------|--------------------------------------------------------|
| inspected | I read the passage in the manuscript or file listing |
| agent | reported by a review agent for `docs/97`, not rechecked |
| proposed | a design choice made here, not yet agreed |

Table: Evidence labels

For this outline I read the Aims, Calibration, Results (calibration and
paper 02 comparison), Limits and Reproducibility sections of paper 16,
the headings of T1, and `run-info.txt` of the gxn1 rerun directory. I did
not read the `gxn1` source or scripts, which are outside this repository.
Numbers below are as printed in paper 16 and were not recomputed.

## 1. The question and the claim

**Question.** Does a hazard-based dropout process for aggregated N-of-1
simulations hit its stated dropout rate, behave as theory predicts under
each mechanism, and reproduce the dropout cells already stored for paper
02?

**Claim the stored evidence supports so far (inspected, paper 16).**

- All 72 calibration solutions (presets, targets 0.10, 0.20 and 0.30,
  N = 35 and 70) matched the target on a reference draw of about 200,000
  within 0.0002. On 2,000 trials each, mean realized dropout was within
  2.3 Monte Carlo standard errors of the target (SE 0.0008 to 0.0017).
- The rank presets `p02_mar` and `p02_resp` do not give the nominal
  patient-level rate. At nominal 0.30 the share of incomplete series was
  0.285 for `p02_mar`. The reason is inferred, not tested.
- The Hendrickson presets state a per-visit $\beta_0$. At the preset
  values the share of incomplete series was 0.33 for three presets and
  0.72 for the high preset.
- On 24 stored dropout cells of paper 02 (A4 and A4b, 500 trials), the
  process agreed on 48 comparisons. Mean difference was -0.0003, mean $z$
  was 0.16 with SD 1.00, and one comparison had $|z| > 2$ (2.27).
- Of the 140 cells of Figure 4 of Hendrickson et al., 50 could not run
  because the original process needs a repaired covariance matrix that
  `gxn1` refuses. Printed values were transcribed by hand.

**What M5 must still show.** The checks rest on one seed and one design
for the population run (limit 1), loose test tolerances (limit 6), and
an unexplained null difference of about 0.01 against the stored cells
(limit 7). M5 cannot claim validation to a stated precision until these
are closed.

## 2. Proposed outline

Target length is about 7,000 words (proposed). The venue accepts
software-method papers, so the length is shorter than M2.

| Section | Content | Source | Words |
|---------|--------------------------------|-------------------------|-------|
| 1 | Introduction: how simulation studies generate dropout, what N-of-1 designs add | 16 Background | 700 |
| 2 | The process: hazard, specification, monotone pattern, mechanisms | 16 Sec. 5 | 1,400 |
| 3 | Calibration: solving the intercept, patient and visit units, presets | 16 Sec. 5.2, 5.3, 6.2 | 1,200 |
| 4 | Known-mean property and population bias by mechanism | 16 Sec. 6.4, 6.5 | 1,000 |
| 5 | Agreement with stored cells of paper 02 | 16 Sec. 6.6 comparison | 900 |
| 6 | Reproducing Figure 4 of Hendrickson et al. | 16 Sec. 6.11 | 800 |
| 7 | Software: interface, tests, availability | 16 Availability | 500 |
| 8 | Discussion and limits | 16 Discussion | 700 |
| 9 | Conclusions | new | 300 |

Table: Proposed M5 outline

**Boundaries.**

- The Rubin hierarchy, standard methods, the decision guide and the worked
  example belong to T1. M5 cites T1 and does not repeat them.
- Inverse-probability weights, the bias ladder and the doubly robust first
  version move to M6 (docs/97).
- The Section 5 'rank presets differ from nominal' finding is a result of
  M5 and affects how paper 02's MAR rates are described. M5 states it as
  a finding about the stored cells and does not edit paper 02.

## 3. Decisions needed before the reruns

1. **Release gate.** M5 is a software-method paper and must cite a
   released `gxn1` version. Proposed: tag a release, then rerun every
   script under that tag. The stored numbers are from 0.0.0.9000 at
   commit 726ab5c with uncommitted changes (agent, paper 16
   Availability). The paper's data files record commit cf06687 for four
   files and no commit for the rest (inspected).
2. **Parameter set for the process validation.** Paper 16 uses
   $\rho = 0.8$, $c_\times = 0.1$ for the calibration and interaction
   studies and $\rho = 0.7$, $c_\times = 0.2$ for the paper 02
   comparison. Proposed: report the base refined process of
   `BASE-SPEC.md` ($\rho = 0.7$, $c_1 = 0.2$) throughout, and keep the
   other values as a stated sensitivity run.
3. **Designs.** Proposed: Hybrid primary, with OL+BDC and CO added to the
   calibration check only.
4. **Figure 4.** Proposed: keep the 90 runnable cells in M5 and state the
   50 refused cells as a limit, with no hand-transcribed values in a
   results table.
5. **Journal route.** BMC MRM is the primary target. Proposed: decide
   after the release whether a software journal (J Stat Software, R
   Journal) is the better first venue.

## 4. Rerun list

Costs are not estimated. No script was timed.

| ID | Rerun | Why | Blocks |
|----|-------|-----|--------|
| R1 | Tag a `gxn1` release, record commit, version, license and seed | Stored files name no commit or seed | all |
| R2 | Calibration on the base DGP, N = 35, 70, 140, three targets, three designs, several seeds | Closes limits 1 and 4 | Sec. 3 |
| R3 | Rank-preset shortfall test: realized patient-level rate against nominal, with the convexity explanation tested directly | Limit 5, currently inferred | Sec. 3, 5 |
| R4 | Stored-cell rate for `p02_mar` in paper 02's own driver | Limit 5: the stored cells were not measured | Sec. 5 |
| R5 | Paper 02 comparison with 1,500 or more trials per cell and the same random stream where possible | Limit 7: differences under 0.04 unresolved | Sec. 5 |
| R6 | Locate the source of the 0.01 null-rate difference | Limit 7 | Sec. 5 |
| R7 | Population run with several seeds and a second design | Limit 1 | Sec. 4 |
| R8 | Tighten test tolerances to detect calibration error near 0.005 | Limit 6 | Sec. 7 |
| R9 | Figure 4 refusal cells: document, run the 90, state the power shortfall of about 0.03 as open | Limit 9 | Sec. 6 |
| R10 | Store the output of the 500-replicate paper 02 comparison | Listed 'not available' | Sec. 5 |
| R11 | Container rerun with commit and package versions recorded | Provenance | all |

Table: Rerun list

**Note on the existing rerun directory.** `matrix-cells-gxn1-rerun-2026-
12-11/` holds closed-form and Monte Carlo cells for power and treatment
effect (`int-*.csv`, `te-*.csv`), with 5,000 Monte Carlo replicates under
`gxn1` 0.0.0.9000 (inspected, `run-info.txt`). It contains no dropout
output, so none of R2 to R10 is met by it.

## 5. Order of work

1. R1 first. Nothing else is citable until the release exists.
2. R4 and R3 next, because they decide whether M5 reports a defect in how
   paper 02 described its MAR rates.
3. R2, R7 and R8 run together.
4. R5, R6 and R10 once R4 is known.
5. R9 last, since it affects only Section 6.
6. R11 closes the set, then render through `tools/render.sh`.

## 6. Risks

- **Release delay.** R1 depends on a public repository decision that has
  not been made. Confirm that no confidential data is in the history and
  that the cited commits exist.
- **Paper 02 is fixed.** If R4 shows that the stored MAR cells have a
  lower realized rate than described, paper 02 cannot change. M5 reports
  the difference and does not edit paper 02.
- **Overlap with M6 and T1.** The doubly robust section of paper 16 is
  first-version and is excluded here. T1 already carries paper 16
  Sections 2 and 3, so M5 must not restate them.
- **Seeds.** The data files record no seeds. Draw-for-draw agreement
  with stored runs is not assured on a different platform (CLAUDE.md,
  Simulation server).

## 7. What was not checked

- I did not open `gxn1` source, scripts or tests.
- I did not recompute any number from paper 16.
- I did not read paper 16 Sections 6.3, 6.4 or 6.11 in full.
- Section numbers in the outline follow `docs/97` and may not match the
  current headings of paper 16.
- Journal fit for BMC MRM was not checked against current author
  instructions.
