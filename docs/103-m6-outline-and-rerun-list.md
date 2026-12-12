# M6 outline and rerun list: dropout, bias and design choice
*2026-12-12 06:52 PST*

**Author.** pmsimstats team

**Purpose.** This document outlines manuscript M6 of `docs/97` and lists
the reruns that must finish before its text can be written. M6 merges
paper 09 with the interaction-bias, inverse-probability-weight (IPW)
and doubly robust (DR) results of paper 16. M5 defines the dropout
process, so M6 uses it and does not describe it. The format follows
`docs/98`. Nothing here has been run. One stored number was recomputed
from stored output (Section 1).

## Evidence

| Label | Meaning |
|-----------|--------------------------------------------------------|
| inspected | I read the passage in the manuscript or script listing |
| stored | I read the number from a stored output file |
| agent | reported by a review agent for `docs/97`, not rechecked |
| proposed | a design choice made here, not yet agreed |

Table: Evidence labels

For this outline I read the Abstract, Implications, Limitations and
Reproducibility sections of paper 09, the Design comparison section, its
referee report of 2026-10-28 (Summary only), and the Aims, population,
interaction-bias, IPW, DR, Discussion and Reproducibility sections of
paper 16. I read the stored summary files of paper 09 under
`analysis/data/informative-dropout-by-design-published/`. I did not open
the paired driver `20-paired-dropout.R`, the `gxn1` scripts or any
`gxn1` output. Paper 16 has no numbered Sections 6.6 to 6.9. I took them
to be the sections named 'Bias by mechanism at the population level',
'Bias of the interaction estimate by mechanism', 'Inverse-probability
weights' and 'Doubly robust analysis, first version' (proposed mapping).
The section 'Further process extensions, first versions' is in neither
M5 nor M6 as `docs/97` is written, and needs a home.

## 1. The question and the claim

**Question.** How do the rate and the mechanism of dropout change the
bias, precision and power of the biomarker-by-drug interaction test in
aggregated N-of-1 designs, and which estimators correct the bias?

**The agent figure of 0.66 is confirmed from stored output.** Paper 09
reported that CO has a relative efficiency of about 0.66 against the
Hybrid design (agent). I read `paired-cells.csv` of the published-set
run (stored, 1,000 replicates per design, total N = 70, mean-shift
encoding, binary exposure analysis, no dropout). The empirical standard
deviation of the interaction estimate was 1.120 (MCSE 0.025) in the
Hybrid design, 1.139 (0.025) in OL+BDC and 1.376 (0.031) in CO. The
relative efficiency of CO to the Hybrid design is (1.120/1.376)^2 =
0.663. The same ratio for OL+BDC is 0.686. CO would need 1.51 times as
many participants for equal precision if precision scales with N. The
MCSE of 0.663 is about 0.04 by the delta method, which treats the two
designs as independent (inferred, not computed from the replicates). The
figure holds at one parameter point, one encoding and one analysis, and
it is not an A4b result.

**Other stored figures (stored, no dropout, N = 70, 1,000 replicates).**
CR2 power was 0.853 (MCSE 0.011) in the Hybrid design, 0.835 (0.012) in
OL+BDC and 0.737 (0.014) in CO. Under 40 percent magnitude-driven
dropout the power fell to 0.770 (0.013), 0.757 (0.014) and 0.594 (0.016).
The paired power loss was 0.083 (0.011), 0.078 (0.012) and 0.143 (0.013).
Null CR2 rejection was 0.047 in the Hybrid design, 0.062 in OL+BDC and
0.041 in CO (1,000 null datasets each, MCSE about 0.007). The
0.853 matches one of the three power values that `docs/98` R3 must
reconcile.

**Claims the stored evidence supports so far (inspected, paper 09 and
paper 16).**

- The Hybrid and OL+BDC designs carry the same precision and lose it to
  dropout at the same rate. The standard error rose by a similar factor
  in all designs at 25 percent MCAR dropout.
- Mechanism sets the direction and size of the bias. Directional dropout
  attenuated the estimate in every design, and most in CO.
- In paper 16, at 1,600 participants, the bias in the interaction
  coefficient caused by dropout was small against the coefficient.
  Estimated weights matched oracle weights when the observed history
  carried the cause. No analysis removed the bias when dropout depended
  on the current outcome.
- A mismatched analysis half-life of 0.5 week biased the estimate in
  OL+BDC and the Hybrid design. At no dropout the bias was -0.344
  (MCSE 0.040) and -0.229 (0.039) against a true value of -3.6 (stored).

**The gaps M6 must close.**

1. Paper 09 and paper 16 use different engines and different DGPs.
   Paper 09 uses its own hazards, the mean-shift encoding, N = 70 and one
   parameter point (inspected, Limitations). Paper 16 uses the `gxn1`
   process, a `decaying` between-process structure, rho = 0.8 and N =
   1,600 per replicate (inspected, Aims). No stored number compares the
   two.
2. Neither paper fits A4b. Paper 09 fits a binary indicator and a 0.5-week
   indicator. Paper 16 fits a0b and a1b with the baseline row and
   excludes the MMRM and a4b (inspected).
3. The two papers disagree on design. Paper 09 finds the Hybrid design
   and OL+BDC interchangeable. Paper 16 finds an available-case bias of
   about -1.7 to -2.7 (times 1,000) in OL+BDC under dependence on the
   previous outcome and none in the Hybrid design. The OL+BDC result
   rests on 120 replicates per cell and its suggested cause is untested
   (inspected).
4. The IPW and DR evidence is at N = 1,600 and larger. Paper 16 states
   that the behavior of the weights at 35 to 70 participants was not
   examined, and that the p values of the weighted analyses are not valid
   (inspected).
5. The DR analysis covers the closed-form contrast only. It has no
   mixed-model interaction version, and paper 16 finds the interaction
   barely affected by dropout in that design (inspected).

## 2. Proposed outline

Target length is about 9,000 words (proposed). Source sections are in
parentheses.

| Section | Content | Source | Words |
|---------|--------------------------------|-------------------------|-------|
| 1 | Introduction: dropout in N-of-1 designs, what is known, what is missing | 09 Intro, 16 Background | 700 |
| 2 | Setting: designs, estimand, base DGP, ladder | cite 01, 02, BASE-SPEC | 600 |
| 3 | The dropout process in brief: the presets used, with a pointer to M5 | cite M5 | 500 |
| 4 | Simulation design: paired datasets, grid, performance measures | 09 Sim design, 16 Aims | 800 |
| 5 | Precision: rate sets the standard error, design efficiency | 09 Results, Design comparison | 1,300 |
| 6 | Bias by mechanism: means, the interaction, available case against complete case | 16 population, interaction bias; 09 Bias | 1,700 |
| 7 | Correction: estimated and oracle weights, doubly robust analysis | 16 IPW, DR | 1,500 |
| 8 | Implications for design choice | 09 Implications | 900 |
| 9 | Discussion and limits | 09, 16 | 700 |
| 10 | Conclusions (numbered) | all | 300 |

Table: Proposed outline

**What is cut (proposed).**

- Paper 09's formal missing-data classification and its vulnerability
  windows. The referee report records that three of four promised
  contributions were not carried out (inspected, Summary). The survivors
  are one paragraph in Section 3 and a pointer to M5.
- The unpaired 16-cell prototype and its comparison (paper 09 Section
  'earlier unpaired prototype'). It is superseded.
- The 'Why the results differ from Hendrickson et al.' discussion moves
  to M5, which already holds the comparison with the published figures.
- The extensions section of paper 16 (intermittent pattern, outcomes
  after discontinuation, tipping point, application controls). It has no
  bias results by its own account. It needs a home in M5 or the tutorial.
- The glossaries merge into one.

**Order of argument.** Section 5 shows that rate and design set the
precision. Section 6 shows that mechanism sets the bias. Section 7 asks
which corrections remove it. Section 8 turns these into design advice.
The headline may be that dropout costs precision more than accuracy for
the interaction (agent, inferred from both papers). That is a modest
finding and fits *Clinical Trials* only if the design comparison is on
the shared DGP and A4b.

## 3. Decisions needed before the reruns

1. **Engine.** Paper 09 uses an in-repo driver. Paper 16 uses `gxn1`.
   Proposed: `gxn1` only, so M6 and M5 share one process. This makes the
   `gxn1` release a gate for M6.
2. **Designs.** Proposed: Hybrid, OL+BDC and CO. The OL design is
   excluded, because the referee report records that its row tests a
   different coefficient (inspected). The stored paper 09 run has no OL
   design.
3. **Encoding.** Paper 09 used mean shift only. `docs/98` settled on both
   encodings for M2. Proposed: the same here, because CO's efficiency may
   depend on the encoding (inferred, unchecked). The cost doubles.
4. **Dropout rates.** Paper 09 used 25 and 40 percent. Paper 16 used 20
   percent and calibrated at 0.10, 0.20 and 0.30 (inspected). Proposed:
   0.10, 0.20 and 0.30. A 0.40 arm needs its own calibration check.
5. **Sample size and effect size.** Paper 09's protocol listed N = 35, 70,
   100 and effect sizes 0, 0.3, 0.6 and ran none (inspected). Proposed: N
   = 35, 70, 140 as in M2, and c_bm = 0, 0.25, 0.45. The value 0.45 is
   below the Hybrid feasibility bound of 0.480 (inspected, `CLAUDE.md`).
6. **Doubly robust analysis.** It is a first version for the closed-form
   contrast. Proposed: keep it in M6 only if R7 extends it to the
   interaction. Otherwise cut it to a paragraph and move the first
   version to M5.
7. **Home for the extensions section of paper 16.** Proposed: M5.

## 4. Rerun list

Costs are not estimated. The simulation host gives each job 8 cores and
runs one job at a time (inspected, `CLAUDE.md`). Paper 09's stored run
took the time recorded in `paired-meta.rds`, which I did not read. Every
rerun uses paired seeds, one container, the base DGP and `stopOnNonPD =
TRUE`, and records the git commit and package versions in the output.

| ID | Rerun | Closes | Gate | Existing driver |
|----|--------------------------------------------|-----------------|------|----------------|
| R1 | Paired design study on the base DGP through `gxn1` presets: three designs, dropout 0.10, 0.20, 0.30, analyses A4b and A2, available case | engines differ; no A4b | blocks M6; needs `gxn1` release | `20-paired-dropout.R` (to port) |
| R2 | Sweep N = 35, 70, 140 and c_bm = 0, 0.25, 0.45 on R1 | one parameter point | blocks Sec. 5, 8 | none |
| R3 | Repeat R1 under mean moderation | one encoding | Sec. 5, 8 | `20-paired-dropout.R` |
| R4 | Map paper 09's four hazards to `gxn1` presets, and relabel 'worsening-driven' | label disagrees with mechanism | blocks Sec. 3 | none |
| R5 | Resolve OL+BDC against Hybrid bias at 300 or more replicates per cell, with A4b and an AR(1) residual | 120 replicates, cause untested | blocks Sec. 6 | `04-missing-ipw-bias.R` in `gxn1` |
| R6 | Estimated IPW at N = 35, 70, 140, with a valid test (participant bootstrap that refits the weights) | N below 1,600 not examined; weighted p values invalid | blocks Sec. 7 | `R/ipw.R`, `04-missing-ipw-bias.R` |
| R7 | DR pseudo-outcomes for the interaction in the mixed model, with null size | DR covers the contrast only | blocks Sec. 7 if kept | `10-missing-dr.R`, script 12 |
| R8 | Complete-case, available-case, likelihood and IPW compared in one run under all presets on A4b | A4b and MMRM excluded | Sec. 6 | `04-missing-ipw-bias.R` |
| R9 | Null size of CR2 under each dropout condition, A4b, at least 3,000 null datasets | OL+BDC null 0.062 at 1,000 | Sec. 5 | `cr2-olbdc-check/01-run-cr2-null.R` |
| R10 | Relative efficiency of CO with MCSE at each cell of R2 and R3, from paired replicates | 0.663 has an approximate MCSE | Sec. 5 | `21-summarise-paired.R` |
| R11 | Record seeds and commit in every `gxn1` output file | data files record no commit or seed | all | `gxn1` scripts 01 to 10 |
| R12 | Rerun everything in the container with the tagged `gxn1` version | stored tutorial runs use 0.0.0.9000 at 726ab5c | all | `20-run-paired.sh` |

Table: Rerun list. Driver names come from paper 09 and paper 16
Reproducibility sections and from directory listings. I did not open
them to confirm that they can be reused or take a baseline-row option.

**Dependencies on M5 and the `gxn1` release.**

- R1 to R8 call the `gxn1` process, so each needs the tagged release.
  Until then they can only run against commit 726ab5c or later, and the
  results would cite an untagged commit.
- Sections 3 and 4 of M6 cite M5 for the presets, the calibration and the
  known-mean check. M6 cannot be written before M5 fixes the preset names.
- Paper 16's stored bias numbers come from `gxn1` scripts that are not in
  this repository (inspected). Nothing in this repository regenerates
  them. R1 to R8 are the only way to bring them in.
- The comparison with paper 02's stored cells uses
  `analysis/data/carryover-sensitivity/published/a5-baseline/all.rds`.
  Paper 02 labels the row analysis A5 in that stored column, which
  `BASE-SPEC.md` relabels A4b. M6 must use the new label.

**Order of work.**

1. Decide the seven items in Section 3.
2. Wait for the `gxn1` tag. R4 and R11 need only reading and can start.
3. Run R1 with `--smoke` to check the port, then R1, R9 and R10.
4. Run R2 and R3 once R1 agrees with the stored paper 09 numbers where
   the settings coincide.
5. Run R5 to R8. Run R7 only if decision 6 keeps DR.
6. Run R12 and render through `tools/render.sh`.

**Risks (inferred).**

- The port in R1 may not reproduce the stored paper 09 numbers, because
  the hazards, the encoding and the allocation differ. Agreement at
  coincident settings is the test of the port.
- Both papers report a small effect of dropout on the interaction. The
  sweep may leave M6 with a small-effect result at every N.
- Platform differences make draw-for-draw comparison with the stored
  Linux run impossible (inspected, Limitations).

## 5. What was not checked

- I did not open `20-paired-dropout.R`, `21-summarise-paired.R`, any
  `gxn1` script, or any `gxn1` output file.
- I did not recompute the MCSE of the 0.663 from replicates.
  `paired-replicates.rds` is available for that.
- I did not check whether the 2026-10-28 referee findings on paper 09
  (the mislabeled 'worsening' condition, the OL row, the 10 percent bias
  in the prototype) were all fixed in the current text. The stored
  no-dropout bias of 0.059 (MCSE 0.035) in the Hybrid design suggests
  the prototype bias is gone.
- I did not check the DR and IPW numbers of paper 16 against the `gxn1`
  output. They are inline values read from copies of the data files.
- The target journal, *Clinical Trials*, was not checked against current
  author guidance.
