# Base specification for the consolidated manuscripts
*2026-12-11 19:05 PST*

**Author.** pmsimstats team

**Status.** Proposal. This file is step 1 of the order of work in
`docs/97`. It declares one data-generating process (DGP), one analysis
ladder and one label map for manuscripts M1 to M7 and T1. It does not
change `NOTATION.md`, which governs. Section 4 lists the changes that
`NOTATION.md` would need if this proposal is adopted. Papers 01 and 02
are fixed and are not changed.

## Evidence

| Label | Meaning |
|-----------|-----------------------------------------------------|
| inspected | I read the text of `NOTATION.md`, `CLAUDE.md` or paper 15 |
| agent | reported by a review agent for `docs/97`, not rechecked |

Table: Evidence labels

The ladder and the DGP defaults below are inspected. The per-paper
deviations in Section 3 are agent reports. I did not reread papers 03 to
14 and 16 to 17 for this file. I did not read the stored data to confirm
which code each stored column holds.

## 1. The base DGP

Every manuscript uses the refined process unless it states a deviation
(inspected, `CLAUDE.md`, 'Named processes').

| Element | Base setting |
|--------------------|----------------------------------------------|
| Parameter set | the published Hendrickson set |
| Interaction | graded coupling, `Cor(BM, BR) = c.bm` on drug |
| Serial correlation | separable AR(1), rho = 0.7 per calendar week |
| Cross-factor terms | c_1 = 0.2 at every lag |
| Carryover on mean | anchored at the last on-drug mean |
| Non-PD matrices | refused (`stopOnNonPD = TRUE`) |
| Path allocation | fixed numbers, as in the original |
| DGP half-life | 0.5 week base, grid 0, 0.2, 0.5, 1, 2 weeks |
| Analysis half-life | 0.2 week when fixed |
| Standard errors | CR2 with Satterthwaite degrees of freedom |
| Seeds | paired across arms of a comparison |
| Platform | one container per comparison |

Table: Base DGP and analysis settings

A manuscript that departs from a row states the departure in its Methods
and in one sentence of its Limitations. The repair option
(`options(pmsimstats.allow_repair = TRUE)`) is used only by a study of
the repair itself.

## 2. The analysis ladder and the label map

### 2.1 Proposed display labels

| Label | Definition | Stored code |
|-------|-----------------------------------------------------|-------------|
| A0b | Hendrickson analysis with the baseline row | E0 or E0p |
| A1b | binary drug indicator, working-covariance SE | E1 |
| A2b | A1b with CR2 | E1cr2 |
| A3b | D_bc at the true half-life with CR2, an oracle | E2cr2 |
| A4b | half-life chosen by AIC, refit with CR2 | E7null_cr2 |
| A5 | A4 plus eta_t and bmc:eta_t, no baseline row | F1A0 |
| A5b | A5 fitted with the baseline row | F1A0 with row |
| G9 | A4 with the interaction in the selection model | E7cr2 |
| F1 | A5 with the half-life fixed at 0.2 week | F1 |
| F1A | A5 with the interaction in the selection model | F1A |
| F1A0B | A5 with a parametric-bootstrap calibration | F1A0B |

Table: Proposed display labels (inspected, `NOTATION.md` and paper 15)

The suffix b marks a fit with the baseline row. Papers 01 and 02 show A0b
to A4b because every analysis there includes the row. Paper 15 shows A4
without the row in some tables. A manuscript that mixes the two shows both
columns and says so.

### 2.2 The collision

The label A5 has had three meanings in the corpus (inspected).

| Source | Meaning of A5 | Meaning of A6 |
|---------------------|---------------------------------|---------------------|
| `NOTATION.md` (2026-11-18) | A4 plus eta_t terms (F1A0) | A5 with the baseline row |
| Paper 15 | A4 plus eta_t terms | not used; A5b replaces it |
| `docs/86`, `docs/87` | A4 with the baseline row | not used |
| Paper 02 stored files | A4 with the baseline row (agent) | not applicable |

Table: Meanings of A5 and A6

The agent report on paper 16 adds that paper 16 reads the stored paper 02
column named A5 as A4b. That reading is consistent with the stored
files and conflicts with the display label of paper 15.

### 2.3 Resolution

1. In every manuscript, A5 means A4 plus the expectancy terms. This
   follows `NOTATION.md` and paper 15.
2. The baseline-row version of A4 is always A4b. The phrase 'A5 as the
   baseline row' is retired.
3. The baseline-row version of A5 is A5b. The label A6 is retired.
4. Stored files that name the baseline-row analysis A5 are relabeled on
   input by one function, `to_a()` in
   `analysis/scripts/carryover-sensitivity/spec-labels.R`. The function
   needs one new rule for the paper 02 stored column.
5. The documents `docs/84`, `docs/86` and `docs/87` used A5 only for
   A4 with the baseline row. On 2026-12-11 their A5 became A4b and
   their A5s became A4bs. `docs/86` and `docs/87` carry a note, and
   their file names keep the old label. Their PDFs were not rerendered.
6. Paper 02 files that mention A5 (`README.md`, a 2026-06-16 revision
   plan) were not changed, because paper 02 is fixed. Paper 16 already
   documents the stored-column crosswalk and needs no change.

## 3. Deviations by paper (agent reports)

The table lists where each current paper departs from Section 1. A
consolidated manuscript either removes the departure by a rerun or states
it.

| Paper | Departure from the base |
|-------|----------------------------------------------------------------|
| 03 | none stated; published set, rho 0.7, c_1 0.2 |
| 04 | linear DGP, no Gompertz components, rho 0.3 per week |
| 05 | engine DGP: cross terms 0.1 and 0.05, rho 0.3, compounded carryover, days |
| 06 | fixture set (SDs 5, 2, 5), c_1 0.1, c_x 0.05, analysis half-life 1 week |
| 07 | c_1 0.2 and c_x 0.1, half-life 0, no De term |
| 08 | mean-shift only, c_1 0.1 and c_x 0.05, no carryover |
| 09 | mean-shift, half-life 0.5 week without carryover in the shift |
| 10 | base DGP, one design, one alternative cell |
| 11 | base DGP, both encodings, half-lives 0 to 1 week |
| 13, 14 | c_x 0.1 at different occasions, unpaired seeds, model-based SE |
| 15 | base DGP, published set, two sources of drivers |
| 16 | gxn1: rho 0.8, c_1 0.2, c_x 0.1, or rho 0.7 and c_x 0.2 |
| 17 | simcore2026 for some sections, published set for others |

Table: Departures from the base specification (agent)

## 4. Changes to `NOTATION.md` if this is adopted

1. Replace the paragraph on ladder labels A0 to A6 with Table in
   Section 2.1, and state the retirement of A6.
2. Add the rule in Section 2.3, item 2, to the baseline-row paragraph.
3. Add the stored-column rule of Section 2.3, item 4, to the crosswalk.
4. Record the base DGP of Section 1 as the default of the consolidated
   set.

## 5. What was not checked

- I did not read the stored data to confirm which code the paper 02
  column named A5 holds. Section 2.2 relies on the agent report and on
  the text of paper 15.
- I did not run `tools/notation-lint.pl` on this file.
- I did not inspect `spec-labels.R`. The rule in Section 2.3, item 4 is
  a design, not a tested change.
- The deviations in Section 3 are agent reports from 2026-12-11 and may
  already be out of date for papers under active revision.
