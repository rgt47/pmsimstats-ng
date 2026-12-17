# D10. Registers and project record
*2026-12-12 08:08 PST*

**Author:** pmsimstats team

## 1. Purpose, prerequisites and evidence regime

This document holds what the other nine consolidated documents refer to but
do not carry. It has two layers. The live registers are lists that stay
open and that a maintainer updates. They are the number-trace master
table, the analysis label map, the parameter-set table, the evidence-regime
register, the merged open items, the errata, the bibliography and the
status of the implementation. The frozen record is dated material that does
not change. It holds the decision history, the conflict register CR-01 to
CR-56, the gap list, a legacy note, the literature and novelty record, the
verification log of the matrix builder, the 38 dated notes of the
mathematics compendium and the tables of `docs/legacy/23`.

The reader needs no prior document. A reader who wants a number of D2 to D9
starts at Section 3.1 and follows the row for that table to its script,
output file and run identifier. A reader who wants to know whether a number
survived the parameter-set remediation starts at Sections 3.3 and 3.4.

D10 reports no new simulation. We did not run the scripts named in the
trace table. We copied the trace appendices of D2 to D9 into one table,
joined their conflicts, and read the seven referee reports on D3 to D9 for
errors in the source whitepapers. We also extracted the 38 notes from the
compendium with a script.

### 1.1 Evidence labels

The drafts D1 to D9 define their evidence labels differently. D10 uses one
master set. The first six labels are those of D2.

- 'Verified' means the cited source ran the computation and stored the
  output. We read the source and did not rerun it.
- 'Reproduced' means we reran arithmetic or a script for this document.
- 'Inspected' means we read code, a stored file or a document.
- 'Derived' means the statement follows from an equation or a count.
- 'Inferred' means a judgment from the pattern of the evidence.
- 'Unverified' means we did not check the statement.
- 'Quoted' means that the statement or value is taken from another document
  and that the quoting author did not check it. It does not say whether the
  quoting author opened the source. Where that matters, the entry says
  'not opened'.
- 'Argued' means a reasoned position that no computation checked.
- 'Referee' is a qualifier. It marks a statement that a referee report
  asserted.

Every entry of the registers carries one of these labels in its text or in a
column. Entries copied from a draft keep the label that the draft gave.
Entries that come from a referee report carry the label 'inspected, referee'
unless the referee reran the check. The table maps the labels of the drafts
to the master set. Only the differences are listed.

| Label | Draft usage that differs from the master | Drafts |
|---|---|---|
| quoted | the document was not opened, which D3 states in a second definition of 'quoted' | D1, D3 |
| quoted | the document was read and the source gives the value, which we did not check | D6, D9 |
| argued | a reasoned position that no computation checked | D1, D8 |
| argued | 'the source gives the statement' | D6 |
| verified | not applied, and the same status is written 'inspected' | D6, D9 |
| verified | 'verified (docs/N)' for a source that ran and stored the result | D2, D4, D5, D7, D8, D10 |
| reproduced | closed form or arithmetic only | D1, D3 |
| reproduced | the whole computation | D4 |
| reproduced | arithmetic or stored replicates | D7 |
| reproduced | arithmetic or a script | D10 |
| inferred, unverified | 'usual meaning', no definition | D5 |

Table: Evidence labels of the drafts against the master set (inspected,
from the label audit). D3 defines eight labels in a paragraph that says six.

### 1.2 Evidence regime of this document

The registers are inspected. D10 reproduced two computations only. The
first is the extraction of the 150 `\note{}` blocks of the compendium
(Section 6). Of these, 38 lie in lines 2138 to 4480. Forty-five begin with a
date, and 12 of the 38 contain a date. The second is the count of rows in the
trace table and the classification of the rows that lack a run identifier. Both
are counts and not simulation results.

Rows and entries copied from D2 to D9 keep the label that the draft gave
them. A row marked 'reproduced' or 'verified' records what the draft or
its source did. It does not record that D10 reran the computation. A
statement taken from a referee report carries the label 'inspected,
referee' only where a referee wrote it. Where no referee wrote it, we say
so in the entry.

Four open decisions of `docs/96` Section 7 are not settled here. They are
decision 4 (the gradual-onset rule), decision 5 (which stress-test numbers
survive), decision 7 (the G10 null rate of paper 01 against paper 15) and
decision 10 (which closed form D4 reports). Each register states both sides
and tags the affected row.

Two settled decisions shape the content. Decision 8 retires `docs/legacy/23`
and moves its unique tables here. Section 3.18 states what D10 carries and
what it does not. Decision 1 makes F1 at a fixed 0.2-week analysis
half-life the recommended analysis, with F1A0B provisional. The label map
in Section 3.2 follows it.

## 2. Summary for a clinician

A reader who uses these documents to plan a trial needs to know three
things from this one. First, which number is safe to quote. Second, which
statements in the earlier whitepapers have been found wrong. Third, what
remains undecided.

1. Every table of D2 to D9 has a row in Section 3.1 that names its script,
   its output file and its run. Of the 98 rows, 58 give no job number,
   date, seed or commit. Of these, 29 are simulation outputs. Eight
   conflicts between drafts and one gap are listed in Section 3.1.2.
2. The stored stress-test, covariance-study and quick-simulation runs
   probably used the published response parameters, because `docs/70`
   Section 4 lists their drivers as 'Published'. We did not audit that
   listing. Paper 01 driver 19, the drivers of paper 02 and the tutorial
   grids that D5 and D9 quote probably used the replaced set simcore2026
   (inferred). Section 3.3 gives the table.
3. The errata register lists 35 entries. The largest changes are these.
   The Hybrid-to-crossover noise ratio of CSP 563 is 0.37 to 0.43 and not
   0.37 to 0.41. The switch counts of `docs/39` and `docs/68` follow
   different conventions. The gap between the ceilings 0.480 and 0.518
   comes from the half-life and from the earlier cross-factor constant and
   not from a cross-lag constant alone. The statement 'decaying factor costs
   little' of `docs/91` and `docs/93` compares two encodings and not two
   decay factors. `implementations/original` is a third variant and not the
   published code.
4. The merged open-items list has 59 entries. Four are decisions for the
   project lead. The others are reruns, code changes, checks, three
   items that the drafts or `docs/96` have since settled and three
   minor items. Section 3.6 tags each with
   what would resolve it.
5. The registers of 2026-10-15 in `docs/legacy/series/appA` to `appD` were stale
   by two months. We rebuilt them from the later sources and marked the
   entries that we could not check.

## 3. Main text

### 3.1 Number-trace master table

The table collects the number-trace appendices of the eight drafts into one
table. It has one row per table of a draft. A row that covers several
tables of a draft gives their numbers in the Table column. We did not
re-derive any value. We changed only the form: the drafts use five
different layouts, and we mapped each to one set of columns.

D2 has no trace appendix. We built its rows from the captions and the
evidence labels in the text of D2 and from its Section 11. D7 gives its
trace per number and per section. We grouped its rows by table and took the
scripts and files from its Section 6. We label both groups 'inspected'.

Paths are abbreviated as follows.

- `CCF` is `analysis/data/quick-sim/carryover-closed-form/`.
- `CCS` is `analysis/scripts/quick-sim/carryover-closed-form/`.
- `SS` is `CCF/strawman-stress/` and `SS02` is `CCF/strawman-stress-th02/`.
- 'scratch' in a script column means a check script written by the draft
  author. Most are kept in `analysis/scripts/whitepaper-checks/`
  (`d3-check.R`, `d04-ledger-check.R`, `d05-*.R`, `d07-*.R`, `d09-*.R`).
  'scratch' in an output column means a scratchpad output that was not kept.
- 'none stated' means the draft gives no value. 'none' means the table is a
  closed form or a derivation and the run has no identifier.

The last column gives the regime as the draft states it and, in square
brackets, the identifier of the master register of Section 3.4. Section
3.4 maps the regime labels that differ between drafts to these identifiers.

| Doc | Table | Source file | Script | Output file | Run id | Evidence regime |
|---|---|---|---|---|---|---|
| D2 | Commit history, parameters | `series/ch03` | none | none | none | inspected [CF] |
| D2 | Closed-form power by coupling rule | docs/37 §5.1 | `CCS/01-e9-closed-form.R` | not stated in D2, D4 gives `CCF/e9-closed-form-curves.csv` | none | verified, closed form, compound symmetry [CF] |
| D2 | Power of published analysis by generator version | docs/53 §8.3, docs/55 §7.3 | `hendrickson-problems/14-graded-patch-58b32a9.R`, `55-power-check.R` | not stated | 500 replicates, MCSE at most 0.0224 | verified in the source, published pipeline, recursive [PUB]. D2 gives run B at 0.1 week as 0.078 and D3 gives 0.076 (conflict C-04) |
| D2 | Mean published Hybrid interaction estimate, N = 70 | docs/55 §7 | `55-power-check.R` | not stated | 500 replicates | verified in the source [PUB] |
| D2 | Ceiling, failures, repairs, repair correlations | docs/36 §4.1 to 4.3, §6.5 | `10-strawman-58b32a9.R` | not stated | none | verified, deterministic counts [CF] |
| D2 | Published against intended off-drug means | docs/53 §8.1 | docs/53 scripts | not stated | none | verified, closed form [CF] |
| D2 | Treatment-effect bias at 2 weeks | docs/53 §9.1, docs/81 §6H | `CCS/50-matrix-cells-gxn1.R` | `CCF/matrix-cells-gxn1-rerun-2026-12-11/te-closed-form.csv` | rerun 0a, 2026-12-11, Monte Carlo files not compared | reproduced, closed form, anchored against compounding [CF] |
| D2 | Coupling $g_t$ on Hybrid path 1, pattern table | docs/55 §4.5, docs/53 §9.5 | none | none | none | verified, derived [CF] |
| D2 | Published, 2024 head and refined process | docs/53, 55, 36 | none | none | none | inspected, reconciliation ledger [CF] |
| D3 | Gompertz landmarks | docs/24, 25, ch05 | scratch `d3-check.R` | console | none | closed form, reproduced [CF] |
| D3 | Carryover means by form | docs/53 §6.2 via ch06 | scratch `d3-check.R` | console | none | closed form [CF] |
| D3 | Ceilings by correlation | docs/44 Step 6 | not stated | `CCF/ceilings-graded-by-rho.csv` | none stated | closed form [CF] |
| D3 | Ceilings, even schedule, rules 1 and 2 | docs/32 §3.3, 4.3, docs/91 §5.3, docs/93 | `coupling_ceiling()` of gxn1 | not stated | none stated | closed form [CF] |
| D3 | Closed-form power and sample sizes under the rules | docs/91 §7.1, 7.2, 7.4 | `CCS/89-gradual-onset-tables.R` | `CCF/gradual-onset-tables/table1-gradual.csv`, `table4-gradual.csv` | files dated 2026-12-10 | closed form, rule provisional [GRD] |
| D3 | Monte Carlo under the rules | docs/91 §7.3 | patched shift in memory, A4b | not stated | none stated, 1,000 replicates | quoted, not rerun [GRD] |
| D3 | Power under adjustments, common-grid contrast, configurations D and E | docs/36 §6.8 via ch10, ch07 | `hendrickson-problems/04-power-simulation.R` | `hendrickson-problems/power-sim/power-summary-reps500-car1-anchored.csv` | none stated, 500 replicates | quick-sim, anchored [QS1] |
| D3 | Stress-test F1 power | ch10 | `CCS/11-strawman-stress-test.R` | `SS/summary-full-anchored.csv` | job 15 | stress test, anchored, 0.5-week analysis, allocation inferred randomized [T2] |
| D3 | Free-baseline raw against centered, scale invariance | docs/78 §2, 3 | `biomarker-scaling/02-free-baseline-check.R`, `01-invariance-check.R` | not stated | none, 300 replicates and 20 data sets | synthetic [SYN] |
| D3 | Prognostic cells | docs/51 Feature 6 via docs/49 | `CCS/11-strawman-stress-test.R` | `SS/decision-screen-ds-nosym-all14.csv` | none stated | stress test, recursive [T1] |
| D3 | Dropout cells, size (Feature 9: 0.068, 0.079, 0.071, 0.075) | docs/51 Feature 9 | `CCS/11-strawman-stress-test.R` | `SS/summary-full.csv` | none stated, 1,000 null trials | stress test, recursive [T1] |
| D3 | Dropout cells, F1 power 0.352 (MCAR) and 0.319 (MAR), in the table of D3 Section 3.9.1 | `ch10` | `CCS/11-strawman-stress-test.R` | `SS/summary-full-anchored.csv` (cited in the table caption, not in the D3 trace) | none stated | stress test, anchored, allocation not stated [T2] |
| D4 | 1, 18 band width | docs/76 Tables 3, 6 | `hybrid-design-primer/03-band-width-tutorial.R` | `band-width/` | seeds 7601 to 7604 | closed-form power, published construct [CF] |
| D4 | 2 free baseline | docs/78 §3 | `biomarker-scaling/02-free-baseline-check.R` | none stored | 300 replicates | synthetic [SYN] |
| D4 | 3, 4 | docs/35 §4.7, docs/63 §4 | none | none | none | derived [CF] |
| D4 | 5, 6 ceilings | docs/34 §4, docs/35 §6, docs/37 §5.5, 5.8 | `cbm-ceiling/01-cbm-ceiling.R`, scratch `d04-ledger-check.R` | `design.csv`, `path.csv`, `e9-ceilings-designs.csv` | 2026-10-01, reproduced 2026-12-12 | ceilings [CF] |
| D4 | 7 ceiling by correlation | docs/34 §4.4 | `01-cbm-ceiling.R` | `rho.csv` | 2026-10-07 | ceilings [CF] |
| D4 | 8 repair near the boundary | docs/34 §4.7 | `01-cbm-ceiling.R` | not recorded | not recorded | ceilings [CF] |
| D4 | 9 prognostic boundary | docs/65 §5 | `carryover-sensitivity/31-prognostic-coupling-ceiling.R` | `coupling-ceilings.rds` | not recorded | refined, rho 0.7, half-life 0.5 [CF] |
| D4 | 10 to 12, 15 to 17 closed-form curves, gap, per path, factorization | docs/37 §5.4, 5.7, 5.8 | `CCS/01-e9-closed-form.R` | `CCF/e9-closed-form-curves.csv`, `e9-power-vs-gap.csv`, `e9-per-path.csv`, `e9-factorization.csv`, `e9-closed-form-curves-designs.csv` | 2026-12-03, copy in `e9-gxn1/` 2026-12-04 | closed form, anchored, fixed allocation [CF] |
| D4 | 13 | docs/76 Table 5 | `CCS/89-gradual-onset-tables.R` | `CCF/gradual-onset-tables/table4-gradual.csv` | files dated 2026-12-10 | closed form, compound symmetry [CF] |
| D4 | 20, 21 | docs/37 Table 5.0 and stored output | `CCS/89-gradual-onset-tables.R` | `table1-gradual.csv`, `table4-gradual.csv` | files dated 2026-12-10 | closed form, gradual rule provisional, decision 4 open [GRD] |
| D4 | 14 | docs/37, docs/81 §6H | `CCS/89-gradual-onset-tables.R` | `table1-gradual.csv` | files dated 2026-12-10 | closed form, anchored [GRD] |
| D4 | 19 closed form against Monte Carlo | docs/37 §6, docs/81 §6I | `CCS/01-e9-closed-form.R` | `CCF/e9-closed-form-vs-mc.csv`, overwritten 2026-12-03, copy in `e9-gxn1/` | 5,000 trials per cell | Monte Carlo, anchored, block rows do not reproduce from the stored file [MC37] |
| D4 | 22 | docs/81 §6H | `CCS/30-matrix-cells.R` | `CCF/matrix-cells/`, `matrix-cells-gxn1/` | 2026-12-03, 2026-12-04 | closed form with 5,000 trials [BLD] |
| D4 | 24 | docs/37 Appendix A | `hendrickson-problems/14-graded-patch-58b32a9.R` | `graded-patch-reps500.csv` | 500 replicates | published pipeline, recursive [PUB] |
| D4 | 25, 26 | docs/37 §6 | `CCS/06-single-path-lme.R` | `single-path-lme/summary-reps1000.csv` | 1,000 replicates, 2026-10-08 | Monte Carlo, anchored [MC37] |
| D4 | 23, 27 | none | none | none | none | pointer and index tables |
| D5 | Evidence regimes, Section 1.2 (R1 to R5) | `docs/39`, `40`, `68`, `34` | none | none | none | text, classification. D5 R1 closed form at rho 0.8 [CF], R2 `docs/40` anchored [PUBA], R3 stored grids [G9A, G9B], R4 feasibility bound [CF], R5 closed form at rho 0.7 [CF] |
| D5 | Hybrid paths | docs/40 §2 | scratch `d05-checks.R` | console | reproduced 2026-12-12 | inspected [CF] |
| D5 | Component means, per-path slopes | docs/40 §3, 5 | `hybrid-design-primer/01-figures.R` | `hybrid-design-primer/hybrid-component-means.csv`, `interaction-gap-by-path.csv` | verified in docs/40, rerun 2026-10-09 | R2 anchored, published construct [PUBA] |
| D5 | Contrast variance, CS, spacing, best and robust designs, open-label table, block comparisons | docs/39 §3, 5, 6, 7, 8 | `02-design-characteristics.R`, `03-optimal-spacing.R`, `04-design-search.R`, `05-block-comparison.R` | `design-contrast-structure.csv`, `optimal-spacing*.csv`, `design-search-*.csv`, `block-comparison*.csv` | verified in docs/39 | closed form, rho 0.8 [CF] |
| D5 | Switch table | docs/39 §4 | `04-design-search.R` | `design-search-by-switches.csv` | verified | closed form [CF] |
| D5 | MC checks | docs/39 §9 | `04-design-search.R` | `design-search-mc-check.csv` | 41 rows, max abs z 1.974 | Monte Carlo [MC37] |
| D5 | Time-part table, $f(d)$ maximizers, separable bounds, CS formula check | docs/39, docs/68 §6.2, docs/96 §6.1, docs/34 §5.1 | scratch `d05-checks.R`, `d05-fd.R`, `d05-sep.R`, `d05-cs.R` | console | reproduced 2026-12-12 | closed form at rho 0.7 and 0.8 [CF] |
| D5 | AR(1) bound effects, `covar` and CS bounds | docs/34 §4.1, 5.2 | `cbm-ceiling/02-ceiling-determinants.R` | `cbm-ceiling/determinants*.csv` | verified in docs/34 | feasibility bounds [CF] |
| D5 | G9 size and power, grid 1 | docs/68 §9.1 | `tutorial-design/01-co-vs-hybrid-heatmaps.R` | `g9-size-n70.csv`, `g9-power-n70.csv`, `g9-power-difference-n70.csv` | simrun job 40, host not stated | stored grid, paper 01 [G9A] |
| D5 | Ladder size and power, grid 2 | docs/68 §9.1 | same | `ladder-size.csv`, `ladder-power-cbm045.csv` | simrun job 27, host not stated | stored grid, paper 02 [G9B] |
| D5 | Design presets | docs/85 §4.5, §11 | none | gxn1 `R/design.R`, `R/presets.R` | head `50a5c53` | inspected, tests not rerun [GX] |
| D5 | Contrast variance ratios at rho 0.7 | `design-contrast-structure.csv`, referee | scripts 22, 23 machinery | not stored | referee, not rerun by D5 | closed form [CF] |
| D5 | Power at rho 0.7, proportional rules | scripts 22, 23 headers | `22-proportional-moderation-designs.R`, `23-csp563-covariance-designs.R` | `proportional-moderation/closed-form-power.csv`, `csp563-covariance/closed-form-power.csv`, `hybrid-vs-co.csv`, `monte-carlo-check.csv` | inspected, not rerun | closed form, mean-moderation rules [CF] |
| D6 | 3.2 guard check | docs/45 §8 | `10-dbc-preexposure-check.R` | `dbc-preexposure/` | 250 replicates per cell | 'R1', conflict C-05 [C4] |
| D6 | 3.2 raw power by assumed half-life | docs/45 §7 | `08-covariance-study.R --arms dbc` | `summary-alt250-null500-dbc.csv` | exposure pass, 2026-10-06 | recursive, fixed [C2] |
| D6 | 3.3 misfit, size and power by time form | docs/42 §2, 4 | `07-time-adjustment.R` | `time-adjustment/summary-reps500.csv`, `summary-reps1000-null.csv` | 500 and 1,000 replicates | anchored rerun [C3] |
| D6 | 3.3 CS Hybrid null by time form, 3.6 size and kappa, size-adjusted power | docs/45 §4.1, 4.4, 5 | `08-covariance-study.R`, `09-covariance-study-tables.R` | `summary-alt250-null500-combined.csv`, `size-adjusted-power-alt250-null500.csv` | 250 alternative, 500 null | recursive, fixed [C1] |
| D6 | 3.4 variances by phase, closed-form power E9, E9b | docs/41 §3, 6, docs/37 | `02-baseline-propositions.R`, `01-e9-closed-form.R` | stored in script, docs/37 | none | closed form [CF] |
| D6 | 3.5 raw power shared, freed, covariate | docs/45 §6 | `08-covariance-study.R --arms followup` | `summary-alt250-null500-followup.csv` | 250 replicates | recursive, fixed [C2] |
| D6 | 3.5 null rates in prognostic cells, 3.7 null rates | docs/48 §2, docs/56 §5.1 | `11-strawman-stress-test.R`, `56-stress-summary.R` | `SS/summary-full*.csv`, `decision-screen-ds-nosym-all14.csv` | 1,000 trials per cell | stored stress test [T1] |
| D6 | 3.7 size-adjusted power, N = 2000 example | docs/56 §5.2, 4.4 | `56-stress-summary.R`, `56-example-trial.R` | `decision-power-ds-nosym-all14.csv`, `analysis/data/recommended-analysis/` | 500 trials per cell, seed 20261010 | stored stress test [T1] |
| D6 | 3.9 F1A against F1 | docs/56 §6.1 | `56-stress-summary.R` | `replicates-full.rds`, `replicates-full-extra2.rds`, `56-f1a-by-selected-h.csv` | 10,999 paired trials | stored stress test [T1] |
| D6 | 3.9 power, docs/57 columns | docs/57 §8.3 | `11-strawman-stress-test.R --extra3` | `decision-power-f1-nosym-ext3-anchored.csv` | simrun job 14 | 'R4', conflict C-02 [X57] |
| D6 | 3.9 power, docs/64 columns | docs/64 Results | `05-f1a0b-evaluation.R` | `f1a0b-evaluation/summary.rds` | 500 replicates per cell | paper 02 driver [X64] |
| D6 | 3.10 family, noise, variants tables | docs/86 T1, T2, docs/87 T3b | `59-run-a5-baseline.R`, `60`, `61`, `62`, `64`, `65` | `a5-family.csv`, `a5-noise/`, `a5-variants-family.csv` | run of 2026-12-04, 47,000 trials | paper 02 ladder, baseline row [A5F] |
| D6 | 3.10 Table 4a | docs/87 §4 | `77`, `78` | `baseline-visit-{diffs,rates}.csv` | 1,000 trials per cell | gxn1 runs [GX] |
| D6 | 3.12 Study B | docs/31 §11.3 | paper 06 scripts | `analysis/data/derived_data/component-decomposition/study-b-balanced-summary.rds` (path from the D6 referee) | 1,000 per cell | quoted |
| D6 | 1.4, 3.11 | docs/45, 42, 46 to 49, 56, 57, 77, 86, 87 | none | none | none | classification, mixed per row |
| D7 | 3.2 covariance study | docs/45 | `CCS/08-covariance-study.R`, `09-covariance-study-tables.R` | `covariance-study/summary-alt250-null500-*.csv` | 2026-10-04 to 10-06, 63 analyses, 16 cells, 378,000 fits | recursive, fixed [C1] |
| D7 | 3.2 follow-up, exposure | docs/45 §6, 7 | same, `--arms` | same | 2026-10-05 to 10-06 | recursive, fixed [C2] |
| D7 | 3.2 anchored main pass | docs/45 rerun | same | `summary-alt250-null500-anchored.csv` | 2026-10-11, 320 rows | anchored, fixed [C3] |
| D7 | 3.2.9 pre-exposure check | docs/45 §8 | `CCS/10-dbc-preexposure-check.R` | `dbc-preexposure/` | 2026-10-06, anchored from 2026-10-09, 4 cells | 'C4', conflict C-05 [C4] |
| D7 | 3.4 to 3.6 stored | docs/46, 47 | `CCS/11-strawman-stress-test.R`, `12-strawman-stress-decision.R` | `SS/` | T1, 2026-10-07, T2 jobs 15, 21, 22, T3 job 37 | recursive fixed, anchored randomized [T1, T2, T3] |
| D7 | 3.6.3 fixed-allocation run | report 15 | same, `--carryover anchored --allocation fixed --analysis-half-life 0.5` | `SS/summary-full-anchored-fixed-ha0.5.csv` | date not recorded | anchored, fixed [T4] |
| D7 | 3.7 rerun at 0.2 week | docs/96 §8 | same, default `--analysis-half-life 0.2`, decision script run locally 2026-12-12 | `SS02/` | zeus 83, 84, mercury 60, submitted 2026-12-11 | anchored, randomized, 0.2 week [T5] |
| D7 | 3.7.5 McNemar, ratios, kappa | docs/47, `d07-*.R` | scratch `d07-compare.R`, `d07-mcnemar.R`, `d07-raw.R`, `d07-annex.R` | scratch `d07-out/` | reproduced 2026-12-12 | T1, T2, T5 [T1, T2, T5] |
| D7 | 3.8 dropout | docs/51 F9, ch13 | decision power files | `SS/decision-power-*.csv`, `SS02/` | 500 trials, MCSE 0.020 to 0.022 | T1, T2, T5 [T1, T2, T5] |
| D7 | 3.10 F1A0B 0.500 against 0.352, maximin 0.076 | docs/57 §7, 8 | not stated by D7 | not stated | not stated | verified in the source, quoted [X57] |
| D7 | 3.10 F1A0B 0.269 against 0.193, null 0.060 | docs/64 §3 via a referee read | not stated by D7 | not stated | none | unverified (D7: not read by its authors) [X64] |
| D7 | 3.11 docs/65 ceilings 0.306, 0.496, 0.451, 0.815 | docs/65 §1 | `carryover-sensitivity/31-prognostic-coupling-ceiling.R` (from D4 row 9, not named by D7) | `coupling-ceilings.rds` | not recorded | verified in the source, quoted [CF] |
| D7 | 3.9 configuration study, ceilings table and repair counts (3.9.2), Hybrid power (3.9.4) | docs/36 §6.5, §6.8 | `hendrickson-problems/03-adjustment-ceilings.R`, `10-strawman-58b32a9.R`, `12-common-grid-contrast.R` | `power-summary-reps500-car1-anchored.csv` | 2026-10, 500 per cell, 360 cells | anchored, published, conflict C-06 [QS1] |
| D8 | 3.2, 3.3 selection by half-life, shares | docs/57 T2, T3 | `57-stored-tables.R` | `SS/replicates-full.rds`, `replicates-full-extra2.rds` | no job id recorded in the sources, non-anchored, predates the anchored jobs | stored, recursive [T1] |
| D8 | 3.5 illustration | docs/57 T6 | `57-null-illustration.R`, `57-posthoc-rules.R` | `57-mc-pooled-null.csv`, `57-mc-summary.csv` | seed $20261007 + 1000\,\text{cell} + \text{chunk}$ | stored [T1] |
| D8 | 3.6 size, power, maximin, McNemar | docs/57 §8.2, 8.3 | `12-strawman-stress-decision.R --ext3` | `decision-*-f1-nosym-ext3-anchored.csv`, `replicates-full-extra3-anchored.rds` | simrun job 14, commit e077526, seed 57261009 | anchored, randomized, 58 cells, 40,000 trials [X57] |
| D8 | 3.7 docs/64 cells | docs/64 Results | `05-f1a0b-evaluation.R` | `f1a0b-evaluation/summary.rds`, `all.rds` | none recorded | paper 02 driver, policy grid, unverified (D7 did not read docs/64, D8 quotes it) [X64] |
| D8 | 3.9 rerun | docs/96 §8 | `11-strawman-stress-test.R`, `12-strawman-stress-decision.R` | `SS02/decision-*-ds-nosym-all14-anchored.csv` | zeus 83, 84, mercury 60 | 0.2-week rerun [T5] |
| D8 | 4.2 to 4.10 main-effect closed forms | docs/58 T2 to T9, §9.2, 9.3 | `58-plim-and-power.R`, `58-tgrid-correlation.R` | `58-cf-*.csv`, `58-tg-maxt-summary.csv` | none | closed form [RM] |
| D8 | 4.11 example trial, Monte Carlo check | docs/58 §10, 11 | `58-randomization-example.R`, `58-mc-check.R` | `58-ex-*.csv`, `58-mc-summary-*.csv` | seeds 5801 to 5805 and $58{,}000{,}000 + \ldots$ | closed form and Monte Carlo [RM] |
| D8 | 6.5 size from bias | this document | session script | none | reproduced 2026-12-12 | derived [CF] |
| D9 | 1.4 regimes, 1.5 label map | `docs/56`, `67`, `68`, `69`, `76`, `NOTATION.md`, `docs/96` §7 | none | none | none | classification, inferred, and inspected |
| D9 | 3.1 toy ladder | docs/67 T2 | `tutorial-g9/01-toy-ladder.R` | `toy-ladder-summary.csv` | none | toy laboratory, D9 label T1, predates label change [TOY] |
| D9 | 3.1 paths, $D_{bc}$ on path 3, ladder | docs/67 T1, T3, §10, docs/56 | none | none | none | derived, quoted [CF] |
| D9 | 3.2 time part | docs/68 §6.2 | code in D9 §3.2.5 | none | reproduced three of four rows | closed form [CF] |
| D9 | 3.2 grids 1 and 2, size and power | docs/68 T7 to T10 | `tutorial-design/01-co-vs-hybrid-heatmaps.R` | `tutorial-design/` | jobs 40 and 27 | stored grids, predate label change [G9A, G9B] |
| D9 | 3.3 band tables | docs/76 T3 to T7 | `03-band-width-tutorial.R` | `band-width/`, `mc-e9-reps5000.csv` | seeds 7601 to 7604 | closed form [CF] |
| D9 | 3.4 one trial, large trial | docs/56 T6, T7 | `56-example-trial.R` | `analysis/data/recommended-analysis/` | seeds 20261009, 20261010 | 'T5', predates label change [T1] |
| D9 | 3.4 size and power | docs/56 T8, T9 | `56-stress-summary.R` | `SS/summary-full*.csv`, `decision-power-ds-nosym-all14.csv` | run 2026-10-07 | stored, recursive, fixed [T1] |
| D9 | 3.4 F1A0B power | docs/57 §8.3, docs/64 | `05-f1a0b-evaluation.R` | as D6 | none | quoted, not reconciled [X57, X64] |
| D9 | 3.5 CSP 563 | docs/69 §3.1 to 6 | compendium scripts 01 to 04, scratch `d09-check.R` | `results.md`, `results-components.md` in the private CSP 563 compendium `~/prj/alz/14-murray-nejm/murraynejm/analysis/report/archive/04-sbp-caps-replication/`, not in this repository | none | observed data, quoted and reproduced [CSP] |
| D9 | 3.6 gxn1 | docs/84 §7.9, docs/94, docs/85 §11 | scratch `d09-gxn1-check.R`, grep | console | head `50a5c53` | inspected, reproduced closed form [GX] |
| D9 | 3.7 host | `RERUN-anchored.md` §4.2 | none | none | none | inspected |
| D11 | 3.1 to 3.6 paths, component means, band width, per-path slopes, power, bound, outcome covariance | gxn1 `f59de7f` plus the uncommitted average-matched option | `hybrid-design-primer/10-band-figures-refined.R` | `analysis/data/quick-sim/hybrid-design-primer/refined/` | reproduced 2026-12-15 | closed form, refined, proportional profile, average-matched [REF] |
| D11 | 3.8 time adjustment | docs/40 §9 | `CCS/07-time-adjustment.R` | `summary-reps500.csv`, `summary-reps1000-null.csv` | 500 and 1,000 replicates | quoted, published construct [PUBA] |

Table: Number-trace master table for D2 to D9 and D11 (inspected, collected from the
trace appendices of the drafts)

The table has 98 rows, counted by script. D2 has 9, D3 has 12, D4 has 16,
D5 has 13, D6 has 15, D7 has 13, D8 has 8 and D9 has 12. Several rows
cover more than one draft table. The 27 numbered tables of D4 fall into
16 rows. We did not recount individual cells.

The drafts D2 to D9 changed after the first version of this table. We
rebuilt the table from the text as it stood on 2026-12-12 at 09:10 PST.
We added the rows that the first version omitted. These are the D7
Sections 3.10 and 3.11 rows, the regime rows of D5 and D9 and the D2 and D3
rows that changed.

#### 3.1.1 Rows without a run identifier

We call a run identifier a job number, a date, a seed or a commit. A
replicate count is not an identifier. Under this rule 58 of the 98 rows
have none. A script classified the rows (reproduced, this document). Of the
58 rows, 29 report simulation outputs and 29 are closed forms,
derivations, classifications, pointers, observed data or inspections that
need none.

The 29 simulation rows without an identifier fall into the following groups.
D2 has the power by generator version and the mean-estimate rows. D3 has the
Monte Carlo under the gradual rules, power under adjustments, free-baseline
and invariance checks, prognostic cells and both dropout rows. D4 has rows 2,
19 and 24. D5 has the Monte Carlo checks. D6 has nine rows, namely the guard
check, time form, covariance-study null and power tables, shared-slope power,
null rates, F1A against F1, `docs/64` columns, Table 4a and Study B. D7 has
the fixed-allocation run T4, the dropout table and the two F1A0B rows. D8 has
the selection tables of `docs/57` and the `docs/64` cells. D9 has the toy
ladder and the F1A0B power rows. The first count of this document gave seven
and then eight. Those counts applied a narrower rule.

The drafts also leave the host of simrun jobs 14, 15, 27 and 40
unrecorded. The job numbers of the two hosts are separate (`CLAUDE.md`). A
bare job number is therefore ambiguous. `docs/74` Section 3 names a mercury
job 40 for a run of paper 15, block C, so the number may name two jobs.

#### 3.1.2 Conflicts between drafts

Eight items remain after the referee and cross-document checks. We list both statements and flag
each. We did not choose. Item G-01 below the table is a gap and not a
conflict.

| Id | Source | Draft A | Draft B | What would settle it |
|---|---|---|---|---|
| C-01 | Allocation of the anchored stress test, job 15 | D3 (after the cross-document pass) states 'not stated' in its caption, open item 9, trace row and Section 3.9.2, and labels the allocation unverified. This conflict is resolved inside D3 and remains between D3 and D6 and D7 | D7 Section 1.1 and D6 Section 1.4: randomized, stated as fact | read the job record. The driver default is `ALLOCATION='random'` (`11-strawman-stress-test.R` lines 58 and 61 to 66, inspected by the referee) |
| C-02 | Run behind the anchored F1 reference values | D6 trace: `docs/57` §8.3 is simrun job 14, regime 'R4' | the D6 referee: the F1 values 0.448 against 0.504 and the shortfalls 0.216, 0.221, 0.221 come from `docs/47` jobs 15, 21, 22. D7 open item 10 records that `docs/47` credits job 15 and `docs/57` credits job 14. the first D8 row said 'job 15 and later'. D8 now reads 'simrun job 14, commit e077526', which agrees with D6 | the job log of zeus jobs 14, 15, 21, 22, 37. Checked 2026-12-12 for jobs 14 and 15 only: both are benchmark runs of another project (see C-07), so these job numbers are not recoverable from the host. Zeus job 21 is `06-g-vs-f-comparison.R` (commit `a62ebcb`), job 22 failed at start, and job 37 is `36-run-referee-variants.R --block S` (commit `086f826`). None matches the stress-test runs that `docs/47` describes (inferred from the job headers, not from the full logs) |
| C-03 | Meaning of the regime labels | The draft-local ids collide in three ways. (a) The same id names different runs: D5 R4 is the feasibility bound and D6 R4 and D8 R4 are the anchored extension, and R6 is three different things (D5 stored closed form, D6 gxn1, D8 `docs/64`). (b) One id covers two runs: D6 R4 covers the `docs/47` rerun (jobs 15, 21, 22, master T2) and the `docs/57` §8 extension (job 14, master X57). (c) Different ids name one run: D9 T5 is D7 T1, and D9 T7 is X57 | D7 T5 is the 0.2-week rerun, and D9 T5 is the stored stress test. D7 C1 and C2 are regime ids and also analysis labels. The master regimes G9A, G9B and A5F reuse analysis names | adopt the master identifiers and the map of Section 3.4.1 |
| C-04 | Comparator for published power at 0.1 week (run A is 0.126) | D2: 0.078, 500 replicates (`docs/53` §8.3, `docs/55` line 772), 0.048 below run A. The combined standard error is about 0.019 and the gap about 2.5 standard errors. With the largest MCSE 0.0224 for both runs the gap is 1.5 standard errors. D3: 0.076, a 250-replicate run with other seeds, 'about 2.2 combined standard errors apart' (source `docs/51` Feature 5, line 468). D3 open item 8 now lists all three comparators with the right sources (corrected in the cross-document pass) | D4: 0.080, an independent reconstruction (`docs/37` Appendix A, lines 1631 to 1636), 0.046 below run A and 'about 2.4 combined Monte Carlo standard errors' | recompute from the replicate files of the three sources. They are three different comparator runs and not one run reported twice. See OI-15 |
| C-05 | Regime of the pre-exposure guard check | D6 Section 3.2: 'R1', recursive, 250 replicates | D7 C4: 2026-10-06 and anchored from 2026-10-09, 4 cells, 250 replicates | the script has no date and no carryover flag. The stored files in `dbc-preexposure/` carry the modification time 2026-11-30, which may be a checkout date (unverified) |
| C-06 | Script behind `power-summary-reps500-car1-anchored.csv` | D3 names `04-power-simulation.R`, which the D3 referee confirmed. `12-common-grid-contrast.R` defaults to 100 replicates | D7 Section 6 names `03-adjustment-ceilings.R`, `10-strawman-58b32a9.R` and `12-common-grid-contrast.R` | the file is written by `analysis/scripts/quick-sim/hendrickson-problems/05-summarize-power.R` line 51 (inspected by the cross-document audit), fed by the output of `04-power-simulation.R`. Both drafts should name `05-summarize-power.R` |
| C-07 | Regime of job 14 | D3 Section 3.9.2 reports both accounts: `docs/47` says job 14 used the recursive carryover and job 15 the anchored form, and `docs/57` Section 8.1 says job 14 ran the anchored extension | D1, D6, D7, D8 and D10: job 14 is the `docs/57` §8 extension, anchored and randomized (commit `e077526`). D8 records the stored recursive run of 2026-10-07 without a job id | the job log and `docs/57` §8.1. D3 states both accounts and does not choose. Checked 2026-12-12 with `simrun log`: zeus jobs 14 and 15 are benchmark runs of the `simrun-demo` project dated 2026-10-11, and mercury has no job 14. The job numbers in `docs/47` and `docs/57` therefore cannot be resolved from either host and stay unverified |
| C-08 | Regime of D4 Table 24 (graded patch, 500 replicates) | D4 regime table (Monte Carlo checks, Tables 19, 24, 25, 26): 'anchored' | D4 trace table: 'published pipeline, recursive carryover'. D10 follows the trace table | the script `14-graded-patch-58b32a9.R` uses the code at `58b32a9`. Correct the D4 regime table |

Table: Conflicts between drafts in run identifiers, scripts and regimes

The old items C-04 (the dropout regime) and C-07 (the parameter set of jobs
40 and 27) are withdrawn. The first was not a conflict. D3's power table for
the dropout cells (F1 0.352 and 0.319) already cites the anchored file, and
its trace row for 'Dropout cells' refers to the Feature 9 size observation.
Section 3.1 now has one row for each. D7 prints the MAR value of T2 as
0.318 in its table and 0.319 in its text, which is a small inconsistency
inside D7.

**G-01. Parameter set of jobs 40 and 27.** D5 and D9 label the parameter
set of the tutorial grids 'not audited' and 'not stated'. The sources
`docs/71` and `docs/74` list paper 01 driver 19 and the paper 02 drivers as
users of the replaced set simcore2026. The grids are therefore probably
pre-remediation. This is an inference and not a conflict between drafts.
The check is the metadata of the stored job outputs. `docs/74` line 47 names
a mercury 'job 40' as a benchmark of driver 19, so job 40 of D5 and D9 may
be a different job.

### 3.2 Analysis label map

The map joins four families of labels. They are the stress-test labels of
`docs/46` to `docs/57`, the paper 02 codes G1 to G10 and E1 to E9, the
display ladder of `NOTATION.md` and the main-effect track of `docs/58`.
It resolves the six statements of the recommended analysis that
`docs/96` Section 6.3 found. Settled decision 1 governs it. The
recommended analysis is F1 at a fixed 0.2-week half-life. F1A0B is
provisional. Papers that use G9, G10 or A4b keep their labels and receive
this map.

We wrote model formulas in code spans. Names of the form `A1` are display
labels that only papers 02 and 15 and `NOTATION.md` may print outside code
spans, by rule of the notation lint.

| Label | Specification | Where it is used | Status |
|---|---|---|---|
| S | `Sx ~ bmc + t + Dbc + bmc:Dbc`, random intercept, `corCAR1`, CR2, baseline row | stress test, `docs/46` | reference arm, sensitivity analysis |
| ES, EA | S and A with the baseline slope freed, `+ bmc:bl0` | `docs/46`, `docs/48` | survivors in the stored run only (D6, referee) |
| F1 | S plus `De + bmc:De`, `De` the expectancy | `docs/49`, `docs/56` | recommended at fixed 0.2 week (decision 1) |
| F2 | S plus `bmc:t` | `docs/46` | remedy for a natural-course biomarker, not recommended |
| C1, C2 | S with `varIdent` residual variances by phase, CR2 and model-based | `docs/46`, `docs/48` | stress-test labels |
| stress-test G1, G2 | F1 with residual variance by phase, CR2 and model-based | `docs/46` Amendment 2, `docs/47` | stress-test labels, tie F1 in standard cells |
| A, DA | unstructured covariance, Kenward-Roger, without and with AIC half-life | `docs/45`, `docs/46` | not nominal in the stored run |
| DS | S with half-life by AIC over {0, 0.25, 0.5, 1, 2} | `docs/46` | liberal if tested as fixed |
| R | published reference, compound symmetry, binary $D_{it}$, model-based | `docs/46`, `docs/56` | comparison arm |
| F1A | F1 with half-life by AIC, interaction in the model | `docs/57` | liberal, rejected |
| F1A0 | F1 with half-life by AIC on the null model | `docs/57` | equals the display rung A5 of `NOTATION.md` |
| F1A0B | F1A0 with parametric-bootstrap calibration | `docs/57` §8, `docs/64` | provisional (decision 1) |
| F1AB, MA, MaxT | AIC with bootstrap, max-t over the grid, max-t permutation | `docs/57`, `docs/58` | alternatives |
| F1h02, F1h05 | F1 at fixed 0.2 and 0.5 week | `docs/57` §8.2, `docs/47` | 0.2 is policy, 0.5 is the stored base setting |
| E1 | binary on-drug indicator | paper 02, `NOTATION.md` | display `A1` after G1 |
| E2 | $D_{bc}$ at an assumed decay and half-life | `NOTATION.md` | display `A3` after G8 with CR2 |
| E3 | binary plus lagged just-off-drug term | `NOTATION.md` | Jones-Kenward device |
| E4 to E6 | retired lag and time-since-discontinuation codings | `docs/43`, paper 02 | retired |
| E7, E7cr2, E7null_cr2 | E2 with AIC half-life, with CR2, on the null model | paper 02 stored codes | G4, G9, G10 |
| E8 | none | `NOTATION.md` | unassigned |
| E9, E9b | paired on-minus-off contrast, and with baseline as one more off-drug visit | `docs/37`, paper 01 | paper 01 says 'post-baseline contrast' and 'baseline-row contrast' |
| E0 (stored) | random intercept, binary, `lme4`, expectancy term, no baseline row | paper 02 | not A0 until refit `E0p` |
| G1, G6, G8 | E1, E1cr2, E2cr2 | paper 02 | `A1`, `A2`, `A3` |
| G3, G4, G9 | E2, E7, E7cr2 | paper 02 | off the ladder |
| G10 | E7null_cr2, half-life by AIC on the null model, CR2 | papers 01, 02, 10, 15 | `A4` |
| A0 to A6 | ladder by rung, A5 is F1A0, A6 is A5 with a baseline row | paper 02 from 2026-11-11, papers 01 and 15 from 2026-11-18 | display labels |
| A0b to A4b | the same rungs with the baseline row | papers 01 and 02 from 2026-12-09 | A4b is the label of the baseline-row analysis |
| M-S, M-F1, M-VF, M-RV, M-F1A | main-effect track | `docs/58`, paper 04 | prefix ends the F1 collision |
| CV-V1 to CV-V7, CV-F1 to CV-F7 | covariance-study analyses | `docs/43` §3.7, 3.8, `docs/45` | prefix proposed 2026-10-11, not applied in `ch20` |
| PUB-O1 to PUB-O5 | published analyses | `docs/43` §3.1 | prefix proposed |
| `cs-Satt`, `us-KR`, `BL+us-KR`, `RI+CAR1-CR2` | working covariance and inference of the covariance study | `docs/45` | original labels |
| `02-G1` to `02-G9`, `06-C1` to `06-C4`, `08-T1`, `10-M0` | paper-local codes | `docs/43` | prefix scheme, not rows of the registry CSV |

Table: Analysis label map (inspected, from `NOTATION.md`, D6 Section 1.5,
D9 Section 5.4 and `docs/legacy/series/appA`)

Seven collisions need a warning.

1. The paper 02 labels G1 and G2 differ from the stress-test labels G1 and
   G2. We write 'stress-test G1' for the second pair.
2. The compendium has two G numberings. Paper 02 G1 and G2 stand at CM
   line 6657 and stress-test G1 and G2 at CM line 7999. CM maps G9 to
   E7cr2, and `NOTATION.md` gives G10 to E7null_cr2. The two statements are
   consistent. A reader who sees 'G9' must check which table is meant.
3. F1 fits at 0.5 week in the stress-test tables of CM (lines 7988 to
   8110) and at 0.2 week in the policy (lines 6612 to 6619 and 8210). Every
   F1 table of D6, D7 and D8 states which. The stored runs T1 to T4 use
   0.5 week. Run T5 uses 0.2 week.
4. The label A5 meant A4 with the baseline row in `docs/77`, `docs/86`,
   `docs/87` and the `a5` preset of gxn1. It now means A4 plus the
   expectancy terms. Paper 15 uses A6 for the baseline-row analysis. We use
   A4b.
5. The analysis-ID registry in `docs/legacy/series/appA` and `analyses.csv`
   defines C1, C2, ES, EA, F2, R and the two G rows differently from
   `docs/46`. We adopted `docs/46`. Section 3.7 lists the conflicts.
6. `docs/legacy/series/appA` describes M-VF as the 'vertically flipped test'.
   `docs/58` defines it otherwise (D8 open item 12).
7. The toy rung B of `docs/67` has no expectancy term. It is not E0.

### 3.3 Parameter-set table

Four response-parameter sets appear in the sources. `docs/70` Section 2
defines them. The set decides whether an absolute power or size can be
carried to the refined process. The ceilings do not depend on it, because
they use only the correlation matrix (`docs/70` Section 4).

| Set | TV curve, max and rate | SD of TV, PB, BR | Biomarker mean and SD, baseline mean and SD | SD of change from baseline | Results that used it |
|---|---|---|---|---|---|
| Published, Hendrickson `58b32a9`, `data/extracted_rp.rda`, `extracted_bp.rda` | 6.506, 0.35 | 10, $10\eta_t$, 8 | 124.3 and 15.4, 83.1 and 18.5 | 16.1 to 19.1 (simulated) | the closed form and studies 2 and 3 of paper 01, papers 07, 11, 13 and 14, `04-power-simulation.R`, `11-strawman-stress-test.R`, `figure4/`. All D7 runs C1 to C4, T1 to T5 and H1 (inspected, `docs/70` §4) |
| simcore2026, `simulation-core.R` `default_*()` | 10.986, 0.42 | 6, $2\eta_t$, 8 | 0 and 1, 70 and 10 | about 11.5 by hand | paper 01 driver 19 (G10 planning, Figure 4B), `26-co-dbc-fix-paired.R`, paper 02 drivers `01`, `06`, `27`, `32`, `36`, `38`, `41`, `cr2-olbdc-check`, paper 10 (`paper10-common.R`). Probably the tutorial grids of jobs 40 and 27 (inferred) |
| Raw fixture, unit-test fixture of 2026-03-25 | 10.986, 0.42 | 5, $2\eta_t$, 5 | 0 and 1, 70 and 10 | about 8.5 by hand | papers 03, 06, 08, 09 |
| CSP 563 observed | not identifiable | not identifiable | 14.2 and 16.0, listed in `docs/70` under 'Biomarker, baseline' | 17 to 24, increasing | sensitivity arm for papers 01 and 02 only, working protocol `csp563-calibrated/00-plan.md` |
| Own sets | paper 04 main-effect parameters, paper 05 unit-scale set | as stated | as stated | not stated | out of scope of the remediation |

Table: Response-parameter sets and the results that used them (inspected,
`docs/70` §2, 4, `docs/74` §1, 3)

With the published values passed in, the `simulation-core.R` generator
reproduces the closed form. E9 power is 0.280 with MCSE 0.014, against
0.285. The standard deviations of change are 19.1 and 16.1, against 19.2
and 16.0 (verified, `docs/70` §2). The generators differ only in their
parameters.

#### 3.3.1 Provenance and status of the remediation

`docs/70` (2026-11-02) recommends Option A, the published set, as the
target. Option B would calibrate to CSP 563 but cannot identify the TV and
PB split, the expectancy weight or the half-life. `docs/74` (2026-11-03)
extends the plan to papers 01, 02, 03, 06, 08, 09 and 10 on four hosts. It
records that wave 1 was submitted on 2026-11-03 at 18:30 PST at commit
`9d7821e`. The jobs were zeus 60 to 65, athena 4 to 11, mercury 50 to 52 and
joe 2 and 3.

We read no result of these reruns for D10. `docs/95` of 2026-12-10 states
that papers 03, 06 and 10 hold published-set reruns that their manuscripts
do not read. `docs/96` Section 3.2 records the paper 10 published-set
rerun as kappa 1.042 and CR2 size 0.044. The status of the other jobs is
unknown. The statement that the stored stress-test and covariance runs
did not need rerunning rests on the `docs/70` Section 4 listing, which we
did not audit (D7 open item 14).

A second defect sits beside the parameter error. The drivers of paper 02
set `c.cfct` to 0.1 where the refined process specifies 0.2. Every
cross-factor correlation beyond the same visit was half the documented
value (`docs/61`, derived, ratio exactly 0.5 at every lag above zero). The
fix changes the constant at three sites. Whether the defect changed any
reported power or ranking of paper 02 has not been assessed. `docs/95`
adds that the drivers of papers 05, 06, 08, 09, 13 and 14 still set
`c.cfct` to 0.1.

### 3.4 Evidence-regime register

One row per run. The drafts use different identifiers for the same run, and
the same identifier for different runs (conflict C-03). We assign master
identifiers and list the draft labels that map to each. Columns state
carryover form, allocation, parameter set, analysis half-life policy and
whether the result is subject to the parameter remediation.

| Master id | Run | Carryover | Allocation | Parameter set | Half-life policy | Draft labels | Remediation status |
|---|---|---|---|---|---|---|---|
| CF | closed form or derived | as stated | as stated | published unless stated | not applicable | D5 R1, R4, R5, D8 RM | no run, unaffected |
| SYN | synthetic checks, 300 replicates and 20 data sets | none | none | synthetic | not applicable | D3, D4 Table 2 | not a study process |
| PUB | published pipeline `58b32a9`, 500 replicates | recursive | fixed | published | binary indicator | D2, D4 Table 24 | not applicable |
| PUBA | `docs/40` hybrid-design-primer, published construct, no replicate count | anchored | fixed paths | published | not applicable | D5 R2, D11 H2 | not applicable |
| REF | refined process in gxn1, closed form: separable AR(1) at rho 0.7, $c_1 = 0.2$, proportional profile on the design-wide average-matched scale (added 2026-12-15) | anchored | fixed, 18, 18, 17, 17 | published | not applicable | D11 H1 | no run, unaffected |
| QS1 | `04-power-simulation.R`, 500 replicates, 360 cells | anchored | published | published | binary indicator | D3, D7 H1 | published set, unaffected (inspected) |
| MC37 | Monte Carlo checks of closed form, 5,000 trials, and `06-single-path-lme.R` | anchored | fixed | published | not applicable | D4 Tables 19, 25, 26, D5 | unaffected |
| GRD | gradual-onset closed form and Monte Carlo, 1,000 replicates | anchored | fixed | published | not applicable | D3, D4 Tables 20, 21 | provisional, decision 4 |
| BLD | builder runs of `docs/81` §6H, 5,000 trials | anchored | fixed | published | not applicable | D4 Table 22 | unaffected |
| C1 | covariance study, main pass, 2026-10-04 to 10-06, 16 cells | recursive | fixed | published | binary indicator | D6 R1, D7 C1 | predates the remediation, published set |
| C2 | covariance study, follow-up and exposure passes | recursive | fixed | published | 0.5, 1, 2 week | D6 R1, D7 C2 | same |
| C3 | covariance study, anchored main pass, 2026-10-11 | anchored | fixed | published | binary indicator | D6 R2, D7 C3 | same |
| C4 | pre-exposure coding check, 250 replicates, 4 cells | recursive 2026-10-06, anchored from 2026-10-09 (conflict C-05) | fixed | published | equal to truth | D6 R1, D7 C4 | same |
| T1 | stress test, stored, 2026-10-07, 41 cells | recursive | fixed | published | 0.5 week | D6 R3, D7 T1, D8 R3, D9 T5 | predates, decision 5 open |
| T2 | stress test, anchored rerun, jobs 15, 21, 22, 2026-10-11 and 10-15 | anchored | randomized (conflict C-01) | published | 0.5 week | D3, D6 R4, D7 T2 | predates, decision 5 open |
| T3 | stress test, fresh trials, job 37, 1,500 per cell, 8 analyses | anchored | randomized | published | 0.5 week | D7 T3 | predates |
| T4 | stress test, fixed allocation, undated | anchored | fixed | published | 0.5 week | D7 T4 | undated |
| T5 | stress test, 0.2-week rerun, zeus 83, 84, mercury 60 | anchored | randomized | published | 0.2 week, grid {0, 0.25, 0.5, 1, 2} | D7 T5, D8 R7 | after the remediation date, same trials as T2 |
| X57 | `docs/57` §8 extension, job 14, commit e077526, 58 cells, 40,000 trials | anchored | randomized | published | 0.5 and 0.2 week | D6 R4, D8 R4, D9 T7 | predates |
| X64 | `docs/64` evaluation, paper 02 driver, 500 replicates, no run identifier. Unverified: D7 did not read `docs/64` and D8 quotes it | anchored | fixed, 'RH' | simcore2026 (inferred) | 0.2 week, policy grid | D6, D8 R6 | affected if simcore2026, status not checked |
| G9A | tutorial grid 1, paper 01, job 40 (host not stated, gap G-01), 2,000 null and 1,000 alternative | not audited | fixed paths | probably simcore2026 (inferred) | assumed grid | D5 R3, D9 T3 | probably affected |
| G9B | tutorial grid 2, paper 02, job 27 (host not stated, gap G-01), 500 replicates | not audited | fixed paths | probably simcore2026 (inferred) | AIC | D5 R3, D9 T3, D9 T2 | probably affected |
| A5F | baseline-row family, 2026-12-04, 47,000 trials, `docs/77`, `86`, `87` | not stated | not stated | paper 02 driver | AIC in A4 | D6 R5 | status not checked |
| GX | gxn1 runs, head `50a5c53` | graded construct | Hybrid constants | own | 0.5 week | D6 R6, D9 | not applicable |
| RM | main-effect closed form, `docs/58` | anchored | randomized | refined, weeks, rho 0.7 | 0.2 week | D8 RM | not applicable |
| TOY | toy laboratory, 40 participants in four paths of 10 | anchored, half-life 1 week | 10 per path | toy | grid 0.25 to 2 | D9 T1 | not applicable |
| CSP | CSP 563 observed data | none, no one stopped drug | parallel arms | observed | not applicable | D9 T6 | not a simulation |

Table: Master evidence-regime register (inspected, joined from the drafts)

#### 3.4.1 Map from the local ids of each draft to the master ids

Each draft numbers its regimes locally. The local ranges are D5 R1 to R6,
D6 R1 to R6, D7 C1 to C4, T1 to T5 and H1, D8 R3, R4, R6, R7 and RM, and D9
T1 to T7. D1 uses the master ids. D2, D3 and D4 have no local ids. D4
groups its tables by result type instead. The table maps each local id to
the master id of the register above.

| Draft | Local id | Meaning in the draft | Master id |
|---|---|---|---|
| D5 | R1 | closed form, decayed mean moderation, rho 0.8 | CF |
| D5 | R2 | published construct `58b32a9`, `docs/40` rerun anchored | PUBA |
| D5 | R3 | stored grids of jobs 40 and 27 | G9A, G9B |
| D5 | R4 | feasibility bounds | CF |
| D5 | R5 | refined process, closed form only | CF |
| D5 | R6 | stored closed form at rho 0.7 and the CSP 563 covariance | CF |
| D6 | R1 | stored covariance study, recursive | C1, C2 |
| D6 | R2 | anchored covariance rerun | C3 |
| D6 | R3 | stored stress test, recursive | T1 |
| D6 | R4 | refined-process rerun, two runs | T2 and X57 |
| D6 | R5 | paper 02 ladder | A5F |
| D6 | R6 | gxn1 runs | GX |
| D7 | C1 to C4 | covariance-study runs | C1 to C4 |
| D7 | T1 to T5 | stress-test runs | T1 to T5 |
| D7 | H1 | configuration study, power | QS1 |
| D8 | R3 | stored stress test | T1 |
| D8 | R4 | `docs/57` §8 extension, job 14 | X57 |
| D8 | R6 | `docs/64`, paper 02 driver | X64 |
| D8 | R7 | rerun at 0.2 week | T5 |
| D8 | RM | main-effect closed form | RM |
| D9 | T1 | toy laboratory | TOY |
| D9 | T2 | paper 02 as rendered 2026-10-29 | no master id, a rendering and not a run |
| D9 | T3 | grids of jobs 40 and 27 | G9A, G9B |
| D9 | T4 | closed form | CF |
| D9 | T5 | stored stress test | T1 |
| D9 | T6 | CSP 563 observed data | CSP |
| D9 | T7 | `docs/57` §8 | X57 |
| D11 | H1 | refined process, proportional profile, average-matched, closed form | REF |
| D11 | H2 | published construct, `docs/40` §9 quoted | PUBA |

Table: Map from draft-local regime ids to master ids (inspected)

Two further collisions need a rule in this document. The ids C1 and C2 name
both covariance-study regimes and analyses (Section 3.2). We write 'regime
C1' for the run and 'analysis C1' for the model. The master ids G9A, G9B
and A5F reuse the analysis names G9 and A5. They name the stored grids of
analysis G9 and the baseline-row family that the label A5 once meant, and
they do not name analyses.

Three points qualify the register.

1. T5 runs the selection arms on the grid {0, 0.25, 0.5, 1, 2}, and the
   policy grid is {0, 0.2, 0.5, 1, 2}. T5 is therefore a rerun at the
   policy half-life of F1 and not a run at the policy grid (`docs/96`
   Section 8, quoted). This register keeps T1 to T4 as labeled stored runs.
   It does not say which of them survive, which is decision 5.
2. The CM stress-test tables are one row. They are T1: recursive
   carryover, fixed allocation, 0.5-week analysis half-life and the
   published set. The CM driver set at lines 719 to 720 has no
   scientific basis (`docs/70`) and belongs to the simcore2026 row.
3. The rows C1, C2, T1 and T2 carry the remediation status 'published set'
   because `docs/70` Section 4 lists the drivers under 'Published' with the
   action 'None'. We did not audit that listing.

### 3.5 Reconciliation ledger

The differences-from-published ledger of `docs/96` Section 6.2 is Section 9
of D2. It has eight components in rows and three processes in columns, which
are the code at `58b32a9`, the 2024 head `06dac83` and the refined process.
It replaces the seven partial lists of earlier documents. D10 does not copy
it. The coupling-ceiling ledger of `docs/96` Section 6.1 is Section 3.3.2 of
D4, with the correction that the 0.518 against 0.480 gap is a half-life
effect (Section 3.8, entry E-04).

### 3.6 Open items

The table merges the 'Open items' sections of D2 to D9, joins duplicates and
adds items that arise from the referee reports and from the registers of
this document. The column 'Docs' names the drafts that raised the item. The
column 'Decision' marks items that wait for a choice by the project lead.
Rows marked 4, 5, 7 or 10 are the four open decisions of `docs/96` Section
7. Rows marked 'settled' record a decision already taken, whose content is
still unreconciled. The last column says what would resolve the item.

We state both sides of each decision and do not choose.

| Id | Item | Docs | Decision | What would resolve it |
|---|---|---|---|---|
| OI-01 | Gradual-onset rule. `docs/91` records Option A as the decision of 2026-12-09 and recommends Option B. The correlation rule and the 0.1-week half-life differ among `docs/81`, `91` and `92`. Rule 1 holds the coupling constant on drug and decays it off drug. Rule 2 ramps the coupling | D3, D4, D2, D9 | 4 | the project lead chooses. Then rerun `table1-gradual.csv` and `table4-gradual.csv` and the Monte Carlo arms of `docs/91` §7.3 with committed code |
| OI-02 | Closed form that D4 reports. `docs/96` poses it as 0.427 for the Hybrid under the new gradual-onset rule against 0.721 in CM. The stored decaying rule gives 0.721, 0.712, 0.631, 0.473, 0.278 at half-lives 0, 0.2, 0.5, 1, 2 weeks. The correlation encoding of `docs/92` gives 0.427, 0.418, 0.338, 0.217, 0.110. D3 and D4 note that the second set uses design-wide-maximum normalization. We state both and choose neither | D4, D3, D9, D2 | 10 | the project lead chooses, and then one encoding is stated at every closed-form power number |
| OI-03 | Which stress-test numbers survive. `docs/96` lists three options: report stored runs, report anchored or remediated runs, or rerun what is missing. Decision 6 (decided) says the stored 0.5-week runs are not carried into D7 or D8 as results and asks for a rerun at the policy grid. Whether decision 5 then reduces to decision 6 is not stated in `docs/96`. D7 and D8 report T1 to T5 and R3 with labels | D3, D4, D6, D7, D8, D9 | 5 | decision by the project lead. If it is a rerun, then 0b at the grid {0, 0.2, 0.5, 1, 2} with all arms including F1A0B |
| OI-04 | G10 null rate. Paper 01 reports 0.108 and 0.110. Paper 15 reports 0.038 to 0.062 (`docs/75`). `docs/95` does not resolve it. D3 (item 3) and D5 (item 7) raise it. D7 has no text on it | D3, D5 | 7 | decision by the project lead. Possible evidence is a comparison of the drivers, parameter sets and replicate counts of the two papers |
| OI-05 | F1A0B power. `docs/57` gives 0.500 against 0.352 at true half-life 2 weeks, $c_{bm}$ 0.45. `docs/64` gives 0.269 against 0.193 at 2 weeks, $c_{bm}$ 0.25, no gain in five other cells. The cells, N, metric, fixed half-life and allocation differ | D3, D6, D7, D8, D9 | settled 2 | rerun the F1A0B arms at one cell in one driver. Compute paired counts from `all.rds` with `ws_size()` |
| OI-06 | Half-life policy against stored runs. Policy is 0.2 week. Stored F1 runs use 0.5. T5 uses the grid with 0.25 | D6, D7, D8, D9 | settled 6 | rerun at the policy grid. Report the F1 cost over {0, 0.2, 0.5, 1, 2} |
| OI-07 | Allocation. `docs/57` and `docs/58` use randomized path allocation. `CLAUDE.md` says randomization is not part of the refined process (2026-10-21). `docs/64` follows `CLAUDE.md`. The effect on power and size is unquantified | D3, D6, D8 | | run T4 type contrasts with `--allocation fixed` and `random` at one half-life and report the paired difference |
| OI-08 | Cost of F1 against S. The stored run gives 29% at the AR(1) reference cell. The rerun gives 11%. The mean over 20 cells is 16.9% stored and 12.3% rerun. Fresh trials give 13% at that cell | D6, D7 | | already bracketed. Use the mean for sample-size planning. The 0.2-week rerun shares trials with T2, so it cannot test the Monte Carlo explanation |
| OI-09 | Regime of T2, T3 and the tutorial grids. Carryover form, allocation and parameter set are not stated for jobs 40 and 27 | D5, D7, D9 | | read the job metadata. See gap G-01 |
| OI-10 | Ranking of designs across regimes. The alternating design ranks first in R1 and R6 at rho 0.7 under the decayed rule. CO exceeds Hybrid at one week in R6 (0.203 against 0.175). In R3 the Hybrid leads by 0.031 (MCSE 0.022). The R6 Hybrid power at half-life 0 is 0.272 against 0.663 simulated. The moderation rule that describes prazosin is not settled | D5 | tied to 4 | decision 4, then one closed-form table at rho 0.7 under the chosen rule |
| OI-11 | `docs/68` Table 9 gives 0.854 and Table 10 gives 0.900 for one cell. The difference is 2.7 standard errors | D5 | | rerun the cell with more replicates on one host |
| OI-12 | No F1 closed-form power exists for the designs. All closed forms use E9 | D5 | | derive an F1 closed form or simulate it |
| OI-13 | Cross-factor index at the 2024 head. SETTLED in D2 (Section 10, item 1). `docs/53` Section 4.4 is correct and `series/ch03` is not. `f70f86d` does not touch `generateData.R`. The fix remains in `06dac83`. The D2 referee read the commits with `git show --stat` and `git diff` (inspected). That the index fix changes no matrix entry is inferred from the code and was not run | D2 | | correct `series/ch03` before it is archived (E-40) |
| OI-14 | The 40 of 162 count. SETTLED in D2 (Section 10, item 2). `docs/36` Section 4.1 states that the counts treat the two sample sizes separately. The 20 unique failures of Section 4.2 give 40 over two sample sizes. CM group 12 corrected the count on 2026-12-11 | D2 | | none |
| OI-15 | Published power at 0.1 week. Run A is 0.126. Three comparators appear. D2 gives 0.078 (500 replicates, `docs/53` §8.3 and `docs/55`), 0.048 apart, about 2.5 standard errors with cell-specific MCSEs or 1.5 with the largest MCSE 0.0224. D3 gives 0.076 (250 replicates, `docs/51` Feature 5), 2.2 standard errors. D4 gives 0.080 (`docs/37` Appendix A reconstruction), 0.046 apart, 2.4 standard errors. The drafts attribute the pair differently, and D3 cites `docs/37` for a number that is in `docs/51` (conflict C-04). None of the three is confirmed here. CR-56 records a reconciliation in `docs/55` §7.3 | D2, D3, D4 | | recompute from the replicate files of `docs/51`, `docs/55` and `docs/37` Appendix A, and state which are one run |
| OI-16 | Monte Carlo files of rerun 0a (`matrix-cells-gxn1-rerun-2026-12-11/`) are not compared with the stored files. The closed forms match exactly | D2 | settled 3 | compare the Monte Carlo files |
| OI-17 | Compounding carryover remains in `implementations/original-extended` (line 217) and in `implementations/nof1power` (`carryover_models.R` lines 99 to 112, the engine of paper 05). The package and `tidyverse` anchor. The roxygen text of the tidyverse `apply_carryover_to_component()` describes a recurrence while its code anchors | D3 | | code change or a banner on both collections |
| OI-18 | Package statements. `docs/44`, `ch10` and `docs/51` call parts of the package absent. The code has `c.bm.tv`, `c.bm.bl` and a mean-shift natural-course coupling. `docs/35` §10 says the separable structure is not in the package, and the referee confirmed that `R/generateData.R` lines 410 to 447 still build the `covar` form | D3, D4 | | update the roadmap table of D3 against the code at each release |
| OI-19 | Ceiling at AR(1) alone. `docs/32` gives 0.16 and `docs/34` Table 4.1 gives a worst cell of 0.151. 'AR(1) alone' names two constructs, and they give 0.452 and 0.438 in OL+BDC | D3, D4 | | the ceiling ledger in D4 §3.3.2 |
| OI-20 | Margin of the reference value. `docs/34` puts 0.45 within 0.002 to 0.006 of the `covar` ceiling. Under the separable construct the margin is 0.024 in OL+BDC and 0.030 in Hybrid at rho 0.7 | D4 | | none, report both |
| OI-21 | Closed form against the mixed model. `docs/37` gives agreement within 0.034 in nine of ten cells. `docs/81` §6G gives lower closed-form power in 29 of 30 cells by 0.06 on average. §6H gives +0.03 on average with another fitting routine | D4 | | one comparison with one fitting routine |
| OI-22 | Mean-shift power under the gradual rule. Closed-form differences of 0.065, 0.100, 0.108 against Monte Carlo differences of about 0.011, 0.05, 0.09 compare E9 with the recommended analysis | D4 | tied to 4 | compute the closed form for the recommended analysis |
| OI-23 | The 15.4% and 6.9% figure is not narrated in a live manuscript. It rests on NOTATION Part 2 and on non-comparable absolute-power baselines (`analysis/report/01-dgp-mean-moderation-vs-mvn/archive/referee/revisions/33-paper01-dgp-architecture-review.md`, Section 3.3) | D3 | | rerun at matched N under the refined process |
| OI-24 | Two-cycle design of `docs/81` is a proposal. The values of D4 Table 14 are stored output and the schedule was not read | D4 | | read the schedule |
| OI-25 | Recommended analysis for the baseline row. F1 is recommended (decision 1). Paper 02 recommends A4b (`docs/95`, `97`, `98`). `docs/87` recommends option D, which makes A4b the recommendation after four checks | D6, D9 | | one note that reconciles F1 and A4b |
| OI-26 | Survivors of the stored run. EA and DS fail the size screen in the rerun (EA pooled 0.0575, 0.076 at N = 35). ES against F1 depends on the reference set | D6, D7 | | decision 5 |
| OI-27 | Shared-slope gain is established by the freed-baseline arm and not derived. A separate baseline residual variance, `varIdent`, is not evaluated. The baseline-row gain of up to 17 points assumes the same biomarker effect at baseline | D6 | | derivation and one `varIdent` arm |
| OI-28 | Hybrid reference gain. `docs/86` and `docs/77` give +0.171 pooled. A4b power is 0.544 and 0.543 for one family. `docs/87` §6 gives +0.167 (SE 0.013) for Hybrid | D6 | | none, difference of 0.001 unexplained |
| OI-29 | `docs/86` and `docs/87` are exploratory. File names keep the label A5 | D6 | | rename or add a banner |
| OI-30 | T5 provenance. The zeus and mercury jobs are recorded in `docs/96` §8. The files are untracked, dated 2026-12-11 20:49 to 2026-12-12 04:20. The decision outputs come from a local run of 2026-12-12 06:58. The log is a scratchpad file | D7 | | commit the files and the run script |
| OI-31 | T4 date is not recorded. Report 15 names the run and gives the command | D7 | | read the job log |
| OI-32 | `series/ch13` gives S 0.499 without dropout. The summary file and decision files give 0.506. T3 gives 0.497 on 1,500 trials. The chapter calls S symptom-only and its MAR explanation is untested | D7 | | not needed after `ch13` is archived |
| OI-33 | `docs/45` calls `us-KR` (mean 0.058) and `BL+us-KR` (0.059) slightly liberal. `docs/46` fails them by 0.0006 and 0.0026. The $\kappa$ for `BL+us-CR2` is printed as 0.86, as for `BL+us-Satt`, and was not recomputed. `docs/43` catalog identifiers collide with local labels | D7 | | recompute $\kappa$ from the replicate files |
| OI-34 | Job attribution. `docs/47` credits the anchored rerun to job 15 and `docs/57` credits its figures to job 14 | D7, D6 | | see conflict C-02 |
| OI-35 | Paper 02 CO cells with the corrected pre-exposure coding. CO power was 0.484 against 0.744 under compound symmetry (`docs/45` §8). The rerun is not confirmed (SCR-01, GP-31, CR-49) | D7 | | rerun paper 02 CO cells |
| OI-36 | Prognostic-rate change at 0.2 week. A, C1 and C2 fall by 0.055 to 0.069 in the constant natural-course cell between T2 and T5. The cause is not investigated | D7 | | one paired diagnostic on the T2 and T5 replicates |
| OI-37 | Absolute power across drivers. F1 at $c_{bm}$ 0.45 rejects 0.710 to 0.738 in the stress-test driver and 0.950 in the paper 02 driver in cells with the same nominal inputs | D8 | | one cell run in both drivers with shared parameters |
| OI-38 | Prognostic-baseline null. `docs/57` gives 0.071 for F1A0B and 0.057 for F1. `docs/64` gives 0.028 and 0.042. A 200-trial check cannot exclude a difference of 0.03 | D8 | | more trials |
| OI-39 | The per-trial bootstrap at M = 999 is not run (GP-15, about 170 worker-hours). The warp-speed approximation is not checked against it | D8 | | the GP-15 run |
| OI-40 | Main effect. The closed-form size at N = 150 for M-F1 is 0.068 and no simulation checks it. CM keeps the older days-based DGP of paper 04. `docs/58` §12.3 proposes edits to the protocol that are not applied. Primary test model-based (power 0.63) or randomization-based (about 0.39) | D8 | | one simulation, the CM main-effect update (GP-28), a decision on the protocol |
| OI-41 | `series/appA` describes M-VF differently from `docs/58` | D8 | | fix the registry |
| OI-42 | CSP 563 Hybrid-to-crossover ratio. The sources give 0.37 to 0.41. The ratio over four Hybrid paths is 0.37 to 0.43 (D9 gives 0.372 to 0.431 and the D5 referee 0.368 to 0.428, from nugget values 0.10 and 0.097) | D5, D9 | | correct the three source files (E-02) |
| OI-43 | gxn1. The counts of `docs/84` differ from the repository (20 files, 4,625 lines, 83 exports, 41 tracked test files and 42 on disk). The `analyzed` field is stored and never read. The host defaults differ, 3 cores and 12 GB in `RERUN-anchored.md` against 8 cores and 24 GB in `CLAUDE.md`. The `a5` preset is A4 with the baseline row. The package refuses a non-PD matrix and has no repair | D9, D5 | | update `docs/84`, decide on `analyzed` (`docs/85` §11.5) |
| OI-44 | Silent PD repair. `appD` PKG-03 lists it as open. `CLAUDE.md` records the stop default of 2026-10-26 and the repair lock of 2026-10-28 | appD | | none, close PKG-03 |
| OI-45 | `c.cfct` mismatch (`docs/61`). The effect on paper 02 is not assessed. Drivers of papers 05, 06, 08, 09, 13 and 14 still set 0.1 (`docs/95`) | D10 | | rerun paper 02 after the fix. Fix the other drivers |
| OI-46 | Parameter-set remediation. The reruns of `docs/74` wave 1 and wave 2 are not read. Papers 03, 06 and 10 hold published-set reruns that the manuscripts do not read. `docs/96` §3.2 records the paper 10 rerun as kappa 1.042 and CR2 size 0.044. We place no weight on it here | D10 | | read each rerun and replace the typed numbers |
| OI-47 | The `ceilings` of D4, rows in the register of Section 3.4, are assumed unaffected by the remediation. The register does not yet record this | D4, D10 | | confirm in `docs/70` §4, which states it |
| OI-48 | Whitepaper statements named unchecked in `docs/96` §9. `ch22` appended-subsection error, `ch19` null-rate misreading, `ch28` reversed mechanism | D10 | | check before the chapters are archived |
| OI-49 | `appC` 'Fixed' entries of 2026-10-15 may have been reopened by later edits. The compendium main-effect section has not been searched for errata | appC | | one pass over CM |
| OI-50 | `appG` claims 50 references and lists 20 entries with 4 GP-29 corrections in a table. The `.bib` files are not checked against the corrections | appG | | compare `docs/references/nof1-simulation.bib` with `legacy/23` §17. Section 3.9 gives the master list we could build |
| OI-51 | CM correction groups. Group 3 is partly done, since $\omega$, $G$, $R$ and $a$ keep two meanings. Group 10 leaves the main-effect DGP. Group 12 was applied for the 40 of 162 count only. All 38 notes remain in CM, because D10 did not exist when the group was applied (`docs/96` §6.6). Section 3.17 now holds their clean text | D10 | 12 | move or delete the notes in CM when the project lead agrees. D10 does not edit CM |
| OI-52 | Gap list. The computation gaps GP-05, GP-15 to GP-18, GP-21, GP-22, GP-25, GP-31, GP-33 and GP-39 are open, GP-32 is an open analysis gap, GP-19 is deferred and GP-20 is blocked (Section 3.13) | D10 | | schedule the computation |
| OI-53 | Pharmacodynamic ratio. `ch06` states 36-fold for 0.5 week against 2.3 hours and labels it inferred. D3 reproduces 36.5 | D3 | | none, rounding |
| OI-54 | Contrast variance on paths 3 and 4. `docs/37` gives 45.03 and `docs/76` gives 45.02 | D4 | | none, rounding |
| OI-55 | Reading of the flexible-time evidence. `docs/45` first read the size excess as weak. `docs/42` and the correction in `docs/45` read it as real for model-based and Kenward-Roger inference. D6 follows the correction | D6 | | none, D6 states its choice |
| OI-56 | Whether the `implementations/` collections have the biomarker-TV coupling argument. E-05 covers the package only | D6 | | read the argument lists of the four collections |
| OI-57 | Audit of the `docs/70` §4 listing that calls the stress-test driver unaffected by the parameter remediation. OI-46 and OI-47 cover reruns and ceilings and not this listing | D7 | | read the stress-test driver defaults against `docs/70` §2 |
| OI-58 | Run R7 (T5). It used the driver grid {0, 0.25, 0.5, 1, 2} and holds no F1A0B arm and no cell at true half-life 2 weeks. Which job wrote which `strawman-stress-th02` file is not recorded. OI-30 covers provenance but not this gap | D8 | | read the three job logs against the file names |
| OI-59 | `gxn1` licence and scope. The licence field reads GPL-3, where `docs/84` called it provisional. The `DESCRIPTION` says estimands and simulation are not implemented. The check count is unknown | D9 | | read `DESCRIPTION` against `docs/84` and run the package tests |

Table: Merged open items

The table has 59 rows. Four rows are open decisions, OI-01 to OI-04. Three
rows are settled decisions whose content is unreconciled (OI-05, OI-06,
OI-16). Rows OI-13 and OI-14 are settled in D2 and OI-51 is settled by the
decision on group 12. OI-53 to OI-55 are minor or already resolved in their
drafts. The decision numbers in the 'Decision' column are those of
`docs/96` Section 7.

### 3.7 Analysis ID registry

The registry of record is `docs/legacy/series/registry/analyses.csv`. It has a
header and 55 rows with the columns id, track, formula_description,
inference, source_docs and notes. We read all rows on 2026-12-12. The
prose companion is `docs/legacy/series/appA-analysis-catalog.md`. Section 3.2 is
the map to use.

The registry holds 55 rows in six groups. The first group is S, C1, C2, A,
ES, EA, F1, F2, R, DS, DA, G1 and G2 (13). The second is the data-chosen
half-life family F1A, F1A0, F1A0B, F1AB, MA and MaxT (6), with F1h02 and
F1h05 (2). The third is the main-effect rows M-S, M-F1, M-VF, M-RV and M-F1A
(5). The fourth is CV-V1 to CV-V7 and CV-F1 to CV-F7 (14). The fifth is E1
to E9 and E9b (10). The sixth is PUB-O1 to PUB-O5 (5). The registry has no rows for the display ladder A0 to A6 or for
A0b to A4b. We recommend adding them.

Six definitions in the CSV conflict with other sources. We did not change
the CSV.

1. C1 and C2 are 'compound-symmetry exposure coding' of S in the CSV.
   `docs/46` defines them as S with `varIdent` residual variances by phase,
   with CR2 and with model-based inference.
2. ES and EA are 'E9 exposure coding' in the CSV. `docs/46` defines them as
   S and A with the baseline slope freed (`+ bmc:bl0`).
3. F2 is the model-based variant of F1 in the CSV. `docs/46` defines F2 as
   S plus `bmc:t`.
4. R is a 'ratio-graded coupling rule' in the CSV. `docs/46` defines R as
   the published reference arm, with compound-symmetry covariance, model-based
   inference and a binary drug indicator.
5. G1 and G2 are F1 with the half-life chosen by AIC on the null model in
   the CSV (rows 13 and 14). That is the definition of F1A0. `docs/46` line
   471 defines stress-test G1 as the F1 mean model with phase-specific
   residual variances, which is the definition in our map. The two
   definitions contradict one another and we have not resolved which the
   registry should carry.
6. E4 to E8 are defined in the CSV as exponential decay with a guard,
   compound-symmetry coding, AR(1) coding, cumulative exposure and a phase
   indicator. `NOTATION.md` retires E4 to E6, defines E7 as E2 with an AIC
   half-life and leaves E8 unassigned. `appA` also conflicts with
   `NOTATION.md`.

The DS and DA rows agree with `docs/46` on the grid {0, 0.25, 0.5, 1, 2}.
The grid differs from the policy grid {0, 0.2, 0.5, 1, 2} (OI-06).

### 3.8 Errata register

The register lists errors found in source whitepapers, `docs/NN`, by the
referee passes on D3 to D9 and by the authors of the drafts. It does not
list errors in the drafts, which the referees reported to the drafts'
writers. Each entry names the source, the statement, the correct
statement, the evidence label and where the correction stands. Labels
'referee' mean that a referee report asserted the entry. We did not
recheck them, with the exceptions marked 'reproduced' or 'inspected'.

The sources `docs/legacy/series/appC-errata.md` and Section 5 of `docs/59` hold
earlier errata, mostly corrected on 2026-10-07 to 2026-10-15. Section
3.8.2 lists them in brief.

#### 3.8.1 Errata from the referee passes

| Id | Source | Error | Correct statement | Label, status |
|---|---|---|---|---|
| E-01 | `docs/39` against `docs/68` | `docs/39` counts the switches of a design including the baseline step. `docs/68` and script 04 count post-baseline switches | baseline-free counts are 1, 1, 3, 2, 3, 2, 3, 7 for the eight designs. Script 02 counts the baseline step and script 04 does not | reproduced by D5, who use the baseline-free convention. Source files not edited |
| E-02 | `docs/68`, `docs/69`, CSP 563 `results.md` lines 151 to 155 | the noise ratio of the Hybrid to the crossover is 0.37 to 0.41. The range omits Hybrid path 1 | 0.372 to 0.431 at $\phi$ 0.975, $\nu$ 0.10 (D9). The rounded range is 0.37 to 0.43. D5's referee gives 0.368 to 0.428 | reproduced by D9 (0.372 to 0.431, nugget 0.10) and recomputed by the D5 referee (0.368 to 0.428, nugget 0.097). D5 quotes 0.37 to 0.43. Source files not edited. The CSP 563 file is outside this repository (Section 3.1, D9 CSP row) |
| E-03 | `docs/91` §7.4, `docs/93` §6 | 'a decaying factor costs little'. The pairs 0.599 against 0.631 at 0.5 week and 0.272 against 0.278 at 2 weeks differ in encoding, not in decay | the pairs compare a constant-factor encoding with a decaying one. They do not isolate the effect of decay | inspected. No referee wrote this entry. It is D3 open item 4. The D3 referee confirmed that `docs/91` lines 388 to 389 compare mean-shift decaying 0.599 with correlation-decaying 0.631, and that the pair that isolates the factor is 0.681 to 0.599. Related to decision 10 |
| E-04 | `docs/65` | the gap between ceilings 0.480 and 0.518 is attributed to a cross-lag constant. 0.480 is credited to `docs/34` | the gap is half-life 0 against 0.5 (0.4801 and 0.5182). `docs/65` lines 337 to 339 attribute it to the earlier cross-lag constant 0.1 and to $t_{1/2} = 0$ together, and D10 first quoted only the constant. The value 0.480 is in `docs/35`. `docs/34` gives `covar` 0.456 | reproduced by D4. The D4 referee supports the half-life explanation |
| E-05 | `docs/31` §18.1 | 'no biomarker-TV coupling in the package' | the package has `c.bm.tv` (`R/generateData.R` lines 33, 482 to 490) and the driver uses `c_tv` | inspected, referee |
| E-06 | `docs/47` and `docs/57` | `docs/47` credits the anchored rerun to job 15 and others. `docs/57` credits its F1 figures to job 14 (commit `e077526`, seed 57261009). the first D8 trace row said 'job 15 and later'. D8 now reads 'simrun job 14, commit e077526' | the F1 reference values 0.448 against 0.504, shortfalls 0.216, 0.221, 0.221 come from `docs/47` jobs 15, 21, 22. The files of `docs/57` predate job 15 and record no job id | inspected, referee. See conflict C-02 |
| E-07 | `docs/44` Step 4 | 0.893 falls to 0.576 | 0.576 is configuration B, with a decaying cross block. With the constant block it is 0.535 (OL) and 0.363 (Hybrid) | inspected (CM note 8). `docs/44` line 291 still gives 0.576 without the qualification |
| E-09 | `docs/32` | the range 0.34 to 0.16 was not recomputed | with every visit coupled, the worst cell is 0.151 | inspected (CM note 12). `docs/32` line 345 now cites 0.151 in OL+BDC |
| E-10 | `docs/34` §5.5 | assigns every switch the off-to-on cost | an on-to-off switch costs one unit less | inspected (CM note 6) |
| E-13 | `docs/36` | Hybrid Type I rates are given as 0.016 to 0.052 in one place and 0.024 to 0.052 in another | not settled in the sources | inspected, referee |
| E-14 | `docs/37` §6, `docs/81` §6I | the block rows of the closed-form against Monte Carlo table (16 of 566 beyond 2 SE, max z 2.83) | after a redraw the stored file gives 17 beyond 2 SE and max z 3.27. The copy in `e9-gxn1/` gives 20 and 3.16. The block rows do not reproduce | inspected, referee. The stored file was overwritten |
| E-15 | `docs/37` §5.8 | power pair at one correlation | the pair is at $\rho$ 0.8, $c_1$ 0.2, Hybrid 0.7209 (CS) and 0.3347 (separable, ceiling 0.4400) | inspected (CM note 7) |
| E-17 | `docs/31` §20 | the eigenvalue formula without conditions | both conditions are needed. An example gives the smallest eigenvalue 0.45, not 0.85 | inspected (CM note 17) |
| E-18 | `docs/31` §11.3 | the Hybrid $\text{Cor}(D, \eta)$ is +0.6. The bias list has three entries for four contamination levels | the value was not reproduced. Reproduced values are 0.775 (16 visits, binary D), 0.753 ($D_{bc}$, half-life 1), 0.785 (with baseline row) and 0.509 (8-visit four-path Hybrid) | inspected (CM note 37). `docs/31` line 1433 still says approximately +0.6 |
| E-19 | `docs/38` first draft | the sign of $r_{\Delta B}$ is missing | corrected 2026-10-07 | inspected (CM note 26). `docs/38` line 328 carries a correction note of 2026-10-07 |
| E-20 | `docs/51` | the $\sqrt{R_B}$ scaling lacks the exact correction factor. It gave no bias sign until 2026-10-09. It states only the long-$t_{sd}$ behavior | the two agree to first order. The sign convention is Rule 5 | inspected (CM notes 28, 30, 31). `docs/51` line 970 carries a sign correction of 2026-10-09. The scaling statement was not checked |
| E-21 | `docs/87` Table 3g against text | Table 3g gives 0.044 for A4b natural course. The text gives 0.046 to 0.053 | not settled in the source | inspected, referee |
| E-22 | `docs/39` | '0.197 corrected from 0.196' | a rounding error. The stored value is 0.19649826 | inspected, referee |
| E-23 | `docs/39` | Hybrid powers of 0.72 to 0.80, a correlation of 0.8, and the mean-moderation construct | the powers are 0.663 to 0.739 under the construct of D5 at $\rho$ 0.7. The two sets are not the same experiment | inspected, referee |
| E-24 | `docs/39` and the correction note | the gap 0.154 uses Hybrid path C (0.465) | the binding path A (0.456) gives 0.163 and the share 0.26 | inspected, referee |
| E-25 | `ch25` and `docs/58` Table 10 | `ch25` cites `docs/58` Table 10 for F1 0.71 and 0.58 | `docs/58` gives 0.627 and 0.400 | inspected (`docs/96` §9) |
| E-26 | `ch18` | the $\kappa$ formula | $2\Phi(-z/\kappa)$ gives 0.012 at $\kappa$ 0.78. $2\Phi(-z\kappa)$ gives 0.126. The text says 0.10 | inspected (`docs/96` §9) |
| E-27 | `docs/92` item 19 | 'same under every rule' | the stored CSV differs at the third decimal. The off-drug maximum of 0.081 is OL+BDC mean_gradual. The graded maximum is 0.069 and the step maximum is 0.125 | inspected, referee |
| E-28 | `docs/91` lines 360 to 362, `docs/92` lines 1179 to 1181 | 'size cannot depend on the rule' | sizes differ by up to 0.011 | inspected, referee |
| E-29 | `docs/92` | 'docs/81 tables provisional' | the statement concerns paper 01 Tables 1 and 4, mean-shift rows, not `docs/81` | inspected, referee |
| E-30 | `docs/57` and the compendium | the identity $\ell_1 = \ell_0 + \text{LR}/2$ cites `eq:invd-aic` | the equation (CM line 8225) is the AIC argmin rule | inspected, referee |
| E-31 | `docs/58` §11.2 | 0.329 and 1.245 | the CSV gives 0.3262 and 1.2335 on the exposure scale | inspected, referee |
| E-32 | `docs/63` | 'rho_cs = 0.8' for 0.440 | 0.440 is separable AR(1) at $\rho$ 0.8 (`CLAUDE.md`). Compound symmetry is written $\rho_{cs}$ | inspected |
| E-33 | `docs/70` §4 | nof1power is not paper 05's engine, `00-common.R` is a run script, paper 09 SIGMA_BR is a vector, the output of `09-calibration-substudy.R` is read | `nof1power` is the engine of paper 05. `00-common.R` is an unrun scaffold. Paper 09 SIGMA_BR is a scalar. The output of `09-calibration-substudy.R` was not read | inspected. The statements are `docs/74` lines 131 to 144 itself (labeled verified there). No referee report contains them |
| E-34 | `docs/74` §4 | paper 13 `report.Rmd` line 70 reads `13-two-component-grid.rds`. Paper 12 lists a stale file | the file does not exist and the driver writes `13-drop-pb-grid.rds`. `report.Rmd` now reads `13-drop-pb-grid.rds` (lines 39, 50, 74 and 799), so the error in `docs/74` was fixed after it was written | inspected, stale. Verified by the D10 referee. No referee report of D3 to D9 contains the original statement |
| E-35 | `docs/84` | 17 files, 3,399 lines, 70 exports, 31 tracked tests, 754 checks | the repository has 20 files, 4,625 lines, 83 exports, 41 tracked tests and 42 on disk. The 754 checks were not rechecked | inspected, referee |
| E-36 | `appB` | dates the 0.2-week policy 2026-10-10 | `CLAUDE.md` and CM say 2026-10-11 | inspected |
| E-39 | `docs/36`, `docs/53` and `CLAUDE.md` reading of `implementations/original` | `implementations/original` is the published code or the 2024 head | it is a third variant. Its `generateData.R` has no `scalefactor`, gates on `d[p]$onDrug` and uses `c.cfct * rho^tg` for the cross-factor off-diagonal (`docs/legacy/54` lines 1221 to 1226, inspected by D2). The published code is `analysis/data/quick-sim/hendrickson-58b32a9/R/generateData.R`. The 2024 head is `analysis/scripts/quick-sim/hendrickson-original-comparison/vendored-hendrickson-generateData.R` | inspected (D2 Section 2.1, referee). Its relation to the other two is not studied |
| E-40 | `series/ch03` | `f70f86d` reverts the index fix of `f6ee86d` | `f70f86d` does not touch `generateData.R`. `f6ee86d` makes a one-line fix, `325314f` changes that line by whitespace only and the fix remains in `06dac83`. `docs/53` §4.4 is right | inspected (D2 referee, `git show --stat` and `git diff` in the upstream clone) |
| E-41 | `CLAUDE.md` Implementations section | describes `implementations/original` as Hendrickson's frozen reference, the published process | the directory is a third variant (E-39), so it is not a frozen copy of the published code. The statement that silent repair is untouched there is a statement about this variant | inspected, referee. `CLAUDE.md` is not edited here |

Table: Errata found in source whitepapers (E-01 to E-41, six withdrawn)

The register has 35 entries. The ids E-08, E-11, E-12, E-16, E-37 and E-38
were withdrawn after the referee check and are not reused. The first four
are corrected in the source whitepapers, which carry the 2026-10-08 notes
that the compendium notes record. E-37 was an error in a draft and not in a
source. E-38 was the retirement note for `legacy/23` and is not an erratum.
The ids E-39 to E-41 were added from the corrections of D2.

Entries E-01 to E-06 were named in the task statement for this document.
No file in the repository records that. Entries E-07 to E-32 trace to the
referee reports and to the compendium notes. For these, the column 'Label,
status' says whether the source `docs/NN` still carries the error. We
checked the source text only where the entry says so. The others were not
checked against the numbered whitepaper.

#### 3.8.2 Earlier errata

`docs/legacy/series/appC-errata.md` lists errors found before the referee passes.

- `docs/36` Section 8 gives its own errata.
- `docs/40` Section 11 lists corrections to the path table.
- `docs/45` Sections 8 and 10 list the pre-exposure coding defect and the
  size claims that it changed.
- GP-29 records four misattributed references in the literature notes.

The status of these items in the current files has not been rechecked
(OI-49). `docs/59` records the dated corrections of 2026-10-07 to
2026-10-15 in the conflict register of Section 3.12.

### 3.9 Bibliography

`docs/legacy/series/appG-bibliography.md` is the bibliography of record. It
states that its literature synthesis holds 50 references and it lists 20
entries (OI-50). Seven entries were corrected on 2026-10-07 (Hendrickson
2020, Shi and Ye 2024, Chen and Chen 2014, Hawksworth 2024, Schmid and Yang
2022, Daza 2018 and Mayer 2023). Four further references were corrected in
Phase 1 as GP-29. The machine-readable sources are
`docs/references/nof1-simulation.bib` and `analysis/report/references.bib`.
The drafts D2 to D9 cite by author and year. We did not check the `.bib`
files for the corrections. The list below is the master list that we can
build from what we read. It is a copy of `appG` and of `docs/81`. It is not
a verification, and a maintainer should check each DOI before use.

| Reference | Venue and identifier | Role | Status |
|---|---|---|---|
| Hendrickson, Thomas, Schork and Raskind (2020) | Frontiers in Digital Health 2:13, doi:10.3389/fdgth.2020.00013 | the published process | corrected 2026-10-07 (author list, content) |
| Blackston et al. (2019) | Healthcare 7(4):137, doi:10.3390/healthcare7040137 | aggregated N-of-1 simulation | replaces 'Chen, Li and Yang 2020' (GP-29) |
| Wang and Schork (2019) | Healthcare 7(3):84, doi:10.3390/healthcare7030084 | power under AR(1) | read in `docs/81` revision rounds (extent per `docs/81`) |
| Shi and Ye (2024) | Biometrics 80(2):ujae023, doi:10.1093/biomtc/ujae023 | behavioral carryover | corrected 2026-10-07 (author attribution) |
| Sturdevant and Lumley (2021) | Contemporary Clinical Trials Communications 22:100711, doi:10.1016/j.conctc.2021.100711 | testing carryover | checked 2026-10-07 |
| Schork (2022) | Harvard Data Science Review, Special Issue 3, doi:10.1162/99608f92.f1eef6f4 | serial correlation | checked |
| Tang and Landes (2020) | PLoS One 15(2):e0228077, doi:10.1371/journal.pone.0228077 | serial-correlation tests | checked |
| Haller and Ulm (2018) | Trials 19:128, doi:10.1186/s13063-018-2491-0 | biomarker-treatment interaction | replaces 'Eng and Konings 2018' (GP-29) |
| Grenet et al. (2020) | Basic and Clinical Pharmacology and Toxicology 126(1):59-64, doi:10.1111/bcpt.13293 | crossover and biomarker | checked |
| Chen and Chen (2014) | PLoS One 9(2):e87752, doi:10.1371/journal.pone.0087752 | four analysis methods | corrected 2026-10-07 (was 'Senn, Julious and Araujo') |
| Peterlin, Kejzar and Blagus (2023) | TEST 32(1):184-210, doi:10.1007/s11749-022-00830-1 | design-matrix diagnostics | checked |
| Senn (2019) | Statistical Methods in Medical Research 28(2):372-383, doi:10.1177/0962280217726801 | sample size criteria | checked |
| Schmid and Duan (2014) | chapter 4 in Kravitz and Duan (eds.), AHRQ Publication 13(14)-EHC122-EF | N-of-1 design | chapter authorship confirmed, access blocked 2026-10-07 |
| Hawksworth et al. (2024) | Trials 25:263, doi:10.1186/s13063-024-08100-1 | methodological review | corrected 2026-10-07 |
| Schmid and Yang (2022) | Harvard Data Science Review, doi:10.1162/99608f92.3f1772ce | Bayesian N-of-1 | corrected 2026-10-07 |
| Daza (2018) | Methods of Information in Medicine 57(1):e10-e21, doi:10.3414/ME16-02-0044 | counterfactual N-of-1 | corrected 2026-10-07 |
| Raskind et al. (2003) | American Journal of Psychiatry 160(2):371-373, doi:10.1176/appi.ajp.160.2.371 | prazosin pilot | checked |
| Raskind et al. (2013) | American Journal of Psychiatry 170(9):1003-1010, doi:10.1176/appi.ajp.2013.12081133 | prazosin trial | checked |
| Raskind et al. (2018) | New England Journal of Medicine 378(6):507-517, doi:10.1056/NEJMoa1507598 | PACT trial | checked |
| Mayer et al. (2023) | Headache 63(6):751-762, doi:10.1111/head.14529 | prazosin pilot, headaches | corrected 2026-10-07 (was 'Raskind et al.') |
| Tueller, Ramirez et al. (2023) | Behavior Research Methods 55(8):4175-4199, doi:10.3758/s13428-022-02012-1 | idiographic power | replaces 'Pequignat, Balaam et al. 2023' (GP-29) |
| Natesan Batley and Hedges (2021) | Behavior Research Methods 53:1782-1798, doi:10.3758/s13428-020-01522-0 | single-case designs | replaces 'De Bock, Van den Noortgate and Gielen 2021' (GP-29) |
| Araujo, Julious and Senn (2016) | PLoS One 11(12):e0167167 | N-of-1 methods | added by `docs/81` as the eleventh work of its sample |
| Goldenholz (2015), Lorenzi (2026), Ramesh (2026) | venues not recorded in the files we read | `docs/81` revision-9 and 10 reading rounds | read per `docs/81`. Check the entries in the `.bib` |

Table: Master reference list assembled from `appG` and `docs/81`

Section 3.15 gives the level of reading for the works that `docs/81` added.
A 'read' entry means that someone read the paper and not only the abstract.
Of the eleven works of the convenience sample, ten were extracted and none
was independently verified (`docs/81` Section 6B).

### 3.10 Implementation status

`docs/legacy/series/appD-open-items.md` lists open items under the prefixes PKG,
ANA, CQ, TST, SCR, DGP and LT, and an implementation-status table. All
statuses date from 2026-10-15. Two dated changes make parts of it stale.

1. The stop-on-non-PD default (`stopOnNonPD = TRUE`) took effect on
   2026-10-26. The repair lock took effect on 2026-10-28. `appD` PKG-03
   lists silent repair as open.
2. The package builds the compound-symmetry and `covar` forms. The
   separable AR(1) form is built in drivers. The referee found no
   separable option in `R/generateData.R` lines 410 to 447. CM note 23
   states that it did not verify separable AR(1) in `buildSigma()`.

The implementation status of the four collections follows `CLAUDE.md`.
`original` is frozen and repairs silently by design. `original-extended`,
`tidyverse` and `nof1power` run the repair only when the session sets
`options(pmsimstats.allow_repair = TRUE)` and `stopOnNonPD = FALSE`. The
`original-extended` collection and `nof1power` still compound the
carryover decay (OI-17).

### 3.11 Decision history

The frozen decision history is `docs/legacy/series/appB-decision-history.md`,
which carries rows from 2026-04-15 to 2026-10-11, and Section 7 of
`docs/96` (2026-12-11). The table gives the rows that bear on the numbers
in D2 to D9.

| Date | Decision | Status | Source |
|---|---|---|---|
| 2026-04-15 | parity workflow for the tidyverse collection | current | `appB` |
| 2026-04-16 | code audit T1, C1, C2, C5, C6, C7 | T1 resolved. C6 and C7 still open on 2026-10-07 (`appB` line 71). The status of C1, C2 and C5 is not recorded in the row | `appB` |
| 2026-07-30 | terminology decisions D1 to D7, US English | current | `docs/30` |
| 2026-07-31 | analysis labels M1, M2, M3 renamed E1, E2, E3 | current | `docs/30`, NOTATION Part 3 |
| 2026-09-30 | separable AR(1) proposed for the refined process | steps 1 to 3 of package integration pending in `appB` | `docs/35` §9 |
| 2026-10-07 | expectancy renamed $\eta_t$, ceilings harmonized to 0.256, 0.440, 0.474 | current | `docs/legacy/52` |
| 2026-10-07 | F1 selected over 14 analyses. Unstructured KR of `docs/45` superseded | current | `docs/46` Amendment 2, `docs/49` |
| 2026-10-07 | `bullets`, `rgt`, `orig` scaffolding dropped | current | `CLAUDE.md` |
| 2026-10-07 | `carryover_analysis.R` threshold corrected (centered biomarker) | fixed | `docs/legacy/52` |
| 2026-10-08 | anchored carryover is the driver default. `--carryover recursive` reproduces stored runs | current | `docs/44` |
| 2026-10-08 | pre-exposure guard for $D_{bc}$ | fixed | `docs/45` §8 |
| 2026-10-09 | randomized path allocation as stress-test driver default | superseded by 2026-10-21 for the refined process (conflict C-01, OI-07) | `docs/44` §4 |
| 2026-10-09 | NOTATION revised ($\eta_t$, $\rho_{cs}$, $\beta_T$) | current | NOTATION |
| 2026-10-10 or 11 | analysis half-life 0.2 week, grid {0, 0.2, 0.5, 1, 2} (`appB` says 10-10, `CLAUDE.md` and CM say 10-11, E-36) | current | `CLAUDE.md` |
| 2026-10-11 | DQ-1 compendium is Volume II. DQ-5 analysis IDs. DQ-6 $\sigma_v^2$ becomes $\tau^2$. DQ-8 follow-up passes under anchored carryover cancelled. DQ-10 half-life grid unified | decided | `docs/59` |
| 2026-10-11 | Phase 1 closes CR-31, CR-43, CR-44, CR-51 and GP-29 | done | `phase1-cr-log.md` |
| 2026-10-21 | path allocation is RH's fixed-numbers approach. Randomization is not part of the refined process | decided | `CLAUDE.md` |
| 2026-10-26 | non-PD matrices refused by default (`stopOnNonPD = TRUE`) | decided | `CLAUDE.md` |
| 2026-10-28 | repair locked behind `options(pmsimstats.allow_repair = TRUE)` | decided | `CLAUDE.md` |
| 2026-11-02 | Option A, the published parameter set, recommended | adopted de facto by `docs/74` | `docs/70` |
| 2026-11-03 | wave-1 reruns submitted at commit `9d7821e` | submitted, results not read here | `docs/74` |
| 2026-12-09 | gradual-onset rule Option A recorded. `docs/91` recommends B | open, decision 4 | `docs/91` |
| 2026-12-11 | consolidation decisions 1, 2, 3, 6, 8, 9 and 11 taken | decided | `docs/96` §7 |
| 2026-12-11 | CM corrections of `docs/96` §6.6 applied except group 12, group 3 in part, and the main-effect DGP | done in part | `docs/96` §6.6 |

Table: Decision history relevant to D2 to D9 (inspected)

`docs/96` Section 7 holds twelve decisions. Seven are decided. Decision 12
asks who corrects the compendium. The correction of CM was applied on
2026-12-11 except group 12, the 38 notes, which stayed in CM because D10 did
not exist. The earlier statement of D10 that group 12 'leaves 37 of the 38
notes' was wrong. `docs/96` line 669 says that group 12 was applied for the
'40 of 162' count only, so all 38 notes remain in CM (OI-51).

### 3.12 Conflict register, CR-01 to CR-56

`docs/59` Section 5 holds 56 conflicts between the source whitepapers. We
give the status by group and for each row of Section 5.2 and 5.3. We do not
copy the conflict text of the 41 rows of Section 5.1, which `docs/59`
records as resolved by propagation. The resolution log is
`docs/legacy/series/notes/phase1/phase1-cr-log.md`, which we did not read.

| Group | Rows | Count | Status |
|---|---|---|---|
| 5.1, resolved by propagation of a corrected value | CR-01 to CR-30, CR-32 to CR-41, CR-56 | 41 | resolved, no rerun needed |
| 5.2, resolved by inspection | CR-31, CR-43, CR-44, CR-51 | 4 | resolved 2026-10-11 in Phase 1 |
| 5.2, decided | CR-45 | 1 | DQ-6, $\tau^2$ everywhere. `docs/59` lists it as awaiting a NOTATION revision and `appB` records it as decided |
| 5.2, open | CR-42 | 1 | design power ranking. The action is GP-25, a computation |
| 5.2, open | CR-46, CR-48, CR-49 | 3 | OL+BDC Type I error under compound symmetry (GP-32), parity report mode, and the paper 02 pre-exposure rerun (GP-31) |
| 5.2, superseded | CR-47 | 1 | silent repair in the package sampler. The stop default of 2026-10-26 and the repair lock of 2026-10-28 supersede it for the package (Section 3.10) |
| 5.2, disposition | CR-50 | 1 | 'not resolvable', and the action is to drop the tables. It is a disposition and not an open item |
| 5.3, done | CR-53, CR-55 | 2 | done 2026-10-15. F1 retained. G1 and G2 tie. The tie-break selects F1 |
| 5.3, answered | CR-52 | 1 | cost of F1 against S. `docs/59` lists it as 'writing only'. `docs/47` later gave 11% for the rerun against 29% for the stored run (OI-08) |
| 5.3, decided | CR-54 | 1 | the anchored main pass finished (320 rows). The follow-up and $D_{bc,it}$ passes were cancelled by DQ-8. This is a decision and not a rerun-dependent item |

Table: Status of the conflict register (inspected, `docs/59` §5 lines 1120
to 1150 and `appB`)

The counts sum to 56. The group sums are 41, 4, 1, 1, 3, 1, 1, 2, 1 and 1.
OI-35 and OI-04 are the conflicts that still bear on the numbers.

### 3.13 Gap list, GP-01 to GP-39

`docs/59` Section 8 lists 39 gaps with the kind of work and the effort. The
status of each gap follows `docs/59`, `appB` and `docs/96`.

| Status | Gaps |
|---|---|
| done | GP-12 (stress test under the refined process, 2026-10-15), GP-29 (four references, 2026-10-11), GP-34, GP-35 (code change proposed, not implemented), GP-36 |
| computation, open | GP-05 (full ceiling grid, closed form, 2 hours), GP-15 (bootstrap with M = 999, about 170 worker-hours), GP-16 (sample sizes for F1 at 0.2 week and F1A0B), GP-17 (CO and OL+BDC interaction), GP-18 (prognostic couplings at other strengths), GP-21 (main-effect stress test under paper 04's plan), GP-22 (profile-likelihood and PoSI-type intervals), GP-25 (design ranking at matched N), GP-31 (paper 02 CO rerun), GP-33 (paper 11 boundary cells), GP-39 (F1 at 0.2 week in the 41-cell stress test, optional) |
| analysis, open | GP-32 (OL+BDC Type I error under compound symmetry) |
| deferred | GP-19 (Features 11 to 17, large) |
| blocked | GP-20 (calibration to prazosin trial data, no data access) |
| code | GP-37 (linter checks) |
| writing | GP-01 to GP-04, GP-06 to GP-11, GP-13, GP-14, GP-23, GP-24, GP-26 to GP-28, GP-30, GP-38. The consolidated drafts cover part of these and we did not check which |

Table: Status of the gap list (inspected for the first six rows, unverified
for the writing items)

GP-14 states the F1 cost relative to S, which D6 and D7 report. GP-24 is
the dropout chapter, which D7 Section 3.8 and D9 carry in part. GP-28
(compendium update for the main-effect track) is open (OI-40).

### 3.14 Legacy note

The legacy record is `docs/legacy/series/appI-legacy-record.md`. It has twelve
sections, numbered 0 to 11, and a change log. This note summarizes what a
reader needs to interpret older documents. We read the tables and text of
Sections 0 to 6 and the openings of Sections 7 to 11. All numbers below are quoted from
`appI` and carry its labels. We did not verify them.

**Commit history and the positive-definiteness audit (Section 1).** The
legacy tables label the publication commit `42ac030`. The correct label is
`58b32a9`. The power estimates of 200-replicate runs correlate with the
published Figure 4 at $r$ = 0.994 for the publication code. The correlation
is 0.705 after the first post-publication commit `8609f12`, 0.691 at
`f70f86d` and 0.613 at the head before revision. The positive-definiteness failure rate rose from
24.7% (40 of 162 matrices) to 63.0% (102 of 162). Of the 40 failures at
publication, 32 (80%) were in OL+BDC. The commit `8609f12` packaged a
carryover scale factor, a proportional correlation scaling and verbose
output. The legacy table describes `f70f86d` as the commit that added
carryover. D2 found that `f70f86d` does not touch `generateData.R`
(E-40), so the legacy commit labels need the same caution as the commit
identifier.

**Published grid (Section 2).** The grid has $2 \times 3 \times 3 = 18$
parameter combinations, four designs and five censoring patterns. That gives
72 cells and 360 power estimates at 1,000 replicates per cell. The
original description of the dropout as last observation carried forward is
wrong. The code sets the censored and all later visits to missing, which
is monotone dropout.

**Figures 4 and 5 (Section 3).** The Figure 4 reproduction holds at $r$ =
0.994. The collapse of the Hybrid power from about 0.95 to 0.18 as the
half-life rises from 0 to 0.1 week is an artifact of the step rule (D2).
The figures of the Figure 5 study are missing from the archive.

**Analysis switch (Section 4).** The original `lmer` with a random
intercept gave Type I error under AR(1) data of 0.17 (CO, $N$ = 35), 0.13
(CO, $N$ = 70), 0.13 and 0.09 (OL), 0.09 and 0.05 (OL+BDC) and 0.06 and
0.08 (N-of-1), at 200 replicates. After the switch to `nlme::lme` with
`corCAR1` the rate was 2.5% to 5.8% at 1,000 replicates. The statement that
`lmer` 'always understates' the correlation holds only for the affected
designs.

**Failed mean-moderation attempts (Section 5).** Attempt 1 scaled the
response multiplicatively and lost about 60% of the power under carryover.
Attempt 2 added a decaying exposure and kept low power. Attempt 3 used the
uncentered biomarker and time on drug. It gave power 1.00 everywhere,
with a drift of 559.5 units and a moderation of 69.1 units per biomarker
SD, about 8.6 $\sigma_{BR}$ (corrected 2026-10-08). Attempt 4, the centered
on-drug form, is the adopted one. The 50-replicate pilot power table is
superseded.

**Constant-exposure study (Section 6).** `docs/09a` studied an
open-label-then-discontinuation design. Several central claims were not
supported. Conclusion 4, the non-monotonic bias-variance argument, is
withdrawn. The claim of an 85% baseline contrasted with a simulated 0.06,
and the 'without carryover' model was misspecified. The Shi and Ye bias sign
is corrected to $-(\omega_1 - \omega_0)/2$. The study was a single-path
design and not a blinded discontinuation.

**Questions and goals (Sections 7 to 9).** Section 7 lists open modeling
questions. Section 8 answers ten page-keyed questions of the co-author
about the April 2026 draft of paper 01 (recorded 2026-05-06). Section 9
records three collaborator goals of March 2026. Goal 1, the drug effect on
symptoms, is implemented as `analyze_trial_extended()`. Goal 2b, residual
analysis, was never implemented.

**Abandoned designs (Section 10).** The 2026-03-24 simplification plan
proposed a roughly 200-line simulation with a linear growth model, ANCOVA
on phase-mean change scores, a random intercept and a single moderation
strength. It was not adopted. The same plan assigned the label E9 to the
ANCOVA method, and the series now uses E9 for the exposure coding.

**Bibliography corrections (Section 11).** The section lists the corrections
of `docs/legacy/20` and is not a bibliography. Section 3.9 carries the
corrections that matter.

Documents `docs/00`, `docs/01` and `docs/07a` are dropped. A reader should
treat legacy numbers as unverified unless a document under `docs/legacy/series/`
or a consolidated draft restates them.

### 3.15 Literature and novelty record

`docs/81` is the record of what was read and what was searched. We give
the findings that bear on the claims of D2 to D9. We read Sections 6B, 6D,
6I and 6K to 6N.

**Reading.** The convenience sample has ten papers. They were extracted and
not verified. Araujo, Julious and Senn (2016) is the eleventh. The
revision-9 and revision-10 reading rounds covered Goldenholz (2015), Lorenzi
(2026), Wang (2019), Ramesh (2026) and Araujo (2016).

**Searches.** A targeted search used four web queries and two Zotero
queries. The first systematic search used long free-text queries. It
returned 674 records and found 1 of 11 papers known to be relevant, so it
was discarded and is reported because it failed. The second search on
2026-12-03 used OpenAlex and Europe PMC with eight boolean queries. It
returned 2,024 unique records and found 7 of 12 known items. One reviewer
screened at the abstract level.

**Recall.** The 7 of 12 is a check on known items. `docs/81` calls recall
for the research question unmeasured. It judges recall probably better than
7 of 12. The reason is that the five missed papers (Shi and Ye, Carrozzo et al., Cruz et al.,
Liao et al., Sturdevant and Lumley) do not use the screening terms in their
abstracts or are indexed without abstracts. Recall on the one known
positive for the question, Hendrickson et al., was 1 of 1.

**Result.** The record supports one claim. No other record combined a
mechanism-partitioned response, a crossover, N-of-1 or withdrawal design, a
predictive biomarker and carryover. Only Hendrickson et al. did. The record
does not support the words 'first' or 'novel'. The unmeasured recall and the
single reviewer limit even the first claim.

**Consistency note.** The record flags an inconsistency in paper 03 and the
15.4% and 6.9% figures (OI-23).

### 3.16 Builder verification log

The matrix builder is the code in the scripts of `CCS` and in
`analysis/scripts/carryover-sensitivity/` that builds the covariance matrix
for the stored studies. `docs/81` Sections 6I and 6K to 6N log its
verification. The log gives eleven checks.

| Check | Result | Label |
|---|---|---|
| 288 cells against `04` `build()` | exact | verified in `docs/81` |
| 80 stored ceilings | 60 reproduce to 1.3e-15 | verified |
| package `buildSigma()` against the builder, first pass | 4.5e-6, attributed to rounding of the Gompertz constants | verified |
| package `buildSigma()`, later pass over 15 configurations | 8.9e-16 for the mean and 6.5e-19 for the relative covariance | verified |
| 120 cells against the paper 02 core | 1.8e-15. The negative control with `c.cfct` 0.1 gives 0.0205 | verified |
| 24 runs of the paper 02 A4 fit on builder data | below 1e-6 | verified |
| scripts `01` and `30` rerun | identical to 1e-9 in the closed form. The Monte Carlo redraw gives 17 against 16 cells beyond 2 SE and max z 3.27 against 2.83 | verified. See E-14 |
| comparison with the old `01` output | 62 of 75 PD cells. Power differences range from -0.044 to +0.060. The mean z is 0.02 and the SD of z is 0.80 | verified. The stored `04` output is not exactly reproducible on this host. A LAPACK eigenvector explanation for `MASS::mvrnorm` is inferred and untested |
| constant against decaying cross block, half-lives 0, 0.1, 0.2, 1 | 4,000-replicate checks give 0.0925 against 0.0898, and 0.085 (MCSE 0.004) against 0.094 | verified |
| package finding | the unequal-rho cross block uses the earlier-observed process. The matrix is not symmetric and its minimum eigenvalue is -0.015 | verified |

Table: Verification log of the matrix builder (inspected, `docs/81` §6I,
6K to 6N)

The ledger of Section 3.5 rests on these checks. The stored run of the
closed form against Monte Carlo was overwritten (E-14), so the block rows
cannot be verified from the file on disk.

### 3.17 The 38 notes of the mathematics compendium

`analysis/report/compendium-mathematics.tex` has 150 `\note{}` blocks. We
extracted them by brace matching (script
`analysis/scripts/whitepaper-checks/d10-extract-notes.py`). The 38 notes that `docs/96` Section 6.6 places in lines 2138 to
4480 are listed here. Twelve of the 38 contain a date and nine of those
begin with one (notes 1, 2, 16, 22, 25, 32, 33, 34 and 38). Notes 23, 26 and
30 give a date inside the text. The other 26 notes contain no date. The
file contains 45 notes that begin with a date, and 36 of these lie outside
the range. The description 'the 38 dated notes' is therefore accurate for 12
of them. We did not edit the compendium. All summaries are inspected.

The table gives the line number of the opening of each note in the file as
we read it on 2026-12-12. The column 'Date' gives the dates that occur in
the note.

| # | Line | Date in note | Summary |
|---|---|---|---|
| 1 | 2166 | 2026-10-08 | Corrected. Power 0.025 is at gating slope 1.0 and 0.004 at 1.5. The summary 'buys correct calibration at a substantial power cost' was replaced |
| 2 | 2197 | 2026-10-09 | Notation. The compound-symmetry correlation is written $\rho_{cs}$ |
| 3 | 2237 | none | The padded pattern is written $\tilde g$, because $u_i$ is the random intercept |
| 4 | 2322 | none | Paper 01 A.5 places the CS result under its separable heading. The CS mechanism is graded coupling that reduces the dispersion of $g_t$ |
| 5 | 2370 | none | Eigenvalues are written $\omega$, because $\lambda$ is the decay rate |
| 6 | 2428 | none | `docs/35` $\phi_t$ becomes $\rho_t$. `docs/34` §5.5 gave every switch the off-to-on cost, and on-to-off costs one unit less |
| 7 | 2487 | none | The power pair of `docs/37` §5.8 is at $\rho$ 0.8, $c_1$ 0.2. Hybrid is 0.7209 (CS) and 0.3347 (separable, ceiling 0.4400) |
| 8 | 2536 | none | `docs/44` Step 4. 0.893 to 0.576 is configuration B. With the constant block it is 0.535 (OL) and 0.363 (Hybrid) |
| 9 | 2604 | none | `docs/32` §5.2 gives '+0.02 to +0.03'. The table gives +0.004 (Hybrid) to +0.028 (CO), up to +0.042 (OL+BDC) at half-life 1 |
| 10 | 2647 | none | At $\rho_{cs}$ 0.8, CS with decaying cross entries is not PD in any design. Minimum eigenvalues are -0.082, -0.056 and -0.095 |
| 11 | 2665 | none | `docs/34` evaluates $\rho$ 0.3, 0.5, 0.7, 0.8 and 0.9 only. The OL+BDC peak at 0.6 appears with the 0.6 row of `docs/44` |
| 12 | 2699 | none | The range 0.34 to 0.16 of `docs/32` is not recomputed. With every visit coupled, the worst cell is 0.151 |
| 13 | 2810 | none | The OL rows at half-life 2 repeat the constant value. The step rows repeat the `docs/37` value |
| 14 | 2846 | none | The 'higher ceiling' of pre-restatement paper 01 B.7 is a property of the step rule (`analysis/report/01-dgp-mean-moderation-vs-mvn/archive/referee/revisions/33-paper01-dgp-architecture-review.md` §3.4) |
| 15 | 3071 | none | `docs/35` §4.4 gives 0.71 weeks. ln(7/9)/ln 0.7 = 0.7046, which rounds to 0.70 |
| 16 | 3199 | 2026-10-09 | Notation. $\lambda_{\min}$ collided. $n_c$ is the component count and $K$ is the matrix |
| 17 | 3206 | none | `docs/31` §20 states the eigenvalue formula without conditions. Both conditions are needed. An example gives smallest eigenvalue 0.45, not 0.85 |
| 18 | 3254 | none | The gain range 0.008 to 0.013 compares with the unrounded 0.0069 to 0.0130 |
| 19 | 3264 | none | Quoted and not recomputed, because the 'fixed design shape' at $n$ = 4 and 12 is not specified |
| 20 | 3318 | none | The 0.976 factor is confirmed (0.9755, configuration C, $\rho$ 0.7). The effect of the white-noise term on calibration is unmeasured |
| 21 | 3352 | none | `docs/35` §4.8 does not state $\rho$. The figures reproduce at 0.7 |
| 22 | 3409 | 2026-10-08 | The ceiling is corrected from 0.494 to 0.4909. The script of `docs/36` §6.7 entered visit-8 coupling as 0.0625. The correct value is $2^{-8}$ = 0.0039 |
| 23 | 3420 | 2026-10-26 and 2026-10-28 | The factored generator and the ceiling check exist only in drivers. The stop default (2026-10-26) and the repair lock (2026-10-28) replace silent repair. Separable AR(1) in `buildSigma()` was not verified |
| 24 | 3539 | none | 'AR(1) alone' names two constructs (`docs/36` and `docs/44`, against `docs/54`). At $\rho$ 0.7 they give 0.452 and 0.438 in OL+BDC |
| 25 | 3595 | 2026-10-09 | Notation. $f(t)$ becomes $h(t)$. $t_{in}$ replaces $\tau_{od}$ |
| 26 | 3714 | 2026-10-07 | The first draft of `docs/38` lacked the minus sign on $r_{\Delta B}$. Corrected 2026-10-07 |
| 27 | 3751 | none | Under pure turnover, onset and offset share $k_{out}$. The reduction is exact only for saturated onset with anchored offset |
| 28 | 3930 | none | The $\sqrt{R_B}$ scaling of `docs/51` lacks the exact correction factor (eq:pd-reliability). The two agree to first order |
| 29 | 3982 | none | Linearity in exposure is exact for the turnover model with constant adherence |
| 30 | 4008 | 2026-10-09 | Bias sign convention (Rule 5). `docs/51` gave no sign until 2026-10-09 |
| 31 | 4037 | none | `docs/51` states only the long-$t_{sd}$ behavior. The faster initial decay and the crossing are added |
| 32 | 4202 | 2026-10-08 | Notation. The paper 06 symbols $\alpha$, $g(t)$, $b_{PB}$, $b_{TV}$ become $\beta_0$, $s(t)$, $\Delta_{PB}$, $\Delta_{TV}$ |
| 33 | 4267 | 2026-10-08 | Corrected a misapplication of the paper 06 statement 'does not move the coefficient toward zero'. It concerns plim $\beta_D$. The parenthetical 'constrained below 0.45 by PD' was removed |
| 34 | 4313 | 2026-10-08 | Paper 06 says 'within one MCSE'. Three of four are 1.0 to 1.4 MCSE (1.05, 1.03, 1.32) |
| 35 | 4372 | none | Bias under a PB-coupled biomarker was not evaluated. The sign depends on the covariance construction and on any repair |
| 36 | 4380 | none | `docs/24` 'six fixed-effect parameters' is a column count. Identified parameters are five when the open-label phase is all on drug |
| 37 | 4404 | none | The '+0.6' Hybrid $\text{Cor}(D, \eta)$ was not reproduced. Reproduced values are 0.775 (16 visits, binary D), 0.753 ($D_{bc}$, half-life 1), 0.785 (with baseline row) and 0.509 (8-visit four-path Hybrid) |
| 38 | 4444 | 2026-10-08 | Notation. The paper 09 dropout parameters are renamed $\beta_0$, $\beta_1$ and $\Delta_Y(t)$, and `Sx` is replaced by $Y$ |

Table: The 38 notes of the compendium in lines 2138 to 4480 (inspected,
membership reproduced by script)

The nine notes that begin with a date carry 2026-10-08 (notes 1, 22, 32,
33, 34 and 38) and 2026-10-09 (notes 2, 16 and 25). Notes 23, 26 and 30
mention the dates of the correction or of the code change that they record.
No git blame was run, so the date of each of the 26 notes without a date is
unknown (OI-51).

#### 3.17.1 Clean text of the 38 notes

`docs/96` Section 6.6, group 12 asks D10 to print the clean text of the
notes. The group was not applied in CM because D10 did not exist. The text
below is the text of each note with the LaTeX markup converted. The
`\code{}` macro became a code span, `` and '' became single quotes, `\S`
became 'Section' and the cross-reference labels print as plain text. The
wording is verbatim. The sentences are quotations from the compendium, so
the style rules of this document on sentence length and on semicolons do
not apply to them. CM keeps all 38 notes. Note 14 cites `docs/33`. No such file is in `docs/`. The file is `analysis/report/01-dgp-mean-moderation-vs-mvn/archive/referee/revisions/33-paper01-dgp-architecture-review.md`.

1. Line 2166. 2026-10-08: corrected. The power $0.025$ was previously attributed to gating slope 1.5; Paper 03 reports it at 1.0, with $0.004$ at 1.5. The previous summary, that the class-aware procedure 'buys correct calibration at a substantial power cost', was replaced by Paper 03's own reading.

2. Line 2197. 2026-10-09: notation. The compound-symmetry correlation was written $\rho$; it is $\rho_{cs}$ throughout this document, as in `NOTATION.md`.

3. Line 2237. The sources write the padded pattern as $u$ (Paper 01, `docs/36`) or $v$ (`docs/34`, `docs/32`); $\tilde g$ is used here because $u_i$ is the canonical random intercept.

4. Line 2322. Paper 01, Appendix A.5, places this compound-symmetry result under its separable-structure heading and attributes it to the lower on-to-off step cost, which is an AR(1) quantity (Equation (eq:ce-steps)). Under compound symmetry the operative mechanism is Equation (eq:ce-cs-closed): graded coupling reduces the dispersion $\sum_t (g_t - \bar g)^2$ that carries the larger weight $a$.

5. Line 2370. Paper 01, Appendix A.5, writes the eigenvalues of $A$ as $\lambda_j(A)$; $\omega$ is used here because $\lambda$ is the canonical carryover decay rate.

6. Line 2428. `docs/35` writes the step correlation as $\phi_t$; $\rho_t$ is used here because $\phi$ denotes the carryover decay family (Equation (eq:cor-carryover)). `docs/35` also records that `docs/34`, Section 5.5, assigned every switch the off-to-on cost; an on-to-off switch costs exactly one unit less, as Equation (eq:ce-steps) gives.

7. Line 2487. The power pair is from `docs/37`, Section 5.8, via `docs/35` and Paper 01, neither of which states the $\rho$ at which it holds. It is at $\rho = 0.8$, the published value, with $c_1 = 0.2$ and no measurement error: in `analysis/data/quick-sim/carryover-closed-form/design-power.csv` the Hybrid rows at $t_{1/2} = 0$ give power 0.7209 (compound symmetry) and 0.3347 (separable arm, whose ceiling 0.4400 is the $\rho = 0.8$ value of Table tab:ce-ceilings) (inspected), and the pair is recomputed in Table tab:inve-power-struct (verified, `check-closed-form-extensions.R`).

8. Line 2536. `docs/44`, Step 4, attributes the fall from 0.893 to 0.576 to AR(1) 'applied with the published cross-component form'. The value 0.576, like the Hybrid value 0.291, is that of `docs/36`'s configuration B, whose cross-component block is the decaying form $c_\times\rho^{|w_t - w_s|}$ (`docs/36`, Appendix A.6). With the published constant block the values are 0.535 (open label) and 0.363 (Hybrid, $t_{1/2} = 0$). The schedule of the open-label design was not stated in the sources; the equally spaced 2.5-week schedule reproduces all three `docs/36` values, which is the evidence for it.

9. Line 2604. `docs/32`, Section 5.2, summarizes this as 'roughly $+0.02$ to $+0.03$'; the table gives $+0.004$ (Hybrid) to $+0.028$ (CO) without carryover and up to $+0.042$ (OL+BDC) at $t_{1/2} = 1$.

10. Line 2647. At $\rho_{cs} = 0.8$ compound symmetry with decaying cross-factor entries is not positive definite in any design (smallest eigenvalues $-0.082$, $-0.056$, $-0.095$; computed here, not in either source).

11. Line 2665. `docs/34` evaluates $\rho = 0.3$, 0.5, 0.7, 0.8 and 0.9 only; on that grid the OL+BDC ceiling rises through 0.7, and the peak at 0.6 appears with the $\rho = 0.6$ row of `docs/44`.

12. Line 2699. `docs/32`, Section 5.2, also quotes a fall from $0.34$ to $0.16$ when cross-factor decay is applied without AR(1), from `docs/54` under the 2024 coupling that leaves the first visit uncoupled; that figure was not recomputed. With every visit coupled the worst cell is $0.151$ (Table tab:inve-crossed).

13. Line 2810. The OL rows at $t_{1/2} = 2$ repeat the constant value, since an all-on-drug path has no off-drug visit; the separable step rows at $t_{1/2} = 0.1$ to 2 repeat the `docs/37` '$t_{1/2} > 0$' value, which holds wherever the off-drug mean has not underflowed (Section sec:inve-cg-moments).

14. Line 2846. The pre-restatement Paper 01 (Appendix B.7) reported that for any $t_{1/2} > 0$ the published compound-symmetry implementation admits the higher ceiling; `docs/33`, Section 3.4, records that this is a property of the step rule, under which the interaction is zero at every positive half-life, so the higher ceiling carries no signal.

15. Line 3071. `docs/35`, Section 4.4, gives $0.71$ weeks for $(0.3, 0.2)$; the condition gives $\ln(7/9)/\ln 0.7 = 0.7046$, which rounds to $0.70$.

16. Line 3199. 2026-10-09: notation. This subsection wrote the eigenvalue as $\lambda_{\min}$, which collides with the carryover decay rate $\lambda$, and used $K$ both for the number of response components and for the cross-component correlation matrix; the count is now $n_c$ and $K$ is the matrix only.

17. Line 3206. `docs/31`, Section 20, states Equation (eq:invc-lmin) without conditions, and Paper 14 says only that it is 'generally' the smallest. Both conditions are needed: with $c_\times > \rho_{cs}$ the second eigenvalue of Equation (eq:invc-cs-spectrum) is smaller (at $\rho_{cs} = 0.1$, $c_1 = 0.2$, $c_\times = 0.15$, $n_c = 3$, $n = 8$ the smallest eigenvalue is 0.45, not 0.85), and with $c_1 < c_\times$ the third is (at $\rho_{cs} = 0.7$, $c_1 = 0.05$, $c_\times = 0.2$ it is 0, against 0.45 from Equation (eq:invc-lmin)); verified, block 7. With $n_c = 1$ the smallest eigenvalue is $1 - \rho_{cs}$.

18. Line 3254. `docs/31`, Section 20, and Paper 14, Appendix C.4, give the range as 0.008 to 0.013. The unrounded gains run from 0.0069 (OL+BDC, $t_{1/2} = 1$) to 0.0130 (Hybrid, $t_{1/2} = 0$), and Paper 14's own rounded table gives $0.540 - 0.533 = 0.007$ for the OL+BDC cell.

19. Line 3264. quoted; not recomputed, because the 'fixed design shape' at $n = 4$ and $n = 12$ is not specified in the source

20. Line 3318. The 0.976 factor is confirmed in Section sec:invd-phase (0.9755, configuration C, $\rho = 0.7$; verified, `check-stress-test-construct.R`, Section 5), which also shows that a random intercept with phase-specific residual variances reproduces every element of this covariance except the open-label by blinded pairs. The effect of the white-noise term on test calibration has not been measured in any source.

21. Line 3352. `docs/35`, Section 4.8, does not state $\rho$ for these figures; they reproduce at $\rho = 0.7$.

22. Line 3409. 2026-10-08: corrected from 0.494. `docs/36`, Section 6.7, and its check script, `07-factored-generator.R` in `analysis/scripts/quick-sim/cbm-ceiling/` (line 75), enter the coupling at visit 8 as $0.0625$; that visit has $t_{sd} = 4$, so graded coupling at $t_{1/2} = 0.5$ gives $2^{-8} = 0.0039$. With the source's vector the ceiling is $0.494329$, as reported; with the correct vector it is $0.490934$ (verified, `check-closed-form-extensions.R`; the same value is in `design-power.csv`). The generator check itself (closed form against full matrix, sampled against target correlations) is unaffected, since it is internally consistent for whatever vector is supplied, and the refusal of $c_{bm} = 0.6$ stands.

23. Line 3420. The factored generator and a pre-simulation ceiling check exist only in the simulation drivers. The stop default (2026-10-26) and the repair lock (2026-10-28) replace the silent repair that `docs/35`, Section 10, and the inspection above describe. Whether the separable AR(1) form is in `buildSigma()` was not verified here.

24. Line 3539. 'AR(1) alone' names two different constructs in the sources: in `docs/36` and `docs/44` (configuration B) it keeps the decaying cross-component block, and in `docs/54` it keeps the constant block. At $\rho = 0.7$, no carryover and the first visit coupled, they give 0.452 and 0.438 in OL+BDC.

25. Line 3595. 2026-10-09: notation. The drug-response time course was written $f(t)$, with $f_0$, $f_{\text{res}}$ and $f^{\ast}$; it is $h(t)$, $h_0$, $h_{\text{res}}$, $h^{\ast}$, as in `docs/44` and `docs/51`, because $f$ is the canonical absorbed share (Section sec:bp-prog). $t_{\text{in}}$ (written $\tau_{od}$) is the time into the current on-drug interval.

26. Line 3714. `docs/38`'s first draft gave $r_{\Delta B}$ without the minus sign; the sign follows from that of $\beta_{bm:D}$ and was corrected in the source on 2026-10-07. Power depends only on $|r_{\Delta B}|$.

27. Line 3751. Under the pure turnover model, onset and offset share $k_{\text{out}}$, so $h = 1$ at every on-drug visit together with slow offset is not attainable; the reduction is exact for a construct with saturated onset and anchored turnover offset, and approximate otherwise. The mapping of `docs/37`'s $(1 - \bar g_{\text{off}})$ onto $F$ is derived here, not stated in `docs/38` beyond its remark that $F$ replaces the coupling gap.

28. Line 3930. `docs/51` states the $\sqrt{R_B}$ scaling without the exact correction factor in Equation (eq:pd-reliability); the two agree to first order.

29. Line 3982. The linearity in exposure is exact for the turnover model, whose solution is linear in $h^{\ast}$, when adherence is constant within participant; with time-varying adherence $F$ becomes a participant-specific weighted exposure and the scaling is by its mean.

30. Line 4008. On the compendium's convention (`NOTATION.md` Rule 5) the bias carries a minus sign, so a positive $s_{pb}$ inflates the magnitude of a negative interaction. `docs/51` stated it without a sign until 2026-10-09 and now gives $-\chi s_{pb}$ per SD of the biomarker.

31. Line 4037. `docs/51` states only the long-$t_{sd}$ behavior; the faster initial decay and the crossing are added here.

32. Line 4202. 2026-10-08: notation. Paper 06 writes $\alpha$, $g(t)$, $b_{PB}$ and $b_{TV}$; these collide with the significance level $\alpha$, the coupling profile $g_t$ and the standardized biomarker $b_i$, and are written $\beta_0$, $s(t)$, $\Delta_{PB}$ and $\Delta_{TV}$ here.

33. Line 4267. 2026-10-08: corrected. This paragraph previously applied Paper 06's statement that 'the bias does not move the coefficient toward zero' to $\hat\beta_{bm:D}$ under contamination, which contradicted the attenuation toward zero reported just above; in Paper 06 the statement concerns $\operatorname{plim}\hat\beta_D$. A parenthetical stating that $c_{bm,PB}$ was 'constrained below 0.45 by positive-definiteness' was removed: 0.45 is in the reported grid and the current Paper 06 does not state such a constraint.

34. Line 4313. 2026-10-08: Paper 06 states that every decomposition bias at the larger $N$ is 'within one MCSE' of zero; in the stored summary three of the four lie between 1.0 and 1.4 MCSE (1.05, 1.03 and 1.32). The substantive conclusion is unaffected.

35. Line 4372. What this implies for the bias of the reported coefficient under a $PB$-coupled biomarker was not evaluated here; the sign of the coupling effect depends on the covariance construction, including any positive-definiteness repair (Section sec:ce).

36. Line 4380. `docs/24` states that the extension 'adds six fixed-effect parameters (two each for `phase`, `Dbc:phase` and `bm:Dbc:phase`)' and calls this 'derived by counting'. The count of columns is six; the count of identified parameters in any design whose open-label phase is entirely on drug is five.

37. Line 4404. The companion value '$\approx +0.6$' for the Hybrid design was not reproduced. For the 16-visit two-path design of the recovery study (`design_hybrid_full()`), pooled over visits with equal path weights, the correlation is 0.775 with binary $D$ and 0.753 with $D_{bc}$ at $t_{1/2} = 1$ (0.785 with a baseline row $D = \eta = 0$ added); for the 8-visit four-path Hybrid of Table tab:cg-paths it is 0.509 and 0.485 (0.645 with the baseline row). How Paper 06 computed its figure, at which stage and over which rows, was not located.

38. Line 4444. 2026-10-08: notation. Paper 09 writes the dropout parameters as $\beta_0, \beta_1$ and the symptom change as $\Delta_{Sx}(t)$; the superscript separates the former from regression coefficients, and $Y$ replaces the code name `Sx` (`NOTATION.md` Rule 3).

### 3.18 Tables moved from `docs/legacy/23`

Decision 8 of `docs/96` retires `docs/legacy/23-documentation-compendium.md`
and moves its unique tables to D10. The plan table of `docs/96` (line 545)
adds a condition. It says to keep the file until D10 holds Sections 8, 11
and 13 and the other lost tables. This section states what the first
version of D10 did, what we checked afterward and what D10 now carries.

**What the first version did.** It read Sections 0, 2.8, 8.1, 11.4, 11.5, 13
and 14, copied no table whole, and declared the unread sections duplicated
elsewhere or stale. That declaration was not checked.

**What we checked afterward.**

- Section 8.1 (four attempts at the mean-moderation architecture) is
  already in the compendium. CM lines 1759 to 1781 carry attempts 1 and 2
  (a loss of about 60 percent, and 0.64 falling to 0.0035). CM lines 1782
  to 1794 carry attempt 3, with the drift of 559.5 and the moderation of
  69.1 per SD (8.6 $\sigma_{BR}$). The note at CM line 1797 carries the
  correction. Section 8.2 (3.36 against 3.48 and 5.23 against 3.89) is in CM
  lines 1812 to 1814. The power tables of Section 8.3 are in
  `docs/legacy/19-mean-moderation-implementation-notes.tex`. Nothing in
  Section 8 needs to move. The first version was wrong to present attempt
  3 as something to carry.
- Section 2.8 appears nowhere else. It is copied below.
- Section 13.1 contains two dated corrections that appear only in
  `docs/legacy/23`. They are copied below. The design-property table of
  Section 13.2 does not depend on the carryover form or on the refined
  process, so our first statement that it predates them was wrong. It is
  copied below.
- Section 11.4 is a bullet list of finite-mixture families and not a
  table. Its references (Lazarsfeld and Henry 1968, Goodman 1974, Muthen and
  Shedden 1999, Nagin 1999 and 2005, Bauer and Curran 2003, Yung 1997,
  Arminger, Stein and Wittenberg 1999, DeSarbo and Cron 1988 and others)
  are not in `appG`. `NOTATION.md` does not replace the section.
- Section 11.5 states that the power loss under carryover of 40 to 60
  percent in Section 1.4 is a property of the covariance-only case and may
  not generalize. `CLAUDE.md` calls that contrast superseded, which is the
  reason to drop the number.

**Section 2.8, correction status across implementations (2026-04-16
audit).**

| Correction | `original` | `original-extended` | `tidyverse` | `simple` |
|---|---|---|---|---|
| 1. AR(1) autocorrelation | yes | yes | yes | n/a |
| 2. Exponential BM-BR decay | yes | yes | yes | n/a |
| 3. `nlme::lme` with `corCAR1` | yes | yes | yes | no (OLS) |
| 4. Scale factor removal | yes | yes | yes | n/a |
| 5. Timepoint-1 guard removal | yes | yes | yes | n/a |
| 6. Gompertz origin-passing | yes | yes | yes | partial |
| 7. Updated defaults | yes | yes | yes | partial |

Table: Status of the seven DGP corrections across the four implementations
(copied from `docs/legacy/23` Section 2.8, not checked against the code).
The `original` column may not describe the variant that E-39 identifies
as `implementations/original`. The two silent-repair dates
of 2026-10-26 and 2026-10-28 are not among the seven corrections, so they do
not change this table.

**Section 13.1, two dated corrections.**

1. Corrected 2026-10-07: with binary $D$ and $T$ visits, the within-person
   sum of squares is $T\bar D(1-\bar D) \le T/4$, so the 8-visit Hybrid
   cannot exceed 2.0. The design values quoted from `docs/17` are 0 (OL),
   about 1.5 (OL+BDC), 2.0 (CO) and about 2.9 (N-of-1, 12 visits).
2. Corrected 2026-10-08: the inflation of 15 to 25 percent for ordinary
   least squares applies to a between-participant effect. With ICC 0.3 and
   $T = 8$ the design effect is $1 + 7 \times 0.3 = 3.1$ and the realized
   size is $2\Phi(-1.96/\sqrt{3.1}) = 0.266$ (verified in the source). For
   the within-participant interaction, ordinary least squares charges the
   contrast the full residual variance, so its standard errors are
   overstated and the test is conservative. Paper 10 reports a
   standard-error ratio near 1.3 (derived in the source for a pure
   within-participant contrast with exchangeable errors).

**Section 13.2, interaction term and target across designs
(`docs/17` Table 8.1).**

| | OL | OL+BDC | CO | N-of-1 |
|---|---|---|---|---|
| Interaction term | bm times t | bm times D | bm times D | bm times D |
| Target | total improvement rate | drug-specific | drug-specific | drug-specific |
| Confounded with | PB, TV slopes | none | none | none |
| LMM information | sum bm^2 SS(t) | sum bm^2 (1.5) | sum bm^2 (2.0) | sum bm^2 (2.9) |
| Transitions | 0 | 1 | 1 | 3 |
| Autocorrelation vulnerability | low | medium | medium | low per block |
| Carryover vulnerability | none | low | low | high |

Table: Design properties from `docs/legacy/23` Section 13.2

**Section 14, code audit of 2026-04-16.** The findings are `T1`, `A1`, `C1`,
`C2`, `C5`, `C6`, `C7`, `A2`, `C3` and `C4` with a parity status. `appB`
records `T1` as resolved and `C6` and `C7` as open on 2026-10-07. We did not read the status of
the other findings. Section 3.11 gives the row.

**Not read.** We did not read Sections 1 to 7 in detail, 9, 10, 12 and 15
to 18. Section 12 is a proposal for a 2 by 2 factorial study of DGP
carryover against analysis carryover. It is not known to be duplicated.
Section 16.2 (journal targets) and Section 17 (literature) are covered or
stale according to `appB` and `appG`.

**Condition of the plan.** The plan's condition to keep the file until D10
holds Sections 8, 11 and 13 is met only in part. Sections 8, 11.5 and 13 are
now carried or shown to be redundant. Sections 1 to 7, 9, 10, 12 and 15 to 18
were not read, so the condition is not met for them. We therefore recommend
that `docs/legacy/23` stays in `docs/legacy/` under decision 9 (archive and
not delete) until a reader has checked these sections. We do not edit the
file.

### 3.19 Records of `docs/61`, `docs/70`, `docs/74`, `docs/79`, `docs/92` and `docs/95`

`docs/61` records the `c.cfct` defect (Section 3.3.1). The defect gave 0.1
where the specification requires 0.2. The cross-factor correlation at a lag
above zero was half the documented value. At lag 4 the example gives
0.02401 against 0.04802. The negative control of the builder log (Section
3.16) confirms the effect on the closed form (0.0205).

`docs/70` and `docs/74` record the parameter-set remediation. `docs/74`
gives the hosts and a benchmark of the heaviest cell. Zeus is the
reference (1.0, 2.05 s per replicate for one worker). Athena is about 0.8
(5.57 s per replicate, 8-worker block F in 8.2 minutes). The ratios for joe
(about 0.5) and julia (about 0.4) are inferred and were not run in block F.
Mercury is about 0.4 and rests on one job, job 40. The decisions D1 to D7 of
`docs/74` are not reproduced here. We did not read the decision text beyond
the summary.

`docs/95` is the cross-paper review of 2026-12-10. Its disagreement table
lists these items. The values of $\rho$ and $c_1$ differ among papers. The
ceilings differ. The analysis half-life differs. The OL+BDC power appears as
0.782, 0.852 and 0.831. Hybrid power at 1 week appears as 0.872, 0.723,
0.551 and 0.818. The labels A4b, A5 and A6 collide (Section 3.2, collision
4). We did not audit these values.

The plan (`docs/96` Section 3.2) lists numbers that must survive the
retirement of `docs/79` and `docs/92`. We carry the values that we read.
They are quoted from the sources and were not rerun.

- `docs/79` item 24 (paper 02, four-path multiple crossover, 500 trials per
  cell, baseline row, run of 2026-12-10). Null rejection rates of A1b to
  A4b range from 0.042 to 0.070. At half-life 1 week and $c_{bm}$ 0.45,
  A4b exceeds A2b by +0.004 (SE 0.007) at $N$ = 70 and by -0.002 (0.009) at
  $N$ = 35. At half-lives 0 and 0.5 week the difference ranges from -0.010
  to +0.010. In the two-path design the gain is +0.022 (SE 0.009) at $N$ =
  70 and +0.028 (0.011) at $N$ = 35, and in the Hybrid it is +0.082 (SE
  0.016). The open question is whether the four-path design replaces the
  two-path design in the main text.
- `docs/79` item 25 (response-dependent dropout, Hybrid, half-life 0.5
  week, $N$ = 35 and 70, dropout 10, 20 and 30 percent). A4b minus A2b
  ranges from -0.002 to +0.022 and A3b minus A2b from -0.004 to +0.034
  across six alternative cells. The power of A2b at $N$ = 70 falls from
  0.786 at 10 percent to 0.747 at 30 percent. Null rejection rates of A2b to
  A4b range from 0.042 to 0.070.
- `docs/79` as a whole. The 25 items answer comments of two collaborators.
  Paper 02 now uses only the baseline-row analyses A0b to A4b. We did not
  read the other items.
- `docs/92` item 21. The grid {0, 0.2, 0.5, 1, 2} weeks is presented as the
  range of interest, with 0.2 week kept for contrast. The 0.1-week values
  were dropped from Tables 4 and 5 and the planning grid. The closed-form
  power is the same at 0.1 and 0.2 week. The sample sizes for the gradual
  rule at 1 and 2 weeks are provisional until item 22 is settled.
- `docs/92` item 22 (decision 4 context). At every on-drug visit the
  correlation applies at full strength and off drug it fades with the
  carryover. The response is labeled 'decided, tables in preparation'. We do
  not state which rule is final.
- `docs/92` item 19 appears as erratum E-27.

## 4. Limitations

Ten limitations apply to the registers.

1. The trace table copies the appendices of the drafts. We did not open the
   output files. A wrong path in a draft is a wrong path here. The D7
   Study B path and the D9 CSP 563 paths were completed from referee
   reports. Where two drafts disagree, Section 3.1.2 lists both.
2. D2 has no trace appendix. Its nine rows rest on captions and Section 11
   of D2. D3 lacks a table-number column in its own trace. D7 traces per
   number. The grouping into rows is ours. D1 has a trace appendix that we
   did not merge, because the scope of this document is D2 to D9.
3. The errata come from the referee reports, the compendium notes and the
   corrections of D2. Entries marked 'inspected' were checked by grep or by
   reading the cited line. Entries E-10, E-13, E-15, E-17, E-21 to E-32 and
   E-35 were not checked against the numbered whitepaper text and are
   relayed. We read the referee reports for D4 to D9 only in part.
4. The CR register is summarized from its status groups. We did not read the
   Phase 1 log or the conflict text of the 41 rows of group 5.1.
5. The clean text of the notes is mechanical. The conversion of LaTeX markup
   may leave a label or a symbol in a form that differs from the PDF.
6. The parameter-set status of the stored runs rests on the listing of
   `docs/70` Section 4. No draft audited it.
7. Of `docs/legacy/23`, Sections 1 to 7 in detail, 9, 10, 12 and 15 to 18
   were not read. Of `appI`, we read the tables and text of Sections 0 to 6
   and only the openings of Sections 7 to 11.
8. Several drafts depend on decision 4 without saying so. D5 states that
   decisions 4, 5, 7 and 10 do not bear on it, but its closed forms R1 and
   R6 use the decayed mean-moderation rule (Rule 1). D3 shows that Rule 2
   lowers the Hybrid mean-shift power from 0.272 to 0.170 at 2 weeks. The
   Rule 1 values of D2, D6, D7 and D8 also depend on decision 4. The
   cross-document audit asks for a scope sentence in each draft and not for
   a change of number (OI-10).
9. D7 leans toward one side of decision 5. It says that a sample-size plan
   for F1 should use the mean deficit of about 12.5% and not the 29%. The
   value 12.5% is the T5 mean. The T2 mean is 12.3% and the stored T1 mean is
   16.9%. D6 gives the neutral range of 12% to 17% typical and 29% at the
   worst stored cell. This document does not take a side.
10. D9 reports the F1 cost as 29% of the power of S at the reference cell and
   9% to 30% in regime T5 (stored). It omits the rerun figure of 11% (0.448
   against 0.504) that D6 and D7 give from `docs/47`. A reader of D9 alone
   sees only the stored side of decision 5.

The registers do not settle decisions 4, 5, 7 or 10. Each is stated with
both sides in Section 3.6.

## 5. Mathematical annex

D10 contains no derivation. Two derived values appear.

1. The recall check of the systematic search is 7 of 12, and recall for the
   research question is unmeasured (Section 3.15).
2. The sum of the conflict-register groups is 41 + 4 + 1 + 1 + 3 + 1 + 1 + 2
   + 1 + 1 = 56 (Section 3.12).

## 6. Reproduce

D10 has no simulation. Three items were computed.

1. The extraction of the compendium notes. The script is
   `analysis/scripts/whitepaper-checks/d10-extract-notes.py`. Run it from the
   repository root. It reads `analysis/report/compendium-mathematics.tex`,
   finds each `\note{` and matches braces. It reports 150 notes, 45 that
   begin with a date, 38 in lines 2138 to 4480 and 12 of the 38 that contain
   a date. The option `--clean` prints the clean text of Section 3.17.1. The
   copy in the repository merges three scratch scripts and uses relative
   paths. A maintainer can also list the line of each note with the
   following command.

```bash
grep -n '\\note{' analysis/report/compendium-mathematics.tex | head -200
```

2. The classification of the rows of Section 3.1. The script
   `analysis/scripts/whitepaper-checks/d10-count-trace-rows.py` reads the
   table, treats a run cell without a
   job number, date, seed or commit as lacking an identifier, and flags the
   simulation outputs by the regime cell. It gives 98 rows, 58 without an
   identifier and 29 simulation outputs. The flag for a simulation output
   follows the regime wording and was checked by hand.
3. The notation lint and the dash check.

```bash
perl tools/notation-lint.pl docs/d10-registers-and-record.md
grep -c $'\xe2\x80\x94' docs/d10-registers-and-record.md
```

## 7. Closing points

1. Quote a number from D2 to D9 only through its row in Section 3.1. Fifty-eight
   of the 98 rows have no job number, date, seed or commit, and 29 of those
   report simulation outputs. A bare job number is ambiguous, because the
   hosts number their jobs separately.
2. Treat the stored stress-test numbers as T1 to T4 results at a 0.5-week
   analysis half-life. The recommended analysis is F1 at 0.2 week. Decision 6
   (decided) says that the stored 0.5-week runs are not carried as results and
   asks for a rerun at the policy grid. How decision 5 relates to it is for the
   project lead.
3. Resolve decisions 4 and 10 together, because decision 4 fixes the coupling
   rule that D4 reports under decision 10. Decisions 5 and 7 are separate
   questions. Section 3.6 states both sides of each and the evidence that
   would bear on it.
4. Correct the source files for the CSP 563 ratio (E-02), the 'decaying
   factor costs little' wording (E-03) and `series/ch03` (E-40). Each error
   propagates to numbers in D3, D5 or D2.
5. Keep `docs/legacy/23` in `docs/legacy/` until its unread sections are
   checked (Section 3.18).

## Appendix: Number trace for D10

D10 contains few numbers of its own. The table lists them.

| Number | Where | Source | Script | Output | Run id | Regime |
|---|---|---|---|---|---|---|
| 150 notes, 45 begin with a date, 38 in range, 12 of 38 contain a date, 9 begin with one | §3.17 | `compendium-mathematics.tex` | `analysis/scripts/whitepaper-checks/d10-extract-notes.py` | console | reproduced 2026-12-12 | inspected, script |
| 98 trace rows, 58 without run id, 29 simulation outputs | §3.1 | drafts D2 to D9 | `analysis/scripts/whitepaper-checks/d10-count-trace-rows.py` | console | reproduced 2026-12-12 | derived from the table of this document |
| 59 open items, 35 errata | §3.6, §3.8 | this document | none | none | none | derived |
| 56 conflicts, 39 gaps | §3.12, §3.13 | `docs/59` §5, §8 | none | none | none | inspected |
| 7 of 12 known items, 1 of 11, 674 and 2,024 records | §3.15 | `docs/81` §6D | not stated | not stated | search of 2026-12-03 | inspected, quoted |
| builder checks | §3.16 | `docs/81` §6I, 6K to 6N | `CCS/` and `01`, `30`, `04` | not stated | not stated | inspected, quoted |
| parameter sets | §3.3 | `docs/70` §2, §4 | none | none | none | inspected |
| 0.37 to 0.43, 0.372 to 0.431, 0.368 to 0.428 | E-02 | D9, D5 referee | scratch `d09-check.R` | console | not recorded | quoted, reproduced by D9 and the D5 referee |
| 0.4801, 0.5182 | E-04 | D4 | scratch `d04-ledger-check.R` | console | 2026-12-12 | reproduced by D4 |
| closed-form powers 0.721 to 0.278 and 0.427 to 0.110 | OI-02 | D4, `docs/92` | `CCS/89-gradual-onset-tables.R` | `table1-gradual.csv` | files dated 2026-12-10 | quoted |
| 0.126, 0.078, 0.076, 0.019, 0.032 | OI-15, C-04 | D2, D3 | not stated | not stated | not stated | quoted, conflict |
| `docs/79` items 24 and 25 values | §3.19 | `docs/79` | not stated | not stated | run of 2026-12-10 | quoted |

Table: Number trace for D10

*pmsimstats team*
