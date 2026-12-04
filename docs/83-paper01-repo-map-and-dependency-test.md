# Paper 01 Submission Repository: Table and Figure Map and Dependency Test
*2026-12-04 10:50 PST*

Author: pmsimstats team

## 1. Purpose

The Statistics in Medicine data and code policy (`docs/82`, section 0)
expects the code and data behind a paper to be archived publicly. This
note records (a) which script and stored output produce each table and
figure of the refactored paper 01 (`report.Rmd`, commit b92c84457), and
(b) a test of the proposed file list in a scratch directory that
contained only those files.

## 2. Table and figure map

Manuscript numbers are typed into `report.Rmd` by hand. The tables
below say where each one comes from. Rows marked 'inferred' were
matched by content (for example the stored CSV columns and values),
not by tracing the text to the file.

### 2.1 Figures

| Figure | Section | Script | Stored inputs |
|---|---|---|---|
| 1 power and bias against half-life | 4.2 | 43 | `int-closed-form.csv`, `int-targets.csv`, `int-monte-carlo.csv` |
| 2 Hendrickson Figure 4B layout (N = 70) | 4.2 | 43 | `fig4b-graded-cbm0.25-reps250.csv` (panels A and B, written by `hendrickson-problems/15`), `fig4b-g10-cbm0.25.csv` (panel C, written by `19`) |
| 3 treatment-effect bias by parts | 4.3 | 43 | `te-closed-form.csv` |
| 4 N for 80% power | 5.3 | 43 | `planning-n80-illustration.csv` |
| 5 power by N, half-life, c_bm | 5.3 | 43 | computed in 43 from the closed-form moments; written to `int-power-grid-n-halflife.csv` |

Script 43 also saves an N = 35 version of Figure 2 that is not in the
paper.

### 2.2 Tables

| Table | Section | Content | Produced by | Status |
|---|---|---|---|---|
| 1 | 4.2 | Interaction power and bias by rule and design | 30 (`int-closed-form.csv`), 37 (`int-targets.csv`) | inferred |
| 2 | 4.3 | Treatment-effect bias by design and half-life | 30 (`te-closed-form.csv`) | inferred |
| 3 | 4.8 | Summary of failure modes | none (text) | not data |
| 4 | 5.3 | N for 80% power | 41 (`planning-n80-illustration.csv`) | inferred |
| 5 | 5.4 | Contrast expected value and carryover share, Hybrid | 30 (`te-closed-form.csv`) | inferred |
| 6 | 6.1 | Reporting checklist | none (text) | not data |
| 7 | 2.8 | Carryover forms of the reviewed studies | Zotero library, literature review | not data |

### 2.3 Numbers in the prose

- The independent check in section 4.2 (published code, power 0.668
  without carryover and about 0.05 to 0.13 under the constant rule)
  comes from `hendrickson-problems/14` and its stored output
  `graded-patch-reps500.csv`, and from the 4,000-replicate reruns in
  `old01-comparison/` (script 40).
- The comparison with the old paper's cells (docs/81 Section 6N) is
  script 40 with `old01-comparison/` and the stored 04 summaries.
- The numerical checks of the section 3.7 formulas are script 42.
- Builder agreement with the original construct, the package, and
  paper 02's core is scripts 32 to 36, 38, and 39.
- Null rejection rates (0.016, 0.032, 0.356, 0.165) are in the
  treatment-effect Monte Carlo (`te-monte-carlo.csv`); inferred, not
  traced.
- The repair count (20 of 54 matrices) comes from the archived paper
  and `hendrickson-problems/11`; it was not rerun for the refactor.

## 3. Dependency test

### 3.1 Method

A scratch directory held only the proposed files, in the same relative
paths: 15 scripts under `analysis/scripts/quick-sim/`, the stored
inputs that no listed script writes, `R/utilities.R`,
`R/buildtrialdesign.R`, `R/generateData.R`, `data/extracted_bp.rda`,
`data/extracted_rp.rda`, `implementations/tidyverse/R/functions.R`, and
paper 02's `simulation-core.R`. Each script was run from that
directory with `Rscript`. Monte Carlo was reduced (script 30 with
`--mc-reps 50 --lmer-reps 5`; script 40 with `--items 2 --reps 4`), so
the Monte Carlo columns differ from the stored values by design.

### 3.2 Results (verified: the scripts were run)

| Script | Result |
|---|---|
| 30 matrix cells | ran; `int-closed-form.csv` and `te-closed-form.csv` equal the stored files (maximum absolute difference 0) |
| 37 interaction target | ran; `int-targets.csv` equals the stored file |
| 41 planning | ran; `planning-n80-illustration.csv` equals the stored file |
| 42 formula checks | all checks passed |
| 43 figures | ran; the N = 70 power check passed to 4e-16 |
| 32, 35, 36 | all checks passed (32 and 36 print 'passed'; 35 printed its comparisons, no assertion message) |
| 33, 34 | ran after `data/extracted_bp.rda` and `data/extracted_rp.rda` were added; package against builder differences 4.5e-06 (mean) and 3.1e-07 (relative covariance) |
| 38, 39 | ran with paper 02's `simulation-core.R` and the tidyverse `functions.R`; all comparisons passed |
| 40 item 2, 4 replicates | ran as a smoke test only; the comparison with the stored cells is meaningless at that size |

### 3.3 Findings

1. `01-e9-closed-form.R` does not run as a whole script. It stops with
   `unused arguments (lambda, decay)` in the builder's `link_profile`.
   The likely cause is that its main body predates the builder's current
   interface (inferred; the cause was not traced). Scripts 30,
   37, 41, 42, and 43 do not run `01` as a script; they evaluate named
   definitions from it, and those work. The repository should either
   repair `01` or split the needed definitions into a library file.
2. Two package data files are needed by checks 33, 34, 38, and 39:
   `data/extracted_bp.rda` and `data/extracted_rp.rda` (4 KB each).
3. The check scripts 38 and 39, and the panel C input behind Figure 2,
   depend on paper 02's `simulation-core.R` and on the tidyverse
   collection's `functions.R`. A paper 01 repository that includes
   them carries code from outside paper 01.
4. The stored `power-sim` folder is 33 MB, but only the two summary
   files `power-summary-reps500.csv` and
   `power-summary-reps500-anchored.csv` are read by the listed scripts.
5. The closed-form outputs reproduce exactly from a clean directory,
   which supports shipping the stored CSVs.

### 3.4 Not tested

- `hendrickson-problems/14` and `15`, which run the original code at
  commit 58b32a9. They need the fetched sources and a GitHub login.
- `19-g9-planning-and-fig4b.R`, which writes the panel C input. It is
  expensive and was not run; its stored CSV was used as an input.
- Full-size Monte Carlo (5,000 replicates in script 30; the 4,000
  replicate reruns in script 40).
- The stored 04 summary reproducing on this host, which is a known
  open problem (docs/81, Section 6N).
- Whether the license of the original code permits redistributing the
  fetched files or the patched generator.
- Anything on a machine other than this one; the test used the same R
  library and the same BLAS as the original runs.

## 4. Proposed repository contents

Include the 15 scripts tested, the stored inputs listed above, the
three package files and two `.rda` files, the two files from outside
paper 01 if the checks 38, 39 and panel C provenance are kept, and the
fetch script for the original. Leave out the earlier numbered scripts,
the other papers, `docs/`, `share/`, and the fetched original sources.
Add a README with the maps in section 2 and a `Makefile` with one
target per table and figure.

## 5. Related documents

- `docs/81-paper01-refactor-general-crossover-carryover.md`
- `docs/82-sim-journal-length-evidence.md`
