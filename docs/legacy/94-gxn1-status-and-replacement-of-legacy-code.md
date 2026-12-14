---
geometry: margin=1in
---

# gxn1 Status and Whether It Can Replace the Legacy Code in pmsimstats-ng
*2026-12-09 16:55 PST*

Author: pmsimstats team

## 1. Question and answer

The question is whether `gxn1` can replace all of the legacy simulation
code in this repository, and what stands in the way if it cannot.

The answer is no, not yet. gxn1 now covers the generator, the design
layer, the closed forms, the analysis ladder A0 to A4b, missing data
and the simulation runner for the Hybrid-type designs of papers 01 and
02. It cannot yet reproduce several things that live papers use: the
prognostic-biomarker terms (paper 15), the treatment-main-effect engine
(papers 04 and 05), and the selection-aware bootstrap interval of paper
02. Patient slope variance, random slopes, measurement error and the
F-family and GEE analyses are in paper 02's driver but not in its
manuscript (section 6), so they do not block the paper itself. Two other families (latent-class models, paper 03;
the machinery papers 13 and 14) are not replaceable by a simulator at
all. The detail is in sections 4 to 7.

## 2. Evidence labels and limits

- **Inspected:** the source, tests and documents were read.
- **Run:** the code was executed and the output observed. The only run
  behind this note is the gxn1 suite of earlier today (754 checks, no
  failure). It was not rerun for this note.
- **Grep:** a count came from searching file text for a path or a
  name. A script that reaches legacy code only through another script
  is not counted, so the dependency counts in section 4 are lower
  bounds.
- **Estimate:** an effort figure is our judgment and was not measured.

We did not read the papers' drivers end to end. Where a paper's status
says 'not assessed', the replaceability is a conclusion from file
names and imports, and it may change on reading the script.

## 3. State of gxn1

Section 7.9 of `docs/84` gives the full account. In short:

- 17 files in `R/` (3,399 lines), 70 exports, 31 test files, base R
  with `stats` as the only import. The remote is private
  (`github.com/rgt47/gxn1`), and the branch matches `origin/main` at
  commit 0198ed0, apart from the uncommitted covariance-form work of
  `docs/91`.
- Built: `sigma_spec()` and the builder (covariance, mean and combined
  moderation, graded and step links, anchored and recursive
  carryover, exponential, linear and Weibull decay through
  `decay_weibull(k)`), `design()` and its constructors, `estimand()`
  and `closed_form()` (interaction, treatment effect, on-drug target,
  between-arm), `analysis_model()` with engines `nlme`, `glmmTMB` and
  `mmrm` and CR2 inference, the half-life rules, the row rules,
  `missing_spec()` with weights and a study layer, `progression()`,
  `simulate()`, `simulate_multi()` and `simulate_grid()`.
- A correction to earlier notes: a named Weibull decay does exist
  (`decay_weibull(k)` in `R/processes.R`, tested in
  `test-extended-forms.R`). Its formula equals the one in the
  tidyverse `carryover_decay()` (inspected, by reading both). We did
  not test the two against each other. Whether paper 02's Weibull
  cells used the anchored or the recursive form is still unverified.
- Not built: see section 5.

## 4. What the legacy code is, and who uses it

Sizes are `wc -l` of the R files on 2026-12-09. Counts of scripts are
by grep (section 2).

| Component | Lines | Role | Scripts that name it |
|---|---|---|---|
| `implementations/original` | 1,563 | frozen published process; the oracle | 2 |
| `implementations/original-extended` | 1,676 | data.table, both architectures | 3 |
| `implementations/tidyverse` | 1,288 | tidyverse, both architectures | about 70, mostly paper 02 |
| `implementations/simple` | 3,054 with the package | base-R sandbox | 3 |
| `implementations/nof1power` | 3,371 | vendored package for papers 04 and 05 | 12 |
| package `R/` (`pmsimstats`) | 2,477 | refined process, top level | about 30, by function name |
| `simulation-core.R` | 1,903 | paper 02's driver core, built on tidyverse | about 90 scripts and 3 reports |
| script 31, general builder | 492 | paper 01 framework, now in gxn1 | 12 |

Notes.

1. `simulation-core.R` is the largest dependency, not the five
   collections. It holds the design sets, the long-data preparation,
   the model fits and every `simulate_cell_*` variant. It is used by
   the carryover-sensitivity scripts, and by scripts of papers 03, 06,
   09, 11, 12 and 15 (grep).
2. The package count under `R/` combines scripts that call
   `buildSigma(` or source `R/generateData` and similar. It includes
   papers 03, 06 and 07 (grep).
3. gxn1 itself is named by 15 quick-sim scripts, 6 carryover-sensitivity
   scripts, and papers 01, 02 and 16 (grep).

## 5. Capability map: what legacy code does that gxn1 lacks

| Capability | Legacy source | In gxn1 | Evidence |
|---|---|---|---|
| Covariance, mean and combined moderation | tidyverse, package, builder | built | inspected; run |
| Graded and step links, anchored carryover | builder, tidyverse | built | tested |
| Weibull and linear decay | tidyverse | built | tested |
| Hybrid, CO, 2-cycle, OL+BDC, OL, parallel, alternating designs | `build_design_set()` | built | tested (exact) |
| Closed forms for the interaction and treatment effect | script 01 | built | run (576 stored cells) |
| Analysis ladder A0 to A4b, A4c, A5s | `fit_spec`, `fit_spec_s7` | built | parity on 3 trials; not on the 47,000-trial cells |
| CR2 with Satterthwaite | `fit_cr2` | built, `nlme` only | tested |
| Half-life selection by AIC | `select_half_life_aic` | built | tested |
| Missingness: three paper 02 mechanisms, Hendrickson forms, block-dependent | `apply_dropout`, `censor_data` | built | run (validation note) |
| Inverse-probability weights | paper 02 extension code | built | run |
| Several analyses per draw | `fit_all_specs` | `simulate_multi()` | tested |
| Gompertz, Emax, Weibull, state, dose ramp | `compute_means` | built | tested |
| Patient slope variance | `simulate_cell` | not built | grep: no `sd_slope` |
| Prognostic links of the biomarker to TV and PB | package, simulation-core | removed on 2026-12-06 | commit d01a70e |
| Per-process amplitude scale (`tv_mult`) | script 58 | not built | grep |
| Measurement error as a separate term | not in old code | not built | planned, W2 |
| Generated baseline visit, noise-free BL as a field | `prepare_long_data` | not built; baseline row supplied by the generator | inspected |
| Random slope | `fit_g9_random` | refused | inspected |
| F-family: bootstrap-calibrated F1A0B, F1 with `De` | `boot_stat_f1a0`, `fit_f_family` | not built | grep |
| GEE with a working covariance | `fit_gee_md` | not built | grep |
| Treatment main-effect analyses of paper 04 | `nof1power` | treatment estimand and contrast only | inspected |
| Latent-class and mixture models | paper 03 scripts | not in scope | inspected |
| Old function names (`buildSigma`, `generateData`) | package | no wrappers | inspected |
| Draw-for-draw reproduction of stored runs | all | impossible across implementations | `docs/84` section 5 |

The last row matters. Moving a paper to gxn1 will not return the same
random draws, so stored tables agree only to Monte Carlo error. Level 5
of the parity plan was built for that case. It covers the Hybrid design
at `c_bm` 0.25 only.

## 6. Paper by paper

'Replaceable now' means that every dependency of the paper's analysis
is in the left-hand column of section 5 marked built. It does not
mean that the migration is done.

| Paper | Legacy dependency (grep) | Replaceable now | What blocks it |
|---|---|---|---|
| 01 | builder (script 31), `04`, closed-form scripts | largely done: matrix cells, E9 and figures migrated | scripts 06 to 11, 17, 24 of the closed-form directory; the covariance-form rule needs a parity test; Monte Carlo of script 30 |
| 02 | `simulation-core.R` (62 scripts) | mostly: the ladder, the baseline row, dropout, the natural-history amplitude and the extension studies | the selection-aware bootstrap interval (script 52); the generated-baseline check needs a baseline-visit field; the stored 47,000-trial parity. The manuscript does not report slope variance, random slopes, F-family methods, GEE (cited as literature only), measurement error or prognostic cells (referred to paper 15) |
| 03 | simulation-core, package, tidyverse | no | latent-class fitting; the generator is secondary |
| 04 | `nof1power` | no | its own linear DGP and main-effect analyses; not assessed |
| 05 | `nof1power` | no | same as 04, plus the design comparators |
| 06 | simulation-core, package | not assessed | three-component decomposition scripts |
| 07 | `simple`, package | likely, after a check | response-curve families need the progression options; not verified |
| 08 | `simple`, simulation-core | likely, after a check | the test-procedure comparisons; not verified |
| 09 | simulation-core, cr2-olbdc scripts | likely | missing data is built; the by-design dropout scripts were not read |
| 10 | carryover-sensitivity scripts | as paper 02 | same blockers as paper 02 |
| 11 | dgp-combined, simulation-core | partly | the combined moderation exists; boundary cells need a rerun |
| 12 | dgp-combined, simulation-core | partly | closed-form efficiency scripts not assessed |
| 13, 14 | original, original-extended, tidyverse, nof1power | no | these papers document the old machinery; a replacement changes the papers |
| 15 | tidyverse, simulation-core | no | the prognostic terms were removed from gxn1 |
| 16 | gxn1 | yes | none found |

## 7. Component by component

1. **`original`: keep.** It is the frozen oracle for the published
   process and for the parity tests (`docs/84`, non-goals). It does not
   need to be replaced.
2. **`original-extended`: can be retired first.** Only three scripts
   name it (the parity script, one paper 02 script and one
   two-component script). Retiring it needs those three moved, and the
   parity pair `original-extended` against `tidyverse` either rerun
   against gxn1 or archived with its baseline.
3. **Package `R/`: replaceable for papers 01 and 16.** It remains the
   `buildSigma()`/`generateData()` interface that papers 03, 06 and 07
   call. Replacing it needs the thin wrappers of phase 3, which are
   not built.
4. **`tidyverse`: blocked by `simulation-core.R`.** The collection
   itself is small. Its users are the paper 02 driver and the 56 scripts
   that source it. It can be retired only after the driver is.
5. **`simulation-core.R`: the main task.** About 1,900 lines and three
   groups of content. The first (design sets, long data, the ladder,
   dropout, CR2, AIC half-life) is built in gxn1. The second (F-family
   bootstrap, GEE, random slope, G10, referee variants) is not built.
   Paper 02's manuscript does not report it, apart from the
   selection-aware interval of script 52. It serves earlier referee
   and evaluation work (`docs/57`, `docs/64`). The third (prognostic
   and slope terms, the stored parameter sets) needs the generator
   terms of section 5, and the manuscript uses them only through
   paper 15.
6. **`nof1power`: separate.** It is a vendored package for the
   main-effect comparison of paper 04. gxn1 has a treatment estimand
   with closed form, but not the linear DGP, the analysis methods or
   the paper's sensitivity machinery. We have not assessed how much of
   it a gxn1 study could express. It should be evaluated as its own
   question, with paper 04's authors' decision on scope (`docs/84`,
   decision 4: the main effect follows the first release).
7. **`simple`: probably replaceable.** It serves papers 07 and 08. We
   expect gxn1's `progression()` and design layer to express it, but
   we did not test this.

## 8. What would have to happen, in order

Effort is our estimate and is not measured.

1. **Close the generator gaps (W2 of the parameterization plan).** Add
   the baseline field (paper 02 needs it) and the amplitude scale
   (paper 02's natural-history study uses it). Patient slope variance
   and measurement error matter only if a later paper uses them. Decide the prognostic terms (section 9). Each
   needs a deterministic matrix check against the old code, then a
   rejection-rate check. About one to two weeks.
2. **Port the paper 02 methods.** The selection-aware bootstrap
   interval first, since the manuscript reports it. The F-family, GEE,
   random slope and G10 only if their evaluations are to be reproduced
   (`docs/57`, `docs/64`), each checked against stored cells. About
   one week for the interval, two more for the rest. The bootstrap is
   the expensive part to run.
3. **Wrappers and the remaining paper 01 scripts.** Thin wrappers for
   `buildSigma()`, `generateData()` and `generateSimulatedResults()`,
   and the scripts listed in `docs/84` section 7.3. About one week.
4. **Migrate paper 02's driver** (phase 4), only after paper 02 is
   resubmitted, as decided. The check is scripts 38 and 39 on gxn1 code.
5. **Retire `original-extended`, then `tidyverse` and `simple`**
   (phase 5), after an import inventory.
6. **Decide `nof1power`** separately, and leave papers 03, 13 and 14
   on their own code or rewrite them.

The sequence puts every change to a stored result after the two
resubmissions. That is deliberate. A paper under review should not
change its generating code (`docs/84` section 8).

## 9. Decisions needed

1. **Prognostic terms.** They were removed from gxn1 on 2026-12-06,
   and paper 15 and paper 02's prognostic cells rely on them. Either
   restore them in the DGP specification (with the feasibility
   refusal of `docs/65`), or declare that paper 15 stays on the old
   code.
2. **Scope of 'all'.** We suggest that the goal be: every paper whose
   claim is about a simulated trial runs on gxn1 or on the frozen
   oracle. Papers 03, 13 and 14 would be outside it.
3. **`nof1power`.** Keep as a vendored dependency of papers 04 and
   05, or port.
4. **Timing.** Whether any migration starts before the paper 01 and 02
   resubmissions. We recommend not.

## 10. Not checked

- The drivers of papers 03 to 15 were not read; sections 6 and 7 rest
  on imports and file names.
- Indirect dependencies (a script that sources a script that sources
  the core) were not traced.
- The Weibull formula was compared by reading, not by a test.
- `R CMD check` for gxn1 was not run.
- Effort estimates have no basis beyond judgment.

## 11. Related documents

- `docs/84-new-generation-code-design-plan.md` (plan and state)
- `docs/85-design-framework-whitepaper.md` (design layer)
- `docs/83-paper01-repo-map-and-dependency-test.md`
- `docs/91-gradual-onset-of-the-biomarker-interaction.md`
- gxn1: `docs/plan-parameterization-2026-12-06.md`
