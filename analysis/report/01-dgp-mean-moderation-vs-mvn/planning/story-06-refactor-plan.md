---
linestretch: 1.2
geometry: 'left=0.5in,right=2in,top=1in,bottom=1in'
---

# Paper 01 story discussion, part 6: the agreed story and the refactor plan
*2026-12-14 17:14 PST*

Sixth in the series. Part 6 records the decisions taken since part 5,
states the agreed story, and sets out the plan to refactor `draft.Rmd`
and then `report.Rmd`. Items marked 'default' in Section 8 are proposed
and stand unless the author overrides them.

## 1. Decisions recorded since part 5

- **Default coupling rule.** `cov_gradual` (link rule `'trajectory'`):
  the biomarker-response correlation is proportional to the
  drug-response mean, rising with time on drug and falling with the
  carryover. Implemented as the default of `spec_construct()` and
  `spec_hendrickson()` in gxn1 (commit `ee728c4`, pushed).
- **Scale of $c_{bm}$.** Matched on the average on-drug correlation,
  not the peak, so that rules are compared at equal average moderation.
  Not yet implemented.
- **Step rule.** In the ablation as one option among several, described
  by what it does, with no attribution to any source.
- **Hendrickson et al.** (revised 2026-12-14). Cited only as a
  reference, like any other paper: for example, as a source of the
  latent-component decomposition and of parameter values. The paper
  has no 'original' against 'extended' DGP contrast, no 'published
  process' as a named comparator, and no section built around their
  code. This replaces the earlier decision to attribute the step rule
  to commit `58b32a9`.
- **Naming.** 'The refined process' is redefined to use `cov_gradual`;
  graded coupling becomes an ablation setting.
- **Code base.** gxn1 only (recorded in the repo CLAUDE.md, commit
  `ccb748edf`).
- **`report.Rmd`.** Copied from athena (dated 2026-12-14 08:17,
  untracked there and here).
- **Closed forms as a named contribution** (added 2026-12-14). They get
  their own section between the DGP and the results, are listed among
  the contributions in the Introduction, and are stated as a result in
  the Abstract. A literature check of their novelty is under way (part
  7); the novelty claim is written only after it.

## 2. The agreed story

**One sentence.** Simulations of crossover-type and N-of-1 trials
should use a data-generating process that encodes what is known about
the drug, the population, and the design, and that is gated so that it
cannot produce an invalid or ill-conditioned covariance; paper 01
presents such a process, applicable across designs and estimands, and
shows by switching off one element at a time how each element changes
what a simulation reports.

**The parts of the argument.**

1. A simulation shows only what its DGP allows. The usual DGP in
   statistical papers is an observed-response normal model with a stock
   covariance and carryover as a term in the mean.
2. The refined process builds the response from latent components (drug
   response, placebo response, time-varying), each with its own clock.
   The partition adds no information about the observed data by
   itself; its value is that every parameter is tied to a mechanism a
   planner can justify from background knowledge or label as an
   assumption and vary.
3. Its modeling choices encode that knowledge: anchored carryover,
   separable serial correlation, and a biomarker-response correlation
   that follows the drug's own time course (`cov_gradual`).
4. Its gates refuse what it cannot represent: a stop on a
   non-positive-definite matrix, a closed-form feasibility bound on
   $c_{bm}$, and the pre-exposure guard.
5. Closed forms make the consequences of each element exact and
   explainable: the moments and power of the paired contrast, the
   dependence of interaction power on the correlation profile only
   through its on-minus-off gap, the absence of the half-life from the
   variance, the decomposition of treatment-effect bias, and the
   feasibility bound. They are a named contribution.
6. Evidence: an ablation against the conventional DGP and against
   single-element alternatives (step and graded rules, compounding
   carryover, compound symmetry), for two estimands (the interaction
   and the treatment effect) and three designs.
7. Implications: what a simulation report should state; worked
   illustrations with literature parameter values [@hendrickson2020]
   and with a prazosin
   calibration.

No failure or fix framing. Hendrickson et al. appear only as a
citation, like any other paper in the literature; the comparator is
the conventional DGP, not any one published process.

## 3. What the two files are (inspected 2026-12-14)

| | `draft.Rmd` | `report.Rmd` |
|---|---|---|
| Form | Prose | Bullet-point outline |
| Lines | 933 | 1,843 |
| Sections | Identical headings | Identical headings |
| Data reads | 4 | 4 |
| Failure/fix vocabulary (grep) | 44 matches | 52 matches |
| `wang2019` for the placebo paper | Fixed (`wang2019placebo`) | Not fixed (line 146) |

Both carry the 'Assembled working draft' banner. Most numbers are typed
into the text, so a rerun means editing numbers by hand. A full
section-by-section diff of the two files has not been done.

## 4. Phase 0: code and numbers (before final numbers enter the text)

1. **Average-matched scale in gxn1.** Add a new normalization option
   for the trajectory rule; do not redefine `'trajectory'`, whose tests
   assert a peak equal to $c_{bm}$. Define the matching so that the
   allocation-weighted average of $g_t$ over on-drug visits equals 1;
   the on-drug target is then $-c_{bm}\sigma_{BR}/\sigma_B$ ($-0.130$ at
   $c_{bm} = 0.25$) for every rule in the ablation. Tests for the new
   option.
1a. **Closed form against Monte Carlo for `cov_gradual`.** Checked
   2026-12-14 (peak scaling, Hybrid, CS and separable, half-lives 0.5
   and 1, 4,000 replicates): all means and powers within 2 Monte Carlo
   standard errors, standard deviations within 1.1%. Add a
   `cov_gradual` case, and one for the average-matched option, to
   gxn1's `test-closed-form-mc.R`.
2. **Feasibility first.** Matching raises the peak above $c_{bm}$ (on
   Hybrid path 1 by about a third). Run `coupling_ceiling()` for every
   construct, design, and half-life cell before any rerun; report
   cells that are infeasible.
3. **PD check on.** Script 89 runs with `stop_on_nonpd = FALSE`.
   Establish why; reruns for the paper keep the stop on.
4. **Conventional baseline.** Confirm gxn1 can express an
   observed-response model with a stock covariance and carryover in the
   mean; add a preset if not.
5. **Inventory.** List every table and figure of `draft.Rmd` with its
   generating script; flag any not produced by gxn1.
6. **Reruns.** Ablation tables (interaction and treatment effect, three
   designs, half-life grid 0, 0.2, 0.5, 1, 2) under the refined process
   and each single-element alternative; sample sizes for the worked
   illustrations.

## 5. Phase 1: refactor `draft.Rmd` (structure and prose)

Proposed structure, mapped from the current one.

| New section | Content | From current |
|---|---|---|
| Abstract | Rewritten around the story | Abstract |
| 1 Introduction | Simulation planning; DGP carries the result; the message; contributions | 1, 1.1 (condensed) |
| 2.1 Aims | ADEMP form | 2.1 |
| 2.2 Components and clocks | Latent partition as a way to encode knowledge; identifiability caveat | 2.2, 2.2.1 |
| 2.3 Carryover | Anchored carryover; re-exposure assumption | 2.2.2 |
| 2.4 Dependence between visits | Separable AR(1) | 2.2.3 |
| 2.5 The effect modifier | `cov_gradual` with average-matched $c_{bm}$; graded and step as alternatives; mean shift | 2.2.4 |
| 2.6 Gates | PD stop, feasibility bound, eigenvalue floor (if adopted), pre-exposure guard | 2.2.5, 3.5 |
| 2.7 The design as input | | 2.2.6 |
| 2.8 Special cases | Conventional DGP as a special case of the builder; other published DGPs cited, none singled out | 2.2.7, 2.2.8 |
| 2.9 Software | gxn1 at a cited commit | 2.2.9, 2.7 |
| 2.10 Glossary | Includes 'gate'; no 'coupling' in prose | 2.2.10 |
| 3 Estimands, estimators, settings, performance | | 2.3, 2.4.2, 2.5, 2.6 |
| 3a Closed-form operating characteristics (named contribution) | Moments and slope of the paired contrast; the gap result $\bar g_{\text{on}} - \bar g_{\text{off}}$; half-life absent from the variance; exact path power and pooled power; treatment-effect power, size distortion, and bias decomposition; feasibility bound; parallel-group forms; verification against Monte Carlo; limits (paired contrast only, normality, pooled approximation) | 2.2.5, 2.4.1, 3.1; long algebra to supplement S5 |
| 4.1 What each element determines | Ablation table | 3.1, 3.7 |
| 4.2 The interaction | | 3.2 |
| 4.3 The treatment effect and design symmetry | | 3.3 |
| 4.4 Serial correlation and the feasible region | | 3.4, 3.5 |
| 4.5 The mixed-model arm | | 3.6 |
| 4.6 Worked illustrations | Published parameters; prazosin calibration | 3.8 |
| 5 Discussion | What the results show; implications; reporting checklist; limits; uncovered forms; conclusions | 4 |

Mathematics that assumes $g_t = 1$ on drug must be generalized:
the target statement of 2.3.4, the second form of the slope
($1 - \bar g_{\text{off}}$ becomes $\bar g_{\text{on}} - \bar g_{\text{off}}$),
the 'only through the gap' statement, the monotonicity derivative of
3.2 (re-derive for the trajectory rule), and the binary-profile
commentary on the schedule term of the bound (2.2.5). The formulas
themselves are general in $g_t$, as is their implementation in
`closed_form()` (inspected).

Prose steps: remove the failure/fix vocabulary (grep list: failure,
fix, repair, restored, defect, 'Unfortunately'); remove 'Corrections
made during the study' as a section (move any needed fact to software
notes); mark every number awaiting Phase 0 as `[rerun]`; follow
STYLE.md (short declarative sentences, no 'coupling', unusual terms in
the glossary); keep the '[verify]' tags until checked.

Remove the 'original DGP' against 'extended DGP' contrast throughout
(the draft uses it in 2.2.3 to 2.2.8, 3.2, 3.5, and Tables 2 and 7);
name options by what they do (constant correlation after first
exposure, compound symmetry, repair) and set them against the refined
process and the conventional DGP. Cite Hendrickson et al. only where a
specific idea or parameter value comes from them. Section 3.5 (silent
repair in the original code) is recast as the gate's rationale without
a source-code narrative, or moved to the supplement. Grep list adds:
Hendrickson, original, published process, published code, 58b32a9.

## 6. Phase 2: refactor `report.Rmd`

Mirror the new structure of `draft.Rmd` in the outline form, bullet by
bullet. Fix the `wang2019` citation at line 146. Decide tracking: commit
`report.Rmd` here only after the athena copy is removed or committed,
since a commit here pushes at once and athena's next pull would collide
with its untracked copy.

## 7. Phase 3: consistency and render

- Update NOTATION.md (definition of the refined process), the repo
  CLAUDE.md, and the `refined-process-naming` memory.
- Run `perl tools/notation-lint.pl` on both files.
- Render both through `tools/render.sh`; check citations resolve.
- Update the README of the paper 01 directory (master file, scope).

## 8. Remaining questions, with proposed defaults

1. **Treatment-effect results.** Default: keep, as the design-knowledge
   part of the ablation.
2. **Checklist.** Default: keep, demoted to a Discussion subsection.
3. **Ten-study review.** Default: soften to 'the studies we examined'
   and launch a verification agent before submission.
4. **Re-exposure.** Default: state the restart of the drug-response
   ramp as an assumption.
5. **Constraint level.** Default: bound plus a floor on the smallest
   eigenvalue (small gxn1 change).
6. **gxn1 citation.** Default: tag a release at the freeze of the
   numbers and cite it.
7. **Script 74.** Default: pin to `rule = 'graded'` so it reproduces its
   stored output.
8. **Primary correlation structure.** The results tables of the draft
   use compound symmetry; the refined process uses separable AR(1)
   ($\rho = 0.7$). Proposed default: separable as primary, compound
   symmetry as an ablation setting. Every power figure depends on this
   (Hybrid power without carryover 0.72 under compound symmetry, 0.33
   under separable correlation).
9. **Prazosin illustration.** Which $c_{bm}$? The CSP 563 checks found
   that SBP does not moderate prazosin on CAPS, so the calibrated
   example needs a stated hypothetical value. No default proposed.
