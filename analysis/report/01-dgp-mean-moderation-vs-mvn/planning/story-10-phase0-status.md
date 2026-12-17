---
linestretch: 1.2
geometry: 'left=0.5in,right=2in,top=1in,bottom=1in'
---

# Paper 01, Phase 0: status, feasibility, inventory and new numbers
*2026-12-15 09:32 PST*

pmsimstats team

This note records the Phase 0 work of `story-06-refactor-plan.md` section
4, done on 2026-12-15 under the decisions of that morning: the proportional
profile on the average-matched, design-wide scale; $\rho = 0.7$; separable
correlation primary, with compound symmetry as a sensitivity setting.

## 1 Summary

| Item | Status |
|---|---|
| 1 Average-matched scale in gxn1 | Done, uncommitted. Option `average_matched` in `spec_construct()`; link `scale = 'on_average'`; mean channel `shifts$average = 'design'`. 58 new test results pass. |
| 1a Closed form against Monte Carlo | Two `cov_gradual` cells (peak, average-matched) added to `test-closed-form-mc.R` [result of the full suite: see section 2] |
| 2 Feasibility first | Done. At $\rho = 0.7$ every cell is feasible. At $\rho = 0.8$, 13 compound-symmetry cells with average matching are not. |
| 3 PD check in script 89 | Done. `stop_on_nonpd = FALSE` had no effect: all 90 cells of its grid are positive definite. Turn it back on. |
| 4 Conventional baseline | Preset `spec_conventional()` added, 28 test results pass. Calibration to the refined DGP is a decision still open. |
| 5 Inventory | Section 5 |
| 6 Reruns | Closed forms done (script 91). Conventional DGP comparison, Monte Carlo of the new cells beyond the two test cells, and the figures not yet done. |

## 2 gxn1 changes

All in `~/prj/sfw/20-gxn1/gxn1`, not committed.

- `R/processes.R`: `link_denoms()` gains `weights`. A link may carry
  `scale = 'peak'` (default, unchanged) or `'on_average'`. The on-average
  denominator is the allocation-weighted mean, over paths, of each path's
  on-drug mean of the drug response. It uses the design's weights, not the
  numbers allocated at a given $N$, so the DGP does not depend on $N$.
- `R/build.R`: `build()`, `coupling_ceiling()` pass the weights;
  `build_general()` stores the mean-channel denominator; `moderation_shift()`
  uses it when `shifts$average = 'design'`, and stops if it is missing.
- `R/observed.R`: passes the weights.
- `R/dgp-spec.R`: validates `shifts$average`.
- `R/presets.R`: `spec_construct()` gains `average_matched = FALSE` and
  `rho = 0.8`; new `spec_conventional()`.
- Tests: `test-average-matched.R` (new), `test-conventional.R` (new),
  two cells added to `test-closed-form-mc.R`.

**A rounding point.** `closed_form()` weights paths by the numbers
allocated at $N$ (18, 18, 17, 17 in the Hybrid design at $N = 70$). The
on-drug target at $N = 70$ is therefore $-0.13036$, not exactly
$-c_{bm}\sigma_{BR}/\sigma_B = -0.13019$. The difference, 0.13%, is
rounding. At the design's proportions the target is exact (tested with
`ref_n = 1e6`).

## 3 Feasibility (item 2)

Script `analysis/scripts/quick-sim/carryover-closed-form/90-phase0-feasibility.R`,
output `analysis/data/.../phase0-feasibility/feasibility.csv`. 240 cells:
two constructs, four profiles, three designs, five half-lives, two values of
$\rho$. Smallest bound by construct and profile:

| Construct | Profile | $\rho = 0.7$ | $\rho = 0.8$ |
|---|---|---|---|
| CS | Constant | 0.346 | 0.256 |
| CS | Decaying | 0.346 | 0.256 |
| CS | Proportional, average-matched | 0.280 | 0.206 |
| CS | Proportional, peak | 0.415 | 0.307 |
| Separable | Constant | 0.480 | 0.440 |
| Separable | Decaying | 0.480 | 0.440 |
| Separable | Proportional, average-matched | 0.405 | 0.353 |
| Separable | Proportional, peak | 0.618 | 0.538 |

At $c_{bm} = 0.25$ every cell is feasible at $\rho = 0.7$. At $\rho = 0.8$
the 13 infeasible cells are all compound symmetry with average matching:
every CO and 2-cycle half-life, and the Hybrid design at 0, 0.2 and 0.5
week. The decision for $\rho = 0.7$ therefore also keeps the compound-
symmetry sensitivity arm feasible.

## 4 Script 89 and the non-PD stop (item 3)

`89-gradual-onset-tables.R` passes `stop_on_nonpd = FALSE` to
`closed_form()` for its Table 1 grid (compound symmetry, five profiles,
three designs, six half-lives) and gives no reason. All 90 cells are
positive definite; the smallest eigenvalue is 0.0043 (constant profile,
bound 0.2555 against $c_{bm} = 0.25$). gxn1 has no repair, so the flag
changed no number. It was probably set as a guard for the cells close to
the bound. Reruns for the paper keep the stop on; script 91 does.

## 5 Inventory of tables and figures (item 5)

| Item | Content | Source | Status |
|---|---|---|---|
| Table 1 | Reviewed studies | Literature review (`story-02`) | Descriptive |
| Table 2 | Builder arguments | gxn1 | Descriptive; states $\rho$ default 0.8, to change |
| Table 2a | Refined vs conventional DGP | Text | Descriptive; conventional preset now exists |
| Table 3 | Terms | Text | Descriptive |
| Table 4 | Estimand carriers | Text | Descriptive |
| Tables 5, 6 | Designs, component parameters | gxn1 `design_paper01()`, `spec_hendrickson()` | Check against gxn1 |
| Table 7 | Parallel-group closed form vs Monte Carlo | No driver in the repository; most likely gxn1 `test-between-simulation.R` | [verify]; decaying profile, CS |
| Table 8 | What each element determines | Summary of Tables 10 to 13 | Update from script 91 |
| Table 10 | Interaction power and shortfall | `50-matrix-cells-gxn1.R`, `int-closed-form.csv` (2026-12-04; CS, $\rho = 0.8$, peak, old rules) | Replace from script 91 |
| Table 11 | Treatment-effect bias | `50-matrix-cells-gxn1.R`, `te-closed-form.csv` | Unchanged by Phase 0 (means only); script 91 reproduces it |
| Table 12 | N for 80% power, Hybrid | `50` and `89` (`table4-gradual.csv`) | Replace from script 91 |
| Table 13 | Treatment-effect bias by half-life, Hybrid | `50`, `te-closed-form.csv` | Unchanged; reproduced by script 91 |
| Table 14 | Reporting checklist | Text | Descriptive |
| Figure `figintpower` | Power and shortfall vs half-life | `43-paper01-figures.R` from `50` outputs | Redraw from script 91 |
| Figure `figtebias` | Bias parts | `43` from `50` | Unchanged in content; redraw for consistency |
| Figure `fign80` | N80 vs half-life | `43` from `50` | Redraw from script 91 |
| Figure `figheat` | Power by N, half-life, $c_{bm}$ | `43` | Draft suggests dropping it |

No table or figure is produced by a tool other than gxn1, except Table 7,
whose source is unconfirmed.

## 6 New closed-form numbers (item 6)

Script `91-phase0-closed-form-tables.R`, outputs in
`analysis/data/quick-sim/carryover-closed-form/phase0-tables/`. $N = 70$,
$c_{bm} = 0.25$, $\rho = 0.7$, separable correlation.

**Interaction: power / shortfall against the on-drug target.**

| Profile | $t_{1/2}$ | CO | 2-cycle | Hybrid |
|---|---|---|---|---|
| Proportional, average-matched (refined) | 0 | 0.202 / 0% | 0.335 / 0% | 0.290 / 0% |
| | 0.2 | 0.202 / 0% | 0.335 / 0% | 0.284 / 1.3% |
| | 0.5 | 0.200 / 0.6% | 0.324 / 1.8% | 0.230 / 13.0% |
| | 1 | 0.188 / 4.1% | 0.269 / 11.9% | 0.154 / 33.3% |
| | 2 | 0.158 / 13.4% | 0.168 / 34.1% | 0.088 / 59.2% |
| Decaying | 0.5 | 0.200 / 0.4% | 0.328 / 1.2% | 0.246 / 9.4% |
| | 1 | 0.192 / 2.7% | 0.290 / 7.8% | 0.184 / 24.6% |
| | 2 | 0.170 / 8.8% | 0.216 / 22.4% | 0.120 / 44.9% |
| Constant | 0.2 to 2 | 0.086 / 50% | 0.066 / 75% | 0.050 / 100% |
| Mean shift on drug | 0 to 2 | 0.199 to 0.193 / 0% | 0.326 to 0.320 / 0% | 0.283 / 0% |
| Proportional, peak scale | 0.5 | 0.113 / 0.6% | 0.165 / 1.8% | 0.138 / 13.0% |

**Total N for 80% power, Hybrid.**

| Profile | Correlation | 0 | 0.2 | 0.5 | 1 | 2 |
|---|---|---|---|---|---|---|
| Proportional, average-matched | Separable | 271 | 278 | 359 | 612 | 1641 |
| Proportional, average-matched | CS | 104 | 107 | 138 | 237 | 639 |
| Decaying | Separable | 272 | 277 | 331 | 479 | 901 |
| Decaying | CS | 105 | 107 | 128 | 186 | 350 |
| Constant | Separable | 272 | none | none | none | none |
| Mean shift | Separable | 280 | 279 | 279 | 279 | 279 |
| Proportional, peak | Separable | 542 | 556 | 716 | 1220 | 3266 |

**Treatment effect.** Identical to the stored Table 11 and Table 13: the
Hybrid bias is 18% at $t_{1/2} = 0$, 31% at 0.5 week and 77% at 2 weeks,
of which $-1.36$ is the time-varying part at every half-life.

**What the numbers show.**

- The shortfall is the same on the two scales, as R3 predicts; only the
  power differs.
- Under the refined profile, power is close to the decaying profile at
  half-lives up to 0.5 week and falls faster beyond it. In the Hybrid
  design at 1 week, N80 is 612 against 479.
- Separable correlation needs about 2.6 times the sample size of compound
  symmetry at the same settings (Hybrid, $t_{1/2} = 0$: 271 against 104).
- The interaction powers at $N = 70$ are low under separable correlation
  (0.09 to 0.34). The draft's abstract and text quote earlier
  compound-symmetry values (0.62 to 0.74 at $t_{1/2} = 0$); those
  sentences need the new numbers.

## 7 Open decisions

1. **Calibration of the conventional DGP.** `spec_conventional()` needs an
   effect, a standard deviation and $\rho$. Candidates: match the refined
   DGP's on-drug mean of the drug response and the total standard deviation
   of the response at a visit; or match the treatment effect $\theta$ of
   each design. The choice decides what the refined-versus-conventional row
   of Table 8 means.
2. **$\rho$ default in gxn1.** Leave the preset at 0.8 and pass 0.7 in the
   paper's scripts (done here), or change the default, which would change
   other papers' results.
3. **Commit.** The gxn1 changes and scripts 90 and 91 are not committed.
