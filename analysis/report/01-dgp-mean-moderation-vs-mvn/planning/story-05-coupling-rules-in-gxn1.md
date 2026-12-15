---
linestretch: 1.2
geometry: 'left=0.5in,right=2in,top=1in,bottom=1in'
---

# Paper 01 story discussion, part 5: the coupling rules in gxn1
*2026-12-14 16:33 PST*

Fifth in the series. Part 4 recorded the generalized-DGP framing. Part
5 records the decisions taken since, describes the three rules that set
the biomarker-response correlation in gxn1, and lists what remains
open.

## 1. Decisions recorded since part 4

- **Evidence for 'refined'.** One-element-at-a-time comparison
  (ablation) against a conventional DGP: an observed-response normal
  model with a stock covariance and carryover as a term in the mean.
- **Terminology.** Two kinds of entry. 'Gate' is reserved for rules
  that refuse or prevent invalid settings (stop on a
  non-positive-definite matrix, the feasibility bound on $c_{bm}$, the
  pre-exposure guard). Graded or gradual coupling and anchored carryover
  are presented as modeling choices informed by background knowledge.
- **Worked illustration.** Both: keep the current illustration and add
  a calibrated prazosin example.
- **Code base.** From 2026-12-14 only the code in gxn1
  (`~/prj/sfw/20-gxn1/gxn1`) is considered. No porting to the
  pmsimstats-ng package and no parity tests against it.
- **Installation.** gxn1 0.1.0 (commit `cdf2715`) was installed on the
  host into the user library with `pak`. It is not in the container
  image; scripts run there still need `pkgload::load_all()` or an
  install step. gxn1 exports a `simulate()` that masks
  `stats::simulate`.

## 2. The three coupling rules

The three names are settings of the link rule. Each fixes a profile
$g_t$ between 0 and 1, and the biomarker-response correlation at visit
$t$ is $c_{bm}\,g_t$. The descriptions come from `link_profile()` and
`decay_profile()` in `R/processes.R` of gxn1 (inspected). The rule
`'trajectory'` was added in gxn1 commit `50c8bac`, and its test file
`inst/tinytest/test-trajectory-link.R` passes with 21 results (run
2026-12-14).

**`'step'` (the rule of the published code at commit `58b32a9`).**

- $g_t = 1$ wherever the drug-response mean $\mu_{BR,t}$ is nonzero, and
  0 elsewhere (code: `as.numeric(mu != 0)`).
- Without carryover, $\mu_{BR,t}$ is zero off drug, so the rule is full
  on drug and absent off drug.
- With any carryover, $\mu_{BR,t}$ stays positive at every off-drug
  visit after first exposure, so $g_t = 1$ there too, and the
  correlation is at full strength at every visit after first exposure.

**`'graded'` (the decaying rule; the paper's current primary rule).**

- $g_t = 1$ at every on-drug visit, from the first.
- Off drug after an exposure, $g_t = 2^{-t_{sd}/t_{1/2}}$, where
  $t_{sd}$ is time since discontinuation; $g_t = 0$ before any exposure
  and without carryover.
- Off drug it decays at the rate of the anchored carryover of the mean.
  On drug it does not follow the build-up of the drug response.

**`'cov_gradual'` (the trajectory rule).**

- $g_t = \mu_{BR,t} / D$, where $D$ is the largest drug-response mean
  over all visits and paths of the design (`link_denoms()`).
- The correlation is proportional to the drug-response mean at every
  visit: it rises with time on drug, falls with carryover, and is zero
  before exposure, on one curve with no separate decay factor.
- It reaches $c_{bm}$ only at the peak of the design, so the average
  on-drug correlation is below $c_{bm}$.

## 3. The profiles computed

Hybrid design, path 1, half-life 1 week, $c_{bm} = 0.25$; the
correlation is $0.25\,g_t$. Computed with the installed gxn1 (script in
the appendix).

| Week | On drug | $t_{od}$ | $t_{sd}$ | $\mu_{BR}$ | step | graded | cov_gradual |
|---|---|---|---|---|---|---|---|
| 4 | yes | 4 | 0 | 4.28 | 1 | 1.000 | 0.420 |
| 8 | yes | 8 | 0 | 9.22 | 1 | 1.000 | 0.905 |
| 9 | yes | 9 | 0 | 9.79 | 1 | 1.000 | 0.961 |
| 10 | yes | 10 | 0 | 10.19 | 1 | 1.000 | 1.000 |
| 11 | no | 0 | 1 | 5.09 | 1 | 0.500 | 0.500 |
| 12 | no | 0 | 2 | 2.55 | 1 | 0.250 | 0.250 |
| 16 | yes | 4 | 0 | 4.28 | 1 | 1.000 | 0.420 |
| 20 | no | 0 | 4 | 0.27 | 1 | 0.062 | 0.026 |

Table: Coupling profiles of the three rules on Hybrid path 1.

In path 2 at week 16 the drug-response mean has decayed to 0.16, and
the step rule still gives the full correlation of 0.25.

## 4. What the comparison shows

- Step never lets the correlation fall after exposure. Graded lets it
  fall off drug but applies it at full strength from the first on-drug
  visit. cov_gradual follows the drug-response mean in both directions
  and is the only rule under which the moderation keeps pace with the
  drug effect it moderates.
- Graded and cov_gradual agree in the first weeks after stopping from
  the peak, because the anchored mean and the graded decay share the
  half-life. They differ on drug, and after a shorter exposure: at week
  20 the stop followed only 4 weeks on drug, so the mean starts lower
  and cov_gradual gives 0.026 against 0.062.
- Re-exposure restarts the ramp. At week 16 the time on drug resets and
  the mean returns to 4.28, with no residual of the earlier exposure.
  This is a property of the drug-response mean, not of the link rule,
  and the paper should state it as an assumption.

**Scope of the computation.** One design (Hybrid), one half-life (1
week), one value of $c_{bm}$. All Hybrid paths start on drug, so the
zero before first exposure is not visible; it applies in designs that
begin on placebo. No power was computed here; the power figures cited
in earlier parts come from `draft.Rmd` Table 7 (script 89).

## 5. Open questions

1. Is `'cov_gradual'` the paper's primary coupling rule, with
   `'graded'` and `'step'` as ablation settings?
2. Is $c_{bm}$ defined as the peak correlation (as now) or matched on
   the average on-drug correlation, so that rules are compared at equal
   average moderation?
3. Should the step rule appear in the ablation, attributed to the code
   at commit `58b32a9`, and stated neutrally?
4. Is the restart of the drug response at re-exposure the intended
   assumption, or should a residual carry into re-exposure?
5. Which file is the master: `draft.Rmd` or a restored `report.Rmd`?
6. Should the repo CLAUDE.md be updated to state that gxn1 is the only
   code base?
7. First step of the update plan (proposed): confirm that every table
   and figure of `draft.Rmd` is produced by a gxn1 script, and list any
   that are not.

## Appendix: script used for Section 3

```r
suppressMessages(library(gxn1))
des <- design_paper01('Hybrid')
cks <- design_clocks(des)
t_half <- 1
rules <- c('step', 'graded', 'cov_gradual')
for (p in seq_along(cks)) {
  ck <- cks[[p]]
  out <- data.frame(week = ck$w, on = as.integer(ck$on), tod = ck$tod,
                    tsd = ck$tsd)
  for (r in rules) {
    sp <- spec_construct('CS', r, 0.25)
    pn <- vapply(sp$processes, function(x) x$name, '')
    k <- match('br', pn)
    dn <- link_denoms(sp, cks, t_half)
    mu <- process_mean(sp$processes[[k]], ck, t_half,
                       carryover = sp$carryover, decay = sp$decay)
    if (r == 'step') out$mu_br <- round(mu, 2)
    out[[r]] <- round(link_profile(sp$links$br$rule, ck, mu, t_half,
                                   sp$lambda_cor, sp$decay,
                                   denom = dn[['br']]), 3)
  }
  cat('\nPath', p, '\n')
  print(out, row.names = FALSE)
}
```
