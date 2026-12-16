## 91-phase0-closed-form-tables.R
##
## Paper 01, Phase 0 item 6: closed-form numbers for the interaction and
## treatment-effect tables under the settings decided on 2026-12-15:
## rho = 0.7; separable correlation primary, compound symmetry as a
## sensitivity setting; the refined DGP's proportional profile on the
## average-matched (design-wide) scale; the decaying profile, the constant
## profile, the mean shift on drug, and the proportional profile on the peak
## scale as single-element alternatives. Designs CO, 2-cycle and Hybrid;
## half-lives 0, 0.2, 0.5, 1, 2 weeks; N = 70; c_bm = 0.25. Closed forms
## only; the Monte Carlo checks are in gxn1's test-closed-form-mc.R.
##
## Outputs (analysis/data/quick-sim/carryover-closed-form/phase0-tables/):
##   int-closed-form.csv  power, mean slope, on-drug target, shortfall, bound
##   int-n80.csv          total N for 80% power in the Hybrid design
##   te-closed-form.csv   treatment effect: estimate, theta, bias and parts
## Run from the repository root with gxn1 loaded:
##   Rscript -e 'pkgload::load_all("<gxn1>"); source("<this file>")'
suppressMessages({library(gxn1); library(data.table)})
out_dir <- 'analysis/data/quick-sim/carryover-closed-form/phase0-tables'
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
CBM <- 0.25
N <- 70L
RHO <- 0.7
HALF <- c(0, 0.2, 0.5, 1, 2)
DES <- c('CO', '2-cycle', 'Hybrid')
des <- sapply(DES, design_example, simplify = FALSE)
PROFILES <- list(
  proportional_avg = list(rule = 'proportional', am = TRUE),
  proportional_peak = list(rule = 'proportional', am = FALSE),
  decaying = list(rule = 'graded', am = FALSE),
  constant = list(rule = 'step', am = FALSE),
  mean_shift = list(rule = 'mean', am = FALSE))
spec_of <- function(cn, pr, cbm = CBM) {
  p <- PROFILES[[pr]]
  spec_construct(cn, p$rule, cbm, average_matched = p$am, rho = RHO)
}
est <- estimand('interaction', variant = 'E9')

grid <- CJ(design = DES, construct = c('sep', 'CS'), profile = names(PROFILES),
           t_half = HALF, sorted = FALSE)
int <- rbindlist(lapply(seq_len(nrow(grid)), function(k) {
  r <- grid[k]
  sp <- spec_of(r$construct, r$profile)
  bound <- feasibility_bound(sp, des[[r$design]], r$t_half)
  if (bound <= CBM) {
    return(data.table(r, bound = bound, mean = NA_real_, target_on = NA_real_,
                      shortfall = NA_real_, power = NA_real_))
  }
  cf <- closed_form(sp, des[[r$design]], est, N, r$t_half)
  data.table(r, bound = bound, mean = cf$mean, target_on = cf$target_on_drug,
             shortfall = if (abs(cf$target_on_drug) > 1e-12) 1 - cf$mean / cf$target_on_drug
                         else NA_real_,
             power = cf$power)
}))
fwrite(int, file.path(out_dir, 'int-closed-form.csv'))
cat('interaction cells:', nrow(int), ' infeasible:', sum(is.na(int$power)), '\n')

n80 <- CJ(construct = c('sep', 'CS'), profile = names(PROFILES), t_half = HALF,
          sorted = FALSE)
n80[, N80 := mapply(function(cn, pr, th) {
  n_for_power(spec_of(cn, pr), des[['Hybrid']], est, th, 0.8, 5000L, 70)
}, construct, profile, t_half)]
fwrite(n80, file.path(out_dir, 'int-n80.csv'))

te_grid <- CJ(design = DES, construct = c('sep', 'CS'), t_half = HALF, sorted = FALSE)
te <- rbindlist(lapply(seq_len(nrow(te_grid)), function(k) {
  r <- te_grid[k]
  cf <- closed_form(spec_construct(r$construct, 'graded', 0, rho = RHO), des[[r$design]],
                    estimand('treatment'), N, r$t_half)
  data.table(r, estimate = cf$estimate, theta = cf$theta, bias = cf$bias,
             rel_bias = cf$bias / cf$theta, carry_part = cf$carry_part,
             pb_part = cf$pb_part, tv_part = cf$tv_part, sd_est = cf$sd_est,
             power = cf$power)
}))
fwrite(te, file.path(out_dir, 'te-closed-form.csv'))

fmt <- function(x) ifelse(is.na(x), 'infeasible', sprintf('%.3f', x))
cat('\nInteraction power / shortfall, separable, by design (Table 10 layout):\n')
tab <- int[construct == 'sep', .(cell = sprintf('%s / %s', fmt(power),
                                               ifelse(is.na(shortfall), '-',
                                                      sprintf('%.1f%%', 100 * shortfall)))),
           by = .(profile, t_half, design)]
print(dcast(tab, profile + t_half ~ design, value.var = 'cell'))
cat('\nN for 80% power, Hybrid (Table 12 layout):\n')
print(dcast(n80, profile + construct ~ t_half, value.var = 'N80'))
cat('\nTreatment-effect bias, separable (Table 11 layout):\n')
print(te[construct == 'sep', .(design, t_half, theta = round(theta, 2),
                               bias = round(bias, 2), rel = sprintf('%.0f%%', 100 * rel_bias),
                               carry = round(carry_part, 2), pb = round(pb_part, 2),
                               tv = round(tv_part, 2))])
