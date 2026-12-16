## 98-paper01-peak-checks.R
##
## Paper 01 sections 2.2.4, 2.4 and 3.1 on the peak scale: the feasibility
## bound of the proportional profile, the values of the software example,
## and a Monte Carlo check of the interaction in the Hybrid design at
## half-lives 0 and 0.5 week (10,000 replicates each).
##
## Run from the repository root:
##   Rscript analysis/scripts/quick-sim/carryover-closed-form/98-paper01-peak-checks.R
## gxn1 is loaded from GXN1_PATH (default ~/prj/sfw/20-gxn1/gxn1).
if (!dir.exists('analysis/scripts')) stop('run this script from the repository root')
suppressMessages(pkgload::load_all(Sys.getenv('GXN1_PATH', '~/prj/sfw/20-gxn1/gxn1'), quiet = TRUE))
## Paper 01 sets the drug-response variance to zero before the first
## exposure (decision of 2026-12-16).
spec_construct <- function(...) gxn1::spec_construct(..., pre_exposure = 'zero')

des <- list(Parallel = design_parallel(n_visits = 8, spacing = 2.5, expectancy = 0.5,
                                       name = 'Parallel'),
            `AB/BA` = design_example('CO'), Hybrid = design_example('Hybrid'))
sep <- spec_construct('sep', 'proportional', cbm = 0.25, rho = 0.7)
cs <- spec_construct('CS', 'proportional', cbm = 0.25, rho = 0.8)
est <- estimand('interaction', target = 'contrast')

cat('Feasibility bound, proportional profile, peak scale\n')
for (nm in c('AB/BA', 'Hybrid')) for (th in c(0, 0.5)) {
  cat(sprintf('  %-6s t_half %.1f  separable %.3f  CS %.3f\n', nm, th,
              feasibility_bound(sep, des[[nm]], th), feasibility_bound(cs, des[[nm]], th)))
}

cat('\nSoftware example (Hybrid, t_half 0.5)\n')
cf <- closed_form(sep, des$Hybrid, est, n = 70, t_half = 0.5)
cat(sprintf('  closed form: power %.4f, mean %.4f, sd %.4f\n', cf$power, cf$mean, cf$sd))
cat('  n_for_power:', tryCatch(format(n_for_power(sep, des$Hybrid, est, t_half = 0.5)),
                                error = function(e) conditionMessage(e)), '\n')
cat('  sim_trials_needed(', round(cf$power, 2), ', mcse = 0.005):',
    sim_trials_needed(round(cf$power, 2), mcse = 0.005), '\n')
fit <- simulate(sep, des$Hybrid, analysis(analysis_preset('contrast'), est),
                n = 70, t_half = 0.5, reps = 2000, seed = 2026)
print(fit$summary[, c('power', 'power_mcse', 'mean_beta', 'mean_beta_mcse')])

cat('\nMonte Carlo check, Hybrid, 10,000 replicates per cell\n')
for (th in c(0, 0.5)) {
  cf <- closed_form(sep, des$Hybrid, est, n = 70, t_half = th)
  f <- simulate(sep, des$Hybrid, analysis(analysis_preset('contrast'), est),
                n = 70, t_half = th, reps = 10000, seed = 98000 + 10 * th)$summary
  cat(sprintf(paste('  t_half %.1f: power cf %.4f mc %.4f (%.4f) z %.2f;',
                    'mean cf %.5f mc %.5f (%.5f) z %.2f; sd cf %.5f mc %.5f\n'),
              th, cf$power, f$power, f$power_mcse, (f$power - cf$power) / f$power_mcse,
              cf$mean, f$mean_beta, f$mean_beta_mcse, (f$mean_beta - cf$mean) / f$mean_beta_mcse,
              cf$sd, f$emp_sd))
}
