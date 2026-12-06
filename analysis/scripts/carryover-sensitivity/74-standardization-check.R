## analysis/scripts/carryover-sensitivity/74-standardization-check.R
##
## Does it matter whether the biomarker and the baseline are standardized to
## mean 0 and variance 1? Four specifications of the Hybrid design are
## compared at N = 70, half-life 0.5 week, c_bm = 0.25 (gxn1,
## spec_hendrickson()):
##
##   original          published means and SDs (bm 124.3 / 15.4,
##                     BL 83.1 / 18.5; processes in score units)
##   bm_only           bm standardized
##   bl_only           BL standardized; the processes are not rescaled
##   all_standardized  bm and BL standardized, process maxima and SDs
##                     divided by the BL SD (a pure change of units)
##
## Closed-form power for the interaction estimand E9 (on-drug and
## contrast targets), then Monte Carlo power (c_bm = 0.25, seed 11) and
## size (c_bm = 0, seed 12) for A4 and A5. The seed is shared across
## scenarios, so a pure change of units reproduces the original trials.
##
## Usage (repository root; gxn1 must be installed):
##   Rscript analysis/scripts/carryover-sensitivity/74-standardization-check.R
##     [--reps R] [--smoke]
suppressMessages(library(gxn1))
args <- commandArgs(trailingOnly = TRUE)
SMOKE <- '--smoke' %in% args
REPS <- as.integer(if ('--reps' %in% args) args[which(args == '--reps') + 1] else
  if (SMOKE) 20 else 400)
OUT <- file.path('analysis/data/carryover-sensitivity',
                 if (SMOKE) 'standardization-smoke' else 'standardization')
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

hyb <- design_paper01('Hybrid')
base <- spec_hendrickson(cbm = 0.25)
s_bl <- base$bl$sd
std_bm <- function(sp) {
  sp$bm <- list(m = 0, sd = 1)
  sp
}
std_bl <- function(sp) {
  sp$bl <- list(m = 0, sd = 1)
  sp
}
scale_processes <- function(sp, f) {
  sp$processes <- lapply(sp$processes, function(p) {
    p$max <- p$max * f
    p$sd <- p$sd * f
    p
  })
  sp
}
specs <- list(
  original = base,
  bm_only = std_bm(base),
  bl_only = std_bl(base),
  all_standardized = scale_processes(std_bl(std_bm(base)), 1 / s_bl))

ests <- list(on_drug = estimand('interaction', 'on_drug', 'E9'),
             contrast = estimand('interaction', 'contrast', 'E9'))
closed <- do.call(rbind, lapply(names(specs), function(nm) {
  do.call(rbind, lapply(names(ests), function(en) {
    cf <- closed_form(specs[[nm]], hyb, ests[[en]], 70, 0.5)
    data.frame(scenario = nm, target = en, power = cf$power,
               estimate = if (!is.null(cf$estimate)) cf$estimate else cf$mean,
               sd = if (!is.null(cf$sd_est)) cf$sd_est else cf$sd)
  }))
}))
cat('Closed form (N = 70, t_half = 0.5)\n')
print(closed, row.names = FALSE, digits = 5)

mc <- do.call(rbind, lapply(c('a4', 'a5'), function(an) {
  do.call(rbind, lapply(names(specs), function(nm) {
    alt <- simulate(specs[[nm]], hyb, analysis(an), 70, 0.5, REPS, 11)$summary
    s0 <- specs[[nm]]
    s0$links$br$c <- 0
    nul <- simulate(s0, hyb, analysis(an), 70, 0.5, REPS, 12)$summary
    data.frame(analysis = an, scenario = nm, reps = REPS, fits = alt$fits,
               power = alt$power, power_mcse = alt$power_mcse, size = nul$power)
  }))
}))
cat(sprintf('\nMonte Carlo, %d trials per cell\n', REPS))
print(mc, row.names = FALSE, digits = 4)

write.csv(closed, file.path(OUT, 'closed-form.csv'), row.names = FALSE)
write.csv(mc, file.path(OUT, 'monte-carlo.csv'), row.names = FALSE)
cat('Written:', OUT, '\n')
