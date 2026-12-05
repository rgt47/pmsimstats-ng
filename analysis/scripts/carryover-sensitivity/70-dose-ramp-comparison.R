## analysis/scripts/carryover-sensitivity/70-dose-ramp-comparison.R
##
## A4 and A5 when the drug response follows a titration schedule instead of
## the published Gompertz curve (docs/84 Section 7.8, docs/87). Variants of
## the drug-response (br) mean path, all calibrated to the published mean at
## week 8 on drug:
##   gompertz      published curve (the reference)
##   ramp5         dose rises linearly over 5 weeks of time on drug, effect
##                 linear in dose, carryover rule off drug
##   ramp2         the same with a 2-week ramp
##   ramp5_lag     5-week ramp through a first-order effect compartment
##                 (tau_in 2 weeks, tau_out 0.5 / ln 2 weeks)
## The ramp restarts at each re-exposure. tv and pb are the published
## curves. DGP: gxn1 separable-AR(1) graded construct (c_bm 0 and 0.25),
## Hybrid design, carryover half-life 0.5 week. A4 and A5 use the
## exposure-weighted drug indicator Dbc, which assumes a constant effect on
## drug, so a ramp is a misspecification of their mean structure.
##
## Run from the repository root; gxn1 must be installed:
##   Rscript analysis/scripts/carryover-sensitivity/70-dose-ramp-comparison.R \
##     [--reps R] [--cores K] [--smoke]
suppressMessages({library(gxn1); library(parallel)})
args <- commandArgs(trailingOnly = TRUE)
opt <- function(k, d) if (k %in% args) args[which(args == k) + 1] else d
SMOKE <- '--smoke' %in% args
REPS <- as.integer(opt('--reps', if (SMOKE) 3 else 300))
CORES <- as.integer(opt('--cores', 6))
OUT <- file.path('analysis/data/carryover-sensitivity',
                 if (SMOKE) 'dose-ramp-smoke' else 'dose-ramp')
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
hyb <- design_paper01('Hybrid')
variants <- list(
  gompertz = NULL,
  ramp5 = progression(br = 'dose_ramp', ramp_weeks = 5),
  ramp2 = progression(br = 'dose_ramp', ramp_weeks = 2),
  ramp5_lag = progression(br = 'dose_ramp_lag', ramp_weeks = 5, tau_in = 2))
cells <- expand.grid(variant = names(variants), N = c(35, 70), c_bm = c(0, 0.25),
                     stringsAsFactors = FALSE)
cells$id <- seq_len(nrow(cells))
analyses <- list(A4 = analysis('a4'), A5 = analysis('a5'))

run_cell <- function(k) {
  cell <- cells[k, ]
  sp <- spec_construct('sep', 'graded', cell$c_bm)
  pr <- variants[[cell$variant]]
  if (!is.null(pr)) sp <- spec_progression(sp, pr, hyb)
  r <- simulate_multi(sp, hyb, analyses, n = cell$N, t_half = 0.5, reps = REPS,
                      seed = 70000L + cell$id)
  rr <- r$reps
  rr$variant <- cell$variant; rr$N <- cell$N; rr$c_bm <- cell$c_bm
  rr
}
t0 <- Sys.time()
res <- mclapply(seq_len(nrow(cells)), function(k) {
  tryCatch(run_cell(k), error = function(e) structure(conditionMessage(e), class = 'cell-error'))
}, mc.cores = CORES, mc.preschedule = FALSE)
bad <- vapply(res, inherits, TRUE, what = 'cell-error')
if (any(bad)) {
  cat('cells failed:', which(bad), '\n')
  print(unlist(res[bad]))
}
all <- do.call(rbind, res[!bad])
saveRDS(all, file.path(OUT, 'all.rds'))
saveRDS(list(script = '70-dose-ramp-comparison.R', reps = REPS, smoke = SMOKE,
             date = Sys.time(), minutes = as.numeric(Sys.time() - t0, units = 'mins'),
             r_version = R.version.string, failed_cells = which(bad),
             failed_messages = unlist(res[bad]),
             versions = sapply(c('gxn1', 'nlme', 'clubSandwich'),
                               function(p) as.character(packageVersion(p)))),
        file.path(OUT, 'meta.rds'))
cat('Written:', OUT, sprintf('(%.1f min)\n', as.numeric(Sys.time() - t0, units = 'mins')))
