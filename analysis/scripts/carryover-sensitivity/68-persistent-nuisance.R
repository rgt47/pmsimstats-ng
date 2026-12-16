## analysis/scripts/carryover-sensitivity/68-persistent-nuisance.R
##
## Robustness of the baseline-row analyses to a persistent deviation of the
## natural-course (tv) and placebo-belief (pb) components (docs/84 Section
## 7.8, docs/87). A share f of the variance of tv and pb is fixed per
## patient (preset 'repeatable_nuisance', formerly 'persistent_nuisance'); f = 0 is the published AR(1)
## structure. Every component is zero at baseline, so a persistent
## deviation is a patient offset that post-baseline visits share and the
## baseline row does not.
##
## Analyses, on the same simulated trials (gxn1 simulate_multi): a4 (A4),
## a5 (A4 plus the baseline row), a5s (freed biomarker term at baseline),
## a4c (baseline as covariate). DGP: gxn1 separable-AR(1) graded construct,
## Hybrid design of paper 01, half-life 0.5 week. This is not the paper 02
## driver's DGP.
##
## Run from the repository root; gxn1 must be installed:
##   Rscript analysis/scripts/carryover-sensitivity/68-persistent-nuisance.R \
##     [--reps R] [--cores K] [--smoke]
suppressMessages({library(gxn1); library(parallel)})
args <- commandArgs(trailingOnly = TRUE)
opt <- function(k, d) if (k %in% args) args[which(args == k) + 1] else d
SMOKE <- '--smoke' %in% args
REPS <- as.integer(opt('--reps', if (SMOKE) 3 else 300))
CORES <- as.integer(opt('--cores', 6))
OUT <- file.path('analysis/data/carryover-sensitivity',
                 if (SMOKE) 'persistent-nuisance-smoke' else 'persistent-nuisance')
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
hyb <- design_example('Hybrid')
cells <- expand.grid(share = c(0, 0.5, 0.8, 0.9), N = c(35, 70), c_bm = c(0, 0.25))
cells$id <- seq_len(nrow(cells))
analyses <- list(A4 = analysis('a4'), A5 = analysis('a5'),
                 A5s = analysis('a5s'), A4c = analysis('a4c'))

run_cell <- function(k) {
  cell <- cells[k, ]
  sp <- spec_construct('sep', 'graded', cell$c_bm)
  if (cell$share > 0) {
    sp <- spec_progression(sp, progression_preset('repeatable_nuisance', cell$share), hyb)
  }
  r <- simulate_multi(sp, hyb, analyses, n = cell$N, t_half = 0.5, reps = REPS,
                      seed = 68000L + cell$id)
  rr <- r$reps
  rr$share <- cell$share; rr$N <- cell$N; rr$c_bm <- cell$c_bm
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
saveRDS(list(script = '68-persistent-nuisance.R', reps = REPS, smoke = SMOKE,
             date = Sys.time(), minutes = as.numeric(Sys.time() - t0, units = 'mins'),
             r_version = R.version.string, failed_cells = which(bad),
             versions = sapply(c('gxn1', 'nlme', 'clubSandwich'),
                               function(p) as.character(packageVersion(p)))),
        file.path(OUT, 'meta.rds'))
cat('Written:', OUT, sprintf('(%.1f min)\n', as.numeric(Sys.time() - t0, units = 'mins')))
