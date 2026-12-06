## analysis/scripts/carryover-sensitivity/72-ramp-persistence-cross.R
##
## A4 and A5 under the cross of a drug-response shape (published Gompertz or
## a 5-week dose ramp, script 70) with a persistent share f of the tv and pb
## variance (script 68): docs/87 Sections 3.10 and 3.11 each varied one
## factor. f = 0, 0.5, 0.8, 0.9; N = 35, 70; c_bm = 0, 0.25; Hybrid design,
## half-life 0.5 week; gxn1 separable-AR(1) graded construct, 300 trials per
## cell, A4 and A5 on the same trials. The Gompertz arm repeats script 68
## with new seeds and serves as the within-script control.
##
## Run from the repository root; gxn1 must be installed:
##   Rscript analysis/scripts/carryover-sensitivity/72-ramp-persistence-cross.R \
##     [--reps R] [--cores K] [--smoke]
suppressMessages({library(gxn1); library(parallel)})
args <- commandArgs(trailingOnly = TRUE)
opt <- function(k, d) if (k %in% args) args[which(args == k) + 1] else d
SMOKE <- '--smoke' %in% args
REPS <- as.integer(opt('--reps', if (SMOKE) 3 else 300))
CORES <- as.integer(opt('--cores', 6))
OUT <- file.path('analysis/data/carryover-sensitivity',
                 if (SMOKE) 'ramp-persistence-smoke' else 'ramp-persistence')
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
hyb <- design_paper01('Hybrid')
cells <- expand.grid(variant = c('gompertz', 'ramp5'), share = c(0, 0.5, 0.8, 0.9),
                     N = c(35, 70), c_bm = c(0, 0.25), stringsAsFactors = FALSE)
cells$id <- seq_len(nrow(cells))
analyses <- list(A4 = analysis('a4'), A5 = analysis('a5'))

run_cell <- function(k) {
  cell <- cells[k, ]
  sp <- spec_construct('sep', 'graded', cell$c_bm)
  pers <- if (cell$share > 0) c(tv = cell$share, pb = cell$share) else numeric(0)
  br <- if (cell$variant == 'ramp5') 'dose_ramp' else 'gompertz'
  if (br != 'gompertz' || length(pers)) {
    sp <- spec_progression(sp, progression(br = br, ramp_weeks = 5, persistence = pers), hyb)
  }
  r <- simulate_multi(sp, hyb, analyses, n = cell$N, t_half = 0.5, reps = REPS,
                      seed = 72000L + cell$id)
  rr <- r$reps
  rr$variant <- cell$variant; rr$share <- cell$share; rr$N <- cell$N; rr$c_bm <- cell$c_bm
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
saveRDS(list(script = '72-ramp-persistence-cross.R', reps = REPS, smoke = SMOKE,
             date = Sys.time(), minutes = as.numeric(Sys.time() - t0, units = 'mins'),
             r_version = R.version.string, failed_cells = which(bad),
             failed_messages = unlist(res[bad]),
             versions = sapply(c('gxn1', 'nlme', 'clubSandwich'),
                               function(p) as.character(packageVersion(p)))),
        file.path(OUT, 'meta.rds'))
cat('Written:', OUT, sprintf('(%.1f min)\n', as.numeric(Sys.time() - t0, units = 'mins')))
