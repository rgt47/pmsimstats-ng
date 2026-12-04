## Benchmark of the four simulation code paths on matched settings
## (docs/84 section 6, step 0). One 'replicate' is one simulated trial:
## generate every path, bind the paths, fit the implementation's own
## lme_analysis(). Generation alone is also timed.
##
## Implementations: original, original-extended, package (R/), tidyverse.
## Not benchmarked here: the builder-based drivers (31-general-sigma-
## builder.R with the draw_path() of 04), which use a different data draw.
##
## Run from the repository root, with BLAS threads fixed:
##   VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
##   Rscript analysis/scripts/quick-sim/benchmark/01-benchmark-implementations.R \
##     [--reps 60] [--blocks 3] [--workers 8] [--quick]
suppressPackageStartupMessages({
  library(data.table); library(tibble); library(dplyr); library(tidyr)
  library(purrr); library(nlme); library(MASS); library(Matrix)
  library(corpcor); library(parallel)
})
args <- commandArgs(trailingOnly = TRUE)
opt <- function(k, d) if (k %in% args) as.integer(args[which(args == k) + 1]) else d
REPS <- opt('--reps', 60L); BLOCKS <- opt('--blocks', 3L)
WORKERS <- opt('--workers', 8L)
QUICK <- '--quick' %in% args
if (QUICK) { REPS <- 6L; BLOCKS <- 2L }
N_TOTAL <- 70L
out_dir <- 'analysis/data/quick-sim/benchmark'
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

here <- function(...) file.path('implementations', ...)
load_env <- function(files) {
  e <- new.env(parent = globalenv())
  for (f in files) sys.source(f, envir = e)
  e
}
env <- list(
  original = load_env(list.files(here('original', 'R'), full.names = TRUE)),
  extended = load_env(list.files(here('original-extended', 'R'), full.names = TRUE)),
  package = load_env(file.path('R', c('utilities.R', 'buildtrialdesign.R',
    'generateData.R', 'censordata.R', 'lme_analysis.R'))),
  tidyverse = load_env(here('tidyverse', 'R', 'functions.R')))

make_designs <- function(build_fn) {
  list(
    CO = build_fn(name_longform = 'traditional crossover', name_shortform = 'CO',
      timepoints = cumsum(rep(2.5, 8)),
      timeptnames = c(paste0('COa', 1:4), paste0('COb', 1:4)),
      expectancies = rep(0.5, 8),
      ondrug = list(pathA = c(1,1,1,1,0,0,0,0), pathB = c(0,0,0,0,1,1,1,1))),
    Hybrid = build_fn(name_longform = 'primary N-of-1 design', name_shortform = 'Nof1',
      timepoints = c(4, 8, 9, 10, 11, 12, 16, 20),
      timeptnames = c('OL1','OL2','BD1','BD2','BD3','BD4','COd','COp'),
      expectancies = c(1,1,0.5,0.5,0.5,0.5,0.5,0.5),
      ondrug = list(pathA = c(1,1,1,1,0,0,1,0), pathB = c(1,1,1,1,0,0,0,1),
                    pathC = c(1,1,1,0,0,0,1,0), pathD = c(1,1,1,0,0,0,0,1))),
    OLBDC = build_fn(name_longform = 'open label + blinded discontinuation',
      name_shortform = 'OL+BDC',
      timepoints = c(4, 8, 12, 16, 17, 18, 19, 20),
      timeptnames = c('OL1','OL2','OL3','OL4','BD1','BD2','BD3','BD4'),
      expectancies = c(1,1,1,1,0.5,0.5,0.5,0.5),
      ondrug = list(pathA = c(1,1,1,1,1,1,0,0), pathB = c(1,1,1,1,1,0,0,0))))
}
designs <- list(
  original = make_designs(env$original$buildtrialdesign),
  extended = make_designs(env$extended$buildtrialdesign),
  package = make_designs(env$package$buildtrialdesign))
designs$tidyverse <- lapply(designs$extended, function(d) {
  d$trialpaths <- lapply(d$trialpaths, function(p) { p$timepoint_name <- p$timeptnames; p })
  d
})

resp_dt <- data.table(cat = c('tv', 'pb', 'br'), max = c(10.98604, 6.50647, 10.98604),
                      disp = c(5, 5, 5), rate = c(0.42, 0.35, 0.42), sd = c(5, 2, 5))
bl_dt <- data.table(cat = c('bm', 'BL'), m = c(0, 70), sd = c(1, 10))
resp_tbl <- as_tibble(resp_dt); bl_tbl <- as_tibble(bl_dt)
make_mp <- function(N, c_bm, t_half) data.table(N = N, c.bm = c_bm,
  carryover_t1half = t_half, c.tv = 0.7, c.pb = 0.7, c.br = 0.7,
  c.cf1t = 0.1, c.cfct = 0.05)

gen_one <- function(impl, design, t_half, c_bm = 0.3) {
  tps <- designs[[impl]][[design]]$trialpaths
  nP <- length(tps)
  Ns <- N_TOTAL %/% nP + c(rep(1, N_TOTAL %% nP), rep(0, nP - N_TOTAL %% nP))
  parts <- lapply(seq_len(nP), function(k) {
    mp <- make_mp(Ns[k], c_bm, t_half)
    d <- switch(impl,
      tidyverse = env$tidyverse$generate_data(mp, resp_tbl, bl_tbl, tps[[k]],
        empirical = FALSE, make_positive_definite = TRUE, dgp_architecture = 'mvn'),
      original = env$original$generateData(mp, resp_dt, bl_dt, tps[[k]],
        empirical = FALSE, makePositiveDefinite = TRUE),
      env[[impl]]$generateData(mp, resp_dt, bl_dt, tps[[k]], empirical = FALSE,
        makePositiveDefinite = TRUE, dgp_architecture = 'mvn'))
    d <- as.data.table(d); d[, path := k]; d
  })
  rbindlist(parts, fill = TRUE)
}
fit_one <- function(impl, design, t_half, dat) {
  op <- list(useDE = TRUE, t_random_slope = FALSE, full_model_out = FALSE,
             carryover_t1half = if (t_half > 0) t_half else 1,
             simplecarryover = FALSE, carryover_scalefactor = 1)
  tps <- designs[[impl]][[design]]$trialpaths
  if (impl == 'tidyverse') {
    tps <- lapply(tps, function(p) { p$timepoint_name <- NULL; p })
    dat <- as_tibble(dat)
  }
  fn <- if (impl == 'tidyverse') env$tidyverse$lme_analysis else env[[impl]]$lme_analysis
  fn(tps, dat, op)
}
trial <- function(impl, design, t_half, fit = TRUE) {
  d <- gen_one(impl, design, t_half)
  if (fit) fit_one(impl, design, t_half, d) else invisible(d)
}

time_block <- function(impl, design, t_half, fit) {
  set.seed(1)
  as.numeric(system.time(for (i in seq_len(REPS)) trial(impl, design, t_half, fit))['elapsed']) / REPS
}
cells <- CJ(impl = names(env), design = c('CO', 'Hybrid', 'OLBDC'),
            t_half = c(0, 0.5, 1), sorted = FALSE)
if (QUICK) cells <- cells[design == 'Hybrid' & t_half == 0.5]

cat('reps per block', REPS, ' blocks', BLOCKS, ' cells', nrow(cells), '\n')
res <- rbindlist(lapply(seq_len(nrow(cells)), function(i) {
  cl <- cells[i]
  run <- function(fit) tryCatch(
    median(vapply(seq_len(BLOCKS), function(b) time_block(cl$impl, cl$design, cl$t_half, fit), 0)),
    error = function(e) NA_real_)
  g <- run(FALSE); f <- run(TRUE)
  err <- tryCatch({ trial(cl$impl, cl$design, cl$t_half, TRUE); '' },
                  error = function(e) conditionMessage(e))
  cat(sprintf('%-9s %-6s th=%.1f  gen %.4f s  gen+fit %.4f s %s\n', cl$impl, cl$design,
              cl$t_half, g, f, if (nzchar(err)) paste('ERR:', substr(err, 1, 60)) else ''))
  cbind(cl, sec_gen = g, sec_gen_fit = f, fit_error = err)
}))
res[, sec_fit := sec_gen_fit - sec_gen]
fwrite(res, file.path(out_dir, 'per-replicate-timing.csv'))

if (!QUICK) {
  cat('\nparallel scaling (Hybrid, t_half 0.5, ', WORKERS * REPS, ' trials)\n')
  scal <- rbindlist(lapply(names(env), function(impl) {
    n_tot <- WORKERS * REPS
    f <- function(i) { set.seed(i); trial(impl, 'Hybrid', 0.5, TRUE); NULL }
    t1 <- system.time(for (i in seq_len(n_tot)) f(i))['elapsed']
    tw <- system.time(mclapply(seq_len(n_tot), f, mc.cores = WORKERS))['elapsed']
    cat(sprintf('%-9s 1 worker %.1f s  %d workers %.1f s  speedup %.1f\n', impl, t1,
                WORKERS, tw, t1 / tw))
    data.table(impl = impl, trials = n_tot, workers = WORKERS,
               sec_1 = as.numeric(t1), sec_w = as.numeric(tw), speedup = as.numeric(t1 / tw))
  }))
  fwrite(scal, file.path(out_dir, 'parallel-scaling.csv'))
}
sink(file.path(out_dir, 'session-info.txt')); print(sessionInfo()); sink()
cat('done\n')
