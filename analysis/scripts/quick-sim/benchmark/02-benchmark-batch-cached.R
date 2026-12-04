## Batch-style generation benchmark with and without the cached covariance
## (docs/84 section 6, step 0). Mirrors generateSimulatedResults() and
## generate_simulated_results(): per cell, one generate call per path with
## N_k * n_reps participants (the replicates are split afterwards), the
## covariance built once per path when cached.
##
## Only generation is timed; fitting is the same code path in both modes
## and is timed in 01-benchmark-implementations.R. Cached variants exist
## only for the package and the tidyverse collection; the original and
## original-extended build the covariance inside every call.
##
## Run from the repository root:
##   VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
##   Rscript analysis/scripts/quick-sim/benchmark/02-benchmark-batch-cached.R \
##     [--nreps 200] [--blocks 3]
suppressPackageStartupMessages({
  library(data.table); library(tibble); library(dplyr); library(tidyr)
  library(purrr); library(nlme); library(MASS); library(Matrix); library(corpcor)
})
args <- commandArgs(trailingOnly = TRUE)
opt <- function(k, d) if (k %in% args) as.integer(args[which(args == k) + 1]) else d
NREPS <- opt('--nreps', 200L); BLOCKS <- opt('--blocks', 3L)
N_TOTAL <- 70L
out_dir <- 'analysis/data/quick-sim/benchmark'
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

src <- readLines('analysis/scripts/quick-sim/benchmark/01-benchmark-implementations.R')
keep <- c('here', 'load_env', 'env', 'make_designs', 'designs', 'resp_dt', 'bl_dt',
          'resp_tbl', 'bl_tbl', 'make_mp')
exprs <- parse(text = src)
for (ex in exprs) {
  if (is.call(ex) && identical(ex[[1]], as.name('<-')) && is.name(ex[[2]]) &&
      as.character(ex[[2]]) %in% keep) eval(ex, globalenv())
}
## designs$tidyverse is assigned with `<-` on a subassignment, so rebuild it.
designs$tidyverse <- lapply(designs$extended, function(d) {
  d$trialpaths <- lapply(d$trialpaths, function(p) { p$timepoint_name <- p$timeptnames; p })
  d
})

path_ns <- function(nP) N_TOTAL %/% nP + c(rep(1, N_TOTAL %% nP), rep(0, nP - N_TOTAL %% nP))

gen_batch <- function(impl, design, t_half, cached, c_bm = 0.3) {
  tps <- designs[[impl]][[design]]$trialpaths
  nP <- length(tps); Ns <- path_ns(nP)
  parts <- lapply(seq_len(nP), function(k) {
    mp <- make_mp(Ns[k] * NREPS, c_bm, t_half)
    cache <- NULL
    if (cached && impl == 'package') {
      cache <- env$package$buildSigma(mp, resp_dt, bl_dt, tps[[k]], TRUE,
        lambda_cor = NA, verbose = FALSE, dgp_architecture = 'mvn')
    } else if (cached && impl == 'tidyverse') {
      cache <- env$tidyverse$build_sigma_matrix(mp, resp_tbl, bl_tbl, tps[[k]],
        lambda_cor = NA, dgp_architecture = 'mvn')
    }
    d <- switch(impl,
      tidyverse = env$tidyverse$generate_data(mp, resp_tbl, bl_tbl, tps[[k]],
        empirical = FALSE, make_positive_definite = TRUE, cached_sigma = cache,
        dgp_architecture = 'mvn'),
      original = env$original$generateData(mp, resp_dt, bl_dt, tps[[k]],
        empirical = FALSE, makePositiveDefinite = TRUE),
      package = env$package$generateData(mp, resp_dt, bl_dt, tps[[k]],
        empirical = FALSE, makePositiveDefinite = TRUE, cached_sigma = cache,
        dgp_architecture = 'mvn'),
      extended = env$extended$generateData(mp, resp_dt, bl_dt, tps[[k]],
        empirical = FALSE, makePositiveDefinite = TRUE, dgp_architecture = 'mvn'))
    d <- as.data.table(d)
    d[, path := k]
    d[, replicate := rep(seq_len(NREPS), Ns[k])]
    d
  })
  rbindlist(parts, fill = TRUE)
}

modes <- rbind(
  data.table(impl = c('original', 'extended', 'package', 'tidyverse'), cached = FALSE),
  data.table(impl = c('package', 'tidyverse'), cached = TRUE))
cells <- CJ(mi = seq_len(nrow(modes)), design = c('CO', 'Hybrid', 'OLBDC'),
            t_half = c(0, 0.5, 1), sorted = FALSE)

## Sanity check: cached and uncached generation must return the same data
## under the same seed (otherwise the timings compare different work).
same <- sapply(c('package', 'tidyverse'), function(im) {
  set.seed(7); a <- gen_batch(im, 'Hybrid', 0.5, FALSE)
  set.seed(7); b <- gen_batch(im, 'Hybrid', 0.5, TRUE)
  isTRUE(all.equal(as.data.frame(a), as.data.frame(b), tolerance = 1e-12))
})
cat('cached equals uncached (same seed):', paste(names(same), same, collapse = ', '), '\n')

cat('nreps', NREPS, ' blocks', BLOCKS, ' cells', nrow(cells), '\n')
res <- rbindlist(lapply(seq_len(nrow(cells)), function(i) {
  m <- modes[cells$mi[i]]; cl <- cells[i]
  secs <- vapply(seq_len(BLOCKS), function(b) {
    set.seed(b)
    as.numeric(system.time(gen_batch(m$impl, cl$design, cl$t_half, m$cached))['elapsed'])
  }, 0)
  cat(sprintf('%-9s cached=%-5s %-6s th=%.1f  %.3f s per cell, %.5f s per replicate\n',
              m$impl, m$cached, cl$design, cl$t_half, median(secs), median(secs) / NREPS))
  data.table(impl = m$impl, cached = m$cached, design = cl$design, t_half = cl$t_half,
             nreps = NREPS, sec_cell = median(secs), sec_per_rep = median(secs) / NREPS)
}))
fwrite(res, file.path(out_dir, 'batch-generation-timing.csv'))
cat('done\n')
