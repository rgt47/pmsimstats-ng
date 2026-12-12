## c_bm bound with the package buildSigma, for comparison with script 32
## (M3 P6). Bisection on the smallest eigenvalue of the correlation matrix.
suppressMessages({ library(data.table); library(purrr); library(tibble) })
Sys.setenv(PMSIM_PARAMS = Sys.getenv('PMSIM_PARAMS', 'published'))
source('R/utilities.R'); source('R/buildtrialdesign.R'); source('R/generateData.R')
source('analysis/scripts/carryover-sensitivity/simulation-core.R')
rp <- as.data.table(default_resp_param()); bp <- as.data.table(default_baseline_param())
mp <- function(c_bm, cx) data.table(N = 70, c.bm = c_bm, carryover_t1half = 0.5,
  c.tv = 0.7, c.pb = 0.7, c.br = 0.7, c.cf1t = cx, c.cfct = cx)
paths_of <- function(name) { sp <- design_preset(name)
  td <- buildtrialdesign(name_longform = name, name_shortform = name,
    timepoints = sp$timepoints, timeptnames = sp$timeptnames,
    expectancies = sp$expectancies, ondrug = sp$ondrug)
  td$trialpaths }
min_eig <- function(c_bm, th, cx, paths) min(map_dbl(paths, function(p) {
  m <- mp(c_bm, cx); m[, carryover_t1half := th]
  s <- buildSigma(m, rp, bp, p, makePositiveDefinite = FALSE, stopOnNonPD = FALSE)$sigma
  pos <- sqrt(diag(s)) > 0
  min(eigen(cov2cor(s[pos, pos, drop = FALSE]), symmetric = TRUE, only.values = TRUE)$values)
}))
bisect <- function(th, cx, paths) { lo <- 0; hi <- 1
  for (k in 1:40) { mid <- (lo + hi) / 2
    if (min_eig(mid, th, cx, paths) > 0) lo <- mid else hi <- mid }
  lo }
res <- map_dfr(c('Hybrid', 'OLBDC', 'CO'), function(d) {
  ps <- paths_of(d)
  map_dfr(c(0, 0.5), function(th) tibble(design = d, t1half = th, cx = 0.2,
    production = bisect(th, 0.2, ps)))
})
print(as.data.frame(res), digits = 4)
saveRDS(res, 'analysis/data/quick-sim/carryover-closed-form/rho-stage/cbm-bounds-production.rds')
