## Compares build_general() with buildSigma() of the package for the
## refined construct (separable-in-time AR(1) within process, decaying
## cross-process block, graded link, anchored carryover; arm F of 04).
## The package files are sourced because the host lacks some imports of
## the full package. The package takes the Gompertz parameters from the extracted dataset,
## so the comparison also checks that those equal the constants of 04.
##
## Run from the repository root:
##   Rscript analysis/scripts/quick-sim/carryover-closed-form/33-check-builder-vs-package.R
suppressMessages({library(data.table); library(corpcor)})
for (f in c('utilities.R', 'buildtrialdesign.R', 'generateData.R')) {
  source(file.path('R', f))
}
source('analysis/scripts/quick-sim/carryover-closed-form/31-general-sigma-builder.R')
load('data/extracted_bp.rda')
load('data/extracted_rp.rda')
print(extracted_rp)
print(extracted_bp)
t_wk <- diff(c(0, 4, 8, 9, 10, 11, 12, 16, 20))
e <- c(1, 1, rep(0.5, 6))
paths <- list(c(1, 1, 1, 1, 0, 0, 1, 0), c(1, 1, 1, 0, 0, 0, 0, 1))
td <- buildtrialdesign(
  name_longform = 'Hybrid', name_shortform = 'H',
  timepoints = cumsum(t_wk), timeptnames = paste0('V', 1:8),
  expectancies = e, ondrug = paths)
worst <- c(mu = 0, Sigma = 0)
for (th in c(0.2, 1)) {
  mp <- list(N = 70, c.bm = 0.25, carryover_t1half = th, c.tv = 0.8,
             c.pb = 0.8, c.br = 0.8, c.cf1t = 0.2, c.cfct = 0.1)
  for (k in seq_along(paths)) {
    pk <- buildSigma(mp, extracted_rp, extracted_bp, td$trialpaths[[k]],
                     makePositiveDefinite = FALSE, dgp_architecture = 'mvn')
    ck <- path_clocks(t_wk, e, paths[[k]])
    me <- build_general(ck, spec_arm('F', 0.25), th)
    worst <- pmax(worst, c(max(abs(pk$means - me$mu)),
                           max(abs(pk$sigma - me$Sigma)) / max(abs(me$Sigma))))
  }
}
cat('Largest differences, package versus builder (mean, relative covariance):\n')
print(signif(worst, 3))
