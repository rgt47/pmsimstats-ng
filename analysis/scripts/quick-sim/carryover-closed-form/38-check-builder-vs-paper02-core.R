## Compares build_general() with the covariance builder that paper 02's
## driver actually uses (implementations/tidyverse/R/functions.R,
## build_sigma_matrix()), under paper 02's own settings: the published
## response set, rho = 0.7 for all three processes, c.cf1t = c.cfct = 0.2,
## the five design presets of simulation-core.R, three carryover forms
## (exponential, linear, Weibull 0.7), two half-lives, and both the
## covariance and mean-moderation architectures. Script 33 used rho 0.8
## and c.cfct 0.1 and so did not cover these settings.
##
## Run from the repository root:
##   Rscript analysis/scripts/quick-sim/carryover-closed-form/38-check-builder-vs-paper02-core.R
suppressMessages({
  library(data.table); library(tibble); library(dplyr); library(tidyr)
  library(purrr); library(nlme); library(corpcor)
})
source('implementations/tidyverse/R/functions.R')
core <- parse('analysis/scripts/carryover-sensitivity/simulation-core.R')
for (ex in core) {
  if (is.call(ex) && identical(ex[[1]], as.name('<-')) && is.name(ex[[2]]) &&
      as.character(ex[[2]]) %in% c('design_preset', 'build_design_set')) eval(ex)
}
source('analysis/scripts/quick-sim/carryover-closed-form/31-general-sigma-builder.R')
load('data/extracted_rp.rda'); load('data/extracted_bp.rda')
rp <- extracted_rp[match(c('tv', 'pb', 'br'), extracted_rp$cat), ]
bp <- extracted_bp[match(c('bm', 'BL'), extracted_bp$cat), ]

decay_of <- function(form, shape) switch(form, exponential = decay_exponential,
  linear = decay_linear, weibull = decay_weibull(shape))
grid <- CJ(design = c('OL', 'CO', 'MCO', 'OLBDC', 'Hybrid'),
           form = c('exponential', 'linear', 'weibull'), th = c(0.2, 1),
           arch = c('mvn', 'mean_moderation'), cross = c('decaying', 'separable'),
           sorted = FALSE)
res <- vector('list', nrow(grid))
for (k in seq_len(nrow(grid))) {
  g <- grid[k]
  pre <- design_preset(g$design)
  ds <- build_design_set(g$design)
  shape <- if (g$form == 'weibull') 0.7 else 1
  mp <- list(N = 70, c.bm = 0.2, carryover_t1half = g$th,
             carryover_form = g$form, weibull_shape = shape,
             c.tv = 0.7, c.pb = 0.7, c.br = 0.7, c.cf1t = 0.2, c.cfct = 0.2)
  worst <- c(mu = 0, Sigma = 0)
  for (p in seq_along(ds)) {
    old <- build_sigma_matrix(mp, rp, bp, ds[[p]], dgp_architecture = g$arch,
                              stop_on_nonpd = FALSE)
    ck <- path_clocks(diff(c(0, pre$timepoints)), pre$expectancies, pre$ondrug[[p]])
    sp <- spec_package(mp, rp, bp, g$arch)
    sp$cross <- g$cross
    sp$decay <- decay_of(g$form, shape)
    new <- build_general(ck, sp, g$th)
    worst <- pmax(worst, c(max(abs(old$means - new$mu)),
                           max(abs(old$sigma - new$Sigma)) / max(abs(new$Sigma))))
  }
  res[[k]] <- as.list(worst)
}
cmp <- cbind(grid, rbindlist(res))
cat('Cells:', nrow(cmp), '\nLargest differences by cross-factor form (mean, relative covariance):\n')
print(cmp[, .(mu = signif(max(mu), 3), Sigma = signif(max(Sigma), 3)), by = .(cross, arch)])
print(cmp[Sigma > 1e-8 | mu > 1e-8, .N, by = .(cross, arch, form)])

stopifnot(all(cmp$mu < 1e-10), all(cmp$Sigma < 1e-12))

## Negative control: the comparison must detect a builder with the wrong
## cross-factor constant (c.cfct = 0.1, the value paper 02's core used
## before the docs/61 fix) and a different decay form.
g <- grid[design == 'Hybrid' & form == 'linear' & th == 1 & arch == 'mvn' &
            cross == 'decaying']
pre <- design_preset('Hybrid'); ds <- build_design_set('Hybrid')
mp <- list(N = 70, c.bm = 0.2, carryover_t1half = 1, carryover_form = 'linear',
           weibull_shape = 1, c.tv = 0.7, c.pb = 0.7, c.br = 0.7,
           c.cf1t = 0.2, c.cfct = 0.2)
old <- build_sigma_matrix(mp, rp, bp, ds[[1]], stop_on_nonpd = FALSE)
ck <- path_clocks(diff(c(0, pre$timepoints)), pre$expectancies, pre$ondrug[[1]])
mp_bad <- modifyList(mp, list(c.cfct = 0.1))
bad_c <- build_general(ck, spec_package(mp_bad, rp, bp, 'mvn'), 1)
bad_d <- build_general(ck, spec_package(mp, rp, bp, 'mvn'), 1)
d_c <- max(abs(old$sigma - bad_c$Sigma)) / max(abs(bad_c$Sigma))
d_d <- max(abs(old$means - bad_d$mu))
cat('\nNegative control: wrong c.cfct gives relative covariance difference',
    signif(d_c, 3), '; exponential decay in place of linear gives mean',
    'difference', signif(d_d, 3), '\n')
stopifnot(d_c > 1e-3, d_d > 1e-3)
cat('All paper 02 core comparisons passed.\n')
