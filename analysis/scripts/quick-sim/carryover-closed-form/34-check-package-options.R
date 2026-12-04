## Checks of the package options added to 31-general-sigma-builder.R,
## against buildSigma() and generateData() of the package (R files
## sourced, because the host lacks some imports of the full package):
##   separate temporal parameters by process; links to PB, TV and BL;
##   non-Gompertz BR families; mean and combined moderation; reduced
##   component sets; an explicit decay rate; the draw-time shifts (BR
##   constant and trajectory scaling, TV constant and trend).
## The matrix checks compare mean vector and covariance. The shift checks
## draw with generateData() under one seed with the shift parameter off
## and on, and compare the difference of the draws with z * shift.
##
## Run from the repository root:
##   Rscript analysis/scripts/quick-sim/carryover-closed-form/34-check-package-options.R
suppressMessages({library(data.table); library(corpcor)})
for (f in c('utilities.R', 'buildtrialdesign.R', 'generateData.R')) source(file.path('R', f))
source('analysis/scripts/quick-sim/carryover-closed-form/31-general-sigma-builder.R')
load('data/extracted_bp.rda')
load('data/extracted_rp.rda')

t_wk <- diff(c(0, 4, 8, 9, 10, 11, 12, 16, 20))
e <- c(1, 1, rep(0.5, 6))
paths <- list(c(1, 1, 1, 1, 0, 0, 1, 0), c(1, 1, 1, 0, 0, 0, 0, 1))
td <- buildtrialdesign('Hybrid', 'H', cumsum(t_wk), paste0('V', 1:8), e, paths)
base <- list(N = 70, c.bm = 0.25, carryover_t1half = 0.5, c.tv = 0.8, c.pb = 0.8,
             c.br = 0.8, c.cf1t = 0.2, c.cfct = 0.1)

matrix_diff <- function(mp, ...) {
  worst <- c(mu = 0, Sigma = 0)
  pd_min <- Inf
  for (k in seq_along(paths)) {
    pk <- buildSigma(mp, extracted_rp, extracted_bp, td$trialpaths[[k]],
                     makePositiveDefinite = FALSE, stopOnNonPD = FALSE, ...)
    sp <- spec_package(mp, extracted_rp, extracted_bp, ...)
    ck <- path_clocks(t_wk, e, paths[[k]])
    me <- build_general(ck, sp, mp$carryover_t1half)
    worst <- pmax(worst, c(max(abs(pk$means - me$mu)),
                           max(abs(pk$sigma - me$Sigma)) / max(abs(me$Sigma))))
    pd_min <- min(pd_min, check_pd(me, FALSE))
  }
  c(worst, min_eig = pd_min)
}
rows <- list()
add <- function(label, w) rows[[length(rows) + 1]] <<- data.frame(
  check = label, mean_diff = w[['mu']], rel_cov_diff = w[['Sigma']],
  min_eig = w[['min_eig']])
upd <- function(...) modifyList(base, list(...))

add('baseline: refined construct, mvn', matrix_diff(base))
add('separate rho by process (0.5, 0.7, 0.9)', matrix_diff(upd(c.tv = 0.5, c.pb = 0.7, c.br = 0.9)))
add('link to PB (0.1) and TV (0.15)', matrix_diff(upd(c.bm.pb = 0.1, c.bm.tv = 0.15)))
add('link to BL (0.2)', matrix_diff(upd(c.bm.bl = 0.2)))
add('BL link under mean moderation', matrix_diff(upd(c.bm.bl = 0.2), dgp_architecture = 'mean_moderation'))
add('mean moderation (no links in matrix)', matrix_diff(base, dgp_architecture = 'mean_moderation'))
add('combined (c.bm_b 0.2, c.bm_a 0.3)', matrix_diff(upd(c.bm_a = 0.3, c.bm_b = 0.2), dgp_architecture = 'combined'))
add('combined with PB and TV links', matrix_diff(upd(c.bm_a = 0.3, c.bm_b = 0.2, c.bm.pb = 0.1, c.bm.tv = 0.1), dgp_architecture = 'combined'))
add('components pb, br', matrix_diff(base, components = c('pb', 'br')))
add('components tv, br', matrix_diff(base, components = c('tv', 'br')))
add('components br only', matrix_diff(base, components = 'br'))
add('explicit lambda_cor 3', matrix_diff(base, lambda_cor = 3))
for (fam in list(list('logistic', 1.5, 3), list('hyperbolic_tangent', 0.4, 4),
                 list('piecewise_linear_breakpoint', 4, 0.05))) {
  add(paste('BR family', fam[[1]]),
      matrix_diff(base, br_family = fam[[1]], br_p2 = fam[[2]], br_p3 = fam[[3]]))
}
res <- do.call(rbind, rows)
res$mean_diff <- signif(res$mean_diff, 3)
res$rel_cov_diff <- signif(res$rel_cov_diff, 3)
res$min_eig <- signif(res$min_eig, 3)
print(res, row.names = FALSE)
stopifnot(all(res$mean_diff < 1e-4), all(res$rel_cov_diff < 1e-5))

shift_check <- function(label, off, on, arch, scaling = 'constant') {
  k <- 1
  mp_on <- modifyList(base, on)
  mp_off <- modifyList(base, off)
  set.seed(11)
  d_off <- generateData(mp_off, extracted_rp, extracted_bp, td$trialpaths[[k]],
                        makePositiveDefinite = FALSE, stopOnNonPD = FALSE, dgp_architecture = arch,
                        moderation_scaling = scaling)
  set.seed(11)
  d_on <- generateData(mp_on, extracted_rp, extracted_bp, td$trialpaths[[k]],
                       makePositiveDefinite = FALSE, stopOnNonPD = FALSE, dgp_architecture = arch,
                       moderation_scaling = scaling)
  sp <- spec_package(mp_on, extracted_rp, extracted_bp, dgp_architecture = arch,
                     moderation_scaling = scaling)
  b <- build_general(path_clocks(t_wk, e, paths[[k]]), sp, mp_on$carryover_t1half)
  sh <- moderation_shift(b, path_clocks(t_wk, e, paths[[k]]), sp)
  z <- (d_on$bm - extracted_bp$m[extracted_bp$cat == 'bm']) / extracted_bp$sd[extracted_bp$cat == 'bm']
  cols <- as.vector(outer(td$trialpaths[[k]]$timeptnames, c('tv', 'pb', 'br'), paste, sep = '.'))
  diff <- as.matrix(d_on[, ..cols]) - as.matrix(d_off[, ..cols])
  pred <- outer(z, sh[-(1:2)])
  data.frame(check = label, max_abs_shift = signif(max(abs(sh)), 3),
             max_abs_diff = signif(max(abs(diff - pred)), 3))
}
sc <- rbind(
  shift_check('BR constant, mean moderation', list(c.bm = 0), list(c.bm = 0.45), 'mean_moderation'),
  shift_check('BR trajectory, mean moderation', list(c.bm = 0), list(c.bm = 0.45), 'mean_moderation', 'trajectory'),
  shift_check('BR constant, combined', list(c.bm_a = 0, c.bm_b = 0.2), list(c.bm_a = 0.4, c.bm_b = 0.2), 'combined'),
  shift_check('BR trajectory, combined', list(c.bm_a = 0, c.bm_b = 0.2), list(c.bm_a = 0.4, c.bm_b = 0.2), 'combined', 'trajectory'),
  shift_check('TV constant (b.bm.tv)', list(), list(b.bm.tv = 0.3), 'mvn'),
  shift_check('TV trend (b.bm.tv.trend)', list(), list(b.bm.tv.trend = 0.3), 'mvn'))
print(sc, row.names = FALSE)
stopifnot(all(sc$max_abs_diff < 1e-8), all(sc$max_abs_shift > 0))
cat('\nAll package-option checks passed.\n')
