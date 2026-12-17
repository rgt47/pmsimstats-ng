## 107-paper01-conventional-check.R
##
## Section 2.4 of paper 01: spec_conventional(), the usual data-generating
## process, against its definition written out directly. The built mean and
## covariance of the outcome must equal the baseline plus one process with a
## constant effect on drug and a compound-symmetry or AR(1) covariance. The
## mean shift, added after the draw, is checked on 20,000 draws per arm.
##
## Run from the repository root:
##   Rscript analysis/scripts/quick-sim/carryover-closed-form/107-paper01-conventional-check.R
suppressMessages(pkgload::load_all(Sys.getenv('GXN1_PATH', '~/prj/sfw/20-gxn1/gxn1'), quiet = TRUE))
des <- design_parallel(n_visits = 8, spacing = 2.5, expectancy = 0.5, name = 'Parallel')
w <- cumsum(des$t_wk)
for (kern in c('cs', 'ar1')) {
  sp <- spec_conventional(effect = 5, sd = 8, rho = 0.7, kernel = kern, cbm = 0.25)
  b <- build(sp, des, 0)
  for (k in seq_along(b$paths)) {
    p <- b$paths[[k]]
    nv <- length(p$index$br)
    bl <- 2L
    A <- matrix(0, nv, ncol(p$Sigma)); A[cbind(seq_len(nv), p$index$br)] <- -1; A[, bl] <- 1
    S <- A %*% p$Sigma %*% t(A); m <- drop(A %*% p$mu)
    on <- k == 1
    K <- if (kern == 'cs') 0.7 + 0.3 * diag(nv) else 0.7^abs(outer(w, w, '-'))
    S0 <- 18.48267^2 + 64 * K
    ## the mean shift is added after the draw, outside Sigma
    m0 <- 83.06897 - if (on) 5 else 0
    cat(kern, 'path', k, 'max|mean diff|', signif(max(abs(m - m0)), 3),
        'max|cov diff|', signif(max(abs(S - S0)), 3), '\n')
  }
}
sp <- spec_conventional(effect = 5, sd = 8, rho = 0.7, kernel = 'ar1', cbm = 0.25)
b <- build(sp, des, 0)
set.seed(1)
dr <- draw_paths(b, sp, des, c(20000L, 20000L), 1L, FALSE)
for (k in 1:2) {
  d <- dr[[k]]; ch <- d$Y - d$BL
  sl <- sapply(1:8, function(v) coef(lm(ch[, v] ~ d$bm))[2])
  cat('path', k, 'slope of change on biomarker, visits 1-8:', round(sl, 3), '\n')
  cat('  var of change, visit 8:', round(var(ch[, 8]), 1), '\n')
}
cat('expected slope on drug:', round(-0.25 * 8 / 15.36159, 3), ' var on drug:', 64 + 4, ' off drug:', 64, '\n')
