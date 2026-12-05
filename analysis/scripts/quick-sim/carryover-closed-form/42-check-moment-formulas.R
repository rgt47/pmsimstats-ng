## SUPERSEDED (2026-12-04): the computation now runs on gxn1; see inst/tinytest/test-moment-formulas.R in the gxn1 package.
## Kept so that the stored outputs can be traced to the code that produced them.
## Numerical checks of the formulas stated in sections 2.5, 3.7 and 4 of
## paper 01.
##   1. Var(Delta) from the builder equals the compound-symmetry formula
##      (original construct, arm A), every path of three designs;
##   2. Var(Delta) does not depend on the half-life (arms A and C);
##   3. E[contrast] = theta + carryover + placebo + natural-history parts
##      in every stored treatment-effect cell;
##   4. the mean off-drug profile of the decaying rule increases with the
##      half-life on every path with an off-drug visit after exposure, and
##      the stored closed-form power does not increase with the half-life;
##   5. the factored feasibility bound of the separable structure,
##      [K^-1]_33 g' A^-1 g, equals the direct (u' M^-1 u)^-1.
##
## Run from the repository root:
##   Rscript analysis/scripts/quick-sim/carryover-closed-form/42-check-moment-formulas.R
suppressMessages({library(data.table); library(MASS)})
here04 <- 'analysis/scripts/quick-sim/hendrickson-problems/04-power-simulation.R'
keep <- c('RHO', 'C1', 'CX', 'N_TOTAL', 'bm_m', 'bm_sd', 'bl_m', 'bl_sd',
          'gomp', 'designs', 'path_info', 'build')
dgp <- new.env()
for (e in parse(here04)) {
  if (is.call(e) && identical(e[[1]], as.name('<-')) && is.name(e[[2]]) &&
      as.character(e[[2]]) %in% keep) eval(e, dgp)
}
source('analysis/scripts/quick-sim/carryover-closed-form/31-general-sigma-builder.R')
use_general_builder(dgp)
dgp$designs[['2-cycle']] <- list(
  t_wk = rep(2.5, 8), e = rep(0.5, 8),
  paths = list(c(1, 1, 0, 0, 1, 1, 0, 0), c(0, 0, 1, 1, 0, 0, 1, 1)))
n <- 8L
wts <- function(on) ifelse(on, 1 / sum(on), -1 / sum(!on))
sigma_s <- function(b) {
  ix <- unlist(b$index[c('tv', 'pb', 'br')])
  L <- cbind(diag(n), diag(n), diag(n))
  list(C = L %*% b$Sigma[ix, ix] %*% t(L), b = b)
}

cs_formula <- function(a, eta, b, rho, c1, cx) {
  sd_of <- function(nm) b$sd[b$index[[nm]]]
  s_tv <- sd_of('tv')[1]; s_br <- sd_of('br')[1]
  s_pb <- max(sd_of('pb') / ifelse(eta > 0, eta, NA), na.rm = TRUE)
  m1 <- sum(a); m2 <- sum(a^2); me <- sum(a * eta)
  mee <- sum(a^2 * eta^2); m2e <- sum(a^2 * eta)
  (s_tv^2 + s_br^2) * (rho * m1^2 + (1 - rho) * m2) +
    s_pb^2 * (rho * me^2 + (1 - rho) * mee) +
    2 * s_tv * s_br * (cx * m1^2 + (c1 - cx) * m2) +
    2 * (s_tv + s_br) * s_pb * (cx * m1 * me + (c1 - cx) * m2e)
}

d1 <- 0; v_th <- 0
for (dn in c('Hybrid', 'CO', '2-cycle')) {
  d <- dgp$designs[[dn]]
  for (od in d$paths) {
    pi <- dgp$path_info(d$t_wk, d$e, od)
    a <- wts(pi$on)
    vars <- sapply(c(0, 0.1, 0.2, 0.5, 1, 2), function(th) {
      b <- dgp$build(pi, 'A', 0.25, th, 'recursive')
      drop(t(a) %*% sigma_s(b)$C %*% a)
    })
    v_th <- max(v_th, diff(range(vars)))
    b <- dgp$build(pi, 'A', 0.25, 0.2, 'recursive')
    f <- cs_formula(a, d$e, b, dgp$RHO, dgp$C1, dgp$CX)
    d1 <- max(d1, abs(f - vars[3]) / vars[3])
    varsC <- sapply(c(0, 0.2, 1), function(th) {
      bc <- dgp$build(pi, 'C', 0.25, th, 'anchored')
      drop(t(a) %*% sigma_s(bc)$C %*% a)
    })
    v_th <- max(v_th, diff(range(varsC)))
  }
}
cat('1. Largest relative difference, builder against the compound-symmetry formula:',
    signif(d1, 3), '\n')
cat('2. Largest range of Var(Delta) over half-lives 0 to 2 weeks (arms A and C):',
    signif(v_th, 3), '\n')
stopifnot(d1 < 1e-8, v_th < 1e-10)

te <- fread('analysis/data/quick-sim/carryover-closed-form/matrix-cells/te-closed-form.csv')
dr <- te[scenario == 'drug']
dec <- max(abs(dr$estimate - (dr$theta + dr$carry_part + dr$pb_part + dr$tv_part)))
cat('3. Largest difference, estimate against theta + carryover + PB + TV parts, over',
    nrow(dr), 'drug cells:', signif(dec, 3), '\n')
stopifnot(dec < 1e-9)

gbar <- function(pi, th) {
  tsd <- pi$tsd; first_on <- which(pi$on)[1]
  off <- !pi$on & seq_along(pi$on) > first_on
  if (!any(off)) return(NA_real_)
  mean(2^(-tsd[off] / th))
}
up <- TRUE; npaths <- 0
for (dn in c('Hybrid', 'CO', '2-cycle')) {
  d <- dgp$designs[[dn]]
  for (od in d$paths) {
    pi <- dgp$path_info(d$t_wk, d$e, od)
    g <- sapply(c(0.1, 0.2, 0.5, 1, 2, 4), function(th) gbar(pi, th))
    if (!anyNA(g)) { npaths <- npaths + 1; up <- up && all(diff(g) > 0) }
  }
}
cat('4a. Mean off-drug profile strictly increasing in the half-life on', npaths,
    'paths with an off-drug visit after exposure:', up, '\n')
stopifnot(up)
ic <- fread('analysis/data/quick-sim/carryover-closed-form/matrix-cells/int-closed-form.csv')
pw <- ic[rule == 'graded' & variant == 'E9' & t_half > 0][order(design, construct, t_half)]
mono <- pw[, .(ok = all(diff(power) <= 1e-9)), by = .(design, construct)]
cat('4b. Stored graded-rule E9 power non-increasing in the half-life (0.1 to 2 weeks):\n')
print(mono)
stopifnot(all(mono$ok))

d <- dgp$designs$Hybrid
w <- cumsum(d$t_wk)
A <- 0.8^abs(outer(w, w, '-'))
c1 <- 0.2
K <- (1 - c1) * diag(3) + c1 * matrix(1, 3, 3)
g <- c(0, 0, 0.3, 1, 1, 0.5, 0.2, 0)
u <- kronecker(c(0, 0, 1), g)
direct <- drop(t(u) %*% solve(kronecker(K, A)) %*% u)
fact <- (1 + c1) / ((1 - c1) * (1 + 2 * c1)) * drop(t(g) %*% solve(A) %*% g)
cat('5. Factored against direct bound term:', signif(direct, 8), signif(fact, 8),
    '; eigenvalues of K:', round(eigen(K)$values, 4), '\n')
stopifnot(abs(direct - fact) < 1e-9)
cat('\nAll checks passed.\n')
