hy <- c(4, 8, 9, 10, 11, 12, 16, 20)
co <- seq(2.5, 20, by = 2.5)
ob <- c(4, 8, 12, 16, 17, 18, 19, 20)
tsd_of <- function(on, w) {
  out <- numeric(length(w)); last <- NA
  for (i in seq_along(w)) {
    if (on[i] == 1) { last <- w[i]; out[i] <- NA } else out[i] <- if (is.na(last)) NA else w[i] - last
  }
  out
}
gvec <- function(on, w, h) {
  ts <- tsd_of(on, w)
  g <- on * 1.0
  if (h > 0) g[on == 0 & !is.na(ts)] <- 2^(-ts[on == 0 & !is.na(ts)] / h)
  g
}
sepceil <- function(w, on, h, rho = 0.7, c1 = 0.2) {
  n <- length(w); A <- rho^abs(outer(w, w, '-'))
  K <- matrix(c1, 3, 3); diag(K) <- 1
  M <- kronecker(K, A)
  g <- c(rep(0, 2 * n), gvec(on, w, h))
  (drop(t(g) %*% solve(M, g)))^(-1/2)
}
cmin <- function(w, ps, h, ...) min(sapply(ps, function(p) sepceil(w, p, h, ...)))
hp <- list(c(1,1,1,1,0,0,1,0), c(1,1,1,1,0,0,0,1), c(1,1,1,0,0,0,1,0), c(1,1,1,0,0,0,0,1))
cop <- list(c(1,1,1,1,0,0,0,0), c(0,0,0,0,1,1,1,1))
obp <- list(c(1,1,1,1,1,1,0,0), c(1,1,1,1,1,0,0,0))
alt <- list(c(1,0,1,0,1,0,1,0), c(0,1,0,1,0,1,0,1))
abab <- list(c(1,1,0,0,1,1,0,0), c(0,0,1,1,0,0,1,1))
for (h in c(0, 0.2, 0.5, 1, 2)) {
  cat('h', h, 'Hybrid', round(cmin(hy, hp, h), 4), 'OLBDC', round(cmin(ob, obp, h), 4), 'CO', round(cmin(co, cop, h), 4),
      'ALT2.5', round(cmin(co, alt, h), 4), 'ABAB2.5', round(cmin(co, abab, h), 4),
      'ALT4', round(cmin(seq(4, 32, by = 4), alt, h), 4), 'ALT1', round(cmin(1:8, alt, h), 4), '\n')
}
