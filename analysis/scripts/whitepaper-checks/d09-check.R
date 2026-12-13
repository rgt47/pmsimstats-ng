time_part <- function(weeks, on, phi, nu = 0) {
  a <- ifelse(on == 1, 1 / sum(on), -1 / sum(1 - on))
  A <- (1 - nu) * phi^abs(outer(weeks, weeks, '-')) + nu * diag(length(weeks))
  drop(t(a) %*% A %*% a)
}
co_w <- seq(2.5, 20, by = 2.5)
co_on <- c(1, 1, 1, 1, 0, 0, 0, 0)
hy_w <- c(4, 8, 9, 10, 11, 12, 16, 20)
hy_on <- list(
  p1 = c(1, 1, 1, 1, 0, 0, 1, 0),
  p2 = c(1, 1, 1, 1, 0, 0, 0, 1),
  p3 = c(1, 1, 1, 0, 0, 0, 1, 0),
  p4 = c(1, 1, 1, 0, 0, 0, 0, 1))
alt_on <- c(1, 0, 1, 0, 1, 0, 1, 0)
run <- function(label, phi, nu) {
  co <- time_part(co_w, co_on, phi, nu)
  hy <- vapply(hy_on, function(o) time_part(hy_w, o, phi, nu), numeric(1))
  alt <- time_part(co_w, alt_on, phi, nu)
  cat(label, '\n  CO', round(co, 3), ' alt', round(alt, 3), '\n  hybrid',
      round(hy, 3), '\n  ratio', round(hy / co, 3), '\n')
}
run('CSP563 phi .975 nu .10', 0.975, 0.10)
run('docs39 rho .8 nu .20', 0.8, 0.20)
run('extended rho .7 nu 0', 0.7, 0)
run('docs68 rho .8 nu 0', 0.8, 0)
cat('AR1 rho .7 at lags 1,4,16:', round(0.7^c(1, 4, 16), 3), '\n')
# band quantities, decaying rule
tsd <- list(p1 = c(1, 2, 4), p2 = c(1, 2, 6), p3 = c(1, 2, 3, 4),
            p4 = c(1, 2, 3, 7))
gbar <- function(h) vapply(tsd, function(s) mean(2^(-s / h)), numeric(1))
for (h in c(0.1, 0.2, 0.5, 1, 2)) {
  G <- 1 - gbar(h)
  cat('h', h, 'G', round(G, 3), 'pooled',
      round(sum(c(18, 18, 17, 17) * G) / 70, 3), '\n')
}
cat('slope scale', 0.25 * 8 / 15.36, '\n')
# CSP563 translation
cat('slopes per 10 mmHg c .25, .45:', -0.25 * 8 / 14.2 * 10, -0.45 * 8 / 14.2 * 10, '\n')
cat('cbm for -14:', 14 / 10 * 14.2 / 8, '\n')
cat('MCSE .5 R=500', sqrt(.25 / 500), ' p=.05 R=2000', sqrt(.05 * .95 / 2000), '\n')
# Dbc path 3 at h=1 and half-life .5 path 1
cat(0.5^c(1, 2, 3, 4), '\n')
