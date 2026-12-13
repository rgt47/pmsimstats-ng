tp <- function(weeks, on, rho = 0.8, om = 0) {
  a <- ifelse(on == 1, 1 / sum(on), -1 / sum(1 - on))
  d <- abs(outer(weeks, weeks, '-'))
  A <- (1 - om) * rho^d + om * diag(length(weeks))
  drop(t(a) %*% A %*% a)
}
co <- seq(2.5, 20, by = 2.5)
hy <- c(4, 8, 9, 10, 11, 12, 16, 20)
ob <- c(4, 8, 12, 16, 17, 18, 19, 20)
hp <- list(c(1,1,1,1,0,0,1,0), c(1,1,1,1,0,0,0,1), c(1,1,1,0,0,0,1,0), c(1,1,1,0,0,0,0,1))
sw <- function(x) sum(diff(x) != 0)
for (rho in c(0.8, 0.7)) {
  cat('rho', rho, '\n')
  cat('CO', round(tp(co, c(1,1,1,1,0,0,0,0), rho), 3), '\n')
  hv <- sapply(hp, function(p) tp(hy, p, rho))
  cat('Hybrid paths', round(hv, 3), ' switches', sapply(hp, sw), '\n')
  cat('OLBDC A,B', round(tp(ob, c(1,1,1,1,1,1,0,0), rho), 3), round(tp(ob, c(1,1,1,1,1,0,0,0), rho), 3), '\n')
  cat('ABAB 11001100 @2.5', round(tp(co, c(1,1,0,0,1,1,0,0), rho), 3), '\n')
  cat('ABAB 10101010? alt @2.5', round(tp(co, c(1,0,1,0,1,0,1,0), rho), 3), '\n')
  cat('Hybrid times 11001100', round(tp(hy, c(1,1,0,0,1,1,0,0), rho), 3), ' 10101010', round(tp(hy, c(1,0,1,0,1,0,1,0), rho), 3), '\n')
  cat('ratio Hybrid/CO', round(range(hv) / tp(co, c(1,1,1,1,0,0,0,0), rho), 3), '\n')
  cat('alt/CO', round(tp(co, c(1,0,1,0,1,0,1,0), rho) / tp(co, c(1,1,1,1,0,0,0,0), rho), 3), '\n')
}
cat('CSP563-like: 0.9*0.975^d + 0.1 I\n')
cat('CO', round(tp(co, c(1,1,1,1,0,0,0,0), 0.975, 0.1), 3), '\n')
hv <- sapply(hp, function(p) tp(hy, p, 0.975, 0.1))
cat('Hybrid', round(hv, 3), 'ratio', round(range(hv) / tp(co, c(1,1,1,1,0,0,0,0), 0.975, 0.1), 3), '\n')
fd <- function(d, h, rho) (1 - 2^(-d / h))^2 * (1 + rho^d) / (1 - rho^d)
for (rho in c(0.8, 0.7)) {
  o <- sapply(c(0.25, 0.5, 1, 2), function(h) optimize(fd, c(0.05, 20), h = h, rho = rho, maximum = TRUE)$maximum)
  cat('f(d) opt spacing rho', rho, round(o, 2), ' multiple', round(o / c(0.25, 0.5, 1, 2), 2), '\n')
}
cat('balance 1/non+1/noff', 1/4+1/4, 1/5+1/3, 1/6+1/2, round((1/5+1/3)/0.5,3), round((1/6+1/2)/0.5,3), '\n')
# ceilings
ceil <- function(weeks, on, rho = 0.7, c1 = 0.2, cx = 0.1, cs = FALSE) {
  n <- length(weeks); d <- abs(outer(weeks, weeks, '-'))
  A <- if (cs) { m <- matrix(rho, n, n); diag(m) <- 1; m } else rho^d
  C <- if (cs) matrix(cx, n, n) else cx * rho^d
  diag(C) <- c1
  M <- rbind(cbind(A, C, C), cbind(C, A, C), cbind(C, C, A))
  g <- c(rep(0, 2 * n), on)
  (drop(t(g) %*% solve(M, g)))^(-1/2)
}
ce <- function(w, ps, ...) min(sapply(ps, function(p) ceil(w, p, ...)))
cop <- list(c(1,1,1,1,0,0,0,0), c(0,0,0,0,1,1,1,1))
obp <- list(c(1,1,1,1,1,1,0,0), c(1,1,1,1,1,0,0,0))
for (rho in c(0.7, 0.8)) {
  cat('covar ceilings t12=0 rho', rho, 'CO', round(ce(co, cop, rho), 3), 'Hybrid', round(ce(hy, hp, rho), 3), 'OLBDC', round(ce(ob, obp, rho), 3), '\n')
  cat('CS ceilings rho', rho, 'CO', round(ce(co, cop, rho, cs = TRUE), 3), 'Hybrid', round(ce(hy, hp, rho, cs = TRUE), 3), 'OLBDC', round(ce(ob, obp, rho, cs = TRUE), 3), '\n')
}
