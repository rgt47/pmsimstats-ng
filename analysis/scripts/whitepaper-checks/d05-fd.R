fd <- function(d, h, rho) (1 - 2^(-d / h))^2 * (1 + rho^d) / (1 - rho^d)
d <- seq(0.01, 40, by = 0.01)
for (rho in c(0.8, 0.7)) {
  for (h in c(0.25, 0.5, 1, 2)) {
    v <- fd(d, h, rho)
    i <- which.max(v)
    cat('rho', rho, 'h', h, 'argmax', d[i], 'max', round(v[i], 4), 'f(40)', round(v[length(v)], 4), '\n')
  }
}
