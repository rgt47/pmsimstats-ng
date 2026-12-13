g <- function(t, m, d, r) m * (exp(-d * exp(-r * t)) - exp(-d)) / (1 - exp(-d))
w <- c(4, 8, 9, 10, 11, 12, 16, 20)
paths <- list(
  p1 = c(1, 1, 1, 1, 0, 0, 1, 0),
  p2 = c(1, 1, 1, 1, 0, 0, 0, 1),
  p3 = c(1, 1, 1, 0, 0, 0, 1, 0),
  p4 = c(1, 1, 1, 0, 0, 0, 0, 1)
)
clocks <- function(on, w) {
  tod <- tsd <- numeric(length(w))
  start <- 0
  last_on <- NA
  prev_w <- 0
  ever <- FALSE
  for (i in seq_along(w)) {
    if (on[i] == 1) {
      if (i == 1 || on[i - 1] == 0) start <- prev_w
      tod[i] <- w[i] - start
      ever <- TRUE
      last_on <- w[i]
      tsd[i] <- 0
    } else {
      tod[i] <- 0
      tsd[i] <- if (ever) w[i] - last_on else 0
    }
    prev_w <- w[i]
  }
  list(tod = tod, tsd = tsd)
}
for (p in names(paths)) {
  cl <- clocks(paths[[p]], w)
  cat(p, 'on', sum(paths[[p]]), 'off', sum(1 - paths[[p]]), '\n')
  cat('  tod', cl$tod, '\n  tsd', cl$tsd, '\n')
  dbc <- ifelse(paths[[p]] == 1, 1, 2^(-cl$tsd / 0.2))
  cat('  Dbc0.2', signif(dbc, 3), '\n')
}
cat('2^-5', 2^-5, '2^-10', 2^-10, '2^-15', 2^-15, '2^-20', 2^-20, '\n')
cat('exp(-ln2*4/0.2)', exp(-log(2) * 4 / 0.2), '\n')
cat('0.7^1 0.7^4 0.7^16', 0.7, 0.7^4, 0.7^16, '\n')
cat('BR fraction at 12 wk', g(12, 1, 5, 0.42), '\n')
cat('BR at t_od 4, 8, 9, 10', g(c(4, 8, 9, 10), 10.986, 5, 0.42), '\n')
cat('TV (6.506, 5, .35) at 4, 8', g(c(4, 8), 6.506, 5, 0.35), '\n')
mu_last <- g(10, 10.986, 5, 0.42)
cat('anchored carryover p1 week 11, 12, hl 0.2:', mu_last * 2^(-c(1, 2) / 0.2), '\n')
cat('anchored carryover p1 week 11, 12, hl 1:', mu_last * 2^(-c(1, 2) / 1), '\n')
mcse <- function(p, n) sqrt(p * (1 - p) / n)
cat('MCSE .05:', sapply(c(250, 500, 1000, 2000, 11000, 12000), function(n) round(mcse(.05, n), 4)), '\n')
cat('MCSE .5:', sapply(c(250, 500, 1000), function(n) round(mcse(.5, n), 4)), '\n')
cat('band 12000', 0.05 + c(-2, 2) * mcse(.05, 12000), 'band 11000', 0.05 + c(-2, 2) * mcse(.05, 11000), '\n')
cat('MCSE .663/.351 at 1000', mcse(.663, 1000), mcse(.351, 1000), '\n')
cat('alloc', 18 + 18 + 17 + 17, '\n')
cat('CSP slopes', -0.25 * 8 / 14.2 * 10, -0.45 * 8 / 14.2 * 10, 14 * 14.2 / (10 * 8), '\n')
cat('ratio 530/293', 530 / 293, 'diff', 530 - 285, 530 - 293, '\n')
cat('ln2/0.2', log(2) / 0.2, 'lambda for 0.1', log(2) / 0.1, '\n')
cat('residual after 7 days hl 0.1:', 2^(-1 / 0.1), 'hl 0.2:', 2^(-1/0.2), '\n')
cat('fraction left after 1 wk hl 0.1 as %', 100 * 2^(-10), '\n')
