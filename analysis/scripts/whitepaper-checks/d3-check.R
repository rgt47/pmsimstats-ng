modg <- function(t, m, d, r) {
  m * (exp(-d * exp(-r * t)) - exp(-d)) / (1 - exp(-d))
}
m <- 10.986; d <- 5; r <- 0.42
cat('inflection', log(d) / r, '\n')
half <- function(f) uniroot(function(t) modg(t, m, d, r) - f * m, c(0.01, 40))$root
cat('half', half(0.5), '90pct', half(0.9), '\n')
cat('frac at inflection', (exp(-1) - exp(-5)) / (1 - exp(-5)), '\n')
cat('week12 frac', modg(12, m, d, r) / m, '\n')
cat('G(4) with 10.99', modg(4, 10.99, 5, 0.42), modg(4, 10.99, 5, 0.42) / 10.99, '\n')
mu <- 10.187
cat('comp/anch wk11,12,20', mu * 0.5, mu * 0.5^3 / 2^0 / 1, mu * 0.5^2, mu * 0.5^4, '\n')
cat('ar1', 0.7^1, 0.7^4, 0.7^16, 0.7^1 / 0.7^16, 0.1 / 0.7^16, '\n')
cat('coupling 0.45 half-life 1', 0.45, 0.45 * 0.5, 0.45 * 0.25, '\n')
cat('pk', 0.5^(24 / 2.3 / 5 * 0 + 5), 1 - 0.5^5, 0.1 * 168, 0.2 * 168, 0.5 * 168, 0.5 * 168 / 2.3, '\n')
cat('step 2^-10', 2^-10, '\n')
cat('rel reduction 0.895 vs 0.637', 1 - 0.637 / 0.895, 1 - 1.099 / 1.326, 1 - 3.464 / 4.282, '\n')
cat('sd of sample sd N=70', 1 / sqrt(2 * 69), '\n')
cat('0.7 over 0.04 power loss', 0.721 - 0.681, '\n')
