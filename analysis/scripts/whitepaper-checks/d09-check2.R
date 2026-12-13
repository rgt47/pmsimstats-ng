pw <- function(b, se) {
  z <- abs(b) / se
  pnorm(z - 1.96) + pnorm(-z - 1.96)
}
cat('A', round(pw(0.1302, 0.0507), 3), '\n')
cat('C', round(pw(0.0982, 0.0517), 3), '\n')
cat('D', round(pw(0.1302, 0.0531), 3), '\n')
cat('SE A', 6.376 / (15.36 * sqrt(67)), '\n')
cat('N factor 1/G^2', round(1 / c(1, .991, .906, .754, .551)^2, 2), '\n')
cat('70 x 1.76', 70 * 1.76, ' 90 x 1.22', 90 * 1.22, '\n')
cat('Cor A', round(-2 / sqrt(44.13), 3), ' D', round(-2 / sqrt(48.13), 3), '\n')
