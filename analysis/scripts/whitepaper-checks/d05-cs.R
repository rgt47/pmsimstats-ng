csf <- function(n, non, rho = 0.7, c1 = 0.2, cx = 0.1) {
  J <- matrix(1, 3, 3); I <- diag(3)
  K1 <- (1 - rho) * I + (c1 - cx) * (J - I)
  K2 <- rho * I + cx * (J - I)
  a <- solve(K1)[3, 3]; an <- solve(K1 + n * K2)[3, 3]
  (a * non * (n - non) / n + an * non^2 / n)^(-1/2)
}
cat('CS formula n8 on4', round(csf(8, 4), 3), ' on1', round(csf(8, 1), 3), ' on7', round(csf(8, 7), 3), ' on5', round(csf(8,5),3), ' n16 on8', round(csf(16, 8), 3), '\n')
# numeric check n=8 on=1 and 7
num <- function(n, on, rho = 0.7, c1 = 0.2, cx = 0.1) {
  A <- matrix(rho, n, n); diag(A) <- 1; C <- matrix(cx, n, n); diag(C) <- c1
  M <- rbind(cbind(A, C, C), cbind(C, A, C), cbind(C, C, A))
  g <- c(rep(0, 2 * n), c(rep(1, on), rep(0, n - on)))
  (drop(t(g) %*% solve(M, g)))^(-1/2)
}
cat('CS numeric n8 on1', round(num(8, 1), 3), ' on7', round(num(8, 7), 3), ' on4', round(num(8,4),3), 'n16on8', round(num(16, 8), 3), '\n')
