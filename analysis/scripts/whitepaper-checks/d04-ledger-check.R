# Closed-form checks for D4. Deterministic. Run from any directory.
designs <- list(
  Hybrid = list(
    w = c(4, 8, 9, 10, 11, 12, 16, 20),
    on = rbind(c(1,1,1,1,0,0,1,0), c(1,1,1,1,0,0,0,1),
               c(1,1,1,0,0,0,1,0), c(1,1,1,0,0,0,0,1)),
    tsd = rbind(c(0,0,0,0,1,2,0,4), c(0,0,0,0,1,2,6,0),
                c(0,0,0,1,2,3,0,4), c(0,0,0,1,2,3,7,0))),
  OLBDC = list(
    w = c(4, 8, 12, 16, 17, 18, 19, 20),
    on = rbind(c(1,1,1,1,1,1,0,0), c(1,1,1,1,1,0,0,0)),
    tsd = rbind(c(0,0,0,0,0,0,1,2), c(0,0,0,0,0,1,2,3))),
  CO = list(
    w = seq(2.5, 20, by = 2.5),
    on = rbind(c(1,1,1,1,0,0,0,0), c(0,0,0,0,1,1,1,1)),
    tsd = rbind(c(0,0,0,0,2.5,5,7.5,10), c(0,0,0,0,0,0,0,0))))
gvec <- function(on, tsd, th, rule) {
  g <- numeric(length(on))
  for (t in seq_along(on)) {
    if (on[t] == 1) g[t] <- 1
    else if (tsd[t] > 0 && th > 0) g[t] <- if (rule == 'step') 1 else 2^(-tsd[t] / th)
  }
  g
}
mat <- function(w, kind, rho, c1, cx) {
  n <- length(w); I3 <- diag(3); J3 <- matrix(1, 3, 3)
  A <- rho^abs(outer(w, w, '-')); I <- diag(n); J <- matrix(1, n, n)
  if (kind == 'sep') kronecker((1 - c1) * I3 + c1 * J3, A)
  else if (kind == 'covar') {
    Ka <- (1 - cx) * I3 + cx * J3; Kb <- (c1 - cx) * (J3 - I3)
    kronecker(Ka, A) + kronecker(Kb, I)
  } else {
    Ko <- (1 - rho) * I3 + (c1 - cx) * (J3 - I3)
    Kp <- rho * I3 + cx * (J3 - I3)
    kronecker(Ko, I) + kronecker(Kp, J)
  }
}
ceil <- function(d, kind, rho, th, rule, c1 = 0.2, cx = 0.1) {
  M <- mat(d$w, kind, rho, c1, cx); n <- length(d$w)
  v <- sapply(seq_len(nrow(d$on)), function(p) {
    g <- c(rep(0, 2 * n), gvec(d$on[p, ], d$tsd[p, ], th, rule))
    if (min(eigen(M, only.values = TRUE)$values) <= 0) return(NA_real_)
    (drop(t(g) %*% solve(M, g)))^(-1/2)
  })
  min(v)
}
out <- list()
add <- function(label, x) out[[length(out) + 1]] <<- data.frame(label = label, value = round(x, 4))
for (dn in names(designs)) {
  d <- designs[[dn]]
  add(paste(dn, 'CS rho .8 step th0'), ceil(d, 'cs', .8, 0, 'step'))
  add(paste(dn, 'CS rho .8 step th0.2'), ceil(d, 'cs', .8, .2, 'step'))
  add(paste(dn, 'CS rho .7 step th0'), ceil(d, 'cs', .7, 0, 'step'))
  add(paste(dn, 'CS rho .7 step th0.5'), ceil(d, 'cs', .7, .5, 'step'))
  add(paste(dn, 'covar rho .7 graded th0'), ceil(d, 'covar', .7, 0, 'graded'))
  add(paste(dn, 'covar rho .8 graded th0'), ceil(d, 'covar', .8, 0, 'graded'))
  for (th in c(0, .2, .5, 1, 2)) {
    add(paste(dn, 'sep rho .7 graded th', th), ceil(d, 'sep', .7, th, 'graded'))
    add(paste(dn, 'sep rho .8 graded th', th), ceil(d, 'sep', .8, th, 'graded'))
  }
  add(paste(dn, 'CS rho .8 graded th 0.5/1/2'), NA)
  for (th in c(.5, 1, 2)) add(paste(dn, 'CS rho .8 graded th', th), ceil(d, 'cs', .8, th, 'graded'))
}
res <- do.call(rbind, out)
print(res[!is.na(res$value), ], row.names = FALSE)
# coupling gap, Hybrid, patient-weighted (18,18,17,17)
d <- designs$Hybrid; wts <- c(18, 18, 17, 17) / 70
for (th in c(.1, .2, .5, 1, 2)) {
  G <- sapply(1:4, function(p) {
    g <- gvec(d$on[p, ], d$tsd[p, ], th, 'graded'); 1 - mean(g[d$on[p, ] == 0])
  })
  cat('gap th', th, round(sum(wts * G), 3), ' paths', round(G, 3), '\n')
}
