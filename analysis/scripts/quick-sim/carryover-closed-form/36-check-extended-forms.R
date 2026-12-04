## Direct-recursion checks of the extended carryover and covariance forms
## of 31-general-sigma-builder.R: decay functions, distributed lag, state
## model and Wiener-process drift. Each form is compared with a separate
## computation from its definition, and with the existing rule where its
## parameters collapse to it.
##
## Run from the repository root:
##   Rscript analysis/scripts/quick-sim/carryover-closed-form/36-check-extended-forms.R
source('analysis/scripts/quick-sim/carryover-closed-form/31-general-sigma-builder.R')
delta <- 10
spec_br <- function(p) sigma_spec(
  processes = list(p), kernel = 'cs', rho = 0.5,
  bm = list(m = 0, sd = 1), bl = list(m = 0, sd = 1), moderation = 'covariance')
br <- function(p, ck, th, ...) {
  b <- build_general(ck, spec_br(p), th)
  list(mu = b$mu[b$index$br], S = b$Sigma[b$index$br, b$index$br])
}
const <- function(t) delta * (t > 0)
ck <- path_clocks(rep(1, 6), rep(1, 6), c(1, 0, 0, 1, 0, 0))
p_c <- process_def('br', 'drug', sd = 1, carries = TRUE, curve = const)
tsd <- ck$tsd
off <- !ck$on & tsd > 0
close <- function(a, b, tol = 1e-10) stopifnot(max(abs(a - b)) < tol)

## 1. Decay functions
th <- 1.5
lo <- br(p_c, ck, th)$mu
direct <- function(f) { m <- rep(delta, 6) * ck$on; last <- 0
  for (i in 1:6) { if (ck$on[i]) last <- delta else if (off[i]) m[i] <- last * f(tsd[i]) }; m }
close(lo, direct(function(s) 0.5^(s / th)))
sp_dec <- function(d) sigma_spec(processes = list(p_c), kernel = 'cs', rho = 0.5,
  bm = list(m = 0, sd = 1), bl = list(m = 0, sd = 1), moderation = 'covariance', decay = d)
mu_dec <- function(d) { b <- build_general(ck, sp_dec(d), th); b$mu[b$index$br] }
close(mu_dec(decay_exponential), lo)
close(mu_dec(decay_linear), direct(function(s) pmax(0, 1 - s / (2 * th))))
close(mu_dec(decay_weibull(1)), lo)
close(mu_dec(decay_weibull(2)), direct(function(s) exp(-((log(2)^0.5 / th) * s)^2)))
for (f in list(decay_exponential, decay_linear, decay_weibull(0.7), decay_weibull(2)))
  stopifnot(abs(f(th, th) - 0.5) < 1e-12, f(0, th) == 1, all(f(c(1, 3), 0) == 0))
cat('Check 1: decay functions (exponential default, linear, Weibull) agree with',
    'direct formulas; each has fraction 0.5 at one half-life\n')

## 2. Distributed lag
ln <- c(delta, 0.6 * delta, 0.36 * delta)
p_l <- process_def('br', 'drug', sd = 1, lag = ln)
on <- as.numeric(ck$on)
dl <- sapply(1:6, function(t) sum(sapply(0:2, function(k) if (t - k >= 1) ln[k + 1] * on[t - k] else 0)))
close(br(p_l, ck, th)$mu, dl)
p_l0 <- process_def('br', 'drug', sd = 1, lag = delta)
close(br(p_l0, ck, th)$mu, delta * on)
ab <- path_clocks(rep(1, 6), rep(1, 6), c(1, 0, 1, 0, 1, 0))
cum <- br(process_def('br', 'drug', sd = 1, lag = lag_geometric(delta, 0.5^(1/2), 6)), ab, 2)$mu
cat('Check 2: lag mean equals the direct convolution; one coefficient gives the',
    'on-drug indicator; geometric lag, ABABAB:', round(cum, 3), '\n')

## 3. State model
st <- function(ti, to) process_def('br', 'drug', sd = 1, state = list(target = delta, tau_in = ti, tau_out = to))
rec <- function(ck, ti, to) { lev <- 0; dt <- diff(c(0, ck$w)); m <- numeric(length(dt))
  for (i in seq_along(dt)) { lev <- if (ck$on[i]) delta - (delta - lev) * exp(-dt[i] / ti) else lev * exp(-dt[i] / to); m[i] <- lev }; m }
close(br(st(1.7, 2.3), ab, 1)$mu, rec(ab, 1.7, 2.3))
tau_out <- 2 / log(2)
inst <- br(st(1e-9, tau_out), ab, 1)$mu
anch <- br(process_def('br', 'drug', sd = 1, carries = TRUE, curve = const), ab, 2)$mu
close(inst, anch, 1e-6)
slow <- br(st(3, tau_out), ab, 1)$mu
stopifnot(slow[3] > slow[1])
cat('Check 3: state model equals its recursion; instant wash-in matches the',
    'anchored rule; gradual wash-in resumes from the current level (visit 3 >',
    'visit 1):', round(slow, 3), '\n')

## 4. Wiener drift covariance
w <- ck$w
p_w <- process_def('br', 'calendar', sd = NA, cov_fn = wiener_cov(0.8, 0.5), curve = function(t) 0 * t)
S <- br(p_w, ck, th)$S
close(S, 0.64 * outer(w, w, pmin) + diag(0.25, 6))
stopifnot(min(eigen(S, symmetric = TRUE, only.values = TRUE)$values) > 0, S[6, 6] > S[1, 1])
cat('Check 4: Wiener covariance equals sigma_w^2 min(w_s, w_t) + sigma_e^2 I;',
    'variance grows from', round(S[1, 1], 3), 'to', round(S[6, 6], 3), '\n')
cat('\nAll extended-form checks passed.\n')
