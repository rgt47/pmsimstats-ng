## Checks of which carryover forms of earlier simulation studies the
## general builder (31-general-sigma-builder.R) reproduces, for docs/81
## Appendix E. One visit per period, constant drug effect of 10.
##   fixed fraction of the previous period's effect: t_half =
##     period / log2(1 / fraction);
##   constant carryover: a very long half-life;
##   no carryover: t_half = 0.
## The last block shows a case the builder does not reproduce: carryover
## that accumulates over repeated exposures (a distributed lag), here a
## geometric lag over all earlier on-drug visits, one possible form.
##
## Run from the repository root:
##   Rscript analysis/scripts/quick-sim/carryover-closed-form/35-check-special-cases.R
source('analysis/scripts/quick-sim/carryover-closed-form/31-general-sigma-builder.R')
delta <- 10
sp <- function(th_curve = function(t) delta * (t > 0)) sigma_spec(
  processes = list(process_def('br', 'drug', sd = 1, carries = TRUE, curve = th_curve)),
  kernel = 'cs', rho = 0.5, bm = list(m = 0, sd = 1), bl = list(m = 0, sd = 1),
  moderation = 'covariance')
br_mean <- function(od, th, spec = sp()) {
  ck <- path_clocks(rep(1, length(od)), rep(1, length(od)), od)
  b <- build_general(ck, spec, th)
  round(b$mu[b$index$br], 3)
}
cat('ABAB, one visit per period, constant effect 10\n')
f <- 0.2
th <- 1 / log2(1 / f)
cat('fixed fraction 0.2 of the previous period effect (t_half = 1/log2(5)):', br_mean(c(1,0,1,0), th), '\n')
cat('constant carryover (t_half = 1e9):', br_mean(c(1,0,1,0), 1e9), '\n')
cat('no carryover (t_half = 0):', br_mean(c(1,0,1,0), 0), '\n')
cat('\nRapid switching AB AB with a slow decay (t_half = 2 visits), pattern 1 0 1 0 1 0:\n')
m <- br_mean(c(1,0,1,0,1,0), 2)
cat('builder mean:', m, '\n')
fr <- 0.5^(1/2)
lag <- c(); st <- 0
for (t in 1:6) { on <- c(1,0,1,0,1,0)[t]; st <- if (on) delta else st * fr; lag <- c(lag, st) }
cat('state model (effect decays toward 0 when off, level restored to delta when on):', round(lag, 3), '\n')
dl <- sapply(1:6, function(t) { on <- c(1,0,1,0,1,0); sum(delta * on[1:t] * fr^((t - (1:t)))) })
cat('distributed lag (sum of all earlier exposures, geometric weights; one possible form):', round(dl, 3), '\n')
