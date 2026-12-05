## SUPERSEDED (2026-12-04): the computation now runs on gxn1; see 50-matrix-cells-gxn1.R.
## Kept so that the stored outputs can be traced to the code that produced them.
## Total sample size for 80 percent power of the interaction contrast (E9)
## from the stored closed-form cells of the matrix, for the worked
## illustration of section 5 of paper 01.
##
## Method: the stored cells give, for each design, construct, coupling rule
## and half-life, the mean slope (gbar), the residual variance (resid_var)
## and the noncentrality at N = 70 (ncp). The biomarker SD follows from
## ncp = gbar * sd_B * sqrt(N - 1) / sqrt(resid_var). Power at another N is
## the closed form of pooled() in 01-e9-closed-form.R, with the chi-square
## mixture and the degrees of freedom evaluated at that N and the path
## proportions held fixed. The function is checked against the stored power
## at N = 70 in every cell.
##
## Run from the repository root:
##   Rscript analysis/scripts/quick-sim/carryover-closed-form/41-worked-illustration-planning.R
suppressMessages(library(data.table))
dd <- 'analysis/data/quick-sim/carryover-closed-form/matrix-cells/'
x <- fread(paste0(dd, 'int-closed-form.csv'))[variant == 'E9']
ALPHA <- 0.05
power_n <- function(N, gbar, sd_b, resid) {
  chi <- qchisq((seq_len(400) - 0.5) / 400, N - 1)
  tc <- qt(1 - ALPHA / 2, N - 2)
  ncp <- gbar * sd_b * sqrt(chi) / sqrt(resid)
  mean(pt(-tc, N - 2, ncp = ncp) + pt(tc, N - 2, ncp = ncp, lower.tail = FALSE))
}
n80 <- function(gbar, sd_b, resid, target = 0.8, nmax = 5000L) {
  if (abs(gbar) < 1e-9) return(NA_integer_)
  if (power_n(nmax, gbar, sd_b, resid) < target) return(NA_integer_)
  lo <- 10L; hi <- nmax
  while (hi - lo > 1L) {
    mid <- (lo + hi) %/% 2L
    if (power_n(mid, gbar, sd_b, resid) >= target) hi <- mid else lo <- mid
  }
  hi
}
x[, sd_b := abs(ncp * sqrt(resid_var) / (mean * sqrt(70 - 1)))]
x[, power_check := mapply(power_n, 70L, mean, sd_b, resid_var)]
stopifnot(max(abs(x$power_check[abs(x$mean) > 1e-9] - x$power[abs(x$mean) > 1e-9])) < 1e-6)
x[, N80 := mapply(n80, mean, sd_b, resid_var)]
out <- x[, .(design, construct, rule, t_half, c.bm, mean, power_N70 = power, N80)]
fwrite(out, paste0(dd, 'planning-n80-illustration.csv'))
cat('Check: closed-form power at N = 70 reproduced in', nrow(x), 'cells.\n')
print(dcast(out[design == 'Hybrid'], construct + rule ~ t_half, value.var = 'N80'))
print(dcast(out, design + construct ~ paste(rule, t_half), value.var = 'N80')[
  , c('design', 'construct', 'step 0.5', 'graded 0', 'graded 0.2', 'graded 0.5', 'graded 1', 'graded 2', 'mean 0.5')])
