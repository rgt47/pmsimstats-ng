## 94-paper01-parallel-change.R
##
## Paper 01 section 2.1.2: closed-form treatment effect and interaction of the
## parallel-group design with and without the change from baseline, by
## summary (average, last visit), at N = 70 and half-life 0.5 week; prints
## power and the N for 80% power.
##
## Run from the repository root:
##   Rscript analysis/scripts/quick-sim/carryover-closed-form/94-paper01-parallel-change.R
## gxn1 is loaded from GXN1_PATH (default ~/prj/sfw/20-gxn1/gxn1).
if (!dir.exists('analysis/scripts')) stop('run this script from the repository root')
suppressMessages(pkgload::load_all(Sys.getenv('GXN1_PATH', '~/prj/sfw/20-gxn1/gxn1'), quiet = TRUE))
## Paper 01 sets the drug-response variance to zero before the first
## exposure (decision of 2026-12-16).
spec_construct <- function(...) gxn1::spec_construct(..., pre_exposure = 'zero')
d <- design_parallel(n_visits = 8, spacing = 2.5, expectancy = 0.5, name = 'Parallel')
sp <- spec_construct('sep', 'proportional', cbm = 0.25, rho = 0.7, average_matched = FALSE)
for (bl in c('none', 'change')) for (ty in c('treatment', 'interaction')) for (sm in c('average', 'last')) {
  r <- closed_form(sp, d, estimand_between(ty, sm, bl), 70, 0.5)
  pw <- function(n) closed_form(sp, d, estimand_between(ty, sm, bl), n, 0.5)$power
  lo <- 4L; hi <- 20000L
  if (pw(hi) >= 0.8) { while (hi - lo > 1L) { mid <- (lo + hi) %/% 2L; if (pw(mid) >= 0.8) hi <- mid else lo <- mid } } else hi <- NA
  cat(sprintf('%-7s %-12s %-8s target %7.3f bias %9.2e power %.3f n80 %s\n',
              bl, ty, sm, r$target, r$bias, r$power, hi))
}
