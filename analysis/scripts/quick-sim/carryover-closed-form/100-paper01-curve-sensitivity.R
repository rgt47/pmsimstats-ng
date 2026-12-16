## 100-paper01-curve-sensitivity.R
##
## Section 3.2 of paper 01: closed-form power for the design of Table 8
## (parallel, eight visits 2.5 weeks apart, N = 70, separable AR(1) with
## rho = 0.7, c_bm = 0.25, peak scale, change from baseline) when one
## progression curve parameter is changed at a time.
##
## Run from the repository root:
##   Rscript analysis/scripts/quick-sim/carryover-closed-form/100-paper01-curve-sensitivity.R
## gxn1 is loaded from GXN1_PATH (default ~/prj/sfw/20-gxn1/gxn1).
if (!dir.exists('analysis/scripts')) stop('run this script from the repository root')
suppressMessages(pkgload::load_all(Sys.getenv('GXN1_PATH', '~/prj/sfw/20-gxn1/gxn1'), quiet = TRUE))
## Paper 01 sets the drug-response variance to zero before the first
## exposure (decision of 2026-12-16).
spec_construct <- function(...) gxn1::spec_construct(..., pre_exposure = 'zero')
out_dir <- 'analysis/data/quick-sim/carryover-closed-form/paper01-designs/'
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

N <- 70L
TH <- 0.5
des <- design_parallel(n_visits = 8, spacing = 2.5, expectancy = 0.5, name = 'Parallel')
base <- spec_construct('sep', 'proportional', cbm = 0.25, rho = 0.7)
pn <- vapply(base$processes, function(p) p$name, '')
stopifnot(identical(pn, c('tv', 'pb', 'br')))

set_par <- function(s, procs, par, value) {
  for (p in procs) s$processes[[match(p, pn)]][[par]] <- value
  s
}
br_max <- base$processes[[match('br', pn)]]$max
variants <- list(
  default = base,
  br_rate_0.2 = set_par(base, 'br', 'rate', 0.2),
  br_rate_0.8 = set_par(base, 'br', 'rate', 0.8),
  br_max_x1.5 = set_par(base, 'br', 'max', 1.5 * br_max),
  tvpb_rate_0.8 = set_par(base, c('tv', 'pb'), 'rate', 0.8)
)

cells <- expand.grid(summary = c('average', 'last'), type = c('treatment', 'interaction'),
                     stringsAsFactors = FALSE)
res <- do.call(rbind, lapply(names(variants), function(v) {
  do.call(rbind, lapply(seq_len(nrow(cells)), function(i) {
    r <- closed_form(variants[[v]], des,
                     estimand_between(cells$type[i], cells$summary[i], 'change'), N, TH)
    data.frame(variant = v, type = cells$type[i], summary = cells$summary[i],
               estimate = r$estimate, sd_est = r$sd_est, power = r$power)
  }))
}))
stopifnot(nrow(res) == 20, all(is.finite(res$power)))
write.csv(res, file.path(out_dir, 'curve-sensitivity.csv'), row.names = FALSE)
print(res, digits = 4)
