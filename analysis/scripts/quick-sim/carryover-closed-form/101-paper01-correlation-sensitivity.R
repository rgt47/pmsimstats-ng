## 101-paper01-correlation-sensitivity.R
##
## Section 3.2 of paper 01: closed-form power for the design of Table 8
## (parallel, eight visits 2.5 weeks apart, N = 70, c_bm = 0.25, peak
## scale, change from baseline) under separable AR(1) with rho = 0.5, 0.7
## and 0.9 per week, under the compound-symmetry construct with rho_cs = 0.5
## and 0.8 (compound symmetry within processes, constant cross-process
## correlation), and under compound symmetry within processes with the
## separable cross form ('cs_sep'). Also the feasibility bound for each.
##
## Run from the repository root:
##   Rscript analysis/scripts/quick-sim/carryover-closed-form/101-paper01-correlation-sensitivity.R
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
variants <- data.frame(construct = c('sep', 'sep', 'sep', 'CS', 'cs_sep', 'CS', 'cs_sep'),
                       rho = c(0.7, 0.5, 0.9, 0.8, 0.8, 0.5, 0.5))
make_spec <- function(construct, rho) {
  if (construct != 'cs_sep') return(spec_construct(construct, 'proportional', cbm = 0.25, rho = rho))
  s <- spec_construct('sep', 'proportional', cbm = 0.25, rho = rho)
  s$kernel <- 'cs'
  s
}
cells <- expand.grid(summary = c('average', 'last', 'slope'), type = c('treatment', 'interaction'),
                     stringsAsFactors = FALSE)
res <- do.call(rbind, lapply(seq_len(nrow(variants)), function(j) {
  s <- make_spec(variants$construct[j], variants$rho[j])
  bound <- feasibility_bound(s, des, TH)
  do.call(rbind, lapply(seq_len(nrow(cells)), function(i) {
    r <- closed_form(s, des, estimand_between(cells$type[i], cells$summary[i], 'change'), N, TH)
    data.frame(construct = variants$construct[j], rho = variants$rho[j], bound = bound,
               type = cells$type[i], summary = cells$summary[i],
               estimate = r$estimate, sd_est = r$sd_est, power = r$power)
  }))
}))
stopifnot(nrow(res) == 42, all(is.finite(res$power)), all(res$bound > 0.25))
write.csv(res, file.path(out_dir, 'correlation-sensitivity.csv'), row.names = FALSE)
print(res, digits = 4)
