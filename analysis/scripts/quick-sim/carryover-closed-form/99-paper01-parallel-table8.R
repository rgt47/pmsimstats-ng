## 99-paper01-parallel-table8.R
##
## Table 8 of paper 01 (section 3.2) under the settings of section 2.3:
## a two-arm parallel trial with eight visits 2.5 weeks apart (Table 3), N = 70, separable AR(1)
## with rho = 0.7, c_bm = 0.25 and the proportional profile on the peak
## scale. For the treatment effect and the interaction, each summary (mean
## over visits, last visit, slope) with and without the change from
## baseline: the closed form against 20,000 simulated trials per cell.
##
## Run from the repository root:
##   Rscript analysis/scripts/quick-sim/carryover-closed-form/99-paper01-parallel-table8.R
## gxn1 is loaded from GXN1_PATH (default ~/prj/sfw/20-gxn1/gxn1).
if (!dir.exists('analysis/scripts')) stop('run this script from the repository root')
suppressMessages(pkgload::load_all(Sys.getenv('GXN1_PATH', '~/prj/sfw/20-gxn1/gxn1'), quiet = TRUE))
## Paper 01 sets the drug-response variance to zero before the first
## exposure (decision of 2026-12-16).
spec_construct <- function(...) gxn1::spec_construct(..., pre_exposure = 'zero')
out_dir <- 'analysis/data/quick-sim/carryover-closed-form/paper01-designs/'
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

N <- 70L
REPS <- 20000L
TH <- 0.5
workers <- max(1L, parallelly::availableCores() - 1L)
des <- design_parallel(n_visits = 8, spacing = 2.5, expectancy = 0.5, name = 'Parallel')
spec <- spec_construct('sep', 'proportional', cbm = 0.25, rho = 0.7)

cells <- expand.grid(baseline = c('none', 'change'), summary = c('average', 'last', 'slope'),
                     type = c('treatment', 'interaction'), stringsAsFactors = FALSE)
cells$id <- seq_len(nrow(cells))
est_of <- function(k) estimand_between(cells$type[k], cells$summary[k], cells$baseline[k])

cf <- do.call(rbind, lapply(cells$id, function(k) {
  r <- closed_form(spec, des, est_of(k), N, TH)
  data.frame(id = k, cf_estimate = r$estimate, cf_target = r$target, cf_bias = r$bias,
             cf_sd = r$sd_est, cf_power = r$power)
}))
mc <- simulate_grid(cells, function(cell) list(
  spec = spec, design = des, analysis = analysis(analysis_preset('contrast'), est_of(cell$id)),
  n = N, t_half = TH, reps = REPS, seed = 99000L + cell$id),
  workers = workers, backend = 'mclapply')$summary
mc <- mc[, c('id', 'mean_beta', 'mean_beta_mcse', 'emp_sd', 'power', 'power_mcse')]

val <- merge(merge(cells, cf, by = 'id'), mc, by = 'id')
val$mean_z <- (val$mean_beta - val$cf_estimate) / val$mean_beta_mcse
val$power_z <- (val$power - val$cf_power) / val$power_mcse
write.csv(val, file.path(out_dir, 'parallel-table8.csv'), row.names = FALSE)
val <- val[order(val$id), ]
print(val[, c('type', 'summary', 'baseline', 'cf_estimate', 'cf_bias', 'mean_beta', 'mean_z',
              'cf_sd', 'emp_sd', 'cf_power', 'power', 'power_mcse', 'power_z')],
      digits = 4, row.names = FALSE)
cat(sprintf('\n%d cells, %d replicates each; beyond 2 SE: mean %d, power %d\n', nrow(val), REPS,
            sum(abs(val$mean_z) > 2), sum(abs(val$power_z) > 2)))
