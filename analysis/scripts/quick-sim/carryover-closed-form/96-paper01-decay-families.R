## 96-paper01-decay-families.R
##
## Paper 01 section 2.2.6: do the closed forms hold when the exponential
## carryover decay is replaced by the linear or a Weibull family? For the
## AB/BA and Hybrid designs under the refined settings, compares the closed
## form of the paired contrast (interaction during exposure, E9; treatment
## effect) with Monte Carlo estimates of the same contrast from the same
## builder: the mean of the estimates with its Monte Carlo SE, and power.
##
## Run from the repository root:
##   Rscript analysis/scripts/quick-sim/carryover-closed-form/96-paper01-decay-families.R
## gxn1 is loaded from GXN1_PATH (default ~/prj/sfw/20-gxn1/gxn1).
if (!dir.exists('analysis/scripts')) stop('run this script from the repository root')
suppressMessages(pkgload::load_all(Sys.getenv('GXN1_PATH', '~/prj/sfw/20-gxn1/gxn1'), quiet = TRUE))
## Paper 01 sets the drug-response variance to zero before the first
## exposure (decision of 2026-12-16).
spec_construct <- function(...) gxn1::spec_construct(..., pre_exposure = 'zero')
out_dir <- 'analysis/data/quick-sim/carryover-closed-form/paper01-designs/'
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

N <- 70L
REPS <- 2000L
workers <- max(1L, parallelly::availableCores() - 1L)
decays <- list(exponential = NULL, linear = decay_linear,
               `weibull k=0.5` = decay_weibull(0.5), `weibull k=2` = decay_weibull(2))
spec_for <- function(decay) {
  sp <- spec_construct('sep', 'proportional', cbm = 0.25, rho = 0.7, average_matched = FALSE)
  sp$decay <- decay
  sp
}
des <- list(`AB/BA` = design_example('CO'), Hybrid = design_example('Hybrid'))
ests <- list(interaction = estimand('interaction', 'on_drug', variant = 'E9'),
             treatment = estimand('treatment'))

jobs <- expand.grid(decay = names(decays), design = names(des), estimand = names(ests),
                    t_half = c(0.5, 1, 2), stringsAsFactors = FALSE)
jobs$id <- seq_len(nrow(jobs))

cf <- do.call(rbind, lapply(seq_len(nrow(jobs)), function(k) {
  j <- jobs[k, ]
  r <- closed_form(spec_for(decays[[j$decay]]), des[[j$design]], ests[[j$estimand]], N, j$t_half)
  data.frame(id = j$id, cf_mean = if (j$estimand == 'interaction') r$mean else r$estimate,
             cf_power = r$power)
}))

mc <- simulate_grid(jobs, function(cell) list(
  spec = spec_for(decays[[cell$decay]]), design = des[[cell$design]],
  analysis = analysis('contrast', ests[[cell$estimand]]), n = N, t_half = cell$t_half,
  reps = REPS, seed = 96000L + cell$id), workers = workers, backend = 'mclapply')$summary
mc <- mc[, c('id', 'mean_beta', 'emp_sd', 'power')]

val <- merge(merge(jobs, cf, by = 'id'), mc, by = 'id')
stopifnot(nrow(val) == nrow(jobs))
val$mean_z <- (val$mean_beta - val$cf_mean) / (val$emp_sd / sqrt(REPS))
val$power_z <- (val$power - val$cf_power) / sqrt(val$cf_power * (1 - val$cf_power) / REPS)
write.csv(val, file.path(out_dir, 'decay-families-cf-vs-mc.csv'), row.names = FALSE)

val <- val[order(val$estimand, val$design, val$decay, val$t_half), ]
print(val[, c('estimand', 'design', 'decay', 't_half', 'cf_mean', 'mean_beta',
              'mean_z', 'cf_power', 'power', 'power_z')], digits = 3, row.names = FALSE)
cat(sprintf('\n%d cells, %d replicates each. max |mean z| %.2f, max |power z| %.2f, cells beyond 2: mean %d, power %d\n',
            nrow(val), REPS, max(abs(val$mean_z)), max(abs(val$power_z)),
            sum(abs(val$mean_z) > 2), sum(abs(val$power_z) > 2)))
