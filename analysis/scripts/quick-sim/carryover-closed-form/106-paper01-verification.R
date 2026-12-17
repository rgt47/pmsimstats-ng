## 106-paper01-verification.R
##
## Section 3.1 and 3.3.2 of paper 01 under the settings of section 2.3 (no
## drug-response variance before the first exposure).
##
##   verification-grid.csv    closed form against Monte Carlo for the three
##                            designs, four profiles, two correlation
##                            structures and four half-lives (interaction),
##                            and the treatment effect by design, structure
##                            and half-life
##   mixed-model-size.csv     size of a random-intercept mixed model with a
##                            linear time term (lmer, ~ Db + t) in the
##                            AB/BA and Hybrid designs, no drug effect
##
## Run from the repository root:
##   Rscript analysis/scripts/quick-sim/carryover-closed-form/106-paper01-verification.R \
##     [--reps R] [--mm-reps R]
## gxn1 is loaded from GXN1_PATH (default ~/prj/sfw/20-gxn1/gxn1).
if (!dir.exists('analysis/scripts')) stop('run this script from the repository root')
suppressMessages(pkgload::load_all(Sys.getenv('GXN1_PATH', '~/prj/sfw/20-gxn1/gxn1'), quiet = TRUE))
## Paper 01 sets the drug-response variance to zero before the first
## exposure (decision of 2026-12-16).
spec_construct <- function(...) gxn1::spec_construct(..., pre_exposure = 'zero')
args <- commandArgs(trailingOnly = TRUE)
opt <- function(k, d) if (k %in% args) as.integer(args[which(args == k) + 1]) else d
REPS <- opt('--reps', 5000L)
MM_REPS <- opt('--mm-reps', 2000L)
out_dir <- 'analysis/data/quick-sim/carryover-closed-form/paper01-designs/'
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
workers <- max(1L, parallelly::availableCores() - 1L)

N <- 70L
des <- list(Parallel = design_parallel(n_visits = 8, spacing = 2.5, expectancy = 0.5,
                                       name = 'Parallel'),
            `AB/BA` = design_example('CO'),
            Hybrid = design_example('Hybrid'))
rules <- c(Proportional = 'proportional', Decaying = 'graded',
           Constant = 'step', `Mean shift` = 'mean')
mk <- function(construct, rule) {
  spec_construct(construct, rule, cbm = 0.25, rho = if (construct == 'CS') 0.8 else 0.7,
                 average_matched = FALSE)
}
est_of <- function(type, nm) {
  if (nm == 'Parallel') estimand_between(type, 'average', 'change') else estimand(type)
}

int_cells <- expand.grid(type = 'interaction', design = names(des), profile = names(rules),
                         construct = c('sep', 'CS'), t_half = c(0, 0.5, 1, 2),
                         stringsAsFactors = FALSE)
te_cells <- expand.grid(type = 'treatment', design = names(des), profile = 'Proportional',
                        construct = c('sep', 'CS'), t_half = c(0, 0.5, 1, 2),
                        stringsAsFactors = FALSE)
cells <- rbind(int_cells, te_cells)
cells$id <- seq_len(nrow(cells))

cf <- do.call(rbind, lapply(cells$id, function(k) {
  cl <- cells[k, ]
  r <- tryCatch(closed_form(mk(cl$construct, rules[[cl$profile]]), des[[cl$design]],
                            est_of(cl$type, cl$design), N, cl$t_half),
                error = function(e) NULL)
  if (is.null(r)) return(data.frame(id = k, cf_mean = NA, cf_sd = NA, cf_power = NA))
  m <- if (!is.null(r$mean)) r$mean else r$estimate
  s <- if (!is.null(r$sd_est)) r$sd_est else r$sd
  data.frame(id = k, cf_mean = m, cf_sd = s, cf_power = r$power)
}))
ok <- cells$id[!is.na(cf$cf_power)]
mc <- simulate_grid(cells[ok, ], function(cell) list(
  spec = mk(cell$construct, rules[[cell$profile]]), design = des[[cell$design]],
  analysis = analysis(analysis_preset('contrast'), est_of(cell$type, cell$design)),
  n = N, t_half = cell$t_half, reps = REPS, seed = 106000L + cell$id),
  workers = workers, backend = 'mclapply')$summary
mc <- mc[, c('id', 'mean_beta', 'mean_beta_mcse', 'emp_sd', 'power', 'power_mcse')]
res <- merge(merge(cells, cf, by = 'id'), mc, by = 'id', all.x = TRUE)
res$z_mean <- (res$mean_beta - res$cf_mean) / res$mean_beta_mcse
res$z_power <- (res$power - res$cf_power) / sqrt(res$cf_power * (1 - res$cf_power) / REPS)
res$reps <- REPS
write.csv(res, file.path(out_dir, 'verification-grid.csv'), row.names = FALSE)

## Size of a random-intercept mixed model with a linear time term.
mm_cells <- expand.grid(design = c('AB/BA', 'Hybrid'), construct = c('sep', 'CS'),
                        stringsAsFactors = FALSE)
mm_cells$id <- seq_len(nrow(mm_cells))
mm <- simulate_grid(mm_cells, function(cell) list(
  spec = mk(cell$construct, 'proportional'), design = des[[cell$design]],
  analysis = analysis(analysis_preset('published'), estimand('treatment', null = TRUE)),
  n = N, t_half = 0.5, reps = MM_REPS, seed = 106500L + cell$id, null = TRUE),
  workers = workers, backend = 'mclapply')$summary
mm <- merge(mm_cells, mm[, c('id', 'power', 'power_mcse', 'mean_beta')], by = 'id')
mm$cf_size_contrast <- sapply(seq_len(nrow(mm)), function(k)
  closed_form(mk(mm$construct[k], 'proportional'), des[[mm$design[k]]],
              estimand('treatment', null = TRUE), N, 0.5)$power)
mm$reps <- MM_REPS
write.csv(mm, file.path(out_dir, 'mixed-model-size.csv'), row.names = FALSE)

options(width = 160)
cat(sprintf('interaction: %d of %d settings beyond 2 MCSE in power, %d in mean\n',
            sum(abs(res$z_power[res$type == 'interaction']) > 2, na.rm = TRUE),
            sum(!is.na(res$z_power[res$type == 'interaction'])),
            sum(abs(res$z_mean[res$type == 'interaction']) > 2, na.rm = TRUE)))
cat(sprintf('treatment: %d of %d settings beyond 2 MCSE in power, %d in mean\n',
            sum(abs(res$z_power[res$type == 'treatment']) > 2, na.rm = TRUE),
            sum(!is.na(res$z_power[res$type == 'treatment'])),
            sum(abs(res$z_mean[res$type == 'treatment']) > 2, na.rm = TRUE)))
cat('settings refused by the gate:', sum(is.na(cf$cf_power)), '\n')
print(mm, digits = 3)
