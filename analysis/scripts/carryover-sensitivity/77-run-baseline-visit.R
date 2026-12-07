## analysis/scripts/carryover-sensitivity/77-run-baseline-visit.R
##
## docs/87 check 1: the baseline generated as a visit. A week-0
## timepoint BLv (off drug, expectancy 0, so no PB variance) is added
## to the Hybrid design. Its TV and BR nodes join the AR(1) and
## cross-process structure of the data-generating process, so the
## baseline is correlated with visit 1 through the kernel in calendar
## weeks and has its own variance. Y0 = BL - (TV0 + PB0 + BR0).
##
## Four analyses are fitted to the same draws, all E7null_cr2 (A4):
##   A4        the post-baseline visits only (no baseline row)
##   A4b_bl    A4 plus the old noise-free row, Sx = BL (script 59)
##   A4b_v     A4 plus the generated baseline visit, Sx = Y0
##   A4b_v_nobr  as A4b_v with BR removed from the baseline,
##             Sx = BL - TV0 - PB0 (BR does not act at baseline)
##
## The draws differ from the stored runs because the covariance has an
## extra node, so nothing here pairs with the stored results. The
## comparison is within this run, paired on the trial.
##
## Usage (repository root):
##   Rscript analysis/scripts/carryover-sensitivity/77-run-baseline-visit.R
##     [--reps R] [--cores K] [--smoke] [--time]
Sys.setenv(PMSIM_PARAMS = 'published')
suppressMessages({
  library(dplyr); library(purrr); library(tibble); library(tidyr)
  library(parallel)
})
source('implementations/tidyverse/R/functions.R')
source('analysis/scripts/carryover-sensitivity/simulation-core.R')
stopifnot(param_set() == 'published')

args <- commandArgs(trailingOnly = TRUE)
argv <- function(k, d) if (k %in% args) args[which(args == k) + 1] else d
REPS  <- as.integer(argv('--reps', 1000))
CORES <- as.integer(argv('--cores', Sys.getenv('SIM_CORES', '8')))
SMOKE <- '--smoke' %in% args
TIME  <- '--time' %in% args
OUT_DIR <- file.path('analysis/data/carryover-sensitivity/published',
                     if (SMOKE) 'baseline-visit-smoke' else 'baseline-visit')
ck_dir <- file.path(OUT_DIR, 'trials')

build_design_set_bl <- function(name) {
  spec <- design_preset(name)
  map(spec$ondrug, function(od) {
    build_trial_design(
      timepoints   = c(0, spec$timepoints),
      timeptnames  = c('BLv', spec$timeptnames),
      expectancies = c(0, spec$expectancies),
      ondrug       = list(c(0, od))
    )$trialpaths[[1]] |>
      dplyr::rename(any_of(c(timepoint_name = 'timeptnames')))
  })
}

cells <- expand_grid(rho = c(0.5, 0.7, 0.9), c_bm = c(0, 0.30)) |>
  mutate(cell_id = sprintf('hybrid-rho%.1f-cbm%.2f-N70', rho, c_bm),
         design = 'Hybrid', N = 70, t1half = 0.5,
         carryover_form = 'exponential', weibull_shape = 1)

gen_trial <- function(cell) {
  design_set <- build_design_set_bl(cell$design)
  resp_param <- default_resp_param()
  baseline_param <- default_baseline_param()
  model_param <- list(
    N = cell$N, carryover_t1half = cell$t1half,
    carryover_form = cell$carryover_form,
    weibull_shape = cell$weibull_shape,
    dgp_architecture = 'mvn', c.bm = cell$c_bm,
    c.tv = cell$rho, c.pb = cell$rho, c.br = cell$rho,
    c.cf1t = 0.2, c.cfct = 0.2, c.bm.bl = 0, c.bm.tv = 0, b.bm.tv = 0,
    b.bm.tv.trend = 0, sd_slope = 0, c.bm.pb = 0)
  dat <- tryCatch(
    generate_data_multi_path(model_param, resp_param, baseline_param,
                             design_set, stop_on_nonpd = TRUE),
    error = function(e) NULL)
  if (is.null(dat) || nrow(dat) == 0) return(NULL)
  long <- function(d) prepare_long_data(
    d, design_set, carryover_t1half = cell$t1half,
    carryover_form = cell$carryover_form, weibull_shape = cell$weibull_shape)
  dat_nobr <- dat
  dat_nobr$BLv <- dat$BL - dat$BLv.tv - dat$BLv.pb
  full <- long(dat)
  full_nobr <- long(dat_nobr)
  stopifnot(all(full$t[full$timepoint_name == 'BLv'] == 0))
  post <- full |> filter(timepoint_name != 'BLv')
  ## the old noise-free row of script 59, one per patient, sorted
  old <- post |> distinct(ptID, bm) |>
    inner_join(dat |> transmute(ptID = paste(path, ptID, sep = '_'),
                                Sx = BL), by = 'ptID') |>
    mutate(timepoint_name = 'BL', t = 0, Db = 0, Dbc = 0, L = 0,
           tsd = 0, De = 0)
  list(A4 = post,
       A4b_bl = bind_rows(old, post) |> arrange(ptID, t),
       A4b_v = full |> arrange(ptID, t),
       A4b_v_nobr = full_nobr |> arrange(ptID, t),
       y0_sd = sd(dat$BL - dat$BLv.tv - dat$BLv.pb - dat$BLv.br),
       bl_sd = sd(dat$BL))
}

fit_all <- function(tr) {
  ms <- c('A4', 'A4b_bl', 'A4b_v', 'A4b_v_nobr')
  na_row <- function(m) tibble(method = m, h = NA_real_, estimate = NA_real_,
                               std_error = NA_real_, p_value = NA_real_,
                               converged = FALSE)
  if (is.null(tr)) return(bind_rows(map(ms, na_row)))
  bind_rows(map(ms, function(m)
    tryCatch(
      fit_spec_s7(tr[[m]], 'E7null_cr2') |>
        transmute(method = m, h = best_t_half, estimate, std_error,
                  p_value, converged),
      error = function(e) na_row(m)))) |>
    mutate(y0_sd = tr$y0_sd, bl_sd = tr$bl_sd)
}

if (SMOKE) REPS <- 2L
seed_for <- function(cell_id, r)
  label_seed(sprintf('bv-%s-rep-%d', cell_id, r))

if (TIME) {
  t0 <- Sys.time()
  for (k in 1:3) {
    set.seed(seed_for(cells$cell_id[1], k)); r <- fit_all(gen_trial(cells[1, ]))
  }
  print(r)
  cat(sprintf('%.1f s per trial; %d trials; %.1f h wall on %d cores\n',
              as.numeric(Sys.time() - t0, units = 'secs') / 3,
              nrow(cells) * REPS,
              nrow(cells) * REPS * as.numeric(Sys.time() - t0, units = 'secs') /
                3 / 3600 / CORES, CORES))
  quit(save = 'no')
}

dir.create(ck_dir, recursive = TRUE, showWarnings = FALSE)
jobs <- expand_grid(cell_id = cells$cell_id, rep = seq_len(REPS))
cat(sprintf('Baseline visit: %d cells, %d trials\n', nrow(cells), nrow(jobs)))

one_job <- function(i) {
  cid <- jobs$cell_id[i]; r <- jobs$rep[i]
  f <- file.path(ck_dir, sprintf('%s-rep-%04d.rds', cid, r))
  if (file.exists(f)) return(invisible(NULL))
  cell <- cells[match(cid, cells$cell_id), ]
  set.seed(seed_for(cid, r))
  res <- tryCatch(fit_all(gen_trial(cell)), error = function(e) NULL)
  if (!is.null(res))
    saveRDS(mutate(res, cell_id = cid, rep = r, .before = 1), f)
  invisible(NULL)
}
t0 <- Sys.time()
invisible(mclapply(seq_len(nrow(jobs)), one_job, mc.cores = CORES,
                   mc.preschedule = FALSE))
elapsed_min <- as.numeric(Sys.time() - t0, units = 'mins')

files <- list.files(ck_dir, full.names = TRUE)
res <- bind_rows(lapply(files, readRDS)) |>
  left_join(select(cells, cell_id, rho, c_bm), by = 'cell_id')
saveRDS(res, file.path(OUT_DIR, 'all.rds'))
cat(sprintf('%d of %d trials present (%.1f min this run)\n',
            nrow(distinct(res, cell_id, rep)), nrow(jobs), elapsed_min))
saveRDS(list(script = '77-run-baseline-visit.R', reps = REPS,
             smoke = SMOKE, date = Sys.time(),
             r_version = R.version.string,
             git_sha = tryCatch(system('git rev-parse --short HEAD',
                                       intern = TRUE),
                                error = function(e) NA_character_)),
        file.path(OUT_DIR, 'meta.rds'))
cat(sprintf('Written: %s\n', OUT_DIR))
