## analysis/scripts/carryover-sensitivity/79-run-extensions-baseline.R
##
## The baseline row for the reviewer-extension blocks of script 58
## (mco, nathist, dropout, graded). Each trial is fitted by A0 to A4
## without and with the baseline row of scripts 59 and 75
## (Sx = BL, t = 0, Db = Dbc = L = tsd = De = 0, one per patient):
##
##   A0 E0   A1 E1   A2 E1cr2   A3 E2cr2   A4 E7null_cr2
##
## Trials are regenerated as simulate_cell_g10() generates them, with
## the seed of script 58 (set.seed(seed_base + cell index), the
## replicates drawn in order). Guard: the plain A1 to A4 estimates must
## reproduce the stored script 58 estimates (tolerance 1e-4); A0 was not
## stored. Cells are checkpointed one file per cell.
##
## Usage (repository root):
##   Rscript analysis/scripts/carryover-sensitivity/79-run-extensions-baseline.R \
##     --study mco|graded|dropout|nathist [--reps R] [--cores K] \
##     [--smoke] [--time] [--baseline-only]
##
## --baseline-only fits only the with-row models (A0b to A4b): the plain
## fits are skipped (2026-12-06), so there is no paired gain and no pairing
## guard; the check script then reports size, power and convergence only.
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
STUDY <- argv('--study', NA_character_)
SMOKE <- '--smoke' %in% args
TIME  <- '--time' %in% args
BL_ONLY <- '--baseline-only' %in% args
REPS  <- as.integer(argv('--reps', if (SMOKE) 2 else 500))
CORES <- as.integer(argv('--cores', Sys.getenv('SIM_CORES', '8')))
STUDIES <- c('mco', 'graded', 'dropout', 'nathist', 'ssnull', 'sspower',
             'famco', 'mco4')
stopifnot(STUDY %in% STUDIES)
DATA_DIR <- 'analysis/data/carryover-sensitivity'
OUT_DIR <- file.path(DATA_DIR, 'published', 'extensions-baseline',
                     paste0(STUDY, if (SMOKE) '-smoke' else ''))
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
GUARD_TOL <- 1e-4

base <- list(N = 70, t1half = 1, carryover_form = 'exponential',
             weibull_shape = 1, dgp_arch = 'mvn', c_bm = 0.45)
grid <- switch(STUDY,
  mco = bind_rows(
    expand_grid(N = c(35, 70), c_bm = c(0, 0.30, 0.45), t1half = 1),
    expand_grid(N = c(35, 70), c_bm = 0.45, t1half = c(0, 0.5))) |>
    mutate(design = 'MCO'),
  mco4 = bind_rows(
    expand_grid(N = c(35, 70), c_bm = c(0, 0.30, 0.45), t1half = 1),
    expand_grid(N = c(35, 70), c_bm = 0.45, t1half = c(0, 0.5))) |>
    mutate(design = 'MCO4'),
  graded = bind_rows(
    expand_grid(design = c('Hybrid', 'OLBDC'), c_bm = c(0, 0.45),
                analysis_t1half = c(0.1, 0.25, 0.5, 1, 2, 4, 8)) |>
      mutate(axis = 'halflife'),
    expand_grid(design = c('Hybrid', 'OLBDC'), c_bm = c(0, 0.45),
                weibull_shape = c(0.25, 0.5, 1, 2, 4)) |>
      mutate(axis = 'shape', carryover_form = 'weibull',
             analysis_form = 'exponential', analysis_shape = 1)),
  dropout = expand_grid(N = c(35, 70), c_bm = c(0, 0.45),
                        dropout_rate = c(0.1, 0.2, 0.3)) |>
    mutate(design = 'Hybrid', t1half = 0.5, dropout_mech = 'RESP',
           dropout_per = 'patient'),
  nathist = expand_grid(design = c('CO', 'Hybrid', 'OLBDC', 'MCO'),
                        c_bm = c(0, 0.45), tv_mult = c(0.5, 1, 2)),
  ## Scenario families 2 to 4 of the supplementary study, on the crossover
  ## (CO) and the multiple crossover (MCO) with the baseline row
  ## (reviewer item 9, 2026-12-09). The cells are those of the Hybrid
  ## families: Weibull shape and a true half-life of 0.2, 2 or 4 weeks
  ## (family 2), serial correlation (family 3) and patient-level dropout,
  ## MCAR or by baseline severity (family 4).
  famco = {
    d2 <- c('CO', 'MCO')
    bind_rows(
      expand_grid(design = d2, N = c(35, 70), c_bm = c(0, 0.25, 0.45),
                  weibull_shape = c(0.5, 2)) |>
        mutate(axis = 'shape', carryover_form = 'weibull',
               analysis_form = 'exponential', analysis_shape = 1,
               t1half = 0.5),
      expand_grid(design = d2, N = c(35, 70), c_bm = c(0, 0.25),
                  t1half = c(0.2, 2, 4)) |> mutate(axis = 'halflife'),
      expand_grid(design = d2, N = c(35, 70), c_bm = c(0, 0.30),
                  rho = c(0.5, 0.9)) |> mutate(axis = 'rho', t1half = 0.5),
      expand_grid(design = d2, N = c(35, 70), c_bm = c(0, 0.45),
                  dropout_rate = c(0.1, 0.2, 0.3),
                  dropout_mech = c('MCAR', 'MAR')) |>
        mutate(axis = 'dropout', dropout_per = 'patient', t1half = 0.5))
  },
  ## Sample-size study of script 46 (published parameters): the N grids
  ## are those of 46-run-sample-size.R, and the size check is its --null
  ## grid. Cells are fitted with the baseline row only.
  ssnull = expand_grid(design = c('CO', 'OLBDC', 'Hybrid'), t1half = c(0, 1),
                       c_bm = 0, N = c(300, 600)),
  sspower = {
    ng <- list(`0.4` = c(48, 80, 128, 200, 280), `0.3` = c(80, 140, 220, 340, 480),
               `0.2` = c(180, 300, 480, 740, 1120))
    expand_grid(design = c('CO', 'OLBDC', 'Hybrid'), t1half = c(0, 0.5, 1),
                c_bm = c(0.2, 0.3, 0.4)) |>
      mutate(N = map(c_bm, ~ ng[[sprintf('%.1f', .x)]])) |> unnest(N)
  })
cells <- pmap(grid, function(...) {
  x <- list(...)
  modifyList(base, x[!map_lgl(x, ~ is.na(.x))])
})
cell_id <- map_chr(seq_len(nrow(grid)), function(i) {
  r <- as.list(grid[i, ]); r <- r[!map_lgl(r, is.na)]
  paste(names(r), map_chr(r, as.character), sep = '=', collapse = ';')
})
stopifnot(!anyDuplicated(cell_id))
seed_base <- 12020000L + match(STUDY, STUDIES) * 100000L
if (SMOKE) cells <- cells[1:2]

add_bl_rows <- function(dat, dat_long) {
  pts <- dat_long |> distinct(ptID, path, bm)
  bl <- dat |> transmute(ptID = paste(path, ptID, sep = '_'), Sx = BL)
  bl_rows <- pts |> inner_join(bl, by = 'ptID') |>
    mutate(timepoint_name = 'BL', t = 0, Db = 0, Dbc = 0, L = 0,
           tsd = 0, De = 0)
  stopifnot(nrow(bl_rows) == nrow(pts), min(dat_long$t) > 0)
  bind_rows(bl_rows, dat_long) |> arrange(ptID, t)
}

SPECS <- c(A0 = 'E0', A1 = 'E1', A2 = 'E1cr2', A3 = 'E2cr2',
           A4 = 'E7null_cr2')
fit_one <- function(dl, spec, m) {
  out <- if (spec == 'E0') fit_spec_e0(dl) else fit_spec_s7(dl, spec)
  h <- if ('best_t_half' %in% names(out)) out$best_t_half else NA_real_
  tibble(method = m, h = h, estimate = out$estimate,
         std_error = out$std_error, p_value = out$p_value,
         converged = out$converged)
}

simulate_cell_bl <- function(cell, n_reps) {
  design_set <- build_design_set(cell$design)
  resp_param <- default_resp_param()
  tv_mult <- default_val(cell[['tv_mult']], 1)
  resp_param$max[resp_param$cat == 'tv'] <-
    resp_param$max[resp_param$cat == 'tv'] * tv_mult
  baseline_param <- default_baseline_param()
  rho <- default_val(cell[['rho']], 0.7)
  analysis_t1half <- default_val(cell[['analysis_t1half']], cell$t1half)
  analysis_form   <- default_val(cell[['analysis_form']], cell$carryover_form)
  analysis_shape  <- default_val(cell[['analysis_shape']], cell$weibull_shape)
  model_param <- list(
    N = cell$N, carryover_t1half = cell$t1half,
    carryover_form = cell$carryover_form, weibull_shape = cell$weibull_shape,
    dgp_architecture = cell$dgp_arch, c.bm = cell$c_bm,
    c.tv = rho, c.pb = rho, c.br = rho, c.cf1t = 0.2, c.cfct = 0.2)
  model_param$c.bm.bl <- default_val(cell[['c_bl']], 0)
  model_param$c.bm.tv <- default_val(cell[['c_tv']], 0)
  model_param$b.bm.tv <- default_val(cell[['b_tv']], 0)
  model_param$b.bm.tv.trend <- default_val(cell[['b_tv_trend']], 0)
  model_param$sd_slope <- default_val(cell[['sd_slope']], 0)
  model_param$c.bm.pb <- default_val(cell[['c_pb']], 0)
  dropout_rate <- default_val(cell[['dropout_rate']], 0)
  dropout_mech <- default_val(cell[['dropout_mech']], 'MCAR')
  dropout_per  <- default_val(cell[['dropout_per']], 'occasion')
  nm <- c(if (!BL_ONLY) names(SPECS), paste0(names(SPECS), 'b'))
  map_dfr(seq_len(n_reps), function(rep_i) {
    dat <- tryCatch(
      generate_data_multi_path(model_param, resp_param, baseline_param,
                               design_set, stop_on_nonpd = TRUE),
      error = function(e) NULL)
    if (is.null(dat) || nrow(dat) == 0) {
      return(tibble(rep = rep_i, method = nm, h = NA_real_,
                    estimate = NA_real_, std_error = NA_real_,
                    p_value = NA_real_, converged = FALSE))
    }
    if (dropout_rate > 0)
      dat <- apply_dropout(dat, design_set, rate = dropout_rate,
                           mechanism = dropout_mech, per = dropout_per)
    dl <- prepare_long_data(
      dat, design_set, carryover_t1half = cell$t1half,
      carryover_form = cell$carryover_form, weibull_shape = cell$weibull_shape,
      analysis_t1half = analysis_t1half, analysis_form = analysis_form,
      analysis_shape = analysis_shape)
    wb <- add_bl_rows(dat, dl)
    bind_rows(c(if (!BL_ONLY) imap(SPECS, ~ fit_one(dl, .x, .y)),
                imap(SPECS, ~ fit_one(wb, .x, paste0(.y, 'b'))))) |>
      mutate(rep = rep_i, .before = 1)
  })
}

if (TIME) {
  probe <- cells[[1]]
  t0 <- Sys.time(); set.seed(seed_base + 1L)
  invisible(simulate_cell_bl(probe, 3))
  s <- as.numeric(Sys.time() - t0, units = 'secs') / 3
  cat(sprintf('%.1f s per trial (cell 1); %d cells x %d reps = %.1f core-h, %.1f h on %d cores\n',
              s, length(cells), REPS, length(cells) * REPS * s / 3600,
              length(cells) * REPS * s / 3600 / CORES, CORES))
  quit(save = 'no')
}

cat(sprintf('%s: %d cells, %d reps, %d cores\n', STUDY, length(cells), REPS,
            CORES))
run_cell <- function(i) {
  f <- file.path(OUT_DIR, sprintf('cell-%03d.rds', i))
  if (file.exists(f)) return(readRDS(f))
  set.seed(seed_base + i)
  res <- tryCatch(
    simulate_cell_bl(cells[[i]], REPS) |>
      mutate(cell_i = i, cell_id = cell_id[i]),
    error = function(e) tibble(cell_i = i, cell_id = cell_id[i],
                               error = conditionMessage(e)))
  saveRDS(res, f)
  res
}
t0 <- Sys.time()
out <- mclapply(seq_along(cells), run_cell, mc.cores = CORES,
                mc.preschedule = FALSE)
bad <- keep(out, ~ 'error' %in% names(.x))
if (length(bad)) stop(sprintf('%d cells failed, first: %s', length(bad),
                              bad[[1]]$error))
res <- bind_rows(out) |>
  left_join(grid |> mutate(cell_i = row_number()) |>
              select(cell_i, any_of(c('design', 'N', 'c_bm'))),
            by = 'cell_i')
saveRDS(res, file.path(OUT_DIR, 'all.rds'))

stored_f <- file.path(DATA_DIR, 'reviewer-ext', paste0(STUDY, if (SMOKE) '-smoke' else ''), 'results.rds')
guard <- NULL
if (!BL_ONLY && file.exists(stored_f)) {
  stored <- readRDS(stored_f)$results |>
    filter(method %in% SPECS[-1]) |>
    transmute(cell_i, rep, method = names(SPECS)[match(method, SPECS)],
              estimate_stored = estimate)
  guard <- res |> filter(method %in% names(SPECS)[-1]) |>
    select(cell_i, rep, method, estimate) |>
    left_join(stored, by = c('cell_i', 'rep', 'method')) |>
    mutate(abs_diff = abs(estimate - estimate_stored),
           match = (is.na(estimate) & is.na(estimate_stored)) |
             (!is.na(abs_diff) & abs_diff <= GUARD_TOL))
  cat('\nPairing guard (plain refit against the stored estimate):\n')
  print(as.data.frame(guard |> group_by(method) |>
    summarise(trials = n(), matched = sum(match),
              max_abs_diff = suppressWarnings(max(abs_diff, na.rm = TRUE)))),
    row.names = FALSE)
  saveRDS(guard, file.path(OUT_DIR, 'guard.rds'))
} else {
  if (BL_ONLY) cat('\nBaseline-only run: no plain fits, no guard.\n') else
  cat('\nNo stored run at', stored_f, '; no guard. The with-row and without-row fits are paired within this run only.\n')
}
saveRDS(list(script = '79-run-extensions-baseline.R', study = STUDY,
             reps = REPS, smoke = SMOKE, baseline_only = BL_ONLY, date = Sys.time(),
             guard_pass = if (is.null(guard)) NA else all(guard$match),
             elapsed_min = as.numeric(Sys.time() - t0, units = 'mins'),
             git_sha = tryCatch(system('git rev-parse --short HEAD',
                                       intern = TRUE),
                                error = function(e) NA_character_)),
        file.path(OUT_DIR, 'meta.rds'))
cat(sprintf('Done in %.1f min; written %s\n',
            as.numeric(Sys.time() - t0, units = 'mins'), OUT_DIR))
