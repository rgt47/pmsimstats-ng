## analysis/scripts/carryover-sensitivity/61-run-a5-noise.R
##
## Two variants of A5 that avoid the constraint of a shared biomarker
## effect (docs/45 Section 6, docs/87), on the trials of scripts 59 and 61.
##
##   A5s  the baseline row of A5 with the biomarker effect at baseline
##        freed: the formula gains bm:bl0, bl0 = 1 on the baseline row.
##        Selection: Sx ~ bm + t + Dbc + bm:bl0; refit adds bm:Dbc.
##   A4c  baseline as a covariate: the post-baseline visits only (no
##        baseline row), Sx ~ bm + t + Dbc + bl, bl the patient's baseline
##        value; refit adds bm:Dbc.
##
## Each is fitted with the baseline noise-free (suffix 0) and with the noise of
## script 61 at m = 1 (suffix 1; same z, so paired with A5n1 of script 61).
## A4 and the noise-free A5 come from published/a5-baseline, A5n1 from
## published/a5-noise; nothing is refitted except a plain A4 for the
## guard (replicates 1 to 20 of every cell, tolerance 1e-4, same
## half-life), labeled A4g.
##
## Usage (repository root):
##   Rscript analysis/scripts/carryover-sensitivity/64-run-a5-variants.R \
##     [--source S] [--sub SUB] [--max-reps R] \
##     [--cores K] [--smoke] [--time]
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
SOURCE   <- argv('--source', 'all')
SUB      <- argv('--sub', 'all')
MAX_REPS <- as.integer(argv('--max-reps', NA))
CORES    <- as.integer(argv('--cores', Sys.getenv('SIM_CORES', '8')))
SMOKE    <- '--smoke' %in% args
TIME     <- '--time' %in% args
DATA_DIR <- 'analysis/data/carryover-sensitivity/published'
LEVELS   <- 1
GUARD_REPS <- 20L
OUT_DIR  <- file.path(DATA_DIR, if (SMOKE) 'a5-variants-smoke' else 'a5-variants')
ck_dir <- file.path(OUT_DIR, 'trials')
GUARD_TOL <- 1e-4

## ---------------- the baseline row, with noise ----------------
visit_sd <- function(dat, dat_long) {
  bl <- dat |> transmute(ptID = paste(path, ptID, sep = '_'), BLv = BL)
  d <- dat_long |> inner_join(bl, by = 'ptID') |>
    mutate(r = Sx - BLv) |>
    group_by(path, timepoint_name) |> mutate(r = r - mean(r, na.rm = TRUE)) |>
    ungroup()
  sd(d$r, na.rm = TRUE)
}
add_bl_rows <- function(dat, dat_long, noise_sd = 0, z = NULL) {
  pts <- dat_long |> distinct(ptID, path, bm)
  bl <- dat |> transmute(ptID = paste(path, ptID, sep = '_'), Sx = BL)
  bl_rows <- pts |> inner_join(bl, by = 'ptID') |>
    mutate(Sx = Sx + noise_sd * z[ptID],
           timepoint_name = 'BL', t = 0, Db = 0, Dbc = 0, L = 0,
           tsd = 0, De = 0)
  stopifnot(nrow(bl_rows) == nrow(pts), min(dat_long$t) > 0)
  bind_rows(bl_rows, dat_long) |> arrange(ptID, t)
}

## ---------------- cell grids (copied from script 41) ----------------
t1_grid <- bind_rows(
  expand_grid(design = c('CO', 'Hybrid', 'OLBDC'), N = c(35, 70),
              c_bm = c(0, 0.30, 0.45)) |> mutate(t1half = 1.0, panel = 'A'),
  expand_grid(design = c('CO', 'Hybrid', 'OLBDC'), N = c(35, 70),
              t1half = c(0, 0.5)) |> mutate(c_bm = 0.45, panel = 'B')
) |>
  mutate(carryover_form = 'exponential', weibull_shape = 1.0,
         dgp_arch = 'mvn',
         cell_id = sprintf('panel%s-design%s-N%d-cbm%.2f-t%.2f',
                           panel, design, N, c_bm, t1half))
t1_cells <- tibble(
  source = 't1', family = '1', sub = NA_character_,
  cell_id = t1_grid$cell_id, reps = 500L,
  cell = map(seq_len(nrow(t1_grid)), ~ as.list(t1_grid[.x, ])))

gvf_base <- list(N = 70, t1half = 0.5, carryover_form = 'exponential',
                 weibull_shape = 1, dgp_arch = 'mvn', design = 'Hybrid')
gvf_def <- list(
  t1hifhi_null  = list(c_bm = 0, t1half = 2),
  t1hifhi_alt   = list(c_bm = 0.25, t1half = 2),
  shapemis_null = list(c_bm = 0, carryover_form = 'weibull',
                       weibull_shape = 2, analysis_form = 'exponential',
                       analysis_shape = 1),
  shapemis_alt  = list(c_bm = 0.25, carryover_form = 'weibull',
                       weibull_shape = 2, analysis_form = 'exponential',
                       analysis_shape = 1))
gvf_cells <- tibble(
  source = 'gvf', family = '2', sub = NA_character_,
  cell_id = names(gvf_def), reps = 500L,
  cell = map(gvf_def, ~ modifyList(gvf_base, .x)))

gf_base <- list(design = 'Hybrid', N = 70, t1half = 0.5,
                carryover_form = 'exponential', weibull_shape = 1,
                dgp_arch = 'mvn', c_bm = 0)
gf_row <- function(sub, family, id, reps, ...) {
  tibble(source = 'gf', family = family, sub = sub, cell_id = id,
         reps = as.integer(reps),
         cell = list(modifyList(gf_base, list(...))))
}
gf_cells <- bind_rows(
  pmap_dfr(expand_grid(rate = c(0.1, 0.2, 0.3), mech = c('MCAR', 'MAR'),
                       c_bm = c(0, 0.45), N = c(35, 70)),
           function(rate, mech, c_bm, N)
             gf_row('A1-dropout', '4',
                    sprintf('drop-%s%.1f-cbm%.2f-N%d-pt', mech, rate, c_bm, N),
                    500, dropout_rate = rate, dropout_mech = mech,
                    dropout_per = 'patient', c_bm = c_bm, N = N)),
  pmap_dfr(expand_grid(k = c(0.5, 2), c_bm = c(0, 0.25, 0.45), N = c(35, 70)),
           function(k, c_bm, N)
             gf_row('B1-shape', '2',
                    sprintf('shape-k%.1f-cbm%.2f-N%d', k, c_bm, N),
                    500, carryover_form = 'weibull', weibull_shape = k,
                    analysis_form = 'exponential', analysis_shape = 1,
                    c_bm = c_bm, N = N)),
  pmap_dfr(expand_grid(t1half = c(0.2, 2, 4), c_bm = c(0, 0.25), N = c(35, 70)),
           function(t1half, c_bm, N)
             gf_row('B2-halflife', '2',
                    sprintf('hl-t%.1f-cbm%.2f-N%d', t1half, c_bm, N),
                    500, t1half = t1half, c_bm = c_bm, N = N)),
  pmap_dfr(expand_grid(rho = c(0.5, 0.9), c_bm = c(0, 0.30), N = c(35, 70)),
           function(rho, c_bm, N)
             gf_row('B4-rho', '3',
                    sprintf('rho%.1f-cbm%.2f-N%d', rho, c_bm, N),
                    500, rho = rho, c_bm = c_bm, N = N)))

rv_base <- list(design = 'Hybrid', N = 70, t1half = 0.5,
                carryover_form = 'exponential', weibull_shape = 1,
                dgp_arch = 'mvn', c_bm = 0, hl_analysis = c(0.25, 1))
rvs_cells <- map_dfr(c(0, 0.45), function(c_bm)
  tibble(source = 'rvS', family = '5', sub = NA_character_,
         cell_id = sprintf('slope0.3-cbm%.2f-N70', c_bm), reps = 1000L,
         cell = list(modifyList(rv_base, list(c_bm = c_bm, N = 70,
                                              sd_slope = 0.3)))))

grid <- bind_rows(t1_cells, gvf_cells, gf_cells, rvs_cells) |>
  mutate(N = map_dbl(cell, 'N'), c_bm = map_dbl(cell, 'c_bm'),
         design = map_chr(cell, 'design'),
         key = paste(source, cell_id, sep = '|'))
if (SOURCE != 'all') grid <- grid |> filter(source == SOURCE)
if (SUB != 'all') grid <- grid |> filter(sub == SUB)
stopifnot(nrow(grid) > 0, !anyDuplicated(grid$key))
if (!is.na(MAX_REPS)) grid <- grid |> mutate(reps = pmin(reps, MAX_REPS))
if (SMOKE) grid <- grid |> mutate(reps = 2L)

seed_for <- function(source, cell_id, r) {
  switch(source,
    t1  = 24102600L + r,
    gvf = 23102600L + r,
    gf  = 26102700L + r,
    rvS = label_seed(sprintf('%s-rep-%d', cell_id, r)))
}

## ---------------- trial generation (as simulate_cell_g10) ----------------
gen_trial <- function(cell) {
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
    carryover_form = cell$carryover_form,
    weibull_shape = cell$weibull_shape,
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
  dat <- tryCatch(
    generate_data_multi_path(model_param, resp_param, baseline_param,
                             design_set, stop_on_nonpd = TRUE),
    error = function(e) NULL)
  if (is.null(dat) || nrow(dat) == 0) return(NULL)
  if (dropout_rate > 0)
    dat <- apply_dropout(dat, design_set, rate = dropout_rate,
                         mechanism = dropout_mech, per = dropout_per)
  dat_long <- prepare_long_data(
    dat, design_set, carryover_t1half = cell$t1half,
    carryover_form = cell$carryover_form, weibull_shape = cell$weibull_shape,
    analysis_t1half = analysis_t1half, analysis_form = analysis_form,
    analysis_shape = analysis_shape)
  list(dat = dat, dat_long = dat_long)
}

bl_values <- function(dat) {
  dat |> transmute(ptID = paste(path, ptID, sep = '_'), bl = BL)
}
fit_variant <- function(dl, sel, refit) {
  best <- select_half_life_aic(dl, selection_formula = sel,
                               refit_formula = refit)
  if (is.null(best)) return(NULL)
  r <- cr2_extract(best$fit, best$dl, c('bm:Dbc', 'Dbc:bm'))
  if (is.null(r)) return(NULL)
  tibble(h = best$hl, estimate = r$estimate, std_error = r$std_error,
         p_value = r$p_value, converged = TRUE)
}
FORMS <- list(
  A5s = list(sel = Sx ~ bm + t + Dbc + bm:bl0,
             refit = Sx ~ bm + t + Dbc + bm:Dbc + bm:bl0),
  A4c = list(sel = Sx ~ bm + t + Dbc + bl,
             refit = Sx ~ bm + t + Dbc + bm:Dbc + bl))
fit_one <- function(tr, kind, noise_sd, z) {
  dl <- if (kind == 'A5s') {
    d <- add_bl_rows(tr$dat, tr$dat_long, noise_sd, z)
    d$bl0 <- as.numeric(d$t == 0)
    d
  } else {
    b <- bl_values(tr$dat) |> mutate(bl = bl + noise_sd * z[ptID])
    arrange(left_join(tr$dat_long, b, by = 'ptID'), ptID, t)
  }
  fit_variant(dl, FORMS[[kind]]$sel, FORMS[[kind]]$refit)
}
fit_levels <- function(tr, r) {
  specs <- expand_grid(kind = c('A5s', 'A4c'), m = c(0, LEVELS)) |>
    mutate(method = paste0(kind, m))
  na_row <- function(m) tibble(method = m, h = NA_real_, estimate = NA_real_,
                               std_error = NA_real_, p_value = NA_real_,
                               converged = FALSE, s_visit = NA_real_)
  if (is.null(tr)) return(bind_rows(c(map(specs$method, na_row),
                                      list(na_row('A4g')))))
  s_v <- visit_sd(tr$dat, tr$dat_long)
  ids <- unique(tr$dat_long$ptID)
  z <- setNames(rnorm(length(ids)), ids)
  out <- pmap_dfr(specs, function(kind, m, method) {
    res <- fit_one(tr, kind, m * s_v, z)
    if (is.null(res)) return(na_row(method))
    mutate(res, method = method, s_visit = s_v)
  })
  if (r <= GUARD_REPS) {
    g <- fit_spec_s7(tr$dat_long, 'E7null_cr2')
    out <- bind_rows(out, tibble(method = 'A4g', h = g$best_t_half,
                                 estimate = g$estimate,
                                 std_error = g$std_error,
                                 p_value = g$p_value,
                                 converged = g$converged, s_visit = s_v))
  }
  out
}

## ---------------- stored A4, for the guard ----------------
load_stored <- function()
  readRDS(file.path(DATA_DIR, 'a5-baseline/all.rds')) |>
    filter(method == 'A4') |>
    transmute(source, cell_id, rep, estimate_stored = estimate,
              h_stored = h)

## ---------------- --time ----------------
if (TIME) {
  probe <- grid |> group_by(source, N, design) |> slice(1) |> ungroup()
  probe$secs <- map_dbl(seq_len(nrow(probe)), function(i) {
    set.seed(seed_for(probe$source[i], probe$cell_id[i], 1L)); t0 <- Sys.time()
    for (k in 1:2) fit_levels(gen_trial(probe$cell[[i]]), 1L)
    as.numeric(Sys.time() - t0, units = 'secs') / 2
  })
  load <- grid |> count(source, N, design, wt = reps, name = 'reps') |>
    left_join(select(probe, source, N, design, secs),
              by = c('source', 'N', 'design')) |>
    mutate(core_h = reps * secs / 3600)
  print(as.data.frame(load), digits = 3)
  cat(sprintf('%d trials; %.1f core-hours; %.1f h wall on %d cores\n',
              sum(load$reps), sum(load$core_h), sum(load$core_h) / CORES,
              CORES))
  quit(save = 'no')
}

## ---------------- run ----------------
if (!SMOKE) guard_out_dir(OUT_DIR)
dir.create(ck_dir, recursive = TRUE, showWarnings = FALSE)
jobs <- grid |> select(source, cell_id, reps) |>
  mutate(rep = map(reps, seq_len)) |> select(-reps) |> unnest(rep)
cat(sprintf('A5 variants, noise levels 0 and %s: %d cells, %d trials\n',
            paste(LEVELS, collapse = ', '), nrow(grid), nrow(jobs)))

one_job <- function(i) {
  src <- jobs$source[i]; cid <- jobs$cell_id[i]; r <- jobs$rep[i]
  f <- file.path(ck_dir, sprintf('%s--%s-rep-%04d.rds', src, cid, r))
  if (file.exists(f)) return(invisible(NULL))
  cell <- grid$cell[[match(paste(src, cid, sep = '|'), grid$key)]]
  set.seed(seed_for(src, cid, r))
  res <- tryCatch(fit_levels(gen_trial(cell), r), error = function(e) NULL)
  if (!is.null(res))
    saveRDS(mutate(res, source = src, cell_id = cid, rep = r, .before = 1), f)
  invisible(NULL)
}
t0 <- Sys.time()
invisible(mclapply(seq_len(nrow(jobs)), one_job, mc.cores = CORES,
                   mc.preschedule = FALSE))
elapsed_min <- as.numeric(Sys.time() - t0, units = 'mins')

files <- list.files(ck_dir, full.names = TRUE)
files <- files[sub('-rep-\\d+\\.rds$', '', basename(files)) %in%
                 paste(grid$source, grid$cell_id, sep = '--')]
res <- bind_rows(lapply(files, readRDS)) |>
  left_join(select(grid, source, family, sub, cell_id, N, c_bm, design),
            by = c('source', 'cell_id'))
saveRDS(res, file.path(OUT_DIR, 'all.rds'))
cat(sprintf('%d of %d trials present (%.1f min this run)\n',
            nrow(distinct(res, source, cell_id, rep)), nrow(jobs),
            elapsed_min))

guard <- res |> filter(method == 'A4g') |>
  select(source, cell_id, rep, estimate, h) |>
  left_join(load_stored(), by = c('source', 'cell_id', 'rep')) |>
  mutate(abs_diff = abs(estimate - estimate_stored),
         match = (is.na(estimate) & is.na(estimate_stored)) |
           (!is.na(abs_diff) & abs_diff <= GUARD_TOL &
              (is.na(h) | is.na(h_stored) | h == h_stored)))
guard_tab <- guard |>
  group_by(source) |>
  summarise(trials = n(), matched = sum(match),
            max_abs_diff = suppressWarnings(max(abs_diff, na.rm = TRUE)),
            .groups = 'drop')
cat('\nGuard (plain A4 refit against stored A4):\n')
print(as.data.frame(guard_tab), row.names = FALSE)
saveRDS(guard, file.path(OUT_DIR, 'guard.rds'))
saveRDS(list(script = '64-run-a5-variants.R', levels = LEVELS, source = SOURCE, sub = SUB,
             max_reps = MAX_REPS, smoke = SMOKE, date = Sys.time(),
             guard_tol = GUARD_TOL, guard_pass = all(guard$match),
             elapsed_min_this_run = elapsed_min,
             r_version = R.version.string,
             git_sha = tryCatch(system('git rev-parse --short HEAD',
                                       intern = TRUE),
                                error = function(e) NA_character_)),
        file.path(OUT_DIR, 'meta.rds'))
cat(sprintf('Written: %s\n', OUT_DIR))
