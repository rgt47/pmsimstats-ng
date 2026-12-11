## analysis/scripts/analysis-model-evaluation/01-run-baseline-row.R
##
## Paper 17. Refits two stored studies with the baseline row, so that the
## fits are A4b and not A4.
##
##   --study slope    the patient-slope cell of script 44 (Hybrid, N = 70,
##                    half-life 0.5, slope SD 0.3, published parameters).
##                    Fits: A4b and A4b with a random slope (half-life by
##                    AIC on the null model), A4b-full and A4b-full with a
##                    random slope (AIC on the interaction model).
##   --study slopefact  the slope cell widened to a factorial: slope SD 0,
##                    0.15, 0.3, 0.6 x N 35, 70 x c_bm 0, 0.45 (published
##                    parameters). Fits: A4b and A4b with a random slope.
##                    New cells, so there is no stored estimate to guard
##                    against.
##   --study gee      GEE (exchangeable working correlation, Mancl-DeRouen
##                    variance) against A3b and A4b, all with the baseline
##                    row, in Hybrid cells with half-life 0.5 and 1, N 35
##                    and 70, c_bm 0 and 0.45 (published parameters). The
##                    GEE uses the exposure-weighted predictor at the true
##                    half-life. No stored estimate to guard against.
##   --study effects  the random-effect structures of script 29 (A4b-full,
##                    + slope, + expectancy, + both) in 12 cells.
##
## The trial of each replicate is regenerated with the seed of the stored
## run. Each job also fits the stored model without the row and compares
## its estimate with the stored one (guard), so a change of platform or
## seed shows up. The baseline row is the one of script 75: Sx = BL,
## t = 0, every drug term and the expectancy at zero.
##
## Usage (repository root):
##   Rscript analysis/scripts/analysis-model-evaluation/01-run-baseline-row.R \
##     --study slope|slopefact|gee|effects [--reps R] [--cores K] [--smoke]
args <- commandArgs(trailingOnly = TRUE)
argv <- function(k, d) if (k %in% args) args[which(args == k) + 1] else d
STUDY <- argv('--study', 'slope')
if (STUDY %in% c('slope', 'slopefact', 'gee')) Sys.setenv(PMSIM_PARAMS = 'published')
suppressMessages({
  library(dplyr); library(purrr); library(tibble); library(tidyr)
  library(parallel)
})
source('implementations/tidyverse/R/functions.R')
source('analysis/scripts/carryover-sensitivity/simulation-core.R')

SMOKE <- '--smoke' %in% args
REPS  <- as.integer(argv('--reps', if (STUDY == 'slope') 1000 else 500))
if (SMOKE) REPS <- 3L
CORES <- as.integer(argv('--cores', Sys.getenv('SIM_CORES', '8')))
DATA  <- 'analysis/data/carryover-sensitivity'
OUT_DIR <- file.path('analysis/data/analysis-model-evaluation',
                     paste0(STUDY, '-baseline', if (SMOKE) '-smoke' else ''))
guard_out_dir(OUT_DIR)
ck_dir <- file.path(OUT_DIR, 'trials')
dir.create(ck_dir, recursive = TRUE, showWarnings = FALSE)
GUARD_TOL <- 1e-6

add_bl_rows <- function(dat, dat_long) {
  pts <- dat_long |> distinct(ptID, path, bm)
  bl <- dat |> transmute(ptID = paste(path, ptID, sep = '_'), Sx = BL)
  bl_rows <- pts |> inner_join(bl, by = 'ptID') |>
    mutate(timepoint_name = 'BL', t = 0, Db = 0, Dbc = 0, L = 0,
           tsd = 0, De = 0)
  stopifnot(nrow(bl_rows) == nrow(pts), min(dat_long$t) > 0)
  bind_rows(bl_rows, dat_long) |> arrange(ptID, t)
}

FULL <- Sx ~ bm + t + Dbc + bm:Dbc
fit_one <- function(dl, random, label, null_sel) {
  na <- tibble(method = label, h = NA_real_, estimate = NA_real_,
               std_error = NA_real_, p_value = NA_real_, converged = FALSE)
  best <- tryCatch(
    select_half_life_aic(dl, random = random,
      selection_formula = if (null_sel) E7_NULL_SELECTION else FULL),
    error = function(e) NULL)
  if (is.null(best)) return(na)
  r <- cr2_extract(best$fit, best$dl, c('bm:Dbc', 'Dbc:bm'))
  if (is.null(r)) return(na)
  tibble(method = label, h = best$hl, estimate = r$estimate,
         std_error = r$std_error, p_value = r$p_value, converged = TRUE)
}

gen_trial <- function(cell, rho = 0.7) {
  design_set <- build_design_set(cell$design)
  mp <- list(N = cell$N, carryover_t1half = cell$t1half,
             carryover_form = cell$carryover_form,
             weibull_shape = cell$weibull_shape,
             dgp_architecture = cell$dgp_arch, c.bm = cell$c_bm,
             c.tv = rho, c.pb = rho, c.br = rho, c.cf1t = 0.2, c.cfct = 0.2,
             c.bm.bl = default_val(cell[['c_bl']], 0),
             c.bm.tv = default_val(cell[['c_tv']], 0),
             b.bm.tv = default_val(cell[['b_tv']], 0),
             b.bm.tv.trend = default_val(cell[['b_tv_trend']], 0),
             sd_slope = default_val(cell[['sd_slope']], 0),
             c.bm.pb = default_val(cell[['c_pb']], 0))
  dat <- generate_data_multi_path(mp, default_resp_param(),
                                  default_baseline_param(), design_set,
                                  stop_on_nonpd = TRUE)
  dl <- prepare_long_data(dat, design_set, carryover_t1half = cell$t1half,
                          carryover_form = cell$carryover_form,
                          weibull_shape = cell$weibull_shape,
                          analysis_t1half = cell$t1half,
                          analysis_form = cell$carryover_form,
                          analysis_shape = cell$weibull_shape)
  list(dat = dat, dl = dl)
}

if (STUDY == 'slope') {
  base <- list(design = 'Hybrid', N = 70, t1half = 0.5,
               carryover_form = 'exponential', weibull_shape = 1,
               dgp_arch = 'mvn', c_bm = 0, sd_slope = 0.3)
  cells <- map(c(0, 0.45), ~ modifyList(base, list(c_bm = .x)))
  names(cells) <- sprintf('slope0.3-cbm%.2f-N70', c(0, 0.45))
  seed_of <- function(id, r) label_seed(sprintf('%s-rep-%d', id, r))
  fits <- function(tr) {
    wr <- add_bl_rows(tr$dat, tr$dl)
    bind_rows(
      fit_one(tr$dl, ~1 | ptID, 'A4_norow', TRUE),
      fit_one(wr, ~1 | ptID, 'A4b', TRUE),
      fit_one(wr, ~1 + t | ptID, 'A4brs', TRUE),
      fit_one(wr, ~1 | ptID, 'A4bfull', FALSE),
      fit_one(wr, ~1 + t | ptID, 'A4bfullrs', FALSE))
  }
} else if (STUDY == 'slopefact') {
  base <- list(design = 'Hybrid', t1half = 0.5, carryover_form = 'exponential',
               weibull_shape = 1, dgp_arch = 'mvn')
  grid <- expand_grid(sd_slope = c(0, 0.15, 0.3, 0.6), N = c(35, 70),
                      c_bm = c(0, 0.45)) |>
    mutate(cell_id = sprintf('slopefact%.2f-cbm%.2f-N%d', sd_slope, c_bm, N))
  cells <- map(seq_len(nrow(grid)), ~ modifyList(base, as.list(grid[.x, 1:3])))
  names(cells) <- grid$cell_id
  seed_of <- function(id, r) label_seed(sprintf('%s-rep-%d', id, r))
  fits <- function(tr) {
    wr <- add_bl_rows(tr$dat, tr$dl)
    bind_rows(
      fit_one(wr, ~1 | ptID, 'A4b', TRUE),
      fit_one(wr, ~1 + t | ptID, 'A4brs', TRUE))
  }
} else if (STUDY == 'gee') {
  base <- list(design = 'Hybrid', carryover_form = 'exponential',
               weibull_shape = 1, dgp_arch = 'mvn')
  grid <- expand_grid(t1half = c(0.5, 1), N = c(35, 70), c_bm = c(0, 0.45)) |>
    mutate(cell_id = sprintf('gee-t%.1f-cbm%.2f-N%d', t1half, c_bm, N))
  cells <- map(seq_len(nrow(grid)), ~ modifyList(base, as.list(grid[.x, 1:3])))
  names(cells) <- grid$cell_id
  seed_of <- function(id, r) label_seed(sprintf('%s-rep-%d', id, r))
  fit_spec_row <- function(dl, spec, label) {
    o <- fit_spec_s7(dl, spec)
    tibble(method = label, h = NA_real_, estimate = o$estimate,
           std_error = o$std_error, p_value = o$p_value,
           converged = o$converged)
  }
  fits <- function(tr) {
    wr <- add_bl_rows(tr$dat, tr$dl)
    g <- fit_gee_md(wr)
    bind_rows(
      fit_spec_row(wr, 'E2cr2', 'A3b'),
      fit_one(wr, ~1 | ptID, 'A4b', TRUE),
      tibble(method = 'GEE', h = NA_real_, estimate = g$estimate,
             std_error = g$std_error, p_value = g$p_value,
             converged = g$converged))
  }
} else {
  base <- list(design = 'Hybrid', t1half = 0.5, carryover_form = 'exponential',
               weibull_shape = 1, dgp_arch = 'mvn')
  pf <- c(none = NA_character_, progtvconst = 'c_tv', progpb = 'c_pb')
  grid <- expand_grid(pathway = names(pf), c_bm = c(0, 0.45), N = c(35, 70)) |>
    mutate(strength = ifelse(pathway == 'none', 0, 0.6),
           cell_id = sprintf('%s-conf%.1f-cbm%.2f-N%d', pathway, strength,
                             c_bm, N))
  cells <- map(seq_len(nrow(grid)), function(i) {
    cl <- modifyList(base, list(N = grid$N[i], c_bm = grid$c_bm[i]))
    if (!is.na(pf[[grid$pathway[i]]])) cl[[pf[[grid$pathway[i]]]]] <- grid$strength[i]
    cl
  })
  names(cells) <- grid$cell_id
  seed_of <- function(id, r) 25102600L + r
  fits <- function(tr) {
    wr <- add_bl_rows(tr$dat, tr$dl)
    bind_rows(
      fit_one(tr$dl, ~1 | ptID, 'A4bfull_norow', FALSE),
      fit_one(wr, ~1 | ptID, 'A4bfull', FALSE),
      fit_one(wr, ~1 + t | ptID, 'A4bfullrs', FALSE),
      fit_one(wr, ~1 + De | ptID, 'A4bfullre', FALSE),
      fit_one(wr, ~1 + t + De | ptID, 'A4bfullrse', FALSE))
  }
}

jobs <- expand.grid(cell_id = names(cells), rep = seq_len(REPS),
                    stringsAsFactors = FALSE)
one_job <- function(i) {
  id <- jobs$cell_id[i]; r <- jobs$rep[i]
  f <- file.path(ck_dir, sprintf('%s-rep-%04d.rds', id, r))
  if (file.exists(f)) return(invisible(NULL))
  set.seed(seed_of(id, r))
  tr <- tryCatch(gen_trial(cells[[id]]), error = function(e) NULL)
  if (is.null(tr)) return(invisible(NULL))
  res <- fits(tr) |>
    mutate(cell_id = id, rep = r, c_bm = cells[[id]]$c_bm, N = cells[[id]]$N,
           .before = 1)
  saveRDS(res, f)
  invisible(NULL)
}

t0 <- Sys.time()
invisible(mclapply(seq_len(nrow(jobs)), one_job, mc.cores = CORES,
                   mc.preschedule = FALSE))
cat(sprintf('%.1f min for %d jobs\n',
            as.numeric(Sys.time() - t0, units = 'mins'), nrow(jobs)))
res <- bind_rows(lapply(list.files(ck_dir, full.names = TRUE), readRDS))
saveRDS(res, file.path(OUT_DIR, 'all.rds'))

if (STUDY %in% c('slope', 'effects')) {
  ref <- if (STUDY == 'slope') {
    readRDS(file.path(DATA, 'published/referee-variants/block-S-g10/all.rds')) |>
      filter(method == 'E7null_cr2') |> select(cell_id, rep, est_ref = estimate)
  } else {
    readRDS(file.path(DATA, 'g9-random-effects/all.rds')) |>
      filter(method == 'G9') |> select(cell_id, rep, est_ref = estimate)
  }
  gl <- if (STUDY == 'slope') 'A4_norow' else 'A4bfull_norow'
  chk <- res |> filter(method == gl, converged) |>
    inner_join(ref, by = c('cell_id', 'rep')) |>
    mutate(gap = abs(estimate - est_ref))
  n_miss <- sum(!(chk$gap < GUARD_TOL))
  cat(sprintf('guard: %d paired fits, %d beyond %.0e, max |diff| %.2g\n',
              nrow(chk), n_miss, GUARD_TOL, max(chk$gap, na.rm = TRUE)))
  saveRDS(chk |> select(cell_id, rep, gap), file.path(OUT_DIR, 'guard.rds'))
} else {
  cat('new cells: no stored estimate, no guard\n')
}

summ <- res |>
  group_by(cell_id, c_bm, N, method) |>
  summarise(n = n(), reject = mean(p_value[converged] < 0.05),
            mcse = sqrt(reject * (1 - reject) / sum(converged)),
            fail = mean(!converged),
            kappa = mean(std_error, na.rm = TRUE) / sd(estimate, na.rm = TRUE),
            .groups = 'drop')
print(as.data.frame(summ))
saveRDS(summ, file.path(OUT_DIR, 'summary.rds'))
