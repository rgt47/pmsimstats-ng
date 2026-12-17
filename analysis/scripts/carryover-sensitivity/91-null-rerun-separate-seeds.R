## analysis/scripts/carryover-sensitivity/91-null-rerun-separate-seeds.R
##
## Reruns two blocks of paper 02 with a separate seed for every setting
## (planning/engine-null-rate-gap.md; review/independent-review-2026-12-16.md,
## Section 6, Correctness item 1).
##
##   set a  the 24 patient-level dropout settings of script 59 (Hybrid,
##          t1/2 = 0.5 week, MCAR or MAR, rate 0.1 to 0.3, N 35 or 70,
##          c_bm 0 or 0.45). The stored runs (scripts 59 and 75) seed
##          replicate r of every setting with 26102700 + r, so settings
##          share complete data.
##   set b  the 12 null settings at N = 300 and 600 of script 79
##          (--study ssnull: CO, OL+BDC, Hybrid; t1/2 0 or 1 week).
##          The stored run seeds cell i once with 12520000 + i.
##
## Every trial is fitted by A0b to A4b (E0, E1, E1cr2, E2cr2,
## E7null_cr2, each with the baseline row of scripts 59, 75 and 79).
## Setting k has the base seed 91000000 + 100000 k; replicate r is
## seeded with base + r. Work is split into chunks of trials, each
## checkpointed to one file.
##
## Usage (repository root):
##   Rscript analysis/scripts/carryover-sensitivity/91-null-rerun-separate-seeds.R \
##     [--pilot] [--reps-a R] [--reps-b R] [--reps-b-ext R] [--cores K]
##     [--check-stored] [--summarise] [--only-k K1,K2,...]
##
## --reps-b-ext sets the replicates of the OL+BDC and Hybrid cells of set b.
## --only-k runs only the listed settings, so the run can be split across
## hosts; such a partial run skips the summary, which is made once all
## chunk files are gathered in one place (--summarise).
## --check-stored regenerates a few stored trials with their stored seeds
## and compares the estimates (a check that this driver reproduces the
## stored engine path).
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
PILOT  <- '--pilot' %in% args
REPS_A <- as.integer(argv('--reps-a', if (PILOT) 20 else 1000))
REPS_B <- as.integer(argv('--reps-b', if (PILOT) 20 else 1000))
REPS_BX <- as.integer(argv('--reps-b-ext', REPS_B))
CORES  <- as.integer(argv('--cores', max(1L, parallelly::availableCores() - 1L)))
ONLY_K <- if ('--only-k' %in% args)
  as.integer(strsplit(argv('--only-k', ''), ',')[[1]]) else NULL
CHUNK  <- 25L
DATA_DIR <- 'analysis/data/carryover-sensitivity/published'
OUT_DIR <- file.path(DATA_DIR, if (PILOT) 'null-rerun-separate-seeds-pilot'
                     else 'null-rerun-separate-seeds')
ck_dir <- file.path(OUT_DIR, 'chunks')

## ---------------- settings ----------------
set_a <- expand_grid(N = c(35, 70), dropout_mech = c('MCAR', 'MAR'),
                     dropout_rate = c(0.1, 0.2, 0.3), c_bm = c(0, 0.45)) |>
  mutate(set = 'a', design = 'Hybrid', t1half = 0.5, dropout_per = 'patient',
         stored_id = sprintf('drop-%s%.1f-cbm%.2f-N%d-pt', dropout_mech,
                             dropout_rate, c_bm, N),
         reps = REPS_A)
set_b <- expand_grid(design = c('CO', 'OLBDC', 'Hybrid'), t1half = c(0, 1),
                     c_bm = 0, N = c(300, 600)) |>
  mutate(set = 'b', dropout_rate = 0, dropout_mech = NA_character_,
         dropout_per = NA_character_,
         stored_id = sprintf('design=%s;t1half=%g;c_bm=0;N=%d', design,
                             t1half, N),
         reps = ifelse(design == 'CO', REPS_B, REPS_BX))
settings <- bind_rows(set_a, set_b) |>
  mutate(k = row_number(),
         setting_id = sprintf('%s%02d-%s', set, k, stored_id),
         seed_base = 91000000L + 100000L * k)
stopifnot(!anyDuplicated(settings$seed_base), max(settings$reps) < 100000L)
stopifnot(is.null(ONLY_K) || all(ONLY_K %in% settings$k))

make_cell <- function(s) {
  list(design = s$design, N = s$N, t1half = s$t1half, c_bm = s$c_bm,
       carryover_form = 'exponential', weibull_shape = 1, dgp_arch = 'mvn',
       dropout_rate = s$dropout_rate, dropout_mech = s$dropout_mech,
       dropout_per = s$dropout_per)
}

## ---------------- trial generation and fits (scripts 59, 75, 79) --------
add_bl_rows <- function(dat, dat_long) {
  pts <- dat_long |> distinct(ptID, path, bm)
  bl <- dat |> transmute(ptID = paste(path, ptID, sep = '_'), Sx = BL)
  bl_rows <- pts |> inner_join(bl, by = 'ptID') |>
    mutate(timepoint_name = 'BL', t = 0, Db = 0, Dbc = 0, L = 0,
           tsd = 0, De = 0)
  stopifnot(nrow(bl_rows) == nrow(pts), min(dat_long$t) > 0)
  ## cr2_extract() clusters by row position, so rows are sorted.
  bind_rows(bl_rows, dat_long) |> arrange(ptID, t)
}

gen_trial <- function(cell) {
  design_set <- build_design_set(cell$design)
  resp_param <- default_resp_param()
  baseline_param <- default_baseline_param()
  rho <- 0.7
  model_param <- list(
    N = cell$N, carryover_t1half = cell$t1half,
    carryover_form = cell$carryover_form, weibull_shape = cell$weibull_shape,
    dgp_architecture = cell$dgp_arch, c.bm = cell$c_bm,
    c.tv = rho, c.pb = rho, c.br = rho, c.cf1t = 0.2, c.cfct = 0.2,
    c.bm.bl = 0, c.bm.tv = 0, b.bm.tv = 0, b.bm.tv.trend = 0,
    sd_slope = 0, c.bm.pb = 0)
  dat <- tryCatch(
    generate_data_multi_path(model_param, resp_param, baseline_param,
                             design_set, stop_on_nonpd = TRUE),
    error = function(e) NULL)
  if (is.null(dat) || nrow(dat) == 0) return(NULL)
  if (cell$dropout_rate > 0)
    dat <- apply_dropout(dat, design_set, rate = cell$dropout_rate,
                         mechanism = cell$dropout_mech,
                         per = cell$dropout_per)
  dl <- prepare_long_data(
    dat, design_set, carryover_t1half = cell$t1half,
    carryover_form = cell$carryover_form, weibull_shape = cell$weibull_shape,
    analysis_t1half = cell$t1half, analysis_form = cell$carryover_form,
    analysis_shape = cell$weibull_shape)
  list(dat = dat, dl = dl)
}

SPECS <- c(A0b = 'E0', A1b = 'E1', A2b = 'E1cr2', A3b = 'E2cr2',
           A4b = 'E7null_cr2')
fit_rungs <- function(tr, with_row = TRUE) {
  na_tab <- tibble(method = names(SPECS), h = NA_real_, estimate = NA_real_,
                   std_error = NA_real_, p_value = NA_real_,
                   converged = FALSE)
  if (is.null(tr)) return(na_tab)
  d <- if (with_row) add_bl_rows(tr$dat, tr$dl) else tr$dl
  imap_dfr(SPECS, function(spec, m) {
    out <- tryCatch(
      if (spec == 'E0') fit_spec_e0(d) else fit_spec_s7(d, spec),
      error = function(e) NULL)
    if (is.null(out)) return(filter(na_tab, method == m))
    h <- if ('best_t_half' %in% names(out)) out$best_t_half else NA_real_
    tibble(method = m, h = h, estimate = out$estimate,
           std_error = out$std_error, p_value = out$p_value,
           converged = out$converged)
  })
}

## ---------------- --check-stored ----------------
if ('--check-stored' %in% args) {
  chk <- list()
  ss <- readRDS(file.path(DATA_DIR, 'extensions-baseline/ssnull/all.rds'))
  sb1 <- settings |> filter(set == 'b') |> slice(1)
  stopifnot(sb1$stored_id == ss$cell_id[ss$cell_i == 1][1])
  set.seed(12020000L + 5L * 100000L + 1L)
  for (r in 1:2) {
    t0 <- Sys.time()
    new <- fit_rungs(gen_trial(make_cell(sb1)))
    chk[[length(chk) + 1]] <- new |>
      mutate(block = 'ssnull cell 1', rep = r,
             secs = as.numeric(Sys.time() - t0, units = 'secs')) |>
      left_join(ss |> filter(cell_i == 1, rep == r) |>
                  select(method, est_stored = estimate), by = 'method')
  }
  rd <- function(f) readRDS(file.path(DATA_DIR, f, 'all.rds')) |>
    filter(source == 'gf', cell_id == 'drop-MAR0.2-cbm0.00-N70-pt', rep == 1)
  st <- bind_rows(rd('ladder-baseline'), rd('ladder-baseline-a1'),
                  rd('a5-baseline') |> mutate(method = sub('^A5$', 'A4b',
                                                           method))) |>
    filter(method %in% names(SPECS)) |> select(method, est_stored = estimate)
  sa <- settings |> filter(stored_id == 'drop-MAR0.2-cbm0.00-N70-pt')
  set.seed(26102700L + 1L)
  t0 <- Sys.time()
  chk[[length(chk) + 1]] <- fit_rungs(gen_trial(make_cell(sa))) |>
    mutate(block = 'dropout MAR0.2 N70', rep = 1L,
           secs = as.numeric(Sys.time() - t0, units = 'secs')) |>
    left_join(st, by = 'method')
  chk <- bind_rows(chk) |> mutate(abs_diff = abs(estimate - est_stored))
  print(as.data.frame(chk |> select(block, rep, method, estimate, est_stored,
                                    abs_diff, secs)), digits = 6)
  cat(sprintf('max abs diff %.3g\n', max(chk$abs_diff, na.rm = TRUE)))
  quit(save = 'no')
}

## ---------------- run ----------------
if (!'--summarise' %in% args) {
  guard_out_dir(OUT_DIR)
  dir.create(ck_dir, recursive = TRUE, showWarnings = FALSE)
  jobs <- settings |>
    select(k, setting_id, reps, N) |>
    mutate(chunk = map(reps, ~ split(seq_len(.x),
                                     ceiling(seq_len(.x) / CHUNK)))) |>
    unnest(chunk) |>
    mutate(first = map_int(chunk, min)) |>
    arrange(desc(N), k, first)
  if (!is.null(ONLY_K)) jobs <- filter(jobs, k %in% ONLY_K)
  cat(sprintf('%d settings, %d trials, %d chunks, %d cores\n',
              n_distinct(jobs$k), length(unlist(jobs$chunk)), nrow(jobs),
              CORES))
  write.csv(settings |> select(k, setting_id, set, design, N, t1half, c_bm,
                               dropout_mech, dropout_rate, reps, seed_base,
                               stored_id),
            file.path(OUT_DIR, 'settings.csv'), row.names = FALSE)
  one_job <- function(j) {
    s <- settings[settings$k == jobs$k[j], ]
    reps <- jobs$chunk[[j]]
    f <- file.path(ck_dir, sprintf('k%02d-r%05d.rds', s$k, min(reps)))
    if (file.exists(f)) return(invisible(NULL))
    cell <- make_cell(s)
    res <- map_dfr(reps, function(r) {
      seed <- s$seed_base + r
      set.seed(seed)
      t0 <- Sys.time()
      out <- tryCatch(fit_rungs(gen_trial(cell)), error = function(e)
        fit_rungs(NULL))
      out |> mutate(k = s$k, rep = r, seed = seed,
                    secs = as.numeric(Sys.time() - t0, units = 'secs'),
                    .before = 1)
    })
    saveRDS(res, f)
    invisible(NULL)
  }
  t0 <- Sys.time()
  invisible(mclapply(seq_len(nrow(jobs)), one_job, mc.cores = CORES,
                     mc.preschedule = FALSE))
  elapsed <- as.numeric(Sys.time() - t0, units = 'mins')
  cat(sprintf('Run finished in %.1f min\n', elapsed))
  saveRDS(list(script = '91-null-rerun-separate-seeds.R', pilot = PILOT,
               reps_a = REPS_A, reps_b = REPS_B, reps_b_ext = REPS_BX,
               only_k = ONLY_K,
               cores = CORES, date = Sys.time(), elapsed_min = elapsed,
               host = Sys.info()[['nodename']],
               r_version = R.version.string,
               git_sha = tryCatch(system('git rev-parse --short HEAD',
                                         intern = TRUE),
                                  error = function(e) NA_character_)),
          file.path(OUT_DIR, sprintf('meta-%s%s.rds',
                                     format(Sys.time(), '%Y%m%d-%H%M'),
                                     if (is.null(ONLY_K)) '' else
                                       paste0('-k', paste(ONLY_K,
                                                          collapse = '-')))))
  if (!is.null(ONLY_K)) {
    cat('Partial run (--only-k): summary skipped.\n')
    quit(save = 'no')
  }
}

## ---------------- summarise ----------------
files <- list.files(ck_dir, full.names = TRUE, pattern = '\\.rds$')
res <- bind_rows(lapply(files, readRDS)) |>
  left_join(settings |> select(k, setting_id, set, design, N, t1half, c_bm,
                               dropout_mech, dropout_rate, seed_base,
                               stored_id),
            by = 'k') |>
  mutate(valid = converged & !is.na(p_value))
saveRDS(res, file.path(OUT_DIR, 'all.rds'))

## Stored per-trial rejections, by the same validity rule.
st_a <- bind_rows(
  readRDS(file.path(DATA_DIR, 'ladder-baseline/all.rds')),
  readRDS(file.path(DATA_DIR, 'ladder-baseline-a1/all.rds')),
  readRDS(file.path(DATA_DIR, 'a5-baseline/all.rds')) |>
    mutate(method = sub('^A5$', 'A4b', method))) |>
  filter(source == 'gf', grepl('^drop-.*-pt$', cell_id),
         method %in% names(SPECS)) |>
  transmute(stored_id = cell_id, rep, method, p_value, converged)
st_b <- readRDS(file.path(DATA_DIR, 'extensions-baseline/ssnull/all.rds')) |>
  transmute(stored_id = cell_id, rep, method, p_value, converged)
stored <- bind_rows(st_a, st_b) |>
  mutate(valid = converged & !is.na(p_value), rej = p_value < 0.05)

per_setting <- function(d) d |>
  summarise(n_trials = n(), n_valid = sum(valid), n_nonconv = sum(!valid),
            reject = mean(p_value[valid] < 0.05), .groups = 'drop') |>
  mutate(mcse = sqrt(reject * (1 - reject) / n_valid),
         mcse_nominal = sqrt(0.05 * 0.95 / n_valid))
new_sum <- res |>
  group_by(k, setting_id, set, design, N, t1half, c_bm, dropout_mech,
           dropout_rate, seed_base, stored_id, method) |>
  per_setting() |>
  mutate(mean_secs = NA_real_)
secs <- res |> distinct(k, rep, secs) |> group_by(k) |>
  summarise(mean_secs = mean(secs), .groups = 'drop')
new_sum <- new_sum |> select(-mean_secs) |> left_join(secs, by = 'k')
st_sum <- stored |> group_by(stored_id, method) |> per_setting() |>
  rename_with(~ paste0('stored_', .x), -c(stored_id, method))
cmp <- new_sum |>
  left_join(st_sum, by = c('stored_id', 'method')) |>
  mutate(diff = reject - stored_reject,
         diff_se = sqrt(mcse^2 + stored_mcse^2),
         z = diff / diff_se,
         new_in_band = abs(reject - 0.05) <= 2 * mcse_nominal,
         stored_in_band = abs(stored_reject - 0.05) <= 2 * stored_mcse_nominal)
write.csv(cmp |> arrange(k, method),
          file.path(OUT_DIR, 'null-rerun-per-setting.csv'), row.names = FALSE)

## Pooled null rates. New settings are independent, so the pooled error
## is binomial over all valid fits. The stored dropout settings share
## replicate seeds, so their pooled error clusters by replicate index;
## the stored ssnull cells have distinct seeds.
pool_new <- res |> filter(c_bm == 0, valid) |>
  mutate(grp = ifelse(set == 'a', 'a: dropout nulls (12)',
                      sprintf('b: %s', design))) |>
  group_by(grp, method) |>
  summarise(n = n(), reject = mean(p_value < 0.05), .groups = 'drop') |>
  mutate(se = sqrt(reject * (1 - reject) / n))
st_meta <- settings |> filter(c_bm == 0) |> select(stored_id, set, design)
st_null <- stored |> inner_join(st_meta, by = 'stored_id') |> filter(valid) |>
  mutate(grp = ifelse(set == 'a', 'a: dropout nulls (12)',
                      sprintf('b: %s', design)))
pool_st <- st_null |>
  group_by(grp, method) |>
  group_modify(function(d, key) {
    p <- mean(d$rej); n <- nrow(d)
    se_ind <- sqrt(p * (1 - p) / n)
    cl <- if (key$grp == 'a: dropout nulls (12)') d$rep else
      paste(d$stored_id, d$rep)
    u <- tapply(d$rej - p, cl, sum)
    se_cl <- sqrt(sum(u^2)) / n
    tibble(stored_n = n, stored_reject = p, stored_se_ind = se_ind,
           stored_se_clustered = se_cl)
  }) |> ungroup()
pooled <- pool_new |> left_join(pool_st, by = c('grp', 'method')) |>
  mutate(diff = reject - stored_reject,
         diff_se = sqrt(se^2 + stored_se_clustered^2), z = diff / diff_se)
write.csv(pooled, file.path(OUT_DIR, 'null-rerun-pooled.csv'),
          row.names = FALSE)

## Wall-time model for planning: mean seconds per trial by set and N.
tm <- res |> distinct(k, rep, secs, set, design, N) |>
  group_by(set, design, N) |>
  summarise(trials = n(), mean_secs = mean(secs), .groups = 'drop')
write.csv(tm, file.path(OUT_DIR, 'null-rerun-timing.csv'), row.names = FALSE)
print(as.data.frame(tm), digits = 3)
full <- settings |> left_join(tm |> select(set, design, N, mean_secs),
                              by = c('set', 'design', 'N')) |>
  mutate(core_h = reps * mean_secs / 3600)
cat(sprintf('Projected at the requested reps: %.1f core-h, %.2f h on %d cores\n',
            sum(full$core_h), sum(full$core_h) / CORES, CORES))
print(as.data.frame(pooled), digits = 3)
cat(sprintf('Written: %s\n', OUT_DIR))
