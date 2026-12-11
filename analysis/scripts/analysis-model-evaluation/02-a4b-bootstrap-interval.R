## analysis/scripts/analysis-model-evaluation/02-a4b-bootstrap-interval.R
##
## Paper 17. A selection-aware interval for A4b, the recommended analysis
## of paper 02 with the baseline row. This is script 52 with the baseline
## row added to every dataset, the original and each resample. The trials
## and the resampling seeds are those of script 52, so the interval is
## paired with the stored A4 one.
##
## For each replicate r: regenerate the trial from job 27's seed
## (24102600 + r), add the baseline row (Sx = BL, t = 0, drug terms and
## expectancy 0), fit A4b (half-life by ML AIC over {0.25, 0.5, 1, 2} on
## the model without the interaction, REML refit, CR2 test), then draw B
## datasets, baseline row included, from the fitted interaction model and
## rerun the whole procedure on each.
##
## Guards. The no-row fit of the same trial must reproduce the stored
## A4 estimate of job 27 (published parameters), and the with-row fit must
## reproduce the stored A4b estimate of script 59 where it is stored.
##
## Usage (repository root; published parameters are forced):
##   Rscript analysis/scripts/analysis-model-evaluation/02-a4b-bootstrap-interval.R \
##     [--reps-from A] [--reps-to B] [--boot B] [--cores K] [--time] [--smoke]
##   Rscript .../02-a4b-bootstrap-interval.R --summarise
Sys.setenv(PMSIM_PARAMS = 'published')
suppressMessages({
  library(dplyr); library(purrr); library(tibble); library(tidyr)
  library(parallel)
})
source('implementations/tidyverse/R/functions.R')
source('analysis/scripts/carryover-sensitivity/simulation-core.R')
for (p in c('nlme', 'clubSandwich')) {
  if (!requireNamespace(p, quietly = TRUE)) stop('package missing: ', p)
}

args <- commandArgs(trailingOnly = TRUE)
argv <- function(k, d) if (k %in% args) args[which(args == k) + 1] else d
SMOKE <- '--smoke' %in% args
TIME  <- '--time' %in% args
R_FROM <- as.integer(argv('--reps-from', '1'))
R_TO   <- as.integer(argv('--reps-to', if (SMOKE) '2' else '500'))
B      <- as.integer(argv('--boot', if (SMOKE) '5' else '199'))
CORES  <- as.integer(argv('--cores', Sys.getenv('SIM_CORES', '4')))
PARAMS <- 'published'
## PMSIM_PARAMS selects the set. Under published, the stored A4 fits
## come from that set's own job 27 (A4 was fitted in the run) and the
## output goes to a4-bootstrap-published/.
stopifnot(PARAMS %in% c('simcore2026', 'published'))
PUB <- PARAMS == 'published'
DATA_DIR <- 'analysis/data/carryover-sensitivity'
OUT_DIR <- file.path('analysis/data/analysis-model-evaluation',
                     if (SMOKE) 'a4b-bootstrap-smoke' else 'a4b-bootstrap')
if (PUB) guard_out_dir(OUT_DIR)
ck_dir <- file.path(OUT_DIR, 'trials')
dir.create(ck_dir, recursive = TRUE, showWarnings = FALSE)
GUARD_TOL <- 1e-6
CELL_ID <- 'panelA-designHybrid-N70-cbm0.45-t1.00'
CELL <- list(design = 'Hybrid', N = 70, c_bm = 0.45, t1half = 1,
             carryover_form = 'exponential', weibull_shape = 1,
             dgp_arch = 'mvn')
FULL <- Sx ~ bm + t + Dbc + bm:Dbc

stored <- (if (PUB)
  readRDS(file.path(DATA_DIR, 'published/tier1-g-vs-f-e0/all.rds'))
  else readRDS(file.path(DATA_DIR, 'g10-backfill/all.rds')) |>
    filter(source == 't1')) |>
  filter(cell_id == CELL_ID, method == 'E7null_cr2')
stopifnot(nrow(stored) == 500)
stored_b <- readRDS(file.path(DATA_DIR, 'published/a4-baseline/all.rds')) |>
  filter(cell_id == CELL_ID, method == 'A4bl')

add_bl_rows <- function(dat, dat_long) {
  pts <- dat_long |> distinct(ptID, path, bm)
  bl <- dat |> transmute(ptID = paste(path, ptID, sep = '_'), Sx = BL)
  bl_rows <- pts |> inner_join(bl, by = 'ptID') |>
    mutate(timepoint_name = 'BL', t = 0, Db = 0, Dbc = 0, L = 0,
           tsd = 0, De = 0)
  stopifnot(nrow(bl_rows) == nrow(pts), min(dat_long$t) > 0)
  bind_rows(bl_rows, dat_long) |> arrange(ptID, t)
}

## ---------------- trial regeneration (as simulate_cell_g10) ----------------
regen <- function(r) {
  set.seed(24102600L + r)
  design_set <- build_design_set(CELL$design)
  mp <- list(N = CELL$N, carryover_t1half = CELL$t1half,
             carryover_form = CELL$carryover_form,
             weibull_shape = CELL$weibull_shape,
             dgp_architecture = CELL$dgp_arch, c.bm = CELL$c_bm,
             c.tv = 0.7, c.pb = 0.7, c.br = 0.7, c.cf1t = 0.2,
             c.cfct = 0.2, c.bm.bl = 0, c.bm.tv = 0, b.bm.tv = 0,
             b.bm.tv.trend = 0, sd_slope = 0, c.bm.pb = 0)
  dat <- generate_data_multi_path(mp, default_resp_param(),
                                  default_baseline_param(), design_set,
                                  stop_on_nonpd = TRUE)
  dl <- prepare_long_data(dat, design_set, carryover_t1half = CELL$t1half,
                          carryover_form = CELL$carryover_form,
                          weibull_shape = CELL$weibull_shape,
                          analysis_t1half = CELL$t1half,
                          analysis_form = CELL$carryover_form,
                          analysis_shape = CELL$weibull_shape)
  list(norow = dl, row = add_bl_rows(dat, dl))
}

## A4 on one dataset: the stored procedure (select_half_life_aic with
## the null selection model, then CR2). Returns the fit for resampling.
a4 <- function(dl) {
  best <- select_half_life_aic(dl, selection_formula = E7_NULL_SELECTION)
  if (is.null(best)) return(NULL)
  r <- cr2_extract(best$fit, best$dl, c('bm:Dbc', 'Dbc:bm'))
  if (is.null(r) || !is.finite(r$std_error)) return(NULL)
  list(est = r$estimate, se = r$std_error, p = r$p_value, h = best$hl,
       fit = best$fit, dl = best$dl)
}

## One parametric resample from the fitted interaction model.
sim_full <- function(fit, dd) {
  mu <- drop(model.matrix(FULL[-2], dd) %*% nlme::fixef(fit))
  tau <- as.numeric(nlme::VarCorr(fit)['(Intercept)', 'StdDev'])
  phi <- as.numeric(coef(fit$modelStruct$corStruct,
                         unconstrained = FALSE))
  sig <- fit$sigma
  y <- mu
  for (idx in split(seq_len(nrow(dd)), dd$ptID)) {
    tt <- dd$t[idx]
    S <- tau^2 + sig^2 * phi^abs(outer(tt, tt, '-'))
    y[idx] <- mu[idx] + drop(crossprod(chol(S), rnorm(length(idx))))
  }
  out <- dd
  out$Sx <- y
  out
}

one_rep <- function(r, n_boot = B) {
  f <- file.path(ck_dir, sprintf('rep-%04d.rds', r))
  if (file.exists(f)) return(invisible(NULL))
  tr <- regen(r)
  chk0 <- a4(tr$norow)
  obs <- a4(tr$row)
  st <- stored[stored$rep == r, ]
  sb <- stored_b[stored_b$rep == r, ]
  guard <- !is.null(chk0) && !is.null(obs) && nrow(st) == 1 &&
    isTRUE(st$converged) && abs(chk0$est - st$estimate) < GUARD_TOL
  guard_b <- !is.null(obs) && nrow(sb) == 1 && isTRUE(sb$converged) &&
    abs(obs$est - sb$estimate) < 1e-4
  res <- list(rep = r, guard = guard, guard_b = guard_b,
              est = if (is.null(obs)) NA_real_ else obs$est,
              se = if (is.null(obs)) NA_real_ else obs$se,
              p = if (is.null(obs)) NA_real_ else obs$p,
              h = if (is.null(obs)) NA_real_ else obs$h,
              boot = NULL)
  if (!is.null(obs)) {
    ## The resampling seed depends only on r, so a split run gives the
    ## same resamples as a single one.
    set.seed(label_seed(sprintf('a4bboot-%s-rep-%d', CELL_ID, r)))
    bt <- map_dfr(seq_len(n_boot), function(b) {
      ds <- sim_full(obs$fit, obs$dl)
      ds$Dbc <- NULL
      x <- a4(ds)
      if (is.null(x)) return(tibble(b = b, est = NA_real_, se = NA_real_,
                                    h = NA_real_))
      tibble(b = b, est = x$est, se = x$se, h = x$h)
    })
    res$boot <- bt
  }
  saveRDS(res, f)
  invisible(NULL)
}

if ('--summarise' %in% args) {
  files <- list.files(ck_dir, pattern = '^rep-.*\\.rds$', full.names = TRUE)
  reps <- lapply(files, readRDS)
  obs <- map_dfr(reps, ~ tibble(rep = .x$rep, guard = .x$guard,
                                guard_b = .x$guard_b, est = .x$est,
                                se = .x$se, p = .x$p, h = .x$h))
  boot <- map_dfr(reps, function(x)
    if (is.null(x$boot)) NULL else mutate(x$boot, rep = x$rep, .before = 1))
  saveRDS(list(obs = obs, boot = boot), file.path(OUT_DIR, 'all.rds'))
  cat(sprintf('%d replicates, guard held in %d, with-row guard in %d of %d stored; %d resamples, %d failed\n',
              nrow(obs), sum(obs$guard), sum(obs$guard_b),
              sum(obs$rep %in% stored_b$rep), nrow(boot), sum(is.na(boot$est))))
  THETA <- -0.45 * 8
  ok <- obs |> filter(guard)
  iv <- boot |>
    filter(!is.na(est), !is.na(se), se > 0) |>
    inner_join(ok |> select(rep, est0 = est, se0 = se), by = 'rep') |>
    group_by(rep) |>
    summarise(n_boot = n(), est0 = first(est0), se0 = first(se0),
              q_lo = quantile(est, 0.025, names = FALSE),
              q_hi = quantile(est, 0.975, names = FALSE), sd_b = sd(est),
              t_lo = quantile((est - est0) / se, 0.025, names = FALSE),
              t_hi = quantile((est - est0) / se, 0.975, names = FALSE),
              .groups = 'drop')
  lims <- bind_rows(
    iv |> transmute(rep, interval = 'cr2_normal', lo = est0 - 1.96 * se0,
                    hi = est0 + 1.96 * se0),
    iv |> transmute(rep, interval = 'percentile', lo = q_lo, hi = q_hi),
    iv |> transmute(rep, interval = 'basic', lo = 2 * est0 - q_hi,
                    hi = 2 * est0 - q_lo),
    iv |> transmute(rep, interval = 'boot_se', lo = est0 - 1.96 * sd_b,
                    hi = est0 + 1.96 * sd_b),
    iv |> transmute(rep, interval = 'boot_t', lo = est0 - t_hi * se0,
                    hi = est0 - t_lo * se0))
  cov <- lims |>
    group_by(interval) |>
    summarise(n = n(), coverage = mean(lo <= THETA & THETA <= hi),
              mcse = sqrt(coverage * (1 - coverage) / n),
              miss_low = mean(hi < THETA), miss_high = mean(lo > THETA),
              mean_width = mean(hi - lo), .groups = 'drop') |>
    mutate(min_boot = min(iv$n_boot), median_boot = median(iv$n_boot),
           sd_est = sd(ok$est), mean_se = mean(ok$se),
           mean_sd_boot = mean(iv$sd_b))
  print(as.data.frame(cov), digits = 3)
  write.csv(cov, file.path(OUT_DIR, 'a4b-bootstrap-coverage.csv'),
            row.names = FALSE)
  quit(save = 'no')
}

if (TIME) {
  t0 <- Sys.time()
  one_rep(R_FROM, n_boot = 10)
  secs <- as.numeric(Sys.time() - t0, units = 'secs')
  cat(sprintf('one replicate with 10 resamples: %.1f s; projected %.1f s per replicate at B = %d\n',
              secs, secs * (B + 1) / 11, B))
  unlink(file.path(ck_dir, sprintf('rep-%04d.rds', R_FROM)))
  quit(save = 'no')
}

t0 <- Sys.time()
invisible(mclapply(R_FROM:R_TO, one_rep, mc.cores = CORES,
                   mc.preschedule = FALSE))
cat(sprintf('replicates %d to %d, B = %d: %.1f min\n', R_FROM, R_TO, B,
            as.numeric(Sys.time() - t0, units = 'mins')))
saveRDS(list(params = PARAMS, cell_id = CELL_ID, boot = B,
             reps = c(R_FROM, R_TO), date = Sys.time()),
        file.path(OUT_DIR, sprintf('meta-%04d-%04d.rds', R_FROM, R_TO)))
