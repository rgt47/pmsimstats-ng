## analysis/scripts/analysis-model-evaluation/03-full-bootstrap-f1a0b.R
##
## F1A0B with a full parametric bootstrap per trial. The stored run
## (05-f1a0b-evaluation.R) drew one resample per replicate and pooled the
## resampled statistics across the cell. Here each trial gets its own B
## resamples. The null model (REML, at the half-life that AIC chose) is
## refitted, B data sets are drawn from it, and the whole selection is
## repeated on each. The p-value is (1 + #{b : |t*_b| >= |t|}) / (B + 1).
## The trials are those of the stored run (set.seed(22102600 + r) before
## the draw), so F1, F1A and F1A0 reproduce the stored fits; the guard
## compares F1A0's t with the stored value (tolerance 1e-6).
##
## Usage (repository root):
##   Rscript analysis/scripts/analysis-model-evaluation/03-full-bootstrap-f1a0b.R
##     [--reps R] [--boot B] [--cores K] [--smoke] [--time] [--summarise]
Sys.setenv(PMSIM_PARAMS = 'simcore2026')
suppressMessages({
  library(dplyr); library(purrr); library(tibble); library(tidyr)
  library(parallel)
})
args <- commandArgs(trailingOnly = TRUE)
argv <- function(k, d) if (k %in% args) args[which(args == k) + 1] else d
source('implementations/tidyverse/R/functions.R')
source('analysis/scripts/carryover-sensitivity/simulation-core.R')

SMOKE <- '--smoke' %in% args; TIME <- '--time' %in% args
SUMM <- '--summarise' %in% args
REPS <- as.integer(argv('--reps', if (SMOKE) '2' else '200'))
B <- as.integer(argv('--boot', if (SMOKE) '5' else '49'))
CORES <- as.integer(argv('--cores', Sys.getenv('SIM_CORES', '8')))
DATA <- 'analysis/data/carryover-sensitivity'
OUT_DIR <- file.path('analysis/data/analysis-model-evaluation',
                     paste0('f1a0b-full-bootstrap', if (SMOKE) '-smoke' else ''))
dir.create(file.path(OUT_DIR, 'trials'), recursive = TRUE, showWarnings = FALSE)

base_cell <- list(N = 70, t1half = 0.5, carryover_form = 'exponential',
                  weibull_shape = 1, dgp_arch = 'mvn')
CELLS <- list(
  hybrid_null = modifyList(base_cell, list(design = 'Hybrid', c_bm = 0)),
  hybrid_alt_lo = modifyList(base_cell, list(design = 'Hybrid', c_bm = 0.25)),
  t1hifhi_null = modifyList(base_cell, list(design = 'Hybrid', c_bm = 0,
                                             t1half = 2)),
  t1hifhi_alt = modifyList(base_cell, list(design = 'Hybrid', c_bm = 0.25,
                                            t1half = 2)),
  smalln_null = modifyList(base_cell, list(design = 'Hybrid', c_bm = 0,
                                            N = 30)))

gen_dat_long <- function(cell) {
  design_set <- build_design_set(cell$design)
  model_param <- list(
    N = cell$N, carryover_t1half = cell$t1half,
    carryover_form = cell$carryover_form, weibull_shape = cell$weibull_shape,
    dgp_architecture = cell$dgp_arch, c.tv = 0.7, c.pb = 0.7, c.br = 0.7,
    c.cf1t = 0.2, c.cfct = 0.2, c.bm = cell$c_bm, c.bm.bl = 0, c.bm.tv = 0,
    b.bm.tv = 0, b.bm.tv.trend = 0, sd_slope = 0, c.bm.pb = 0)
  dat <- generate_data_multi_path(model_param, default_resp_param(),
                                  default_baseline_param(), design_set,
                                  stop_on_nonpd = TRUE)
  prepare_long_data(dat, design_set, carryover_t1half = cell$t1half,
                    carryover_form = cell$carryover_form,
                    weibull_shape = cell$weibull_shape,
                    analysis_t1half = cell$t1half,
                    analysis_form = cell$carryover_form,
                    analysis_shape = cell$weibull_shape)
}

one_trial <- function(cell_name, r) {
  f <- file.path(OUT_DIR, 'trials', sprintf('%s-rep-%04d.rds', cell_name, r))
  if (file.exists(f)) return(invisible(NULL))
  set.seed(22102600L + r)
  dl <- tryCatch(gen_dat_long(CELLS[[cell_name]]), error = function(e) NULL)
  if (is.null(dl)) return(invisible(NULL))
  fm <- fit_f_family(dl, n_boot = 0L)
  h0 <- fm$h[fm$method == 'F1A0']
  obs <- abs(fm$t[fm$method == 'F1A0'])
  stat <- rep(NA_real_, B)
  nf <- fit_lme_f(FM0_F, with_dbc_f(dl, h0, 'exponential', 1), 'REML')
  if (!is.null(nf))
    stat <- vapply(seq_len(B), function(b)
      boot_stat_f1a0(sim_null_f(nf, dl, h0, 'exponential', 1)), numeric(1))
  ok <- is.finite(stat)
  saveRDS(tibble(cell = cell_name, rep = r,
                 t_f1a0 = fm$t[fm$method == 'F1A0'], h0 = h0,
                 t_f1 = fm$t[fm$method == 'F1'],
                 t_f1a = fm$t[fm$method == 'F1A'],
                 n_boot_ok = sum(ok),
                 p_f1a0b = (1 + sum(stat[ok] >= obs)) / (sum(ok) + 1)), f)
  invisible(NULL)
}

if (TIME) {
  t0 <- Sys.time(); set.seed(1); one_trial_dir <- OUT_DIR
  invisible(one_trial('hybrid_null', 9999L))
  cat(sprintf('%.1f s per trial at B = %d\n',
              as.numeric(Sys.time() - t0, units = 'secs'), B))
  file.remove(list.files(file.path(OUT_DIR, 'trials'), '9999', full.names = TRUE))
  quit(save = 'no')
}

if (!SUMM) {
  jobs <- expand.grid(cell = names(CELLS), rep = seq_len(REPS),
                      stringsAsFactors = FALSE)
  t0 <- Sys.time()
  invisible(mclapply(seq_len(nrow(jobs)),
                     function(i) one_trial(jobs$cell[i], jobs$rep[i]),
                     mc.cores = CORES, mc.preschedule = FALSE))
  cat(sprintf('%.1f min for %d trials at B = %d\n',
              as.numeric(Sys.time() - t0, units = 'mins'), nrow(jobs), B))
}

res <- bind_rows(lapply(list.files(file.path(OUT_DIR, 'trials'),
                                   full.names = TRUE), readRDS))
saveRDS(res, file.path(OUT_DIR, 'all.rds'))
stored <- readRDS(file.path(DATA, 'f1a0b-evaluation', 'all.rds')) |>
  filter(cell %in% names(CELLS)) |>
  filter(method == 'F1A0') |> select(cell, rep, t_stored = t, p_stored = p_value)
chk <- res |> inner_join(stored, by = c('cell', 'rep')) |>
  mutate(gap = abs(t_f1a0 - t_stored))
cat(sprintf('guard: %d paired trials, %d beyond 1e-6, max |diff| %.2g\n',
            nrow(chk), sum(!(chk$gap < 1e-6)), max(chk$gap, na.rm = TRUE)))
summ <- chk |> group_by(cell) |>
  summarise(n = n(), n_valid = sum(is.finite(p_f1a0b)),
            reject_f1a0b = mean(p_f1a0b < 0.05, na.rm = TRUE),
            mcse = sqrt(reject_f1a0b * (1 - reject_f1a0b) / n_valid),
            reject_f1a0 = mean(p_stored < 0.05, na.rm = TRUE),
            boot_ok = mean(n_boot_ok) / B, .groups = 'drop')
saveRDS(summ, file.path(OUT_DIR, 'summary.rds')); print(summ)
