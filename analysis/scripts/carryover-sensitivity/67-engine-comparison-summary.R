## analysis/scripts/carryover-sensitivity/67-engine-comparison-summary.R
##
## Summary of 66-engine-comparison.R: for each cell and engine, the fit and
## non-convergence rates, estimate, standard error, SE/SD ratio, rejection
## rate (size at c_bm = 0, power at c_bm = 0.25) and time; agreement with
## nlme on the same trials; and the REML log-likelihoods of nlme and
## glmmTMB (the same marginal covariance).
##
## Usage (repository root):
##   Rscript analysis/scripts/carryover-sensitivity/67-engine-comparison-summary.R [--dir D]
suppressMessages({library(dplyr); library(tidyr)})
args <- commandArgs(trailingOnly = TRUE)
dir <- if ('--dir' %in% args) args[which(args == '--dir') + 1] else
  'analysis/data/carryover-sensitivity/engine-comparison'
res <- readRDS(file.path(dir, 'all.rds'))
meta <- readRDS(file.path(dir, 'meta.rds'))
cat(sprintf('Run %s; %d replicates per cell; AIC set for the first %d\n',
            format(meta$date), meta$reps, meta$aic_reps))
show <- function(x) print(as.data.frame(x |> mutate(across(where(is.double),
                                                             ~ round(.x, 4)))), row.names = FALSE)
res <- res |> mutate(fit = !is.na(p), nonconv = singular %in% TRUE,
                     rej = as.numeric(p < 0.05))

cat('\nPer engine, cell and analysis:\n')
tab <- res |> group_by(N, c_bm, analysis) |>
  summarise(trials = n(), fit_rate = mean(fit), nonconv = mean(nonconv),
            mean_beta = mean(beta, na.rm = TRUE), sd_beta = sd(beta, na.rm = TRUE),
            mean_se = mean(se, na.rm = TRUE),
            se_over_sd = mean_se / sd_beta,
            reject = mean(rej, na.rm = TRUE), sec = mean(sec),
            .groups = 'drop')
show(tab)

cat('\nAgreement with nlme on the same trials (fixed set: nlme_model; AIC set: nlme_cr2_aic):\n')
ref_of <- c(nlme_cr2 = 'nlme_model', tmb_ou = 'nlme_model', mmrm_spexp = 'nlme_model',
            mmrm_us = 'nlme_model', tmb_ou_aic = 'nlme_cr2_aic',
            mmrm_spexp_aic = 'nlme_cr2_aic')
rows <- lapply(names(ref_of), function(a) {
  x <- res |> filter(analysis == a) |> select(N, c_bm, rep, beta, p, half_life, nonconv)
  y <- res |> filter(analysis == ref_of[[a]]) |>
    select(N, c_bm, rep, beta_ref = beta, p_ref = p, hl_ref = half_life)
  inner_join(x, y, by = c('N', 'c_bm', 'rep')) |>
    filter(!is.na(beta), !is.na(beta_ref)) |>
    group_by(N, c_bm) |>
    summarise(analysis = a, versus = ref_of[[a]], pairs = n(),
              median_abs_dbeta = median(abs(beta - beta_ref)),
              p95_abs_dbeta = quantile(abs(beta - beta_ref), 0.95),
              max_abs_dbeta = max(abs(beta - beta_ref)),
              same_decision = mean((p < 0.05) == (p_ref < 0.05), na.rm = TRUE),
              same_half_life = mean(half_life == hl_ref, na.rm = TRUE),
              .groups = 'drop')
})
show(bind_rows(rows))

cat('\nglmmTMB against nlme, REML log-likelihood at a half-life of 0.5 week\n')
cat('(positive difference: glmmTMB reached the higher likelihood):\n')
ll <- res |> filter(analysis == 'tmb_ou') |>
  mutate(d = ll_tmb - ll_nlme)
show(ll |> group_by(N, c_bm) |>
  summarise(trials = n(), tmb_ll_missing = mean(is.na(ll_tmb)),
            median_diff = median(d, na.rm = TRUE),
            p05 = quantile(d, 0.05, na.rm = TRUE), p95 = quantile(d, 0.95, na.rm = TRUE),
            tmb_higher_by_0.01 = mean(d > 0.01, na.rm = TRUE),
            nlme_higher_by_0.01 = mean(d < -0.01, na.rm = TRUE),
            .groups = 'drop'))
cat('\nglmmTMB beta against nlme beta, split by the glmmTMB convergence flag:\n')
bb <- res |> filter(analysis == 'tmb_ou') |>
  select(N, c_bm, rep, beta_tmb = beta, nonconv) |>
  inner_join(res |> filter(analysis == 'nlme_model') |> select(N, c_bm, rep, beta_nlme = beta),
             by = c('N', 'c_bm', 'rep'))
show(bb |> group_by(nonconv) |>
  summarise(trials = n(), median_abs_dbeta = median(abs(beta_tmb - beta_nlme), na.rm = TRUE),
            p95_abs_dbeta = quantile(abs(beta_tmb - beta_nlme), 0.95, na.rm = TRUE),
            max_abs_dbeta = max(abs(beta_tmb - beta_nlme), na.rm = TRUE)))

write.csv(tab, file.path(dir, 'engine-summary.csv'), row.names = FALSE)
cat(sprintf('\nWritten: %s/engine-summary.csv\n', dir))
