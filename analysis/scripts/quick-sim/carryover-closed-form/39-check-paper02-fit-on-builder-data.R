## Checks that paper 02's fitting code accepts data drawn from the general
## builder. For each cell the same seed drives (a) the core's own
## generate_data_multi_path() and (b) a draw from build_general() (same
## Cholesky recipe), and both go through the core's prepare_long_data() and
## the A4 fit (E7null_cr2, called G10 in the companion papers: half-life
## chosen by AIC on the model without the interaction, CR2 inference).
## The wide data, the long data and the A4 estimate and p-value are compared.
##
## Run from the repository root:
##   Rscript analysis/scripts/quick-sim/carryover-closed-form/39-check-paper02-fit-on-builder-data.R
suppressMessages({
  library(data.table); library(tibble); library(dplyr); library(tidyr)
  library(purrr); library(nlme); library(corpcor); library(clubSandwich)
})
Sys.setenv(PMSIM_PARAMS = 'published')
source('implementations/tidyverse/R/functions.R')
source('analysis/scripts/carryover-sensitivity/simulation-core.R')
source('analysis/scripts/quick-sim/carryover-closed-form/31-general-sigma-builder.R')
bp <- default_baseline_param(); rp <- default_resp_param()

draw_builder <- function(mp, design, arch, seed) {
  pre <- design_preset(design); ds <- build_design_set(design)
  np <- length(ds)
  Np <- rep(floor(mp$N / np), np)
  if (mp$N %% np > 0) Np[seq_len(mp$N %% np)] <- Np[seq_len(mp$N %% np)] + 1
  set.seed(seed)
  out <- map2_dfr(seq_len(np), Np, function(i, ni) {
    ck <- path_clocks(diff(c(0, pre$timepoints)), pre$expectancies, pre$ondrug[[i]])
    sp <- spec_package(mp, rp, bp, arch)
    b <- build_general(ck, sp, mp$carryover_t1half)
    sp$decay <- switch(mp$carryover_form, exponential = decay_exponential,
                       linear = decay_linear, weibull = decay_weibull(mp$weibull_shape))
    b <- build_general(ck, sp, mp$carryover_t1half)
    sd_v <- sqrt(diag(b$Sigma)); pos <- sd_v > 0
    chol_sub <- chol(b$Sigma[pos, pos, drop = FALSE])
    ch <- matrix(0, nrow(b$Sigma), ncol(b$Sigma)); ch[pos, pos] <- chol_sub
    p <- length(b$mu)
    Z <- matrix(rnorm(ni * p), nrow = ni, ncol = p)
    pd <- Z %*% ch + matrix(b$mu, nrow = ni, ncol = p, byrow = TRUE)
    colnames(pd) <- c('bm', 'BL', paste(pre$timeptnames, 'tv', sep = '.'),
                      paste(pre$timeptnames, 'pb', sep = '.'),
                      paste(pre$timeptnames, 'br', sep = '.'))
    pd <- as_tibble(pd)
    if (arch == 'mean_moderation') {
      z <- (pd$bm - bp$m[bp$cat == 'bm']) / bp$sd[bp$cat == 'bm']
      sh <- moderation_shift(b, ck, sp)
      for (j in which(sh != 0)) pd[[j]] <- pd[[j]] + sh[j] * z
    }
    pd <- process_participant_data(pd, pre$timeptnames, c('tv', 'pb', 'br'), ni)
    pd$path <- i
    pd
  })
  out
}

cells <- CJ(design = c('Hybrid', 'CO', 'MCO'), arch = c('mvn', 'mean_moderation'),
            form = c('exponential', 'weibull'), sorted = FALSE)
rows <- list()
for (k in seq_len(nrow(cells))) {
  g <- cells[k]
  mp <- list(N = 70, c.bm = 0.2, carryover_t1half = 1, carryover_form = g$form,
             weibull_shape = if (g$form == 'weibull') 0.7 else 1,
             dgp_architecture = g$arch, c.tv = 0.7, c.pb = 0.7, c.br = 0.7,
             c.cf1t = 0.2, c.cfct = 0.2)
  ds <- build_design_set(g$design)
  for (seed in 1:2) {
    set.seed(seed)
    core <- generate_data_multi_path(mp, rp, bp, ds)
    mine <- draw_builder(mp, g$design, g$arch, seed)
    cn <- intersect(names(core), names(mine))
    d_wide <- max(abs(as.matrix(core[, cn]) - as.matrix(mine[, cn])))
    lc <- prepare_long_data(core, ds, mp$carryover_t1half, g$form, mp$weibull_shape)
    lm <- prepare_long_data(mine, ds, mp$carryover_t1half, g$form, mp$weibull_shape)
    num <- names(lc)[vapply(lc, is.numeric, TRUE)]
    d_long <- max(abs(as.matrix(lc[, num]) - as.matrix(lm[, num])), na.rm = TRUE)
    stopifnot(identical(names(lc), names(lm)), nrow(lc) == nrow(lm))
    fc <- fit_spec_s7(lc, 'E7null_cr2'); fm <- fit_spec_s7(lm, 'E7null_cr2')
    rows[[length(rows) + 1]] <- data.table(
      g, seed, cols_wide = length(cn), d_wide, d_long,
      a4_est_core = fc$estimate, a4_est_builder = fm$estimate,
      a4_p_core = fc$p_value, a4_p_builder = fm$p_value,
      a4_half_core = fc$best_t_half, a4_half_builder = fm$best_t_half,
      conv = fc$converged & fm$converged)
  }
}
res <- rbindlist(rows)
print(res[, .(design, arch, form, seed, d_wide = signif(d_wide, 2), d_long = signif(d_long, 2),
              est_core = round(a4_est_core, 4), est_bld = round(a4_est_builder, 4),
              p_core = round(a4_p_core, 4), p_bld = round(a4_p_builder, 4),
              half_core = a4_half_core, half_bld = a4_half_builder, conv)])
stopifnot(all(res$conv), all(res$d_wide < 1e-9), all(res$d_long < 1e-9),
          all(abs(res$a4_est_core - res$a4_est_builder) < 1e-6),
          all(abs(res$a4_p_core - res$a4_p_builder) < 1e-6),
          all(res$a4_half_core == res$a4_half_builder))
cat('\nAll cells: builder data pass through paper 02\'s fitting code and give',
    'identical A4 results under a common seed.\n')
