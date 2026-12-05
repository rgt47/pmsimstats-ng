## analysis/scripts/carryover-sensitivity/66-engine-comparison.R
##
## Model engines for the A4-type analysis, fitted to the same simulated
## trials (gxn1 analysis specification, docs/84 Section 7.5):
##
##   nlme_model   nlme::lme, random intercept + corCAR1, model-based test
##   nlme_cr2     the same fit, CR2 SE with Satterthwaite df (A4's inference)
##   tmb_ou       glmmTMB, random intercept + ou() (Ornstein-Uhlenbeck),
##                residual variance fixed at 0, Wald z. Same marginal
##                covariance as nlme: a likelihood cross-check
##   mmrm_spexp   mmrm, sp_exp(t | id): continuous-time AR(1) with no
##                random-intercept component (a different covariance)
##   mmrm_us      mmrm, unstructured covariance over the visits
##
## Set 'fixed': exposure-weighted Dbc at a fixed half-life of 0.5 week, so
## the engines are compared with the exposure coding held constant. Set
## 'aic': the half-life chosen by each engine's own ML AIC on the model
## without the interaction (A4's rule), for the first AIC_REPS replicates of
## each cell. Post-baseline rows only (A4). For the fixed set the REML
## log-likelihoods of nlme and glmmTMB are recorded.
##
## DGP: gxn1 separable-AR(1) construct with graded coupling (spec_construct
## ('sep', 'graded', c_bm)), the Hybrid design of paper 01, t_half = 0.5.
## The DGP is not the paper 02 driver's; this is a comparison of engines.
##
## Run from the repository root; gxn1 must be installed:
##   Rscript analysis/scripts/carryover-sensitivity/66-engine-comparison.R \
##     [--reps R] [--aic-reps A] [--cores K] [--smoke]
suppressMessages({library(gxn1); library(dplyr); library(tidyr); library(purrr);
                  library(parallel)})
args <- commandArgs(trailingOnly = TRUE)
opt <- function(k, d) if (k %in% args) args[which(args == k) + 1] else d
SMOKE <- '--smoke' %in% args
REPS <- as.integer(opt('--reps', if (SMOKE) 3 else 150))
AIC_REPS <- as.integer(opt('--aic-reps', if (SMOKE) 2 else 50))
CORES <- as.integer(opt('--cores', 6))
OUT <- file.path('analysis/data/carryover-sensitivity',
                 if (SMOKE) 'engine-comparison-smoke' else 'engine-comparison')
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
T_HALF <- 0.5
hyb <- design_paper01('Hybrid')
cells <- expand.grid(N = c(35, 70), c_bm = c(0, 0.25))
cells$id <- seq_len(nrow(cells))

f_int <- ~ bm + t + Dbc + bm:Dbc
mk <- function(engine, resid, random = 'intercept', inference = 'model',
               halflife = 'fixed') {
  analysis(analysis_spec(interaction = analysis_model(
    engine, f_int, 'bm:Dbc', random = random, resid = resid,
    inference = inference, halflife = halflife, half_lives =
      if (halflife == 'fixed') 0.5 else c(0.25, 0.5, 1, 2), rows = 'post')))
}
fixed_set <- list(
  nlme_model = mk('lme', 'car1'),
  nlme_cr2 = mk('lme', 'car1', inference = 'cr2'),
  tmb_ou = mk('glmmTMB', 'car1'),
  mmrm_spexp = mk('mmrm', 'car1', 'none'),
  mmrm_us = mk('mmrm', 'unstructured', 'none'))
aic_set <- list(
  nlme_cr2_aic = mk('lme', 'car1', inference = 'cr2', halflife = 'aic_null'),
  tmb_ou_aic = mk('glmmTMB', 'car1', halflife = 'aic_null'),
  mmrm_spexp_aic = mk('mmrm', 'car1', 'none', halflife = 'aic_null'))

timed <- function(fn, long) {
  t0 <- Sys.time()
  out <- tryCatch(fn(long), error = function(e)
    data.frame(beta = NA_real_, se = NA_real_, p = NA_real_, singular = NA,
               half_life = NA_real_))
  out$sec <- as.numeric(Sys.time() - t0, units = 'secs')
  out
}
reml_ll <- function(long) {
  post <- long[long$t > 0, ]
  post <- post[order(post$ptID, post$t), ]
  post$Dbc <- gxn1:::exposure_weight(post$Db, post$tsd, T_HALF)
  m <- function(e) tryCatch(as.numeric(logLik(gxn1:::fit_engine(
    analysis_model(e, f_int, 'bm:Dbc', resid = 'car1'), post, Sx ~ bm + t + Dbc + bm:Dbc, TRUE))),
    error = function(e) NA_real_)
  c(ll_nlme = m('lme'), ll_tmb = m('glmmTMB'))
}

run_cell <- function(k) {
  cell <- cells[k, ]
  sp <- spec_construct('sep', 'graded', cell$c_bm)
  b <- build(sp, hyb, T_HALF)
  ns <- allocate_n(hyb$weights, cell$N)
  set.seed(66000L + cell$id)
  dr <- draw_paths(b, sp, hyb, ns, REPS)
  rows <- mclapply(seq_len(REPS), function(r) {
    long <- long_data(dr, ns, r)
    fx <- imap_dfr(fixed_set, ~ mutate(timed(.x, long), analysis = .y))
    ax <- if (r <= AIC_REPS) imap_dfr(aic_set, ~ mutate(timed(.x, long), analysis = .y))
    ll <- reml_ll(long)
    bind_rows(fx, ax) |> mutate(rep = r, ll_nlme = ll[['ll_nlme']], ll_tmb = ll[['ll_tmb']])
  }, mc.cores = CORES, mc.preschedule = FALSE)
  bind_rows(rows) |> mutate(N = cell$N, c_bm = cell$c_bm, .before = 1)
}
res <- bind_rows(lapply(seq_len(nrow(cells)), function(k) {
  cat(sprintf('cell N = %d, c_bm = %.2f\n', cells$N[k], cells$c_bm[k]))
  run_cell(k)
}))
saveRDS(res, file.path(OUT, 'all.rds'))
saveRDS(list(script = '66-engine-comparison.R', reps = REPS, aic_reps = AIC_REPS,
             smoke = SMOKE, date = Sys.time(), r_version = R.version.string,
             versions = sapply(c('gxn1', 'nlme', 'glmmTMB', 'mmrm', 'clubSandwich'),
                               function(p) as.character(packageVersion(p)))),
        file.path(OUT, 'meta.rds'))
cat('Written:', OUT, '\n')
