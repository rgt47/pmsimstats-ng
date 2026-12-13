## Check of the marginal-correlation formula of M7 (R12): for the
## class-scaling DGP, compare Cor(B, BR) from a 20,000-participant draw
## with the formula built from omega, the class separations and Var(B), Var(BR).
## Usage: PMSIM_PARAMS=published Rscript .../14-check-mixture-formula.R
Sys.setenv(PMSIM_PARAMS = Sys.getenv('PMSIM_PARAMS', 'published'))
suppressPackageStartupMessages({ library(devtools); load_all('.', quiet = TRUE); library(data.table) })
source('analysis/scripts/carryover-sensitivity/simulation-core.R')
source('analysis/scripts/latent-class-mixture-application/02-heterogeneous-slopes-dgp.R')
RP <- as.data.table(default_resp_param()); BP <- as.data.table(default_baseline_param())
spec <- design_preset('Hybrid')
TD <- buildtrialdesign(name_longform = 'Hybrid', name_shortform = 'Hybrid',
  timepoints = spec$timepoints, timeptnames = spec$timeptnames,
  expectancies = spec$expectancies, ondrug = spec$ondrug)
N <- 20000L; np <- length(TD$trialpaths)
res <- rbindlist(lapply(c(1, 1.5), function(gs) {
  set.seed(20261212)
  d <- rbindlist(lapply(seq_len(np), function(g) {
    mp <- data.table(N = N %/% np, c.bm = 0, carryover_t1half = 0.5, c.tv = 0.7,
      c.pb = 0.7, c.br = 0.7, c.cf1t = 0.2, c.cfct = 0.2, beta_R_factor = 1,
      beta_NR_factor = 0, gating_intercept = 0, gating_slope = gs)
    generate_random_slopes_data(mp, RP, BP, TD$trialpaths[[g]])
  }), fill = TRUE)
  b <- (d$bm - BP[cat == 'bm', m]) / BP[cat == 'bm', sd]
  br <- d[['OL2.br']]; z <- d$latent_class
  w <- mean(z); db <- mean(b[z == 1]) - mean(b[z == 0])
  dbr <- mean(br[z == 1]) - mean(br[z == 0])
  f <- w * (1 - w) * db^2 / var(b) * w * (1 - w) * dbr^2 / var(br)
  data.table(gating_slope = gs, n = nrow(d), omega = w, delta_b = db, delta_br = dbr,
    cor_draw = cor(b, br), cor_formula_abs = sqrt(f),
    cor_within_class0 = cor(b[z == 0], br[z == 0]), cor_within_class1 = cor(b[z == 1], br[z == 1]))
}))
print(as.data.frame(res), digits = 4)
saveRDS(res, 'analysis/data/latent-class-mixture-application/published/mixture-formula-check.rds')
