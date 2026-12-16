## 102-paper01-longpower-check.R
##
## Section 3.2 of paper 01: the treatment effect at the last visit, change
## from baseline, for the design of Table 8 (parallel, eight visits 2.5
## weeks apart, N = 70, settings of section 2.3), from gxn1's closed form
## and from longpower::power.mmrm() given gxn1's last-visit mean, the SD of
## the change score and its correlation matrix. With complete data
## power.mmrm() uses only delta and sigmaa; a run with dropout shows where
## Ra and ra enter.
##
## Run from the repository root:
##   Rscript analysis/scripts/quick-sim/carryover-closed-form/102-paper01-longpower-check.R
## gxn1 is loaded from GXN1_PATH (default ~/prj/sfw/20-gxn1/gxn1).
if (!dir.exists('analysis/scripts')) stop('run this script from the repository root')
suppressMessages(pkgload::load_all(Sys.getenv('GXN1_PATH', '~/prj/sfw/20-gxn1/gxn1'), quiet = TRUE))
## Paper 01 sets the drug-response variance to zero before the first
## exposure (decision of 2026-12-16).
spec_construct <- function(...) gxn1::spec_construct(..., pre_exposure = 'zero')
suppressPackageStartupMessages(library(longpower))
out_dir <- 'analysis/data/quick-sim/carryover-closed-form/paper01-designs/'
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

N <- 70L
TH <- 0.5
des <- design_parallel(n_visits = 8, spacing = 2.5, expectancy = 0.5, name = 'Parallel')
spec <- spec_construct('sep', 'proportional', cbm = 0.25, rho = 0.7)
b <- build(spec, des, TH)
# Change from baseline is minus the sum of the processes at each visit.
change_cov <- function(p) {
  nv <- length(p$index[[1]])
  A <- matrix(0, nv, ncol(p$Sigma))
  for (k in names(p$index)) A[cbind(seq_len(nv), p$index[[k]])] <- 1
  A %*% p$Sigma %*% t(A)
}
# Path 1 is the drug arm, path 2 the placebo arm. With no drug-response
# variance before exposure the two arms have different covariances.
covs <- lapply(b$paths, change_cov)
V <- covs[[1]]
Vb <- covs[[2]]
nv <- nrow(V)
sigma <- sqrt(V[nv, nv])
sigma_b <- sqrt(Vb[nv, nv])
delta <- unname(b$paths[[1]]$mu[b$paths[[1]]$index$br][nv])

cf <- closed_form(spec, des, estimand_between('treatment', 'last', 'change'), N, TH)
lp <- power.mmrm(N = N, Ra = stats::cov2cor(V), ra = rep(1, nv), sigmaa = sigma,
                 Rb = stats::cov2cor(Vb), rb = rep(1, nv), sigmab = sigma_b,
                 lambda = 1, delta = delta, sig.level = 0.05)
lp_pooled <- power.mmrm(N = N, Ra = stats::cov2cor(V), ra = rep(1, nv),
                        sigmaa = sqrt((sigma^2 + sigma_b^2) / 2),
                        lambda = 1, delta = delta, sig.level = 0.05)
lp_drop <- power.mmrm(N = N, Ra = stats::cov2cor(V), ra = seq(1, 0.7, length.out = nv),
                      sigmaa = sigma, Rb = stats::cov2cor(Vb),
                      rb = seq(1, 0.7, length.out = nv), sigmab = sigma_b,
                      lambda = 1, delta = delta, sig.level = 0.05)
z_power <- stats::pnorm(cf$estimate / cf$sd_est - stats::qnorm(0.975))
# With equal allocation the pooled variance gives the exact variance of the
# difference, so the normal approximation must match longpower on it.
stopifnot(abs(z_power - lp_pooled$power) < 1e-6, abs(cf$estimate - delta) < 1e-9)

res <- data.frame(delta = delta, sigma = sigma, sigma_placebo = sigma_b, adjacent_cor = stats::cov2cor(V)[1, 2],
                  gxn1_t = cf$power, gxn1_normal = z_power, longpower = lp$power, longpower_pooled_sd = lp_pooled$power,
                  longpower_dropout30 = lp_drop$power,
                  longpower_version = as.character(utils::packageVersion('longpower')))
write.csv(res, file.path(out_dir, 'longpower-check.csv'), row.names = FALSE)
print(res, digits = 4)
