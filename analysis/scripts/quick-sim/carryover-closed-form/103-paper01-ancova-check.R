## 103-paper01-ancova-check.R
##
## Section 2.2.6 of paper 01: on the design of Table 8 (parallel, eight
## visits 2.5 weeks apart, N = 70, settings of section 2.3), compare the
## change-score contrast with an analysis of covariance on the baseline,
## for the treatment effect and the interaction at the last visit and for
## the mean over visits (20,000 trials), and with an MMRM (unstructured
## covariance, baseline-by-visit, Kenward-Roger) for the treatment effect at
## the last visit (2,000 trials). The closed form is given for reference.
##
## Run from the repository root:
##   Rscript analysis/scripts/quick-sim/carryover-closed-form/103-paper01-ancova-check.R
## gxn1 is loaded from GXN1_PATH (default ~/prj/sfw/20-gxn1/gxn1).
if (!dir.exists('analysis/scripts')) stop('run this script from the repository root')
suppressMessages(pkgload::load_all(Sys.getenv('GXN1_PATH', '~/prj/sfw/20-gxn1/gxn1'), quiet = TRUE))
## Paper 01 sets the drug-response variance to zero before the first
## exposure (decision of 2026-12-16).
spec_construct <- function(...) gxn1::spec_construct(..., pre_exposure = 'zero')
suppressPackageStartupMessages(library(mmrm))
out_dir <- 'analysis/data/quick-sim/carryover-closed-form/paper01-designs/'
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

N <- 70L
NS <- c(35L, 35L)
TH <- 0.5
REPS <- 20000L
REPS_MMRM <- 2000L
workers <- max(1L, parallelly::availableCores() - 1L)
des <- design_parallel(n_visits = 8, spacing = 2.5, expectancy = 0.5, name = 'Parallel')
spec <- spec_construct('sep', 'proportional', cbm = 0.25, rho = 0.7)
b <- build(spec, des, TH)
stopifnot(b$paths[[1]]$mu[b$paths[[1]]$index$br][1] > 0, all(b$paths[[2]]$mu[b$paths[[2]]$index$br] == 0))

set.seed(103001)
dr <- draw_paths(b, spec, des, NS, REPS)
nv <- ncol(dr[[1]]$Y)
arm <- rep(c(1, 0), NS)

# t test of one coefficient from an ordinary least-squares fit
ols_p <- function(X, y, j) {
  fit <- .lm.fit(X, y)
  df <- nrow(X) - ncol(X)
  s2 <- sum(fit$residuals^2) / df
  XtXi <- chol2inv(qr.R(qr(X)))
  tval <- fit$coefficients[j] / sqrt(s2 * XtXi[j, j])
  c(est = fit$coefficients[j], p = 2 * stats::pt(-abs(tval), df))
}
one_rep <- function(r) {
  pick <- function(k) ((r - 1) * NS[k] + 1):(r * NS[k])
  Y <- rbind(dr[[1]]$Y[pick(1), ], dr[[2]]$Y[pick(2), ])
  BL <- c(dr[[1]]$BL[pick(1)], dr[[2]]$BL[pick(2)])
  bm <- c(dr[[1]]$bm[pick(1)], dr[[2]]$bm[pick(2)])
  bmc <- bm - mean(bm)
  out <- list()
  for (sm in c('last', 'average')) {
    y <- if (sm == 'last') Y[, nv] else rowMeans(Y)
    chg <- y - BL
    one <- rep(1, length(y))
    out[[paste0('treatment_', sm, '_change')]] <- ols_p(cbind(one, arm), chg, 2)
    out[[paste0('treatment_', sm, '_ancova')]] <- ols_p(cbind(one, arm, BL), chg, 2)
    out[[paste0('interaction_', sm, '_change')]] <- ols_p(cbind(one, arm, bmc, arm * bmc), chg, 4)
    out[[paste0('interaction_', sm, '_ancova')]] <- ols_p(cbind(one, arm, bmc, arm * bmc, BL), chg, 4)
  }
  out
}
res <- parallel::mclapply(seq_len(REPS), one_rep, mc.cores = workers)
cells <- names(res[[1]])
summ <- do.call(rbind, lapply(cells, function(cn) {
  m <- do.call(rbind, lapply(res, `[[`, cn))
  pw <- mean(m[, 2] < 0.05)
  parts <- strsplit(cn, '_')[[1]]
  data.frame(type = parts[1], summary = parts[2], analysis = parts[3], reps = REPS,
             mean_est = mean(m[, 1]), mean_mcse = stats::sd(m[, 1]) / sqrt(REPS),
             emp_sd = stats::sd(m[, 1]), power = pw, power_mcse = sqrt(pw * (1 - pw) / REPS))
}))

mmrm_rep <- function(r) {
  pick <- function(k) ((r - 1) * NS[k] + 1):(r * NS[k])
  Y <- rbind(dr[[1]]$Y[pick(1), ], dr[[2]]$Y[pick(2), ])
  BL <- c(dr[[1]]$BL[pick(1)], dr[[2]]$BL[pick(2)])
  n <- nrow(Y)
  d <- data.frame(id = factor(rep(seq_len(n), times = nv)),
                  visit = factor(rep(seq_len(nv), each = n), levels = c(nv, seq_len(nv - 1))),
                  arm = rep(arm, times = nv), BL = rep(BL, times = nv),
                  chg = as.vector(Y) - rep(BL, times = nv))
  fit <- tryCatch(mmrm(chg ~ arm * visit + BL * visit + us(visit | id), data = d,
                       method = 'Kenward-Roger'), error = function(e) NULL)
  if (is.null(fit)) return(c(est = NA, p = NA))
  co <- summary(fit)$coefficients
  c(est = co['arm', 'Estimate'], p = co['arm', 'Pr(>|t|)'])
}
mm <- do.call(rbind, parallel::mclapply(seq_len(REPS_MMRM), mmrm_rep, mc.cores = workers))
ok <- stats::complete.cases(mm)
pw <- mean(mm[ok, 2] < 0.05)
summ <- rbind(summ, data.frame(type = 'treatment', summary = 'last', analysis = 'mmrm', reps = sum(ok),
                               mean_est = mean(mm[ok, 1]), mean_mcse = stats::sd(mm[ok, 1]) / sqrt(sum(ok)),
                               emp_sd = stats::sd(mm[ok, 1]), power = pw,
                               power_mcse = sqrt(pw * (1 - pw) / sum(ok))))

summ$cf_power <- vapply(seq_len(nrow(summ)), function(i)
  closed_form(spec, des, estimand_between(summ$type[i], summ$summary[i], 'change'), N, TH)$power, 0)
summ$cf_estimate <- vapply(seq_len(nrow(summ)), function(i)
  closed_form(spec, des, estimand_between(summ$type[i], summ$summary[i], 'change'), N, TH)$estimate, 0)
summ$power_z <- (summ$power - summ$cf_power) / summ$power_mcse
write.csv(summ, file.path(out_dir, 'ancova-check.csv'), row.names = FALSE)
print(summ, digits = 4)
cat(sprintf('\nMMRM fits failed: %d of %d\n', sum(!ok), REPS_MMRM))
