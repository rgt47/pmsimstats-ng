## SUPERSEDED (2026-12-04): the computation now runs on gxn1; see 50-matrix-cells-gxn1.R (the lmer Monte Carlo is not migrated).
## Kept so that the stored outputs can be traced to the code that produced them.
## Design-by-estimand matrix of docs/81 Section 6F: three designs (single-
## cycle crossover CO, two-cycle crossover '2-cycle', Hybrid) by two
## estimands (INT: biomarker-by-treatment interaction; TE: treatment
## effect). It reuses the exact-moment machinery of 01-e9-closed-form.R
## (the definitions are evaluated from that file, not copied) and adds:
##   - the 2-cycle design (paths 11001100, 00110011; 8 visits at 2.5-week
##     spacing, expectancy 0.5, as CO);
##   - a closed form and Monte Carlo for TE: the paired contrast
##     delta_i = (on-drug mean) - (off-drug mean) of the symptom reduction
##     S = TV + PB + BR, tested with a one-sample t test, with the bias
##     split into carryover, expectancy and time parts;
##   - Monte Carlo with the published mixed model (lmer) on a smaller grid.
## TE target theta: the mean BR response over on-drug post-baseline visits.
## TE uses the BR-free null (BR mean set to zero, BR variance kept) to
## measure size.
##
## Run from the repository root:
##   Rscript analysis/scripts/quick-sim/carryover-closed-form/30-matrix-cells.R \
##     [--mc-reps R] [--lmer-reps R] [--cores K]
suppressMessages({
  library(data.table); library(MASS); library(parallel); library(nlme)
})
args <- commandArgs(trailingOnly = TRUE)
opt <- function(k, d) if (k %in% args) as.integer(args[which(args == k) + 1]) else d
MC_REPS <- opt('--mc-reps', 5000L)
LMER_REPS <- opt('--lmer-reps', 300L)
CORES <- opt('--cores', 4L)
out_dir <- 'analysis/data/quick-sim/carryover-closed-form/matrix-cells'
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

src01 <- 'analysis/scripts/quick-sim/carryover-closed-form/01-e9-closed-form.R'
want <- c('here04', 'keep', 'dgp', 'CBM', 'ALPHA', 'N', 'n', 'i_tv', 'i_pb',
          'i_br', 'sd_B', 'sd_BR', 'ARM', 'RULES', 'is_cov', 'decay_profile',
          'coupling', 'mod_profile', 'weights', 'path_moments', 'chi_q',
          'pooled', 'closed', 'ceiling_of', 'mc_cell', 'use_design')
for (ex in parse(src01)) {
  is_assign <- is.call(ex) && identical(ex[[1]], as.name('<-')) && is.name(ex[[2]])
  if (is_assign && as.character(ex[[2]]) %in% want) {
    eval(ex, globalenv())
  } else if (is.call(ex) && identical(ex[[1]], as.name('for')) &&
             grepl('parse(here04)', paste(deparse(ex), collapse = ' '), fixed = TRUE)) {
    eval(ex, globalenv())
  }
}
stopifnot(exists('mc_cell'), exists('closed'), exists('weights'))
source('analysis/scripts/quick-sim/carryover-closed-form/31-general-sigma-builder.R')
use_general_builder(dgp)
dgp$designs[['2-cycle']] <- list(
  t_wk = rep(2.5, 8), e = rep(0.5, 8),
  paths = list(c(1, 1, 0, 0, 1, 1, 0, 0), c(0, 0, 1, 1, 0, 0, 1, 1)))
DES <- c('CO', '2-cycle', 'Hybrid')
TH <- c(0, 0.1, 0.2, 0.5, 1, 2)
CONS <- c('CS', 'sep')

## ---------------- INT: closed form and Monte Carlo ----------------
int_grid <- CJ(design = DES, construct = CONS, rule = c('step', 'graded', 'mean'),
               t_half = TH, variant = c('E9', 'E9b'), sorted = FALSE)
int_grid[, c.bm := CBM]
int_grid[, ceiling := ceiling_of(rule, t_half, construct, design),
         by = .(design, construct, rule, t_half)]
use_design('Hybrid')
cat('INT cells above the feasibility ceiling (not run):',
    sum(int_grid$c.bm >= int_grid$ceiling) / 2, '\n')
print(unique(int_grid[c.bm >= ceiling, .(design, construct, rule, t_half, ceiling)]))
int_ok <- int_grid[c.bm < ceiling]
int_cf <- rbindlist(lapply(seq_len(nrow(int_ok)), function(k)
  closed(int_ok$rule[k], int_ok$t_half[k], int_ok$variant[k], int_ok$c.bm[k],
         int_ok$construct[k], int_ok$design[k])))
use_design('Hybrid')
fwrite(int_cf, file.path(out_dir, 'int-closed-form.csv'))
cat('INT closed form done:', nrow(int_cf), 'rows\n')

mc_jobs <- unique(int_ok[, .(design, construct, rule, t_half, c.bm)])
mc_jobs[, seed := 4000L + .I]
int_mc <- rbindlist(mclapply(seq_len(nrow(mc_jobs)), function(k) {
  j <- mc_jobs[k]
  mc_cell(j$design, j$construct, j$rule, j$c.bm, j$t_half, MC_REPS, j$seed)
}, mc.cores = CORES, mc.set.seed = FALSE))
fwrite(int_mc, file.path(out_dir, 'int-monte-carlo.csv'))
cat('INT Monte Carlo done:', nrow(int_mc), 'rows\n')

## ---------------- TE: closed form ----------------
te_path <- function(pi, construct, th, carry, null) {
  b <- dgp$build(pi, ARM[[construct]], 0, th, carry)
  a <- weights(pi, 'E9')
  mu <- b$mu
  mu_br_true <- mu[i_br]
  mu_br <- if (null) 0 * mu_br_true else mu_br_true
  L <- cbind(diag(n), diag(n), diag(n))
  idx <- c(i_tv, i_pb, i_br)
  C_S <- L %*% b$Sigma[idx, idx] %*% t(L)
  data.table(
    mean = sum(a * (mu[i_tv] + mu[i_pb] + mu_br)),
    var = drop(t(a) %*% C_S %*% a),
    theta = if (null) 0 else mean(mu_br_true[pi$on]),
    carry_part = if (null) 0 else -mean(mu_br_true[!pi$on]),
    pb_part = sum(a * mu[i_pb]),
    tv_part = sum(a * mu[i_tv]))
}
te_closed <- function(design, construct, th, carry, null) {
  use_design(design)
  m <- rbindlist(lapply(paths, te_path, construct = construct, th = th,
                        carry = carry, null = null))
  w <- Ns / N
  mu_bar <- sum(w * m$mean)
  V <- sum(w * (m$var + (m$mean - mu_bar)^2))
  ## Allocation to paths is fixed, so the mean of the contrast varies only
  ## within paths (variance sum(w var) / N), while the sample variance in
  ## the t statistic also contains the between-path spread of path means
  ## (total V). The statistic is then (delta + s Z) / sqrt(chi2 / df) with
  ## s = sqrt(within / total) <= 1, which is a noncentral t rescaled by s.
  s <- sqrt(sum(w * m$var) / V)
  ncp <- mu_bar * sqrt(N) / sqrt(V) / s
  tc <- qt(1 - ALPHA / 2, N - 1) / s
  data.table(design = design, construct = construct, t_half = th,
             carryover = carry, scenario = if (null) 'null' else 'drug',
             estimate = mu_bar, theta = sum(w * m$theta),
             bias = mu_bar - sum(w * m$theta),
             carry_part = sum(w * m$carry_part), pb_part = sum(w * m$pb_part),
             tv_part = sum(w * m$tv_part), sd_est = sqrt(V / N),
             power = pt(-tc, N - 1, ncp) + pt(tc, N - 1, ncp, lower.tail = FALSE))
}
te_grid <- CJ(design = DES, construct = CONS, t_half = TH,
              carryover = c('anchored', 'recursive'), null = c(FALSE, TRUE),
              sorted = FALSE)
te_cf <- rbindlist(lapply(seq_len(nrow(te_grid)), function(k)
  te_closed(te_grid$design[k], te_grid$construct[k], te_grid$t_half[k],
            te_grid$carryover[k], te_grid$null[k])))
use_design('Hybrid')
fwrite(te_cf, file.path(out_dir, 'te-closed-form.csv'))
cat('TE closed form done:', nrow(te_cf), 'rows\n')

## ---------------- TE: Monte Carlo of the contrast ----------------
mc_te <- function(design, construct, th, carry, null, reps, seed) {
  use_design(design)
  set.seed(seed)
  D <- NULL
  for (p in seq_len(nP)) {
    pi <- paths[[p]]
    b <- dgp$build(pi, ARM[[construct]], 0, th, carry)
    mu <- b$mu
    if (null) mu[i_br] <- 0
    X <- mvrnorm(Ns[p] * reps, mu, b$Sigma)
    S <- X[, i_tv] + X[, i_pb] + X[, i_br]
    D <- cbind(D, matrix(drop(S %*% weights(pi, 'E9')), nrow = reps, byrow = TRUE))
  }
  est <- rowMeans(D)
  se <- apply(D, 1, sd) / sqrt(N)
  data.table(design = design, construct = construct, t_half = th,
             carryover = carry, scenario = if (null) 'null' else 'drug',
             mc_estimate = mean(est), mc_sd = sd(est),
             mc_power = mean(2 * pt(-abs(est / se), N - 1) < ALPHA))
}
te_jobs <- copy(te_grid)
te_jobs[, seed := 9000L + .I]
te_mc <- rbindlist(mclapply(seq_len(nrow(te_jobs)), function(k) {
  j <- te_jobs[k]
  mc_te(j$design, j$construct, j$t_half, j$carryover, j$null, MC_REPS, j$seed)
}, mc.cores = CORES, mc.set.seed = FALSE))
fwrite(te_mc, file.path(out_dir, 'te-monte-carlo.csv'))
cat('TE Monte Carlo done:', nrow(te_mc), 'rows\n')

## ---------------- lmer Monte Carlo (published-style mixed model) --------
## Fitted with nlme::lme, random intercept, p-values on lme's own degrees
## of freedom (the published code used lmerTest with Satterthwaite df).
## est = 'int': Sx ~ bm + Db + t + bm * Db, coefficient bm:Db
##   (the published fixed effects, baseline counted off drug).
## est = 'te':  Sx ~ Db + t, coefficient Db.
lmer_cell <- function(est, design, construct, rule, cbm, th, null, reps, seed) {
  use_design(design)
  set.seed(seed)
  dr <- lapply(seq_len(nP), function(p) {
    pi <- paths[[p]]
    b <- dgp$build(pi, ARM[[construct]], 0, th)
    R <- b$R
    mu <- b$mu
    if (est == 'int' && is_cov(rule)) R[1, i_br] <- R[i_br, 1] <- cbm * coupling(pi, rule, th)
    if (est == 'te' && null) mu[i_br] <- 0
    sds <- sqrt(diag(b$Sigma))
    X <- mvrnorm(Ns[p] * reps, mu, outer(sds, sds) * R)
    if (est == 'int' && !is_cov(rule)) {
      z <- (X[, 1] - b$mu[1]) / sds[1]
      X[, i_br] <- X[, i_br] + cbm * sd_BR * outer(z, mod_profile(pi, rule, th))
    }
    list(bm = X[, 1], BL = X[, 2],
         Y = X[, 2] - (X[, i_tv] + X[, i_pb] + X[, i_br]), pi = pi)
  })
  res <- lapply(seq_len(reps), function(r) {
    long <- rbindlist(lapply(seq_len(nP), function(p) {
      rows <- ((r - 1) * Ns[p] + 1):(r * Ns[p])
      d <- dr[[p]]; pi <- d$pi
      id <- (p - 1) * 1000 + seq_len(Ns[p])
      rbind(data.table(ptID = id, bm = d$bm[rows], Sx = d$BL[rows], t = 0, Db = FALSE),
            data.table(ptID = rep(id, times = n), bm = rep(d$bm[rows], times = n),
                       Sx = as.vector(d$Y[rows, , drop = FALSE]),
                       t = rep(pi$w, each = Ns[p]), Db = rep(pi$on, each = Ns[p])))
    }))
    f <- if (est == 'int') Sx ~ bm + Db + t + bm * Db else Sx ~ Db + t
    cf <- tryCatch(summary(suppressMessages(suppressWarnings(
      nlme::lme(f, random = ~ 1 | ptID, data = long))))$tTable,
      error = function(e) NULL)
    if (is.null(cf)) return(data.table(beta = NA_real_, p = NA_real_))
    term <- if (est == 'int') 'bm:DbTRUE' else 'DbTRUE'
    data.table(beta = cf[term, 'Value'], p = cf[term, 'p-value'])
  })
  rr <- rbindlist(res)
  data.table(estimand = est, design = design, construct = construct, rule = rule,
             c.bm = cbm, t_half = th, scenario = if (est == 'te' && null) 'null' else 'drug',
             reps = reps, fits = sum(!is.na(rr$p)), mean_beta = mean(rr$beta, na.rm = TRUE),
             emp_sd = sd(rr$beta, na.rm = TRUE), power = mean(rr$p < ALPHA, na.rm = TRUE))
}
lm_jobs <- rbind(
  CJ(estimand = 'int', design = DES, rule = c('step', 'graded'), null = FALSE,
     t_half = c(0, 0.2, 1), sorted = FALSE),
  CJ(estimand = 'te', design = DES, rule = 'none', null = c(FALSE, TRUE),
     t_half = c(0, 0.2, 1), sorted = FALSE))
lm_jobs[, seed := 15000L + .I]
lm_out <- rbindlist(mclapply(seq_len(nrow(lm_jobs)), function(k) {
  j <- lm_jobs[k]
  lmer_cell(j$estimand, j$design, 'CS', j$rule, CBM, j$t_half, j$null, LMER_REPS, j$seed)
}, mc.cores = CORES, mc.set.seed = FALSE))
fwrite(lm_out, file.path(out_dir, 'lmer-monte-carlo.csv'))
cat('lmer Monte Carlo done:', nrow(lm_out), 'rows\n')
writeLines(c(paste('mc_reps', MC_REPS), paste('lmer_reps', LMER_REPS),
             paste('date', format(Sys.time(), '%Y-%m-%d %H:%M:%S')),
             capture.output(sessionInfo())),
           file.path(out_dir, 'run-info.txt'))
