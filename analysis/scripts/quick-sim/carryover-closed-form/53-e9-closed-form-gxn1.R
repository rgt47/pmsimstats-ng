## Closed-form moments and power of the paired-difference interaction
## statistic (E9, E9b) for the designs, response structures and coupling
## rules of paper 01, computed on gxn1. Replaces the numerical part of
## 01-e9-closed-form.R (figures: 54-e9-figures-gxn1.R). Whitepaper:
## docs/legacy/37-carryover-power-closed-form.md.
##
## Response structures: CS (published construct), covar (AR(1) kernel,
## decaying cross-factor) and sep (separable AR(1)). Coupling rules: step,
## graded, mean, mean_decayed (see spec_construct()).
##
## Run from the repository root (gxn1 installed):
##   Rscript analysis/scripts/quick-sim/carryover-closed-form/53-e9-closed-form-gxn1.R \
##     [--out-dir DIR] [--mc-reps R] [--cores K]
## Output goes to a new directory; compare with 55-compare-e9-gxn1-to-stored.R.
suppressMessages({library(data.table); library(gxn1)})
args <- commandArgs(trailingOnly = TRUE)
opt <- function(k, d) if (k %in% args) args[which(args == k) + 1] else d
out_dir <- opt('--out-dir', 'analysis/data/quick-sim/carryover-closed-form/e9-gxn1')
mc_reps <- as.integer(opt('--mc-reps', 5000L))
cores <- as.integer(opt('--cores', 6L))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

CBM <- 0.25
N <- 70L
DESIGNS <- c('Hybrid', 'OL+BDC', 'CO')
CONS <- c('CS', 'covar', 'sep')
RULES <- c('step', 'graded', 'mean', 'mean_decayed')
des <- sapply(DESIGNS, design_example, simplify = FALSE)
base <- spec_hendrickson()
sd_B <- base$bm$sd
sd_BR <- 8
is_cov <- function(rule) rule %in% c('step', 'graded')
sp <- function(cn, rule, cbm = CBM) spec_construct(cn, rule, cbm)
est <- function(v) estimand('interaction', variant = v)

closed <- function(rule, th, variant, cbm = CBM, construct = 'CS', design = 'Hybrid') {
  cf <- closed_form(sp(construct, rule, cbm), des[[design]], est(variant), N, th)
  data.table(design = design, construct = construct, rule = rule, t_half = th,
             variant = variant, c.bm = cbm, mean = cf$mean, sd = cf$sd,
             resid_var = cf$resid_var, ncp = cf$ncp, power = cf$power)
}
ceil <- function(rule, th, construct = 'CS', design = 'Hybrid') {
  feasibility_bound(sp(construct, rule), des[[design]], th)
}
profile_of <- function(rule, ck, bp, th) {
  if (is_cov(rule)) return(link_profile(rule, ck, bp$mu[bp$index$br], th))
  if (rule == 'mean') return(as.numeric(ck$on))
  decay_profile(ck, th)
}

## ---- per-path table ----
pp <- rbindlist(lapply(DESIGNS, function(dn) {
  d <- des[[dn]]
  cks <- design_clocks(d)
  g <- CJ(construct = CONS, rule = RULES, t_half = c(0, 0.1, 0.5, 1),
          variant = c('E9', 'E9b'), path = seq_along(cks), sorted = FALSE)
  rbindlist(lapply(seq_len(nrow(g)), function(k) {
    r <- g[k]
    s <- sp(r$construct, r$rule)
    b <- build(s, d, r$t_half, stop_on_nonpd = FALSE)
    ck <- cks[[r$path]]
    bp <- b$paths[[r$path]]
    m <- path_moments(bp, ck, s, r$variant)
    prof <- profile_of(r$rule, ck, bp, r$t_half)
    a <- contrast_weights(ck$on, r$variant)
    data.table(design = dn, r, n_on = sum(ck$on), n_off = sum(!ck$on),
               gamma = m$gamma, var_D = m$var_d, tau2 = m$tau2, mu = m$mu,
               gbar_off = mean(prof[!ck$on]), wsum = sum(a * prof))
  }))
}))
fwrite(pp, file.path(out_dir, 'e9-per-path.csv'))
cat('per-path table:', nrow(pp), 'rows\n')

## ---- continuous curves ----
th_grid <- c(0, exp(seq(log(0.03), log(4), length.out = 120)))
cg <- CJ(design = DESIGNS, construct = CONS, rule = RULES, variant = c('E9', 'E9b'),
         t_half = th_grid, sorted = FALSE)
curves_all <- rbindlist(lapply(seq_len(nrow(cg)), function(k) {
  r <- cg[k]
  closed(r$rule, r$t_half, r$variant, CBM, r$construct, r$design)
}))
fwrite(curves_all, file.path(out_dir, 'e9-closed-form-curves-designs.csv'))
fwrite(curves_all[design == 'Hybrid'], file.path(out_dir, 'e9-closed-form-curves.csv'))
cat('curves:', nrow(curves_all), 'rows\n')

## ---- power against the coupling gap (Hybrid, CS, no carryover in the means) ----
hy <- des$Hybrid
cks_h <- design_clocks(hy)
ns_h <- allocate_n(hy$weights, N)
s0 <- sp('CS', 'step', 0)
b0 <- build(s0, hy, 0, stop_on_nonpd = FALSE)
closed_gap <- function(gap, variant) {
  m <- rbindlist(lapply(seq_along(cks_h), function(k) {
    ck <- cks_h[[k]]
    p0 <- path_moments(b0$paths[[k]], ck, s0, variant)
    a <- contrast_weights(ck$on, variant)
    g <- ifelse(ck$on, 1, 1 - gap)
    gamma <- -CBM * sd_BR / sd_B * sum(a * g)
    data.table(gamma = gamma, tau2 = p0$var_d - gamma^2 * sd_B^2, mu = p0$mu)
  }))
  pl <- pooled_slope(m, ns_h, sd_B)
  data.table(gap = gap, variant = variant, mean = pl$mean, sd = pl$sd,
             resid_var = pl$resid_var, ncp = pl$ncp, power = pl$power)
}
gap_curve <- rbindlist(lapply(c('E9', 'E9b'), function(v)
  rbindlist(lapply(seq(0, 1, by = 0.01), closed_gap, variant = v))))
fwrite(gap_curve, file.path(out_dir, 'e9-power-vs-gap.csv'))

## ---- heatmap grid: c.bm x half-life per rule (CS) ----
hm_th <- c(0, 0.1, 0.2, 0.5, 1, 2)
hm_grid <- CJ(rule = RULES, variant = c('E9b', 'E9'), c.bm = c(0, 0.1, 0.2, 0.3),
              t_half = hm_th, sorted = FALSE)
hm <- rbindlist(lapply(seq_len(nrow(hm_grid)), function(k) {
  g <- hm_grid[k]
  cl <- ceil(g$rule, g$t_half)
  if (g$c.bm >= cl) return(cbind(g, ceiling = cl, feasible = FALSE, power = NA_real_, mean = NA_real_))
  r <- closed(g$rule, g$t_half, g$variant, g$c.bm)
  cbind(g, ceiling = cl, feasible = TRUE, power = r$power, mean = r$mean)
}))
fwrite(hm, file.path(out_dir, 'e9-power-heatmap.csv'))
ceil_all <- CJ(design = DESIGNS, construct = CONS, rule = c('step', 'graded'), t_half = hm_th)
ceil_all[, ceiling := mapply(ceil, rule, t_half, construct, design)]
fwrite(ceil_all, file.path(out_dir, 'e9-ceilings-designs.csv'))

## ---- factor x time factorization ----
J3 <- matrix(1, 3, 3); I3 <- diag(3)
rho <- base$rho; c1 <- base$c1; cx <- base$cx
K_terms <- function(construct) {
  switch(construct,
    sep = list(list(K = (1 - c1) * I3 + c1 * J3, T = 'A')),
    covar = list(list(K = (1 - cx) * I3 + cx * J3, T = 'A'),
                 list(K = (c1 - cx) * (J3 - I3), T = 'I')),
    CS = list(list(K = (1 - rho) * I3 + (c1 - cx) * (J3 - I3), T = 'I'),
              list(K = rho * I3 + cx * (J3 - I3), T = 'J')))
}
time_kernel <- function(ck, type) {
  switch(type, A = rho^abs(outer(ck$w, ck$w, '-')), I = diag(length(ck$w)),
         J = matrix(1, length(ck$w), length(ck$w)))
}
factored_var <- function(ck, variant, construct) {
  a <- contrast_weights(ck$on, variant)
  s <- cbind(10, 10 * ck$e, sd_BR)
  sum(vapply(K_terms(construct), function(tm) {
    sum(outer(a, a) * time_kernel(ck, tm$T) * (s %*% tm$K %*% t(s)))
  }, numeric(1)))
}
fz <- rbindlist(lapply(DESIGNS, function(dn) {
  cks <- design_clocks(des[[dn]])
  rbindlist(lapply(CONS, function(cn) rbindlist(lapply(c('E9', 'E9b'), function(v) {
    s <- sp(cn, 'step')
    b <- build(s, des[[dn]], 0, stop_on_nonpd = FALSE)
    rbindlist(lapply(seq_along(cks), function(p) {
      ck <- cks[[p]]
      a <- contrast_weights(ck$on, v)
      data.table(design = dn, construct = cn, variant = v, path = p,
                 full = path_moments(b$paths[[p]], ck, s, v)$var_d,
                 factored = factored_var(ck, v, cn),
                 time_part = drop(t(a) %*% time_kernel(ck, 'A') %*% a))
    }))
  }))))
}))
fwrite(fz, file.path(out_dir, 'e9-factorization.csv'))
Kinv33 <- solve((1 - c1) * I3 + c1 * J3)[3, 3]
sep_ceil <- rbindlist(lapply(DESIGNS, function(dn) {
  cks <- design_clocks(des[[dn]])
  rbindlist(lapply(c('step', 'graded'), function(rule) rbindlist(lapply(hm_th, function(th) {
    s <- sp('sep', rule)
    b <- build(s, des[[dn]], th, stop_on_nonpd = FALSE)
    q <- vapply(seq_along(cks), function(p) {
      u <- profile_of(rule, cks[[p]], b$paths[[p]], th)
      if (!any(u != 0)) return(0)
      drop(t(u) %*% solve(time_kernel(cks[[p]], 'A'), u))
    }, 0)
    data.table(design = dn, rule = rule, t_half = th, factored = 1 / sqrt(Kinv33 * max(q)),
               direct = ceil(rule, th, 'sep', dn))
  }))))
}))
cat(sprintf('Factorization: %d path cases, max |full - factored| %.1e; separable ceiling, %d cases, max |factored - direct| %.1e\n',
            nrow(fz), max(abs(fz$full - fz$factored)), nrow(sep_ceil),
            max(abs(sep_ceil$factored - sep_ceil$direct))))

## ---- Monte Carlo validation (both variants from the same trials) ----
mc_th <- hm_th
jobs <- unique(rbind(
  CJ(design = 'Hybrid', construct = 'CS', rule = RULES, c.bm = c(0.1, 0.2, 0.25, 0.3), t_half = mc_th),
  CJ(design = 'Hybrid', construct = c('covar', 'sep'), rule = RULES, c.bm = CBM, t_half = mc_th),
  CJ(design = c('OL+BDC', 'CO'), construct = CONS, rule = RULES, c.bm = CBM, t_half = mc_th)))
jobs[, ceiling := mapply(function(r, t, cn, d) ceil(r, t, cn, d), rule, t_half, construct, design)]
jobs <- jobs[c.bm < ceiling]
jobs[, id := .I]
cat('Monte Carlo cells:', nrow(jobs), 'reps', mc_reps, '\n')
run_mc <- function(variant) {
  g <- simulate_grid(as.data.frame(jobs), function(cell) list(
    spec = sp(cell$construct, cell$rule, cell$c.bm), design = des[[cell$design]],
    analysis = analysis('contrast', est(variant)), n = N, t_half = cell$t_half,
    reps = mc_reps, seed = 77000L + cell$id), workers = cores)$summary
  data.table(g)[, .(design, construct, rule, c.bm, t_half, variant = variant,
                    mc_mean = mean_beta, mc_sd = emp_sd, mc_power = power)]
}
mcs <- rbind(run_mc('E9'), run_mc('E9b'))
cf <- rbindlist(lapply(seq_len(nrow(jobs)), function(k) {
  j <- jobs[k]
  rbindlist(lapply(c('E9', 'E9b'), function(v) closed(j$rule, j$t_half, v, j$c.bm, j$construct, j$design)))
}))
val <- merge(cf, mcs, by = c('design', 'construct', 'rule', 'c.bm', 't_half', 'variant'))
stopifnot(nrow(val) == 2 * nrow(jobs))
val[, power_z := (mc_power - power) / sqrt(power * (1 - power) / mc_reps)]
val[, block := fifelse(design != 'Hybrid', paste0(design, ', all structures, c_bm 0.25'),
               fifelse(construct != 'CS', 'Hybrid, AR(1) structures, c_bm 0.25',
               fifelse(c.bm == CBM, 'Hybrid, CS, c_bm 0.25', 'Hybrid, CS heatmap rows')))]
fwrite(val, file.path(out_dir, 'e9-closed-form-vs-mc.csv'))
print(val[, .(cells = .N, max_abs_z = round(max(abs(power_z)), 2), mean_z = round(mean(power_z), 2),
              beyond_2 = sum(abs(power_z) > 2)), by = block])

## ---- against the lmer simulation of 04 (anchored carryover) ----
cs25 <- val[construct == 'CS' & c.bm == CBM]
lm <- fread('analysis/data/quick-sim/hendrickson-problems/power-sim/power-summary-reps500-anchored.csv')
lm <- lm[design %in% DESIGNS & c.bm == CBM & arm %in% c('A', 'D'),
         .(design, rule = ifelse(arm == 'A', 'step', 'mean'), t_half,
           lmer_power = power, lmer_mean = mean_beta, lmer_sd = emp_sd)]
cmp <- merge(lm, cs25[variant == 'E9b', .(design, rule, t_half, e9b_mean = mean, e9b_sd = sd, e9b_power = power)],
             by = c('design', 'rule', 't_half'))
cmp <- merge(cmp, cs25[variant == 'E9', .(design, rule, t_half, e9_power = power)],
             by = c('design', 'rule', 't_half'))
fwrite(cmp, file.path(out_dir, 'e9-vs-lmer.csv'))
writeLines(c(paste('mc_reps', mc_reps), paste('date', format(Sys.time(), '%Y-%m-%d %H:%M:%S')),
             paste('gxn1', as.character(packageVersion('gxn1'))), capture.output(sessionInfo())),
           file.path(out_dir, 'run-info.txt'))
