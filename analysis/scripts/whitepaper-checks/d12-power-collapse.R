## d12-power-collapse.R
##
## Numbers and figure for docs/d12-carryover-power-collapse.md: closed-form
## interaction power by carryover half-life under four encodings of the
## biomarker (proportional, decaying and constant-after-first-exposure
## profiles of the correlation, and the mean shift), in the parallel-group,
## AB/BA and Hybrid designs of paper 01 and in open label followed by
## blinded discontinuation (OL+BDC), with the feasibility bound of each
## profile; the published-like configuration (compound symmetry, constant
## cross-process correlation, step profile); the on/off correlation
## difference by path; and short Monte Carlo checks of chosen cells.
##
## Run from the repository root:
##   Rscript analysis/scripts/whitepaper-checks/d12-power-collapse.R
## gxn1 is loaded from GXN1_PATH (default ~/prj/sfw/20-gxn1/gxn1). The
## script targets gxn1 0.3.0 (feasibility_bound(), rule 'proportional',
## design_example(); spec_construct() default pre_exposure = 'zero').
if (!dir.exists('analysis/scripts')) stop('run this script from the repository root')
gxn1_path <- Sys.getenv('GXN1_PATH', '~/prj/sfw/20-gxn1/gxn1')
suppressMessages(pkgload::load_all(gxn1_path, quiet = TRUE))
suppressMessages(library(ggplot2))

out_dir <- 'analysis/data/whitepaper-checks/d12'
fig_dir <- 'docs/figures'
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

gxn1_commit <- system2('git', c('-C', path.expand(gxn1_path), 'rev-parse', '--short', 'HEAD'),
                       stdout = TRUE)
gxn1_version <- read.dcf(file.path(path.expand(gxn1_path), 'DESCRIPTION'), 'Version')[1, 1]
cat('gxn1', gxn1_version, 'commit', gxn1_commit, '\n')

N <- 70L
CBM <- 0.25
RHO <- 0.7
TH <- c(0, 0.1, 0.2, 0.5, 1, 2)

## Paper 01 settings: separable AR(1), rho = 0.7, c_1 = 0.2, peak-scaled
## proportional profile, drug-response variance zero before first exposure.
make_spec <- function(rule) {
  s <- spec_construct('sep', rule, cbm = CBM, rho = RHO, pre_exposure = 'zero')
  stopifnot(s$c1 == 0.2, s$kernel == 'ar1', s$cross == 'separable')
  s
}
profiles <- list(
  Proportional = make_spec('proportional'),
  Decaying = make_spec('graded'),
  `Constant after first exposure` = make_spec('step'),
  `Mean shift` = make_spec('mean'))
stopifnot(identical(profiles$Proportional$links$br$rule, 'trajectory'),
          identical(profiles$Decaying$links$br$rule, 'graded'),
          identical(profiles$`Constant after first exposure`$links$br$rule, 'step'),
          identical(profiles$`Mean shift`$moderation, 'mean'))

designs <- list(
  `Parallel-group` = design_parallel(n_visits = 8, spacing = 2.5, expectancy = 0.5,
                                     name = 'Parallel'),
  `AB/BA` = design_example('CO'),
  `OL+BDC` = design_example('OL+BDC'),
  Hybrid = design_example('Hybrid'))

int_est <- function(dn, variant = 'E9') {
  if (dn == 'Parallel-group') estimand_between('interaction', 'average', 'change')
  else estimand('interaction', 'on_drug', variant = variant)
}

cf_row <- function(spec, dn, th, variant = 'E9') {
  r <- closed_form(spec, designs[[dn]], int_est(dn, variant), N, th)
  if (dn == 'Parallel-group') {
    data.frame(power = r$power, est = r$estimate, target = r$target)
  } else {
    data.frame(power = r$power, est = r$mean, target = r$target_on_drug)
  }
}

## On/off correlation difference: allocation-weighted mean over paths of
## gbar_on - gbar_off, read from the built correlation matrix.
onoff_diff <- function(spec, d, th) {
  if (!identical(spec$moderation, 'covariance')) return(NA_real_)
  cks <- design_clocks(d)
  if (!all(vapply(cks, function(ck) any(ck$on) && any(!ck$on), NA))) return(NA_real_)
  b <- build(spec, d, th)
  w <- allocate_n(d$weights, N) / N
  gd <- vapply(seq_along(cks), function(k) {
    bp <- b$paths[[k]]
    g <- bp$R[1, bp$index$br] / spec$links$br$c
    on <- cks[[k]]$on
    mean(g[on]) - mean(g[!on])
  }, 0)
  sum(w * gd)
}

grid <- expand.grid(profile = names(profiles), design = names(designs), t_half = TH,
                    stringsAsFactors = FALSE)
res <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
  g <- grid[i, ]
  sp <- profiles[[g$profile]]
  d <- designs[[g$design]]
  cbind(g, cf_row(sp, g$design, g$t_half),
        bound = feasibility_bound(sp, d, g$t_half),
        onoff = onoff_diff(sp, d, g$t_half))
}))
res$shortfall <- 1 - res$est / res$target
stopifnot(nrow(res) == 96, all(is.finite(res$power)))
write.csv(res, file.path(out_dir, 'power-by-profile.csv'), row.names = FALSE)
cat('\nClosed-form interaction power, N = 70, c_bm = 0.25, rho = 0.7, c_1 = 0.2\n')
print(reshape(res[, c('profile', 'design', 't_half', 'power')], idvar = c('profile', 'design'),
              timevar = 't_half', direction = 'wide'), digits = 3, row.names = FALSE)
cat('\nFeasibility bound\n')
print(reshape(res[, c('profile', 'design', 't_half', 'bound')], idvar = c('profile', 'design'),
              timevar = 't_half', direction = 'wide'), digits = 3, row.names = FALSE)
cat('\nOn/off correlation difference (crossover designs)\n')
print(reshape(res[res$design != 'Parallel-group', c('profile', 'design', 't_half', 'onoff')],
              idvar = c('profile', 'design'), timevar = 't_half', direction = 'wide'),
      digits = 3, row.names = FALSE)

## Hybrid path 1, profile by visit at t_half = 0.5 and 1.
prof_path1 <- do.call(rbind, lapply(c(0.5, 1), function(th) {
  ck <- design_clocks(designs$Hybrid)[[1]]
  do.call(rbind, lapply(names(profiles)[1:3], function(p) {
    b <- build(profiles[[p]], designs$Hybrid, th)$paths[[1]]
    data.frame(t_half = th, profile = p, week = ck$w, on = ck$on,
               g = b$R[1, b$index$br] / CBM)
  }))
}))
write.csv(prof_path1, file.path(out_dir, 'hybrid-path1-profiles.csv'), row.names = FALSE)
cat('\nHybrid path 1, g_t by visit\n')
print(reshape(prof_path1, idvar = c('t_half', 'profile'), timevar = 'week',
              direction = 'wide', drop = 'on'), digits = 3, row.names = FALSE)

## The published-like configuration: compound symmetry (rho_cs = 0.8),
## constant cross-process correlation, step profile (arm A of spec_arm()),
## and the same construct with the decaying profile. E9 and E9b variants.
pub <- list(`Published-like, step` = spec_arm('A', CBM),
            `Published-like construct, decaying` = spec_hendrickson(
              kernel = 'cs', cross = 'constant', rule = 'graded', cbm = CBM))
stopifnot(pub[[1]]$kernel == 'cs', pub[[1]]$cross == 'constant', pub[[1]]$rho == 0.8,
          identical(pub[[1]]$links$br$rule, 'step'))
pub_res <- do.call(rbind, lapply(names(pub), function(p) do.call(rbind, lapply(TH, function(th) {
  data.frame(config = p, t_half = th,
             e9 = cf_row(pub[[p]], 'Hybrid', th, 'E9')$power,
             e9b = cf_row(pub[[p]], 'Hybrid', th, 'E9b')$power,
             bound = feasibility_bound(pub[[p]], designs$Hybrid, th),
             onoff = onoff_diff(pub[[p]], designs$Hybrid, th))
}))))
write.csv(pub_res, file.path(out_dir, 'published-like.csv'), row.names = FALSE)
cat('\nPublished-like configuration, Hybrid\n')
print(pub_res, digits = 3, row.names = FALSE)

## Monte Carlo checks with the paired contrast (and the published lmer
## analysis for two published-like cells). The seed is fixed per cell.
mc_cells <- list(
  list(profile = 'Proportional', design = 'Hybrid', t_half = 0.5, spec = profiles$Proportional),
  list(profile = 'Decaying', design = 'Hybrid', t_half = 1, spec = profiles$Decaying),
  list(profile = 'Constant after first exposure', design = 'Hybrid', t_half = 0.5,
       spec = profiles$`Constant after first exposure`),
  list(profile = 'Constant after first exposure', design = 'AB/BA', t_half = 0.5,
       spec = profiles$`Constant after first exposure`),
  list(profile = 'Constant after first exposure', design = 'OL+BDC', t_half = 0.5,
       spec = profiles$`Constant after first exposure`),
  list(profile = 'Decaying', design = 'OL+BDC', t_half = 1, spec = profiles$Decaying))
REPS <- 2000L
mc <- do.call(rbind, lapply(seq_along(mc_cells), function(j) {
  cc <- mc_cells[[j]]
  s <- simulate(cc$spec, designs[[cc$design]],
                analysis('contrast', estimand = int_est(cc$design)),
                n = N, t_half = cc$t_half, reps = REPS, seed = 20261216L + j)$summary
  cf <- cf_row(cc$spec, cc$design, cc$t_half)
  data.frame(profile = cc$profile, design = cc$design, t_half = cc$t_half,
             analysis = 'paired contrast (E9)', reps = s$fits, mc_power = s$power,
             mcse = s$power_mcse, cf_power = cf$power, mc_beta = s$mean_beta,
             cf_beta = cf$est, z = (s$power - cf$power) / s$power_mcse)
}))
REPS_LMER <- as.integer(Sys.getenv('D12_REPS_LMER', '1000'))
## At t_half = 0 the two published-like specifications build identical
## matrices, so only the step version is run there.
lmer_cells <- data.frame(p = c(names(pub)[1], names(pub)), th = c(0, 0.2, 0.2))
pub_mc <- do.call(rbind, lapply(seq_len(nrow(lmer_cells)), function(j) {
  p <- lmer_cells$p[j]
  th <- lmer_cells$th[j]
  s <- simulate(pub[[p]], designs$Hybrid, analysis('published'), n = N, t_half = th,
                reps = REPS_LMER, seed = 20261300L + round(th * 10))$summary
  data.frame(profile = p, design = 'Hybrid', t_half = th,
             analysis = 'published lmer', reps = s$fits, mc_power = s$power,
             mcse = s$power_mcse, cf_power = cf_row(pub[[p]], 'Hybrid', th, 'E9b')$power,
             mc_beta = s$mean_beta, cf_beta = cf_row(pub[[p]], 'Hybrid', th, 'E9b')$est,
             z = NA_real_)
}))
mc <- rbind(mc, pub_mc)
write.csv(mc, file.path(out_dir, 'monte-carlo-checks.csv'), row.names = FALSE)
cat('\nMonte Carlo checks\n')
print(mc, digits = 3, row.names = FALSE)

## Comparison with the paper 01 stored values (gxn1 0.3.0, drug-response
## variance zero before first exposure).
p01 <- 'analysis/data/quick-sim/carryover-closed-form/paper01-designs/interaction.csv'
if (file.exists(p01)) {
  ref <- read.csv(p01)
  ref$profile[ref$profile == 'Constant'] <- 'Constant after first exposure'
  ref$design[ref$design == 'Parallel'] <- 'Parallel-group'
  m <- merge(res, ref[, c('profile', 'design', 't_half', 'power')],
             by = c('profile', 'design', 't_half'), suffixes = c('', '_p01'))
  m$diff <- m$power - m$power_p01
  write.csv(m[, c('profile', 'design', 't_half', 'power', 'power_p01', 'diff')],
            file.path(out_dir, 'compare-paper01.csv'), row.names = FALSE)
  cat('\nLargest absolute difference from paper 01 by design\n')
  print(aggregate(abs(diff) ~ design, m, max), digits = 3)
}

## Figure: power against half-life, one line per encoding, panel per design.
pd <- res
pd$profile <- factor(pd$profile, levels = names(profiles))
pd$design <- factor(pd$design, levels = names(designs))
cols <- c(Proportional = '#1b6ca8', Decaying = '#2e8b57',
          `Constant after first exposure` = '#c0392b', `Mean shift` = '#7f7f7f')
p <- ggplot(pd, aes(t_half, power, colour = profile, shape = profile, linetype = profile)) +
  geom_hline(yintercept = 0.05, colour = 'grey55', linewidth = 0.4) +
  geom_line(linewidth = 0.7) + geom_point(size = 1.9) +
  facet_wrap(~ design, nrow = 2) +
  scale_colour_manual(values = cols, name = NULL) +
  scale_shape_manual(values = c(16, 17, 15, 1), name = NULL) +
  scale_linetype_manual(values = c('solid', 'solid', 'dashed', 'dotted'), name = NULL) +
  scale_x_continuous(breaks = c(0, 0.5, 1, 1.5, 2)) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = 'Carryover half-life (weeks)', y = 'Power of the interaction test') +
  theme_bw(base_size = 10) +
  theme(legend.position = 'bottom', panel.grid.minor = element_blank())
ggsave(file.path(fig_dir, 'd12-fig1-power-by-half-life.png'), p, width = 7.5, height = 5.6,
       dpi = 300)
cat('\nwrote', file.path(fig_dir, 'd12-fig1-power-by-half-life.png'), '\n')
sessionInfo()
