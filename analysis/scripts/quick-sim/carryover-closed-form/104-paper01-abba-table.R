## 104-paper01-abba-table.R
##
## The AB/BA counterpart of Table 8 of paper 01 (section 3.3): the AB/BA
## design of Table 4 (two periods of four visits 2.5 weeks apart, no
## washout), N = 70, separable AR(1) with rho = 0.7, c_bm = 0.25, peak scale.
## Estimators: the paired on-minus-off contrast (treatment effect: its mean;
## interaction: its slope on the biomarker, target during exposure).
##   (a) closed form against 20,000 simulated trials per cell, half-lives
##       0, 0.5, 1 and 2 weeks;
##   (b) closed form at 0.5 week when one progression curve is changed;
##   (c) closed form at 0.5 week under other correlation structures.
##
## Run from the repository root:
##   Rscript analysis/scripts/quick-sim/carryover-closed-form/104-paper01-abba-table.R
## gxn1 is loaded from GXN1_PATH (default ~/prj/sfw/20-gxn1/gxn1).
if (!dir.exists('analysis/scripts')) stop('run this script from the repository root')
suppressMessages(pkgload::load_all(Sys.getenv('GXN1_PATH', '~/prj/sfw/20-gxn1/gxn1'), quiet = TRUE))
## Paper 01 sets the drug-response variance to zero before the first
## exposure (decision of 2026-12-16).
spec_construct <- function(...) gxn1::spec_construct(..., pre_exposure = 'zero')
out_dir <- 'analysis/data/quick-sim/carryover-closed-form/paper01-designs/'
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

N <- 70L
REPS <- 20000L
TH0 <- 0.5
workers <- max(1L, parallelly::availableCores() - 1L)
des <- design_example('CO')
base <- spec_construct('sep', 'proportional', cbm = 0.25, rho = 0.7)
ests <- list(treatment = estimand('treatment'),
             interaction = estimand('interaction', 'on_drug', variant = 'E9'))
cf_row <- function(s, type, th) {
  r <- closed_form(s, des, ests[[type]], N, th)
  if (type == 'treatment') {
    data.frame(target = r$theta, estimate = r$estimate, bias = r$bias, sd = r$sd_est, power = r$power)
  } else {
    data.frame(target = r$target, estimate = r$mean, bias = r$bias, sd = r$sd, power = r$power)
  }
}

## (a) closed form against Monte Carlo
jobs <- expand.grid(type = names(ests), t_half = c(0, 0.5, 1, 2), stringsAsFactors = FALSE)
jobs$id <- seq_len(nrow(jobs))
cf <- do.call(rbind, lapply(seq_len(nrow(jobs)), function(k)
  cbind(id = jobs$id[k], cf_row(base, jobs$type[k], jobs$t_half[k]))))
mc <- simulate_grid(jobs, function(cell) list(
  spec = base, design = des, analysis = analysis('contrast', ests[[cell$type]]), n = N,
  t_half = cell$t_half, reps = REPS, seed = 104000L + cell$id),
  workers = workers, backend = 'mclapply')$summary
mc <- mc[, c('id', 'mean_beta', 'emp_sd', 'power')]
pa <- merge(merge(jobs, cf, by = 'id'), mc, by = 'id')
stopifnot(nrow(pa) == nrow(jobs))
pa$mean_z <- (pa$mean_beta - pa$estimate) / (pa$emp_sd / sqrt(REPS))
# The t statistic of the treatment effect pools the two sequences, so its
# variance includes the spread of the sequence means. The sampling SD of the
# estimate itself, with the allocation fixed, is the within-sequence part.
pa$cf_sd_within <- vapply(seq_len(nrow(pa)), function(k) {
  if (pa$type[k] != 'treatment') return(pa$sd[k])
  b <- build(base, des, pa$t_half[k])
  v <- unlist(Map(function(bp, ck) treatment_moments(bp, ck, base, FALSE)$var, b$paths, design_clocks(des)))
  ns <- allocate_n(des$weights, N)
  sqrt(sum(ns / N * v) / N)
}, 0)
names(pa)[names(pa) == 'power.x'] <- 'cf_power'
names(pa)[names(pa) == 'power.y'] <- 'mc_power'
pa$power_z <- (pa$mc_power - pa$cf_power) / sqrt(pa$cf_power * (1 - pa$cf_power) / REPS)
write.csv(pa, file.path(out_dir, 'abba-table-a.csv'), row.names = FALSE)

## (b) progression curves, closed form at 0.5 week
pn <- vapply(base$processes, function(p) p$name, '')
set_par <- function(s, procs, par, value) {
  for (p in procs) s$processes[[match(p, pn)]][[par]] <- value
  s
}
curves <- list(default = base,
               br_rate_0.2 = set_par(base, 'br', 'rate', 0.2),
               br_rate_0.8 = set_par(base, 'br', 'rate', 0.8),
               br_max_x1.5 = set_par(base, 'br', 'max', 1.5 * base$processes[[match('br', pn)]]$max),
               tvpb_rate_0.8 = set_par(base, c('tv', 'pb'), 'rate', 0.8))
pb <- do.call(rbind, lapply(names(curves), function(v) do.call(rbind, lapply(names(ests), function(ty)
  cbind(variant = v, type = ty, cf_row(curves[[v]], ty, TH0))))))
write.csv(pb, file.path(out_dir, 'abba-table-b.csv'), row.names = FALSE)

## (c) correlation structures, closed form at 0.5 week
make_spec <- function(construct, rho) {
  if (construct != 'cs_sep') return(spec_construct(construct, 'proportional', cbm = 0.25, rho = rho))
  s <- spec_construct('sep', 'proportional', cbm = 0.25, rho = rho)
  s$kernel <- 'cs'
  s
}
cors <- data.frame(construct = c('sep', 'sep', 'sep', 'CS', 'cs_sep', 'CS'),
                   rho = c(0.7, 0.5, 0.9, 0.8, 0.8, 0.5))
pc <- do.call(rbind, lapply(seq_len(nrow(cors)), function(j) {
  s <- make_spec(cors$construct[j], cors$rho[j])
  bound <- feasibility_bound(s, des, TH0)
  do.call(rbind, lapply(names(ests), function(ty)
    cbind(construct = cors$construct[j], rho = cors$rho[j], bound = bound, type = ty, cf_row(s, ty, TH0))))
}))
stopifnot(all(pc$bound > 0.25))
write.csv(pc, file.path(out_dir, 'abba-table-c.csv'), row.names = FALSE)

print(pa[, c('type', 't_half', 'target', 'estimate', 'bias', 'mean_beta', 'mean_z', 'sd', 'emp_sd',
             'cf_power', 'mc_power', 'power_z')], digits = 4, row.names = FALSE)
print(pb, digits = 4, row.names = FALSE)
print(pc, digits = 4, row.names = FALSE)
cat(sprintf('\n(a): %d cells, %d replicates each; beyond 2 SE: mean %d, power %d\n', nrow(pa), REPS,
            sum(abs(pa$mean_z) > 2), sum(abs(pa$power_z) > 2)))
