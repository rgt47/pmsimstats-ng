## The design-by-estimand matrix of paper 01 on the gxn1 package.
## Replaces the closed-form, target, planning and power-grid computations of
## 01-e9-closed-form.R, 30-matrix-cells.R, 37-int-on-drug-target.R,
## 41-worked-illustration-planning.R and the grid of 43-paper01-figures.R,
## and the Monte Carlo of 30 for the interaction and treatment effect. The
## mixed-model (lmer) Monte Carlo of 30 is not migrated.
##
## Outputs, with the file names of the stored matrix-cells directory:
##   int-closed-form.csv, int-targets.csv, te-closed-form.csv,
##   planning-n80-illustration.csv, int-power-grid-n-halflife.csv,
##   int-monte-carlo.csv, te-monte-carlo.csv
##
## Run from the repository root; gxn1 must be installed
## (R CMD INSTALL ~/prj/sfw/20-gxn1/gxn1):
##   Rscript analysis/scripts/quick-sim/carryover-closed-form/50-matrix-cells-gxn1.R \
##     [--out-dir DIR] [--mc-reps R] [--cores K]
## The default out-dir is a new directory, so that the stored files are not
## overwritten; compare with 51-compare-gxn1-to-stored.R.
suppressMessages({library(data.table); library(gxn1)})
args <- commandArgs(trailingOnly = TRUE)
opt <- function(k, d) if (k %in% args) args[which(args == k) + 1] else d
out_dir <- opt('--out-dir', 'analysis/data/quick-sim/carryover-closed-form/matrix-cells-gxn1')
MC_REPS <- as.integer(opt('--mc-reps', 5000L))
CORES <- as.integer(opt('--cores', 6L))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
CBM <- 0.25
N <- 70L
DES <- c('CO', '2-cycle', 'Hybrid')
TH <- c(0, 0.1, 0.2, 0.5, 1, 2)
CONS <- c('CS', 'sep')
des <- sapply(DES, design_example, simplify = FALSE)

## ---- interaction: closed form and on-drug target ----
int_grid <- CJ(design = DES, construct = CONS, rule = c('step', 'graded', 'mean'),
               t_half = TH, variant = c('E9', 'E9b'), sorted = FALSE)
int_grid[, c.bm := CBM]
int_grid[, ceiling := feasibility_bound(spec_construct(construct, rule, CBM), des[[design]], t_half),
         by = .(design, construct, rule, t_half)]
cat('INT cells above the feasibility ceiling (not run):',
    sum(int_grid$c.bm >= int_grid$ceiling) / 2, '\n')
int_ok <- int_grid[c.bm < ceiling]
int_cf <- rbindlist(lapply(seq_len(nrow(int_ok)), function(k) {
  r <- int_ok[k]
  cf <- closed_form(spec_construct(r$construct, r$rule, r$c.bm), des[[r$design]],
                    estimand('interaction', variant = r$variant), N, r$t_half)
  data.table(design = r$design, construct = r$construct, rule = r$rule, t_half = r$t_half,
             variant = r$variant, c.bm = r$c.bm, mean = cf$mean, sd = cf$sd,
             resid_var = cf$resid_var, ncp = cf$ncp, power = cf$power,
             target_on = cf$target_on_drug)
}))
fwrite(int_cf[, !'target_on'], file.path(out_dir, 'int-closed-form.csv'))
tg <- copy(int_cf)
tg[, `:=`(estimate = mean, target_contrast = mean, bias_on = mean - target_on)]
tg[, rel_bias_on := ifelse(abs(target_on) > 1e-12, bias_on / abs(target_on), NA_real_)]
fwrite(tg[, .(design, construct, rule, t_half, variant, c.bm, estimate, target_on,
              target_contrast, bias_on, rel_bias_on, power)],
       file.path(out_dir, 'int-targets.csv'))
cat('INT closed form:', nrow(int_cf), 'rows\n')

## ---- treatment effect: closed form ----
te_grid <- CJ(design = DES, construct = CONS, t_half = TH,
              carryover = c('anchored', 'recursive'), null = c(FALSE, TRUE), sorted = FALSE)
te_cf <- rbindlist(lapply(seq_len(nrow(te_grid)), function(k) {
  r <- te_grid[k]
  cf <- closed_form(spec_construct(r$construct, 'graded', 0, r$carryover), des[[r$design]],
                    estimand('treatment', null = r$null), N, r$t_half)
  data.table(design = r$design, construct = r$construct, t_half = r$t_half,
             carryover = r$carryover, scenario = if (r$null) 'null' else 'drug',
             estimate = cf$estimate, theta = cf$theta, bias = cf$bias,
             carry_part = cf$carry_part, pb_part = cf$pb_part, tv_part = cf$tv_part,
             sd_est = cf$sd_est, power = cf$power)
}))
fwrite(te_cf, file.path(out_dir, 'te-closed-form.csv'))
cat('TE closed form:', nrow(te_cf), 'rows\n')

## ---- planning: total N for 80 percent power (E9) ----
e9 <- estimand('interaction', variant = 'E9')
pl <- int_cf[variant == 'E9']
pl[, N80 := mapply(function(cn, ru, th, cb, ds) {
  n_for_power(spec_construct(cn, ru, cb), des[[ds]], e9, th)
}, construct, rule, t_half, c.bm, design)]
fwrite(pl[, .(design, construct, rule, t_half, c.bm, mean, power_N70 = power, N80)],
       file.path(out_dir, 'planning-n80-illustration.csv'))

## ---- power by sample size, half-life, strength and rule (Hybrid, CS) ----
grid <- CJ(rule = c('step', 'graded', 'mean'), t_half = TH, cbm = c(0.10, 0.15, 0.20, 0.25),
           N_tot = c(30, 50, 70, 100, 150, 200, 300, 400))
grid[, power := mapply(function(ru, th, cb, nn) {
  closed_form(spec_construct('CS', ru, cb), des$Hybrid, e9, nn, th,
              ref_n = N)$power
}, rule, t_half, cbm, N_tot)]
grid[, ceil := mapply(function(ru, th, cb) {
  feasibility_bound(spec_construct('CS', ru, cb), des$Hybrid, th)
}, rule, t_half, cbm)]
stopifnot(all(is.na(grid$ceil) | grid$cbm < grid$ceil | grid$rule == 'mean'))
fwrite(grid, file.path(out_dir, 'int-power-grid-n-halflife.csv'))
cat('Power grid:', nrow(grid), 'rows\n')

## ---- Monte Carlo of the interaction and treatment contrasts ----
if (MC_REPS > 0) {
  mc_int <- int_ok[, .(design, construct, rule, t_half, c.bm)] |> unique()
  mc_int[, id := .I]
  run_int <- function(variant) {
    g <- simulate_grid(as.data.frame(mc_int), function(cell) list(
      spec = spec_construct(cell$construct, cell$rule, cell$c.bm), design = des[[cell$design]],
      analysis = analysis('contrast', estimand('interaction', variant = variant)),
      n = N, t_half = cell$t_half, reps = MC_REPS,
      seed = 4000L + cell$id + if (variant == 'E9b') 1000L else 0L),
      workers = CORES)$summary
    data.table(g)[, .(design, construct, rule, c.bm, t_half, variant = variant,
                      mc_mean = mean_beta, mc_sd = emp_sd, mc_power = power)]
  }
  fwrite(rbind(run_int('E9'), run_int('E9b')), file.path(out_dir, 'int-monte-carlo.csv'))
  te_grid[, id := .I]
  g <- simulate_grid(as.data.frame(te_grid), function(cell) list(
    spec = spec_construct(cell$construct, 'graded', 0, cell$carryover), design = des[[cell$design]],
    analysis = analysis('contrast', estimand('treatment')),
    n = N, t_half = cell$t_half, reps = MC_REPS, seed = 9000L + cell$id, null = cell$null,
    stop_on_nonpd = TRUE), workers = CORES)$summary
  fwrite(data.table(g)[, .(design, construct, t_half, carryover,
                           scenario = ifelse(null, 'null', 'drug'),
                           mc_estimate = mean_beta, mc_sd = emp_sd, mc_power = power)],
         file.path(out_dir, 'te-monte-carlo.csv'))
}
writeLines(c(paste('mc_reps', MC_REPS), paste('date', format(Sys.time(), '%Y-%m-%d %H:%M:%S')),
             paste('gxn1', as.character(packageVersion('gxn1'))), capture.output(sessionInfo())),
           file.path(out_dir, 'run-info.txt'))
