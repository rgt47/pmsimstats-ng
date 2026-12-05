## SUPERSEDED (2026-12-04): the computation now runs on gxn1; see 50-matrix-cells-gxn1.R.
## Kept so that the stored outputs can be traced to the code that produced them.
## INT truth for the matrix of docs/81 Section 6J: the slope of the
## drug effect during exposure on the standardized biomarker, i.e.
## -c_bm sd_BR / sd_B times the mean of the coupling profile over the
## on-drug post-baseline visits, averaged over paths with the design's
## allocation weights. The estimator (contrast slope, E9/E9b) is unchanged;
## its expected value is the stored closed-form mean. Bias is the
## difference between them. No simulation is rerun: the estimator's mean
## comes from int-closed-form.csv.
##
## Run from the repository root:
##   Rscript analysis/scripts/quick-sim/carryover-closed-form/37-int-on-drug-target.R
suppressMessages({library(data.table); library(MASS); library(nlme)})
out_dir <- 'analysis/data/quick-sim/carryover-closed-form/matrix-cells'
src01 <- 'analysis/scripts/quick-sim/carryover-closed-form/01-e9-closed-form.R'
want <- c('here04', 'keep', 'dgp', 'CBM', 'ALPHA', 'N', 'n', 'i_tv', 'i_pb',
          'i_br', 'sd_B', 'sd_BR', 'ARM', 'RULES', 'is_cov', 'decay_profile',
          'coupling', 'mod_profile', 'use_design')
for (ex in parse(src01)) {
  is_assign <- is.call(ex) && identical(ex[[1]], as.name('<-')) && is.name(ex[[2]])
  if (is_assign && as.character(ex[[2]]) %in% want) {
    eval(ex, globalenv())
  } else if (is.call(ex) && identical(ex[[1]], as.name('for')) &&
             grepl('parse(here04)', paste(deparse(ex), collapse = ' '), fixed = TRUE)) {
    eval(ex, globalenv())
  }
}
source('analysis/scripts/quick-sim/carryover-closed-form/31-general-sigma-builder.R')
use_general_builder(dgp)
dgp$designs[['2-cycle']] <- list(
  t_wk = rep(2.5, 8), e = rep(0.5, 8),
  paths = list(c(1, 1, 0, 0, 1, 1, 0, 0), c(0, 0, 1, 1, 0, 0, 1, 1)))

target_on <- function(design, rule, th, cbm = CBM) {
  use_design(design)
  w <- Ns / sum(Ns)
  g_on <- vapply(paths, function(pi) {
    prof <- if (is_cov(rule)) coupling(pi, rule, th) else mod_profile(pi, rule, th)
    mean(prof[pi$on])
  }, 0)
  -cbm * sd_BR / sd_B * sum(w * g_on)
}

cf <- fread(file.path(out_dir, 'int-closed-form.csv'))
cf[, target_on := mapply(target_on, design, rule, t_half, c.bm)]
cf[, `:=`(target_contrast = mean, bias_on = mean - target_on)]
cf[, rel_bias_on := ifelse(abs(target_on) > 1e-12, bias_on / abs(target_on), NA_real_)]
fwrite(cf[, .(design, construct, rule, t_half, variant, c.bm, estimate = mean,
              target_on, target_contrast, bias_on, rel_bias_on, power)],
       file.path(out_dir, 'int-targets.csv'))
chk <- cf[construct == 'CS' & variant == 'E9' & t_half %in% c(0, 0.5, 1)]
print(chk[order(rule, design, t_half), .(rule, design, t_half,
      estimate = round(mean, 4), target_on = round(target_on, 4),
      bias = round(bias_on, 4), rel = round(rel_bias_on, 3))], row.names = FALSE)
