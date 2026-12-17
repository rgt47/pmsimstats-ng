## 89-gradual-onset-tables.R
##
## Closed-form power, shortfall and total sample size for 80% power under the
## constant rule, the decaying rule, the mean shift on drug and the gradual
## onset rule (gxn1 rule 'mean_gradual', docs/91) and its covariance form
## ('proportional', normalized by the design-wide maximum, docs/91 section 5.3), for the designs and
## correlation structures of Tables 1 and 4 of paper 01. Half-lives are the
## grid of referee item 21 (0, 0.2, 0.5, 1, 2) and 0.1 for comparison.
## Run from the repository root with gxn1 (mean_rule 'carryover') loaded:
##   Rscript -e 'pkgload::load_all("<gxn1>"); source("<this file>")'
suppressMessages({library(gxn1); library(data.table)})
out_dir <- 'analysis/data/quick-sim/carryover-closed-form/gradual-onset-tables'
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
CBM <- 0.25
HALF <- c(0, 0.1, 0.2, 0.5, 1, 2)
RULES <- c(constant = 'step', decaying = 'graded', mean_on_drug = 'mean', gradual = 'mean_gradual',
          gradual_cov = 'proportional')
des <- sapply(c('CO', '2-cycle', 'Hybrid'), design_example, simplify = FALSE)
est <- estimand('interaction', variant = 'E9')
t1 <- rbindlist(lapply(names(RULES), function(rn) rbindlist(lapply(names(des), function(dn) {
  rbindlist(lapply(HALF, function(th) {
    cf <- closed_form(spec_construct('CS', RULES[[rn]], CBM), des[[dn]], est, 70, th, stop_on_nonpd = FALSE)
    data.table(rule = rn, design = dn, t_half = th, power = cf$power,
               shortfall = if (abs(cf$target_on_drug) > 0) 1 - cf$mean / cf$target_on_drug else NA_real_)
  }))
}))))
fwrite(t1, file.path(out_dir, 'table1-gradual.csv'))
t4 <- rbindlist(lapply(c('CS', 'sep'), function(cn) rbindlist(lapply(names(RULES), function(rn) {
  rbindlist(lapply(HALF, function(th) {
    n <- n_for_power(spec_construct(cn, RULES[[rn]], CBM), des[['Hybrid']], est, th, 0.8, 5000L, 70)
    data.table(rule = rn, construct = cn, t_half = th, n80 = n)
  }))
}))))
fwrite(t4, file.path(out_dir, 'table4-gradual.csv'))
print(dcast(t1[design == 'Hybrid'], rule ~ t_half, value.var = 'power'), digits = 3)
print(dcast(t1, rule + design ~ t_half, value.var = 'shortfall'), digits = 2)
print(dcast(t4, rule + construct ~ t_half, value.var = 'n80'))
