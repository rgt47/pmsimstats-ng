## 88-matched-observed-correlation.R
##
## Observed-response correlation of the biomarker by rule, design and
## half-life, and the power of the interaction contrast when the rules are
## compared at the same on-drug observed-response correlation (paper 01,
## referee items 12(a), 19 and 67). The reference is the mean-shift rule
## confined to on-drug visits at c_bm = 0.25. For each other rule c_bm is
## rescaled until the mean on-drug observed-response correlation of the
## design equals the reference value. Closed form only (E9, N = 70).
##
## Run from the repository root (gxn1 installed with mean_rule 'carryover'):
##   Rscript analysis/scripts/quick-sim/carryover-closed-form/88-matched-observed-correlation.R
suppressMessages({library(gxn1); library(data.table)})
out_dir <- 'analysis/data/quick-sim/carryover-closed-form/matched-observed-correlation'
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
N <- 70L
CBM <- 0.25
DESIGNS <- c('Hybrid', 'OL+BDC', 'CO')
CONS <- c('sep', 'CS')
RULES <- c('step', 'graded', 'mean', 'mean_gradual')
HALF <- c(0, 0.2, 0.5, 1, 2)
des <- sapply(DESIGNS, design_paper01, simplify = FALSE)
est <- estimand('interaction', variant = 'E9')

orc <- function(sp, d, th) {
  o <- observed_correlation(sp, d, th)
  w <- allocate_n(d$weights, N)
  names(w) <- unique(o$path)
  o$w <- w[o$path]
  on <- o[o$on_drug & !is.na(o$r), ]
  off <- o[!o$on_drug & !is.na(o$r), ]
  list(on = sum(on$r * on$w) / sum(on$w),
       off = if (nrow(off)) sum(off$r * off$w) / sum(off$w) else NA_real_)
}
cell <- function(cn, rule, dn, th, cbm) {
  sp <- spec_construct(cn, rule, cbm)
  b <- build(sp, des[[dn]], th, stop_on_nonpd = FALSE)
  o <- orc(sp, des[[dn]], th)
  cf <- closed_form(sp, des[[dn]], est, N, th, stop_on_nonpd = FALSE)
  data.table(design = dn, construct = cn, rule = rule, t_half = th, c.bm = cbm,
             orc_on = o$on, orc_off = o$off, power = cf$power, mean = cf$mean,
             min_eig = min(b$min_eig))
}
rows <- list()
for (dn in DESIGNS) for (cn in CONS) for (th in HALF) {
  ref <- cell(cn, 'mean', dn, th, CBM)
  for (rule in RULES) {
    base <- cell(cn, rule, dn, th, CBM)
    cb <- CBM
    for (i in 1:6) {
      cur <- cell(cn, rule, dn, th, cb)
      if (is.na(cur$orc_on) || abs(cur$orc_on) < 1e-9) break
      cb <- cb * ref$orc_on / cur$orc_on
    }
    m <- cell(cn, rule, dn, th, cb)
    rows[[length(rows) + 1]] <- data.table(
      base[, .(design, construct, rule, t_half, orc_on, orc_off, power)],
      c_bm_matched = cb, orc_on_matched = m$orc_on, power_matched = m$power,
      pd_matched = m$min_eig > 0, orc_on_ref = ref$orc_on, power_ref = ref$power)
  }
}
res <- rbindlist(rows)
fwrite(res, file.path(out_dir, 'matched-observed-correlation.csv'))
print(res[construct == 'sep' & design == 'Hybrid'], digits = 3)
