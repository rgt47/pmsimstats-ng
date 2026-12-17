## 105-paper01-single-set-closed-forms.R
##
## Closed-form results of paper 01 that were computed under an earlier
## parameter set, recomputed under the settings of section 2.3 (separable
## AR(1), rho = 0.7, c1 = 0.2, c_bm = 0.25 on the peak scale, no drug-response
## variance before the first exposure), plus the stable-responder comparison.
##
##   n80-single-set.csv          Table 11: total N for 80% power, Hybrid
##   observed-correlation.csv    section 2.1.6: correlation with the observed
##                               response, proportional profile
##   matched-observed.csv        section 3.3.1: c_bm rescaled to the on-drug
##                               observed correlation of the mean shift
##   size-single-set.csv         section 3.3.2: closed-form size of the
##                               paired test under compound symmetry
##   responders.csv              stable responders: repeatable share of the
##                               drug response, by design and half-life
##
## Run from the repository root:
##   Rscript analysis/scripts/quick-sim/carryover-closed-form/105-paper01-single-set-closed-forms.R
## gxn1 is loaded from GXN1_PATH (default ~/prj/sfw/20-gxn1/gxn1).
if (!dir.exists('analysis/scripts')) stop('run this script from the repository root')
suppressMessages(pkgload::load_all(Sys.getenv('GXN1_PATH', '~/prj/sfw/20-gxn1/gxn1'), quiet = TRUE))
## Paper 01 sets the drug-response variance to zero before the first
## exposure (decision of 2026-12-16).
spec_construct <- function(...) gxn1::spec_construct(..., pre_exposure = 'zero')
out_dir <- 'analysis/data/quick-sim/carryover-closed-form/paper01-designs/'
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

N <- 70L
CBM <- 0.25
TH <- c(0, 0.2, 0.5, 1, 2)
des <- list(Parallel = design_parallel(n_visits = 8, spacing = 2.5, expectancy = 0.5,
                                       name = 'Parallel'),
            `AB/BA` = design_example('CO'),
            Hybrid = design_example('Hybrid'))
rules <- c(Proportional = 'proportional', Decaying = 'graded',
           `Constant after first exposure` = 'step', `Mean shift` = 'mean')
mk <- function(construct, rule, cbm = CBM) {
  spec_construct(construct, rule, cbm = cbm, rho = if (construct == 'CS') 0.8 else 0.7,
                 average_matched = FALSE)
}

int_cf <- function(spec, d, nm, t, n = N) {
  if (nm == 'Parallel') {
    r <- closed_form(spec, d, estimand_between('interaction', 'average', 'change'), n, t)
    data.frame(power = r$power, est = r$estimate, target = r$target)
  } else {
    r <- closed_form(spec, d, estimand('interaction', 'on_drug'), n, t)
    data.frame(power = r$power, est = r$mean, target = r$target_on_drug)
  }
}
## Same search as script 92, so that Table 11 agrees with the text.
n80 <- function(spec, d, nm, t) {
  pw <- function(n) int_cf(spec, d, nm, t, n)$power
  if (abs(int_cf(spec, d, nm, t)$est) < 1e-9 || pw(5000) < 0.8) return(NA_integer_)
  lo <- 10L; hi <- 5000L
  while (hi - lo > 1L) { mid <- (lo + hi) %/% 2L; if (pw(mid) >= 0.8) hi <- mid else lo <- mid }
  hi
}
safe <- function(expr) tryCatch(expr, error = function(e) { message(conditionMessage(e)); NA })

## ---- Table 11 and Figure 7 ------------------------------------------
nn <- do.call(rbind, lapply(names(rules), function(p) do.call(rbind, lapply(c('sep', 'CS'),
  function(cn) data.frame(profile = p, construct = cn, t_half = TH,
                          bound = sapply(TH, function(t) safe(feasibility_bound(mk(cn, rules[[p]]), des$Hybrid, t))),
                          N80 = sapply(TH, function(t) safe(n80(mk(cn, rules[[p]]), des$Hybrid, 'Hybrid', t))))))))
write.csv(nn, file.path(out_dir, 'n80-single-set.csv'), row.names = FALSE)

## The figure of this table is drawn by script 93 from n80-single-set.csv.

## ---- Section 2.1.6: correlation with the observed response ----------
orc <- function(sp, d, th) {
  o <- observed_correlation(sp, d, th)
  w <- allocate_n(d$weights, N)
  names(w) <- unique(o$path)
  o$w <- w[o$path]
  on <- o[o$on_drug & !is.na(o$r), ]
  list(on = sum(on$r * on$w) / sum(on$w), on_min = min(on$r), on_max = max(on$r))
}
oc <- do.call(rbind, lapply(names(des), function(nm) do.call(rbind, lapply(names(rules)[1:2],
  function(p) { o <- orc(mk('sep', rules[[p]]), des[[nm]], 0.5)
    data.frame(design = nm, profile = p, t_half = 0.5, on_mean = o$on,
               on_min = o$on_min, on_max = o$on_max) }))))
write.csv(oc, file.path(out_dir, 'observed-correlation.csv'), row.names = FALSE)

## ---- Section 3.3.1: c_bm matched to the mean shift's on-drug correlation
mo <- do.call(rbind, lapply(names(des)[2:3], function(nm) do.call(rbind, lapply(TH, function(th) {
  ref <- orc(mk('sep', 'mean'), des[[nm]], th)$on
  do.call(rbind, lapply(names(rules)[1:3], function(p) {
    cb <- CBM
    for (i in 1:8) {
      cur <- orc(mk('sep', rules[[p]], cb), des[[nm]], th)$on
      if (abs(cur) < 1e-9) break
      cb <- cb * ref / cur
    }
    data.frame(design = nm, profile = p, t_half = th, orc_ref = ref, c_bm_matched = cb,
               power = int_cf(mk('sep', rules[[p]]), des[[nm]], nm, th)$power,
               power_matched = safe(int_cf(mk('sep', rules[[p]], cb), des[[nm]], nm, th)$power),
               bound = safe(feasibility_bound(mk('sep', rules[[p]]), des[[nm]], th)))
  }))
}))))
write.csv(mo, file.path(out_dir, 'matched-observed.csv'), row.names = FALSE)

## ---- Section 3.3.2: size of the paired test, both structures ----------
sz <- do.call(rbind, lapply(names(des)[2:3], function(nm) do.call(rbind, lapply(c('sep', 'CS'),
  function(cn) data.frame(design = nm, construct = cn, t_half = TH,
    size = sapply(TH, function(t) closed_form(mk(cn, 'proportional'), des[[nm]],
                                              estimand('treatment', null = TRUE), N, t)$power))))))
write.csv(sz, file.path(out_dir, 'size-single-set.csv'), row.names = FALSE)

## ---- Stable responders: repeatable share of the drug response --------
br_cor <- function(sp, d, th, path = 1, w1 = 10, w2 = 16) {
  b <- build(sp, d, th)
  p <- b$paths[[path]]
  wk <- cumsum(d$t_wk)
  i <- p$index$br[match(c(w1, w2), wk)]
  if (anyNA(i)) return(NA_real_)
  stats::cov2cor(p$Sigma[i, i])[1, 2]
}
SHARES <- c(0, 0.25, 0.5, 0.75)
rs <- do.call(rbind, lapply(names(des), function(nm) do.call(rbind, lapply(SHARES, function(f)
  do.call(rbind, lapply(c(0, 0.5, 1, 2), function(th) {
    sp <- mk('sep', 'proportional')
    if (f > 0) sp <- spec_progression(sp, progression(repeatable = c(br = f)), des[[nm]])
    ti <- if (nm == 'Parallel') {
      closed_form(sp, des[[nm]], estimand_between('treatment', 'average', 'change'), N, th)
    } else closed_form(sp, des[[nm]], estimand('treatment'), N, th)
    ii <- int_cf(sp, des[[nm]], nm, th)
    data.frame(design = nm, share = f, t_half = th,
               te_estimate = ti$estimate, te_sd = ti$sd_est, te_power = ti$power,
               int_est = ii$est, int_target = ii$target, int_power = ii$power,
               bound = safe(feasibility_bound(sp, des[[nm]], th)),
               br_cor_w10_w16 = if (nm == 'Hybrid') br_cor(sp, des[[nm]], th) else NA_real_,
               n80 = if (th == 0.5) safe(n80(sp, des[[nm]], nm, th)) else NA_integer_)
  }))))))
write.csv(rs, file.path(out_dir, 'responders.csv'), row.names = FALSE)

options(width = 160)
print(nn, digits = 3)
print(oc, digits = 3)
print(mo, digits = 3)
print(sz, digits = 3)
print(rs, digits = 3)
