## 92-paper01-three-designs.R
##
## Closed-form numbers for the three example designs (parallel, AB/BA, Hybrid)
## under the refined settings, for paper 01 section 3.3.
##
## Run from the repository root:
##   Rscript analysis/scripts/quick-sim/carryover-closed-form/92-paper01-three-designs.R
## gxn1 is loaded from GXN1_PATH (default ~/prj/sfw/20-gxn1/gxn1).
if (!dir.exists('analysis/scripts')) stop('run this script from the repository root')
suppressMessages(pkgload::load_all(Sys.getenv('GXN1_PATH', '~/prj/sfw/20-gxn1/gxn1'), quiet = TRUE))
## Paper 01 sets the drug-response variance to zero before the first
## exposure (decision of 2026-12-16).
spec_construct <- function(...) gxn1::spec_construct(..., pre_exposure = 'zero')
out_dir <- 'analysis/data/quick-sim/carryover-closed-form/paper01-designs/'
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

des <- list(Parallel = design_parallel(n_visits = 8, spacing = 2.5, expectancy = 0.5,
                                       name = 'Parallel'),
            `AB/BA` = design_example('CO'),
            Hybrid = design_example('Hybrid'))
profiles <- list(
  Proportional = spec_construct('sep', 'proportional', cbm = 0.25, rho = 0.7, average_matched = FALSE),
  Decaying = spec_construct('sep', 'graded', cbm = 0.25, rho = 0.7),
  Constant = spec_construct('sep', 'step', cbm = 0.25, rho = 0.7),
  `Mean shift` = spec_construct('sep', 'mean', cbm = 0.25, rho = 0.7))
cs_prop <- spec_construct('CS', 'proportional', cbm = 0.25, rho = 0.8, average_matched = FALSE)
th <- c(0, 0.2, 0.5, 1, 2)

int_cf <- function(spec, d, nm, t, n = 70, variant = 'E9') {
  if (nm == 'Parallel') {
    r <- closed_form(spec, d, estimand_between('interaction', 'average', 'change'), n, t)
    data.frame(power = r$power, est = r$estimate, target = r$target)
  } else {
    r <- closed_form(spec, d, estimand('interaction', 'on_drug', variant = variant), n, t)
    data.frame(power = r$power, est = r$mean, target = r$target_on_drug)
  }
}
n80 <- function(spec, d, nm, t) {
  pw <- function(n) int_cf(spec, d, nm, t, n)$power
  if (abs(int_cf(spec, d, nm, t)$est) < 1e-9 || pw(5000) < 0.8) return(NA_integer_)
  lo <- 10L; hi <- 5000L
  while (hi - lo > 1L) { mid <- (lo + hi) %/% 2L; if (pw(mid) >= 0.8) hi <- mid else lo <- mid }
  hi
}

int <- do.call(rbind, lapply(names(profiles), function(p) do.call(rbind, lapply(names(des), function(nm)
  do.call(rbind, lapply(th, function(t) cbind(profile = p, design = nm, t_half = t,
                                              int_cf(profiles[[p]], des[[nm]], nm, t))))))))
int$shortfall <- 1 - int$est / int$target
write.csv(int, file.path(out_dir, 'interaction.csv'), row.names = FALSE)

te <- do.call(rbind, lapply(names(des), function(nm) do.call(rbind, lapply(th, function(t) {
  sp <- profiles$Proportional
  if (nm == 'Parallel') {
    r <- closed_form(sp, des[[nm]], estimand_between('treatment', 'average', 'change'), 70, t)
    data.frame(design = nm, t_half = t, theta = r$target, estimate = r$estimate, bias = r$bias,
               carry = NA, pb = NA, tv = NA, power = r$power, size = NA)
  } else {
    r <- closed_form(sp, des[[nm]], estimand('treatment'), 70, t)
    s <- closed_form(sp, des[[nm]], estimand('treatment', null = TRUE), 70, t)
    data.frame(design = nm, t_half = t, theta = r$theta, estimate = r$estimate, bias = r$bias,
               carry = r$carry_part, pb = r$pb_part, tv = r$tv_part, power = r$power,
               size = s$power)
  }
}))))
write.csv(te, file.path(out_dir, 'treatment.csv'), row.names = FALSE)

safe <- function(expr) tryCatch(expr, error = function(e) { message(conditionMessage(e)); -1 })
nn <- do.call(rbind, lapply(names(des), function(nm) data.frame(
  design = nm,
  sep_0 = n80(profiles$Proportional, des[[nm]], nm, 0),
  sep_05 = n80(profiles$Proportional, des[[nm]], nm, 0.5),
  cs_05 = safe(n80(cs_prop, des[[nm]], nm, 0.5)),
  pow_sep_0 = int_cf(profiles$Proportional, des[[nm]], nm, 0)$power,
  pow_cs_0 = safe(int_cf(cs_prop, des[[nm]], nm, 0)$power),
  pow_csdec_0 = safe(int_cf(spec_construct('CS', 'graded', cbm = 0.25, rho = 0.8), des[[nm]], nm, 0)$power),
  pow_sepdec_0 = int_cf(profiles$Decaying, des[[nm]], nm, 0)$power)))
write.csv(nn, file.path(out_dir, 'n80.csv'), row.names = FALSE)

hy_prop <- sapply(th, function(t) n80(profiles$Proportional, des$Hybrid, 'Hybrid', t))
e9b <- int_cf(profiles$Constant, des$Hybrid, 'Hybrid', 0.5, variant = 'E9b')$power

options(width = 150)
print(int, digits = 3)
print(te, digits = 3)
print(nn, digits = 3)
cat('Hybrid proportional n80 by half-life:', hy_prop, '\n')
cat('Hybrid constant profile, E9b power at 0.5:', round(e9b, 3), '\n')
