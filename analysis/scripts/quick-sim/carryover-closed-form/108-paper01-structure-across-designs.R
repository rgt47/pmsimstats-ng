## 108-paper01-structure-across-designs.R
##
## Section 3.3.4 of paper 01: the feasibility bound and the closed-form
## power of the treatment and interaction tests in the parallel-group, AB/BA
## and Hybrid designs, under six correlation structures, at a half-life of
## 0.5 week (N = 70, c_bm = 0.25 at the peak, proportional profile). The
## parallel-group design uses the change from baseline averaged over visits.
## The crossover designs use the paired on-minus-off contrast. It gathers
## panel (c) of Tables 8 and 9 (scripts 101 and 104) and adds the Hybrid
## design.
##
## Run from the repository root:
##   Rscript analysis/scripts/quick-sim/carryover-closed-form/108-paper01-structure-across-designs.R
## gxn1 is loaded from GXN1_PATH (default ~/prj/sfw/20-gxn1/gxn1).
if (!dir.exists('analysis/scripts')) stop('run this script from the repository root')
suppressMessages(pkgload::load_all(Sys.getenv('GXN1_PATH', '~/prj/sfw/20-gxn1/gxn1'), quiet = TRUE))
## Paper 01 sets the drug-response variance to zero before the first
## exposure (decision of 2026-12-16).
spec_construct <- function(...) gxn1::spec_construct(..., pre_exposure = 'zero')
out_dir <- 'analysis/data/quick-sim/carryover-closed-form/paper01-designs/'

N <- 70L
TH <- 0.5
des <- list(Parallel = design_parallel(n_visits = 8, spacing = 2.5, expectancy = 0.5,
                                       name = 'Parallel'),
            `AB/BA` = design_example('CO'),
            Hybrid = design_example('Hybrid'))
cors <- data.frame(construct = c('sep', 'sep', 'sep', 'CS', 'cs_sep', 'CS'),
                   rho = c(0.7, 0.5, 0.9, 0.8, 0.8, 0.5))
make_spec <- function(construct, rho) {
  if (construct != 'cs_sep') {
    return(spec_construct(construct, 'proportional', cbm = 0.25, rho = rho,
                          average_matched = FALSE))
  }
  s <- spec_construct('sep', 'proportional', cbm = 0.25, rho = rho, average_matched = FALSE)
  s$kernel <- 'cs'
  s
}
est <- function(nm, type) {
  if (nm == 'Parallel') return(estimand_between(type, 'average', 'change'))
  if (type == 'treatment') estimand('treatment') else estimand('interaction', 'on_drug')
}
res <- do.call(rbind, lapply(seq_len(nrow(cors)), function(j) {
  s <- make_spec(cors$construct[j], cors$rho[j])
  do.call(rbind, lapply(names(des), function(nm) {
    data.frame(construct = cors$construct[j], rho = cors$rho[j], design = nm,
               bound = feasibility_bound(s, des[[nm]], TH),
               treatment = closed_form(s, des[[nm]], est(nm, 'treatment'), N, TH)$power,
               interaction = closed_form(s, des[[nm]], est(nm, 'interaction'), N, TH)$power)
  }))
}))
stopifnot(nrow(res) == 18, all(is.finite(res$treatment)), all(is.finite(res$interaction)))
write.csv(res, file.path(out_dir, 'structure-across-designs.csv'), row.names = FALSE)
print(res, digits = 3)
