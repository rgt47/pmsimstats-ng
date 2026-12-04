## Checks of 31-general-sigma-builder.R against the existing builders.
##   1. clocks equal path_info() of 04-power-simulation.R;
##   2. mean, correlation and covariance equal build() of 04 for arms
##      A to F, four designs, three half-lives, both carryover rules and
##      two coupling strengths;
##   3. the coupling ceiling equals the stored pd-ceilings.csv;
##   4. non-positive-definite matrices are refused;
##   5. two constructions that neither existing builder offers (a
##      prognostic link to TV with a graded link to BR; a washout
##      design) are PD and have the expected structure.
##
## Run from the repository root:
##   Rscript analysis/scripts/quick-sim/carryover-closed-form/32-check-general-builder.R
suppressMessages({library(data.table); library(MASS)})
here04 <- 'analysis/scripts/quick-sim/hendrickson-problems/04-power-simulation.R'
keep <- c('RHO', 'C1', 'CX', 'N_TOTAL', 'bm_m', 'bm_sd', 'bl_m', 'bl_sd',
          'gomp', 'designs', 'path_info', 'build')
dgp <- new.env()
for (e in parse(here04)) {
  if (is.call(e) && identical(e[[1]], as.name('<-')) && is.name(e[[2]]) &&
      as.character(e[[2]]) %in% keep) eval(e, dgp)
}
source('analysis/scripts/quick-sim/carryover-closed-form/31-general-sigma-builder.R')
dgp$designs[['2-cycle']] <- list(
  t_wk = rep(2.5, 8), e = rep(0.5, 8),
  paths = list(c(1, 1, 0, 0, 1, 1, 0, 0), c(0, 0, 1, 1, 0, 0, 1, 1)))

grid <- CJ(design = names(dgp$designs), arm = LETTERS[1:6], t_half = c(0, 0.2, 1),
           carryover = c('anchored', 'recursive'), cbm = c(0, 0.25),
           sorted = FALSE)
rows <- vector('list', nrow(grid))
for (k in seq_len(nrow(grid))) {
  g <- grid[k]
  d <- dgp$designs[[g$design]]
  worst <- c(clock = 0, mu = 0, R = 0, Sigma = 0)
  for (od in d$paths) {
    pi <- dgp$path_info(d$t_wk, d$e, od)
    ck <- path_clocks(d$t_wk, d$e, od)
    old <- dgp$build(pi, g$arm, g$cbm, g$t_half, g$carryover)
    new <- build_general(ck, spec_arm(g$arm, g$cbm, g$carryover), g$t_half)
    ck_diff <- max(abs(unlist(pi[c('w', 'e', 'tod', 'tsd', 'tpb')]) -
                         unlist(ck[c('w', 'e', 'tod', 'tsd', 'tpb')])),
                   any(pi$on != ck$on))
    worst <- pmax(worst, c(ck_diff, max(abs(old$mu - new$mu)),
                           max(abs(old$R - new$R)),
                           max(abs(old$Sigma - new$Sigma)) / max(abs(old$Sigma))))
    stopifnot(old$mean_mod == new$mean_mod)
  }
  rows[[k]] <- as.list(worst)
}
cmp <- cbind(grid, rbindlist(rows))
cat('Check 1 and 2: cells', nrow(cmp), '; largest differences (clock, mean,',
    'correlation, relative covariance):\n')
print(cmp[, lapply(.SD, max), .SDcols = c('clock', 'mu', 'R', 'Sigma')])
stopifnot(all(cmp$clock == 0), all(cmp$mu < 1e-10), all(cmp$R < 1e-12),
          all(cmp$Sigma < 1e-12))

st <- fread('analysis/data/quick-sim/hendrickson-problems/pd-ceilings.csv')
cfg <- c('A published construct' = 'A', 'B AR(1)' = 'B',
         'C AR(1) + graded, separable' = 'C', 'F AR(1) + graded, covar' = 'F')
st[, arm := cfg[config]]
n_stored <- nrow(st)
st <- st[design %in% names(dgp$designs)]
ceil_new <- function(design, arm, th) {
  d <- dgp$designs[[design]]
  sp <- spec_arm(arm, 0.25)
  min(vapply(d$paths, function(od) {
    ck <- path_clocks(d$t_wk, d$e, od)
    b <- build_general(ck, sp, th)
    g <- link_profile(sp$links$br$rule, ck, process_mean(sp$processes[[3]], ck, th), th)
    link_ceiling(b$R, c(rep(0, 1 + 2 * b$n), g))
  }, numeric(1)))
}
st[, new := mapply(ceil_new, design, arm, t_half)]
cat('\nCheck 3: stored ceilings compared', nrow(st), 'of', n_stored,
    '(the OL design is not defined in 04); largest absolute difference',
    signif(max(abs(st$new - st$ceiling)), 3), '\n')
stopifnot(max(abs(st$new - st$ceiling)) < 1e-8)

d <- dgp$designs$Hybrid
ck <- path_clocks(d$t_wk, d$e, d$paths[[1]])
over <- spec_arm('A', 0.5)
b_over <- build_general(ck, over, 0)
refused <- tryCatch({check_pd(b_over); FALSE}, error = function(e) TRUE)
cat('\nCheck 4: c_bm = 0.5 under the published construct without carryover:',
    'min eigenvalue', signif(check_pd(b_over, FALSE), 3), '; refused:', refused, '\n')
stopifnot(refused, check_pd(build_general(ck, spec_arm('A', 0.2), 0)) > 0)

prog <- spec_hendrickson(kernel = 'ar1', cross = 'separable', rule = 'graded', cbm = 0.25)
prog$links$tv <- list(c = 0.15, rule = 'constant')
b_prog <- build_general(ck, prog, 0.5)
cat('\nCheck 5a: BR link graded plus prognostic TV link: min eigenvalue',
    signif(check_pd(b_prog), 3), '; correlation of bm with TV (first visit):',
    b_prog$R[1, 3], '\n')
stopifnot(b_prog$R[1, 3] == 0.15, check_pd(b_prog) > 0)

wash <- path_clocks(rep(2.5, 8), rep(0.5, 8), c(1, 1, 0, 0, 0, 0, 1, 1))
b_w <- build_general(wash, spec_hendrickson(rule = 'graded', cbm = 0.25), 0.5)
cat('Check 5b: design with a two-visit washout between periods: min eigenvalue',
    signif(check_pd(b_w), 3), '\n')
cat('  BR mean by visit:', round(b_w$mu[(3 + 2 * 8):(2 + 3 * 8)], 2), '\n')
stopifnot(check_pd(b_w) > 0)
cat('\nAll checks passed.\n')
