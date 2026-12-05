## SUPERSEDED (2026-12-04): the computation now runs on gxn1; see 52-old01-comparison-gxn1.R.
## Kept so that the stored outputs can be traced to the code that produced them.
## Monte Carlo comparison with the results of the old paper 01, run on data
## drawn from the general builder (31-general-sigma-builder.R) and analyzed
## with the published model (lmerTest::lmer, Sx ~ bm + Db + t + bm * Db +
## (1 | ptID), baseline as a t = 0 row, Satterthwaite p).
##
## Item 2: the cell grid and seeds of 04-power-simulation.R (Hybrid,
##   c_bm in {0.25, 0.3, 0.6}, arms A to E, half-lives 0 to 1 week, 500
##   replicates, recursive carryover as in the stored files). The builder
##   replaces build() and path_info() of 04; every other definition is
##   evaluated from that file. Compared with
##   analysis/data/quick-sim/hendrickson-problems/power-sim/
##   power-summary-reps500.csv.
## Item 1: Hendrickson's code as published (constant rule) against the
##   decaying rule, Hybrid, N = 70, c_bm = 0.25, half-lives 0, 0.1, 0.2, 1,
##   500 replicates (the old Table 'patch'; stored in
##   hendrickson-problems/graded-patch/), plus 4,000 replicates at 0.1 week
##   for the constant rule. The old runs used the 58b32a9 generator's own
##   random-number stream, so agreement here is statistical, not exact.
##
## Run from the repository root:
##   Rscript analysis/scripts/quick-sim/carryover-closed-form/40-old01-comparison.R \
##     [--reps R] [--cores K] [--items 12]
suppressMessages({library(data.table); library(MASS); library(lmerTest); library(parallel)})
args <- commandArgs(trailingOnly = TRUE)
opt <- function(k, d) if (k %in% args) args[which(args == k) + 1] else d
reps <- as.integer(opt('--reps', 500L)); CORES <- as.integer(opt('--cores', 8L))
ITEMS <- strsplit(opt('--items', '12'), '')[[1]]
out_dir <- 'analysis/data/quick-sim/carryover-closed-form/old01-comparison'
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
N_TOTAL <- 70L; FIT_LIMIT <- 30L; CARRYOVER <- 'recursive'

src04 <- 'analysis/scripts/quick-sim/hendrickson-problems/04-power-simulation.R'
want <- c('RHO', 'C1', 'CX', 'N_TOTAL', 'bm_m', 'bm_sd', 'bl_m', 'bl_sd', 'gomp',
          'designs', 'path_info', 'build', 'draw_path', 'analyze_published', 'run_cell')
for (ex in parse(src04)) {
  if (is.call(ex) && identical(ex[[1]], as.name('<-')) && is.name(ex[[2]]) &&
      as.character(ex[[2]]) %in% want) eval(ex, globalenv())
}
analyze <- analyze_published
source('analysis/scripts/quick-sim/carryover-closed-form/31-general-sigma-builder.R')
use_general_builder(globalenv())
build_old <- build
build <- function(pi, arm, cbm, t_half, carryover = 'anchored') {
  if (arm == 'G') build_general(pi, spec_hendrickson(kernel = 'cs', cross = 'constant',
    rule = 'graded', cbm = cbm, carryover = carryover), t_half)
  else build_old(pi, arm, cbm, t_half, carryover)
}
summ_cols <- c('arm', 'design', 'c.bm', 't_half', 'power', 'mean_beta', 'emp_sd', 'mean_se')
run <- function(cells) {
  out <- mclapply(split(cells, seq_len(nrow(cells))), function(cl) run_cell(cl)$summary,
                  mc.cores = CORES, mc.preschedule = FALSE)
  stopifnot(!any(vapply(out, inherits, TRUE, 'try-error')))
  rbindlist(out, fill = TRUE)
}

if ('2' %in% ITEMS) {
  ALL <- c('A', 'B', 'C', 'D', 'E', 'F')
  grid <- CJ(arm = ALL, design = names(designs), c.bm = c(0, 0.25, 0.3, 0.6),
             t_half = c(0, 0.1, 0.2, 0.5, 1))
  grid[, seed := 20261001L + .I]
  cells <- grid[arm %in% LETTERS[1:5] & design == 'Hybrid' & c.bm %in% c(0.25, 0.3, 0.6)]
  cat('Item 2:', nrow(cells), 'cells, reps', reps, '\n')
  s2 <- run(cells)
  fwrite(s2, file.path(out_dir, sprintf('item2-hybrid-reps%d.csv', reps)))
  old <- fread('analysis/data/quick-sim/hendrickson-problems/power-sim/power-summary-reps500.csv')
  m <- merge(s2[, .(arm, design, c.bm, t_half, feasible, power, mean_beta)],
             old[, .(arm, design, c.bm, t_half, power_old = power, mean_beta_old = mean_beta)],
             by = c('arm', 'design', 'c.bm', 't_half'))
  m[, `:=`(d_power = power - power_old, d_beta = mean_beta - mean_beta_old)]
  fwrite(m, file.path(out_dir, sprintf('item2-vs-stored-reps%d.csv', reps)))
  cat('Item 2 vs stored: cells', nrow(m), '; feasible', sum(m$feasible),
      '; max |d power|', max(abs(m$d_power), na.rm = TRUE),
      '; max |d beta|', max(abs(m$d_beta), na.rm = TRUE), '\n')
}

if ('1' %in% ITEMS) {
  c1 <- CJ(arm = c('A', 'G'), design = 'Hybrid', c.bm = 0.25, t_half = c(0, 0.1, 0.2, 1))
  c1[, seed := 20261201L + .I]
  cat('Item 1:', nrow(c1), 'cells, reps', reps, '\n')
  s1 <- run(c1)
  fwrite(s1, file.path(out_dir, sprintf('item1-patch-reps%d.csv', reps)))
  old <- fread('analysis/data/quick-sim/hendrickson-problems/graded-patch/graded-patch-reps500.csv')
  old[, arm := ifelse(version == 'published', 'A', 'G')]
  m <- merge(s1[, .(arm, t_half, power, mean_beta)],
             old[, .(arm, t_half, power_old = power, beta_old = mean_beta, mcse_old = mcse)],
             by = c('arm', 't_half'))
  m[, mcse_new := sqrt(power * (1 - power) / reps)]
  m[, z := (power - power_old) / sqrt(mcse_new^2 + mcse_old^2)]
  fwrite(m, file.path(out_dir, sprintf('item1-vs-old-table-reps%d.csv', reps)))
  print(m, digits = 3)
  big <- CJ(arm = 'A', design = 'Hybrid', c.bm = 0.25, t_half = 0.1)
  big[, seed := 20261301L]
  reps_save <- reps; reps <- 4000L
  s4 <- run(big)
  reps <- reps_save
  fwrite(s4, file.path(out_dir, 'item1-constant-th0.1-reps4000.csv'))
  cat('Constant rule, 0.1 week, 4,000 replicates: power', s4$power, '\n')
}

if ('3' %in% ITEMS) {
  c3 <- CJ(arm = c('A', 'G'), design = 'Hybrid', c.bm = 0.25, t_half = 1)
  c3[, seed := 20261401L + .I]
  reps <- 4000L
  s3 <- run(c3)
  fwrite(s3, file.path(out_dir, 'item1-th1-reps4000.csv'))
  s3[, mcse := sqrt(power * (1 - power) / reps)]
  print(s3[, .(arm, t_half, power, mcse, mean_beta)], digits = 3)
}
