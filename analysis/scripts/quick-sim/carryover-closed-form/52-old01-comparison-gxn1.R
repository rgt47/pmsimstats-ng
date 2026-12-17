## Monte Carlo comparison with the results of the old paper 01, on gxn1
## (replaces 40-old01-comparison.R). Data come from gxn1's draws and the
## published model (lmerTest::lmer, Sx ~ bm + Db + t + bm * Db + (1 | ptID),
## baseline as a t = 0 row, Satterthwaite p).
##
## Item 2: the cell grid and seeds of 04-power-simulation.R (Hybrid, c_bm in
##   {0.25, 0.3, 0.6}, arms A to E, half-lives 0 to 1 week, recursive
##   carryover as in the stored files), compared with
##   hendrickson-problems/power-sim/power-summary-reps500.csv.
## Item 1: Hendrickson's code as published (arm A, constant coupling rule)
##   against the decaying rule (arm G), Hybrid, N = 70, c_bm = 0.25,
##   half-lives 0, 0.1, 0.2, 1, compared with graded-patch/
##   graded-patch-reps500.csv, plus 4,000 replicates at 0.1 week for arm A.
## Item 3: arms A and G at 1 week, 4,000 replicates.
## Draws use a different random-number stream from the stored runs, so
## agreement is statistical, not exact. Cells above the coupling ceiling are
## refused by gxn1 and skipped.
##
## Run from the repository root (gxn1 installed):
##   Rscript analysis/scripts/quick-sim/carryover-closed-form/52-old01-comparison-gxn1.R \
##     [--reps R] [--cores K] [--items 123] [--out-dir DIR]
suppressMessages({library(data.table); library(gxn1)})
args <- commandArgs(trailingOnly = TRUE)
opt <- function(k, d) if (k %in% args) args[which(args == k) + 1] else d
reps <- as.integer(opt('--reps', 500L))
CORES <- as.integer(opt('--cores', 8L))
ITEMS <- strsplit(opt('--items', '12'), '')[[1]]
out_dir <- opt('--out-dir', 'analysis/data/quick-sim/carryover-closed-form/old01-comparison-gxn1')
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
N_TOTAL <- 70L
hp <- 'analysis/data/quick-sim/hendrickson-problems/'
pub <- analysis('published')

spec_of <- function(arm, cbm) {
  if (arm == 'G') spec_construct('CS', 'graded', cbm, 'recursive')
  else spec_arm(arm, cbm, carryover = 'recursive')
}
des_of <- function(name) design_example(name)
run <- function(cells, reps) {
  cells <- as.data.table(cells)
  cells[, id := .I]
  cells[, feasible := mapply(function(a, d, cb, th) cb < feasibility_bound(spec_of(a, cb), des_of(d), th),
                             arm, design, c.bm, t_half)]
  todo <- cells[feasible == TRUE]
  res <- simulate_grid(as.data.frame(todo), function(cell) list(
    spec = spec_of(cell$arm, cell$c.bm), design = des_of(cell$design), analysis = pub,
    n = N_TOTAL, t_half = cell$t_half, reps = reps, seed = cell$seed), workers = CORES)$summary
  merge(cells[, .(arm, design, c.bm, t_half, seed, feasible)],
        as.data.table(res)[, .(arm, design, c.bm, t_half, power, mean_beta, emp_sd, mean_se, fits, errors)],
        by = c('arm', 'design', 'c.bm', 't_half'), all.x = TRUE)
}

if ('2' %in% ITEMS) {
  grid <- CJ(arm = LETTERS[1:6], design = c('CO', 'Hybrid', 'OL+BDC'),
             c.bm = c(0, 0.25, 0.3, 0.6), t_half = c(0, 0.1, 0.2, 0.5, 1))
  grid[, seed := 20261001L + .I]
  cells <- grid[arm %in% LETTERS[1:5] & design == 'Hybrid' & c.bm %in% c(0.25, 0.3, 0.6)]
  cat('Item 2:', nrow(cells), 'cells, reps', reps, '\n')
  s2 <- run(cells, reps)
  fwrite(s2, file.path(out_dir, sprintf('item2-hybrid-reps%d.csv', reps)))
  old <- fread(paste0(hp, 'power-sim/power-summary-reps500.csv'))
  m <- merge(s2[, .(arm, design, c.bm, t_half, feasible, power, mean_beta)],
             old[, .(arm, design, c.bm, t_half, power_old = power, mean_beta_old = mean_beta)],
             by = c('arm', 'design', 'c.bm', 't_half'))
  m[, `:=`(d_power = power - power_old, d_beta = mean_beta - mean_beta_old)]
  m[, z := d_power / sqrt((power * (1 - power) + power_old * (1 - power_old)) / reps)]
  fwrite(m, file.path(out_dir, sprintf('item2-vs-stored-reps%d.csv', reps)))
  cat('Item 2 vs stored: cells', nrow(m), '; feasible', sum(m$feasible),
      '; max |d power|', max(abs(m$d_power), na.rm = TRUE),
      '; max |z power|', max(abs(m$z), na.rm = TRUE), '; mean z', mean(m$z, na.rm = TRUE), '\n')
}

if ('1' %in% ITEMS) {
  c1 <- CJ(arm = c('A', 'G'), design = 'Hybrid', c.bm = 0.25, t_half = c(0, 0.1, 0.2, 1))
  c1[, seed := 20261201L + .I]
  cat('Item 1:', nrow(c1), 'cells, reps', reps, '\n')
  s1 <- run(c1, reps)
  fwrite(s1, file.path(out_dir, sprintf('item1-patch-reps%d.csv', reps)))
  old <- fread(paste0(hp, 'graded-patch/graded-patch-reps500.csv'))
  old[, arm := ifelse(version == 'published', 'A', 'G')]
  m <- merge(s1[, .(arm, t_half, power, mean_beta)],
             old[, .(arm, t_half, power_old = power, beta_old = mean_beta, mcse_old = mcse)],
             by = c('arm', 't_half'))
  m[, mcse_new := sqrt(power * (1 - power) / reps)]
  m[, z := (power - power_old) / sqrt(mcse_new^2 + mcse_old^2)]
  fwrite(m, file.path(out_dir, sprintf('item1-vs-old-table-reps%d.csv', reps)))
  print(m, digits = 3)
  big <- data.table(arm = 'A', design = 'Hybrid', c.bm = 0.25, t_half = 0.1, seed = 20261301L)
  s4 <- run(big, 4000L)
  fwrite(s4, file.path(out_dir, 'item1-constant-th0.1-reps4000.csv'))
  cat('Constant rule, 0.1 week, 4,000 replicates: power', s4$power, '\n')
}

if ('3' %in% ITEMS) {
  c3 <- CJ(arm = c('A', 'G'), design = 'Hybrid', c.bm = 0.25, t_half = 1)
  c3[, seed := 20261401L + .I]
  s3 <- run(c3, 4000L)
  fwrite(s3, file.path(out_dir, 'item1-th1-reps4000.csv'))
  s3[, mcse := sqrt(power * (1 - power) / 4000)]
  print(s3[, .(arm, t_half, power, mcse, mean_beta)], digits = 3)
}
