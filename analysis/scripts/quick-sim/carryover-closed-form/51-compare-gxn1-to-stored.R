## Compares the output of 50-matrix-cells-gxn1.R with the stored matrix-cells
## files. Closed-form files must agree to a tolerance; Monte Carlo files are
## compared statistically (different random-number streams).
##
## Run from the repository root:
##   Rscript analysis/scripts/quick-sim/carryover-closed-form/51-compare-gxn1-to-stored.R \
##     [--new-dir DIR] [--tol 1e-9]
suppressMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
opt <- function(k, d) if (k %in% args) args[which(args == k) + 1] else d
old_dir <- 'analysis/data/quick-sim/carryover-closed-form/matrix-cells'
new_dir <- opt('--new-dir', 'analysis/data/quick-sim/carryover-closed-form/matrix-cells-gxn1')
tol <- as.numeric(opt('--tol', 1e-9))
files <- list(
  'int-closed-form.csv' = c('design', 'construct', 'rule', 't_half', 'variant', 'c.bm'),
  'int-targets.csv' = c('design', 'construct', 'rule', 't_half', 'variant', 'c.bm'),
  'te-closed-form.csv' = c('design', 'construct', 't_half', 'carryover', 'scenario'),
  'planning-n80-illustration.csv' = c('design', 'construct', 'rule', 't_half', 'c.bm'),
  'int-power-grid-n-halflife.csv' = c('rule', 't_half', 'cbm', 'N_tot'))
ok <- TRUE
for (f in names(files)) {
  a <- fread(file.path(old_dir, f)); b <- fread(file.path(new_dir, f))
  k <- files[[f]]
  setkeyv(a, k); setkeyv(b, k)
  same_keys <- nrow(a) == nrow(b) && all(a[, ..k] == b[, ..k])
  num <- setdiff(names(a), k)
  worst <- vapply(num, function(cn) {
    x <- a[[cn]]; y <- b[[cn]]
    if (is.numeric(x) && is.numeric(y)) {
      d <- ifelse(is.na(x) | is.na(y), as.numeric(xor(is.na(x), is.na(y))),
                  ifelse(is.infinite(x) | is.infinite(y), as.numeric(x != y), abs(x - y)))
      max(d)
    } else as.numeric(!identical(as.character(x), as.character(y)))
  }, 0)
  pass <- same_keys && all(worst <= tol)
  ok <- ok && pass
  cat(sprintf('%-34s rows %d/%d keys %s  worst %.2e (%s)  %s\n', f, nrow(a), nrow(b),
              same_keys, max(worst), names(which.max(worst)), if (pass) 'PASS' else 'FAIL'))
}
mcs <- list('int-monte-carlo.csv' = c('design', 'construct', 'rule', 'c.bm', 't_half', 'variant'),
            'te-monte-carlo.csv' = c('design', 'construct', 't_half', 'carryover', 'scenario'))
for (f in names(mcs)) {
  if (!file.exists(file.path(new_dir, f))) next
  a <- fread(file.path(old_dir, f)); b <- fread(file.path(new_dir, f))
  m <- merge(a, b, by = mcs[[f]], suffixes = c('_old', '_new'))
  mean_col <- grep('^mc_(mean|estimate)_old$', names(m), value = TRUE)
  mc_reps <- as.integer(sub('mc_reps ', '', grep('^mc_reps', readLines(file.path(new_dir, 'run-info.txt')), value = TRUE)))
  sd_old <- m[['mc_sd_old']]
  z <- (m[[mean_col]] - m[[sub('_old', '_new', mean_col)]]) / sqrt(2 * sd_old^2 / mc_reps)
  pw <- (m$mc_power_old - m$mc_power_new) /
    sqrt(2 * pmax(m$mc_power_old * (1 - m$mc_power_old), 1e-4) / mc_reps)
  cat(sprintf('%-34s cells %d  max |z mean| %.2f  max |z power| %.2f  mean z %.2f / %.2f\n',
              f, nrow(m), max(abs(z), na.rm = TRUE), max(abs(pw)), mean(z, na.rm = TRUE), mean(pw)))
}
if (!ok) quit(status = 1)
