## Compares the output of 53-e9-closed-form-gxn1.R with the stored files of
## 01-e9-closed-form.R: closed-form files to a tolerance, the Monte Carlo
## validation statistically.
##
## Run from the repository root:
##   Rscript analysis/scripts/quick-sim/carryover-closed-form/55-compare-e9-gxn1-to-stored.R \
##     [--new-dir DIR] [--tol 1e-9]
suppressMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
opt <- function(k, d) if (k %in% args) args[which(args == k) + 1] else d
old_dir <- 'analysis/data/quick-sim/carryover-closed-form'
new_dir <- opt('--new-dir', file.path(old_dir, 'e9-gxn1'))
tol <- as.numeric(opt('--tol', 1e-9))
files <- list(
  'e9-per-path.csv' = c('design', 'construct', 'rule', 't_half', 'variant', 'path'),
  'e9-closed-form-curves-designs.csv' = c('design', 'construct', 'rule', 'variant', 't_half'),
  'e9-closed-form-curves.csv' = c('design', 'construct', 'rule', 'variant', 't_half'),
  'e9-power-vs-gap.csv' = c('gap', 'variant'),
  'e9-power-heatmap.csv' = c('rule', 'variant', 'c.bm', 't_half'),
  'e9-ceilings-designs.csv' = c('design', 'construct', 'rule', 't_half'),
  'e9-factorization.csv' = c('design', 'construct', 'variant', 'path'),
  'e9-vs-lmer.csv' = c('design', 'rule', 't_half'))
ok <- TRUE
for (f in names(files)) {
  a <- fread(file.path(old_dir, f)); b <- fread(file.path(new_dir, f))
  k <- files[[f]]
  for (d in list(a, b)) d[, (intersect(k, 't_half')) := lapply(.SD, round, 10), .SDcols = intersect(k, 't_half')]
  setkeyv(a, k); setkeyv(b, k)
  same_keys <- nrow(a) == nrow(b) && all(a[, ..k] == b[, ..k])
  num <- intersect(setdiff(names(a), k), names(b))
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
  cat(sprintf('%-36s rows %d/%d keys %s  worst %.2e (%s)  %s\n', f, nrow(a), nrow(b),
              same_keys, max(worst), names(which.max(worst)), if (pass) 'PASS' else 'FAIL'))
}
f <- 'e9-closed-form-vs-mc.csv'
a <- fread(file.path(old_dir, f)); b <- fread(file.path(new_dir, f))
k <- c('design', 'construct', 'rule', 'c.bm', 't_half', 'variant')
a[, t_half := round(t_half, 10)]; b[, t_half := round(t_half, 10)]
cf <- merge(a, b, by = k, suffixes = c('_old', '_new'))
cat(sprintf('%-36s cells old %d, new %d, common %d; closed-form columns worst %.2e\n', f,
            nrow(a), nrow(b), nrow(cf),
            max(abs(cf$power_old - cf$power_new), abs(cf$mean_old - cf$mean_new))))
if (any(!is.na(b$mc_power))) {
  mc_reps <- as.integer(sub('mc_reps ', '', grep('^mc_reps', readLines(file.path(new_dir, 'run-info.txt')), value = TRUE)))
  z <- (cf$mc_mean_old - cf$mc_mean_new) / sqrt(2 * cf$mc_sd_old^2 / mc_reps)
  zp <- (cf$mc_power_old - cf$mc_power_new) /
    sqrt(2 * pmax(cf$power_old * (1 - cf$power_old), 1e-4) / mc_reps)
  cat(sprintf('  new Monte Carlo against stored Monte Carlo: max |z mean| %.2f, max |z power| %.2f, mean z %.2f / %.2f\n',
              max(abs(z), na.rm = TRUE), max(abs(zp)), mean(z, na.rm = TRUE), mean(zp)))
  cat(sprintf('  new Monte Carlo against the closed form: max |z power| %.2f, mean %.2f, beyond 2: %d of %d\n',
              max(abs(b$power_z)), mean(b$power_z), sum(abs(b$power_z) > 2), nrow(b)))
}
if (!ok) quit(status = 1)
