## Imports the two block-dependent dropout studies run in gxn1 (script 08 of
## the gxn1 repository, 500 trials per cell, A0b to A4b) for paper 02.
## Mechanisms: 'responders_off' (responders leave in placebo blocks) and
## 'nonresponders_on' (non-responders leave in drug blocks).
## Usage (repository root): Rscript analysis/scripts/carryover-sensitivity/83-import-gxn1-block-dropout.R
gx <- '/Users/zenn/prj/sfw/20-gxn1/gxn1/analysis/tables'
out <- 'analysis/data/carryover-sensitivity/published/extensions-baseline'
files <- c(responders_off = 'missing-responders-off.csv',
           nonresponders_on = 'missing-nonresponders-on.csv')
d <- do.call(rbind, lapply(names(files), function(m) {
  x <- read.csv(file.path(gx, files[[m]]))
  stopifnot(nrow(x) == 60L, all(x$reps == 500L), all(x$conv >= 0.99),
            setequal(x$analysis, paste0('A', 0:4, 'b')))
  data.frame(mechanism = m, x[, c('rate', 'c_bm', 'N', 'analysis', 'reps',
                                   'n_ok', 'conv', 'rejection', 'mcse',
                                   'miss_series')])
}))
stopifnot(nrow(d) == 120L)
write.csv(d, file.path(out, 'gxn1-block-dropout.csv'), row.names = FALSE)
cat('wrote', nrow(d), 'rows to', file.path(out, 'gxn1-block-dropout.csv'), '\n')
