suppressMessages(library(data.table))
root <- 'analysis/data/quick-sim/carryover-closed-form'
load_rep <- function(d, tag) {
  main <- readRDS(file.path(d, paste0('replicates-full', tag, '.rds')))
  e1 <- readRDS(file.path(d, paste0('replicates-full-extra', tag, '.rds')))
  e2 <- readRDS(file.path(d, paste0('replicates-full-extra2', tag, '.rds')))
  rbind(main, e1[analysis != 'S'], e2[analysis != 'S'], fill = TRUE)
}
runs <- list(rec = load_rep(file.path(root, 'strawman-stress'), ''),
             a15 = load_rep(file.path(root, 'strawman-stress'), '-anchored'),
             th2 = load_rep(file.path(root, 'strawman-stress-th02'), '-anchored'))
prog <- c('prog-TV-const', 'prog-TV-grow', 'prog-PB', 'prog-BL')
pairs <- list(c('F1', 'S'), c('F1', 'DS'), c('ES', 'S'), c('C1', 'S'),
              c('G1', 'F1'), c('G2', 'F1'), c('G1', 'G2'))
res <- list()
for (nm in names(runs)) {
  x <- copy(runs[[nm]])
  x[, p1 := fifelse(is.na(p), 1, p)]
  crit <- x[hyp == 'null', .(crit = quantile(p1, 0.05)), by = .(label, analysis)]
  alt <- merge(x[hyp == 'alt' & !label %in% prog], crit, by = c('label', 'analysis'))
  alt[, rej_adj := p1 < crit]
  ncell <- uniqueN(alt[, .(label, cbm)])
  for (pr in pairs) {
    a <- pr[1]; b <- pr[2]
    w <- dcast(alt[analysis %in% c(a, b)], label + cbm + rep ~ analysis, value.var = 'rej_adj')
    m <- w[, .(n10 = sum(get(a) & !get(b)), n01 = sum(!get(a) & get(b))), by = .(label, cbm)]
    m[, p := mapply(function(u, v) if (u + v == 0) 1 else binom.test(u, u + v)$p.value, n10, n01)]
    res[[length(res) + 1]] <- data.table(run = nm, a = a, b = b, cells = ncell,
      a_lower = m[p < 0.05 & n10 < n01, .N], a_higher = m[p < 0.05 & n10 > n01, .N])
  }
}
res <- rbindlist(res)
print(res)
dir.create('analysis/data/whitepaper-checks/d07/out', showWarnings = FALSE,
  recursive = TRUE)
fwrite(res, 'analysis/data/whitepaper-checks/d07/out/mcnemar.csv')
