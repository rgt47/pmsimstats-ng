suppressMessages(library(data.table))
root <- 'analysis/data/quick-sim/carryover-closed-form'
out <- 'analysis/data/whitepaper-checks/d07/out'
dir.create(out, showWarnings = FALSE, recursive = TRUE)
ds <- file.path(root, 'strawman-stress')
dn <- file.path(root, 'strawman-stress-th02')

load_rep <- function(d, tag) {
  main <- readRDS(file.path(d, paste0('replicates-full', tag, '.rds')))
  e1 <- readRDS(file.path(d, paste0('replicates-full-extra', tag, '.rds')))
  e2 <- readRDS(file.path(d, paste0('replicates-full-extra2', tag, '.rds')))
  rbind(main, e1[analysis != 'S'], e2[analysis != 'S'], fill = TRUE)
}
rec <- load_rep(ds, '')
a15 <- load_rep(ds, '-anchored')
th2 <- load_rep(dn, '-anchored')
for (nm in c('rec', 'a15', 'th2')) {
  x <- get(nm)
  cat(nm, 'rows', nrow(x), 'analyses', length(unique(x$analysis)), '\n')
}

## pairing check: analyses that do not depend on the fixed half-life
key <- c('cell', 'rep', 'analysis')
m <- merge(a15[, .(cell, rep, analysis, est15 = est, p15 = p, h15 = h)],
           th2[, .(cell, rep, analysis, est2 = est, p2 = p, h2 = h)], by = key)
pair <- m[, .(n = .N,
              same_est = mean(abs(est15 - est2) < 1e-12 | (is.na(est15) & is.na(est2)), na.rm = TRUE),
              same_p = mean(abs(p15 - p2) < 1e-12 | (is.na(p15) & is.na(p2)), na.rm = TRUE)),
          by = analysis]
print(pair)
fwrite(pair, file.path(out, 'pairing.csv'))
print(m[analysis %in% c('S', 'F1', 'G1'), .(h15 = unique(h15), h2 = unique(h2)), by = analysis])

## size
null_rate <- function(x) {
  x[hyp == 'null', .(rate = sum(!is.na(p) & p < 0.05) / unique(reps), n = unique(reps)),
    by = .(cell, label, analysis)]
}
nonprog <- function(l) !grepl('^prog', l)
pooled <- function(x) {
  r <- x[hyp == 'null' & nonprog(label),
         .(rej = sum(!is.na(p) & p < 0.05), n = .N), by = analysis]
  r[, `:=`(pooled = rej / n, mcse = sqrt((rej / n) * (1 - rej / n) / n))]
  r
}
p_rec <- pooled(rec); p_a15 <- pooled(a15); p_th2 <- pooled(th2)
ps <- Reduce(function(x, y) merge(x, y, by = 'analysis'),
  list(p_rec[, .(analysis, pooled_rec = pooled, n_rec = n)],
       p_a15[, .(analysis, pooled_a15 = pooled, n_a15 = n)],
       p_th2[, .(analysis, pooled_th2 = pooled, mcse_th2 = mcse, n_th2 = n)]))
print(ps[order(analysis)], digits = 4)
fwrite(ps, file.path(out, 'pooled-size.csv'))

## discordant counts for the paired pooled difference
dd <- m[, .(cell, rep, analysis, p15, p2)]
cellinfo <- unique(th2[, .(cell, label, cbm, hyp)])
dd <- merge(dd, cellinfo, by = 'cell')
dd <- dd[hyp == 'null' & nonprog(label)]
dd[, `:=`(r15 = !is.na(p15) & p15 < 0.05, r2 = !is.na(p2) & p2 < 0.05)]
pd <- dd[, .(b = sum(r15 & !r2), c = sum(!r15 & r2), n = .N), by = analysis]
pd[, `:=`(diff = (c - b) / n, se_diff = sqrt(b + c - (c - b)^2 / n) / n)]
print(pd[order(analysis)], digits = 3)
fwrite(pd, file.path(out, 'pooled-paired-diff.csv'))

## cell by cell null rates
nr15 <- null_rate(a15); nr2 <- null_rate(th2); nrrec <- null_rate(rec)
cc <- merge(nr15[, .(cell, label, analysis, r15 = rate)],
            nr2[, .(cell, analysis, r2 = rate)], by = c('cell', 'analysis'))
cc <- merge(cc, nrrec[, .(cell, analysis, rrec = rate)], by = c('cell', 'analysis'))
fwrite(cc, file.path(out, 'null-cells.csv'))
wide <- function(an) {
  z <- cc[analysis == an][order(cell)]
  z[, .(cell, label, rrec, r15, r2)]
}
for (an in c('S', 'F1', 'G1', 'G2', 'ES')) {
  cat('\nNull cells,', an, '\n')
  print(wide(an))
}
## cells outside the 0.075 cap in rerun, any analysis
cap <- cc[r2 > 0.075]
cat('\nNull cells above 0.075 in rerun\n'); print(cap)
cap15 <- cc[r15 > 0.075]
cat('\nNull cells above 0.075 in job 15\n'); print(cap15)

## power from decision files
rd <- function(d, f) fread(file.path(d, f))
pw_rec <- rd(ds, 'decision-power-ds-nosym-all14.csv')
pw15 <- rd(ds, 'decision-power-ds-nosym-all14-anchored.csv')
pw2 <- rd(dn, 'decision-power-ds-nosym-all14-anchored.csv')
setnames(pw_rec, c('power', 'power_adj'), c('raw_rec', 'adj_rec'))
setnames(pw15, c('power', 'power_adj'), c('raw_15', 'adj_15'))
setnames(pw2, c('power', 'power_adj', 'mcse'), c('raw_2', 'adj_2', 'mcse_2'))
pw <- merge(merge(pw_rec[, .(label, cbm, analysis, raw_rec, adj_rec)],
                  pw15[, .(label, cbm, analysis, raw_15, adj_15)],
                  by = c('label', 'cbm', 'analysis')),
            pw2[, .(label, cbm, analysis, raw_2, adj_2, mcse_2)],
            by = c('label', 'cbm', 'analysis'))
fwrite(pw, file.path(out, 'power-cells.csv'))
cat('\nPower cells rows', nrow(pw), '\n')
cat('\nlabels\n'); print(unique(pw[, .(label, cbm)])[order(label, cbm)], nrows = 100)

## F1/S ratio over non-prognostic alternative cells with cbm > 0
sel <- pw[!grepl('^prog', label) & cbm > 0]
rat <- sel[analysis %in% c('S', 'F1', 'G1', 'G2', 'ES')]
rw <- dcast(rat, label + cbm ~ analysis, value.var = c('adj_rec', 'adj_15', 'adj_2'))
cat('\nncells', nrow(rw), '\n')
ratios <- function(num, den) {
  data.table(
    rec = mean(rw[[paste0('adj_rec_', num)]] / rw[[paste0('adj_rec_', den)]]),
    a15 = mean(rw[[paste0('adj_15_', num)]] / rw[[paste0('adj_15_', den)]]),
    th2 = mean(rw[[paste0('adj_2_', num)]] / rw[[paste0('adj_2_', den)]]),
    min_rec = min(rw[[paste0('adj_rec_', num)]] / rw[[paste0('adj_rec_', den)]]),
    min_15 = min(rw[[paste0('adj_15_', num)]] / rw[[paste0('adj_15_', den)]]),
    min_2 = min(rw[[paste0('adj_2_', num)]] / rw[[paste0('adj_2_', den)]]))
}
cat('\nMean ratio F1/S of size-adjusted power, 20 cells (rec, job15, th02)\n')
print(ratios('F1', 'S'), digits = 3)
cat('\nMean ratio G1/S, G2/S, ES/S\n')
print(rbind(G1 = ratios('G1', 'S'), G2 = ratios('G2', 'S'), ES = ratios('ES', 'S')), digits = 3)
## pooled-power ratio too
sums <- sel[analysis %in% c('S', 'F1'), .(rec = mean(adj_rec), a15 = mean(adj_15), th2 = mean(adj_2)),
            by = analysis]
print(sums, digits = 3)
fwrite(rw, file.path(out, 'ratio-cells.csv'))

## per cell F1/S ratios
rw[, `:=`(rF1S_rec = adj_rec_F1 / adj_rec_S, rF1S_15 = adj_15_F1 / adj_15_S,
          rF1S_2 = adj_2_F1 / adj_2_S)]
print(rw[order(label, cbm), .(label, cbm, S_rec = adj_rec_S, F1_rec = adj_rec_F1,
                              S_15 = adj_15_S, F1_15 = adj_15_F1,
                              S_2 = adj_2_S, F1_2 = adj_2_F1,
                              rF1S_rec, rF1S_15, rF1S_2)], digits = 3, nrows = 50)
cat('\nAR(1) reference cell\n')
print(pw[label == 'curve-C07' & cbm == 0.3][order(analysis)], digits = 3)
cat('\nCS reference cell\n')
print(pw[label == 'curve-CS' & cbm == 0.25][order(analysis)], digits = 3)
