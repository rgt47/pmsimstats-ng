suppressMessages(library(data.table))
root <- 'analysis/data/quick-sim/carryover-closed-form'
pw <- fread('analysis/data/whitepaper-checks/d07/out/power-cells.csv')
sel <- pw[!grepl('^prog', label)]
sel[, d := adj_2 - adj_15]
sel[, dr := raw_2 - raw_15]
for (a in c('S','F1','G1','G2','ES','C1','C2','F2','A','EA')) {
  z <- sel[analysis == a]
  i <- which.max(abs(z$d)); j <- which.max(abs(z$dr))
  cat(a, 'max |adj diff|', round(z$d[i],3), z[i, label], z[i, cbm], ' mean adj diff', round(mean(z$d),4), ' max|raw diff|', round(z$dr[j],3), z[j,label], z[j,cbm], 'mean raw diff', round(mean(z$dr),4), '\n')
}
## highest power among six in each stress cell (T5)
six <- pw[analysis %in% c('S','F1','G1','G2','ES','C1')]
mx <- six[, .(top = analysis[which.max(adj_2)], v = max(adj_2)), by = .(label, cbm)]
print(mx[, .N, by = top])
print(mx[top != 'C1'])
## paired diffs in prog null cells
load_rep <- function(d, tag) {
  main <- readRDS(file.path(d, paste0('replicates-full', tag, '.rds')))
  e1 <- readRDS(file.path(d, paste0('replicates-full-extra', tag, '.rds')))
  rbind(main, e1[analysis != 'S'], fill = TRUE)
}
a <- load_rep(file.path(root,'strawman-stress'), '-anchored'); b <- load_rep(file.path(root,'strawman-stress-th02'), '-anchored')
m <- merge(a[hyp=='null' & grepl('^prog', label), .(cell,label,rep,analysis,p15=p)], b[hyp=='null' & grepl('^prog', label), .(cell,rep,analysis,p2=p)], by=c('cell','rep','analysis'))
m[, `:=`(r15 = !is.na(p15) & p15<0.05, r2 = !is.na(p2) & p2<0.05)]
res <- m[, .(b = sum(r15 & !r2), c = sum(!r15 & r2), n=.N), by=.(label, analysis)]
res[, `:=`(diff=(c-b)/n, se=sqrt(b+c-(c-b)^2/n)/n)]
res[, z := diff/se]
print(res[analysis %in% c('A','C1','C2','S','F2') & label %in% c('prog-TV-const','prog-PB','prog-TV-grow')][order(label, analysis)], digits=3)
