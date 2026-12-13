suppressMessages(library(data.table))
pw <- fread('analysis/data/whitepaper-checks/d07/out/power-cells.csv')
sel <- pw[!grepl('^prog', label) & cbm > 0 & analysis %in% c('S','F1')]
w <- dcast(sel, label + cbm ~ analysis, value.var = c('raw_rec','raw_15','raw_2','adj_rec','adj_15','adj_2'))
cat('n cells', nrow(w), '\n')
for (r in c('raw_rec','raw_15','raw_2','adj_rec','adj_15','adj_2'))
  cat(r, 'mean ratio', round(mean(w[[paste0(r,'_F1')]]/w[[paste0(r,'_S')]]),3),
      ' median', round(median(w[[paste0(r,'_F1')]]/w[[paste0(r,'_S')]]),3),
      ' min', round(min(w[[paste0(r,'_F1')]]/w[[paste0(r,'_S')]]),3),
      ' max', round(max(w[[paste0(r,'_F1')]]/w[[paste0(r,'_S')]]),3), '\n')
## raw at AR(1) base cell
b <- pw[label=='curve-C07' & cbm==0.3 & analysis %in% c('S','F1')]
print(b[, .(analysis, raw_rec, raw_15, raw_2)])
for (r in c('raw_rec','raw_15','raw_2')) cat(r, round(b[analysis=='F1'][[r]]/b[analysis=='S'][[r]],3), '\n')
## null cell 2 F1, S
nc <- fread('analysis/data/whitepaper-checks/d07/out/null-cells.csv'); print(nc[cell==2 & analysis %in% c('S','F1')])
## T4 and T3 raw ratio
d <- fread('analysis/data/quick-sim/carryover-closed-form/strawman-stress/summary-full-anchored-fixed-ha0.5.csv')
x <- d[hyp=='alt' & !grepl('^prog', label) & cbm>0 & analysis %in% c('S','F1'), .(cell,label,cbm,analysis,reject)]
ww <- dcast(x, cell+label+cbm ~ analysis, value.var='reject')
cat('T4 cells', nrow(ww), 'mean raw ratio', round(mean(ww$F1/ww$S),3), '\n')
e <- fread('analysis/data/quick-sim/carryover-closed-form/strawman-stress/summary-full-extra4-anchored.csv')
x <- e[hyp=='alt' & !grepl('^prog', label) & cbm>0 & analysis %in% c('S','F1'), .(cell,label,cbm,analysis,reject)]
ww <- dcast(x, cell+label+cbm ~ analysis, value.var='reject')
cat('T3 cells', nrow(ww), 'mean raw ratio', round(mean(ww$F1/ww$S),3), '\n')
print(e[cell==6 & analysis %in% c('S','F1'), .(analysis, reject, fits, mcse)])
