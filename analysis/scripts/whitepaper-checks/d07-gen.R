suppressMessages(library(data.table))
base <- 'analysis/data/whitepaper-checks/d07'
out <- file.path(base, 'out'); td <- file.path(base, 'tables')
dir.create(td, showWarnings = FALSE, recursive = TRUE)
root <- 'analysis/data/quick-sim/carryover-closed-form'
f3 <- function(x) formatC(x, format = 'f', digits = 3)
f4 <- function(x) formatC(x, format = 'f', digits = 4)
w <- function(name, lines) writeLines(lines, file.path(td, paste0(name, '.md')))
row <- function(...) paste0('| ', paste(c(...), collapse = ' | '), ' |')
ord <- c('S','DS','C1','C2','F1','F1A','G1','G2','F2','ES','EA','A','DA','R')
yn <- function(x) ifelse(x, 'yes', 'no')

nc <- fread(file.path(out, 'null-cells.csv'))
pw <- fread(file.path(out, 'power-cells.csv'))
ps <- fread(file.path(out, 'pooled-size.csv'))
pd <- fread(file.path(out, 'pooled-paired-diff.csv'))
sr <- fread(file.path(root, 'strawman-stress/decision-screen-ds-nosym-all14.csv'))
sa <- fread(file.path(root, 'strawman-stress/decision-screen-ds-nosym-all14-anchored.csv'))
st <- fread(file.path(root, 'strawman-stress-th02/decision-screen-ds-nosym-all14-anchored.csv'))

## pooled
ps2 <- merge(ps, pd[, .(analysis, diff, se_diff)], by = 'analysis')
L <- character()
for (a in ord) {
  z <- ps2[analysis == a]
  L <- c(L, row(a, f4(z$pooled_rec), f4(z$pooled_a15), f4(z$pooled_th2), f4(z$mcse_th2),
    sprintf('%+.4f (%.4f)', z$diff, z$se_diff),
    paste(yn(sr[analysis == a]$nominal), yn(sa[analysis == a]$nominal), yn(st[analysis == a]$nominal), sep = ' / ')))
}
w('pooled', L)

## null cells S, F1
cells <- unique(nc[, .(cell, label)])[order(cell)]
L <- character()
for (i in seq_len(nrow(cells))) {
  cl <- cells$cell[i]
  s <- nc[cell == cl & analysis == 'S']; f <- nc[cell == cl & analysis == 'F1']
  L <- c(L, row(cells$label[i], f3(s$rrec), f3(s$r15), f3(s$r2), f3(f$rrec), f3(f$r15), f3(f$r2)))
}
w('null_sf1', L)
L <- character()
for (i in seq_len(nrow(cells))) {
  cl <- cells$cell[i]
  g <- function(a) nc[cell == cl & analysis == a]
  L <- c(L, row(cells$label[i], f3(g('G1')$r15), f3(g('G1')$r2), f3(g('G2')$r15), f3(g('G2')$r2),
      f3(g('ES')$r15), f3(g('ES')$r2)))
}
w('null_g1g2es', L)

## prognostic
g3 <- function(d, v, a) f3(d[analysis == a][[v]])
L <- character()
for (a in ord) {
  L <- c(L, row(a,
    paste(g3(sr, 'prog-TV-const', a), g3(sa, 'prog-TV-const', a), g3(st, 'prog-TV-const', a), sep = ' / '),
    paste(g3(sr, 'prog-TV-grow', a), g3(sa, 'prog-TV-grow', a), g3(st, 'prog-TV-grow', a), sep = ' / '),
    paste(g3(sr, 'prog-PB', a), g3(sa, 'prog-PB', a), g3(st, 'prog-PB', a), sep = ' / '),
    paste(g3(sr, 'prog-BL', a), g3(sa, 'prog-BL', a), g3(st, 'prog-BL', a), sep = ' / '),
    paste(yn(sr[analysis == a]$prog_flag), yn(sa[analysis == a]$prog_flag), yn(st[analysis == a]$prog_flag), sep = ' / ')))
}
w('prog', L)
L <- character()
for (a in ord) {
  gg <- function(d) sprintf('%s (%s)', f3(d[analysis == a]$max_cell), d[analysis == a]$worst)
  L <- c(L, row(a, gg(sr), gg(sa), gg(st)))
}
w('maxcell', L)

## alt cells
cl <- unique(pw[, .(label, cbm)])
cl[, o := ifelse(grepl('^curve-C07', label), 1, ifelse(grepl('^curve-CS', label), 2,
                 ifelse(grepl('^prog', label), 4, 3)))]
cl <- cl[order(o, label, cbm)]
L <- character(); L2 <- character()
for (i in seq_len(nrow(cl))) {
  g <- function(a) pw[label == cl$label[i] & cbm == cl$cbm[i] & analysis == a]
  nm <- sprintf('%s, %.3f', cl$label[i], cl$cbm[i])
  L <- c(L, row(nm, f3(g('S')$adj_rec), f3(g('S')$adj_15), f3(g('S')$adj_2),
      f3(g('F1')$adj_rec), f3(g('F1')$adj_15), f3(g('F1')$adj_2)))
  L2 <- c(L2, row(nm, f3(g('G1')$adj_15), f3(g('G1')$adj_2), f3(g('G2')$adj_15), f3(g('G2')$adj_2),
      f3(g('ES')$adj_15), f3(g('ES')$adj_2), f3(g('C1')$adj_15), f3(g('C1')$adj_2)))
}
w('alt_sf1', L); w('alt_g1g2es', L2)

## maximin
mm <- function(d, f) fread(file.path(root, d, f))
mr <- mm('strawman-stress', 'decision-maximin-ds-nosym-all14.csv')
ma <- mm('strawman-stress', 'decision-maximin-ds-nosym-all14-anchored.csv')
mt <- mm('strawman-stress-th02', 'decision-maximin-ds-nosym-all14-anchored.csv')
L <- character()
for (an in c('C1','C2','S','F2','DS','G2','F1','G1','ES','EA')) {
  gg <- function(d, s) { z <- d[analysis == an & set == s]; if (nrow(z)) f3(z$maximin) else 'fails size' }
  L <- c(L, row(an, gg(mr,'non-prognostic'), gg(ma,'non-prognostic'), gg(mt,'non-prognostic'),
      gg(mr,'all'), gg(ma,'all'), gg(mt,'all')))
}
w('maximin', L)

## sensitivity
sens <- function(d, f) fread(file.path(root, d, f))
r1 <- sens('strawman-stress', 'decision-sensitivity-ds-nosym-all14.csv')[label == 'curve-C07']
r2 <- sens('strawman-stress', 'decision-sensitivity-ds-nosym-all14-anchored.csv')[label == 'curve-C07']
r3 <- sens('strawman-stress-th02', 'decision-sensitivity-ds-nosym-all14-anchored.csv')[label == 'curve-C07']
dt <- function(x) ifelse(is.na(x), 'not reached', f3(x))
L <- character()
for (a in ord) {
  L <- c(L, row(a,
    paste(formatC(r1[analysis == a]$steepness, format='f', digits=2), formatC(r2[analysis == a]$steepness, format='f', digits=2), formatC(r3[analysis == a]$steepness, format='f', digits=2), sep = ' / '),
    paste(dt(r1[analysis == a]$detectable), dt(r2[analysis == a]$detectable), dt(r3[analysis == a]$detectable), sep = ' / ')))
}
w('sens', L)

## mcnemar
mc <- fread(file.path(out, 'mcnemar.csv'))
L <- character()
for (pr in list(c('F1','S'), c('F1','DS'), c('ES','S'), c('C1','S'), c('G1','F1'), c('G2','F1'), c('G1','G2'))) {
  g <- function(r) { z <- mc[run == r & a == pr[1] & b == pr[2]]; sprintf('%d / %d', z$a_lower, z$a_higher) }
  L <- c(L, row(paste(pr[1], 'against', pr[2]), g('rec'), g('a15'), g('th2')))
}
w('mcnemar', L)

## dropout
L <- character()
for (lab in c('curve-C07', 'dropout-MCAR', 'dropout-MAR')) {
  g <- function(a) pw[label == lab & cbm == 0.3 & analysis == a]
  nm <- c('curve-C07' = 'none (base cell)', 'dropout-MCAR' = 'MCAR, 20%', 'dropout-MAR' = 'MAR, 20%')[lab]
  L <- c(L, row(nm, f3(g('F1')$raw_rec), f3(g('F1')$raw_15), f3(g('F1')$raw_2),
      f3(g('S')$raw_rec), f3(g('S')$raw_15), f3(g('S')$raw_2)))
}
w('dropout_raw', L)
L <- character()
for (lab in c('curve-C07', 'dropout-MCAR', 'dropout-MAR')) {
  g <- function(a) pw[label == lab & cbm == 0.3 & analysis == a]
  nm <- c('curve-C07' = 'none (base cell)', 'dropout-MCAR' = 'MCAR, 20%', 'dropout-MAR' = 'MAR, 20%')[lab]
  L <- c(L, row(nm, f3(g('F1')$adj_rec), f3(g('F1')$adj_15), f3(g('F1')$adj_2),
      f3(g('S')$adj_rec), f3(g('S')$adj_15), f3(g('S')$adj_2)))
}
w('dropout_adj', L)
