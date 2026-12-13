suppressMessages(library(data.table))
root <- 'analysis/data/quick-sim/carryover-closed-form'
r <- fread(file.path(root, 'strawman-stress/decision-screen-ds-nosym-all14.csv'))
a <- fread(file.path(root, 'strawman-stress/decision-screen-ds-nosym-all14-anchored.csv'))
t <- fread(file.path(root, 'strawman-stress-th02/decision-screen-ds-nosym-all14-anchored.csv'))
ord <- c('S','DS','C1','C2','F1','F1A','G1','G2','F2','ES','EA','A','DA','R')
f <- function(x) formatC(x, format = 'f', digits = 3)
for (an in ord) {
  g <- function(d, v) f(d[analysis == an][[v]])
  cat('| ', an, ' | ', paste(g(r,'prog-TV-const'), g(a,'prog-TV-const'), g(t,'prog-TV-const'), sep=' / '),
      ' | ', paste(g(r,'prog-TV-grow'), g(a,'prog-TV-grow'), g(t,'prog-TV-grow'), sep=' / '),
      ' | ', paste(g(r,'prog-PB'), g(a,'prog-PB'), g(t,'prog-PB'), sep=' / '),
      ' | ', paste(g(r,'prog-BL'), g(a,'prog-BL'), g(t,'prog-BL'), sep=' / '), ' |\n', sep='')
}
cat('\nmax cells\n')
for (an in ord) {
  g <- function(d) sprintf('%s (%s)', f(d[analysis == an]$max_cell), d[analysis == an]$worst)
  cat('| ', an, ' | ', g(r), ' | ', g(a), ' | ', g(t), ' |\n', sep='')
}
cat('\nnominal flags\n')
for (an in ord) cat(an, r[analysis==an]$nominal, a[analysis==an]$nominal, t[analysis==an]$nominal, r[analysis==an]$prog_flag, a[analysis==an]$prog_flag, t[analysis==an]$prog_flag, '\n')
## maximin 3 regimes
mm <- function(d, f) { x <- fread(file.path(root, d, f)); x }
mr <- mm('strawman-stress','decision-maximin-ds-nosym-all14.csv')
ma <- mm('strawman-stress','decision-maximin-ds-nosym-all14-anchored.csv')
mt <- mm('strawman-stress-th02','decision-maximin-ds-nosym-all14-anchored.csv')
cat('\nmaximin\n')
for (an in c('C1','C2','S','F2','DS','G2','F1','G1','ES','EA')) {
  gg <- function(d, s) { z <- d[analysis == an & set == s]; if (nrow(z)) f(z$maximin) else 'fails size' }
  cat('| ', an, ' | ', gg(mr,'non-prognostic'), ' | ', gg(ma,'non-prognostic'), ' | ', gg(mt,'non-prognostic'),
      ' | ', gg(mr,'all'), ' | ', gg(ma,'all'), ' | ', gg(mt,'all'), ' |\n', sep='')
}
cat('\nworst cells th2\n'); print(mt)
