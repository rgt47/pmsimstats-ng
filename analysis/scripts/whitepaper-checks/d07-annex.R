## Closed-form check of the compound-symmetry kappa under AR(1) data in CO (docs/45 Section 4.3)
rho <- 0.7; gap <- 2.5
within <- function() {
  w <- c(0, gap, 2 * gap, 3 * gap)
  m <- outer(w, w, function(a, b) rho^abs(a - b))
  mean(m[upper.tri(m)])
}
w1 <- c(0, 2.5, 5, 7.5); w2 <- w1 + 10
within_corr <- {m <- outer(w1, w1, function(a, b) rho^abs(a - b)); mean(m[upper.tri(m)])}
between_corr <- mean(outer(w1, w2, function(a, b) rho^abs(a - b)))
allw <- c(w1, w2)
all_m <- outer(allw, allw, function(a, b) rho^abs(a - b))
cs_corr <- mean(all_m[upper.tri(all_m)])
true_var <- 2 * (1 + 3 * within_corr) / 4 - 2 * between_corr
cs_var <- 2 * (1 - cs_corr) / 4
cat(sprintf('within %.3f between %.3f cs %.3f true %.3f cs_var %.3f kappa %.3f\n',
            within_corr, between_corr, cs_corr, true_var, cs_var, sqrt(cs_var / true_var)))
## MCSE helpers
mcse <- function(p, n) sqrt(p * (1 - p) / n)
cat(sprintf('mcse 0.05 n=1000 %.4f; n=500 %.4f; n=11000 %.4f; n=4000 %.4f; n=250 at .5 %.4f; n=500 at .5 %.4f\n',
  mcse(.05,1000), mcse(.05,500), mcse(.05,11000), mcse(.05,4000), mcse(.5,250), mcse(.5,500)))
cat(sprintf('band 11000: %.4f ; 4000: %.4f\n', 2*mcse(.05,11000), 2*mcse(.05,4000)))
## ratio MCSE (delta, independent bound) at AR(1) cell
r <- function(a, b, ma, mb) { q <- a / b; q * sqrt((ma / a)^2 + (mb / b)^2) }
cat(sprintf('ratio rec %.3f se<= %.3f ; a15 %.3f ; th2 %.3f\n',
  .364/.514, r(.364,.514,.0215,.0224), .448/.504, .434/.508))
cat(sprintf('rec ratio se %.3f; a15 se %.3f; th2 se %.3f\n', r(.364,.514,.0215,.0224), r(.448,.504,.0222,.0224), r(.434,.508,.0222,.0224)))
## fixed-alloc ha0.5 pooled size
d <- read.csv('analysis/data/quick-sim/carryover-closed-form/strawman-stress/summary-full-anchored-fixed-ha0.5.csv')
nul <- d[d$hyp == 'null' & !grepl('^prog', d$label), ]
print(aggregate(reject ~ analysis, nul, mean))
cat('cells', length(unique(nul$cell)), '\n')
print(d[d$label=='curve-C07' & d$cbm==0.3, c('analysis','reject')])
