a <- readRDS('analysis/data/carryover-sensitivity/f1a0b-evaluation/all.rds')
ws_size <- function(a, s, alpha = 0.05) {
  s <- sort(s[is.finite(s)]); a <- a[is.finite(a)]; n <- length(s)
  mean((1 + n - findInterval(a, s, left.open = TRUE)) / (n + 1) < alpha)
}
for (cl in c('hybrid_alt_lo','t1hifhi_alt','hybrid_alt','meanmod_alt')) {
 d <- a[a$cell==cl & a$method=='F1A0',]
 d <- d[!duplicated(d$rep),]
 cat(cl, ws_size(abs(d$t), d$boot_t_f1a0), mean(abs(d$t) > quantile(abs(d$boot_t_f1a0),.95,na.rm=TRUE),na.rm=TRUE), nrow(d), '\n')
}
