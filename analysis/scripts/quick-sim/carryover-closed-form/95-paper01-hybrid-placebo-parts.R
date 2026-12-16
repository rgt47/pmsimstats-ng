## 95-paper01-hybrid-placebo-parts.R
##
## Paper 01 section 3.3.2: the placebo and time-varying parts of the
## Hybrid paired contrast from the contrast weights, split into an
## expectancy part and a timing part; prints the parts by path.
##
## Run from the repository root:
##   Rscript analysis/scripts/quick-sim/carryover-closed-form/95-paper01-hybrid-placebo-parts.R
## gxn1 is loaded from GXN1_PATH (default ~/prj/sfw/20-gxn1/gxn1).
if (!dir.exists('analysis/scripts')) stop('run this script from the repository root')
suppressMessages(pkgload::load_all(Sys.getenv('GXN1_PATH', '~/prj/sfw/20-gxn1/gxn1'), quiet = TRUE))
d <- design_example('Hybrid')
cks <- design_clocks(d)
g <- function(t) gompertz_curve(t, 6.506, 5, 0.35)
rows <- lapply(seq_along(cks), function(k) {
  ck <- cks[[k]]
  a <- contrast_weights(ck$on, 'E9')
  pb <- ck$e * g(ck$tpb)
  tv <- g(ck$w)
  pb_flat <- 0.5 * g(ck$tpb)
  data.frame(path = k,
             on = paste(as.integer(ck$on), collapse = ''),
             eta_on = mean(ck$e[ck$on]), eta_off = mean(ck$e[!ck$on]),
             w_on = mean(ck$w[ck$on]), w_off = mean(ck$w[!ck$on]),
             pb_part = sum(a * pb), tv_part = sum(a * tv),
             pb_if_eta_half = sum(a * pb_flat),
             pb_from_eta = sum(a * pb) - sum(a * pb_flat))
})
r <- do.call(rbind, rows)
print(r, digits = 3)
cat('\nweights by path:\n')
for (k in seq_along(cks)) cat(k, round(contrast_weights(cks[[k]]$on, 'E9'), 3), '\n')
cat('\nG at visits:', round(g(cumsum(d$t_wk)), 3), '\n')
cat('\nmean over paths:\n')
print(colMeans(r[, -(1:2)]), digits = 3)
