suppressMessages(pkgload::load_all('/Users/zenn/prj/sfw/20-gxn1/gxn1',
                                   quiet = TRUE))

cbm <- 0.25
des <- design_paper01('Hybrid')
sp <- spec_construct('sep', 'cov_gradual', cbm = cbm)
cat('rho:', sp$rho, ' c1:', sp$c1, '\n')
br <- sp$processes[[match('br', vapply(sp$processes, `[[`, '', 'name'))]]
cat('sd_BR:', br$sd, ' sd_B:', sp$bm$sd, '\n')
cat('weeks:', des$t_wk, '\n')
cat('path weights:', round(des$weights, 4), '\n')

cks <- design_clocks(des)
th <- 0.5
den <- link_denoms(sp, cks, th)$br
cat('peak denominator (max BR mean):', den, '\n')
per_path <- lapply(seq_along(cks), function(k) {
  ck <- cks[[k]]
  mu <- process_mean(br, ck, th, carryover = sp$carryover, decay = sp$decay)
  list(on = ck$on, mu = mu, g = mu / den)
})
for (k in seq_along(per_path)) {
  p <- per_path[[k]]
  cat(sprintf('path %d on: %s\n', k, paste(as.integer(p$on), collapse = '')))
  cat(sprintf('  mu: %s\n', paste(sprintf('%.2f', p$mu), collapse = ' ')))
  cat(sprintf('  g_peak: %s\n', paste(sprintf('%.2f', p$g), collapse = ' ')))
  cat(sprintf('  mean g_on: %.3f  mean g_off: %.3f\n',
              mean(p$g[p$on]), mean(p$g[!p$on])))
}
w <- des$weights / sum(des$weights)
gbar_on <- sum(w * vapply(per_path, function(p) mean(p$g[p$on]), 0))
k <- 1 / gbar_on
cat(sprintf('allocation-weighted mean g_on (peak): %.4f  k = %.4f\n',
            gbar_on, k))
mu_on_bar <- den * gbar_on
cat(sprintf('average-matched denominator: %.3f\n', mu_on_bar))
cat(sprintf('max g under average matching: %.3f; max corr at c=0.25: %.3f\n',
            k, cbm * k))

est <- estimand('interaction')
for (th in c(0, 0.2, 0.5, 1, 2)) {
  pk <- closed_form(spec_construct('sep', 'cov_gradual', cbm = cbm), des,
                    est, n = 70, t_half = th)
  av <- closed_form(spec_construct('sep', 'cov_gradual', cbm = cbm * k), des,
                    est, n = 70, t_half = th)
  cp <- coupling_ceiling(spec_construct('sep', 'cov_gradual', cbm = cbm),
                         des, th)
  cat(sprintf(paste0('t_half %.1f | peak: target %.4f mean %.4f power %.3f',
                     ' | avg: target %.4f mean %.4f power %.3f',
                     ' | bound peak %.3f avg %.3f\n'),
              th, pk$target_on_drug, pk$mean, pk$power,
              av$target_on_drug, av$mean, av$power, cp, cp / k))
}

for (rule in c('graded', 'step')) {
  r <- closed_form(spec_construct('sep', rule, cbm = cbm), des, est,
                   n = 70, t_half = 0.5)
  cat(sprintf('%s t_half 0.5: target %.4f mean %.4f power %.3f\n',
              rule, r$target_on_drug, r$mean, r$power))
}
