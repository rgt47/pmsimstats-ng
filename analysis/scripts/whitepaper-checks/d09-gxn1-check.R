suppressMessages(pkgload::load_all('/Users/zenn/prj/sfw/20-gxn1/gxn1',
                                   quiet = TRUE))
spec <- spec_construct('CS', rule = 'graded', cbm = 0.25)
des <- design_example('Hybrid')
est <- estimand('interaction', target = 'on_drug', variant = 'E9')
for (h in c(0.1, 1, 2)) {
  print(unlist(closed_form(spec, des, est, n = 70, t_half = h))[c('mean', 'power')])
}
spec_step <- spec_construct('CS', rule = 'step', cbm = 0.25)
print(unlist(closed_form(spec_step, des, est, n = 70, t_half = 1))[c('mean', 'power')])
