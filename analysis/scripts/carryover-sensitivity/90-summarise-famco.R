## Summary of the scenario families (shape, half-life, serial correlation,
## dropout) on the crossover (CO) and the multiple crossover (MCO), fitted
## with the baseline row (script 79, study 'famco'). Writes one row per
## cell with the rejection rate of A0b to A4b and the paired difference
## A4b - A2b with its standard error.
suppressMessages({
  library(dplyr)
  library(tidyr)
})
ext_dir <- here::here(
  'analysis/data/carryover-sensitivity/published/extensions-baseline')
x <- readRDS(file.path(ext_dir, 'famco', 'all.rds'))

x <- x |>
  filter(method %in% paste0('A', 0:4, 'b')) |>
  mutate(
    rej = as.numeric(p_value < 0.05),
    par = cell_id |>
      sub(pattern = 'design=[^;]*;N=[0-9]+;c_bm=[0-9.]+;?', replacement = '') |>
      sub(pattern = ';?axis=[^;]*', replacement = '') |>
      gsub(pattern = 'carryover_form=[^;]*;?|analysis_form=[^;]*;?|analysis_shape=[^;]*;?',
           replacement = '') |>
      sub(pattern = ';$', replacement = ''),
    axis = sub('.*axis=([^;]*).*', '\\1', cell_id)
  )

rates <- x |>
  group_by(design, N, c_bm, axis, par, method) |>
  summarize(rate = mean(rej, na.rm = TRUE), .groups = 'drop') |>
  pivot_wider(names_from = method, values_from = rate)

paired <- x |>
  filter(method %in% c('A2b', 'A4b')) |>
  select(design, N, c_bm, axis, par, rep, method, rej) |>
  pivot_wider(names_from = method, values_from = rej) |>
  mutate(dd = A4b - A2b) |>
  group_by(design, N, c_bm, axis, par) |>
  summarize(
    diff_a4_a2 = mean(dd, na.rm = TRUE),
    se = sd(dd, na.rm = TRUE) / sqrt(sum(!is.na(dd))),
    .groups = 'drop')

out <- left_join(rates, paired, by = c('design', 'N', 'c_bm', 'axis', 'par'))
stopifnot(nrow(out) == 112, all(is.finite(out$diff_a4_a2)))
write.csv(out, file.path(ext_dir, 'summary-famco.csv'), row.names = FALSE)
cat('wrote', nrow(out), 'cells\n')
