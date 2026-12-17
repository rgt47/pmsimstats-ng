## analysis/scripts/carryover-sensitivity/84-sample-size-baseline-curves.R
##
## Total N for 80 percent power with the baseline row (A2b and A4b), from
## the sspower study of 79-run-extensions-baseline.R (135 cells, 500 trials
## each, published parameter set), and the size check at large N from the
## ssnull study (12 cells, 500 trials each). Reads stored output only.
## The model is that of 47-sample-size-curves.R: a probit curve in
## c_bm sqrt(N) per (design, true half-life, analysis).
##
## Run from the repository root:
##   Rscript analysis/scripts/carryover-sensitivity/84-sample-size-baseline-curves.R
## Writes sample-size-baseline-{n80,fit,sepcheck,size}.csv under
## analysis/data/carryover-sensitivity/published/extensions-baseline/ and
## analysis/figures/02-sample-size-curves-published-row.{pdf,png}.
suppressMessages({ library(dplyr); library(purrr); library(tidyr)
  library(ggplot2) })
dat_dir <- 'analysis/data/carryover-sensitivity/published/extensions-baseline'
parse_id <- function(x) {
  kv <- strsplit(x, ';')
  tibble(design = map_chr(kv, ~ sub('design=', '', .x[grepl('^design=', .x)])),
         t1half = map_dbl(kv, ~ as.numeric(sub('t1half=', '', .x[grepl('^t1half=', .x)]))))
}
load_study <- function(study) {
  x <- readRDS(file.path(dat_dir, study, 'all.rds'))
  x <- bind_cols(x |> select(-any_of(c('design'))), parse_id(x$cell_id))
  x
}
sp <- load_study('sspower')
stopifnot(setequal(unique(sp$method), paste0('A', 0:4, 'b')),
          length(unique(sp$cell_id)) == 135L)
s <- sp |>
  filter(method %in% c('A2b', 'A4b')) |>
  group_by(cell_id, design, t1half, c_bm, N, analysis = method) |>
  summarise(n = sum(!is.na(p_value)), k = sum(p_value < 0.05, na.rm = TRUE),
            reject = k / n, nonconv = mean(!converged),
            mean_se = mean(std_error, na.rm = TRUE),
            emp_se = sd(estimate, na.rm = TRUE), .groups = 'drop') |>
  mutate(x = c_bm * sqrt(N), kappa = mean_se / emp_se)
stopifnot(nrow(s) == 270L, all(s$n >= 450))

C_TAB <- c(0.2, 0.25, 0.3, 0.35, 0.4)
z80 <- qnorm(0.8)
set.seed(20261209)
fits <- s |>
  group_by(design, t1half, analysis) |>
  group_modify(function(d, key) {
    f <- glm(cbind(k, n - k) ~ x, family = binomial('probit'), data = d)
    b <- MASS::mvrnorm(4000, coef(f), vcov(f))
    x80_draw <- (z80 - b[, 1]) / b[, 2]
    tibble(a = coef(f)[1], b = coef(f)[2],
           x80 = (z80 - coef(f)[1]) / coef(f)[2],
           x80_lo = unname(quantile(x80_draw, 0.025)),
           x80_hi = unname(quantile(x80_draw, 0.975)),
           deviance = deviance(f), df = df.residual(f),
           gof_p = pchisq(deviance(f), df.residual(f), lower.tail = FALSE))
  }) |> ungroup()
n80 <- fits |> crossing(c_bm = C_TAB) |>
  mutate(N80 = (x80 / c_bm)^2, N80_lo = (x80_lo / c_bm)^2,
         N80_hi = (x80_hi / c_bm)^2) |>
  select(design, t1half, analysis, c_bm, N80, N80_lo, N80_hi)
sep <- s |>
  group_by(design, t1half, analysis, c_bm) |>
  group_modify(function(d, key) {
    f <- glm(cbind(k, n - k) ~ sqrt(N), family = binomial('probit'), data = d)
    tibble(N80_sep = ((z80 - coef(f)[1]) / coef(f)[2])^2)
  }) |> ungroup() |>
  inner_join(n80, by = c('design', 't1half', 'analysis', 'c_bm')) |>
  mutate(ratio = N80_sep / N80, inside = N80_sep >= N80_lo & N80_sep <= N80_hi)

nl <- load_study('ssnull')
stopifnot(length(unique(nl$cell_id)) == 12L)
size <- nl |>
  group_by(cell_id, design, t1half, N, analysis = method) |>
  summarise(n = sum(!is.na(p_value)), reject = mean(p_value < 0.05, na.rm = TRUE),
            mcse = sqrt(0.05 * 0.95 / n), nonconv = mean(!converged),
            kappa = mean(std_error, na.rm = TRUE) / sd(estimate, na.rm = TRUE),
            .groups = 'drop')
## SS_OUT_DATA and SS_FIG_DIR redirect the outputs; NAMES=1 gives the
## descriptive analysis names of paper 02 (2026-12-16).
out_dat <- Sys.getenv('SS_OUT_DATA', dat_dir)
fig_dir <- Sys.getenv('SS_FIG_DIR', 'analysis/figures')
ss_lab <- if (Sys.getenv('NAMES', '0') == '1')
  c(A2b = 'On/off, robust SE', A4b = 'Weighted, AIC t\u00bd') else
  c(A2b = 'A2b', A4b = 'A4b')
write.csv(n80, file.path(out_dat, 'sample-size-baseline-n80.csv'), row.names = FALSE)
write.csv(fits, file.path(out_dat, 'sample-size-baseline-fit.csv'), row.names = FALSE)
write.csv(sep, file.path(out_dat, 'sample-size-baseline-sepcheck.csv'), row.names = FALSE)
write.csv(size, file.path(out_dat, 'sample-size-baseline-size.csv'), row.names = FALSE)
write.csv(s |> select(cell_id, design, t1half, c_bm, N, analysis, n, reject,
                      nonconv, kappa),
          file.path(out_dat, 'sample-size-baseline-cells.csv'), row.names = FALSE)

design_lab <- c(CO = 'CO', OLBDC = 'OL+BDC', Hybrid = 'Hybrid')
grid <- fits |> crossing(c_bm = c(0.2, 0.3, 0.4)) |>
  group_by(design, t1half, analysis, c_bm) |>
  reframe(N = seq(min(s$N), max(s$N), length.out = 200)) |>
  left_join(fits, by = c('design', 't1half', 'analysis')) |>
  mutate(power = pnorm(a + b * c_bm * sqrt(N)))
lab <- function(d) d |>
  mutate(design = factor(design_lab[design], levels = design_lab),
         half = factor(sprintf('t1/2 = %g wk', t1half)), c_bm = factor(c_bm))
sp2 <- s |> mutate(mcse = sqrt(reject * (1 - reject) / n))
g <- ggplot(lab(sp2), aes(N, reject, colour = c_bm, shape = analysis)) +
  geom_hline(yintercept = 0.8, linewidth = 0.3, colour = 'grey40') +
  geom_line(data = lab(grid), aes(N, power, colour = c_bm, linetype = analysis),
            inherit.aes = FALSE, linewidth = 0.45) +
  geom_errorbar(aes(ymin = reject - 2 * mcse, ymax = reject + 2 * mcse),
                width = 0, linewidth = 0.3) +
  geom_point(size = 1.3) +
  facet_grid(half ~ design) +
  scale_x_log10(breaks = c(30, 50, 100, 200, 500, 1000)) +
  scale_colour_manual(values = c('0.2' = '#D55E00', '0.3' = '#009E73',
                                 '0.4' = '#0072B2'), name = expression(c[bm])) +
  scale_shape_manual(values = c(A2b = 1, A4b = 16), labels = ss_lab, name = NULL) +
  scale_linetype_manual(values = c(A2b = 'dashed', A4b = 'solid'),
                        labels = ss_lab, name = NULL) +
  labs(x = 'Total sample size N (log scale)', y = 'Power') +
  theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(), legend.position = 'bottom',
        strip.background = element_rect(fill = 'grey92', colour = NA))
for (ext in c('pdf', 'png')) {
  ggsave(file.path(fig_dir, sprintf('02-sample-size-curves-published-row.%s', ext)),
         g, width = 6.5, height = 5.2, dpi = 300)
}
cat('N for 80 percent power (A4b):\n')
print(as.data.frame(n80 |> filter(analysis == 'A4b', c_bm %in% c(0.2, 0.3, 0.4)) |>
  mutate(N80 = round(N80)) |> select(design, t1half, c_bm, N80) |>
  pivot_wider(names_from = c_bm, values_from = N80, names_prefix = 'cbm')), row.names = FALSE)
cat(sprintf('\ngof failures: %d of %d; separate/common ratio %.3f to %.3f; max nonconv %.4f\n',
            sum(fits$gof_p < 0.05), nrow(fits), min(sep$ratio), max(sep$ratio),
            max(s$nonconv)))
cat('size, A4b and A2b at N 300 and 600:\n')
print(as.data.frame(size |> group_by(analysis) |>
  summarise(min = min(reject), max = max(reject), kmin = min(kappa), kmax = max(kappa))), row.names = FALSE)
