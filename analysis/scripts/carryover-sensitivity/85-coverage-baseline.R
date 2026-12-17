## analysis/scripts/carryover-sensitivity/85-coverage-baseline.R
##
## Coverage of the nominal 95 percent CR2 interval for A3b and A4b (the
## analyses with the baseline row) over the predictive-only alternative
## cells, from the stored per-replicate fits of scripts 59 and 75 (family 1,
## the 30-cell grid, and the gap-fill families 2 to 4: shape, half-life and
## correlation blocks and patient-level dropout). Nothing is simulated.
## The method is that of 43-g10-coverage.R: the Satterthwaite df is
## recovered from the stored (t, p) pair where |t| >= 0.5, and the other
## replicates are classified as covering, not covering or ambiguous, which
## gives lower and upper bounds. theta = -c_bm * sigma_BR, sigma_BR = 8.
## Also writes the calibration ratio (mean SE over empirical SD) of A4b in
## every alternative cell.
##
## Run from the repository root:
##   Rscript analysis/scripts/carryover-sensitivity/85-coverage-baseline.R
suppressPackageStartupMessages({ library(dplyr); library(purrr) })
row_dir <- 'analysis/data/carryover-sensitivity/published'
out_dir <- file.path(row_dir, 'coverage-baseline')
dir.create(out_dir, showWarnings = FALSE)

solve_df <- function(t, p) {
  if (is.na(t) || is.na(p) || abs(t) < 0.5 || p <= 0 || p >= 1) return(NA_real_)
  f <- function(ldf) 2 * pt(-abs(t), exp(ldf)) - p
  lo <- f(log(1)); hi <- f(log(1e6))
  if (sign(lo) == sign(hi)) return(NA_real_)
  exp(uniroot(f, c(log(1), log(1e6)), tol = 1e-8)$root)
}
coverage_block <- function(d, theta) {
  d <- d |> filter(!is.na(estimate), !is.na(std_error))
  z <- abs(d$estimate - theta) / d$std_error
  df <- map2_dbl(d$estimate / d$std_error, d$p_value, solve_df)
  crit <- ifelse(is.na(df), NA_real_, qt(0.975, df))
  cov <- ifelse(!is.na(crit), z < crit,
                ifelse(z < 1.96, TRUE, ifelse(z > qt(0.975, 5), FALSE, NA)))
  tibble(n = nrow(d), n_ambiguous = sum(is.na(cov)),
         coverage_lower = mean(cov %in% TRUE),
         coverage_upper = mean(cov %in% TRUE | is.na(cov)),
         kappa = mean(d$std_error) / sd(d$estimate))
}
code <- c(A3b = 'A3b', A5 = 'A4b')
## Family 4 from the null rerun (script 91, set a); p02-sources.R.
source(here::here('analysis/scripts/carryover-sensitivity/p02-sources.R'))
all_fits <- p02_row_fits(a1 = FALSE) |>
  filter(method %in% names(code), source != 'rvS', converged, c_bm > 0,
         !is.na(p_value)) |>
  mutate(analysis = unname(code[method]))
gf_ok <- all_fits$source == 'gf' &
  (grepl('^B', all_fits$sub) | all_fits$sub == 'A1-dropout')
fits <- all_fits |>
  filter(source == 't1' | gf_ok) |>
  mutate(group = ifelse(source == 't1', '1', '2 to 4'))
stopifnot(all(fits$group %in% c('1', '2 to 4')))
cells <- fits |>
  group_by(group, source, cell_id, N, c_bm, design, analysis) |>
  group_modify(~ coverage_block(.x, theta = -unique(.y$c_bm) * 8)) |>
  ungroup()
sumry <- cells |>
  group_by(group, analysis, N = ifelse(group == '1', NA_integer_, as.integer(N))) |>
  summarise(cells = n(), mean_cov_lower = mean(coverage_lower),
            mean_cov_upper = mean(coverage_upper),
            min_cov_lower = min(coverage_lower),
            min_kappa = min(kappa), .groups = 'drop')
write.csv(cells, file.path(out_dir, 'coverage-cells.csv'), row.names = FALSE)
write.csv(sumry, file.path(out_dir, 'coverage-summary.csv'), row.names = FALSE)
print(as.data.frame(sumry), digits = 3, row.names = FALSE)
ref <- cells |> filter(group == '1', design == 'Hybrid', N == 70, c_bm == 0.45,
                       grepl('t1.00$', cell_id))
print(as.data.frame(ref |> select(cell_id, analysis, coverage_lower, coverage_upper)))
