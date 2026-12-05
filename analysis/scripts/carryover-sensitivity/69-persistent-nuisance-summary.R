## analysis/scripts/carryover-sensitivity/69-persistent-nuisance-summary.R
##
## Summary of 68-persistent-nuisance.R: size (c_bm = 0) and power (c_bm =
## 0.25) of A4, A5, A5s and A4c by persistent share and N, the paired
## difference from A4 with its standard error (trials are paired across
## analyses), the SE/SD ratio, and the share of A4 half-life selections.
##
## Usage (repository root):
##   Rscript analysis/scripts/carryover-sensitivity/69-persistent-nuisance-summary.R [--dir D]
suppressMessages({library(dplyr); library(tidyr)})
args <- commandArgs(trailingOnly = TRUE)
dir <- if ('--dir' %in% args) args[which(args == '--dir') + 1] else
  'analysis/data/carryover-sensitivity/persistent-nuisance'
r <- readRDS(file.path(dir, 'all.rds'))
meta <- readRDS(file.path(dir, 'meta.rds'))
cat(sprintf('Run %s; %d trials per cell; failed cells: %s\n', format(meta$date), meta$reps,
            if (length(meta$failed_cells)) paste(meta$failed_cells, collapse = ', ') else 'none'))
show <- function(x) print(as.data.frame(x |> mutate(across(where(is.double), ~ round(.x, 3)))), row.names = FALSE)
r <- r |> mutate(rej = as.numeric(p < 0.05), kind = ifelse(c_bm == 0, 'size', 'power'))

cat('\nFit failures (no p value) by analysis:\n')
show(r |> group_by(analysis) |> summarise(trials = n(), missing = sum(is.na(p))))

cat('\nRejection rate by persistent share, N and analysis:\n')
rate <- r |> group_by(kind, share, N, analysis) |>
  summarise(rate = mean(rej, na.rm = TRUE), .groups = 'drop')
show(rate |> pivot_wider(names_from = analysis, values_from = rate) |> arrange(kind, N, share))

cat('\nPaired difference from A4 (analysis minus A4), with SE:\n')
w <- r |> select(kind, share, N, c_bm, rep, analysis, rej) |>
  pivot_wider(names_from = analysis, values_from = rej)
dif <- bind_rows(lapply(c('A5', 'A5s', 'A4c'), function(a) {
  w |> filter(!is.na(.data[[a]]), !is.na(A4)) |>
    group_by(kind, share, N) |>
    summarise(analysis = a, diff = mean(.data[[a]] - A4),
              se = sd(.data[[a]] - A4) / sqrt(n()), trials = n(), .groups = 'drop')
}))
show(dif |> arrange(kind, N, analysis, share))

cat('\nSE/SD ratio (mean model SE over SD of the estimate), alternative cells:\n')
show(r |> filter(c_bm > 0) |> group_by(share, N, analysis) |>
  summarise(ratio = mean(se, na.rm = TRUE) / sd(beta, na.rm = TRUE), .groups = 'drop') |>
  pivot_wider(names_from = analysis, values_from = ratio) |> arrange(N, share))

cat('\nShare of trials with the 0.25-week half-life selected, A4 and A5:\n')
show(r |> filter(analysis %in% c('A4', 'A5'), !is.na(half_life)) |>
  group_by(share, analysis) |> summarise(sel_025 = mean(half_life == 0.25), sel_2 = mean(half_life == 2), .groups = 'drop') |>
  pivot_wider(names_from = analysis, values_from = c(sel_025, sel_2)))
write.csv(dif, file.path(dir, 'persistent-nuisance-diff.csv'), row.names = FALSE)
write.csv(rate, file.path(dir, 'persistent-nuisance-rates.csv'), row.names = FALSE)
cat(sprintf('\nWritten: %s/persistent-nuisance-{diff,rates}.csv\n', dir))
