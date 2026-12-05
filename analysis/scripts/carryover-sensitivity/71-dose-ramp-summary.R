## analysis/scripts/carryover-sensitivity/71-dose-ramp-summary.R
##
## Summary of 70-dose-ramp-comparison.R: rejection rates of A4 and A5 by
## drug-response variant, N and c_bm (size at c_bm = 0, power at 0.25), the
## paired difference A5 minus A4 with its standard error, the SE/SD ratio,
## and the share of trials selecting each half-life. Pairing is on the trial
## (rep within cell); a trial enters a comparison only when both fits
## returned a p-value.
##
## Usage (repository root):
##   Rscript analysis/scripts/carryover-sensitivity/71-dose-ramp-summary.R [--dir D]
suppressMessages({library(dplyr); library(tidyr)})
args <- commandArgs(trailingOnly = TRUE)
dir <- if ('--dir' %in% args) args[which(args == '--dir') + 1] else
  'analysis/data/carryover-sensitivity/dose-ramp'
res <- readRDS(file.path(dir, 'all.rds'))
meta <- readRDS(file.path(dir, 'meta.rds'))
cat(sprintf('Run %s; %d trials per cell; failed cells: %s\n', format(meta$date),
            meta$reps, if (length(meta$failed_cells)) paste(meta$failed_cells, collapse = ', ') else 'none'))
show <- function(x) print(as.data.frame(x |> mutate(across(where(is.double),
                                                             ~ round(.x, 3)))), row.names = FALSE)
res <- res |> mutate(rej = as.numeric(p < 0.05),
                     kind = ifelse(c_bm == 0, 'size', 'power'))
cat('\nFit failures (no p value) by analysis:\n')
show(res |> group_by(analysis) |> summarise(trials = n(), missing = sum(is.na(p))))

rates <- res |> group_by(kind, variant, N, analysis) |>
  summarise(rate = mean(rej, na.rm = TRUE), .groups = 'drop') |>
  pivot_wider(names_from = analysis, values_from = rate)
cat('\nRejection rates:\n'); show(rates |> arrange(kind, N, variant))

w <- res |> select(kind, variant, N, c_bm, rep, analysis, rej) |>
  pivot_wider(names_from = analysis, values_from = rej) |>
  filter(!is.na(A4), !is.na(A5)) |> mutate(d = A5 - A4)
cat('\nPaired difference, A5 minus A4:\n')
show(w |> group_by(kind, variant, N) |>
  summarise(trials = n(), diff = mean(d), se = sd(d) / sqrt(n()), .groups = 'drop') |>
  arrange(kind, N, variant))

cat('\nSE/SD ratio (mean model SE over SD of the estimate), alternative cells:\n')
show(res |> filter(kind == 'power') |> group_by(variant, N, analysis) |>
  summarise(k = mean(se, na.rm = TRUE) / sd(beta, na.rm = TRUE), .groups = 'drop') |>
  pivot_wider(names_from = analysis, values_from = k))

if ('half_life' %in% names(res)) {
  cat('\nShare of trials selecting each half-life, by analysis and variant:\n')
  show(res |> filter(!is.na(half_life)) |> group_by(variant, analysis, half_life) |>
    summarise(n = n(), .groups = 'drop') |> group_by(variant, analysis) |>
    mutate(share = n / sum(n)) |> select(-n) |>
    pivot_wider(names_from = half_life, values_from = share, values_fill = 0))
}
write.csv(rates, file.path(dir, 'dose-ramp-rates.csv'), row.names = FALSE)
cat(sprintf('\nWritten: %s/dose-ramp-rates.csv\n', dir))
