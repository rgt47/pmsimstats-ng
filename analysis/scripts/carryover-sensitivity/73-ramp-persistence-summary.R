## analysis/scripts/carryover-sensitivity/73-ramp-persistence-summary.R
##
## Summary of 72-ramp-persistence-cross.R: rejection rates of A4 and A5 and
## the paired difference A5 minus A4 (SE) by drug-response shape,
## persistent share and N; size; half-life selection. A trial enters a
## comparison only when both fits returned a p-value.
##
## Usage (repository root):
##   Rscript analysis/scripts/carryover-sensitivity/73-ramp-persistence-summary.R [--dir D]
suppressMessages({library(dplyr); library(tidyr)})
args <- commandArgs(trailingOnly = TRUE)
dir <- if ('--dir' %in% args) args[which(args == '--dir') + 1] else
  'analysis/data/carryover-sensitivity/ramp-persistence'
res <- readRDS(file.path(dir, 'all.rds'))
meta <- readRDS(file.path(dir, 'meta.rds'))
cat(sprintf('Run %s; %d trials per cell; failed cells: %s\n', format(meta$date),
            meta$reps, if (length(meta$failed_cells)) paste(meta$failed_cells, collapse = ', ') else 'none'))
show <- function(x) print(as.data.frame(x |> mutate(across(where(is.double),
                                                             ~ round(.x, 3)))), row.names = FALSE)
res <- res |> mutate(rej = as.numeric(p < 0.05), kind = ifelse(c_bm == 0, 'size', 'power'))
cat('\nFit failures (no p value):\n')
show(res |> group_by(analysis) |> summarise(trials = n(), missing = sum(is.na(p))))
w <- res |> select(kind, variant, share, N, c_bm, rep, analysis, rej) |>
  pivot_wider(names_from = analysis, values_from = rej) |>
  filter(!is.na(A4), !is.na(A5)) |> mutate(d = A5 - A4)
tab <- w |> group_by(kind, variant, share, N) |>
  summarise(trials = n(), A4 = mean(A4), A5 = mean(A5), diff = mean(d),
            se = sd(d) / sqrt(n()), .groups = 'drop') |>
  arrange(kind, variant, N, share)
cat('\nRejection rates and paired difference (A5 minus A4):\n'); show(tab)
cat('\nInteraction: (ramp5 - gompertz) difference in the A5 minus A4 gap, power cells:\n')
ix <- tab |> filter(kind == 'power') |> select(variant, share, N, diff, se) |>
  pivot_wider(names_from = variant, values_from = c(diff, se)) |>
  mutate(contrast = diff_ramp5 - diff_gompertz,
         se_contrast_upper = sqrt(se_ramp5^2 + se_gompertz^2))
show(ix |> select(share, N, diff_gompertz, diff_ramp5, contrast, se_contrast_upper))
cat('\nShare of trials selecting the 0.25-week and 2-week half-lives:\n')
show(res |> filter(!is.na(half_life), c_bm > 0) |>
  group_by(variant, share, analysis) |>
  summarise(h025 = mean(half_life == 0.25), h2 = mean(half_life == 2), .groups = 'drop') |>
  pivot_wider(names_from = analysis, values_from = c(h025, h2)))
write.csv(tab, file.path(dir, 'ramp-persistence-rates.csv'), row.names = FALSE)
cat(sprintf('\nWritten: %s/ramp-persistence-rates.csv\n', dir))
