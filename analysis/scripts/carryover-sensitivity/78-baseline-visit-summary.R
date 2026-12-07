## analysis/scripts/carryover-sensitivity/78-baseline-visit-summary.R
##
## Summary of script 77 (docs/87 check 1): size and power of A4 and of
## A4 with a baseline row, by serial correlation rho, when the baseline
## is generated as a visit. Differences are paired on the trial; the SE
## is the SD of the paired differences over the trials divided by
## sqrt(n). A trial enters a comparison only when both fits returned a
## p-value.
##
## Usage (repository root):
##   Rscript analysis/scripts/carryover-sensitivity/78-baseline-visit-summary.R
##     [--dir published/baseline-visit]
suppressMessages({library(dplyr); library(tidyr); library(purrr)})
args <- commandArgs(trailingOnly = TRUE)
base <- 'analysis/data/carryover-sensitivity/published'
vdir <- if ('--dir' %in% args) args[which(args == '--dir') + 1] else
  file.path(base, 'baseline-visit')
res <- readRDS(file.path(vdir, 'all.rds'))
meta <- readRDS(file.path(vdir, 'meta.rds'))
cat(sprintf('Run %s; %d trials\n', format(meta$date),
            n_distinct(res$cell_id, res$rep)))

wide <- res |> mutate(rej = as.numeric(p_value < 0.05)) |>
  select(cell_id, rho, c_bm, rep, method, rej) |>
  pivot_wider(names_from = method, values_from = rej)
rates <- wide |> group_by(rho, c_bm) |>
  summarise(trials = n(), across(starts_with('A4'), ~ mean(.x, na.rm = TRUE)),
            .groups = 'drop')
cat('\nRejection rate at alpha = 0.05 (c_bm = 0 is size):\n')
print(as.data.frame(rates |> mutate(across(where(is.double), ~ round(.x, 4)))),
      row.names = FALSE)

vs <- c('A4b_bl', 'A4b_v', 'A4b_v_nobr')
diffs <- wide |> group_by(rho, c_bm) |>
  group_map(function(d, k) map_dfr(vs, function(m) {
    z <- d[!is.na(d[[m]]) & !is.na(d$A4), ]
    x <- z[[m]] - z$A4
    tibble(rho = k$rho, c_bm = k$c_bm, analysis = m, trials = nrow(z),
           diff = mean(x), se = sd(x) / sqrt(nrow(z)))
  })) |> bind_rows()
cat('\nPaired difference from A4 (analysis minus A4):\n')
print(as.data.frame(diffs |> mutate(across(where(is.double), ~ round(.x, 4)))),
      row.names = FALSE)

cal <- res |> filter(!is.na(estimate)) |>
  group_by(rho, c_bm, method) |>
  summarise(kappa = mean(std_error) / sd(estimate),
            h_ge2 = mean(h >= 2, na.rm = TRUE), .groups = 'drop')
cat('\nSE/SD ratio and share of trials selecting h >= 2 weeks:\n')
print(as.data.frame(cal |> mutate(across(where(is.double), ~ round(.x, 3)))),
      row.names = FALSE)

sds <- res |> group_by(rho) |>
  summarise(y0_sd = mean(y0_sd), bl_sd = mean(bl_sd))
cat('\nSD of the generated baseline Y0 (with BR) and of BL alone:\n')
print(as.data.frame(sds), row.names = FALSE)

write.csv(diffs, file.path(vdir, 'baseline-visit-diffs.csv'),
          row.names = FALSE)
write.csv(rates, file.path(vdir, 'baseline-visit-rates.csv'),
          row.names = FALSE)
cat(sprintf('\nWritten: %s/baseline-visit-{diffs,rates}.csv\n', vdir))
