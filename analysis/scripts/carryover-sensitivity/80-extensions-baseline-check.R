## analysis/scripts/carryover-sensitivity/80-extensions-baseline-check.R
##
## Step check for script 79. For each cell and analysis A0 to A4, the
## rejection rate without and with the baseline row, and the paired
## difference (with minus without) and its SE over the trials. A step is
## accepted when
##   - at an alternative cell (c_bm > 0) the gain is positive and at most
##     0.20 in every analysis (the ladder gains were 0.036 to 0.171);
##   - at a null cell (c_bm = 0) the size with the row stays inside
##     0.05 +/- 3 MCSE and its paired difference from the plain fit is
##     within 3 paired SE (A0 is liberal by design, so its size is
##     reported, not judged);
##   - every analysis converged in at least 95 percent of the trials.
## Flags are printed, not enforced: a flagged cell is inspected by hand.
##
## Usage (repository root):
##   Rscript analysis/scripts/carryover-sensitivity/80-extensions-baseline-check.R \
##     --study mco|graded|dropout|nathist
suppressMessages({library(dplyr); library(tidyr); library(purrr)})
args <- commandArgs(trailingOnly = TRUE)
study <- args[which(args == '--study') + 1]
d <- file.path('analysis/data/carryover-sensitivity/published',
               'extensions-baseline', study)
res <- readRDS(file.path(d, 'all.rds'))
meta <- readRDS(file.path(d, 'meta.rds'))
cat(sprintf('%s: %d trials per cell at most; guard %s\n', study,
            max(res$rep), format(meta$guard_pass)))
if (isTRUE(meta$baseline_only)) {
  ## With-row fits only: size, power and convergence; no paired gain.
  an <- paste0('A', 0:4)
  cell <- res |> mutate(analysis = sub('b$', '', method),
                        rej = as.numeric(p_value < 0.05)) |>
    group_by(cell_i, cell_id, c_bm, analysis) |>
    summarise(trials = n(), with_row = mean(rej, na.rm = TRUE),
              conv = mean(converged), .groups = 'drop') |>
    mutate(mcse = sqrt(0.05 * 0.95 / trials),
           flag = case_when(
             conv < 0.95 ~ 'convergence',
             c_bm == 0 & analysis != 'A0' & abs(with_row - 0.05) > 3 * mcse ~
               'size outside 3 MCSE',
             TRUE ~ ''))
  print(as.data.frame(cell |> select(-cell_i, -mcse) |>
    mutate(across(where(is.double), ~ round(.x, 3)))), row.names = FALSE)
  fam <- cell |> mutate(kind = ifelse(c_bm > 0, 'power', 'size')) |>
    group_by(kind, analysis) |>
    summarise(cells = n(), min = min(with_row), max = max(with_row),
              with_row = mean(with_row), min_conv = min(conv), .groups = 'drop')
  cat('\nBy kind and analysis (with the baseline row only):\n')
  print(as.data.frame(fam |> mutate(across(where(is.double), ~ round(.x, 3)))),
        row.names = FALSE)
  cat(sprintf('\nFlagged cell-analysis pairs: %d of %d\n',
              sum(cell$flag != ''), nrow(cell)))
  write.csv(cell, file.path(d, 'extensions-baseline-cell.csv'), row.names = FALSE)
  write.csv(fam, file.path(d, 'extensions-baseline-family.csv'), row.names = FALSE)
  quit(save = 'no')
}

w <- res |> mutate(rej = as.numeric(p_value < 0.05)) |>
  select(cell_i, cell_id, c_bm, rep, method, rej) |>
  pivot_wider(names_from = method, values_from = rej)
an <- paste0('A', 0:4)
cell <- w |> group_by(cell_i, cell_id, c_bm) |>
  group_map(function(g, k) map_dfr(an, function(a) {
    z <- g[!is.na(g[[a]]) & !is.na(g[[paste0(a, 'b')]]), ]
    x <- z[[paste0(a, 'b')]] - z[[a]]
    tibble(cell_i = k$cell_i, cell_id = k$cell_id, c_bm = k$c_bm,
           analysis = a, trials = nrow(z), plain = mean(z[[a]]),
           with_row = mean(z[[paste0(a, 'b')]]), gain = mean(x),
           se = sd(x) / sqrt(nrow(z)))
  })) |> bind_rows()
conv <- res |> group_by(cell_i, method) |>
  summarise(ok = mean(converged), .groups = 'drop') |>
  group_by(cell_i) |> summarise(min_conv = min(ok))
cell <- cell |> left_join(conv, by = 'cell_i') |>
  mutate(mcse = sqrt(0.05 * 0.95 / trials),
         flag = case_when(
           min_conv < 0.95 ~ 'convergence',
           c_bm > 0 & (gain <= 0 | gain > 0.20) ~ 'gain outside (0, 0.20]',
           c_bm == 0 & analysis != 'A0' &
             (abs(with_row - 0.05) > 3 * mcse) ~ 'size outside 3 MCSE',
           c_bm == 0 & analysis != 'A0' & abs(gain) > 3 * se ~
             'size change > 3 paired SE',
           TRUE ~ ''))
print(as.data.frame(cell |> select(-cell_i, -mcse) |>
  mutate(across(where(is.double), ~ round(.x, 3)))), row.names = FALSE)

fam <- cell |> mutate(kind = ifelse(c_bm > 0, 'power', 'size')) |>
  group_by(kind, analysis) |>
  summarise(cells = n(), plain = mean(plain), with_row = mean(with_row),
            gain_min = min(gain), gain_max = max(gain), .groups = 'drop')
cat('\nBy kind and analysis (cell means; gain range over cells):\n')
print(as.data.frame(fam |> mutate(across(where(is.double), ~ round(.x, 3)))),
      row.names = FALSE)
cat(sprintf('\nFlagged cell-analysis pairs: %d of %d\n',
            sum(cell$flag != ''), nrow(cell)))
write.csv(cell, file.path(d, 'extensions-baseline-cell.csv'),
          row.names = FALSE)
write.csv(fam, file.path(d, 'extensions-baseline-family.csv'),
          row.names = FALSE)
