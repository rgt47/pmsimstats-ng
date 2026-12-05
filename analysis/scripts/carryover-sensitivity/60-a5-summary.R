## analysis/scripts/carryover-sensitivity/60-a5-summary.R
##
## Size and power of A5 (A4 plus the baseline row) against A4 alone in
## each scenario family of paper 02, from the run of script 59.
##
## Pooling follows 37-ladder-README.md: size pools all null cells of a
## family; power pools the family's reference alternative (family 1
## c_bm 0.45 at t_half 1; 2 c_bm 0.25; 3 c_bm 0.30; 4 c_bm 0.45;
## 5 c_bm 0.45). Power over all alternative cells is also given.
## Paired differences use the same trial. Cells within a source share
## seeds, so the paired SE is that of the per-replicate means taken over
## the cells of a (source, replicate) unit. A trial enters the pairing
## only when both fits returned a p-value.
##
## Usage (repository root):
##   Rscript analysis/scripts/carryover-sensitivity/60-a5-summary.R [--dir D]
suppressMessages({library(dplyr); library(tidyr); library(purrr)})
args <- commandArgs(trailingOnly = TRUE)
dir <- if ('--dir' %in% args) args[which(args == '--dir') + 1] else
  'analysis/data/carryover-sensitivity/published/a5-baseline'
res <- readRDS(file.path(dir, 'all.rds'))
meta <- readRDS(file.path(dir, 'meta.rds'))
cat(sprintf('Run %s; guard pass: %s\n', format(meta$date), meta$guard_pass))

ref_cbm <- c(`1` = 0.45, `2` = 0.25, `3` = 0.30, `4` = 0.45, `5` = 0.45)
wide <- res |>
  mutate(rej = as.numeric(p_value < 0.05)) |>
  select(source, family, sub, cell_id, N, c_bm, design, rep, method, rej,
         estimate, std_error) |>
  pivot_wider(names_from = method, values_from = c(rej, estimate, std_error)) |>
  mutate(null = c_bm == 0,
         ref = c_bm == ref_cbm[family] & !null &
           (family != '1' | grepl('t1.00$', cell_id)),
         alt = !null)

paired <- wide |> filter(!is.na(rej_A4), !is.na(rej_A5))

cell_tab <- paired |>
  group_by(family, source, cell_id, N, c_bm, design, null, ref) |>
  summarise(n = n(), A4 = mean(rej_A4), A5 = mean(rej_A5),
            diff = mean(rej_A5 - rej_A4),
            se_diff = sd(rej_A5 - rej_A4) / sqrt(n),
            kappa_A4 = mean(std_error_A4) / sd(estimate_A4),
            kappa_A5 = mean(std_error_A5) / sd(estimate_A5),
            .groups = 'drop')

pool <- function(d, label) {
  if (nrow(d) == 0) return(NULL)
  u <- d |> group_by(source, rep) |>
    summarise(a4 = mean(rej_A4), a5 = mean(rej_A5), .groups = 'drop')
  tibble(quantity = label, cells = n_distinct(d$cell_id),
         trials = nrow(d), A4 = mean(u$a4), A5 = mean(u$a5),
         diff = mean(u$a5 - u$a4),
         se_diff = sd(u$a5 - u$a4) / sqrt(nrow(u)),
         mcse_A4 = sqrt(mean(u$a4) * (1 - mean(u$a4)) / nrow(d)))
}
fam_tab <- paired |> group_by(family) |>
  group_map(function(d, k) bind_rows(
    pool(filter(d, null), 'size'),
    pool(filter(d, ref), 'power (reference alternative)'),
    pool(filter(d, alt), 'power (all alternatives)')) |>
      mutate(family = k$family, .before = 1)) |>
  bind_rows()

cat('\nFamily level (paired differences A5 minus A4):\n')
print(as.data.frame(fam_tab |> mutate(across(where(is.double), ~ round(.x, 4)))),
      row.names = FALSE)

cat('\nCells where A5 power differs from A4 by more than 2 paired SE:\n')
sig <- cell_tab |> filter(!null) |>
  summarise(.by = family, alt_cells = n(),
            gain_pos = sum(diff > 2 * se_diff),
            gain_neg = sum(diff < -2 * se_diff),
            min_diff = min(diff), max_diff = max(diff))
print(as.data.frame(sig |> mutate(across(where(is.double), ~ round(.x, 3)))),
      row.names = FALSE)

cat('\nNull cells: size of A4 and A5 outside 0.04-0.06, and worst cells:\n')
nl <- cell_tab |> filter(null)
print(as.data.frame(nl |>
  summarise(.by = family, null_cells = n(),
            A4_out_band = sum(A4 < 0.04 | A4 > 0.06),
            A5_out_band = sum(A5 < 0.04 | A5 > 0.06),
            A4_max = max(A4), A5_max = max(A5), A4_min = min(A4),
            A5_min = min(A5), max_size_diff = max(diff),
            min_size_diff = min(diff)) |>
  mutate(across(where(is.double), ~ round(.x, 3)))), row.names = FALSE)

cat('\nSE/SD ratio (kappa), mean over cells:\n')
print(as.data.frame(cell_tab |>
  summarise(.by = c(family, null), A4 = mean(kappa_A4), A5 = mean(kappa_A5)) |>
  arrange(family, null) |> mutate(across(where(is.double), ~ round(.x, 3)))),
  row.names = FALSE)

out <- dirname(file.path(dir, 'x'))
write.csv(fam_tab, file.path(out, 'a5-family.csv'), row.names = FALSE)
write.csv(cell_tab, file.path(out, 'a5-cell.csv'), row.names = FALSE)
cat(sprintf('\nWritten: %s/a5-family.csv, a5-cell.csv\n', out))
