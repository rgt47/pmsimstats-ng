## analysis/scripts/carryover-sensitivity/76-ladder-baseline-summary.R
##
## Size and power of each ladder analysis with the baseline row (b)
## against the same analysis without it, from the run of script 75:
## A0b against A0b, A2b against A2b, A3b against A3b (and A1b against A1b
## when the run of script 75 --a1 is present). When the run of
## script 59 is present, A4b (its A5) against A4b is added on the same
## trials, so the whole ladder is in one table.
##
## Pooling follows 60-a5-summary.R: size pools the null cells of a
## family; power pools the family's reference alternative (family 1
## c_bm 0.45 at t_half 1; 2 c_bm 0.25; 3 c_bm 0.30; 4 c_bm 0.45; 5 c_bm
## 0.45) and, separately, all alternatives. Differences are paired on the
## trial; the SE is that of the per-replicate means within (source,
## replicate) units, because cells within a source share seeds. A trial
## enters a pairing only when both fits returned a p-value. A0b is
## liberal, so its power is not comparable with that of a correctly
## sized test; read its size first.
##
## Usage (repository root):
##   Rscript analysis/scripts/carryover-sensitivity/76-ladder-baseline-summary.R
##     [--dir D] [--a5-dir D5] [--a1-dir D1]
suppressMessages({library(dplyr); library(tidyr); library(purrr)})
args <- commandArgs(trailingOnly = TRUE)
argv <- function(k, d) if (k %in% args) args[which(args == k) + 1] else d
base <- 'analysis/data/carryover-sensitivity/published'
dir <- argv('--dir', file.path(base, 'ladder-baseline'))
a5_dir <- argv('--a5-dir', file.path(base, 'a5-baseline'))
res <- readRDS(file.path(dir, 'all.rds'))
meta <- readRDS(file.path(dir, 'meta.rds'))
cat(sprintf('Run %s; guard pass: %s\n', format(meta$date), meta$guard_pass))

keys <- c('source', 'cell_id', 'rep')
if (file.exists(file.path(a5_dir, 'all.rds'))) {
  a5 <- readRDS(file.path(a5_dir, 'all.rds')) |>
    mutate(method = recode(method, A5 = 'A4b')) |>
    semi_join(distinct(res, source, cell_id), by = c('source', 'cell_id'))
  res <- bind_rows(res, select(a5, any_of(names(res))))
}

a1_dir <- argv('--a1-dir', file.path(base, 'ladder-baseline-a1'))
if (file.exists(file.path(a1_dir, 'all.rds'))) {
  a1 <- readRDS(file.path(a1_dir, 'all.rds'))
  res <- bind_rows(res, select(a1, any_of(names(res))))
}

pairs <- tibble(without = c('A0b', 'A1b', 'A2b', 'A3b', 'A4b'),
                with = c('A0b', 'A1b', 'A2b', 'A3b', 'A4b')) |>
  filter(with %in% res$method)
ref_cbm <- c(`1` = 0.45, `2` = 0.25, `3` = 0.30, `4` = 0.45, `5` = 0.45)

meta_cols <- res |> distinct(source, cell_id, family, sub, N, c_bm, design) |>
  filter(!is.na(family))
wide <- res |> filter(method %in% c(pairs$without, pairs$with)) |>
  mutate(rej = as.numeric(p_value < 0.05)) |>
  select(all_of(keys), method, rej, estimate, std_error) |>
  pivot_wider(names_from = method, values_from = c(rej, estimate, std_error)) |>
  inner_join(meta_cols, by = c('source', 'cell_id')) |>
  mutate(null = c_bm == 0,
         ref = c_bm == ref_cbm[family] & !null &
           (family != '1' | grepl('t1.00$', cell_id)),
         alt = !null)

pool <- function(d, a, b, label) {
  d <- d[!is.na(d[[paste0('rej_', a)]]) & !is.na(d[[paste0('rej_', b)]]), ]
  if (nrow(d) == 0) return(NULL)
  u <- d |> group_by(source, rep) |>
    summarise(x = mean(.data[[paste0('rej_', a)]]),
              y = mean(.data[[paste0('rej_', b)]]), .groups = 'drop')
  tibble(quantity = label, analysis = a, with_row = b, cells = n_distinct(d$cell_id),
         trials = nrow(d), without = mean(u$x), with = mean(u$y),
         diff = mean(u$y - u$x),
         se_diff = sd(u$y - u$x) / sqrt(nrow(u)))
}
fam_tab <- wide |> group_by(family) |>
  group_map(function(d, k) {
    pmap_dfr(pairs, function(without, with) bind_rows(
      pool(filter(d, null), without, with, 'size'),
      pool(filter(d, ref), without, with, 'power (reference alternative)'),
      pool(filter(d, alt), without, with, 'power (all alternatives)'))) |>
      mutate(family = k$family, .before = 1)
  }) |> bind_rows()
show <- function(x) print(as.data.frame(x |>
  mutate(across(where(is.double), ~ round(.x, 4)))), row.names = FALSE)
cat('\nFamily level (with baseline row minus without):\n')
show(fam_tab)

cell_tab <- pmap_dfr(pairs, function(without, with) {
  wide |> filter(!is.na(.data[[paste0('rej_', without)]]),
                 !is.na(.data[[paste0('rej_', with)]])) |>
    group_by(family, source, cell_id, N, c_bm, design, null) |>
    summarise(analysis = without, n = n(),
              without = mean(.data[[paste0('rej_', without)]]),
              with = mean(.data[[paste0('rej_', with)]]),
              diff = with - without,
              se_diff = sd(.data[[paste0('rej_', with)]] -
                             .data[[paste0('rej_', without)]]) / sqrt(n),
              kappa_without = mean(.data[[paste0('std_error_', without)]], na.rm = TRUE) /
                sd(.data[[paste0('estimate_', without)]], na.rm = TRUE),
              kappa_with = mean(.data[[paste0('std_error_', with)]], na.rm = TRUE) /
                sd(.data[[paste0('estimate_', with)]], na.rm = TRUE),
              .groups = 'drop')
})

cat('\nAlternative cells: power gain beyond 2 paired SE, by analysis and family:\n')
show(cell_tab |> filter(!null) |>
  summarise(.by = c(analysis, family), alt_cells = n(),
            gain_pos = sum(diff > 2 * se_diff), gain_neg = sum(diff < -2 * se_diff),
            min_diff = min(diff), max_diff = max(diff)))

cat('\nNull cells: size outside 0.04 to 0.06, and the extremes:\n')
show(cell_tab |> filter(null) |>
  summarise(.by = c(analysis, family), null_cells = n(),
            without_out_band = sum(without < 0.04 | without > 0.06),
            with_out_band = sum(with < 0.04 | with > 0.06),
            without_max = max(without), with_max = max(with),
            without_min = min(without), with_min = min(with)))

cat('\nSE/SD ratio (kappa), mean over cells:\n')
show(cell_tab |> summarise(.by = c(analysis, family, null),
                           without = mean(kappa_without), with = mean(kappa_with)) |>
  arrange(analysis, family, null))

write.csv(fam_tab, file.path(dir, 'ladder-baseline-family.csv'), row.names = FALSE)
write.csv(cell_tab, file.path(dir, 'ladder-baseline-cell.csv'), row.names = FALSE)
cat(sprintf('\nWritten: %s/ladder-baseline-family.csv, ladder-baseline-cell.csv\n', dir))
