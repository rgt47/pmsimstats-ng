## analysis/scripts/carryover-sensitivity/62-a5-noise-summary.R
##
## Size and power of A5 at each noise multiple of the baseline row
## (script 61), against A4 and the noise-free A5 (script 59), by family.
## Pooling and pairing follow 60-a5-summary.R: size pools the null
## cells, power the reference alternative, paired on the same trial,
## SE from per-replicate means within (source, replicate) units. A trial
## enters a comparison only when both fits returned a p-value.
##
## Usage (repository root):
##   Rscript analysis/scripts/carryover-sensitivity/62-a5-noise-summary.R
suppressMessages({library(dplyr); library(tidyr); library(purrr)})
base <- 'analysis/data/carryover-sensitivity/published'
b <- readRDS(file.path(base, 'a5-baseline/all.rds')) |>
  filter(method %in% c('A4', 'A5')) |>
  mutate(method = recode(method, A5 = 'A5n0'))
nz <- readRDS(file.path(base, 'a5-noise/all.rds')) |>
  filter(method != 'A5n0')
meta <- readRDS(file.path(base, 'a5-noise/meta.rds'))
cat(sprintf('Run %s; guard pass: %s; mean visit SD %.2f\n',
            format(meta$date), meta$guard_pass, mean(nz$s_visit, na.rm = TRUE)))

ref_cbm <- c(`1` = 0.45, `2` = 0.25, `3` = 0.30, `4` = 0.45, `5` = 0.45)
all <- bind_rows(b, select(nz, any_of(names(b)))) |>
  mutate(rej = as.numeric(p_value < 0.05)) |>
  select(source, family, cell_id, c_bm, rep, method, rej)
wide <- all |> pivot_wider(names_from = method, values_from = rej)
lv <- setdiff(grep('^A5n', names(wide), value = TRUE), 'A5n0')
lv <- lv[order(as.numeric(sub('A5n', '', lv)))]
wide <- wide |> mutate(
  null = c_bm == 0,
  ref = c_bm == ref_cbm[family] & !null &
    (family != '1' | grepl('t1.00$', cell_id)))

pool <- function(d, a, b_, label) {
  d <- d[!is.na(d[[a]]) & !is.na(d[[b_]]), ]
  if (nrow(d) == 0) return(NULL)
  u <- d |> group_by(source, rep) |>
    summarise(x = mean(.data[[a]]), y = mean(.data[[b_]]), .groups = 'drop')
  tibble(quantity = label, analysis = a, versus = b_, trials = nrow(d),
         rate = mean(u$x), rate_versus = mean(u$y),
         diff = mean(u$x - u$y),
         se_diff = sd(u$x - u$y) / sqrt(nrow(u)))
}
tab <- wide |> group_by(family) |>
  group_map(function(d, k) {
    rows <- map(c('A5n0', lv), function(a) bind_rows(
      pool(filter(d, null), a, 'A4', 'size'),
      pool(filter(d, ref), a, 'A4', 'power')))
    rows <- c(rows, map(lv, function(a) bind_rows(
      pool(filter(d, null), a, 'A5n0', 'size'),
      pool(filter(d, ref), a, 'A5n0', 'power'))))
    bind_rows(rows) |> mutate(family = k$family, .before = 1)
  }) |> bind_rows()

cat('\nA5 at each noise multiple against A4 (diff = A5 minus A4):\n')
print(as.data.frame(tab |> filter(versus == 'A4') |>
  mutate(across(where(is.double), ~ round(.x, 4)))), row.names = FALSE)
cat('\nA5 at each noise multiple against noise-free A5:\n')
print(as.data.frame(tab |> filter(versus == 'A5n0') |>
  mutate(across(where(is.double), ~ round(.x, 4)))), row.names = FALSE)

cell <- wide |> filter(!null) |> group_by(family, cell_id) |>
  summarise(across(all_of(lv), list(d = ~ mean(.x - A4, na.rm = TRUE)),
                  .names = '{.col}_diff'), .groups = 'drop')
cat('\nAlternative cells where A5 power is below A4 (cell-level diff < 0):\n')
print(as.data.frame(cell |> group_by(family) |>
  summarise(across(ends_with('_diff'), ~ sum(.x < 0)), cells = n())),
  row.names = FALSE)

cal <- nz |> filter(!is.na(estimate)) |>
  mutate(null = c_bm == 0) |>
  group_by(family, null, method, cell_id) |>
  summarise(k = mean(std_error, na.rm = TRUE) / sd(estimate, na.rm = TRUE),
            .groups = 'drop') |>
  group_by(family, null, method) |> summarise(kappa = mean(k), .groups = 'drop')
cat('\nSE/SD ratio by family, null and level:\n')
print(as.data.frame(cal |> pivot_wider(names_from = method, values_from = kappa) |>
  mutate(across(where(is.double), ~ round(.x, 3)))), row.names = FALSE)

out <- file.path(base, 'a5-noise')
write.csv(tab, file.path(out, 'a5-noise-family.csv'), row.names = FALSE)
cat(sprintf('\nWritten: %s/a5-noise-family.csv\n', out))
