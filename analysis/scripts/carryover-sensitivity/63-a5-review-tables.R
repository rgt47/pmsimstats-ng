## analysis/scripts/carryover-sensitivity/63-a5-review-tables.R
##
## Tables 1 to 3 of docs/87: power of A5 minus power of A4 by design and
## sample size (family 1), by cell (family 3), and at the reference
## alternative by family with a linear-interpolation break-even noise
## multiple. Reads the outputs of scripts 59 and 61. A5 at m = 0 is the
## stored A5 of script 59. Differences are paired on the trial; a trial
## enters only when both fits returned a p-value.
##
## Usage (repository root):
##   Rscript analysis/scripts/carryover-sensitivity/63-a5-review-tables.R
suppressMessages({library(dplyr); library(tidyr); library(purrr)})
base <- 'analysis/data/carryover-sensitivity/published'
b <- readRDS(file.path(base, 'a5-baseline/all.rds')) |>
  filter(method %in% c('A4', 'A5')) |>
  mutate(method = recode(method, A5 = 'A5n0'))
nz <- readRDS(file.path(base, 'a5-noise/all.rds')) |>
  filter(method != 'A5n0')
all <- bind_rows(b, select(nz, any_of(names(b)))) |>
  mutate(rej = as.numeric(p_value < 0.05))
wide <- all |>
  select(source, family, cell_id, N, c_bm, design, rep, method, rej) |>
  pivot_wider(names_from = method, values_from = rej)
lv <- c('A5n0', 'A5n0.5', 'A5n1', 'A5n1.5')
ref_cbm <- c(`1` = 0.45, `2` = 0.25, `3` = 0.30, `4` = 0.45, `5` = 0.45)

gain <- function(d) {
  d |> summarise(
    cells = n_distinct(cell_id),
    A4 = mean(A4[!is.na(A4)]),
    across(all_of(lv), ~ mean((.x - A4)[!is.na(.x) & !is.na(A4)])),
    .groups = 'drop')
}
alt <- wide |> filter(c_bm > 0)

t1 <- alt |> filter(family == '1') |> group_by(design, N) |> gain()
cat('\nTable 1: family 1, mean over alternative cells by design and N\n')
print(as.data.frame(t1 |> mutate(across(where(is.double), ~ round(.x, 3)))),
      row.names = FALSE)

t3 <- alt |> filter(family == '3') |> group_by(cell_id) |> gain()
cat('\nTable 3: family 3 by cell\n')
print(as.data.frame(t3 |> mutate(across(where(is.double), ~ round(.x, 3)))),
      row.names = FALSE)

ref <- alt |> mutate(ref = c_bm == ref_cbm[family] &
                       (family != '1' | grepl('t1.00$', cell_id))) |>
  filter(ref)
pool <- function(d) {
  one <- function(l) {
    e <- d[!is.na(d[[l]]) & !is.na(d$A4), ]
    u <- e |> group_by(source, rep) |>
      summarise(x = mean(.data[[l]]), y = mean(A4), .groups = 'drop')
    c(diff = mean(u$x - u$y), a4 = mean(u$y))
  }
  r <- map(lv, one)
  tibble(A4 = r[[1]][['a4']],
         !!!set_names(map(r, ~ .x[['diff']]), lv))
}
t2 <- ref |> group_by(family) |> group_map(function(d, k)
  bind_cols(tibble(family = k$family), pool(d))) |> bind_rows()
ms <- c(0, 0.5, 1, 1.5)
t2$break_even <- pmap_dbl(t2[lv], function(...) {
  g <- c(...)
  i <- which(g[-length(g)] > 0 & g[-1] <= 0)[1]
  if (is.na(i)) return(NA_real_)
  ms[i] + (ms[i + 1] - ms[i]) * g[i] / (g[i] - g[i + 1])
})
cat('\nTable 2: reference alternative by family, with break-even m\n')
print(as.data.frame(t2 |> mutate(across(where(is.double), ~ round(.x, 3)))),
      row.names = FALSE)

out <- file.path(base, 'a5-noise')
write.csv(t1, file.path(out, 'a5-review-table1.csv'), row.names = FALSE)
write.csv(t2, file.path(out, 'a5-review-table2.csv'), row.names = FALSE)
write.csv(t3, file.path(out, 'a5-review-table3.csv'), row.names = FALSE)
cat(sprintf('\nWritten: %s/a5-review-table{1,2,3}.csv\n', out))
