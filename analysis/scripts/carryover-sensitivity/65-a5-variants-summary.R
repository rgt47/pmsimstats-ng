## analysis/scripts/carryover-sensitivity/65-a5-variants-summary.R
##
## Size and power of the A5 variants of script 64 against A4 and against
## A5 at the same baseline noise, by family. A5s frees the biomarker
## effect at baseline; A4c uses baseline as a covariate (docs/45
## Section 6, docs/87). Suffix 0: noise-free baseline; suffix 1: noise at m = 1
## (script 61). Pooling and pairing follow 62-a5-noise-summary.R: size
## pools the null cells of a family, power its reference alternative,
## paired on the trial, SE from per-replicate means within (source,
## replicate) units; a trial enters a comparison only when both fits
## returned a p-value.
##
## Usage (repository root):
##   Rscript analysis/scripts/carryover-sensitivity/65-a5-variants-summary.R
##     [--dir published/a5-variants]
suppressMessages({library(dplyr); library(tidyr); library(purrr)})
args <- commandArgs(trailingOnly = TRUE)
base <- 'analysis/data/carryover-sensitivity/published'
vdir <- if ('--dir' %in% args) args[which(args == '--dir') + 1] else
  file.path(base, 'a5-variants')
b <- readRDS(file.path(base, 'a5-baseline/all.rds')) |>
  filter(method %in% c('A4', 'A5'))
n1 <- readRDS(file.path(base, 'a5-noise/all.rds')) |>
  filter(method == 'A5n1') |> mutate(method = 'A5_1')
v <- readRDS(file.path(vdir, 'all.rds')) |> filter(method != 'A4g')
meta <- readRDS(file.path(vdir, 'meta.rds'))
cat(sprintf('Run %s; guard pass: %s\n', format(meta$date), meta$guard_pass))

ref_cbm <- c(`1` = 0.45, `2` = 0.25, `3` = 0.30, `4` = 0.45, `5` = 0.45)
all <- bind_rows(select(b, any_of(names(v))), select(n1, any_of(names(v))),
                 v) |>
  mutate(method = recode(method, A5 = 'A5_0'),
         rej = as.numeric(p_value < 0.05)) |>
  select(source, family, cell_id, c_bm, rep, method, rej)
wide <- all |> pivot_wider(names_from = method, values_from = rej) |>
  mutate(null = c_bm == 0,
         ref = c_bm == ref_cbm[family] & !null &
           (family != '1' | grepl('t1.00$', cell_id)))

pool <- function(d, a, b_, label) {
  d <- d[!is.na(d[[a]]) & !is.na(d[[b_]]), ]
  if (nrow(d) == 0) return(NULL)
  u <- d |> group_by(source, rep) |>
    summarise(x = mean(.data[[a]]), y = mean(.data[[b_]]), .groups = 'drop')
  tibble(quantity = label, analysis = a, versus = b_, trials = nrow(d),
         rate = mean(u$x), rate_versus = mean(u$y), diff = mean(u$x - u$y),
         se_diff = sd(u$x - u$y) / sqrt(nrow(u)))
}
pairs <- tribble(
  ~a,      ~b_,
  'A5_0',  'A4',
  'A5s0',  'A4',   'A5s0', 'A5_0',
  'A4c0',  'A4',   'A4c0', 'A5_0',
  'A5_1',  'A4',
  'A5s1',  'A4',   'A5s1', 'A5_1',
  'A4c1',  'A4',   'A4c1', 'A5_1')
tab <- wide |> group_by(family) |>
  group_map(function(d, k) {
    pmap_dfr(pairs, function(a, b_) bind_rows(
      pool(filter(d, null), a, b_, 'size'),
      pool(filter(d, ref), a, b_, 'power'))) |>
      mutate(family = k$family, .before = 1)
  }) |> bind_rows()
show <- function(x) print(as.data.frame(x |>
  mutate(across(where(is.double), ~ round(.x, 4)))), row.names = FALSE)
cat('\nAgainst A4 (diff = analysis minus A4):\n')
show(tab |> filter(versus == 'A4'))
cat('\nAgainst A5 at the same noise level (diff = analysis minus A5):\n')
show(tab |> filter(versus %in% c('A5_0', 'A5_1')))

cell <- wide |> filter(!null) |> group_by(family, cell_id) |>
  summarise(across(c(A5_0, A5s0, A4c0, A5_1, A5s1, A4c1),
                   ~ mean(.x - A4, na.rm = TRUE)), .groups = 'drop')
cat('\nAlternative cells where the analysis is below A4 (cell-level diff < 0):\n')
show(cell |> group_by(family) |>
  summarise(across(c(A5_0, A5s0, A4c0, A5_1, A5s1, A4c1), ~ sum(.x < 0)),
            cells = n()))

cal <- v |> filter(!is.na(estimate)) |> mutate(null = c_bm == 0) |>
  bind_rows(b |> filter(!is.na(estimate)) |> mutate(null = c_bm == 0) |>
              mutate(method = recode(method, A5 = 'A5_0'))) |>
  group_by(family, null, method, cell_id) |>
  summarise(k = mean(std_error, na.rm = TRUE) / sd(estimate, na.rm = TRUE),
            .groups = 'drop') |>
  group_by(family, null, method) |> summarise(kappa = mean(k), .groups = 'drop')
cat('\nSE/SD ratio by family and null:\n')
show(cal |> pivot_wider(names_from = method, values_from = kappa))

write.csv(tab, file.path(vdir, 'a5-variants-family.csv'), row.names = FALSE)
cat(sprintf('\nWritten: %s/a5-variants-family.csv\n', vdir))
