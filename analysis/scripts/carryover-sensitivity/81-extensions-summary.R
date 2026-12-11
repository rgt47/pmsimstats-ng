## analysis/scripts/carryover-sensitivity/81-extensions-summary.R
##
## Summary of the four extension studies of docs/79 (items 20, 21, 24
## and 25) fitted with the baseline row (script 79, stored in
## analysis/data/carryover-sensitivity/published/extensions-baseline/).
## Writes two long CSV files that report.Rmd reads:
##
##   summary-cells.csv   one row per study, cell and analysis: the
##                       rejection rate, its Monte Carlo SE and the
##                       fraction of trials that converged.
##   summary-paired.csv  one row per study, cell and contrast: the paired
##                       difference in rejection rate on the same trials
##                       and its SE.
##
## Analyses with the row are A1b to A4b in the stored files. They are
## written A1 to A4 here, since every analysis of the paper includes the
## row. The graded study was fitted with the row only.
##
## Usage (repository root):
##   Rscript analysis/scripts/carryover-sensitivity/81-extensions-summary.R
suppressMessages({library(dplyr); library(tidyr); library(purrr)})
base <- 'analysis/data/carryover-sensitivity/published/extensions-baseline'
studies <- c('mco', 'graded', 'dropout', 'nathist', 'mco4')
alpha <- 0.05

parse_cell <- function(id) {
  kv <- strsplit(strsplit(id, ';', fixed = TRUE)[[1]], '=', fixed = TRUE)
  out <- vapply(kv, `[`, character(1), 2)
  names(out) <- vapply(kv, `[`, character(1), 1)
  as.data.frame(as.list(out), stringsAsFactors = FALSE)
}

load_study <- function(s) {
  r <- readRDS(file.path(base, s, 'all.rds'))
  r <- r |> filter(method %in% paste0('A', 1:4, 'b')) |>
    mutate(analysis = sub('b$', '', method))
  ids <- tibble(cell_id = unique(r$cell_id))
  keys <- map_dfr(ids$cell_id, parse_cell)
  keys$cell_id <- ids$cell_id
  r |> left_join(keys, by = 'cell_id', suffix = c('', '_k')) |>
    mutate(study = s)
}

key_cols <- c('study', 'design', 'N', 'c_bm', 't1half', 'dropout_rate',
              'tv_mult', 'axis', 'analysis_t1half', 'weibull_shape')

d <- map_dfr(studies, load_study)
for (k in setdiff(key_cols, names(d))) d[[k]] <- NA
d <- d |>
  mutate(across(c(N, c_bm, t1half, dropout_rate, tv_mult, analysis_t1half,
                  weibull_shape), \(x) suppressWarnings(as.numeric(x))),
         design = ifelse(is.na(design), NA, design))
d$rej <- as.numeric(d$p_value < alpha)

cells <- d |>
  group_by(across(all_of(c(key_cols, 'cell_id', 'analysis')))) |>
  summarise(n = n(), converged = mean(converged),
            rejection = mean(rej, na.rm = TRUE), .groups = 'drop') |>
  mutate(mcse = sqrt(rejection * (1 - rejection) / n))

w <- d |> select(all_of(key_cols), cell_id, rep, analysis, rej) |>
  pivot_wider(names_from = analysis, values_from = rej)
paired <- bind_rows(
  w |> mutate(contrast = 'A2 - A1', diff = A2 - A1),
  w |> mutate(contrast = 'A3 - A2', diff = A3 - A2),
  w |> mutate(contrast = 'A4 - A2', diff = A4 - A2),
  w |> mutate(contrast = 'A4 - A3', diff = A4 - A3)) |>
  group_by(across(all_of(c(key_cols, 'cell_id', 'contrast')))) |>
  summarise(n = sum(!is.na(diff)), difference = mean(diff, na.rm = TRUE),
            se = sd(diff, na.rm = TRUE) / sqrt(n), .groups = 'drop')

write.csv(cells, file.path(base, 'summary-cells.csv'), row.names = FALSE)
write.csv(paired, file.path(base, 'summary-paired.csv'), row.names = FALSE)
cat(sprintf('cells: %d rows; paired: %d rows\n', nrow(cells), nrow(paired)))
cat('lowest convergence:', format(min(cells$converged), digits = 4), '\n')
