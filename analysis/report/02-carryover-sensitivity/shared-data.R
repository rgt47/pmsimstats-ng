## analysis/report/02-carryover-sensitivity/shared-data.R
##
## Data loading and helpers shared by report.Rmd, summary.Rmd and
## supplement.Rmd of paper 02. Reads stored data only. Each document
## sources it after loading tibble, dplyr, tidyr and knitr.


## Display names. Stored values stay E1/E2/E3/E7/E9 and their cr2
## variants everywhere; only the display layer maps them to G1-G9.
source(here::here(
  'analysis/scripts/carryover-sensitivity/spec-labels.R'))

## Parameter set, from PAPER02_PARAMS (p02-sources.R): published
## (Hendrickson et al.'s values, set 1) by default, or simcore2026
## (set 2). Every stored run and derived file below is read through it.
source(here::here('analysis/scripts/carryover-sensitivity/p02-sources.R'))

## Column alignment for knitr::kable: 'r' for a column whose entries
## are all numbers, 'l' otherwise. Most table cells are preformatted
## strings ('0.457 (0.011)', '566 (551--582)', '-0.0020 to +0.0035'),
## which kable would left-align by type. A cell counts as numeric when
## nothing but numbers, signs, brackets, separators and the words
## 'to'/'of' remains; blanks and dashes are ignored.
num_align <- function(x) {
  is_num_cell <- function(s) {
    s <- gsub('\\$\\^\\{?[a-z]\\}?\\$|\\$[-+]\\$|\\\\%', '', s)
    s <- gsub('[-+]?[0-9][0-9,]*(\\.[0-9]+)?', '#', s)
    s <- gsub('\\b(to|of)\\b|[-+%(),[:space:]]', '', s)
    grepl('^#+$', s)
  }
  vapply(x, function(col) {
    if (is.numeric(col)) return('r')
    v <- trimws(as.character(col))
    v <- v[!is.na(v) & !v %in% c('', '--', '---', '-', 'n/e')]
    if (length(v) > 0 && all(is_num_cell(v))) 'r' else 'l'
  }, character(1), USE.NAMES = FALSE)
}
kable_r <- function(x, ...) knitr::kable(x, align = num_align(x), ...)
## A fixed-width numeric column (column_spec(width =) would make it
## ragged-right): pass as column_spec(latex_column_spec = rcol('1cm')).
## kableExtra consumes one level of backslashes, hence the doubling;
## with single ones the spec is mangled and later column widths drop.
rcol <- function(w) sprintf('>{\\\\raggedleft\\\\arraybackslash}p{%s}', w)
pub <- p02_published()

## Data loaded once for the tables below.
grid <- readRDS(here::here(if (pub) 'analysis/data/02-grid-summary-published.rds'
                           else 'analysis/data/02-grid-summary.rds'))$summary
## The mean-moderation half of the factorial grid exists under
## parameter set 2 (simcore2026) only, so its comparison reads that
## set's grid whichever set is active.
grid_s2 <- readRDS(here::here('analysis/data/02-grid-summary.rds'))$summary
stopifnot(any(grid_s2$dgp_arch == 'mean_moderation'))
s27  <- readRDS(file.path(p02_run('tier1-g-vs-f-e0'), 'summary.rds'))
s21  <- readRDS(file.path(p02_run('g-vs-f-comparison'), 'summary.rds'))
sgf  <- p02_gapfill_summary()

if (pub) {
## Published set: G10 (A4) and G9 were fitted in the runs themselves.
## The objects the backfill supplies under simcore2026 are built from
## the runs, over the same cells the backfill covered: job 27, the four
## Stage 4 scenario cells, the gap-fill cells (patient-level dropout,
## size, shape, half-life, rho) and block S. In the cells whose runs
## fitted G10 every replicate counts, so the guard holds trivially;
## block S is guarded below.
bf_meth <- c('E7cr2', 'E7null_cr2')
bf_cols <- c('source', 'cell_id', 'rep', 'method', 'h', 'estimate',
             'std_error', 'p_value', 'converged', 't', 'family', 'sub',
             'N', 'c_bm', 'design')
gvf_ids <- c('shapemis_alt', 'shapemis_null', 't1hifhi_alt', 't1hifhi_null')
gf_keep <- sgf |>
  distinct(cell_id, sub, N, c_bm, dropout_per) |>
  filter(sub %in% c('A1-dropout', 'A2-size', 'B1-shape', 'B2-halflife',
                    'B4-rho'),
         sub != 'A1-dropout' | dropout_per == 'patient') |>
  select(-dropout_per)
## Block S was run without G10. 36-run-referee-variants.R --add-g10
## refitted it on the same trials (block-S-g10); its G9 must reproduce
## the stored block-S G9, the same guard the simcore2026 backfill uses.
rvS_dir <- p02_rv('S')
rvS_guard <- readRDS(file.path(rvS_dir, 'all.rds')) |>
  filter(method == 'E7cr2') |>
  select(cell_id, rep, est_new = estimate) |>
  inner_join(readRDS(file.path(p02_run('referee-variants/block-S'),
                               'all.rds')) |>
               filter(method == 'E7cr2') |>
               select(cell_id, rep, est_stored = estimate),
             by = c('cell_id', 'rep')) |>
  mutate(source = 'rvS', abs_diff = abs(est_new - est_stored),
         match = (is.na(est_new) & is.na(est_stored)) |
           (!is.na(abs_diff) & abs_diff < 1e-6))
bf_all <- bind_rows(
  readRDS(file.path(p02_run('tier1-g-vs-f-e0'), 'all.rds')) |>
    filter(method %in% bf_meth) |>
    mutate(source = 't1', sub = NA_character_),
  readRDS(file.path(p02_run('g-vs-f-comparison'), 'all.rds')) |>
    filter(method %in% bf_meth, cell %in% gvf_ids) |>
    mutate(source = 'gvf', cell_id = cell, sub = NA_character_,
           N = 70, c_bm = ifelse(grepl('_alt$', cell), 0.25, 0),
           design = 'Hybrid'),
  p02_gapfill_all() |>
    filter(method %in% bf_meth) |>
    select(-any_of(c('sub', 'N', 'c_bm', 'design'))) |>
    inner_join(gf_keep, by = 'cell_id') |>
    mutate(source = 'gf', design = 'Hybrid'),
  readRDS(file.path(rvS_dir, 'all.rds')) |>
    filter(method %in% bf_meth) |>
    mutate(source = 'rvS', sub = NA_character_, design = 'Hybrid',
           N = as.numeric(sub('.*-N(\\d+).*', '\\1', cell_id)),
           c_bm = as.numeric(sub('.*-cbm([0-9.]+).*', '\\1', cell_id)))) |>
  mutate(family = as.character(family)) |>
  select(any_of(bf_cols))
stopifnot(!anyNA(bf_all$c_bm), !anyNA(bf_all$N))
## As in the simcore2026 backfill, a block-S replicate whose refitted G9
## does not reproduce the stored G9 is dropped.
bf_all <- bf_all |>
  anti_join(rvS_guard |> filter(!match) |> select(source, cell_id, rep),
            by = c('source', 'cell_id', 'rep'))
bf_sum <- bf_all |>
  group_by(source, family, sub, cell_id, N, c_bm, design, method) |>
  summarise(reject = mean(p_value[converged & !is.na(p_value)] < 0.05),
            n = sum(converged & !is.na(p_value)),
            mcse = sqrt(reject * (1 - reject) / n),
            nonconv = sum(!converged),
            mean_se = mean(std_error, na.rm = TRUE),
            emp_se = sd(estimate, na.rm = TRUE),
            kappa = mean_se / emp_se, .groups = 'drop')
bf_guard <- bf_all |> filter(method == 'E7cr2', source != 'rvS') |>
  distinct(source, cell_id, rep) |> mutate(match = TRUE) |>
  bind_rows(rvS_guard |> select(source, cell_id, rep, match))
stopifnot(nrow(rvS_guard) == 2000, mean(rvS_guard$match) > 0.99)
bf_rej <- function(src, m, ...) {
  d <- bf_sum |> filter(source == src, method == m, ...)
  stopifnot(nrow(d) == 1)
  d$reject
}
bf_mean_est <- bf_all |>
  filter(method == 'E7null_cr2') |>
  group_by(source, cell_id) |>
  summarise(mean_est = mean(estimate, na.rm = TRUE), .groups = 'drop')
bf_gvf <- bf_sum |>
  filter(source == 'gvf', method == 'E7null_cr2') |>
  transmute(cell = cell_id, method, reject)
g21 <- function(cell_id, m) s21$reject[s21$cell == cell_id & s21$method == m]
g21b <- g21
bf_ok <- bf_guard |> filter(match) |> select(source, cell_id, rep)
cell_meta27 <- s27 |> distinct(cell_id, panel, design, N, c_bm, t1half)
## Job 27's A4 replicates, as the backfill supplies them under simcore2026.
a27_g10 <- bf_all |> filter(source == 't1', method == 'E7null_cr2') |>
  select(cell_id, rep, method, h, estimate, std_error, p_value,
         converged, t) |>
  left_join(cell_meta27, by = 'cell_id') |>
  mutate(family = 'G')
## In the published runs A4 is already in s27 and sgf.
stopifnot(sum(s27$method == 'E7null_cr2') == 30,
          any(sgf$method == 'E7null_cr2'))
} else {
## G10 fitted afterward to the stored trials of families 1 to 5
## (41-run-g10-backfill.R). The backfill refit of G9 reproduces the
## stored G9 summaries, so its G10 rows sit beside the stored rows.
bf_dir <- here::here('analysis/data/carryover-sensitivity/g10-backfill')
bf_sum <- readRDS(file.path(bf_dir, 'summary.rds'))
bf_all <- readRDS(file.path(bf_dir, 'all.rds'))
bf_guard <- readRDS(file.path(bf_dir, 'guard.rds'))
bf_rej <- function(src, m, ...) {
  d <- bf_sum |> filter(source == src, method == m, ...)
  stopifnot(nrow(d) == 1)
  d$reject
}
bf_mean_est <- bf_all |>
  filter(method == 'E7null_cr2') |>
  group_by(source, cell_id) |>
  summarise(mean_est = mean(estimate, na.rm = TRUE), .groups = 'drop')
bf_gvf <- bf_sum |>
  filter(source == 'gvf', method == 'E7null_cr2') |>
  transmute(cell = cell_id, method, reject)
## One rejection rate of the scenario job (job 21), stored or backfilled.
g21 <- function(cell_id, m) s21$reject[s21$cell == cell_id & s21$method == m]
g21b <- function(cell_id, m) bf_gvf$reject[bf_gvf$cell == cell_id &
                                            bf_gvf$method == m]
sgf_g10 <- bf_sum |>
  filter(source == 'gf', method == 'E7null_cr2') |>
  select(cell_id, method, reject, n, nonconv, mean_se, emp_se, kappa) |>
  left_join(bf_mean_est |> filter(source == 'gf') |> select(-source),
            by = 'cell_id') |>
  left_join(sgf |> filter(method == 'E7cr2') |>
              select(-method, -reject, -n, -nonconv, -mean_est, -mean_se,
                     -emp_se, -kappa),
            by = 'cell_id')
stopifnot(!anyNA(sgf_g10$sub))
sgf <- bind_rows(sgf, sgf_g10)
## G10 (A4) on the job-27 trials (backfill source t1), added beside the
## stored analyses of the 30-cell grid. Replicates whose G9 refit failed
## the pairing guard are dropped, as in 37-ladder-tables-figures.R.
bf_ok <- bf_guard |> filter(match) |> select(source, cell_id, rep)
cell_meta27 <- s27 |> distinct(cell_id, panel, design, N, c_bm, t1half)
a27_g10 <- bf_all |>
  filter(source == 't1', method == 'E7null_cr2') |>
  semi_join(bf_ok, by = c('source', 'cell_id', 'rep')) |>
  select(cell_id, rep, method, h, estimate, std_error, p_value,
         converged, t) |>
  left_join(cell_meta27, by = 'cell_id') |>
  mutate(family = 'G')
s27_g10 <- a27_g10 |>
  filter(converged, !is.na(p_value)) |>
  group_by(cell_id, panel, design, N, c_bm, t1half, family, method) |>
  summarise(reject = mean(p_value < 0.05), n = n(), .groups = 'drop')
stopifnot(nrow(s27_g10) == 30, !anyNA(s27_g10$t1half))
s27 <- bind_rows(s27, s27_g10)
}
## One rejection rate from the gap-fill summary; the dots are filter
## conditions and must identify exactly one cell.
gf <- function(sub_, m, ...) {
  d <- sgf |> filter(sub == sub_, method == m, ...)
  stopifnot(nrow(d) == 1)
  d$reject
}

## One column of the 2,000-replicate size diagnostic (A2-size cells)
## for one method, and a formatted range (referee report 2026-11-08,
## m14: inline instead of hard-coded).
a2v <- function(m, col, n = c(35, 70)) {
  x <- sgf[[col]][sgf$sub == 'A2-size' & sgf$method == m & sgf$N %in% n]
  stopifnot(length(x) > 0)
  x
}
rngf <- function(x, d = 3) sprintf(paste0('%.', d, 'f to %.', d, 'f'),
                                   min(x), max(x))
## G1 and G3 (working-covariance standard error) in the rho = 0.9
## cells of the serial-correlation grid, at c_bm = cb.
rho9 <- function(col, cb) {
  x <- sgf[[col]][sgf$sub == 'B4-rho' & sgf$rho == 0.9 &
                    sgf$c_bm == cb & sgf$method == 'E1']
  stopifnot(length(x) == 2)
  x
}

## Method display labels shared by the tables.
m_lab <- c(E0 = 'E0', E1 = 'G1', E3 = 'G2', E2 = 'G3', E7 = 'G4',
           E9 = 'G5', E1cr2 = 'G6', E3cr2 = 'G7', E2cr2 = 'G8',
           E7cr2 = 'G9', E7null_cr2 = 'G10')
## Tables show the paper 02 short list (A0-A4) only.
focus <- c('E0', 'E1', 'E1cr2', 'E2cr2', 'E7null_cr2')
focus_cols <- a_order
design_lab <- c(CO = 'CO', Hybrid = 'Hybrid', OLBDC = 'OL+BDC')
fmt3 <- function(x) ifelse(is.na(x), '--', sprintf('%.3f', x))
## Reanalysis of the per-replicate output for the 2026-10-27 referee
## report (34-referee-reanalysis.R); the tables that use it are
## skipped if the files are absent.
rr_dir <- p02_derived('referee-reanalysis')
## Files that already hold both parameter sets (sample-size refits).
rr_both <- here::here('analysis/data/carryover-sensitivity/referee-reanalysis')
has_rr <- file.exists(file.path(rr_dir, 'm2-pooled-size.csv'))
g9_pooled <- if (has_rr) read.csv(file.path(rr_dir, 'm2-pooled-size.csv')) else NULL
## G9 null rejection by the half-life it selected (four A2 cells).
g9h <- if (has_rr) g9_pooled[g9_pooled$item == 'G9 conditional on selected h', ] else NULL
## The four referee-variant runs (36-run-referee-variants.R, simrun
## jobs 34 to 37 on zeus, 2026-10-27), one directory per block.
rv_read <- function(block, what) {
  f <- file.path(p02_rv(block), paste0(what, '.rds'))
  if (file.exists(f)) readRDS(f) else NULL
}
has_rv <- !is.null(rv_read('N', 'summary'))
rv_lab <- c(E2cr2 = 'G8', E7null_cr2 = 'G10', E7cr2 = 'G9')
## E3fix_cr2 is the G8 formula at a fixed analysis half-life (0.25 or
## 1 week) instead of the true one (referee report 2026-11-08, M3).
rv_name <- function(m, h) ifelse(m == 'E3fix_cr2',
                                 sprintf('Fixed %g', h), rv_lab[m])
rv_ord <- c('G8', 'G10', 'G9', 'Fixed 0.25', 'Fixed 1')
## Paper 02 tables show the short list only: A3 (G8) and A4 (G10).
rv_tab_m <- c('E2cr2', 'E7null_cr2')
## Block N also holds null cells with a prognostic placebo pathway
## (c_pb = 0.3), which belong to the companion paper.
rvN <- rv_read('N', 'summary')
if (!is.null(rvN)) rvN <- rvN |> filter(c_pb == 0)
rvA <- rv_read('A', 'summary'); rvS <- rv_read('S', 'summary')

## With-row fits (scripts 59 and 75). Every analysis of this paper
## includes the baseline row. The per-cell summaries of the runs hold the
## fits without it, so the rows of A0 to A4 (stored codes E0, E1, E1cr2,
## E2cr2, E7null_cr2) are replaced here by the with-row values, cell by
## cell. Cells and analyses that have no with-row fit keep their stored
## rows and are the plain-fit parts of the paper (the factorial grid, the
## sample-size study, the isolation and chain analyses).
row_code <- c(A0b = 'E0', A1b = 'E1', A2b = 'E1cr2', A3b = 'E2cr2',
              A5 = 'E7null_cr2')
row_dir <- here::here('analysis/data/carryover-sensitivity/published')
row_all <- bind_rows(
  readRDS(file.path(row_dir, 'ladder-baseline/all.rds')),
  readRDS(file.path(row_dir, 'ladder-baseline-a1/all.rds')),
  readRDS(file.path(row_dir, 'a5-baseline/all.rds'))) |>
  filter(method %in% names(row_code)) |>
  mutate(method = unname(row_code[method]),
         valid = converged & !is.na(p_value))
row_sum <- row_all |>
  group_by(source, cell_id, method) |>
  summarise(reject_row = mean(p_value[valid] < 0.05), n_row = sum(valid),
            nonconv_row = mean(!valid),
            mean_est_row = mean(estimate[valid]),
            mean_se_row = mean(std_error[valid]),
            emp_se_row = sd(estimate[valid]),
            kappa_row = mean(std_error[valid]) / sd(estimate[valid]),
            .groups = 'drop')
overlay_row <- function(d, src, key) {
  r <- row_sum |> filter(source == src) |> rename(!!key := cell_id)
  d <- d |> left_join(r |> select(-source), by = c(key, 'method'))
  hit <- !is.na(d$reject_row)
  d$reject[hit] <- d$reject_row[hit]
  d$n[hit] <- d$n_row[hit]
  for (v in c('nonconv', 'mean_est', 'mean_se', 'emp_se', 'kappa'))
    if (v %in% names(d)) d[[v]][hit] <- d[[paste0(v, '_row')]][hit]
  d |> select(-ends_with('_row'))
}
s27 <- overlay_row(s27, 't1', 'cell_id')
s21 <- overlay_row(s21, 'gvf', 'cell')
sgf <- overlay_row(sgf, 'gf', 'cell_id')
if (!is.null(rvS)) rvS <- overlay_row(rvS, 'rvS', 'cell_id')
rvNp <- rv_read('N', 'paired')
if (!is.null(rvNp)) rvNp <- rvNp |> filter(cell_id %in% rvN$cell_id)
rvAp <- rv_read('A', 'paired')
rv_cell <- function(d, m, ...) {
  x <- d |> filter(method == m, ...)
  stopifnot(nrow(x) == 1)
  x
}

## Isolation block (38-run-e0-isolation.R, checked by
## 39-check-e0-isolation.R; simrun job 42). Paired step differences
## are computed from the per-replicate file.
iso_dir <- p02_run('e0-isolation')
iso <- readRDS(file.path(iso_dir, 'summary.rds'))
iso_all <- readRDS(file.path(iso_dir, 'all.rds'))
stopifnot(nrow(iso) == 150, nrow(iso_all) == 150000)

## Analysis-ladder tables and figures (37-ladder-tables-figures.R).
## The script reads stored data only. This document reads its CSV
## files and recomputes nothing.
lad_dir <- p02_derived('ladder-predictive-row')
lad_long <- read.csv(file.path(lad_dir, 'ladder-long.csv'),
                     stringsAsFactors = FALSE)
lad_A  <- read.csv(file.path(lad_dir, 'ladder-table-A.csv'),
                   stringsAsFactors = FALSE, check.names = FALSE)
lad_An <- read.csv(file.path(lad_dir, 'ladder-table-A-numeric.csv'),
                   stringsAsFactors = FALSE)
lad_B  <- read.csv(file.path(lad_dir, 'ladder-table-B.csv'),
                   stringsAsFactors = FALSE)
lad_C  <- read.csv(file.path(lad_dir, 'ladder-table-C.csv'),
                   stringsAsFactors = FALSE)
lad_fam <- lad_long |> filter(level == 'family')
## Steps that exist only in the ladder fitted without the baseline row:
## the isolation analyses (E0n, E0nc, E1nc) and the selection variant
## (G10 to G9). The with-row ladder above has no such steps.
lad_An_plain <- read.csv(file.path(p02_derived('ladder-predictive'),
                                   'ladder-table-A-numeric.csv'),
                         stringsAsFactors = FALSE)
incp <- function(step, f = '1', w = 'power_diff') {
  x <- lad_An_plain |> filter(step_id == step, family == f)
  stopifnot(nrow(x) == 1)
  x[[w]]
}
incp_rng <- function(step, w = 'power_diff') {
  x <- (lad_An_plain |> filter(step_id == step))[[w]]
  stopifnot(length(x) > 0, !anyNA(x))
  sprintf('%+.3f to %+.3f', min(x), max(x))
}
## One family-level value (size, power, kappa, coverage) of an
## analysis. The filter must identify exactly one row.
lv <- function(a, q, f = '1', w = 'value') {
  x <- lad_fam |> filter(analysis == a, quantity == q, family == f)
  stopifnot(nrow(x) == 1)
  x[[w]]
}
## One paired increment between adjacent analyses, from the numeric
## copy of Table A. `w` is size_diff, size_se, power_diff or power_se.
inc <- function(step, f = '1', w = 'power_diff') {
  x <- lad_An |> filter(step_id == step, family == f)
  stopifnot(nrow(x) == 1)
  x[[w]]
}
## The range over families of one paired increment, formatted.
inc_rng <- function(step, w = 'power_diff') {
  x <- (lad_An |> filter(step_id == step))[[w]]
  stopifnot(length(x) > 0, !anyNA(x))
  sprintf('%+.3f to %+.3f', min(x), max(x))
}
## Cell-level power of an analysis in family 1, pooled over the cells
## of one design (weighted by replicates).
cell_pw <- function(d, a) {
  x <- lad_long |> filter(level == 'cell', family == '1',
                          quantity == 'power', analysis == a,
                          sub(' .*', '', scenario) == d)
  stopifnot(nrow(x) > 0)
  weighted.mean(x$value, x$n)
}
fam_ids <- c('1', '2', '3', '4', '5')
stopifnot(setequal(setdiff(unique(lad_fam$family), '1iso'), fam_ids))
fam_size <- function(a) {
  x <- lad_fam |> filter(analysis == a, quantity == 'size')
  setNames(x$value, x$family)
}
f3 <- function(x) sprintf('%.3f', x)
## Integer with a thousands separator, for sample sizes in tables.
bigm <- function(x) formatC(as.integer(x), big.mark = ',', format = 'd')
fs3 <- function(x) sprintf('%+.3f', x)
lag_mean_g2 <- grid |>
  filter(dgp_arch == 'mvn', carryover_form %in% c('exponential', 'weibull'),
         !(carryover_form == 'weibull' & weibull_shape == 1),
         spec %in% c('E1', 'E3')) |>
  select(design, N, c_bm, t1half, carryover_form, weibull_shape, spec,
         power) |>
  pivot_wider(names_from = spec, values_from = power) |>
  summarise(m = mean(E3 - E1)) |> pull(m)
## Hybrid-only headline (referee report 2026-11-08, M7): G10 against
## G6, the simplest correctly sized analysis that needs no half-life,
## over the Hybrid alternative cells of families 1 to 4 (families 5
## and S have no G6). Same trials, so the cell differences are paired.
hy_cells <- lad_long |>
  filter(level == 'cell', quantity == 'power', family %in% c('1', '2', '3', '4'),
         analysis %in% c('G6', 'G10'),
         family != '1' | sub(' .*', '', scenario) == 'Hybrid') |>
  select(family, cell_group, analysis, value) |>
  pivot_wider(names_from = analysis, values_from = value) |>
  mutate(d = G10 - G6)
stopifnot(!anyNA(hy_cells$d))
hy_d_mean <- mean(hy_cells$d)
hy_below <- sum(hy_cells$d < 0)
hy_min <- min(hy_cells$d)
hy_max <- max(hy_cells$d)
## Size of G10 against the oracle in family S (independent seeds), with
## the 90 percent interval of the equivalence test (M6).
eqS <- lad_An |> filter(step_id == 'G8>G10', family == 'S')
eqS_lo <- eqS$size_diff - qnorm(0.95) * eqS$size_se
## Families in which the A4 minus A3 size interval lies inside the +-0.01
## margin, for the abstract; the full table (eq, eq10) is built in report.Rmd.
eq_fam_in <- lad_An |>
  filter(step_id == 'G8>G10') |>
  mutate(ok = size_diff - qnorm(0.95) * size_se > -0.01 &
              size_diff + qnorm(0.95) * size_se < 0.01)
eqS_hi <- eqS$size_diff + qnorm(0.95) * eqS$size_se
## The with-row ladder has no family S (no with-row fits of block A), so
## eqS is empty and its checks are skipped.
stopifnot(nrow(eqS) <= 1, nrow(eqS) == 0 || (eqS_lo > -0.01 && eqS_hi < 0.01))
## OL+BDC CR2 check at 5,000 null datasets per cell, this paper's
## parameter set (analysis/data/cr2-olbdc-check/; the -published/
## directory beside it holds the same check under the starting values).
olb <- read.csv(here::here(if (pub) 'analysis/data/cr2-olbdc-check-published/summary.csv'
                            else 'analysis/data/cr2-olbdc-check/summary.csv')) |>
  filter(setting == 'p02', design == 'OLBDC', variant == 'g6')
stopifnot(nrow(olb) == 2, setequal(olb$N, c(35, 70)))
## kappa with the root-mean-square SE against the mean-SE kappa used
## throughout, CR2 analyses, by family and role (37-ladder-tables-
## figures.R, ladder-kappa-rms.csv; referee report 2026-11-08, m13).
krms <- read.csv(file.path(lad_dir, 'ladder-kappa-rms.csv')) |>
  filter(analysis %in% c('G6', 'G8', 'G9', 'G10'))
krms_d <- krms$kappa_rms - krms$kappa
## The text states that G9 stays the lowest of the four in every family
## and role, and below one at the alternatives, under either summary.
krms_g9 <- krms |>
  group_by(family, role) |>
  summarise(g9_low = all(kappa[analysis == 'G9'] <= kappa) &&
              all(kappa_rms[analysis == 'G9'] <= kappa_rms),
            .groups = 'drop')
krms_g10_alt_rms <- krms$kappa_rms[krms$analysis == 'G10' & krms$role == 'alt']
## The with-row ladder has no G9 (side analysis), so the G9 checks apply
## only when G9 rows exist.
stopifnot(all(krms_d > 0), max(krms_d) < 0.04,
          !any(krms$analysis == 'G9') || all(krms_g9$g9_low),
          all(krms$kappa_rms[krms$analysis == 'G9' & krms$role == 'alt'] < 1))


## ---- scen-setup (formerly a report.Rmd chunk) ----
null_lab <- c(hybrid_null = 'Hybrid', olbdc_null = 'OL+BDC',
              t1hifhi_null = '$t_{1/2} = 2$ wk',
              shapemis_null = 'Weibull $k = 2$ data')
alt_lab <- c(hybrid_alt = 'Hybrid, $c_{bm} = 0.45$',
             hybrid_alt_lo = 'Hybrid, $c_{bm} = 0.25$',
             olbdc_alt = 'OL+BDC, $c_{bm} = 0.45$',
             t1hifhi_alt = '$t_{1/2} = 2$ wk, $c_{bm} = 0.25$',
             shapemis_alt = 'Weibull $k = 2$ data, $c_{bm} = 0.25$')
e0_null <- s21$reject[s21$method == 'E0' & s21$cell %in% names(null_lab)]
n6 <- s27 |> filter(c_bm == 0)
e0_6 <- n6$reject[n6$method == 'E0']
g1_6 <- n6$reject[n6$method == 'E1']

## ---- iso-numbers (formerly a report.Rmd chunk) ----
iso_lab <- c(E0 = 'A0', E0n = 'E0n', E0nc = 'E0nc', E1nc = 'E1nc',
             E1 = 'A1')
iso_rep <- unique(iso$n[iso$method != 'E0nc'])
stopifnot(length(iso_rep) == 1,
          all(iso$nonconv[iso$method != 'E0nc'] == 0),
          setequal(as.character(unique(iso$method)), names(iso_lab)))
iso_nc_max <- max(iso_rep - iso$n)
iso_rw <- iso_all |>
  mutate(rej = ifelse(converged & !is.na(p_value), p_value < 0.05, NA)) |>
  select(cell_id, design, N, c_bm, t1half, rep, method, rej) |>
  pivot_wider(names_from = method, values_from = rej)
iso_pw <- iso_all |>
  select(cell_id, rep, method, p_value) |>
  pivot_wider(names_from = method, values_from = p_value)
## Software and df method: largest p-value difference between E0 and
## E0n over all replicates.
iso_dp_sw <- max(abs(iso_pw$E0 - iso_pw$E0n), na.rm = TRUE)
## The exclusion rule of E0 drops no patient in this grid.
iso_no_drop <- all(iso_all$n_pat == iso_all$N)
stopifnot(iso_no_drop)
pd <- function(x, y) {
  ok <- !is.na(x) & !is.na(y)
  d <- as.numeric(y[ok]) - as.numeric(x[ok])
  c(mean(d), sd(d) / sqrt(sum(ok)))
}
iso_st <- iso_rw |>
  group_by(design, N, c_bm, t1half) |>
  summarise(car_d = pd(E0n, E0nc)[1], car_se = pd(E0n, E0nc)[2],
            de_d = pd(E0n, E1nc)[1], de_se = pd(E0n, E1nc)[2],
            car1_d = pd(E1nc, E1)[1], car1_se = pd(E1nc, E1)[2],
            .groups = 'drop')
iso_de_null <- iso_st |> filter(c_bm == 0, design != 'CO')
iso_de_alt <- iso_st |> filter(c_bm > 0, design != 'CO')
iso_de_co <- iso_st |> filter(design == 'CO')
stopifnot(all(iso_de_co$de_d == 0))
iso_alt <- iso_st |> filter(c_bm > 0)
iso_gain <- iso_alt |> filter(car_d > 0)
iso_t1 <- iso_alt |> filter(t1half == 1)
## Pooled null rejection rate by design and analysis (over N).
iso_null <- iso_rw |>
  filter(c_bm == 0) |>
  pivot_longer(all_of(names(iso_lab)), names_to = 'method',
               values_to = 'rej') |>
  filter(!is.na(rej)) |>
  group_by(design, method) |>
  summarise(p = mean(rej), n = n(), .groups = 'drop') |>
  mutate(mcse = sqrt(p * (1 - p) / n))
inull <- function(d, m, w = 'p') {
  x <- iso_null |> filter(design == d, method == m)
  stopifnot(nrow(x) == 1)
  x[[w]]
}
iso_k <- function(m, ...) iso |> filter(method == m, c_bm == 0, ...) |>
  pull(kappa)
iso_cell <- function(m, d, nn, cb, th, w) {
  x <- iso |> filter(method == m, design == d, N == nn,
                     abs(c_bm - cb) < 1e-9, abs(t1half - th) < 1e-9)
  stopifnot(nrow(x) == 1)
  x[[w]]
}
iso_ratio <- iso |>
  filter(method %in% c('E0n', 'E0nc')) |>
  select(design, N, c_bm, t1half, method, mean_est, mean_se, emp_sd) |>
  pivot_wider(names_from = method,
              values_from = c(mean_est, mean_se, emp_sd)) |>
  mutate(se_ratio = mean_se_E0nc / mean_se_E0n,
         sd_ratio = emp_sd_E0nc / emp_sd_E0n,
         shrink = 1 - mean_est_E0nc / mean_est_E0n)
iso_shr <- function(d, th) {
  x <- iso_ratio |> filter(c_bm > 0, t1half == th, design %in% d)
  100 * range(x$shrink)
}
pct <- function(x) sprintf('%.0f', x)

## ---- stage4-grid (formerly a report.Rmd chunk) ----
sB <- sgf |>
  filter(block == 'B', sub %in% c('B1-shape', 'B2-halflife', 'B4-rho'),
         method %in% focus) |>
  mutate(level = case_when(
           sub == 'B1-shape' ~ sprintf('Weibull $k = %g$ data', weibull_shape),
           sub == 'B2-halflife' ~ sprintf('$t_{1/2} = %g$ wk', t1half),
           sub == 'B4-rho' ~ sprintf('$\\rho = %g$', rho)),
         Method = to_a(method)) |>
  arrange(match(sub, c('B1-shape', 'B2-halflife', 'B4-rho')),
          weibull_shape, t1half, rho, N)
alt_level <- c('B1-shape' = 0.45, 'B2-halflife' = 0.25, 'B4-rho' = 0.30)
grid_tab <- function(d) d |>
  select(Scenario = level, N, Method, reject) |>
  pivot_wider(names_from = Method, values_from = reject) |>
  select(Scenario, N, all_of(focus_cols)) |>
  mutate(across(-c(Scenario, N), fmt3))
## G10 against G1, G6, G8 and G9 over every alternative cell of the
## three scenario grids.
alt_gfB <- sgf |>
  filter(block == 'B', sub %in% c('B1-shape', 'B2-halflife', 'B4-rho'),
         c_bm > 0,
         method %in% c('E1', 'E1cr2', 'E2cr2', 'E7cr2', 'E7null_cr2')) |>
  select(cell_id, sub, N, t1half, weibull_shape, rho, method, reject) |>
  pivot_wider(names_from = method, values_from = reject) |>
  mutate(d_g1 = E7null_cr2 - E1, d_g6 = E7null_cr2 - E1cr2,
         d_g8 = E7null_cr2 - E2cr2, d_g9 = E7cr2 - E7null_cr2)
stopifnot(!anyNA(alt_gfB$E7null_cr2))

## ---- stage3-null computations (null cells of job 27) ----
## Null rejection by method at the six null cells, for the text.
st3n <- function(m) s27$reject[s27$c_bm == 0 & s27$method %in% m]
st3_g6max <- s27 |> filter(c_bm == 0, method == 'E1cr2') |>
  slice_max(reject, n = 1)
st3_g9g8 <- s27 |> filter(c_bm == 0, method %in% c('E2cr2', 'E7cr2')) |>
  select(design, N, method, reject) |>
  pivot_wider(names_from = method, values_from = reject) |>
  with(max(abs(E7cr2 - E2cr2)))

## ---- stage3-selection computations (A4 selected half-life) ----
## Half-life selected by A4 with the baseline row (a5-baseline/all.rds,
## stored code E7null_cr2 after the relabeling above), per replicate,
## Hybrid cells of the job-27 grid and the supplementary study. The
## 2,000-replicate size cells and the independent-seed runs have no
## with-row fit.
sel_meta <- bind_rows(
  sgf |> distinct(cell_id, t1half),
  cell_meta27 |> filter(design == 'Hybrid') |> distinct(cell_id, t1half))
stopifnot(!anyDuplicated(sel_meta$cell_id))
m9 <- row_all |>
  filter(method == 'E7null_cr2', source %in% c('gf', 't1'),
         unname(design) == 'Hybrid', valid, !is.na(h)) |>
  inner_join(sel_meta, by = 'cell_id') |>
  group_by(true_t1half = t1half, N = unname(N)) |>
  summarise(n = n(), p_0.25 = mean(h == 0.25), p_0.5 = mean(h == 0.5),
            p_1 = mean(h == 1), p_2 = mean(h == 2), .groups = 'drop') |>
  arrange(true_t1half, N)
stopifnot(all(abs(m9$p_0.25 + m9$p_0.5 + m9$p_1 + m9$p_2 - 1) < 1e-9))
m9_05 <- m9 |> filter(true_t1half == 0.5)
m9_1 <- m9 |> filter(true_t1half == 1)

## ---- sample-size study (formerly the ss-setup chunk) ----
## 46-run-sample-size.R (six simrun jobs, 2026-11-11) and
## 47-sample-size-curves.R; 48-reconcile-sample-size-paper01.R compares
## the published Hybrid run with the companion paper's runs.
ss_dir <- here::here('analysis/data/carryover-sensitivity')
ss_n80 <- read.csv(file.path(ss_dir, 'sample-size-n80.csv'))
ss_fit <- read.csv(file.path(ss_dir, 'sample-size-fit.csv'))
ss_sep <- read.csv(file.path(ss_dir, 'sample-size-sepcheck.csv'))
ss_rec <- read.csv(file.path(ss_dir, 'sample-size-reconcile.csv'))
ss_reps <- min(vapply(Sys.glob(file.path(ss_dir, 'sample-size-*-*',
                                         'meta.rds')),
                      function(f) readRDS(f)$reps, numeric(1)))
ssN <- function(p, d, h, cb, a = 'A4', w = 'N80') {
  x <- ss_n80[ss_n80$params == p & ss_n80$design == d &
                ss_n80$t1half == h & abs(ss_n80$c_bm - cb) < 1e-9 &
                ss_n80$analysis == a, ]
  stopifnot(nrow(x) == 1)
  x[[w]]
}
## A2 needs a constant multiple of A4's N within a (set, design, t1/2),
## because the curve model scales with c_bm sqrt(N).
ss_ratio <- ss_n80 |>
  filter(abs(c_bm - 0.3) < 1e-9) |>
  select(params, design, t1half, analysis, N80) |>
  pivot_wider(names_from = analysis, values_from = N80) |>
  mutate(r = A2 / A4)
ssr <- function(d, h) {
  x <- ss_ratio |> filter(design == d, t1half == h)
  lo <- sprintf('%.0f', 100 * (min(x$r) - 1))
  hi <- sprintf('%.0f', 100 * (max(x$r) - 1))
  if (lo == hi) lo else paste(lo, 'to', hi)
}
## The text says A2 needs more N than A4 at a 1-week half-life in
## Hybrid and OL+BDC, and that the two are within a few percent
## elsewhere.
stopifnot(all(ss_ratio$r[ss_ratio$t1half == 1 & ss_ratio$design != 'CO'] > 1.1),
          all(abs(ss_ratio$r[!(ss_ratio$t1half == 1 & ss_ratio$design != 'CO')] - 1) < 0.06))
## The companion paper's A4 runs by serial correlation (Hybrid,
## starting values; 19-g9-planning-and-fig4b.R block N at rho 0.5, 0.7
## and 0.9). c_bm = 0.25 is the value common to all three.
rho_root <- here::here('analysis/data/quick-sim/carryover-closed-form',
                       'published-planning')
rho_n80 <- bind_rows(lapply(c(0.5, 0.7, 0.9), function(r) {
  f <- file.path(rho_root, if (r == 0.7) 'block-N' else
                   file.path(sprintf('rho%.1f', r), 'block-N'), 'n80-g10.csv')
  read.csv(f) |> mutate(rho = r)
})) |>
  filter(abs(c_bm - 0.25) < 1e-9, !extrapolated)
rho_r <- rho_n80 |>
  select(rho, t_half, N80_G) |>
  pivot_wider(names_from = rho, values_from = N80_G, names_prefix = 'r') |>
  mutate(r09 = r0.9 / r0.7, r05 = r0.5 / r0.7)
stopifnot(nrow(rho_r) == 3, !anyNA(rho_r))
## A4 power at the closed-form (E9) N of the companion paper, from the
## same driver's planning block (rho 0.7). Cells whose closed-form N
## exceeded the cap of 400 were run at 400 and are left out of the
## range quoted in the text; Table S15 shows them flagged.
e9_g10 <- read.csv(file.path(rho_root, 'planning-g10.csv')) |>
  filter(N_label == 'N80_E9')
e9_g10_p <- range(e9_g10$power[!e9_g10$capped])
stopifnot(nrow(e9_g10) == 27, sum(!e9_g10$capped) == 20,
          all(e9_g10$power[!e9_g10$capped] > 0.8))
ss_p_ratio <- ss_n80 |>
  filter(analysis == 'A4') |>
  select(params, design, t1half, c_bm, N80) |>
  pivot_wider(names_from = params, values_from = N80) |>
  mutate(r = published / simcore2026)

## Coverage of A3 and A4 in family 1 and family S
## (49-coverage-family1-s.R; referee report 2026-11-14, M2).
m6 <- read.csv(file.path(rr_dir, 'm6-coverage-family1-s.csv'))
m6_cell <- m6 |> filter(level == 'cell')
m6_sum <- m6 |> filter(level == 'summary')
m6_ref <- m6_cell |>
  filter(family == '1', design == 'Hybrid', N == 70, c_bm == 0.45,
         t1half == 1)
stopifnot(nrow(m6_ref) == 2, nrow(m6_sum) == 4)
## The smallest calibration ratio of A4 at any alternative cell with
## stored per-replicate output (families 1 to 4 and S).
k_g10_min <- min(m6_cell$kappa[m6_cell$method == 'G10'])

## Size of A4 and A2 at the large N of the sample-size table
## (46-run-sample-size.R --null; referee report 2026-11-14, M1).
ssnull <- bind_rows(lapply(
  list.files(here::here('analysis/data/carryover-sensitivity'),
             pattern = '^sample-size-null-', full.names = TRUE),
  function(d) readRDS(file.path(d, 'summary.rds')) |>
    mutate(params = readRDS(file.path(d, 'meta.rds'))$params))) |>
  mutate(analysis = c(E1cr2 = 'A2', E7null_cr2 = 'A4')[method])
## Two-MCSE band at 1,000 replicates.
ssnull_band <- c(0.036, 0.064)
stopifnot(nrow(ssnull) == 60, all(ssnull$n >= 990),
          all(ssnull$reject[ssnull$analysis == 'A4'] >= ssnull_band[1] &
                ssnull$reject[ssnull$analysis == 'A4'] <= ssnull_band[2]))
ssn_rng <- function(a, w = 'reject') range(ssnull[[w]][ssnull$analysis == a])
## Calibration of A4 under the alternative in the sample-size runs.
ss_alt_k <- bind_rows(lapply(
  list.files(here::here('analysis/data/carryover-sensitivity'),
             pattern = '^sample-size-(simcore2026|published)-',
             full.names = TRUE),
  function(d) readRDS(file.path(d, 'summary.rds'))))
ss_k <- function(m, h) mean(ss_alt_k$kappa[ss_alt_k$method == m &
                                             ss_alt_k$t1half == h])
ss_k_cor <- with(ss_alt_k[ss_alt_k$method == 'E7null_cr2' &
                            ss_alt_k$t1half == 1, ], cor(N, kappa))
## Failed fits of the sample-size runs refitted with an nlminb fallback
## (51-refit-failed-fits.R; referee report 2026-11-15, minor 12).
ss_refit <- bind_rows(lapply(c('simcore2026', 'published'), function(p)
  read.csv(file.path(rr_both, sprintf('sample-size-refits-%s.csv', p)))))
ss_refit_cells <- bind_rows(lapply(c('simcore2026', 'published'), function(p)
  read.csv(file.path(rr_both, sprintf('sample-size-refit-cells-%s.csv', p)))))
ss_refit_n <- sum(!ss_refit$stored_ok)
## The Reproducibility section says the guard held in all but one fit.
stopifnot(all(ss_refit$opt[!ss_refit$stored_ok] == 'nlminb'),
          all(ss_refit_cells$n_still_failed == 0),
          sum(!ss_refit$guard) == 1)
ss_refit_d <- range(ss_refit_cells$reject_refit -
                      ss_refit_cells$reject_stored)
## Selection-aware intervals for A4 at the reference cell: parametric
## bootstrap repeating the selection (52-a4-bootstrap-interval.R and
## 53-a4-bootstrap-summary.R; referee report 2026-11-15, suggestion 2).
## Not yet run under the published set: a4b is NULL there and a4bc()
## returns NA, so the text prints NA until 52-a4-bootstrap-interval.R
## is run for it.
has_a4b <- file.exists(file.path(rr_dir, 'a4-bootstrap-coverage.csv'))
a4b <- if (has_a4b) read.csv(file.path(rr_dir, 'a4-bootstrap-coverage.csv')) else NULL
if (has_a4b) stopifnot(nrow(a4b) == 5, all(a4b$n == a4b$n[1]), a4b$n[1] >= 490,
          a4b$min_boot[1] >= 180,
          ## Section 3.4: misses fall mostly on the side nearer zero.
          all(a4b$miss_high > a4b$miss_low),
          ## '... and slightly overstates it.'
          a4b$mean_sd_boot[1] > a4b$sd_est[1],
          a4b$mean_sd_boot[1] < 1.15 * a4b$sd_est[1])
a4bc <- function(i, w = 'coverage') if (is.null(a4b)) NA_real_ else
  a4b[[w]][a4b$interval == i]
## Smallest A4 calibration ratio in any single alternative cell, over
## families 1 and S and the sample-size runs (referee report
## 2026-11-15, M3d).
k_a4_min <- min(k_g10_min,
                ss_alt_k$kappa[ss_alt_k$method == 'E7null_cr2'])

## Size-adjusted power of A0 to A4 on the 30-cell grid at t1/2 = 1
## week (50-size-adjusted-power.R; referee report 2026-11-14, M3).
sap <- read.csv(file.path(rr_dir, 'size-adjusted-power-f1.csv'))
sap_pair <- read.csv(file.path(rr_dir, 'size-adjusted-power-f1-paired.csv'))
stopifnot(nrow(sap) == 60, nrow(sap_pair) == 24)
sapd <- function(d, vs) sap_pair$diff[sap_pair$design == d & sap_pair$vs == vs]
sapse <- function(d, vs) sap_pair$se[sap_pair$design == d & sap_pair$vs == vs]
## The text says A4 leads the size-adjusted A0 in every Hybrid and
## OL+BDC cell and trails it in every CO cell.
stopifnot(all(sapd('Hybrid', 'A0') > 0), all(sapd('OLBDC', 'A0') > 0),
          all(sapd('CO', 'A0') < 0))
## Pooled over the four alternative cells of a design (referee report
## 2026-11-15, M2).
sap_pool <- read.csv(file.path(rr_dir, 'size-adjusted-power-f1-pooled.csv'))
stopifnot(nrow(sap_pool) == 6)
sapp <- function(d, vs, w = 'diff') sap_pool[[w]][sap_pool$design == d &
                                                   sap_pool$vs == vs]
## Under CO, A4 and A2 are within Monte Carlo error of each other once
## sizes are equal; the text says so for the pooled difference. (Under
## parameter set 2 A2 was ahead in every CO cell; under set 1 it is
## ahead in two of four.)
stopifnot(abs(sapp('CO', 'A2')) < 2 * sapp('CO', 'A2', 'se'))
## A1 minus A0 at equal size in each cell of the 30-cell grid at
## t1/2 = 1 week (fits without the baseline row; Table S16).
sap_a1_a0 <- sap |>
  select(design, N, c_bm, analysis, power_adj) |>
  pivot_wider(names_from = analysis, values_from = power_adj) |>
  mutate(d = A1 - A0)
stopifnot(nrow(sap_a1_a0) == 12)
sap_a1_a0_n5 <- sum(abs(sap_a1_a0$d) <= 0.05)

## ---- sensitivity to the parameter set ----
## Family-level size and power of A0 to A4 under both parameter sets,
## from the ladder output of 37-ladder-tables-figures.R for each set.
## Read by explicit path, so the comparison does not depend on
## PAPER02_PARAMS.
sens_codes <- c(E0 = 'A0', G1 = 'A1', G6 = 'A2', G8 = 'A3', G10 = 'A4')
sens <- bind_rows(lapply(c(published = 'ladder-predictive-published',
                           simcore2026 = 'ladder-predictive'), function(d)
  read.csv(file.path(here::here('analysis/data/carryover-sensitivity'), d,
                     'ladder-long.csv'), colClasses = c(family = 'character'))),
  .id = 'params') |>
  filter(level == 'family', quantity %in% c('size', 'power'),
         analysis %in% names(sens_codes)) |>
  mutate(a = unname(sens_codes[analysis])) |>
  select(params, family, quantity, a, value, mcse)
stopifnot(nrow(sens) == 2 * nrow(distinct(sens, family, quantity, a)),
          all(c('published', 'simcore2026') %in% sens$params))
sens_w <- sens |>
  select(-mcse) |>
  pivot_wider(names_from = params, values_from = value)
## Power is lower under set 1 in every family and analysis.
sens_pw <- sens_w |> filter(quantity == 'power')
stopifnot(all(sens_pw$published < sens_pw$simcore2026))
sens_pw_ratio <- range(sens_pw$published / sens_pw$simcore2026)
## Size moves by at most this much between the sets, A0 excepted.
sens_sz <- sens_w |> filter(quantity == 'size')
sens_sz_max <- max(abs(sens_sz$published - sens_sz$simcore2026)[sens_sz$a != 'A0'])
## The supplement says A0 is more liberal under set 1 in families 2 to 4.
stopifnot(with(sens_sz[sens_sz$a == 'A0' & sens_sz$family %in% c('2', '3', '4'), ],
               all(published > simcore2026)))
## Family 1 power of one analysis under set 1, fitted without the baseline
## row (the reference alternatives of the 30-cell grid).
sens_pw_pub <- function(a) sens_pw$published[sens_pw$family == '1' &
                                              sens_pw$a == a]

## ---- the analysis exactly as published, and its chain to A1 ----
## 54-run-a0-published.R refits the stored trials of the 30-cell grid
## with the published analysis (E0p: lmer, Satterthwaite, baseline row,
## no expectancy term), then changes one element at a time: E0pn
## (nlme, same model), E0pnc (adds corCAR1), and A1 (drops the baseline
## row). Replicates whose E0 refit does not reproduce the stored fit
## are excluded from every method. Only the set-1 run has the chain.
ch_dir <- p02_run('a0-published')
ch_all <- readRDS(file.path(ch_dir, 'all.rds'))
ch_guard <- readRDS(file.path(ch_dir, 'guard.rds'))
has_chain <- all(c('E0p', 'E0pn', 'E0pnc', 'E1') %in% ch_all$method)
if (has_chain) {
  ch_ok <- ch_guard |> filter(match) |> select(cell_id, rep)
  ch_excl <- nrow(ch_guard) - nrow(ch_ok)
  ## The guard excludes a handful of replicates; E1 must reproduce the
  ## stored A1 fit in every kept replicate, up to the optimizer
  ## tolerance of nlme (largest difference 4e-5 on estimates of order 5).
  stopifnot(ch_excl <= 10,
            max(ch_guard$e1_diff[ch_guard$match], na.rm = TRUE) < 1e-4)
  ch_w <- ch_all |>
    semi_join(ch_ok, by = c('cell_id', 'rep')) |>
    mutate(rej = as.numeric(p_value < 0.05)) |>
    select(cell_id, rep, design, N, c_bm, t1half, method, rej, converged) |>
    pivot_wider(names_from = method, values_from = c(rej, converged))
  ## A replicate in which any method failed to converge is dropped from
  ## all of them, so every comparison stays paired.
  ch_conv <- Reduce(`&`, ch_w[grep('^converged_', names(ch_w))])
  ch_nc <- sum(!ch_conv)
  stopifnot(ch_nc <= 5)
  ch_w <- ch_w[ch_conv, ]
  ch_steps <- c(`E0>E0p` = 'design', `E0p>E0pn` = 'software',
                `E0pn>E0pnc` = 'corCAR1', `E0pnc>E1` = 'baseline row')
  ## Paired difference of two methods, pooled over the cells of a
  ## design at the null or at the reference alternative (c_bm = 0.45,
  ## t1/2 = 1 week), with the paired SE.
  ch_pair <- function(a, b, d = NULL, alt = FALSE) {
    x <- ch_w |> filter(t1half == 1, if (alt) c_bm == 0.45 else c_bm == 0)
    if (!is.null(d)) x <- x |> filter(design %in% d)
    dd <- x[[paste0('rej_', b)]] - x[[paste0('rej_', a)]]
    c(diff = mean(dd), se = sd(dd) / sqrt(length(dd)))
  }
  ch_rate <- function(m, d = NULL, alt = FALSE) {
    x <- ch_w |> filter(t1half == 1, if (alt) c_bm == 0.45 else c_bm == 0)
    if (!is.null(d)) x <- x |> filter(design %in% d)
    mean(x[[paste0('rej_', m)]])
  }
  ## The text says: the published analysis is liberal; the software
  ## step changes nothing; corCAR1 brings size to the band or below;
  ## dropping the baseline row lowers power in every design.
  stopifnot(ch_rate('E0p') > 0.06,
            all(ch_w$rej_E0p == ch_w$rej_E0pn),
            ch_rate('E0pnc') <= 0.06,
            all(vapply(c('CO', 'OLBDC', 'Hybrid'), function(d)
              ch_pair('E0pnc', 'E1', d, alt = TRUE)['diff'] < 0, logical(1))))
}

## A0 and A1 at the six null cells of the 30-cell grid, by design. The
## text gives the number of cells in which A0 is above the 500-replicate
## two-MCSE band (e0_above) and in which A1 is at or above 0.05 (g1_above).
e0_d <- function(d) range(n6$reject[n6$method == 'E0' & n6$design == d])
band500 <- 0.05 + c(-2, 2) * sqrt(0.05 * 0.95 / 500)
e0_above <- sum(e0_6 > band500[2])
g1_above <- sum(g1_6 >= 0.05)
g1_below <- sum(g1_6 < band500[1])

## Relative power loss of A1 from t1/2 = 0 to 1 week in the factorial
## grid, for the Introduction (the rung-3 chunk recomputes it by design
## and half-life).
rl_i <- grid |> filter(dgp_arch == 'mvn', carryover_form == 'exponential',
                       spec == 'E1', c_bm > 0) |>
  select(design, N, c_bm, t1half, power) |>
  pivot_wider(names_from = t1half, values_from = power, names_prefix = 'h') |>
  mutate(loss1 = 1 - h1 / h0)
rl_pct <- function(d) {
  x <- rl_i$loss1[rl_i$design %in% d]
  sprintf('%.0f to %.0f percent', round(100 * min(x)) + 0, round(100 * max(x)) + 0)
}

## Mean null rejection of the working-covariance test (A1 and the
## exposure-weighted predictor without CR2) in the factorial grid.
wc_null <- grid |>
  filter(dgp_arch == 'mvn', carryover_form == 'exponential', c_bm == 0,
         spec %in% c('E1', 'E2')) |>
  summarise(m = mean(power), lo = min(power), hi = max(power))

## The text says A2 to A4 are inside the 500-replicate band at the six
## null cells (A1 is not, so the CO power ranking is stated by value).
stopifnot(all(abs(st3n(c('E1cr2', 'E2cr2', 'E7null_cr2')) - 0.05) <=
                2 * sqrt(0.05 * 0.95 / 500)))

## The text says the order of A1 to A4 by power is the same under both
## parameter sets, except where two analyses differ by less than their
## Monte Carlo error. Every pair whose order differs between the sets
## must be within two (unpaired, so conservative) MCSE in both.
sens_pairs <- sens |>
  filter(quantity == 'power', a != 'A0') |>
  inner_join(sens |> filter(quantity == 'power', a != 'A0'),
             by = c('params', 'family', 'quantity'),
             suffix = c('1', '2'), relationship = 'many-to-many') |>
  filter(a1 < a2) |>
  mutate(d = value1 - value2, tol = 2 * sqrt(mcse1^2 + mcse2^2)) |>
  select(params, family, a1, a2, d, tol) |>
  pivot_wider(names_from = params, values_from = c(d, tol))
sens_swaps <- sens_pairs |>
  filter(sign(d_published) != sign(d_simcore2026))
stopifnot(nrow(sens_swaps) <= 2,
          all(abs(sens_swaps$d_published) < sens_swaps$tol_published),
          all(abs(sens_swaps$d_simcore2026) < sens_swaps$tol_simcore2026))

## Typed facts about parameter set 2 in the text: A2 led A4 in all four
## CO cells at equal size; A3 fell below the band in one family; A2 at
## OL+BDC, N = 35, rejected at 0.074 in the 30-cell grid.
s2_sap <- read.csv(file.path(here::here('analysis/data/carryover-sensitivity'),
                             'referee-reanalysis', 'size-adjusted-power-f1-paired.csv'))
s2_27 <- readRDS(file.path(here::here('analysis/data/carryover-sensitivity'),
                           'tier1-g-vs-f-e0', 'summary.rds'))
stopifnot(all(s2_sap$diff[s2_sap$design == 'CO' & s2_sap$vs == 'A2'] < 0),
          sum(sens_sz$a == 'A3' & sens_sz$simcore2026 < 0.04) == 1,
          abs(s2_27$reject[s2_27$c_bm == 0 & s2_27$method == 'E1cr2' &
                             s2_27$design == 'OLBDC' & s2_27$N == 35] - 0.074) < 5e-4)
