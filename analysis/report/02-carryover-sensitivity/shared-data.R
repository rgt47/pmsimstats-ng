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
## A caption with math must not be escaped, or the dollar signs print
## literally; the cells of those tables hold no LaTeX special characters.
kable_r <- function(x, ..., caption = NULL) {
  args <- list(...)
  if (!is.null(caption) && grepl('$', caption, fixed = TRUE) &&
      is.null(args$escape)) {
    args$escape <- FALSE
  }
  do.call(knitr::kable, c(list(x, align = num_align(x), caption = caption), args))
}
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
## Published set: G10 (A4b) and G9 were fitted in the runs themselves.
## The objects the backfill supplies under simcore2026 are built from
## the runs, over the same cells the backfill covered: job 27, the four
## Stage 4 scenario cells, the gap-fill cells (patient-level dropout,
## size, shape, half-life, rho). In the cells whose runs fitted G10
## every replicate counts, so the guard holds trivially.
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
    mutate(source = 'gf', design = 'Hybrid')) |>
  mutate(family = as.character(family)) |>
  select(any_of(bf_cols))
stopifnot(!anyNA(bf_all$c_bm), !anyNA(bf_all$N))
bf_sum <- bf_all |>
  group_by(source, family, sub, cell_id, N, c_bm, design, method) |>
  summarise(reject = mean(p_value[converged & !is.na(p_value)] < 0.05),
            n = sum(converged & !is.na(p_value)),
            mcse = sqrt(reject * (1 - reject) / n),
            nonconv = sum(!converged),
            mean_se = mean(std_error, na.rm = TRUE),
            emp_se = sd(estimate, na.rm = TRUE),
            kappa = mean_se / emp_se, .groups = 'drop')
bf_guard <- bf_all |> filter(method == 'E7cr2') |>
  distinct(source, cell_id, rep) |> mutate(match = TRUE)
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
## Job 27's A4b replicates, as the backfill supplies them under simcore2026.
a27_g10 <- bf_all |> filter(source == 't1', method == 'E7null_cr2') |>
  select(cell_id, rep, method, h, estimate, std_error, p_value,
         converged, t) |>
  left_join(cell_meta27, by = 'cell_id') |>
  mutate(family = 'G')
## In the published runs A4b is already in s27 and sgf.
stopifnot(sum(s27$method == 'E7null_cr2') == 30,
          any(sgf$method == 'E7null_cr2'))
} else {
## G10 fitted afterward to the stored trials of families 1 to 4
## (41-run-g10-backfill.R). The backfill refit of G9 reproduces the
## stored G9 summaries, so its G10 rows sit beside the stored rows.
bf_dir <- here::here('analysis/data/carryover-sensitivity/g10-backfill')
bf_sum <- readRDS(file.path(bf_dir, 'summary.rds')) |> filter(source != 'rvS')
bf_all <- readRDS(file.path(bf_dir, 'all.rds')) |> filter(source != 'rvS')
bf_guard <- readRDS(file.path(bf_dir, 'guard.rds')) |> filter(source != 'rvS')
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
## G10 (A4b) on the job-27 trials (backfill source t1), added beside the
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
## Tables show the paper 02 short list (A0b-A4b) only.
focus <- c('E0', 'E1', 'E1cr2', 'E2cr2', 'E7null_cr2')
focus_cols <- a_order
design_lab <- c(CO = 'CO', Hybrid = 'Hybrid', OLBDC = 'OL+BDC')
fmt3 <- function(x) ifelse(is.na(x), '--', sprintf('%.3f', x))
## Reanalysis of the per-replicate output for the 2026-10-27 referee
## report (34-referee-reanalysis.R); the tables that use it are
## skipped if the files are absent.
## Stored summary files written before the relabeling carry the labels
## A0 to A4 in values and column names. The manuscript shows A0b to A4b,
## so every file read here is relabeled on input (idempotent).
read.csv <- function(...) {
  d <- utils::read.csv(...)
  ren <- function(x) sub('(^|_)(A[0-4])($|_)', '\\1\\2b\\3', x)
  names(d) <- ren(names(d))
  for (v in names(d))
    if (is.character(d[[v]])) d[[v]] <- sub('^(A[0-4])$', '\\1b', d[[v]])
  d
}

rr_dir <- p02_derived('referee-reanalysis')
## Files that already hold both parameter sets (sample-size refits).
rr_both <- here::here('analysis/data/carryover-sensitivity/referee-reanalysis')
has_rr <- file.exists(file.path(rr_dir, 'm2-pooled-size.csv'))
g9_pooled <- if (has_rr) read.csv(file.path(rr_dir, 'm2-pooled-size.csv')) else NULL
## G9 null rejection by the half-life it selected (four A2b cells).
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
## Paper 02 tables show the short list only: A3b (G8) and A4b (G10).
rv_tab_m <- c('E2cr2', 'E7null_cr2')
## Block N also holds null cells with a prognostic placebo pathway
## (c_pb = 0.3), which belong to the companion paper.
rvN <- rv_read('N', 'summary')
if (!is.null(rvN)) rvN <- rvN |> filter(c_pb == 0)
rvA <- rv_read('A', 'summary')

## With-row fits (scripts 59 and 75). Every analysis of this paper
## includes the baseline row. The per-cell summaries of the runs hold the
## fits without it, so the rows of A0b to A4b (stored codes E0, E1, E1cr2,
## E2cr2, E7null_cr2) are replaced here by the with-row values, cell by
## cell. Cells and analyses that have no with-row fit keep their stored
## rows and are the plain-fit parts of the paper (the factorial grid, the
## sample-size study, the isolation and chain analyses).
row_code <- c(A0b = 'E0', A1b = 'E1', A2b = 'E1cr2', A3b = 'E2cr2',
              A5 = 'E7null_cr2')
row_dir <- here::here('analysis/data/carryover-sensitivity/published')
## Family 4 comes from the null rerun (script 91, set a): see
## p02_row_fits() in p02-sources.R.
row_all <- p02_row_fits() |>
  filter(method %in% names(row_code), source != 'rvS') |>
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
fam_ids <- c('1', '2', '3', '4')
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
## over the Hybrid alternative cells of families 1 to 4 (family
## S has no G6). Same trials, so the cell differences are paired.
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
## Paired gain of the selected-half-life analysis (E7null_cr2, G10) over
## the robust on/off analysis (E1cr2, G6) by true half-life, from the
## per-trial rejections (independent review 2026-12-17, item 1). Cells:
## the alternative settings with exponential decay of family 1 (three
## designs) and of family 2 (Hybrid, half-life 0.2, 2 and 4 weeks).
## The paired SE is the SD of the per-trial differences over sqrt(n).
gain_hl <- row_all |>
  filter(c_bm > 0, method %in% c('E1cr2', 'E7null_cr2'),
         source == 't1' | (source == 'gf' & sub == 'B2-halflife')) |>
  mutate(rej = as.numeric(valid & p_value < 0.05),
         t1half = as.numeric(ifelse(source == 't1',
                                    sub('.*-t([0-9.]+)$', '\\1', cell_id),
                                    sub('^hl-t([0-9.]+)-.*', '\\1', cell_id)))) |>
  select(cell_id, design, N, c_bm, t1half, rep, method, rej) |>
  pivot_wider(names_from = method, values_from = rej) |>
  mutate(diff = E7null_cr2 - E1cr2) |>
  group_by(cell_id, design, N, c_bm, t1half) |>
  summarise(n = n(), gain = mean(diff), se = sd(diff) / sqrt(n()),
            .groups = 'drop')
stopifnot(nrow(gain_hl) == 30, !anyNA(gain_hl$gain), all(gain_hl$n == 500))
## Number of the Hybrid settings behind hy_d_mean at a true half-life of
## 0.5 week or less.
hy_t <- as.numeric(sub('.*t=([0-9.]+)$', '\\1', hy_cells$cell_group))
stopifnot(!anyNA(hy_t))
hy_short <- sum(hy_t <= 0.5)
## Range of the gain over the cells of one design within a half-life band.
gain_rng <- function(d, lo, hi) {
  x <- gain_hl$gain[gain_hl$design %in% d & gain_hl$t1half >= lo &
                      gain_hl$t1half <= hi]
  stopifnot(length(x) > 0)
  sprintf('%+.1f to %+.1f', 100 * min(x), 100 * max(x))
}
## Size of G10 against the oracle in family S (independent seeds), with
## the 90 percent interval of the equivalence test (M6).
eqS <- lad_An |> filter(step_id == 'G8>G10', family == 'S')
eqS_lo <- eqS$size_diff - qnorm(0.95) * eqS$size_se
## Families in which the A4b minus A3b size interval lies inside the +-0.01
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
null_lab <- c(t1hifhi_null = '$t_{1/2} = 2$ wk',
              shapemis_null = 'Weibull $k = 2$ data')
alt_lab <- c(t1hifhi_alt = '$t_{1/2} = 2$ wk, $c_{bm} = 0.25$',
             shapemis_alt = 'Weibull $k = 2$ data, $c_{bm} = 0.25$')
e0_null <- s21$reject[s21$method == 'E0' & s21$cell %in% names(null_lab)]
n6 <- s27 |> filter(c_bm == 0)
e0_6 <- n6$reject[n6$method == 'E0']
g1_6 <- n6$reject[n6$method == 'E1']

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

## ---- stage3-selection computations (A4b selected half-life) ----
## Half-life selected by A4b with the baseline row (a5-baseline/all.rds,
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

## ---- sample-size study, with the baseline row ----
## sspower and ssnull of 79-run-extensions-baseline.R (simrun job 82 and a
## local run, 500 trials per cell, parameter set 1) summarized by
## 84-sample-size-baseline-curves.R.
ss_dir <- here::here(
  'analysis/data/carryover-sensitivity/published/extensions-baseline')
ss_n80 <- read.csv(file.path(ss_dir, 'sample-size-baseline-n80.csv')) |>
  mutate(params = 'published')
ss_fit <- read.csv(file.path(ss_dir, 'sample-size-baseline-fit.csv'))
ss_sep <- read.csv(file.path(ss_dir, 'sample-size-baseline-sepcheck.csv'))
ss_cells <- read.csv(file.path(ss_dir, 'sample-size-baseline-cells.csv'))
ss_reps <- 500L
stopifnot(nrow(ss_fit) == 18L, all(ss_cells$n >= 450L))
ssN <- function(p, d, h, cb, a = 'A4b', w = 'N80') {
  stopifnot(p == 'published')
  x <- ss_n80[ss_n80$design == d & ss_n80$t1half == h &
                abs(ss_n80$c_bm - cb) < 1e-9 & ss_n80$analysis == a, ]
  stopifnot(nrow(x) == 1)
  x[[w]]
}
## A2b needs a constant multiple of A4b's N within a (design, t1/2),
## because the curve model scales with c_bm sqrt(N).
ss_ratio <- ss_n80 |>
  filter(abs(c_bm - 0.3) < 1e-9) |>
  select(design, t1half, analysis, N80) |>
  pivot_wider(names_from = analysis, values_from = N80) |>
  mutate(r = A2b / A4b)
ssr <- function(d, h) {
  x <- ss_ratio |> filter(design == d, t1half == h)
  sprintf('%.0f', 100 * (x$r - 1))
}
## A2b needs more N than A4b at a 1-week half-life in Hybrid and OL+BDC and
## is within 6 percent of it elsewhere.
stopifnot(all(ss_ratio$r[ss_ratio$t1half == 1 & ss_ratio$design != 'CO'] > 1.1),
          all(abs(ss_ratio$r[!(ss_ratio$t1half == 1 & ss_ratio$design != 'CO')] - 1) < 0.06))

## Coverage of A3b and A4b with the baseline row, families 1 to 4
## (85-coverage-baseline.R, from the stored per-replicate fits).
cov_cells <- read.csv(file.path(row_dir, 'coverage-baseline',
                                'coverage-cells.csv'))
cov_sum <- read.csv(file.path(row_dir, 'coverage-baseline',
                              'coverage-summary.csv'))
m6_ref <- cov_cells |>
  filter(group == '1', design == 'Hybrid', N == 70, c_bm == 0.45,
         grepl('t1.00$', cell_id))
stopifnot(nrow(m6_ref) == 2, nrow(cov_sum) == 6)
cov_g <- function(a, g, w, n = NA) {
  x <- cov_sum[cov_sum$analysis == a & cov_sum$group == g &
                 (is.na(n) | cov_sum$N == n), ]
  stopifnot(nrow(x) == 1)
  x[[w]]
}
## The smallest calibration ratio of A4b at any alternative cell with
## stored per-replicate output (families 1 to 4).
k_g10_min <- min(cov_cells$kappa[cov_cells$analysis == 'A4b'])

## Size at N = 300 and 600 from the null rerun with a separate seed per
## setting (script 91, set b; 1,000 trials per CO setting and 2,000 per
## OL+BDC and Hybrid setting). The stored run of script 79 (--study
## ssnull, 500 trials per setting) is superseded. The two-MCSE band of
## each row is 0.05 +/- 2 sqrt(0.05 x 0.95 / n).
nr_dir <- file.path(row_dir, 'null-rerun-separate-seeds')
nr_set <- read.csv(file.path(nr_dir, 'null-rerun-per-setting.csv'),
                   stringsAsFactors = FALSE)
ssnull <- nr_set |>
  filter(set == 'b', method %in% c('A1b', 'A2b', 'A3b', 'A4b')) |>
  transmute(design, N, t1half, analysis = method, n = n_valid,
            n_nonconv, reject,
            lo = 0.05 - 2 * sqrt(0.05 * 0.95 / n),
            hi = 0.05 + 2 * sqrt(0.05 * 0.95 / n))
stopifnot(nrow(ssnull) == 48L, all(ssnull$n_nonconv == 0),
          all(ssnull$n == ifelse(ssnull$design == 'CO', 1000, 2000)))
ssn_rng <- function(a, w = 'reject') range(ssnull[[w]][ssnull$analysis == a])
ssn_out <- function(a) ssnull[ssnull$analysis == a &
                                (ssnull$reject < ssnull$lo |
                                   ssnull$reject > ssnull$hi), ]
## Selected-half-life size at t1/2 = 0 against 1 week, paired by design
## and N (independent trials), by design and pooled with trial weights.
ss_t <- ssnull |>
  filter(analysis == 'A4b') |>
  group_by(design, t1half) |>
  summarise(k = sum(reject * n), n = sum(n), .groups = 'drop') |>
  bind_rows(ssnull |> filter(analysis == 'A4b') |> group_by(t1half) |>
              summarise(design = 'all', k = sum(reject * n), n = sum(n),
                        .groups = 'drop')) |>
  mutate(rate = k / n)
ss_t_diff <- function(d) {
  x <- ss_t[ss_t$design == d, ]
  stopifnot(nrow(x) == 2)
  r0 <- x$rate[x$t1half == 0]; r1 <- x$rate[x$t1half == 1]
  se <- sqrt(r0 * (1 - r0) / x$n[x$t1half == 0] +
               r1 * (1 - r1) / x$n[x$t1half == 1])
  c(r0 = r0, r1 = r1, diff = r1 - r0, se = se)
}
## Dropout settings of family 4 from the rerun (set a, 1,000 trials).
nr_a <- nr_set |> filter(set == 'a')
stopifnot(nrow(nr_a) == 120L, all(nr_a$n_trials == 1000))
## Two-MCSE band at n trials.
band_n <- function(n) 0.05 + c(-2, 2) * sqrt(0.05 * 0.95 / n)
## Paired gain of A4b over A2b in the dropout settings (per setting and
## pooled; the settings have separate seeds, so the pooled SE treats
## them as independent).
dr_trial <- row_all |>
  filter(source == 'gf', grepl('^drop-.*-pt$', cell_id), c_bm > 0,
         method %in% c('E1cr2', 'E7null_cr2')) |>
  mutate(rej = ifelse(valid, as.numeric(p_value < 0.05), NA_real_)) |>
  select(cell_id, rep, method, rej) |>
  pivot_wider(names_from = method, values_from = rej) |>
  mutate(d = E7null_cr2 - E1cr2) |>
  filter(!is.na(d))
dr_gain <- dr_trial |>
  group_by(cell_id) |>
  summarise(n = n(), gain = mean(d), se = sd(d) / sqrt(n()),
            .groups = 'drop')
dr_pool <- c(gain = mean(dr_trial$d),
             se = sqrt(sum(dr_gain$se^2 * dr_gain$n^2)) / sum(dr_gain$n))
stopifnot(nrow(dr_gain) == 12L, all(dr_gain$n >= 995))
## Calibration of A4b under the alternative in the sample-size runs.
ss_alt_k <- ss_cells[ss_cells$c_bm > 0, ]
ss_k <- function(m, h) mean(ss_alt_k$kappa[ss_alt_k$analysis == m &
                                             ss_alt_k$t1half == h])
ss_k_cor <- with(ss_alt_k[ss_alt_k$analysis == 'A4b' & ss_alt_k$t1half == 1, ],
                 cor(N, kappa))
## Smallest A4b calibration ratio in any single alternative cell, over
## the coverage cells and the sample-size runs, all with the baseline row.
k_a4_min <- min(k_g10_min, ss_alt_k$kappa[ss_alt_k$analysis == 'A4b'])

## Size-adjusted power of A0b to A4b on the 30-cell grid at t1/2 = 1
## week (50-size-adjusted-power.R; referee report 2026-11-14, M3).
sap <- read.csv(file.path(row_dir, 'coverage-baseline', 'size-adjusted-power-f1.csv'))
sap_pair <- read.csv(file.path(row_dir, 'coverage-baseline', 'size-adjusted-power-f1-paired.csv'))
stopifnot(nrow(sap) == 60, nrow(sap_pair) == 24)
sapd <- function(d, vs) sap_pair$diff[sap_pair$design == d & sap_pair$vs == vs]
sapse <- function(d, vs) sap_pair$se[sap_pair$design == d & sap_pair$vs == vs]
## The text says A4b leads the size-adjusted A0b in every Hybrid and
## OL+BDC cell.
stopifnot(all(sapd('Hybrid', 'A0b') > 0), all(sapd('OLBDC', 'A0b') > 0))
## Pooled over the four alternative cells of a design (referee report
## 2026-11-15, M2).
sap_pool <- read.csv(file.path(row_dir, 'coverage-baseline', 'size-adjusted-power-f1-pooled.csv'))
stopifnot(nrow(sap_pool) == 6)
sapp <- function(d, vs, w = 'diff') sap_pool[[w]][sap_pool$design == d &
                                                   sap_pool$vs == vs]
## Under CO, A4b and A2b are within Monte Carlo error of each other once
## sizes are equal; the text says so for the pooled difference.
stopifnot(abs(sapp('CO', 'A2b')) < 2 * sapp('CO', 'A2b', 'se'))
## A1b minus A0b at equal size in each cell of the 30-cell grid at
## t1/2 = 1 week (with the baseline row; Table S8).
sap_a1_a0 <- sap |>
  select(design, N, c_bm, analysis, power_adj) |>
  pivot_wider(names_from = analysis, values_from = power_adj) |>
  mutate(d = A1b - A0b)
stopifnot(nrow(sap_a1_a0) == 12)
sap_a1_a0_n5 <- sum(abs(sap_a1_a0$d) <= 0.05)

## A0b and A1b at the six null cells of the 30-cell grid, by design. The
## text gives the number of cells in which A0b is above the 500-replicate
## two-MCSE band (e0_above) and in which A1b is at or above 0.05 (g1_above).
e0_d <- function(d) range(n6$reject[n6$method == 'E0' & n6$design == d])
band500 <- 0.05 + c(-2, 2) * sqrt(0.05 * 0.95 / 500)
e0_above <- sum(e0_6 > band500[2])
g1_above <- sum(g1_6 >= 0.05)
g1_below <- sum(g1_6 < band500[1])

## Relative power loss of A1b from t1/2 = 0 to 1 week in the 30-cell grid
## at c_bm = 0.45 (with the baseline row), by design and N, for the
## Introduction and the rung-3 chunk.
rl_i <- s27 |> filter(method == 'E1', c_bm == 0.45) |>
  select(design, N, t1half, reject) |>
  pivot_wider(names_from = t1half, values_from = reject, names_prefix = 'h') |>
  mutate(loss1 = 1 - h1 / h0, loss05 = 1 - h0.5 / h0)
stopifnot(nrow(rl_i) == 6, !anyNA(rl_i$loss1))
rl_pct <- function(d) {
  x <- rl_i$loss1[rl_i$design %in% d]
  sprintf('%.0f to %.0f percent', round(100 * min(x)) + 0, round(100 * max(x)) + 0)
}

## Calibration ratio of one analysis in the Hybrid reference cell
## (N = 70, c_bm = 0.45, t1/2 = 1 week), with the baseline row.
kref <- function(m) {
  id <- unique(s27$cell_id[s27$design == 'Hybrid' & s27$N == 70 &
                             s27$c_bm == 0.45 & s27$t1half == 1])
  x <- row_sum$kappa_row[row_sum$source == 't1' & row_sum$cell_id %in% id &
                           row_sum$method == m]
  stopifnot(length(x) == 1)
  x
}

## The text says A2b to A4b are inside the 500-replicate band at the six
## null cells (A1b is not, so the CO power ranking is stated by value).
stopifnot(all(abs(st3n(c('E1cr2', 'E2cr2', 'E7null_cr2')) - 0.05) <=
                2 * sqrt(0.05 * 0.95 / 500)))

## ---- Display names of the analyses (2026-12-16) ----
## Paper 02 names the analyses descriptively. The keys A0b to A4b stay as
## they are in every data object; these vectors are applied only to
## column names, printed cells and captions.
a_short <- c(A0b = 'Random intercept', A1b = 'On/off, model SE',
             A2b = 'On/off, robust SE', A3b = 'Weighted, true $t_{1/2}$',
             A4b = 'Weighted, AIC $t_{1/2}$')
a_prose <- c(A0b = 'random-intercept analysis', A1b = 'on/off analysis',
             A2b = 'robust on/off analysis',
             A3b = 'known-half-life analysis',
             A4b = 'selected-half-life analysis')

## ---- Dropout settings of family 4 (moved from draft.Rmd, 2026-12-16) ----
sD <- sgf |>
  filter(sub == 'A1-dropout', dropout_per == 'patient') |>
  mutate(Method = to_a(method))
dn <- function(d, m, alt) d |>
  filter(method == m, if (alt) c_bm > 0 else c_bm == 0)
g10n <- dn(sD, 'E7null_cr2', FALSE); g10a <- dn(sD, 'E7null_cr2', TRUE)
g1n <- dn(sD, 'E1', FALSE); g1a <- dn(sD, 'E1', TRUE)
e0n <- dn(sD, 'E0', FALSE)
vs <- function(x, y) x$reject - y$reject[match(x$cell_id, y$cell_id)]
gap_g1 <- vs(g10a, g1a)
in_band <- function(x) sum(x >= 0.031 & x <= 0.069)
## Mean kappa at alternative cells by method and N, across the
## patient-level dropout settings and the scenario grids.
kap <- sgf |>
  filter(c_bm > 0, sub %in% c('A1-dropout', 'B1-shape', 'B2-halflife', 'B4-rho'),
         !(sub == 'A1-dropout' & dropout_per == 'occasion'),
         method %in% c('E1cr2', 'E2cr2', 'E7null_cr2')) |>
  group_by(method, N) |>
  summarise(k = mean(kappa), kmin = min(kappa), .groups = 'drop')
kp <- function(m, n, w = 'k') kap[[w]][kap$method == m & kap$N == n]

## ---- Extension studies (moved from draft.Rmd, 2026-12-16) ----
## The graded study is not part of the paper (decision D); its rows are
## dropped here so that no pooled number includes them.
ext_dir <- here::here(
  'analysis/data/carryover-sensitivity/published/extensions-baseline')
ext_c <- read.csv(file.path(ext_dir, 'summary-cells.csv'))
ext_p <- read.csv(file.path(ext_dir, 'summary-paired.csv'))
ext_c <- ext_c[ext_c$study != 'graded', ]
ext_p <- ext_p[ext_p$study != 'graded', ]
ext_p$contrast <- gsub('A([0-4])(?!b)', 'A\\1b', ext_p$contrast, perl = TRUE)
ext_pair <- function(study, contrast, keep = function(d) rep(TRUE, nrow(d))) {
  d <- ext_p[ext_p$study == study & ext_p$contrast == contrast &
               ext_p$c_bm > 0, ]
  d[keep(d), ]
}
ext_null <- function(study, analyses = paste0('A', 1:4, 'b')) {
  ext_c$rejection[ext_c$study == study & ext_c$c_bm == 0 &
                    ext_c$analysis %in% analyses]
}
ext_ps <- function(d) sprintf('%+.3f (%.3f)', d$difference, d$se)
ext_rng <- function(x) sprintf('%.3f to %.3f', min(x), max(x))
ext_drng <- function(x) sprintf('%+.3f to %+.3f', min(x), max(x))
ext_size_all <- ext_c$rejection[ext_c$c_bm == 0 &
                                  ext_c$analysis %in% paste0('A', 2:4, 'b')]
mco_a4 <- ext_pair('mco', 'A4b - A2b')
mco_a3 <- ext_pair('mco', 'A3b - A2b')
mco_pick <- function(d, n) d[d$t1half == 1 & d$c_bm == 0.45 & d$N == n, ]
mco4_a4 <- ext_pair('mco4', 'A4b - A2b')
mco4_a3 <- ext_pair('mco4', 'A3b - A2b')
mco_short <- mco_a4[mco_a4$t1half < 1, ]
nh_a4 <- ext_pair('nathist', 'A4b - A2b')
nh_pick <- function(dsg, mult) {
  nh_a4[nh_a4$design == dsg & nh_a4$tv_mult == mult, ]
}
nh_a2 <- ext_c[ext_c$study == 'nathist' & ext_c$c_bm > 0 &
                 ext_c$analysis == 'A2b', ]
nh_a2_span <- tapply(nh_a2$rejection, nh_a2$design, function(x) diff(range(x)))
nh_a2_at <- function(dsg, mult) {
  nh_a2$rejection[nh_a2$design == dsg & nh_a2$tv_mult == mult]
}
ord_at <- function(m) {
  d <- nh_a2[nh_a2$tv_mult == m, ]
  names(sort(setNames(d$rejection, d$design), decreasing = TRUE))
}
stopifnot(
  all(nh_a4$difference[nh_a4$design %in% c('Hybrid', 'OLBDC')] > 0),
  identical(ord_at(0.5), c('MCO', 'CO', 'Hybrid', 'OLBDC')),
  identical(ord_at(1), c('MCO', 'CO', 'Hybrid', 'OLBDC')),
  identical(ord_at(2), c('MCO', 'Hybrid', 'CO', 'OLBDC')))
dr_a4 <- ext_pair('dropout', 'A4b - A2b')
dr_a3 <- ext_pair('dropout', 'A3b - A2b')
dr_a2 <- ext_c[ext_c$study == 'dropout' & ext_c$c_bm > 0 &
                 ext_c$N == 70 & ext_c$analysis == 'A2b', ]

## Dropout that depends on the treatment block.
blk <- read.csv(file.path(ext_dir, 'gxn1-block-dropout.csv'))
stopifnot(nrow(blk) == 120L, all(blk$conv >= 0.99),
          all(abs(blk$miss_series - blk$rate) < 0.01))
blk_w <- blk |>
  select(mechanism, rate, c_bm, N, analysis, rejection) |>
  pivot_wider(names_from = analysis, values_from = rejection)
blk_alt <- blk_w |> filter(c_bm > 0)
blk_null <- blk_w |> filter(c_bm == 0)
blk_m <- c('responders_off', 'nonresponders_on')
blk_d <- function(m, a) {
  x <- blk_alt[blk_alt$mechanism == m, ]
  ext_drng(x[[a]] - x$A2b)
}
blk_p <- function(m, r) {
  sprintf('%.3f', blk_alt$A2b[blk_alt$mechanism == m & blk_alt$N == 70 &
                           blk_alt$rate == r])
}

## Scenario families on the crossover and the multiple crossover.
fc <- read.csv(file.path(ext_dir, 'summary-famco.csv'))
fc$family <- c(shape = 'Decay shape', halflife = 'Half-life',
               rho = 'Serial correlation', dropout = 'Dropout')[fc$axis]
fc$family <- factor(fc$family, levels = c('Decay shape', 'Half-life',
                                          'Serial correlation', 'Dropout'))
fc_rng <- function(x) sprintf('%.3f to %.3f', min(x), max(x))
fc_drng <- function(x) sprintf('%+.3f to %+.3f', min(x), max(x))
fc_a4 <- fc[fc$c_bm > 0, ]
fc_n <- fc[fc$c_bm == 0, ]
## Null rates at rho = 0.9, N = 70: the largest in these studies.
fc_hi <- fc_n[fc_n$axis == 'rho' & grepl('rho=0.9$', fc_n$par) &
                fc_n$N == 70, ]
stopifnot(nrow(fc_hi) == 2)
## The summary drops failed fits. At rho = 0.9 and N = 70 the robust
## fits fail in about 35 to 43 percent of trials, so count them.
fc_fail <- readRDS(file.path(ext_dir, 'famco', 'all.rds')) |>
  filter(grepl('axis=rho', cell_id), grepl('rho=0.9', cell_id),
         grepl(';N=70;', cell_id),
         method %in% c('A1b', 'A2b', 'A3b', 'A4b')) |>
  mutate(design = sub('.*design=([^;]*);.*', '\\1', cell_id),
         c_bm = as.numeric(sub('.*;c_bm=([0-9.]+);.*', '\\1', cell_id))) |>
  group_by(design, c_bm, method) |>
  summarise(n = n(), failed = sum(is.na(p_value)), .groups = 'drop')
stopifnot(nrow(fc_fail) == 16, all(fc_fail$n == 500),
          all(fc_fail$failed[fc_fail$method == 'A1b'] == 0))
fc_fail_rng <- function(d, robust = TRUE) {
  x <- fc_fail$failed[fc_fail$design == d &
                        (fc_fail$method != 'A1b') == robust]
  if (min(x) == max(x)) sprintf('%d', min(x))
  else sprintf('%d to %d', min(x), max(x))
}
fc_co <- fc_a4[fc_a4$design == 'CO', ]
fc_mco <- fc_a4[fc_a4$design == 'MCO', ]
fc_mco_hl <- fc_mco[fc_mco$axis == 'halflife', ]
fc_mco_hl_top <- fc_mco_hl[which.max(fc_mco_hl$diff_a4_a2), ]


## Size of the selected-half-life analysis at single null settings of
## families 1 to 4, with the two-MCSE band of each setting's trial count.
g10c <- lad_long |>
  filter(level == 'cell', quantity == 'size', analysis == 'G10',
         family %in% c('1', '2', '3', '4')) |>
  mutate(hi = 0.05 + 2 * sqrt(0.05 * 0.95 / n),
         lo = 0.05 - 2 * sqrt(0.05 * 0.95 / n))
stopifnot(nrow(g10c) > 30, !anyNA(g10c$value))
g10c_above <- sum(g10c$value > g10c$hi)
## Model-based on/off size at N = 300 and 600, by design.
ss_a1 <- function(d) ssnull$reject[ssnull$analysis == 'A1b' &
                                     ssnull$design %in% d]
ss_a1_out <- function(d) {
  x <- ssnull[ssnull$analysis == 'A1b' & ssnull$design %in% d, ]
  sum(x$reject > x$hi)
}
## Largest absolute bias of A4b over the alternative settings of the base
## grid (outcome points; theta_true = -c_bm x 8).
a4_bias_t1 <- row_all |>
  filter(source == 't1', c_bm > 0, method == 'E7null_cr2', valid) |>
  group_by(cell_id) |>
  summarise(bias = mean(estimate) + first(c_bm) * 8, .groups = 'drop')
stopifnot(nrow(a4_bias_t1) == 24)

## Pooled size by family of the robust analyses (used from the abstract on).
g10_sz <- fam_size('G10')
g8_sz <- fam_size('G8')
g6_sz <- fam_size('G6')
## Guards for numbers written as words in the draft: robust-fit failures
## of 'about two of five' at rho = 0.9 (crossover designs, N = 70); gains
## at 2 and 4 weeks of 7 to 8 points at N = 70 and about 1 at N = 35;
## base-grid alternatives at c_bm 0.30 or 0.45.
fc_fail_rob <- fc_fail$failed[fc_fail$method != 'A1b'] / 500
stopifnot(all(fc_fail_rob > 0.33 & fc_fail_rob < 0.45))
gl24 <- gain_hl[gain_hl$design == 'Hybrid' & gain_hl$t1half %in% c(2, 4), ]
stopifnot(nrow(gl24) == 4, all(gl24$c_bm == 0.25),
          all(round(100 * gl24$gain[gl24$N == 70]) %in% 7:8),
          all(abs(100 * gl24$gain[gl24$N == 35] - 1) < 1))
stopifnot(setequal(unique(gain_hl$c_bm[!(gain_hl$design == 'Hybrid' &
  gain_hl$t1half %in% c(0.2, 2, 4))]), c(0.30, 0.45)))
## Round half up, so text matches tables at x.xxx5.
ss_a1 <- function(d) round(ssnull$reject[ssnull$analysis == 'A1b' &
                                           ssnull$design %in% d] + 1e-9, 3)
## Bias of the estimate in the base grid's alternative settings, by
## analysis: on/off robust (E1cr2), known (E2cr2) and selected
## (E7null_cr2) half-life; theta_true = -c_bm x 8.
est_bias <- row_all |>
  filter(source == 't1', c_bm > 0,
         method %in% c('E1cr2', 'E2cr2', 'E7null_cr2'), valid) |>
  group_by(method, cell_id) |>
  summarise(bias = mean(estimate) + first(c_bm) * 8,
            rel = (mean(estimate) + first(c_bm) * 8) / (first(c_bm) * 8),
            .groups = 'drop')
stopifnot(nrow(est_bias) == 72)
eb <- function(m, f) f(est_bias[est_bias$method == m, ])
eb_mabs <- function(m) eb(m, function(x) mean(abs(x$bias)))
eb_max <- function(m) eb(m, function(x) max(abs(x$bias)))
eb_rel <- function(m) eb(m, function(x) max(abs(x$rel)))
stopifnot(eb_mabs('E2cr2') < eb_mabs('E7null_cr2'),
          eb_mabs('E7null_cr2') < eb_mabs('E1cr2'))
## Bias of the selected-half-life estimate over families 1 to 4
## (alternative settings; theta_true = -c_bm x 8), with its MCSE.
est_bias_f <- row_all |>
  filter(c_bm > 0, method == 'E7null_cr2', valid) |>
  group_by(family, cell_id, c_bm, N) |>
  summarise(bias = mean(estimate) + first(c_bm) * 8,
            mcse = sd(estimate) / sqrt(n()), .groups = 'drop') |>
  mutate(rel = bias / (c_bm * 8))
stopifnot(setequal(unique(est_bias_f$family), as.character(1:4)))
ebf_top <- est_bias_f[which.max(abs(est_bias_f$rel)), ]
stopifnot(ebf_top$family == '2', abs(ebf_top$c_bm - 0.25) < 1e-8,
          grepl('t4.0', ebf_top$cell_id, fixed = TRUE))
## Fall in power of the selected-half-life analysis from 10 to 30
## percent dropout, by N, averaged over the two mechanisms. Settings
## have separate seeds, so the SE adds binomial variances.
dr_fall <- g10a |>
  group_by(N, dropout_mech) |>
  summarise(d = reject[dropout_rate == 0.1] - reject[dropout_rate == 0.3],
            v = sum(reject * (1 - reject) / n), .groups = 'drop') |>
  group_by(N) |>
  summarise(fall = mean(d), se = sqrt(sum(v)) / n(), .groups = 'drop')
stopifnot(nrow(dr_fall) == 2, all(dr_fall$fall > 0),
          all(dr_fall$fall < 2 * dr_fall$se))
