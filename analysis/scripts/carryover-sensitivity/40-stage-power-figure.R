## analysis/scripts/carryover-sensitivity/40-stage-power-figure.R
##
## Power against carryover half-life for the five rungs of paper 02's
## analysis ladder (A0b to A4b) on the corrected 30-cell grid (simrun
## job 27), one panel per design. A4b (stored E7null_cr2, G10 in the
## companion papers) was fitted afterward to the same trials by
## 41-run-g10-backfill.R; replicates whose G9 refit failed the pairing
## guard are dropped. It replaces the job 26 figure 02xs-power-by-spec
## for paper 02. It reads the per-replicate output and runs no
## simulation. Run from the repository root:
##   Rscript analysis/scripts/carryover-sensitivity/40-stage-power-figure.R
## Writes analysis/figures/02-power-by-half-life.{pdf,png}.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

root <- here::here()
source(file.path(root, 'analysis/scripts/carryover-sensitivity',
                 'spec-labels.R'))
## Parameter set from PAPER02_PARAMS (p02-sources.R). Under the published
## set A4b was fitted in the run itself and the backfill does not apply.
source(file.path(root, 'analysis/scripts/carryover-sensitivity',
                 'p02-sources.R'))
run_dir <- p02_run('tier1-g-vs-f-e0')
a <- readRDS(file.path(run_dir, 'all.rds'))
s <- readRDS(file.path(run_dir, 'summary.rds'))

## ROW=1: use the fits that include the baseline row (A1b to A4b of scripts
## 59 and 75, job 27 cells), under the stored method codes.
row_mode <- Sys.getenv('ROW', '0') == '1'
row_reps <- function() {
  pd <- file.path(root, 'analysis/data/carryover-sensitivity/published')
  code <- c(A1b = 'E1', A2b = 'E1cr2', A3b = 'E2cr2', A5 = 'E7null_cr2')
  dplyr::bind_rows(readRDS(file.path(pd, 'ladder-baseline-a1/all.rds')),
                   readRDS(file.path(pd, 'ladder-baseline/all.rds')),
                   readRDS(file.path(pd, 'a5-baseline/all.rds'))) |>
    dplyr::filter(source == 't1', method %in% names(code)) |>
    dplyr::mutate(method = unname(code[method]))
}
if (row_mode) {
  stopifnot(p02_published())
  meta0 <- a |> distinct(cell_id, design, N, c_bm, t1half)
  a <- row_reps() |> select(cell_id, rep, method, p_value, converged) |>
    left_join(meta0, by = 'cell_id')
  s <- NULL
}

## A0b (E0) is liberal, so its power is not comparable; it is omitted.
stored <- c('E1', 'E1cr2', 'E2cr2')
meta <- a |> distinct(cell_id, design, N, c_bm, t1half)
if (p02_backfill()) {
  dat_dir <- file.path(root, 'analysis/data/carryover-sensitivity')
  bf <- readRDS(file.path(dat_dir, 'g10-backfill', 'all.rds'))
  guard <- readRDS(file.path(dat_dir, 'g10-backfill', 'guard.rds'))
  a4 <- bf |>
    filter(source == 't1', method == 'E7null_cr2') |>
    semi_join(guard |> filter(match), by = c('source', 'cell_id', 'rep')) |>
    select(cell_id, rep, method, p_value, converged) |>
    left_join(meta, by = 'cell_id')
} else {
  stored <- c(stored, 'E7null_cr2')
  a4 <- NULL
}
stopifnot(is.null(a4) || !anyNA(a4$t1half))

a <- a |>
  filter(method %in% stored) |>
  select(cell_id, rep, method, p_value, converged, design, N, c_bm,
         t1half) |>
  bind_rows(a4) |>
  filter(c_bm == 0.45, N == 70)

cell <- a |>
  filter(converged, !is.na(p_value)) |>
  group_by(design, t1half, method) |>
  summarise(n = n(), power = mean(p_value < 0.05), .groups = 'drop') |>
  mutate(mcse = sqrt(power * (1 - power) / n))

## Reject rates of the stored analyses must reproduce the stored summary.
if (!row_mode) {
  chk <- cell |>
    filter(method %in% stored) |>
    inner_join(s |> filter(c_bm == 0.45, N == 70) |>
                 select(design, t1half, method, reject),
               by = c('design', 't1half', 'method'))
  stopifnot(nrow(chk) == sum(cell$method %in% stored),
            max(abs(chk$power - chk$reject)) < 1e-9,
            sum(cell$method == 'E7null_cr2') == 9)
}
stopifnot(sum(cell$method == 'E7null_cr2') == 9)

d <- cell |>
  mutate(Analysis = factor(to_a(method), levels = setdiff(a_order, 'A0b')),
         design = factor(design, levels = c('CO', 'OLBDC', 'Hybrid'),
                         labels = c('CO', 'OL+BDC', 'Hybrid')))

cols <- c(A0b = '#7F7F7F', A1b = '#56B4E9', A2b = '#0072B2',
          A3b = '#009E73', A4b = '#D55E00')
shp <- c(A0b = 15, A1b = 1, A2b = 16, A3b = 16, A4b = 17)
lty <- c(A0b = 'dotted', A1b = 'dashed', A2b = 'solid', A3b = 'solid',
         A4b = 'solid')
dodge <- position_dodge(width = 0.06)
## NAMES=1 (2026-12-16): descriptive analysis names in the legend.
names_mode <- Sys.getenv('NAMES', '0') == '1'
a_disp <- if (names_mode) c(A1b = 'On/off, model SE', A2b = 'On/off, robust SE',
                            A3b = 'Weighted, true t\u00bd',
                            A4b = 'Weighted, AIC t\u00bd') else waiver()

p <- ggplot(d, aes(t1half, power, colour = Analysis, shape = Analysis,
                   linetype = Analysis, group = Analysis)) +
  geom_line(position = dodge, linewidth = 0.5) +
  geom_errorbar(aes(ymin = power - 2 * mcse, ymax = power + 2 * mcse),
                position = dodge, width = 0, linewidth = 0.3) +
  geom_point(position = dodge, size = 1.8, stroke = 0.7) +
  facet_wrap(~ design, nrow = 1) +
  scale_colour_manual(values = cols, labels = a_disp) +
  scale_shape_manual(values = shp, labels = a_disp) +
  scale_linetype_manual(values = lty, labels = a_disp) +
  scale_x_continuous(breaks = c(0, 0.5, 1)) +
  labs(x = 'Carryover half-life (weeks)', y = 'Power') +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = 'grey92', colour = NA),
        legend.position = 'top', legend.title = element_blank())

fig_dir <- Sys.getenv('POWER_FIG_DIR', file.path(root, 'analysis/figures'))
fig_base <- paste0(p02_fig('02-power-by-half-life'), if (row_mode) '-row')
ggsave(file.path(fig_dir, paste0(fig_base, '.pdf')), p,
       width = 6.5, height = 3.2)
ggsave(file.path(fig_dir, paste0(fig_base, '.png')), p,
       width = 6.5, height = 3.2, dpi = 300)
