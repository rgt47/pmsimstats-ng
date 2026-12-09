## analysis/scripts/carryover-sensitivity/82-extensions-figure.R
##
## Figure of the graded misspecification study (docs/79 item 20): power
## of A1 to A4 against the degree of mismatch, at c_bm = 0.45, N = 70,
## in the Hybrid and OL+BDC designs. Left panels: the half-life used by
## A3 (the true half-life is 1 week). Right panels: the Weibull shape of
## the data-generating decay, analyzed with an exponential decay. Reads
## summary-cells.csv from script 81. Every analysis includes the
## baseline row.
##
## Usage (repository root):
##   Rscript analysis/scripts/carryover-sensitivity/82-extensions-figure.R
suppressMessages({library(dplyr); library(ggplot2)})
base <- 'analysis/data/carryover-sensitivity/published/extensions-baseline'
d <- read.csv(file.path(base, 'summary-cells.csv')) |>
  filter(study == 'graded', c_bm > 0.4) |>
  mutate(design = factor(design, c('Hybrid', 'OLBDC'), c('Hybrid', 'OL+BDC')),
         x = ifelse(axis == 'halflife', analysis_t1half, weibull_shape),
         panel = factor(axis, c('halflife', 'shape'),
                        c('Half-life used by A3 (weeks)',
                          'Weibull shape of the true decay')))
cols <- c(A1 = '#56B4E9', A2 = '#0072B2', A3 = '#009E73', A4 = '#D55E00')
shp <- c(A1 = 1, A2 = 16, A3 = 16, A4 = 17)
lty <- c(A1 = 'dashed', A2 = 'solid', A3 = 'solid', A4 = 'solid')
p <- ggplot(d, aes(x, rejection, colour = analysis, shape = analysis,
                   linetype = analysis, group = analysis)) +
  geom_line(linewidth = 0.5) +
  geom_pointrange(aes(ymin = rejection - 2 * mcse,
                      ymax = rejection + 2 * mcse), size = 0.25,
                  linewidth = 0.3) +
  geom_vline(data = data.frame(panel = factor('Half-life used by A3 (weeks)',
                                              levels(d$panel)), x = 1),
             aes(xintercept = x), colour = 'grey50', linetype = 'dotted',
             inherit.aes = FALSE) +
  facet_grid(design ~ panel, scales = 'free_x') +
  scale_x_continuous(trans = 'log2',
                     breaks = c(0.1, 0.25, 0.5, 1, 2, 4, 8),
                     labels = function(b) format(b, drop0trailing = TRUE)) +
  scale_colour_manual(values = cols) +
  scale_shape_manual(values = shp) +
  scale_linetype_manual(values = lty) +
  labs(x = NULL, y = 'Power', colour = NULL, shape = NULL,
       linetype = NULL) +
  theme_bw(base_size = 10) +
  theme(legend.position = 'bottom', strip.background = element_blank(),
        panel.grid.minor = element_blank())
dir.create('analysis/figures', showWarnings = FALSE)
ggsave('analysis/figures/02-graded-misspecification.png', p, width = 7,
       height = 4.6, dpi = 200)
ggsave('analysis/figures/02-graded-misspecification.pdf', p, width = 7,
       height = 4.6)
cat('wrote analysis/figures/02-graded-misspecification.{png,pdf}\n')
