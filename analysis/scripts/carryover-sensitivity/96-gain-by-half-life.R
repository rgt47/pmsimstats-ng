## analysis/scripts/carryover-sensitivity/96-gain-by-half-life.R
##
## Figure of paper 02 (2026-12-17; independent review 2026-12-17,
## item 1): the paired power gain of the selected-half-life analysis
## over the robust on/off analysis, against the true carryover
## half-life, by design. The cells and paired standard errors are
## `gain_hl` of the report's shared-data.R, computed from the stored
## per-trial rejections; this script runs no simulation.
##
## Usage (from the repository root):
##   Rscript analysis/scripts/carryover-sensitivity/96-gain-by-half-life.R
## Writes analysis/figures/02-gain-by-half-life.{pdf,png}.

suppressMessages({
  library(tibble); library(dplyr); library(tidyr); library(knitr)
  library(ggplot2)
})
source(here::here('analysis/report/02-carryover-sensitivity/shared-data.R'))

lab <- c(CO = 'Crossover (CO)', OLBDC = 'OL+BDC', Hybrid = 'Hybrid')
d <- gain_hl |>
  mutate(design = factor(lab[design], levels = lab),
         N = factor(N),
         c_bm = factor(sprintf('%.2f', c_bm)),
         x = factor(t1half, levels = sort(unique(t1half))))

p <- ggplot(d, aes(x, 100 * gain, colour = N, shape = c_bm)) +
  geom_hline(yintercept = 0, colour = 'grey50') +
  geom_errorbar(aes(ymin = 100 * (gain - 2 * se),
                    ymax = 100 * (gain + 2 * se)),
                width = 0, position = position_dodge(width = 0.5)) +
  geom_point(size = 2, position = position_dodge(width = 0.5)) +
  facet_wrap(~ design, nrow = 1, scales = 'free_x') +
  scale_colour_manual(values = c('35' = '#1b6ca8', '70' = '#c4512b')) +
  scale_shape_manual(values = c('0.25' = 17, '0.30' = 15, '0.45' = 16)) +
  labs(x = 'True carryover half-life (weeks)',
       y = 'Power gain (percentage points)',
       colour = expression(italic(N)),
       shape = expression(italic(c)[bm])) +
  theme_bw(base_size = 10) +
  theme(legend.position = 'bottom', panel.grid.minor = element_blank())

out <- here::here('analysis/figures/02-gain-by-half-life')
ggsave(paste0(out, '.pdf'), p, width = 7.5, height = 3.4)
ggsave(paste0(out, '.png'), p, width = 7.5, height = 3.4, dpi = 200)
cat('Written:', out, '{.pdf,.png}\n')
