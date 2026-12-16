## Figure 1 of paper 01: the data-generating process as a pipeline, from the
## estimand (story-14, 2026-12-16) to the estimates, with the closed forms as a branch that previews power and checks
## the simulated estimates.
##
## Run from the repository root:
##   Rscript analysis/scripts/quick-sim/carryover-closed-form/44-paper01-pipeline.R
if (!dir.exists('analysis/scripts')) stop('run this script from the repository root')
suppressMessages(library(ggplot2))
fd <- 'analysis/figures/paper01/'
dir.create(fd, recursive = TRUE, showWarnings = FALSE)

steps <- data.frame(
  title = c('Estimand', 'Design', 'Clocks', 'Processes', 'Mean and\ncovariance', 'Gates',
            'Draw', 'Analysis'),
  detail = c('target,\nperformance\nmeasures', 'schedule, paths,\nexpectancy', 'time on drug,\nexpectancy time,\ncalendar time',
             'mean curves,\nSDs, carryover', 'serial and\ncross-process\ncorrelation,\neffect modifier',
             'positive definite,\nfeasibility\nbound', 'trials; optional\nmissing data',
             'contrast or\nmixed model;\nestimates'))
w <- 0.86; gap <- 0.17
steps$x <- seq(0, by = w + gap, length.out = nrow(steps))
steps$fill <- ifelse(steps$title == 'Gates', 'gate', 'step')
y0 <- 0; y1 <- 1
cf <- data.frame(xmin = steps$x[5], xmax = steps$x[8] + w, ymin = -0.78, ymax = -0.38)

p <- ggplot() +
  geom_rect(data = steps, aes(xmin = x, xmax = x + w, ymin = y0, ymax = y1, fill = fill),
            colour = 'grey30', linewidth = 0.3) +
  geom_text(data = steps, aes(x = x + w / 2, y = 0.80, label = title),
            fontface = 'bold', size = 2.5, lineheight = 0.9) +
  geom_text(data = steps, aes(x = x + w / 2, y = 0.36, label = detail),
            size = 2.05, lineheight = 0.95, colour = 'grey15') +
  geom_segment(data = steps[-nrow(steps), ], aes(x = x + w + 0.02, xend = x + w + gap - 0.02,
                                                y = 0.5, yend = 0.5),
               arrow = arrow(length = unit(1.4, 'mm'), type = 'closed'), linewidth = 0.35) +
  geom_rect(data = cf, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = 'white', colour = 'grey30', linewidth = 0.3, linetype = 'dashed') +
  annotate('text', x = (cf$xmin + cf$xmax) / 2, y = (cf$ymin + cf$ymax) / 2,
           label = 'Closed forms: moments, power and bias of the contrasts, before any draw',
           size = 2.3) +
  annotate('segment', x = steps$x[5] + w / 2, xend = steps$x[5] + w / 2, y = y0 - 0.02,
           yend = cf$ymax + 0.02, linewidth = 0.35,
           arrow = arrow(length = unit(1.4, 'mm'), type = 'closed')) +
  annotate('segment', x = steps$x[8] + w / 2, xend = steps$x[8] + w / 2, y = cf$ymax + 0.02,
           yend = y0 - 0.02, linewidth = 0.35, linetype = 'dashed',
           arrow = arrow(length = unit(1.4, 'mm'), type = 'closed', ends = 'last')) +
  annotate('text', x = steps$x[8] + w / 2 + 0.05, y = (y0 + cf$ymax) / 2, label = 'check',
           hjust = 0, size = 2.1, fontface = 'italic') +
  scale_fill_manual(values = c(step = 'grey94', gate = '#D6E6F2'), guide = 'none') +
  coord_cartesian(xlim = c(-0.02, max(steps$x) + w + 0.02), ylim = c(-0.82, 1.04), expand = FALSE) +
  theme_void()

ggsave(paste0(fd, 'fig-pipeline.png'), p, width = 6.5, height = 1.95, dpi = 300)
ggsave(paste0(fd, 'fig-pipeline.pdf'), p, width = 6.5, height = 1.95)
