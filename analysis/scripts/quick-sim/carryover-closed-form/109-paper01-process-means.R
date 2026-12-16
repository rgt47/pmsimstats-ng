# Paper 01, section 2.2: the means of the three processes on path 1 of
# the Hybrid design, and the expected outcome they produce.
# Output: analysis/figures/paper01/fig-process-means.{pdf,png}

library(ggplot2)
pkgload::load_all('/Users/zenn/prj/sfw/20-gxn1/gxn1', quiet = TRUE)

here <- 'analysis/scripts/quick-sim/carryover-closed-form'
source(file.path(here, 'paper01-palette.R'))
out_dir <- 'analysis/figures/paper01'

des <- design_example('Hybrid')
spec <- spec_construct('sep', 'proportional', cbm = 0.25, rho = 0.7)
p1 <- build(spec, des, t_half = 0.5)$paths[[1]]
clk <- design_clocks(des)[[1]]

proc_names <- c(br = 'Drug response', pb = 'Placebo response',
                tv = 'Natural course')
proc <- purrr::map(names(proc_names), \(k) {
  data.frame(w = c(0, clk$w), mean = c(0, p1$mu[p1$index[[k]]]),
             process = proc_names[[k]])
}) |> purrr::list_rbind()
proc$process <- factor(proc$process, levels = proc_names)

bl <- p1$mu[p1$labels == 'BL']
tot <- aggregate(mean ~ w, data = proc, FUN = sum)
tot$outcome <- bl - tot$mean
stopifnot(nrow(tot) == length(clk$w) + 1)

# Shade the interval ending at each on-drug visit.
prev_w <- c(0, head(clk$w, -1))
spans <- data.frame(start = prev_w[clk$on], end = clk$w[clk$on])

col <- c(`Drug response` = '#0072B2', `Placebo response` = '#999999',
         `Natural course` = '#E69F00')

base <- theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), legend.position = 'bottom')

pa <- ggplot(proc, aes(w, mean, colour = process)) +
  geom_rect(data = spans, inherit.aes = FALSE,
            aes(xmin = start, xmax = end, ymin = -Inf, ymax = Inf),
            fill = 'grey92') +
  geom_line(linewidth = 0.7) + geom_point(size = 1.8) +
  scale_colour_manual(values = col, name = NULL) +
  labs(x = 'Week', y = 'Mean of the process', title = '(a) Process means') +
  base

pb <- ggplot(tot, aes(w, outcome)) +
  geom_rect(data = spans, inherit.aes = FALSE,
            aes(xmin = start, xmax = end, ymin = -Inf, ymax = Inf),
            fill = 'grey92') +
  geom_line(linewidth = 0.7) + geom_point(size = 1.8) +
  labs(x = 'Week', y = 'Expected outcome',
       title = '(b) Expected outcome') +
  base

fig <- patchwork::wrap_plots(pa, pb, ncol = 2)
ggsave(file.path(out_dir, 'fig-process-means.pdf'), fig,
       width = 7, height = 3.2)
ggsave(file.path(out_dir, 'fig-process-means.png'), fig,
       width = 7, height = 3.2, dpi = 300)
print(round(cbind(tot, on = c(NA, clk$on)), 2))
