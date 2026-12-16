## 93-paper01-three-designs-figures.R
##
## Figures of paper 01 for the parallel-group, AB/BA and Hybrid designs,
## closed form (story-14, 2026-12-16):
##   fig-te-bias-designs   main text: the parts of the treatment bias, by
##                         design, at half-lives 0, 0.5, 1 and 2 weeks
##   fig-int-power-designs supplement: interaction power and shortfall
##   fig-n80-halflife      supplement: Hybrid N for 80% power (from script 105)
## Reads interaction.csv, treatment.csv and n80-single-set.csv.
##
## Run from the repository root:
##   Rscript analysis/scripts/quick-sim/carryover-closed-form/93-paper01-three-designs-figures.R
if (!dir.exists('analysis/scripts')) stop('run this script from the repository root')
suppressMessages({library(ggplot2); library(patchwork)})
source('analysis/scripts/quick-sim/carryover-closed-form/paper01-palette.R')
id <- 'analysis/data/quick-sim/carryover-closed-form/paper01-designs/'
fd <- 'analysis/figures/paper01/'
pl <- c(Proportional = 'Proportional', Decaying = 'Decaying',
        Constant = 'Constant after first exposure',
        `Constant after first exposure` = 'Constant after first exposure',
        `Mean shift` = 'Mean shift')
th <- theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank(), legend.position = 'bottom')
sx <- scale_x_continuous(breaks = c(0, 0.5, 1, 1.5, 2))
prof_scales <- list(scale_colour_manual(values = PROFILE_COL),
                    scale_linetype_manual(values = PROFILE_LTY))
save_fig <- function(p, name, w, h) {
  ggsave(paste0(fd, name, '.png'), p, width = w, height = h, dpi = 300)
  ggsave(paste0(fd, name, '.pdf'), p, width = w, height = h)
}

ic <- read.csv(paste0(id, 'interaction.csv'))
ic$Design <- factor(DESIGN_NAMES[ic$design], DESIGN_NAMES)
ic$Profile <- factor(pl[ic$profile], PROFILE_NAMES)
stopifnot(!anyNA(ic$Design), !anyNA(ic$Profile))
ic$shortfall[abs(ic$shortfall) < 1e-9] <- 0
pw <- ggplot(ic, aes(t_half, power, colour = Profile, linetype = Profile)) +
  geom_line(linewidth = 0.6) + geom_point(size = 1.4) + facet_wrap(~Design) + sx +
  prof_scales + scale_y_continuous(limits = c(0, 0.32)) +
  labs(x = NULL, y = 'Power, N = 70', colour = NULL, linetype = NULL) + th +
  theme(legend.position = 'bottom')
sf <- ggplot(ic[ic$design != 'Parallel', ], aes(t_half, 100 * shortfall, colour = Profile,
                                               linetype = Profile)) +
  geom_line(linewidth = 0.6) + geom_point(size = 1.4) + facet_wrap(~Design, drop = TRUE) + sx + prof_scales +
  labs(x = 'Carryover half-life (weeks)', y = 'Shortfall (%)', colour = NULL, linetype = NULL) + th
save_fig((pw / (plot_spacer() + sf + plot_layout(widths = c(1, 2)))) +
           plot_layout(guides = 'collect') & theme(legend.position = 'bottom'),
         'fig-int-power-designs', 7.2, 5.6)

te <- read.csv(paste0(id, 'treatment.csv'))
te <- te[te$t_half %in% c(0, 0.5, 1, 2), ]
te[is.na(te)] <- 0
stopifnot(max(abs(te$carry + te$pb + te$tv - te$bias)) < 1e-9)
long <- do.call(rbind, lapply(c(Carryover = 'carry', `Natural course` = 'tv', Placebo = 'pb'),
  function(k) data.frame(Design = te$design, t_half = te$t_half, pct = 100 * te[[k]] / te$theta)))
long$Part <- factor(rep(names(PART_FILL), each = nrow(te)), names(PART_FILL))
long$Design <- factor(DESIGN_NAMES[long$Design], DESIGN_NAMES)
te$Design <- factor(DESIGN_NAMES[te$design], DESIGN_NAMES)
hl_lab <- function(x) paste0('Half-life ', x, ifelse(x == '1', ' week', ' weeks'))
f2 <- ggplot(long, aes(Design, pct, fill = Part)) + geom_col(width = 0.65) +
  geom_point(data = te, aes(Design, 100 * bias / theta), inherit.aes = FALSE, shape = 18, size = 3) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  facet_wrap(~t_half, nrow = 1, labeller = labeller(t_half = hl_lab)) +
  scale_fill_manual(values = PART_FILL) +
  labs(x = NULL, y = 'Bias against the treatment effect (% of effect)', fill = NULL) + th +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_fig(f2, 'fig-te-bias-designs', 7.2, 3.8)
cat('max |parts - bias| =', signif(max(abs(te$carry + te$pb + te$tv - te$bias)), 3), 'over', nrow(te), 'cells\n')

nn <- read.csv(paste0(id, 'n80-single-set.csv'))
nn$Profile <- factor(pl[nn$profile], PROFILE_NAMES)
nn$Structure <- factor(c(CS = 'Compound symmetry', sep = 'Separable')[nn$construct],
                       c('Separable', 'Compound symmetry'))
stopifnot(!anyNA(nn$Profile), !anyNA(nn$Structure))
none <- nn[is.na(nn$N80) & nn$t_half > 0, ]
none$N80 <- 5000
f7 <- ggplot(nn[!is.na(nn$N80), ], aes(t_half, N80, colour = Profile, linetype = Profile)) +
  geom_line(linewidth = 0.6) + geom_point(size = 1.4) +
  geom_point(data = none, shape = 17, size = 2.2, show.legend = FALSE) +
  facet_wrap(~Structure) + sx +
  scale_y_log10(breaks = c(50, 100, 200, 500, 1000, 2000, 5000),
                labels = c('50', '100', '200', '500', '1000', '2000', 'none')) +
  prof_scales + labs(x = 'Carryover half-life (weeks)', y = 'Total N for 80% power',
                     colour = NULL, linetype = NULL) + th
save_fig(f7, 'fig-n80-halflife', 7.2, 3.6)
