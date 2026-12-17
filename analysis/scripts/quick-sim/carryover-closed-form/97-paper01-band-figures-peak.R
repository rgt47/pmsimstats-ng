## 97-paper01-band-figures-peak.R
##
## The profile figure of paper 01, section 2.2.6 (story-14, 2026-12-16).
## Panel (a): the expected total improvement on path 1 of the Hybrid design
## for a biomarker one standard deviation above its mean, at its mean, and
## one below, proportional profile on the peak scale, half-life 0.5 week.
## Panel (b): the spread between those participants, 2 c_bm g_t sigma_BR,
## on path 1 under each profile at half-lives 0, 0.5 and 1 week. Reads the
## closed-form outputs of
## analysis/scripts/quick-sim/hybrid-design-primer/10-band-figures-refined.R.
## It replaces the earlier fig-band-trajectory and fig-band-width.
##
## Run from the repository root, after script 10:
##   Rscript analysis/scripts/quick-sim/carryover-closed-form/97-paper01-band-figures-peak.R
if (!dir.exists('analysis/scripts')) stop('run this script from the repository root')
suppressMessages({library(data.table); library(ggplot2); library(patchwork)})
source('analysis/scripts/quick-sim/carryover-closed-form/paper01-palette.R')
dd <- 'analysis/data/quick-sim/hybrid-design-primer/refined/'
fig_paper <- 'analysis/figures/paper01'
comp <- fread(paste0(dd, 'component-means.csv'))
band <- fread(paste0(dd, 'band-width.csv'))
stopifnot('proportional_peak' %in% band$profile)
CBM <- 0.25; SD_BR <- 8

PROP <- 'proportional_peak'
DRAWN <- c(PROP, 'decaying', 'constant', 'mean_shift')
LABS <- setNames(PROFILE_NAMES, DRAWN)
ink <- '#0b0b0b'; ink2 <- '#52514e'; surface <- '#fcfcfb'; grid_col <- '#e6e5e1'
on_fill <- '#dbe8f8'
prof_pal <- PROFILE_COL
prof_lty <- PROFILE_LTY
theme_fig <- function() {
  theme_minimal(base_size = 10) +
    theme(plot.background = element_rect(fill = surface, colour = NA),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = grid_col, linewidth = 0.3),
          axis.text = element_text(colour = ink2), axis.title = element_text(colour = ink2),
          strip.text = element_text(colour = ink, face = 'bold', hjust = 0),
          legend.position = 'top', legend.justification = 'left',
          legend.title = element_blank(), legend.text = element_text(colour = ink))
}
save_paper <- function(g, name, w, h) {
  ggsave(file.path(fig_paper, paste0(name, '.png')), g, width = w, height = h, dpi = 300,
         bg = surface)
  ggsave(file.path(fig_paper, paste0(name, '.pdf')), g, width = w, height = h)
}
on_rects <- function(paths = sort(unique(comp$path))) {
  rbindlist(lapply(paths, function(k) {
    ck <- comp[t_half == 0 & path == k][order(visit)]
    w0 <- c(0, ck$week[-nrow(ck)])
    data.table(path = k, xmin = w0[ck$on], xmax = ck$week[ck$on])
  }))
}
path_lab <- function(k) paste('Path', k)
th_lab <- function(th) sprintf('Half-life %s week%s', th, ifelse(th == 1, '', 's'))

## Panel (a): the band on the trajectory, path 1, half-life 0.5 week.
bt <- merge(comp[t_half == 0.5 & path == 1, .(path, visit, week, on, total)],
            band[profile == PROP & path == 1 & abs(t_half - 0.5) < 1e-9, .(path, visit, shift)],
            by = c('path', 'visit'))
bt[, `:=`(hi = total + shift, lo = total - shift, pl = path_lab(path))]
btl <- melt(bt, id.vars = c('pl', 'week', 'on'), measure.vars = c('hi', 'total', 'lo'),
            variable.name = 'who')
btl[, who := factor(who, c('hi', 'total', 'lo'),
                    c('Biomarker 1 SD above mean', 'Biomarker at mean',
                      'Biomarker 1 SD below mean'))]
g2 <- ggplot(bt, aes(week)) +
  geom_rect(data = on_rects(1), aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
            inherit.aes = FALSE, fill = on_fill, alpha = 0.6) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = PROFILE_COL[['Proportional']], alpha = 0.25) +
  geom_line(data = btl, aes(y = value, linetype = who), colour = ink, linewidth = 0.5) +
  geom_point(data = btl[who != 'Biomarker at mean'], aes(y = value, shape = on), size = 1.6,
             colour = ink) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), guide = 'none') +
  scale_linetype_manual(values = c('solid', 'dotted', 'longdash')) +
  labs(x = 'Week', y = 'Expected total\nimprovement', title = '(a) Path 1, proportional profile, half-life 0.5 week') +
  theme_fig() + theme(plot.title = element_text(size = 9, colour = ink))

## Panel (b): spread by visit on path 1, four profiles, three half-lives.
bw1 <- band[path == 1 & profile %in% DRAWN & t_half %in% c(0, 0.5, 1)]
bw1[, `:=`(prof = factor(LABS[profile], LABS[DRAWN]),
           hl = factor(th_lab(t_half), th_lab(c(0, 0.5, 1))))]
g4 <- ggplot(bw1, aes(week, W, colour = prof, linetype = prof)) +
  geom_rect(data = on_rects(1), aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
            inherit.aes = FALSE, fill = on_fill, alpha = 0.6) +
  geom_hline(yintercept = 2 * CBM * SD_BR, colour = ink2, linewidth = 0.3) +
  geom_line(linewidth = 0.6) + geom_point(aes(shape = on), size = 1.7) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), guide = 'none') +
  scale_colour_manual(values = prof_pal) + scale_linetype_manual(values = prof_lty) +
  facet_wrap(~ hl, nrow = 1) +
  labs(x = 'Week', y = 'Spread\n(outcome units)', title = '(b) Spread by profile, path 1') +
  theme_fig() + theme(plot.title = element_text(size = 9, colour = ink)) +
  guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2))
save_paper(g2 / g4 + plot_layout(heights = c(1, 1.15)), 'fig-profiles', 7.2, 5.6)
