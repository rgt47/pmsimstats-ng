## Figures of the closed-form study (docs/37), drawn from the output of
## 53-e9-closed-form-gxn1.R. Replaces the figure section of
## 01-e9-closed-form.R.
##
## Run from the repository root (gxn1 installed):
##   Rscript analysis/scripts/quick-sim/carryover-closed-form/54-e9-figures-gxn1.R \
##     [--data-dir DIR] [--fig-dir DIR]
suppressMessages({library(data.table); library(ggplot2); library(gxn1)})
args <- commandArgs(trailingOnly = TRUE)
opt <- function(k, d) if (k %in% args) args[which(args == k) + 1] else d
data_dir <- opt('--data-dir', 'analysis/data/quick-sim/carryover-closed-form/e9-gxn1')
fig_dir <- opt('--fig-dir', 'docs/figures')
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
CBM <- 0.25
ALPHA <- 0.05
N <- 70L
DESIGNS <- c('Hybrid', 'OL+BDC', 'CO')
mc_reps <- as.integer(sub('mc_reps ', '', grep('^mc_reps', readLines(file.path(data_dir, 'run-info.txt')), value = TRUE)))
curves_all <- fread(file.path(data_dir, 'e9-closed-form-curves-designs.csv'))
curves <- curves_all[design == 'Hybrid']
val <- fread(file.path(data_dir, 'e9-closed-form-vs-mc.csv'))
gap_curve <- fread(file.path(data_dir, 'e9-power-vs-gap.csv'))
hm <- fread(file.path(data_dir, 'e9-power-heatmap.csv'))
## Where the coupling rules sit: the patient-weighted mean of 1 - the mean
## off-drug coupling over paths (post-baseline visits).
hy <- design_paper01('Hybrid')
w_path <- allocate_n(hy$weights, N) / N
rule_pts <- rbindlist(lapply(c(0, 0.2, 0.5, 1, 2), function(th) {
  b <- build(spec_construct('CS', 'graded', CBM), hy, th)
  gp <- vapply(seq_along(b$paths), function(k) {
    ck <- design_clocks(hy)[[k]]
    mean(link_profile('graded', ck, b$paths[[k]]$mu[b$paths[[k]]$index$br], th)[!ck$on])
  }, 0)
  data.table(rule = 'graded', t_half = th, gap = 1 - sum(w_path * gp))
}))
rule_pts <- rbind(rule_pts, data.table(rule = 'step', t_half = 0.1, gap = 0))
## 01-e9-closed-form.R rounded the gaps to three digits (in place, when it printed them) before drawing.
rule_pts[, gap := round(gap, 3)]

## ---------------- figures ----------------
ink <- '#0b0b0b'; ink2 <- '#52514e'; surface <- '#fcfcfb'
rule_lab <- c(step = 'Step coupling (published)', graded = 'Graded coupling',
              mean = 'Mean moderation', mean_decayed = 'Decayed mean moderation')
## Validated categorical slots (CVD and normal-vision checks pass; three
## are below 3:1 contrast, so each rule also has its own line type and the
## whitepaper carries every value in tables).
pal <- setNames(c('#2a78d6', '#1baf7a', '#eda100', '#e87ba4'), rule_lab)
lty <- setNames(c('solid', 'solid', 'solid', 'dashed'), rule_lab)
var_lev <- c(E9b = 'E9b: baseline counted off drug (as in the published lmer)',
             E9 = 'E9: post-baseline visits only')
con_lab <- c(CS = 'Compound symmetry (published)', covar = 'AR(1), covar cross-factor',
             sep = 'AR(1), separable')
theme_fig <- function() {
  theme_minimal(base_size = 11) +
    theme(plot.background = element_rect(fill = surface, colour = NA),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = '#e6e5e1', linewidth = 0.3),
          axis.text = element_text(colour = ink2), axis.title = element_text(colour = ink2),
          strip.text = element_text(colour = ink, face = 'bold', hjust = 0),
          plot.title = element_text(colour = ink, face = 'bold'),
          plot.subtitle = element_text(colour = ink2),
          plot.caption = element_text(colour = ink2, hjust = 0),
          plot.title.position = 'plot', plot.caption.position = 'plot',
          legend.position = 'top', legend.justification = 'left',
          legend.title = element_blank(), legend.text = element_text(colour = ink))
}
## Half-life 0 plotted at the left edge of the log axis.
x0 <- 0.018
prep <- function(dt) {
  dt <- copy(dt)
  dt[, rule := factor(rule_lab[rule], levels = rule_lab)]
  dt[, variant := factor(var_lev[variant], levels = var_lev)]
  dt[, construct := factor(con_lab[construct], levels = con_lab)]
  dt[, x := ifelse(t_half == 0, x0, t_half)]
  dt
}
fd <- prep(curves)
pts <- prep(val[c.bm == CBM & design == 'Hybrid'])
power_plot <- function(fdd, ptd, facet, title, subtitle) {
  ggplot(fdd[t_half > 0], aes(x, power, colour = rule, linetype = rule)) +
    geom_hline(yintercept = ALPHA, colour = ink2, linewidth = 0.4, linetype = 'dashed') +
    geom_line(linewidth = 0.9) +
    geom_point(data = fdd[t_half == 0], size = 2.6, show.legend = FALSE) +
    geom_point(data = ptd, aes(y = mc_power), shape = 21, fill = 'white', size = 2.2,
               stroke = 0.9, show.legend = FALSE) +
    scale_colour_manual(values = pal) +
    scale_linetype_manual(values = lty) +
    scale_x_log10(breaks = c(x0, 0.03, 0.1, 1, 4), labels = c('0', '0.03', '0.1', '1', '4')) +
    scale_y_continuous(limits = c(0, 1)) +
    facet +
    labs(x = 'Carryover half-life (weeks, log scale; 0 at the left edge)',
         y = 'Power (alpha = 0.05)', title = title, subtitle = subtitle,
         caption = paste('Lines: closed form. Filled points: closed form at t1/2 = 0.',
                         sprintf('Open points: Monte Carlo, %d replicates. Dashed line: alpha.',
                                 mc_reps), sep = '\n')) +
    theme_fig() +
    guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2))
}
g <- power_plot(fd[construct == con_lab[['CS']]], pts[construct == con_lab[['CS']]],
                facet_wrap(~ variant, nrow = 1),
                'Power of the paired-difference statistic against carryover half-life',
                sprintf('Hybrid design, N = 70, c_bm = beta_bm = %.2f, compound-symmetry construct',
                        CBM))
ggsave(file.path(fig_dir, '37-fig1-power-closed-form.png'), g, width = 10, height = 5.1,
       dpi = 200, bg = surface)
g4 <- power_plot(fd, pts, facet_grid(construct ~ variant),
                 'Power against carryover half-life, by response correlation structure',
                 sprintf('Hybrid design, N = 70, c_bm = beta_bm = %.2f', CBM))
ggsave(file.path(fig_dir, '37-fig4-power-by-structure.png'), g4, width = 10, height = 9,
       dpi = 200, bg = surface)
## Figure 5: E9 power by design (columns) and response structure (rows).
fd5 <- prep(curves_all[variant == 'E9'])
fd5[, design := factor(design, levels = DESIGNS)]
pts5 <- prep(val[c.bm == CBM & variant == 'E9'])
pts5[, design := factor(design, levels = DESIGNS)]
g5 <- power_plot(fd5, pts5, facet_grid(construct ~ design),
                 'Power against carryover half-life, by design and response structure',
                 sprintf('E9, N = 70, c_bm = beta_bm = %.2f', CBM))
ggsave(file.path(fig_dir, '37-fig5-power-by-design.png'), g5, width = 11, height = 9,
       dpi = 200, bg = surface)
cat('\nWrote Figures 1, 4 and 5\n')

## Figure 2: power against the coupling gap, with the rules marked.
var_lab <- c(E9 = 'E9: post-baseline visits only',
             E9b = 'E9b: baseline counted off drug (as in the published lmer)')
var_pal <- setNames(c('#2a78d6', '#eb6834'), var_lab)
gd <- copy(gap_curve)[, variant := factor(var_lab[variant], levels = var_lab)]
## t1/2 = 0.2 sits at gap 0.991, on top of the no-carryover point.
mk <- rule_pts[!(rule == 'graded' & t_half == 0.2)][, .(rule, t_half, gap,
                   power = approx(gap_curve[variant == 'E9']$gap,
                                  gap_curve[variant == 'E9']$power, xout = gap)$y)]
mk[, label := ifelse(rule == 'step', 'step rule, any t1/2 > 0',
                     ifelse(t_half == 0, 'no carryover',
                            sprintf('graded, t1/2 = %s', format(t_half))))]
g2 <- ggplot(gd, aes(gap, power, colour = variant)) +
  geom_hline(yintercept = ALPHA, colour = ink2, linewidth = 0.4, linetype = 'dashed') +
  geom_line(linewidth = 0.9) +
  geom_point(data = mk, aes(gap, power), inherit.aes = FALSE, colour = ink, size = 2.2) +
  ## Labels below and to the right where the E9b line runs just above
  ## the point.
  geom_text(data = mk, aes(gap, power, label = label,
                           hjust = ifelse(rule == 'step' | t_half == 2, -0.08, 1.08),
                           vjust = ifelse(rule == 'step' | t_half == 2, 1.6, -0.6)),
            inherit.aes = FALSE, colour = ink2, size = 3) +
  scale_colour_manual(values = var_pal) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = 'Coupling gap: mean on-drug coupling minus mean off-drug coupling',
       y = 'Power (alpha = 0.05)',
       title = 'Power depends on carryover only through the coupling gap',
       subtitle = sprintf('Hybrid design, N = 70, c_bm = %.2f, compound-symmetry construct', CBM),
       caption = paste('Lines: closed form. Points: where the coupling rules sit (E9).',
                       'Gap on the post-baseline visits; under E9b the baseline keeps zero coupling.',
                       sep = '\n')) +
  theme_fig() +
  theme(strip.text = element_blank())
ggsave(file.path(fig_dir, '37-fig2-power-vs-gap.png'), g2, width = 8, height = 5.6,
       dpi = 200, bg = surface)
cat('Wrote', file.path(fig_dir, '37-fig2-power-vs-gap.png'), '\n')

## Figure 3: power heatmap per rule, c.bm x t1/2 (CS). Power is a
## magnitude, so one hue light to dark; infeasible cells are neutral
## gray and labeled, so they never read as low power.
hd <- copy(hm)
hd[, rule := factor(rule_lab[rule], levels = rule_lab)]
hd[, variant := factor(variant, levels = c('E9b', 'E9'),
                       labels = c('E9b (as published)', 'E9'))]
hd[, t_lab := factor(format(t_half, drop0trailing = TRUE),
                     levels = c('0', '0.1', '0.2', '0.5', '1', '2'))]
hd[, c_lab := factor(format(c.bm, nsmall = 1), levels = c('0.0', '0.1', '0.2', '0.3'))]
hd[, label := ifelse(feasible, sprintf('%.2f', power), 'not PD')]
hd[, ink_on := ifelse(!feasible | power < 0.55, ink, '#ffffff')]
g3 <- ggplot(hd, aes(t_lab, c_lab)) +
  geom_tile(data = hd[feasible == TRUE], aes(fill = power), colour = surface,
            linewidth = 1) +
  geom_tile(data = hd[feasible == FALSE], fill = '#d9d8d4', colour = surface,
            linewidth = 1) +
  geom_text(aes(label = label, colour = ink_on), size = 2.8) +
  scale_colour_identity() +
  scale_fill_gradient(low = '#eaf1fb', high = '#1a4f9c', limits = c(0, 1),
                      name = 'Power') +
  facet_grid(variant ~ rule) +
  labs(x = 'Carryover half-life (weeks)',
       y = expression(paste('Strength: ', c[bm], ' (covariance rules) or ', beta[bm],
                            ' (mean rules)')),
       title = 'Power by interaction strength and carryover half-life, per rule',
       subtitle = 'Hybrid design, N = 70, compound-symmetry construct, closed form',
       caption = paste('Gray cells: c_bm at or above the CS ceiling, so the correlation matrix',
                       'is not positive definite and no distribution exists.',
                       'Zero strength gives the test size.')) +
  theme_minimal(base_size = 11) +
  theme(plot.background = element_rect(fill = surface, colour = NA),
        panel.grid = element_blank(),
        axis.text = element_text(colour = ink2), axis.title = element_text(colour = ink2),
        strip.text = element_text(colour = ink, face = 'bold', hjust = 0),
        plot.title = element_text(colour = ink, face = 'bold'),
        plot.subtitle = element_text(colour = ink2),
        plot.caption = element_text(colour = ink2, hjust = 0),
        plot.title.position = 'plot', plot.caption.position = 'plot',
        legend.title = element_text(colour = ink2), legend.text = element_text(colour = ink2))
ggsave(file.path(fig_dir, '37-fig3-power-heatmap.png'), g3, width = 13, height = 5.6,
       dpi = 200, bg = surface)
cat('Wrote', file.path(fig_dir, '37-fig3-power-heatmap.png'), '\n')
