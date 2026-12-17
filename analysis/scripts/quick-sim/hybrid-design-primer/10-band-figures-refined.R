## 10-band-figures-refined.R
##
## The biomarker band of docs/40 Section 5 and docs/76, redrawn in gxn1
## under the refined DGP as settled on 2026-12-15: separable AR(1) with
## rho = 0.7 and c_1 = 0.2, anchored carryover, the proportional profile on
## the average-matched (design-wide) scale, c_bm = 0.25, Hybrid design.
## The decaying profile, the constant profile and the mean shift on drug
## are drawn beside it at the same c_bm. Everything is exact (closed form);
## there is no simulation.
##
## The band at visit t is the expected total improvement S_t at one
## biomarker SD above the mean minus that at one SD below. Its width is
## W_t = 2 Cov(z, S_t), from gxn1::observed_correlation(). The E9 slope
## of a path is -(mean W on drug - mean W off drug) / (2 sigma_bm); the
## script checks this against gxn1::path_moments().
##
## Outputs:
##   docs/figures/d11-fig*.png                  figures of D11
##   analysis/figures/paper01/fig-band-*.png/pdf figures for paper 01
##   analysis/data/quick-sim/hybrid-design-primer/refined/*.csv
## Run from the repository root with gxn1 loaded:
##   Rscript -e 'pkgload::load_all("<gxn1>"); source("<this file>")'
suppressMessages({library(gxn1); library(data.table); library(ggplot2)})
out_dir <- 'analysis/data/quick-sim/hybrid-design-primer/refined'
fig_doc <- 'docs/figures'
fig_paper <- 'analysis/figures/paper01'
for (d in c(out_dir, fig_doc, fig_paper)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

CBM <- 0.25
RHO <- 0.7
N <- 70L
HALF <- c(0, 0.2, 0.5, 1, 2)
HALF_FINE <- seq(0, 3, by = 0.05)
hyb <- design_example('Hybrid')
cks <- design_clocks(hyb)
NP <- length(cks)
PROFILES <- list(
  proportional = list(rule = 'proportional', am = TRUE, lab = 'Proportional (refined)'),
  decaying = list(rule = 'graded', am = FALSE, lab = 'Decaying'),
  constant = list(rule = 'step', am = FALSE, lab = 'Constant'),
  mean_shift = list(rule = 'mean', am = FALSE, lab = 'Mean shift on drug'),
  proportional_peak = list(rule = 'proportional', am = FALSE, lab = 'Proportional, peak scale'))
DRAWN <- c('proportional', 'decaying', 'constant', 'mean_shift')
LABS <- vapply(PROFILES, `[[`, '', 'lab')
spec_of <- function(pr, cbm = CBM) {
  p <- PROFILES[[pr]]
  spec_construct('sep', p$rule, cbm, average_matched = p$am, rho = RHO)
}
SD_BM <- spec_of('proportional')$bm$sd
SD_BR <- 8

## ---------------- component means ----------------
comp <- rbindlist(lapply(HALF, function(th) {
  b <- build(spec_of('proportional'), hyb, th)
  rbindlist(lapply(seq_len(NP), function(k) {
    bp <- b$paths[[k]]
    ck <- cks[[k]]
    data.table(t_half = th, path = k, visit = seq_along(ck$w), week = ck$w, on = ck$on,
               e = ck$e, TV = bp$mu[bp$index$tv], PB = bp$mu[bp$index$pb],
               BR = bp$mu[bp$index$br])
  }))
}))
comp[, total := TV + PB + BR]
fwrite(comp, file.path(out_dir, 'component-means.csv'))

## ---------------- band width by visit ----------------
band_cell <- function(pr, th) {
  sp <- spec_of(pr)
  oc <- as.data.table(observed_correlation(sp, hyb, th))
  oc[, path := as.integer(factor(path, levels = unique(path)))]
  oc[, .(profile = pr, t_half = th, path, visit, week, on = on_drug,
         shift = cov, W = 2 * cov)]
}
band <- rbindlist(lapply(names(PROFILES), function(pr) {
  rbindlist(lapply(sort(unique(c(HALF, HALF_FINE))), function(th) band_cell(pr, th)))
}))
band <- merge(band, comp[t_half == 0, .(path, visit)], by = c('path', 'visit'))
fwrite(band[t_half %in% HALF], file.path(out_dir, 'band-width.csv'))

## ---------------- per-path and pooled slopes ----------------
est <- estimand('interaction', variant = 'E9')
slopes <- rbindlist(lapply(names(PROFILES), function(pr) {
  rbindlist(lapply(HALF, function(th) {
    sp <- spec_of(pr)
    b <- build(sp, hyb, th)
    pp <- rbindlist(lapply(seq_len(NP), function(k) {
      m <- path_moments(b$paths[[k]], cks[[k]], sp)
      bw <- band[profile == pr & abs(t_half - th) < 1e-9 & path == k]
      Won <- mean(bw[on == TRUE, W])
      Woff <- mean(bw[on == FALSE, W])
      data.table(path = k, W_on = Won, W_off = Woff,
                 beta_band = -(Won - Woff) / (2 * SD_BM), beta = m$gamma)
    }))
    stopifnot(isTRUE(all.equal(pp$beta, pp$beta_band, tolerance = 1e-8)))
    cf <- closed_form(sp, hyb, est, N, th)
    cbind(profile = pr, t_half = th, pp[, .(path, W_on, W_off, beta)],
          pooled_mean = cf$mean, target_on = cf$target_on_drug, power = cf$power,
          bound = feasibility_bound(sp, hyb, th))
  }))
}))
fwrite(slopes, file.path(out_dir, 'slopes-by-path.csv'))

## Design-wide on-minus-off difference of the band, in units of the
## constant-profile on-drug band 2 c sigma_BR, by half-life.
wn <- hyb$weights
G <- band[, .(W_on = mean(W[on]), W_off = mean(W[!on])), by = .(profile, t_half, path)]
G <- G[, .(G = sum(wn[path] * (W_on - W_off)) / (2 * CBM * SD_BR)), by = .(profile, t_half)]
fwrite(G, file.path(out_dir, 'band-difference-by-half-life.csv'))

## ---------------- outcome covariance under the refined DGP, path 1 ----
b0 <- build(spec_of('proportional', cbm = 0), hyb, 0)$paths[[1]]
nv <- b0$n
L <- matrix(0, nv + 1, nrow(b0$Sigma))
L[1, 2] <- 1
for (t in seq_len(nv)) {
  L[t + 1, 2] <- 1
  L[t + 1, vapply(b0$index, function(i) i[t], 0)] <- -1
}
VY <- L %*% b0$Sigma %*% t(L)
ycov <- data.table(week = c(0, cks[[1]]$w), var = diag(VY),
                   cor_next = c(diag(cov2cor(VY)[-1, -(nv + 1)]), NA),
                   cor_base = cov2cor(VY)[1, ])
fwrite(ycov, file.path(out_dir, 'outcome-covariance-path1.csv'))
fwrite(as.data.table(VY), file.path(out_dir, 'outcome-covariance-matrix-path1.csv'))

## ---------------- figure helpers ----------------
ink <- '#0b0b0b'; ink2 <- '#52514e'; surface <- '#fcfcfb'; grid_col <- '#e6e5e1'
on_fill <- '#dbe8f8'
prof_pal <- setNames(c('#2a78d6', '#1baf7a', '#e0533d', '#eda100'), LABS[DRAWN])
prof_lty <- setNames(c('solid', 'longdash', 'dotted', 'dotdash'), LABS[DRAWN])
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
save_doc <- function(g, name, w, h) {
  ggsave(file.path(fig_doc, paste0(name, '.png')), g, width = w, height = h, dpi = 200,
         bg = surface)
}
save_paper <- function(g, name, w, h) {
  ggsave(file.path(fig_paper, paste0(name, '.png')), g, width = w, height = h, dpi = 300,
         bg = surface)
  ggsave(file.path(fig_paper, paste0(name, '.pdf')), g, width = w, height = h)
}
## On-drug intervals: the interval that ends at an on-drug visit.
on_rects <- function(paths = seq_len(NP)) {
  rbindlist(lapply(paths, function(k) {
    ck <- cks[[k]]
    w0 <- c(0, ck$w[-length(ck$w)])
    data.table(path = k, xmin = w0[ck$on], xmax = ck$w[ck$on])
  }))
}
path_lab <- function(k) paste('Path', k)
th_lab <- function(th) sprintf('Half-life %s week%s', th, ifelse(th == 1, '', 's'))

## Figure 3: component means, half-life 0 and 1 week.
cm <- melt(comp[t_half %in% c(0, 1)], id.vars = c('t_half', 'path', 'visit', 'week', 'on', 'e'),
           measure.vars = c('TV', 'PB', 'BR', 'total'), variable.name = 'component')
cm[, component := factor(component, c('total', 'BR', 'PB', 'TV'),
                         c('Total', 'Drug response BR', 'Expectancy PB', 'Natural course TV'))]
cm[, `:=`(pl = path_lab(path), hl = th_lab(t_half))]
rc <- on_rects()[, pl := path_lab(path)]
g3 <- ggplot(cm, aes(week, value, colour = component, linetype = component)) +
  geom_rect(data = rc, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
            inherit.aes = FALSE, fill = on_fill, alpha = 0.6) +
  geom_line(linewidth = 0.6) + geom_point(size = 1.4) +
  facet_grid(hl ~ pl) +
  scale_colour_manual(values = c('#0b0b0b', '#2a78d6', '#eda100', '#1baf7a')) +
  scale_linetype_manual(values = c('solid', 'solid', 'longdash', 'dotted')) +
  labs(x = 'Week', y = 'Expected improvement (CAPS points)') + theme_fig()
save_doc(g3, 'd11-fig3-component-means', 9, 5)

## Figure 4: the band on the trajectory, refined, half-life 0.5 week.
TH_SHOW <- 0.5
bt <- merge(comp[t_half == 0.5, .(path, visit, week, on, total)],
            band[profile == 'proportional' & abs(t_half - TH_SHOW) < 1e-9, .(path, visit, shift)],
            by = c('path', 'visit'))
bt[, `:=`(hi = total + shift, lo = total - shift, pl = path_lab(path))]
btl <- melt(bt, id.vars = c('pl', 'week', 'on'), measure.vars = c('hi', 'total', 'lo'),
            variable.name = 'who')
btl[, who := factor(who, c('hi', 'total', 'lo'),
                    c('Biomarker 1 SD above mean', 'Biomarker at mean',
                      'Biomarker 1 SD below mean'))]
g4 <- ggplot(bt, aes(week)) +
  geom_rect(data = rc, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
            inherit.aes = FALSE, fill = on_fill, alpha = 0.6) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = '#2a78d6', alpha = 0.25) +
  geom_line(data = btl, aes(y = value, linetype = who), colour = ink, linewidth = 0.5) +
  geom_point(data = btl[who != 'Biomarker at mean'], aes(y = value, shape = on), size = 1.6,
             colour = ink) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), guide = 'none') +
  scale_linetype_manual(values = c('solid', 'dotted', 'longdash')) +
  facet_wrap(~ pl, nrow = 1) +
  labs(x = 'Week', y = 'Expected total improvement (CAPS points)') + theme_fig()
save_doc(g4, 'd11-fig4-band-on-trajectory', 9, 3.4)
## The paper's parameters are not calibrated to a trial: generic units.
## Paper 01 figures now come from 97-paper01-band-figures-peak.R (peak scale).
if (FALSE) save_paper(g4 + labs(y = 'Expected total improvement (outcome units)'),
           'fig-band-trajectory', 7.5, 3.2)

## Figure 5: band width by visit on path 1, four profiles, three half-lives.
bw1 <- band[path == 1 & profile %in% DRAWN & t_half %in% c(0, 0.5, 1)]
bw1[, `:=`(prof = factor(LABS[profile], LABS[DRAWN]), hl = factor(th_lab(t_half),
                                                                  th_lab(c(0, 0.5, 1))))]
mbw <- bw1[, .(W_on = mean(W[on]), W_off = mean(W[!on])), by = .(prof, hl)]
g5 <- ggplot(bw1, aes(week, W, colour = prof, linetype = prof)) +
  geom_rect(data = on_rects(1), aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
            inherit.aes = FALSE, fill = on_fill, alpha = 0.6) +
  geom_hline(yintercept = 2 * CBM * SD_BR, colour = ink2, linewidth = 0.3) +
  geom_line(linewidth = 0.6) + geom_point(aes(shape = on), size = 1.7) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), guide = 'none') +
  scale_colour_manual(values = prof_pal) + scale_linetype_manual(values = prof_lty) +
  facet_wrap(~ hl, nrow = 1) +
  labs(x = 'Week', y = 'Band width W (CAPS points)') + theme_fig() +
  guides(colour = guide_legend(nrow = 1), linetype = guide_legend(nrow = 1))
save_doc(g5, 'd11-fig5-band-width-path1', 9, 3.6)
## Paper 01 figures now come from 97-paper01-band-figures-peak.R (peak scale).
if (FALSE) save_paper(g5 + labs(y = 'Spread at 1 SD of the biomarker\n(outcome units)'),
           'fig-band-width', 7.5, 3.3)

## Figure 6: band width by visit, refined profile, all paths and half-lives.
bwa <- band[profile == 'proportional' & t_half %in% HALF]
bwa[, `:=`(pl = path_lab(path), hl = factor(sprintf('%s', t_half), as.character(HALF)))]
g6 <- ggplot(bwa, aes(week, W, colour = hl)) +
  geom_rect(data = rc, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
            inherit.aes = FALSE, fill = on_fill, alpha = 0.6) +
  geom_line(linewidth = 0.6) + geom_point(aes(shape = on), size = 1.5) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), guide = 'none') +
  scale_colour_manual(values = c('#0d2f63', '#1a4f9c', '#2a78d6', '#6ea4e6', '#a9c8ef'),
                      labels = function(x) paste(x, 'wk')) +
  facet_wrap(~ pl, nrow = 1) +
  labs(x = 'Week', y = 'Band width W (CAPS points)') + theme_fig() +
  guides(colour = guide_legend(nrow = 1, title = 'Half-life'))
save_doc(g6, 'd11-fig6-band-width-all-paths', 9, 3.4)

## Figure 7: on-minus-off band difference against half-life, by profile.
Gd <- G[profile %in% DRAWN][, prof := factor(LABS[profile], LABS[DRAWN])]
g7 <- ggplot(Gd, aes(t_half, G, colour = prof, linetype = prof)) +
  geom_line(linewidth = 0.7) +
  scale_colour_manual(values = prof_pal) + scale_linetype_manual(values = prof_lty) +
  coord_cartesian(ylim = c(0, NA)) +
  labs(x = 'Carryover half-life (weeks)',
       y = 'On-minus-off band difference\n(share of 2 c sigma_BR)') + theme_fig() +
  guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2))
save_doc(g7, 'd11-fig7-band-difference-by-half-life', 6.5, 4)

## Figure 8: correlation matrix of path 1, refined, half-life 0.5 week.
bR <- build(spec_of('proportional'), hyb, TH_SHOW)$paths[[1]]
labs_R <- sub('\\.', ' ', bR$labels)
Rm <-data.table(i = rep(seq_along(labs_R), length(labs_R)),
                 j = rep(seq_along(labs_R), each = length(labs_R)), r = as.vector(bR$R))
Rm[, `:=`(x = factor(labs_R[j], labs_R), y = factor(labs_R[i], rev(labs_R)))]
g8 <- ggplot(Rm, aes(x, y, fill = r)) + geom_tile(colour = surface, linewidth = 0.2) +
  scale_fill_gradient2(low = '#e0533d', mid = '#f2f1ee', high = '#1a4f9c', midpoint = 0,
                       limits = c(-1, 1)) +
  labs(x = NULL, y = NULL, fill = 'Correlation') + theme_fig() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 6),
        axis.text.y = element_text(size = 6), panel.grid = element_blank(),
        legend.position = 'right')
save_doc(g8, 'd11-fig8-correlation-matrix', 6.5, 5.6)

## ---------------- console summary ----------------
cat('\nComponent means, half-life 0, path 1:\n')
print(comp[t_half == 0 & path == 1, .(week, TV = round(TV, 2), PB = round(PB, 2),
                                       BR = round(BR, 2), total = round(total, 2))])
cat('\nBand width W on path 1, half-life 0.5:\n')
print(dcast(band[path == 1 & abs(t_half - 0.5) < 1e-9], week ~ profile, value.var = 'W'),
      digits = 3)
cat('\nPer-path slopes:\n')
print(dcast(slopes, profile + t_half ~ path, value.var = 'beta'), digits = 3)
cat('\nPooled:\n')
print(unique(slopes[, .(profile, t_half, pooled_mean, target_on, power, bound)]), digits = 3)
cat('\nOn-minus-off difference G at the grid half-lives:\n')
print(dcast(G[t_half %in% HALF], t_half ~ profile, value.var = 'G'), digits = 3)
cat('\nOutcome covariance, path 1, refined, no interaction:\n')
print(ycov, digits = 3)
