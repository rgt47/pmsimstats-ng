## Figures of the refactored paper 01 (sections 4.2, 4.3, 5 and the
## contrast with Hendrickson et al.), drawn from stored outputs, plus the
## closed-form power grid by sample size, half-life and interaction
## strength computed here.
##
##   fig-int-power-bias.png    interaction power and bias against half-life
##   fig-te-bias-parts.png     treatment-effect bias split into its parts
##   fig-n80-halflife.png      total N for 80 percent power against half-life
##   fig-int-heatmap.png       interaction power by N, half-life, c_bm, rule
##   fig-hendrickson-contrast.png  Figure 4B layout: published code, published
##                             code with decaying correlation, extended DGP
##
## Run from the repository root:
##   Rscript analysis/scripts/quick-sim/carryover-closed-form/43-paper01-figures.R
suppressMessages({library(data.table); library(ggplot2)})
dd <- 'analysis/data/quick-sim/carryover-closed-form/'
fd <- 'analysis/figures/paper01/'
dir.create(fd, recursive = TRUE, showWarnings = FALSE)
des_lab <- c(CO = 'Single cycle', `2-cycle` = 'Two cycle', Hybrid = 'Hybrid')
rule_lab <- c(step = 'Constant after first exposure', graded = 'Decaying',
              mean = 'Mean shift')
rule_col <- c(`Constant after first exposure` = '#B2182B', Decaying = '#2166AC',
              `Mean shift` = '#4D9221')
th_x <- scale_x_continuous(breaks = c(0, 0.5, 1, 1.5, 2))
th <- theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank(),
                                       legend.position = 'bottom')
save_fig <- function(p, name, w, h) {
  ggsave(paste0(fd, name, '.png'), p, width = w, height = h, dpi = 300)
  ggsave(paste0(fd, name, '.pdf'), p, width = w, height = h)
}

## ---- Figure 1: interaction power and bias against half-life ----------
ic <- fread(paste0(dd, 'matrix-cells/int-closed-form.csv'))[variant == 'E9' & construct == 'CS']
tg <- fread(paste0(dd, 'matrix-cells/int-targets.csv'))[variant == 'E9' & construct == 'CS']
mc <- fread(paste0(dd, 'matrix-cells/int-monte-carlo.csv'))[variant == 'E9' & construct == 'CS']
tag <- function(x) x[, `:=`(Design = factor(des_lab[design], des_lab),
                            Rule = factor(rule_lab[rule], rule_lab))]
ic <- tag(ic); tg <- tag(tg); mc <- tag(mc)
pw <- ggplot(ic, aes(t_half, power, colour = Rule)) +
  geom_line() + geom_point(size = 1.2) +
  geom_point(data = mc, aes(y = mc_power), shape = 1, size = 2.4) +
  facet_wrap(~Design) + th_x + scale_colour_manual(values = rule_col) +
  scale_y_continuous(limits = c(0, 0.85)) +
  labs(x = NULL, y = 'Power', colour = NULL) + th + theme(legend.position = 'none')
bs <- ggplot(tg, aes(t_half, 100 * rel_bias_on, colour = Rule)) +
  geom_line() + geom_point(size = 1.2) +
  facet_wrap(~Design) + th_x + scale_colour_manual(values = rule_col) +
  labs(x = 'Carryover half-life (weeks)', y = 'Bias of expected value (%)', colour = NULL) +
  th + theme(strip.text = element_blank())
if (requireNamespace('patchwork', quietly = TRUE)) {
  library(patchwork)
  f1 <- pw / bs
  save_fig(f1, 'fig-int-power-bias', 7.2, 5.4)
}

## ---- Figure 2: treatment-effect bias, split into parts ---------------
te <- fread(paste0(dd, 'matrix-cells/te-closed-form.csv'))[
  construct == 'CS' & carryover == 'anchored' & scenario == 'drug' & t_half %in% c(0.5, 1, 2)]
te[, `:=`(Design = factor(des_lab[design], des_lab),
          Carryover = 100 * carry_part / theta, Placebo = 100 * pb_part / theta,
          `Natural history` = 100 * tv_part / theta, Total = 100 * bias / theta)]
stopifnot(max(abs(te$Carryover + te$Placebo + te$`Natural history` - te$Total)) < 1e-6)
tl <- melt(te, id.vars = c('Design', 't_half'), measure.vars = c('Carryover', 'Placebo', 'Natural history'),
           variable.name = 'Part', value.name = 'pct')
tl[, Part := factor(Part, c('Carryover', 'Natural history', 'Placebo'))]
f2 <- ggplot(tl, aes(Design, pct, fill = Part)) +
  geom_col(width = 0.65) +
  geom_point(data = te, aes(y = Total, fill = NULL), shape = 18, size = 3, show.legend = FALSE) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  facet_wrap(~t_half, labeller = labeller(t_half = function(x) paste0('Half-life ', x, ' week'))) +
  scale_fill_manual(values = c(Carryover = '#2166AC', `Natural history` = '#B2182B', Placebo = '#E6AB02')) +
  labs(x = NULL, y = 'Bias against the treatment effect (% of effect)', fill = NULL) + th
save_fig(f2, 'fig-te-bias-parts', 7.2, 3.8)

## ---- Figure 3: total N for 80 percent power against half-life --------
pn <- fread(paste0(dd, 'matrix-cells/planning-n80-illustration.csv'))[design == 'Hybrid']
pn[, `:=`(Rule = factor(rule_lab[rule], rule_lab),
          Structure = factor(c(CS = 'Compound symmetry', sep = 'Separable')[construct],
                             c('Compound symmetry', 'Separable')))]
none <- pn[is.na(N80) & t_half > 0]
none[, N80 := 1500]
f3 <- ggplot(pn[!is.na(N80)], aes(t_half, N80, colour = Rule)) +
  geom_line() + geom_point(size = 1.4) +
  geom_point(data = none, shape = 17, size = 2.2) +
  facet_wrap(~Structure) + th_x +
  scale_y_log10(breaks = c(100, 200, 400, 800, 1500), labels = c('100', '200', '400', '800', 'none')) +
  scale_colour_manual(values = rule_col) +
  labs(x = 'Carryover half-life (weeks)', y = 'Total N for 80% power', colour = NULL) + th
save_fig(f3, 'fig-n80-halflife', 7.2, 3.6)

## ---- Figure 4: interaction power by N, half-life, c_bm and rule ------
src01 <- 'analysis/scripts/quick-sim/carryover-closed-form/01-e9-closed-form.R'
want <- c('here04', 'keep', 'dgp', 'CBM', 'ALPHA', 'N', 'n', 'i_tv', 'i_pb', 'i_br', 'sd_B',
          'sd_BR', 'ARM', 'RULES', 'is_cov', 'decay_profile', 'coupling', 'mod_profile',
          'weights', 'path_moments', 'chi_q', 'pooled', 'closed', 'ceiling_of', 'use_design')
for (ex in parse(src01)) {
  is_assign <- is.call(ex) && identical(ex[[1]], as.name('<-')) && is.name(ex[[2]])
  if (is_assign && as.character(ex[[2]]) %in% want) {
    eval(ex, globalenv())
  } else if (is.call(ex) && identical(ex[[1]], as.name('for')) &&
             grepl('parse(here04)', paste(deparse(ex), collapse = ' '), fixed = TRUE)) {
    eval(ex, globalenv())
  }
}
source('analysis/scripts/quick-sim/carryover-closed-form/31-general-sigma-builder.R')
use_general_builder(dgp)
use_design('Hybrid')
w_path <- Ns / N
power_n <- function(m, Nn) {
  gbar <- sum(w_path * m$gamma); mubar <- sum(w_path * m$mu)
  resid <- sum(w_path * (m$tau2 + (m$mu - mubar)^2 + sd_B^2 * (m$gamma - gbar)^2))
  chi <- qchisq((seq_len(400) - 0.5) / 400, Nn - 1)
  tc <- qt(1 - ALPHA / 2, Nn - 2)
  ncp <- gbar * sd_B * sqrt(chi) / sqrt(resid)
  mean(pt(-tc, Nn - 2, ncp) + pt(tc, Nn - 2, ncp, lower.tail = FALSE))
}
grid <- CJ(rule = c('step', 'graded', 'mean'), t_half = c(0, 0.1, 0.2, 0.5, 1, 2),
           cbm = c(0.10, 0.15, 0.20, 0.25), N_tot = c(30, 50, 70, 100, 150, 200, 300, 400))
mom <- unique(grid[, .(rule, t_half, cbm)])
mom[, m := lapply(seq_len(.N), function(k)
  rbindlist(lapply(paths, path_moments, rule = rule[k], th = t_half[k], variant = 'E9',
                   cbm = cbm[k], construct = 'CS')))]
chk <- mom[cbm == 0.25, .(rule, t_half, own = mapply(function(m) power_n(m, 70L), m))]
ref <- ic[design == 'Hybrid' & c.bm == 0.25, .(rule, t_half, stored = power)]
chk <- merge(chk, ref, by = c('rule', 't_half'))
cat('Heatmap check: largest difference from the stored N = 70 power',
    signif(max(abs(chk$own - chk$stored)), 3), '\n')
stopifnot(max(abs(chk$own - chk$stored)) < 1e-6)
grid <- merge(grid, mom, by = c('rule', 't_half', 'cbm'))
grid[, power := mapply(function(m, Nn) power_n(m, as.integer(Nn)), m, N_tot)]
grid[, ceil := mapply(function(r, t, c) ceiling_of(r, t, 'CS', 'Hybrid'), rule, t_half, cbm)]
stopifnot(all(is.na(grid$ceil) | grid$cbm < grid$ceil | grid$rule == 'mean'))
grid[, m := NULL]
fwrite(grid, paste0(dd, 'matrix-cells/int-power-grid-n-halflife.csv'))
grid[, `:=`(Rule = factor(rule_lab[rule], rule_lab),
            cbm_lab = factor(sprintf('c_bm = %.2f (slope %.3f)', cbm, -cbm * sd_BR / sd_B),
                             sprintf('c_bm = %.2f (slope %.3f)', sort(unique(cbm)), -sort(unique(cbm)) * sd_BR / sd_B)),
            lab = sub('^0', '', sprintf('%.2f', power)))]
f4 <- ggplot(grid, aes(factor(t_half), factor(N_tot), fill = power)) +
  geom_tile(colour = 'white') +
  geom_text(aes(label = lab), size = 1.9) +
  facet_grid(cbm_lab ~ Rule) +
  scale_fill_distiller(palette = 'RdYlBu', limits = c(0, 1), direction = 1, name = 'Power') +
  labs(x = 'Carryover half-life (weeks)', y = 'Total sample size') +
  theme_grey(base_size = 9) + theme(legend.position = 'bottom')
save_fig(f4, 'fig-int-heatmap', 7.2, 8.2)

## ---- Figure 5: the layout of Figure 4B of Hendrickson et al. ---------
hp <- fread('analysis/data/quick-sim/hendrickson-problems/fig4b-graded/fig4b-graded-cbm0.25-reps250.csv')
g10 <- fread(paste0(dd, 'g10-planning/fig4b-g10-cbm0.25.csv'))
pub <- hp[version == 'published', .(design, N, t_half, censoring, power, panel = 'A. Published code, constant correlation (analysis A0)')]
gra <- hp[version == 'graded', .(design, N, t_half, censoring, power, panel = 'B. Published code, decaying correlation (analysis A0)')]
ext <- g10[, .(design, N, t_half, censoring, power, panel = 'C. Extended process, decaying correlation (analysis A4)')]
hh <- rbind(pub, gra, ext)
hh[, `:=`(design = factor(ifelse(design == 'N-of-1', 'Hybrid', design), c('OL', 'OL+BDC', 'CO', 'Hybrid')),
          censoring = factor(censoring, c('high dropout', 'more of biased', 'more of flat', 'balanced', 'No censoring')),
          label = ifelse(is.na(power), 'n/e', sprintf('%.2f', power)))]
hh[, panel := factor(panel, unique(panel))]
for (nn in c(70, 35)) {
  f5 <- ggplot(hh[N == nn], aes(factor(t_half), censoring, fill = power)) +
    geom_tile(colour = 'white') + geom_text(aes(label = label), size = 2.2) +
    facet_grid(panel ~ design, labeller = labeller(panel = label_wrap_gen(28))) +
    scale_fill_distiller(palette = 'RdYlBu', limits = c(0, 1), direction = 1, name = 'Power', na.value = 'grey85') +
    labs(x = 'Carryover half-life (weeks)', y = 'Censoring pattern') +
    theme_grey(base_size = 9) + theme(legend.position = 'bottom')
  save_fig(f5, sprintf('fig-hendrickson-contrast-N%d', nn), 7.2, 8)
}
cat('Figures written to', fd, '\n')
