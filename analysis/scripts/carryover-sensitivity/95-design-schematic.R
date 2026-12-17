## analysis/scripts/carryover-sensitivity/95-design-schematic.R
##
## Figure 1 of paper 02 (2026-12-16): the on-drug and off-drug schedule
## of every randomization path of the three designs of the base grid
## (crossover, open-label followed by blinded discontinuation, Hybrid).
## The schedules are read from design_preset() of simulation-core.R, the
## definitions every run of the paper uses. Only that function is
## evaluated, so the script loads no simulation code.
##
## Usage (from the repository root):
##   Rscript analysis/scripts/carryover-sensitivity/95-design-schematic.R
## Writes analysis/figures/02-design-schedules.{pdf,png}.

suppressMessages({library(dplyr); library(purrr); library(ggplot2)})

core <- parse('analysis/scripts/carryover-sensitivity/simulation-core.R')
is_preset <- map_lgl(as.list(core), function(e) {
  is.call(e) && identical(e[[1]], as.name('<-')) &&
    identical(e[[2]], as.name('design_preset'))
})
stopifnot(sum(is_preset) == 1)
eval(core[[which(is_preset)]])

designs <- c(CO = 'Crossover (CO)',
             OLBDC = 'Open-label then blinded discontinuation (OL+BDC)',
             Hybrid = 'Hybrid')

sched <- imap_dfr(designs, function(lab, d) {
  p <- design_preset(d)
  imap_dfr(p$ondrug, function(od, path) {
    tibble(design = lab, path = sub('path', 'Path ', path),
           week = p$timepoints, on = od == 1,
           blinded = p$expectancies < 1)
  })
}) |>
  mutate(design = factor(design, levels = designs),
         path = factor(path, levels = rev(sort(unique(path)))),
         state = factor(ifelse(on, 'On drug', 'Off drug'),
                        levels = c('On drug', 'Off drug')),
         phase = factor(ifelse(blinded, 'Blinded', 'Open label'),
                        levels = c('Open label', 'Blinded')))
stopifnot(nrow(sched) == 8 * (2 + 2 + 4))

g <- ggplot(sched, aes(week, path)) +
  geom_line(aes(group = path), colour = 'grey75', linewidth = 0.4) +
  geom_point(aes(fill = state, shape = phase), size = 2.6, stroke = 0.5) +
  facet_wrap(~ design, ncol = 1, scales = 'free_y') +
  scale_fill_manual(values = c('On drug' = 'grey15', 'Off drug' = 'white'),
                    name = NULL) +
  scale_shape_manual(values = c('Open label' = 22, 'Blinded' = 21),
                     name = NULL) +
  scale_x_continuous(breaks = seq(0, 20, 2), limits = c(0, 20.5)) +
  guides(fill = guide_legend(override.aes = list(shape = 21))) +
  labs(x = 'Week of the trial', y = NULL) +
  theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank(),
        strip.background = element_rect(fill = 'grey92', colour = NA),
        strip.text = element_text(hjust = 0),
        legend.position = 'bottom')

for (ext in c('pdf', 'png')) {
  ggsave(sprintf('analysis/figures/02-design-schedules.%s', ext), g,
         width = 6.0, height = 4.2, dpi = 300)
}
