## analysis/scripts/carryover-sensitivity/57-response-components-schematic.R
##
## Conceptual figure for the Simulation design section of paper 02: the
## mean trajectories of the three latent response components over the
## eight Hybrid occasions on one path, with and without carryover. The
## means come from compute_means() of implementations/tidyverse, the code
## the paper's simulations use, at the published parameter set. The figure
## shows means only. The biomarker-response correlation that carries the
## interaction is not a mean and is not drawn.
##
## Usage (from the repository root):
##   Rscript analysis/scripts/carryover-sensitivity/57-response-components-schematic.R

suppressMessages({library(dplyr); library(tidyr); library(ggplot2)})
Sys.setenv(PMSIM_PARAMS = 'published')
source('implementations/tidyverse/R/functions.R')
source('analysis/scripts/carryover-sensitivity/simulation-core.R')
stopifnot(param_set() == 'published')

PATH <- 1L
HALF_LIFE <- 1

td <- build_design_set('Hybrid')[[PATH]]
rp <- default_resp_param()
bp <- default_baseline_param()
trial_data <- prepare_trial_data(td)
n_occ <- nrow(trial_data)

component_means <- function(halflife) {
  m <- compute_means(bp, rp, trial_data, td, c('tv', 'pb', 'br'),
                     halflife, 'exponential', 1)
  idx <- 2 + seq_len(n_occ)
  stopifnot(length(m) == 2 + 3 * n_occ)
  tibble(
    week = trial_data$t_wk_cumulative,
    on_drug = trial_data$on_drug,
    `Natural history` = m[idx],
    `Placebo response` = m[idx + n_occ],
    `Drug response` = m[idx + 2 * n_occ])
}

with_carry <- component_means(HALF_LIFE) |>
  mutate(carryover = 'With carryover')
no_carry <- component_means(0) |>
  mutate(carryover = 'No carryover')

stopifnot(isTRUE(all.equal(with_carry$`Drug response`[with_carry$on_drug],
                           no_carry$`Drug response`[no_carry$on_drug])))
stopifnot(all(with_carry$`Natural history` == no_carry$`Natural history`))

long <- bind_rows(with_carry, no_carry) |>
  pivot_longer(c(`Natural history`, `Placebo response`, `Drug response`),
               names_to = 'component', values_to = 'mean') |>
  filter(!(carryover == 'No carryover' & component != 'Drug response')) |>
  mutate(component = factor(component,
    levels = c('Drug response', 'Natural history', 'Placebo response')))

weeks <- with_carry$week
shade <- tibble(week = weeks, on_drug = with_carry$on_drug) |>
  filter(!on_drug) |>
  mutate(xmin = week - 0.5, xmax = week + 0.5)

cols <- c('Drug response' = '#D55E00', 'Natural history' = '#0072B2',
          'Placebo response' = '#009E73')

p <- ggplot() +
  geom_rect(data = shade,
            aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
            fill = 'grey85', alpha = 0.7) +
  geom_line(data = filter(long, carryover == 'With carryover'),
            aes(week, mean, colour = component), linewidth = 0.8) +
  geom_point(data = filter(long, carryover == 'With carryover'),
             aes(week, mean, colour = component,
                 shape = ifelse(on_drug, 'On drug', 'Off drug')),
             size = 2.4) +
  geom_line(data = filter(long, carryover == 'No carryover'),
            aes(week, mean), colour = '#D55E00', linetype = 'dashed',
            linewidth = 0.6) +
  scale_colour_manual(values = cols, name = NULL) +
  scale_shape_manual(values = c('On drug' = 16, 'Off drug' = 1),
                     name = NULL) +
  labs(x = 'Week', y = 'Component mean') +
  theme_classic(base_size = 11) +
  theme(legend.position = 'bottom')

out_fig <- 'analysis/figures'
for (ext in c('pdf', 'png')) {
  ggsave(file.path(out_fig, paste0('02-response-components.', ext)), p,
         width = 6.5, height = 3.6, dpi = 300)
}
write.csv(long, 'analysis/data/carryover-sensitivity/response-components-means.csv',
          row.names = FALSE)
cat(sprintf('Path %d, half-life %g week; occasions at weeks %s\n',
            PATH, HALF_LIFE, paste(weeks, collapse = ', ')))
print(filter(long, component == 'Drug response'), n = 20)
