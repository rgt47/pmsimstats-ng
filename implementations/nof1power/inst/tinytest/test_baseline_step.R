library(tinytest)

resp <- data.frame(
  cat = c('tv', 'pb', 'br'), max = c(0.5, 1, 2), disp = 1,
  rate = 0.3, sd = c(0.5, 0.5, 1), stringsAsFactors = FALSE
)
bl <- data.frame(cat = c('bm', 'BL'), m = c(120, 8), sd = c(15, 1.5),
                 stringsAsFactors = FALSE)
mp <- data.frame(
  N = 20, c.bm = 0, carryover_t1half = 0, c.tv = 0.3, c.pb = 0.3,
  c.br = 0.3, c.cf1t = 0.1, c.cfct = 0.05, stringsAsFactors = FALSE
)
simp <- list(Nreps = 5, progressiveSave = FALSE, basesavename = 't',
             nRep2save = .Machine$integer.max, saveunit2start = 1,
             savedir = tempdir())
ap <- function(step) {
  data.frame(
    useDE = TRUE, t_random_slope = FALSE, full_model_out = FALSE,
    carryover_t1half = 0.2, simplecarryover = FALSE,
    carryover_scalefactor = 1, target_coef = 'main',
    baseline_step = step, stringsAsFactors = FALSE
  )
}
run <- function(td, step) {
  set.seed(3)
  nof1power::generate_simulated_results(
    list(td), list(list(name = 'null', param = resp, target_delta = 0)),
    list(list(name = 'bl', param = bl)), NA, mp, simp, ap(step),
    n_cores = 1
  )$results
}

td_co <- nof1power::build_trial_design(
  name_longform = 'CO', name_shortform = 'CO',
  timepoints = c(2, 4, 6, 8), expectancies = rep(0.5, 4),
  ondrug = list(c(1, 1, 0, 0), c(0, 0, 1, 1))
)
r_off <- run(td_co, FALSE)
r_on <- run(td_co, TRUE)
expect_false(any(grepl('\\bfu\\b', r_off$fit_formula)),
             info = 'default analysis has no follow-up term')
expect_true(all(grepl('\\bfu\\b', r_on$fit_formula)),
            info = 'baseline_step adds the follow-up term')
expect_false(isTRUE(all.equal(r_off$beta, r_on$beta)),
             info = 'the term changes the estimate')

td_ol <- nof1power::build_trial_design(
  name_longform = 'OLx', name_shortform = 'OLx',
  timepoints = c(2, 4, 6, 8), expectancies = rep(1, 4),
  ondrug = list(rep(1, 4))
)
r_ol <- run(td_ol, TRUE)
expect_false(any(grepl('\\bfu\\b', r_ol$fit_formula)),
             info = 'no term when Dbc is constant at follow-up')
