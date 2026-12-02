## analysis/scripts/carryover-sensitivity/58-run-reviewer-extensions.R
##
## Four extensions requested by the reviewers of the 2026-11-18 draft
## (docs/79 items 20, 21, 24, 25; decisions 1, 3, 4, 5). Each study fits
## A1 (E1), A2 (E1cr2), A3 (E2cr2) and A4 (E7null_cr2) to the same
## simulated trials, at the published parameter set.
##
##   mco       decision 1: the multiple-crossover design (MCO) through the
##             base grid, N in {35, 70}, c_bm in {0, 0.30, 0.45} at a
##             half-life of 1 week, and half-lives 0 and 0.5 at c_bm 0.45.
##   graded    decision 3: graded misspecification on Hybrid and OLBDC,
##             N = 70. Half-life axis: true half-life 1 week, A3 analysis
##             half-life 0.1 to 8 weeks. Shape axis: Weibull shape 0.25 to
##             4 against an exponential analysis.
##   dropout   decision 4: response-dependent dropout (mechanism RESP,
##             patient-level rate 0.1, 0.2, 0.3), Hybrid, half-life 0.5.
##             The block-dependent variant is not run.
##   nathist   decision 5: natural-history (TV) amplitude scaled by 0.5, 1
##             and 2, in the four designs, N = 70, half-life 1 week.
##
## Usage:
##   PMSIM_PARAMS=published Rscript \
##     analysis/scripts/carryover-sensitivity/58-run-reviewer-extensions.R \
##     --study mco|graded|dropout|nathist [--reps R] [--cores K] [--smoke]
## --smoke runs 2 replicates of every cell into a separate directory.
suppressMessages({
  library(dplyr); library(purrr); library(tibble); library(tidyr)
  library(parallel)
})
source('implementations/tidyverse/R/functions.R')
source('analysis/scripts/carryover-sensitivity/simulation-core.R')

args <- commandArgs(trailingOnly = TRUE)
argv <- function(k, d) if (k %in% args) args[which(args == k) + 1] else d
STUDY <- argv('--study', NA_character_)
SMOKE <- '--smoke' %in% args
REPS  <- as.integer(argv('--reps', if (SMOKE) 2 else 500))
CORES <- as.integer(argv('--cores',
                         Sys.getenv('SIM_CORES', as.character(
                           max(1, parallelly::availableCores() - 1)))))
stopifnot(STUDY %in% c('mco', 'graded', 'dropout', 'nathist'),
          Sys.getenv('PMSIM_PARAMS') == 'published')
OUT_DIR <- file.path('analysis/data/carryover-sensitivity/reviewer-ext',
                     paste0(STUDY, if (SMOKE) '-smoke' else ''))
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

SPECS <- c('E1', 'E1cr2', 'E2cr2', 'E7null_cr2')
base <- list(N = 70, t1half = 1, carryover_form = 'exponential',
             weibull_shape = 1, dgp_arch = 'mvn', c_bm = 0.45)
mk <- function(...) modifyList(base, list(...))

grid <- switch(STUDY,
  mco = bind_rows(
    expand_grid(N = c(35, 70), c_bm = c(0, 0.30, 0.45), t1half = 1),
    expand_grid(N = c(35, 70), c_bm = 0.45, t1half = c(0, 0.5))) |>
    mutate(design = 'MCO'),
  graded = bind_rows(
    expand_grid(design = c('Hybrid', 'OLBDC'), c_bm = c(0, 0.45),
                analysis_t1half = c(0.1, 0.25, 0.5, 1, 2, 4, 8)) |>
      mutate(axis = 'halflife'),
    expand_grid(design = c('Hybrid', 'OLBDC'), c_bm = c(0, 0.45),
                weibull_shape = c(0.25, 0.5, 1, 2, 4)) |>
      mutate(axis = 'shape', carryover_form = 'weibull',
             analysis_form = 'exponential', analysis_shape = 1)),
  dropout = expand_grid(N = c(35, 70), c_bm = c(0, 0.45),
                        dropout_rate = c(0.1, 0.2, 0.3)) |>
    mutate(design = 'Hybrid', t1half = 0.5, dropout_mech = 'RESP',
           dropout_per = 'patient'),
  nathist = expand_grid(design = c('CO', 'Hybrid', 'OLBDC', 'MCO'),
                        c_bm = c(0, 0.45), tv_mult = c(0.5, 1, 2))
)
cells <- pmap(grid, function(...) {
  x <- list(...)
  modifyList(base, x[!map_lgl(x, ~ is.na(.x))])
})
cell_id <- map_chr(seq_len(nrow(grid)), function(i) {
  r <- as.list(grid[i, ])
  r <- r[!map_lgl(r, is.na)]
  paste(names(r), map_chr(r, as.character), sep = '=', collapse = ';')
})
stopifnot(!anyDuplicated(cell_id))
cat(sprintf('%s: %d cells, %d reps, %d cores\n', STUDY, length(cells), REPS,
            CORES))

seed_base <- 12020000L + match(STUDY, c('mco', 'graded', 'dropout',
                                        'nathist')) * 100000L
run_cell <- function(i) {
  f <- file.path(OUT_DIR, sprintf('cell-%03d.rds', i))
  if (file.exists(f)) return(readRDS(f))
  set.seed(seed_base + i)
  res <- tryCatch(
    simulate_cell_g10(cells[[i]], REPS, specs = SPECS) |>
      mutate(cell_i = i, cell_id = cell_id[i]),
    error = function(e) tibble(cell_i = i, cell_id = cell_id[i],
                               error = conditionMessage(e)))
  saveRDS(res, f)
  res
}

t0 <- Sys.time()
out <- mclapply(seq_along(cells), run_cell, mc.cores = CORES,
                mc.preschedule = FALSE)
bad <- keep(out, ~ 'error' %in% names(.x))
if (length(bad)) {
  stop(sprintf('%d cells failed, first: %s', length(bad), bad[[1]]$error))
}
results <- bind_rows(out)
saveRDS(list(results = results, grid = grid, cell_id = cell_id,
             meta = list(study = STUDY, reps = REPS, seed_base = seed_base,
                         specs = SPECS, date = Sys.time(),
                         elapsed_min = as.numeric(Sys.time() - t0, units = 'mins'),
                         git_sha = tryCatch(system('git rev-parse --short HEAD',
                                                   intern = TRUE),
                                            error = function(e) NA))),
        file.path(OUT_DIR, 'results.rds'))
print(results |>
        group_by(cell_id, method) |>
        summarise(rej = mean(p_value < 0.05, na.rm = TRUE),
                  ok = mean(converged), .groups = 'drop') |>
        head(12))
cat(sprintf('Done in %.1f min\n', as.numeric(Sys.time() - t0, units = 'mins')))
