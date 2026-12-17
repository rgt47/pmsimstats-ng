## analysis/scripts/carryover-sensitivity/p02-sources.R
##
## Data folders of paper 02 by parameter set. Paper 02 and its derived
## scripts read every stored run through these helpers, so one switch
## selects the set:
##
##   PAPER02_PARAMS=published    (default since 2026-11-19) the runs
##                               under Hendrickson et al.'s values
##                               (parameter set 1 of the paper), in
##                               .../carryover-sensitivity/published/ (docs/74, wave 1)
##   PAPER02_PARAMS=simcore2026  the stored runs of the simulation
##                               core's own values (parameter set 2),
##                               under analysis/data/carryover-sensitivity/
##
## Since 2026-11-19 the text of paper 02 is written for parameter set 1,
## and its assertions encode set-1 claims, so report.Rmd renders only
## under the default. simcore2026 still selects the set-2 data for the
## derived scripts; the paper reads set-2 results by explicit path
## where it reports them (sample size, the sensitivity table, the
## mean-moderation comparison).
##
## The helpers fail closed. A published-set run that is missing, or
## whose PARAM_SET marker does not read 'published', stops with an
## error; nothing falls back to the other set. Derived outputs (ladder
## tables, reanalysis files, figures) take a '-published' suffix under
## the published set, so the two sets never overwrite each other.
##
## Under the published set A4 (E7null_cr2) was fitted in the runs
## themselves, so the G10 backfill (script 41) does not apply.

p02_set <- function() {
  s <- Sys.getenv('PAPER02_PARAMS', 'published')
  if (!s %in% c('simcore2026', 'published'))
    stop("PAPER02_PARAMS must be 'simcore2026' or 'published', not '", s, "'")
  s
}
p02_published <- function() p02_set() == 'published'
p02_cs <- function() here::here('analysis/data/carryover-sensitivity')

## A published-set run folder, checked against its marker.
p02_check_marker <- function(d) {
  m <- file.path(d, 'PARAM_SET')
  if (!dir.exists(d)) stop('no published-set run at ', d)
  if (!file.exists(m) || !identical(readLines(m, n = 1L), 'published'))
    stop('folder lacks a published PARAM_SET marker: ', d)
  d
}

## A stored simulation run, by its folder name under the set-1 layout
## (for example 'tier1-g-vs-f-e0', 'referee-variants/block-N').
p02_run <- function(name) {
  if (p02_published()) p02_check_marker(file.path(p02_cs(), 'published', name))
  else file.path(p02_cs(), name)
}

## A referee-variant block. Under the published set, block S is the
## --add-g10 rerun of 36-run-referee-variants.R (block-S-g10): the same
## trials as the stored block S, with G10 added, since no separate G10
## backfill was run for that set. Every reader of block S goes through
## here, so the paper and the ladder script cannot disagree.
p02_rv <- function(block) {
  if (p02_published() && block == 'S')
    p02_run('referee-variants/block-S-g10')
  else p02_run(paste0('referee-variants/block-', block))
}

## A derived output folder or file name under analysis/data/
## carryover-sensitivity/ (for example 'ladder-predictive').
p02_derived <- function(name) {
  file.path(p02_cs(), if (p02_published()) paste0(name, '-published') else name)
}

## A figure base name (no extension).
p02_fig <- function(base) if (p02_published()) paste0(base, '-published') else base

## Whether A4 comes from the backfill (set 1) or from the runs (published).
p02_backfill <- function() !p02_published()

## The supplementary (gap-fill) study. Under set 1 it is jobs 31, 32, 33
## and 40, each with all.rds and a combined summary.rds; under the
## published set it is the parts B, C, dropout and size. `job` holds the
## job number or part name, so cell keys stay unique within a set.
p02_gapfill_parts <- function() {
  root <- file.path(p02_cs(), if (p02_published()) 'published/g9-gap-fill' else 'g9-gap-fill')
  if (p02_published()) {
    parts <- c('B', 'C', 'dropout', 'size')
    for (p in parts) p02_check_marker(file.path(root, p))
    setNames(file.path(root, parts), parts)
  } else {
    jobs <- c('31', '32', '33', '40')
    setNames(file.path(root, paste0('job-', jobs)), jobs)
  }
}
p02_gapfill_summary <- function() {
  if (!p02_published())
    return(readRDS(file.path(p02_cs(), 'g9-gap-fill', 'summary.rds')))
  parts <- p02_gapfill_parts()
  dplyr::bind_rows(lapply(names(parts), function(p) {
    s <- readRDS(file.path(parts[[p]], 'summary.rds'))
    cbind(data.frame(job = p, host = NA_character_), s)
  }))
}
p02_gapfill_all <- function() {
  parts <- p02_gapfill_parts()
  dplyr::bind_rows(lapply(names(parts), function(p) {
    a <- readRDS(file.path(parts[[p]], 'all.rds'))
    a$job <- p
    a
  }))
}

## Per-trial fits with the baseline row (A0b to A3b, and A5 for A4b),
## from scripts 75 and 59, with family 4 taken from the null rerun with
## a separate seed per setting (script 91, set a, 1,000 trials per
## setting; 2026-12-17). The stored family 4 runs seeded replicate r of
## every setting alike, so their settings shared complete data. Every
## reader of the with-row fits goes through here, so no family 4 setting
## can come from the stored run in one place and the rerun in another.
## Set `rerun = FALSE` for the stored fits.
p02_row_fits <- function(rerun = TRUE, a1 = TRUE) {
  root <- file.path(p02_cs(), 'published')
  parts <- c('ladder-baseline', if (a1) 'ladder-baseline-a1', 'a5-baseline')
  row_m <- c('A0b', 'A1b', 'A2b', 'A3b', 'A5')
  stored <- dplyr::bind_rows(lapply(parts, function(p)
    readRDS(file.path(root, p, 'all.rds'))))
  if (!rerun) return(stored)
  r <- readRDS(file.path(root, 'null-rerun-separate-seeds', 'all.rds'))
  r <- r[r$set == 'a', ]
  if (!a1) r <- r[r$method != 'A1b', ]
  f4 <- data.frame(
    source = 'gf', cell_id = r$stored_id, rep = r$rep,
    method = ifelse(r$method == 'A4b', 'A5', r$method), h = r$h,
    estimate = r$estimate, std_error = r$std_error, p_value = r$p_value,
    converged = r$converged, family = '4', sub = 'A1-dropout',
    N = r$N, c_bm = r$c_bm, design = r$design)
  drop <- stored$family %in% '4' & stored$method %in% row_m
  stopifnot(setequal(unique(f4$cell_id), unique(stored$cell_id[drop])),
            length(unique(f4$cell_id)) == 24L)
  dplyr::bind_rows(stored[!drop, ], f4)
}
