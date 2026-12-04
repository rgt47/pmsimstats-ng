## Prototype of a general covariance builder for aggregated crossover
## designs with carryover (docs/81 Section 6I). One path (one drug-state
## sequence) in, one mean vector and one correlation matrix out. It
## separates the choices that `build()` in 04-power-simulation.R and
## `buildSigma()` in R/generateData.R fix inside one function:
##
##   1. the schedule and the clocks it implies (time on drug, time since
##      discontinuation, expectancy time, calendar time);
##   2. the response processes, each with a mean curve, an amplitude, a
##      clock and a standard deviation;
##   3. the mean carryover rule (anchored or recursive);
##   4. the temporal kernel inside a process;
##   5. the cross-process block (constant, decaying, separable);
##   6. the biomarker links: which process, which rule, which strength;
##   7. the feasibility check (Schur complement) and the refusal rule.
##
## Row and column order of the output follows 04: bm, BL, then each
## process by visit. The script defines functions only and is meant to be
## sourced; 32-check-general-builder.R validates it.

#' Modified Gompertz curve, as in 04-power-simulation.R.
gompertz_curve <- function(t, maxr, disp, rate) {
  y <- maxr * exp(-disp * exp(-rate * t))
  off <- maxr * exp(-disp)
  (y - off) * maxr / (maxr - off)
}

#' Clocks implied by a visit schedule and a drug-state sequence.
#'
#' Time on drug and time since discontinuation accumulate within a run
#' and reset when the state changes; time since discontinuation is zero
#' before the first exposure; expectancy time accumulates while the
#' expectancy weight is positive.
#' @param t_wk Visit spacings in weeks (length n).
#' @param e Expectancy weight by visit (length n).
#' @param on Logical or 0/1 drug state by visit (length n).
path_clocks <- function(t_wk, e, on) {
  n <- length(on)
  od <- as.numeric(on)
  tod <- t_wk * od
  tsd <- t_wk * (od != 1)
  tpb <- t_wk * (e > 0)
  for (i in seq_len(n)[-1]) {
    if (tod[i] > 0) tod[i] <- tod[i] + tod[i - 1] else tsd[i] <- tsd[i] + tsd[i - 1]
    if (tpb[i] > 0) tpb[i] <- tpb[i] + tpb[i - 1]
  }
  tsd <- (cumsum(od) > 0) * tsd
  list(w = cumsum(t_wk), e = e, on = od == 1, tod = tod, tsd = tsd, tpb = tpb)
}

#' Process definition.
#' @param name Label used in the matrix and in links.
#' @param clock One of 'calendar' (cumulative weeks), 'expectancy'
#'   (expectancy time) or 'drug' (time on drug).
#' @param max,disp,rate Gompertz parameters.
#' @param sd Standard deviation before amplitude scaling.
#' @param scale_by_e Multiply mean and sd by the expectancy weight.
#' @param carries Apply the carryover rule to the mean.
#' @param rho Temporal correlation parameter of the kernel.
process_def <- function(name, clock, max, disp, rate, sd, scale_by_e = FALSE,
                        carries = FALSE, rho = NULL) {
  list(name = name, clock = clock, max = max, disp = disp, rate = rate,
       sd = sd, scale_by_e = scale_by_e, carries = carries, rho = rho)
}

#' Mean curve of one process on one path, with the carryover rule.
#' @param carryover 'anchored' (decay applied once to the last on-drug
#'   mean) or 'recursive' (decay applied to the previous adjusted mean,
#'   the published code).
process_mean <- function(p, ck, t_half, carryover = 'anchored') {
  t <- switch(p$clock, calendar = ck$w, expectancy = ck$tpb, drug = ck$tod)
  mu <- gompertz_curve(t, p$max, p$disp, p$rate)
  if (p$scale_by_e) mu <- mu * ck$e
  if (!p$carries) return(mu)
  n <- length(mu)
  if (carryover == 'recursive') {
    for (i in seq_len(n)[-1]) {
      if (!ck$on[i] && ck$tsd[i] > 0) mu[i] <- mu[i] + mu[i - 1] * 0.5^(ck$tsd[i] / t_half)
    }
  } else {
    last_on <- 0
    for (i in seq_len(n)) {
      if (ck$on[i]) last_on <- mu[i]
      else if (ck$tsd[i] > 0) mu[i] <- mu[i] + last_on * 0.5^(ck$tsd[i] / t_half)
    }
  }
  mu
}

#' Temporal kernel inside a process: 'cs' (constant), 'ar1' (rho to the
#' calendar gap), or a function of the gap matrix.
temporal_kernel <- function(w, kind, rho) {
  g <- abs(outer(w, w, '-'))
  if (is.function(kind)) return(kind(g))
  n <- length(w)
  switch(kind,
    cs = {
      m <- matrix(rho, n, n)
      diag(m) <- 1
      m
    },
    ar1 = rho^g,
    stop('unknown temporal kernel: ', kind))
}

#' Cross-process block between two different processes.
#'
#' 'constant': c1 at the same visit, cx at every other pair.
#' 'decaying': c1 at the same visit, cx times the temporal kernel at
#'   other pairs.
#' 'separable': c1 times the temporal kernel everywhere (a Kronecker
#'   product of the process correlation matrix with the kernel).
cross_block <- function(kernel, kind, c1, cx) {
  n <- nrow(kernel)
  if (is.function(kind)) return(kind(kernel, c1, cx))
  switch(kind,
    constant = {
      m <- matrix(cx, n, n)
      diag(m) <- c1
      m
    },
    decaying = {
      m <- cx * kernel
      diag(m) <- c1
      m
    },
    separable = c1 * kernel,
    stop('unknown cross-process structure: ', kind))
}

#' Anchored decay profile: 1 on drug, 2^(-tsd / t_half) off drug after
#' an exposure, 0 before any exposure or without carryover.
decay_profile <- function(ck, t_half) {
  n <- length(ck$on)
  phi <- if (t_half > 0) 0.5^(ck$tsd / t_half) else rep(0, n)
  phi[ck$on | ck$tsd <= 0] <- 0
  ifelse(ck$on, 1, phi)
}

#' Biomarker link rule: the profile g_t in [0, 1] such that the
#' correlation of the biomarker with the process at visit t is c * g_t.
#' 'step' reads the process mean (published), 'graded' decays with time
#' since discontinuation, 'on_only' is 1 on drug and 0 elsewhere,
#' 'constant' is 1 at every visit, 'none' is 0. A function of
#' (clocks, mean) is accepted.
link_profile <- function(rule, ck, mu, t_half) {
  if (is.function(rule)) return(rule(ck, mu))
  n <- length(ck$on)
  switch(rule,
    step = as.numeric(mu != 0),
    graded = decay_profile(ck, t_half),
    on_only = as.numeric(ck$on),
    constant = rep(1, n),
    none = rep(0, n),
    stop('unknown link rule: ', rule))
}

#' Specification of the data-generating process.
#'
#' @param processes List of `process_def()` objects.
#' @param kernel Temporal kernel ('cs', 'ar1' or a function).
#' @param cross Cross-process structure ('constant', 'decaying',
#'   'separable' or a function).
#' @param rho Default temporal parameter, used when a process has none.
#' @param c1,cx Same-visit and other-visit cross-process correlations.
#' @param links Named list, one entry per linked process, each a list
#'   with `c` (strength) and `rule` (see `link_profile()`).
#' @param bm,bl Lists with `m` and `sd` of the biomarker and baseline.
#' @param carryover 'anchored' or 'recursive'.
#' @param moderation 'covariance' (links enter the matrix) or 'mean'
#'   (links are ignored here; the shift is applied at draw time).
sigma_spec <- function(processes, kernel = 'ar1', cross = 'separable',
                       rho = 0.8, c1 = 0.2, cx = 0.1, links = list(),
                       bm, bl, carryover = 'anchored',
                       moderation = 'covariance') {
  list(processes = processes, kernel = kernel, cross = cross, rho = rho,
       c1 = c1, cx = cx, links = links, bm = bm, bl = bl,
       carryover = carryover, moderation = moderation)
}

#' Build the mean vector and correlation and covariance matrices.
#' @param ck Output of `path_clocks()`.
#' @param spec Output of `sigma_spec()`.
#' @param t_half Carryover half-life in weeks (0 for none).
build_general <- function(ck, spec, t_half) {
  n <- length(ck$w)
  np <- length(spec$processes)
  pn <- vapply(spec$processes, function(p) p$name, '')
  mus <- lapply(spec$processes, process_mean, ck = ck, t_half = t_half,
                carryover = spec$carryover)
  sds <- lapply(spec$processes, function(p) rep(p$sd, n) * if (p$scale_by_e) ck$e else 1)
  kernels <- lapply(spec$processes, function(p)
    temporal_kernel(ck$w, spec$kernel, if (is.null(p$rho)) spec$rho else p$rho))
  idx <- lapply(seq_len(np), function(k) 2 + (k - 1) * n + seq_len(n))
  R <- diag(2 + np * n)
  for (k in seq_len(np)) R[idx[[k]], idx[[k]]] <- kernels[[k]]
  for (a in seq_len(np)) for (b in seq_len(np)) {
    if (a != b) R[idx[[a]], idx[[b]]] <- cross_block(kernels[[a]], spec$cross, spec$c1, spec$cx)
  }
  if (spec$moderation == 'covariance') {
    for (nm in names(spec$links)) {
      k <- match(nm, pn)
      stopifnot(!is.na(k))
      g <- link_profile(spec$links[[nm]]$rule, ck, mus[[k]], t_half)
      R[1, idx[[k]]] <- R[idx[[k]], 1] <- spec$links[[nm]]$c * g
    }
  }
  mu <- c(spec$bm$m, spec$bl$m, unlist(mus))
  sd <- c(spec$bm$sd, spec$bl$sd, unlist(sds))
  list(mu = mu, Sigma = outer(sd, sd) * R, R = R, n = n, sd = sd,
       labels = c('bm', 'BL', paste(rep(pn, each = n), seq_len(n), sep = '.')),
       mean_mod = spec$moderation == 'mean')
}

#' Largest strength of one biomarker link that keeps the matrix positive
#' definite, holding the rest of the matrix fixed.
#'
#' With the biomarker at unit variance and correlated with the nodes by
#' c * u, the matrix is positive definite iff the rest is and
#' c^2 u' M^-1 u < 1, where M is the correlation matrix of the nodes
#' (Schur complement). Several links with separate strengths need the
#' full check in `check_pd()`.
#' @param profile Link profile u over the rows of R after the biomarker
#'   (BL first; zeros where the biomarker is not linked).
link_ceiling <- function(R, profile) {
  M <- R[-1, -1, drop = FALSE]
  if (!any(profile != 0)) return(Inf)
  1 / sqrt(drop(crossprod(profile, solve(M, profile))))
}

#' Positive-definiteness check on the positive-variance sub-block.
#' Returns the smallest eigenvalue; refuses when it is not positive and
#' `stop_on_nonpd` is TRUE. Zero-variance nodes (an expectancy of zero)
#' are excluded, as in R/generateData.R.
check_pd <- function(b, stop_on_nonpd = TRUE) {
  pos <- b$sd > 0
  ev <- min(eigen(b$R[pos, pos, drop = FALSE], symmetric = TRUE, only.values = TRUE)$values)
  if (stop_on_nonpd && ev <= 0) {
    stop(sprintf('non-positive-definite correlation matrix (min eigenvalue %.4f); refused', ev))
  }
  ev
}

#' Specification equal to arm `arm` of 04-power-simulation.R.
#'
#' A and D: constant cross-process, compound-symmetry kernel.
#' B and F: decaying cross-process, AR(1) kernel.
#' C and E: separable, AR(1) kernel.
#' A and B use the published step rule; C and F use the graded rule;
#' D and E use mean moderation.
spec_arm <- function(arm, cbm, carryover = 'anchored') {
  rule <- switch(arm, A = , B = 'step', C = , F = 'graded', D = , E = 'none')
  spec_hendrickson(
    kernel = if (arm %in% c('A', 'D')) 'cs' else 'ar1',
    cross = switch(arm, A = , D = 'constant', B = , F = 'decaying', C = , E = 'separable'),
    rule = rule, cbm = cbm, carryover = carryover,
    moderation = if (arm %in% c('D', 'E')) 'mean' else 'covariance')
}

#' The published parameter values, as a specification.
spec_hendrickson <- function(kernel = 'ar1', cross = 'separable', rule = 'graded',
                             cbm = 0.25, carryover = 'anchored',
                             moderation = 'covariance', rho = 0.8, c1 = 0.2, cx = 0.1) {
  sigma_spec(
    processes = list(
      process_def('tv', 'calendar', 6.50647, 5, 0.35, 10),
      process_def('pb', 'expectancy', 6.50647, 5, 0.35, 10, scale_by_e = TRUE),
      process_def('br', 'drug', 10.98604, 5, 0.42, 8, carries = TRUE)),
    kernel = kernel, cross = cross, rho = rho, c1 = c1, cx = cx,
    links = if (rule == 'none') list() else list(br = list(c = cbm, rule = rule)),
    bm = list(m = 124.32759, sd = 15.36159),
    bl = list(m = 83.06897, sd = 18.48267),
    carryover = carryover, moderation = moderation)
}

#' Replace `build()` and `path_info()` in an environment that holds the
#' definitions parsed from 04-power-simulation.R, so that drivers which
#' call `env$build(pi, arm, cbm, t_half, carryover)` use the general
#' builder. The clock list of `path_info()` and `path_clocks()` have the
#' same fields, so the two are interchangeable.
use_general_builder <- function(env) {
  env$path_info <- path_clocks
  env$build <- function(pi, arm, cbm, t_half, carryover = 'anchored') {
    build_general(pi, spec_arm(arm, cbm, carryover), t_half)
  }
  invisible(env)
}
