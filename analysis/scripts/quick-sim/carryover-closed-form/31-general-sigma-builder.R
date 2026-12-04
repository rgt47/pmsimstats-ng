## General covariance builder for aggregated crossover designs with
## carryover (docs/81 Section 6I). One path (one drug-state sequence) in,
## one mean vector and one correlation matrix out. It separates the
## choices that `build()` in 04-power-simulation.R and `buildSigma()` in
## R/generateData.R fix inside one function:
##
##   1. the schedule and the clocks it implies (time on drug, time since
##      discontinuation, expectancy time, calendar time);
##   2. the response processes, each with a mean curve (Gompertz or any
##      function), an amplitude, a clock, a standard deviation and its
##      own temporal parameter;
##   3. the mean carryover rule (anchored, recursive, cumulative lag or
##      state model) and the decay function (exponential, linear,
##      Weibull, or any function of time since discontinuation);
##   4. the temporal kernel inside a process (compound symmetry, AR(1),
##      any function of the gap, or the covariance of a Wiener-process
##      drift with observation noise);
##   5. the cross-process block (constant, decaying, separable);
##   6. the biomarker links: to any process and to the baseline, each
##      with a strength and a rule;
##   7. the moderation type: covariance, mean or combined, with the
##      draw-time mean shifts that go with it;
##   8. the feasibility check (Schur complement) and the refusal rule.
##
## Row and column order of the output follows 04: bm, BL, then each
## process by visit, in the order the processes are listed.
## `spec_package()` translates the arguments of the package's
## `buildSigma()` and `generateData()` into a specification.
## The script defines functions only and is meant to be sourced;
## 32-check-general-builder.R, 33-check-builder-vs-package.R and
## 34-check-package-options.R validate it.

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
#' @param max,disp,rate Gompertz parameters (ignored when `curve` is
#'   given).
#' @param sd Standard deviation before amplitude scaling.
#' @param scale_by_e Multiply mean and sd by the expectancy weight.
#' @param carries Apply the carryover rule to the mean.
#' @param rho Temporal correlation parameter of the kernel; the
#'   specification's default is used when NULL.
#' @param curve Optional function of the clock giving the mean curve
#'   (any trajectory family).
#' @param lag Optional numeric vector of lag coefficients by visit lag
#'   (lag 0 first). The mean is the convolution of the on-drug indicator
#'   with the coefficients, so earlier exposures add up (a distributed
#'   lag). It replaces the curve and the carryover rule.
#' @param state Optional list(target, tau_in, tau_out) for a first-order
#'   state model: on drug the level moves toward `target` with time
#'   constant `tau_in` weeks, off drug it decays with `tau_out`, and it
#'   resumes from its current level on re-exposure. It replaces the curve
#'   and the carryover rule.
#' @param cov_fn Optional function of the calendar weeks returning the
#'   full covariance matrix of the process over the visits (see
#'   `wiener_cov()`). It replaces `sd` and the temporal kernel.
process_def <- function(name, clock, max = NA, disp = NA, rate = NA, sd = NA,
                        scale_by_e = FALSE, carries = FALSE, rho = NULL,
                        curve = NULL, lag = NULL, state = NULL, cov_fn = NULL) {
  list(name = name, clock = clock, max = max, disp = disp, rate = rate,
       sd = sd, scale_by_e = scale_by_e, carries = carries, rho = rho,
       curve = curve, lag = lag, state = state, cov_fn = cov_fn)
}

#' Decay functions of time since discontinuation, each returning the
#' fraction of the last on-drug mean that remains. `half_life` fixes the
#' scale as in NOTATION.md: exponential 2^(-t / half_life); linear
#' max(0, 1 - t / (2 half_life)); Weibull exp(-(lambda_w t)^k) with
#' lambda_w = (ln 2)^(1 / k) / half_life. A half-life of zero leaves no
#' carryover.
decay_exponential <- function(tsd, t_half) {
  if (t_half <= 0) rep(0, length(tsd)) else 0.5^(tsd / t_half)
}
decay_linear <- function(tsd, t_half) {
  if (t_half <= 0) rep(0, length(tsd)) else pmax(0, 1 - tsd / (2 * t_half))
}
decay_weibull <- function(k) {
  force(k)
  function(tsd, t_half) {
    if (t_half <= 0) return(rep(0, length(tsd)))
    lw <- log(2)^(1 / k) / t_half
    exp(-(lw * tsd)^k)
  }
}

#' Covariance function of a Wiener-process drift observed with noise:
#' sigma_w^2 min(w_s, w_t) plus sigma_e^2 on the diagonal.
wiener_cov <- function(sigma_w, sigma_e = 0) {
  function(w) sigma_w^2 * outer(w, w, pmin) + diag(sigma_e^2, length(w))
}

#' Geometric lag coefficients: amp * ratio^k for k = 0, ..., n - 1.
lag_geometric <- function(amp, ratio, n) amp * ratio^(0:(n - 1))

#' Mean curve of one process on one path, with the carryover rule.
#' @param carryover 'anchored' (decay applied once to the last on-drug
#'   mean) or 'recursive' (decay applied to the previous adjusted mean,
#'   the published code).
#' @param decay Optional function(tsd, t_half) giving the fraction that
#'   remains; the default is the exponential 2^(-tsd / t_half).
process_mean <- function(p, ck, t_half, carryover = 'anchored', decay = NULL) {
  n <- length(ck$on)
  if (!is.null(p$lag)) {
    on <- as.numeric(ck$on)
    mu <- vapply(seq_len(n), function(t) {
      k <- 0:min(length(p$lag) - 1, t - 1)
      sum(p$lag[k + 1] * on[t - k])
    }, 0)
    return(if (p$scale_by_e) mu * ck$e else mu)
  }
  if (!is.null(p$state)) {
    dt <- diff(c(0, ck$w))
    lev <- 0
    mu <- numeric(n)
    for (i in seq_len(n)) {
      lev <- if (ck$on[i]) {
        p$state$target - (p$state$target - lev) * exp(-dt[i] / p$state$tau_in)
      } else lev * exp(-dt[i] / p$state$tau_out)
      mu[i] <- lev
    }
    return(if (p$scale_by_e) mu * ck$e else mu)
  }
  t <- switch(p$clock, calendar = ck$w, expectancy = ck$tpb, drug = ck$tod)
  mu <- if (is.null(p$curve)) gompertz_curve(t, p$max, p$disp, p$rate) else p$curve(t)
  if (p$scale_by_e) mu <- mu * ck$e
  if (!p$carries) return(mu)
  frac <- function(tsd) if (is.null(decay)) 0.5^(tsd / t_half) else decay(tsd, t_half)
  if (carryover == 'recursive') {
    for (i in seq_len(n)[-1]) {
      if (!ck$on[i] && ck$tsd[i] > 0) mu[i] <- mu[i] + mu[i - 1] * frac(ck$tsd[i])
    }
  } else {
    last_on <- 0
    for (i in seq_len(n)) {
      if (ck$on[i]) last_on <- mu[i]
      else if (ck$tsd[i] > 0) mu[i] <- mu[i] + last_on * frac(ck$tsd[i])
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
#' `kernel` is the temporal kernel between the two processes at each
#' pair of visits. 'constant': c1 at the same visit, cx at every other
#' pair. 'decaying': c1 at the same visit, cx times the kernel at other
#' pairs. 'separable': c1 times the kernel everywhere (a Kronecker
#' product of the process correlation matrix with the kernel).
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

#' Kernel between two processes when their temporal parameters differ.
#'
#' Entry (s, t) takes the kernel of the process observed earlier, which
#' is the rule of `buildSigma()` (R/generateData.R: the cross-time
#' correlation of a pair uses the rho of the process at the earlier
#' visit). With equal parameters it is the common kernel.
earlier_kernel <- function(w, Ka, Kb) {
  a_first <- outer(w, w, '<=')
  ifelse(a_first, Ka, Kb)
}

#' Anchored decay profile: 1 on drug, off drug after an exposure the
#' factor 2^(-tsd / t_half), or exp(-lambda * tsd) when a decay rate is
#' given; 0 before any exposure or without carryover.
decay_profile <- function(ck, t_half, lambda = NULL, decay = NULL) {
  n <- length(ck$on)
  phi <- if (!is.null(decay)) {
    decay(ck$tsd, t_half)
  } else if (!is.null(lambda)) {
    if (lambda > 0) exp(-lambda * ck$tsd) else rep(0, n)
  } else if (t_half > 0) 0.5^(ck$tsd / t_half) else rep(0, n)
  phi[ck$on | ck$tsd <= 0] <- 0
  ifelse(ck$on, 1, phi)
}

#' Biomarker link rule: the profile g_t in [0, 1] such that the
#' correlation of the biomarker with the process at visit t is c * g_t.
#' 'step' reads the process mean (published), 'graded' decays with time
#' since discontinuation, 'on_only' is 1 on drug and 0 elsewhere,
#' 'constant' is 1 at every visit, 'none' is 0. A function of
#' (clocks, mean) is accepted.
link_profile <- function(rule, ck, mu, t_half, lambda = NULL, decay = NULL) {
  if (is.function(rule)) return(rule(ck, mu))
  n <- length(ck$on)
  switch(rule,
    step = as.numeric(mu != 0),
    graded = decay_profile(ck, t_half, lambda, decay),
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
#'   with `c` (strength) and `rule` (see `link_profile()`). Entered in
#'   the matrix when `moderation` is 'covariance' or 'combined'.
#' @param bl_link Correlation of the biomarker with the baseline; a
#'   confound external to the interaction channel, so it applies under
#'   every moderation type.
#' @param bm,bl Lists with `m` and `sd` of the biomarker and baseline.
#' @param carryover 'anchored' or 'recursive'.
#' @param moderation 'covariance' (links enter the matrix), 'mean'
#'   (BR shifted by the standardized biomarker at draw time; no links in
#'   the matrix) or 'combined' (both channels).
#' @param mean_c Strength of the mean channel (`c.bm` under 'mean',
#'   `c.bm_a` under 'combined').
#' @param lambda_cor Decay rate of graded links; NULL derives it from
#'   the half-life.
#' @param decay Optional decay function (see `decay_linear()`), used for
#'   the carryover mean and for graded links.
#' @param shifts Draw-time shifts independent of the moderation type:
#'   `scaling` ('constant' or 'trajectory') of the BR mean shift,
#'   `tv_const` (constant TV shift per biomarker SD, in units of the TV
#'   SD) and `tv_trend` (the same, scaled by the TV mean course).
sigma_spec <- function(processes, kernel = 'ar1', cross = 'separable',
                       rho = 0.8, c1 = 0.2, cx = 0.1, links = list(),
                       bl_link = 0, bm, bl, carryover = 'anchored',
                       moderation = 'covariance', mean_c = 0,
                       lambda_cor = NULL, decay = NULL,
                       shifts = list(scaling = 'constant', tv_const = 0, tv_trend = 0)) {
  stopifnot(moderation %in% c('covariance', 'mean', 'combined'))
  list(processes = processes, kernel = kernel, cross = cross, rho = rho,
       c1 = c1, cx = cx, links = links, bl_link = bl_link, bm = bm, bl = bl,
       carryover = carryover, moderation = moderation, mean_c = mean_c,
       lambda_cor = lambda_cor, decay = decay, shifts = shifts)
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
                carryover = spec$carryover, decay = spec$decay)
  covs <- lapply(spec$processes, function(p) if (is.null(p$cov_fn)) NULL else p$cov_fn(ck$w))
  sds <- lapply(seq_len(np), function(k) {
    p <- spec$processes[[k]]
    base <- if (is.null(covs[[k]])) rep(p$sd, n) else sqrt(diag(covs[[k]]))
    base * if (p$scale_by_e) ck$e else 1
  })
  kernels <- lapply(seq_len(np), function(k) {
    p <- spec$processes[[k]]
    if (!is.null(covs[[k]])) return(stats::cov2cor(covs[[k]]))
    temporal_kernel(ck$w, spec$kernel, if (is.null(p$rho)) spec$rho else p$rho)
  })
  idx <- lapply(seq_len(np), function(k) 2 + (k - 1) * n + seq_len(n))
  names(idx) <- pn
  R <- diag(2 + np * n)
  for (k in seq_len(np)) R[idx[[k]], idx[[k]]] <- kernels[[k]]
  for (a in seq_len(np)) for (b in seq_len(np)) {
    if (a != b) {
      Kab <- earlier_kernel(ck$w, kernels[[a]], kernels[[b]])
      R[idx[[a]], idx[[b]]] <- cross_block(Kab, spec$cross, spec$c1, spec$cx)
    }
  }
  if (spec$moderation %in% c('covariance', 'combined')) {
    for (nm in names(spec$links)) {
      k <- match(nm, pn)
      stopifnot(!is.na(k))
      g <- link_profile(spec$links[[nm]]$rule, ck, mus[[k]], t_half, spec$lambda_cor, spec$decay)
      R[1, idx[[k]]] <- R[idx[[k]], 1] <- spec$links[[nm]]$c * g
    }
  }
  if (spec$bl_link != 0) R[1, 2] <- R[2, 1] <- spec$bl_link
  mu <- c(spec$bm$m, spec$bl$m, unlist(mus))
  sd <- c(spec$bm$sd, spec$bl$sd, unlist(sds))
  list(mu = mu, Sigma = outer(sd, sd) * R, R = R, n = n, sd = sd,
       index = idx,
       labels = c('bm', 'BL', paste(rep(pn, each = n), seq_len(n), sep = '.')),
       mean_mod = spec$moderation %in% c('mean', 'combined'))
}

#' Draw-time shifts per biomarker SD, in outcome units, for every node
#' after the biomarker (a vector over the rows of `b$R` with the first
#' two entries, bm and BL, equal to 0).
#'
#' A participant with standardized biomarker z has `z * shift` added to
#' the node. Mean channel: BR on drug, `mean_c * sd_BR` ('constant') or
#' that times the BR mean over its on-drug average ('trajectory').
#' TV: `tv_const * sd_TV` at every visit, plus `tv_trend * sd_TV` times
#' the TV mean course over its largest absolute value. The TV shifts are
#' independent of the moderation type, as in `generateData()`.
moderation_shift <- function(b, ck, spec) {
  shift <- rep(0, nrow(b$R))
  pn <- names(b$index)
  if (spec$moderation %in% c('mean', 'combined') && 'br' %in% pn) {
    ix <- b$index$br
    br_sd <- spec$processes[[match('br', pn)]]$sd
    mu_br <- b$mu[ix]
    scale <- rep(br_sd, b$n)
    if (identical(spec$shifts$scaling, 'trajectory')) {
      abar <- mean(mu_br[ck$on])
      if (!isTRUE(all.equal(abar, 0))) scale <- br_sd * mu_br / abar
    }
    shift[ix[ck$on]] <- spec$mean_c * scale[ck$on]
  }
  if ('tv' %in% pn) {
    ix <- b$index$tv
    tv_sd <- spec$processes[[match('tv', pn)]]$sd
    mu_tv <- b$mu[ix]
    shift[ix] <- shift[ix] + spec$shifts$tv_const * tv_sd
    peak <- max(abs(mu_tv))
    g <- if (peak > 0) mu_tv / peak else rep(0, b$n)
    shift[ix] <- shift[ix] + spec$shifts$tv_trend * tv_sd * g
  }
  shift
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
      process_def('tv', 'calendar', 6.50647, 5, 0.35, sd = 10),
      process_def('pb', 'expectancy', 6.50647, 5, 0.35, sd = 10, scale_by_e = TRUE),
      process_def('br', 'drug', 10.98604, 5, 0.42, sd = 8, carries = TRUE)),
    kernel = kernel, cross = cross, rho = rho, c1 = c1, cx = cx,
    links = if (rule == 'none') list() else list(br = list(c = cbm, rule = rule)),
    bm = list(m = 124.32759, sd = 15.36159),
    bl = list(m = 83.06897, sd = 18.48267),
    carryover = carryover, moderation = moderation,
    mean_c = if (moderation == 'mean') cbm else 0)
}

#' Specification equivalent to the arguments of the package's
#' `buildSigma()` and `generateData()`.
#'
#' Reads `c.tv`, `c.pb`, `c.br` (temporal parameters by process),
#' `c.cf1t`, `c.cfct`, `c.bm`, `c.bm_a`, `c.bm_b`, `c.bm.pb`, `c.bm.tv`,
#' `c.bm.bl`, `b.bm.tv` and `b.bm.tv.trend` from `modelparam`. Processes
#' are ordered tv, pb, br as in the package. A non-Gompertz BR family
#' needs the package function `trajectoryShape()` to be defined.
#' @param respparam,blparam data.tables with a `cat` column, as in the
#'   package.
spec_package <- function(modelparam, respparam, blparam,
                         dgp_architecture = 'mvn',
                         components = c('tv', 'pb', 'br'),
                         br_family = 'gompertz', br_p2 = NA, br_p3 = NA,
                         moderation_scaling = 'constant', lambda_cor = NA) {
  mp <- function(k) {
    v <- modelparam[[k]]
    if (is.null(v) || is.na(v)) 0 else v
  }
  cl <- c('tv', 'pb', 'br')[c('tv', 'pb', 'br') %in% components]
  stopifnot('br' %in% cl)
  procs <- lapply(cl, function(cc) {
    rp <- as.list(respparam[respparam$cat == cc, ])
    cv <- NULL
    if (cc == 'br' && !(br_family == 'gompertz' && is.na(br_p2) && is.na(br_p3))) {
      p2 <- if (is.na(br_p2)) rp$disp else br_p2
      p3 <- if (is.na(br_p3)) rp$rate else br_p3
      cv <- function(t) trajectoryShape(br_family, t, rp$max, p2, p3)
    }
    process_def(cc, switch(cc, tv = 'calendar', pb = 'expectancy', br = 'drug'),
                rp$max, rp$disp, rp$rate, sd = rp$sd, scale_by_e = cc == 'pb',
                carries = cc == 'br', rho = modelparam[[paste0('c.', cc)]],
                curve = cv)
  })
  cov_arch <- dgp_architecture %in% c('mvn', 'combined')
  links <- list()
  if (cov_arch) {
    links$br <- list(c = if (dgp_architecture == 'combined') mp('c.bm_b') else mp('c.bm'),
                     rule = 'graded')
    if ('pb' %in% cl && mp('c.bm.pb') != 0) links$pb <- list(c = mp('c.bm.pb'), rule = 'constant')
    if ('tv' %in% cl && mp('c.bm.tv') != 0) links$tv <- list(c = mp('c.bm.tv'), rule = 'constant')
  }
  sigma_spec(
    processes = procs, kernel = 'ar1', cross = 'decaying',
    c1 = mp('c.cf1t'), cx = mp('c.cfct'), links = links,
    bl_link = mp('c.bm.bl'),
    bm = list(m = blparam$m[blparam$cat == 'bm'], sd = blparam$sd[blparam$cat == 'bm']),
    bl = list(m = blparam$m[blparam$cat == 'BL'], sd = blparam$sd[blparam$cat == 'BL']),
    moderation = switch(dgp_architecture, mvn = 'covariance',
                        mean_moderation = 'mean', combined = 'combined'),
    mean_c = switch(dgp_architecture, mvn = 0, mean_moderation = mp('c.bm'),
                    combined = mp('c.bm_a')),
    lambda_cor = if (is.na(lambda_cor)) NULL else lambda_cor,
    shifts = list(scaling = moderation_scaling, tv_const = mp('b.bm.tv'),
                  tv_trend = mp('b.bm.tv.trend')))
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
