## Closed-form and eigenvalue check of the single c_bm feasibility bound
## for Hybrid, OLBDC and CO, at several half-lives and cross-component
## constants. Uses the paper 02 driver's build_sigma_matrix (M3 P5).
## Usage: PMSIM_PARAMS=published Rscript analysis/scripts/carryover-sensitivity/32-check-cbm-bounds.R
suppressMessages({ library(dplyr); library(purrr); library(tibble) })
source('implementations/tidyverse/R/functions.R')
source('analysis/scripts/carryover-sensitivity/simulation-core.R')

resp_param <- default_resp_param()
baseline_param <- default_baseline_param()

mk_param <- function(c_bm, th, cx) {
  list(N = 70, carryover_t1half = th, carryover_form = 'exponential',
       weibull_shape = 1, dgp_architecture = 'mvn', c.bm = c_bm,
       c.tv = 0.7, c.pb = 0.7, c.br = 0.7, c.cf1t = cx, c.cfct = cx,
       c.bm.bl = 0, c.bm.tv = 0, b.bm.tv = 0, c.bm.pb = 0)
}
corr_of <- function(mp, td) {
  build_sigma_matrix(mp, resp_param, baseline_param, td,
                     stop_on_nonpd = FALSE)$correlations
}
min_eig <- function(c_bm, th, cx, ds) {
  min(map_dbl(ds, function(td) {
    min(eigen(corr_of(mk_param(c_bm, th, cx), td), symmetric = TRUE,
               only.values = TRUE)$values)
  }))
}
closed_form <- function(th, cx, ds) {
  min(map_dbl(ds, function(td) {
    R0f <- corr_of(mk_param(0, th, cx), td)
    i <- which(rownames(R0f) == 'bm')
    g <- corr_of(mk_param(1, th, cx), td)[i, -i]
    R0 <- R0f[-i, -i]
    1 / sqrt(drop(t(g) %*% solve(R0, g)))
  }))
}
grid_search <- function(th, cx, ds) {
  lo <- 0; hi <- 1
  for (k in 1:50) {
    mid <- (lo + hi) / 2
    if (min_eig(mid, th, cx, ds) > 0) lo <- mid else hi <- mid
  }
  lo
}

grid <- expand.grid(design = c('Hybrid', 'OLBDC', 'CO'),
                    th = c(0, 0.5), cx = c(0.2, 0.1),
                    stringsAsFactors = FALSE)
res <- pmap_dfr(grid, function(design, th, cx) {
  ds <- build_design_set(design)
  tibble(design = design, t1half = th, cx = cx,
         closed_form = closed_form(th, cx, ds),
         bisection = grid_search(th, cx, ds),
         params = param_set())
})
res$abs_diff <- abs(res$closed_form - res$bisection)
print(as.data.frame(res), digits = 4)
out <- 'analysis/data/quick-sim/carryover-closed-form/rho-stage'
saveRDS(res, file.path(out, paste0('cbm-bounds-check-', param_set(), '.rds')))
write.csv(res, file.path(out, paste0('cbm-bounds-check-', param_set(), '.csv')),
          row.names = FALSE)
