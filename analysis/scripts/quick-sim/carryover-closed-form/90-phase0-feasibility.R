## 90-phase0-feasibility.R
##
## Paper 01, Phase 0 item 2: the feasibility bound on the biomarker-response
## correlation (gxn1 feasibility_bound()) for every cell of the paper's grid,
## before any rerun. Grid: constructs CS and separable; designs CO, 2-cycle
## and Hybrid; the correlation rules of the ablation, with the gradual rule
## on the peak and the average-matched scale; half-lives 0, 0.2, 0.5, 1, 2;
## rho 0.7 (the paper) and 0.8 (gxn1's preset). A cell is infeasible when
## the bound is at or below c_bm = 0.25. Mean-shift rules put nothing in the
## matrix and have no bound.
## Run from the repository root with gxn1 loaded:
##   Rscript -e 'pkgload::load_all("<gxn1>"); source("<this file>")'
suppressMessages({library(gxn1); library(data.table)})
out_dir <- 'analysis/data/quick-sim/carryover-closed-form/phase0-feasibility'
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
CBM <- 0.25
HALF <- c(0, 0.2, 0.5, 1, 2)
RULES <- list(
  constant = list(rule = 'step', am = FALSE),
  decaying = list(rule = 'graded', am = FALSE),
  gradual_peak = list(rule = 'proportional', am = FALSE),
  gradual_avg = list(rule = 'proportional', am = TRUE))
des <- sapply(c('CO', '2-cycle', 'Hybrid'), design_example, simplify = FALSE)
grid <- CJ(construct = c('CS', 'sep'), rule = names(RULES), design = names(des),
           t_half = HALF, rho = c(0.7, 0.8), sorted = FALSE)
grid[, bound := mapply(function(cn, rn, dn, th, rh) {
  r <- RULES[[rn]]
  sp <- spec_construct(cn, r$rule, CBM, average_matched = r$am, rho = rh)
  feasibility_bound(sp, des[[dn]], th)
}, construct, rule, design, t_half, rho)]
grid[, feasible := bound > CBM]
fwrite(grid, file.path(out_dir, 'feasibility.csv'))
cat(sprintf('cells %d, infeasible at c_bm = %.2f: %d\n', nrow(grid), CBM,
            sum(!grid$feasible)))
print(grid[feasible == FALSE][order(rho, construct, rule, design, t_half)])
cat('\nSmallest bound by construct, rule and rho:\n')
print(dcast(grid[, .(min_bound = round(min(bound), 3)), by = .(construct, rule, rho)],
            construct + rule ~ rho, value.var = 'min_bound'))
