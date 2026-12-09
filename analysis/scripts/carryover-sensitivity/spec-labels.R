## analysis/scripts/carryover-sensitivity/spec-labels.R
##
## Display names for the analysis-model carryover specifications.
##
## The stored codes are E1/E2/E3/E7/E9 everywhere: in
## simulation-core.R, in the drivers, and in every .rds under
## analysis/data/ and output/. Only the display layer changes here,
## so archived artifacts and the superseded drafts under archive/
## stay readable without regeneration. This follows the same pattern
## as the earlier A1/A2/A3 -> E1/E2/E3 migration (NOTATION.md):
## storage is stable, display remaps.
##
## G1-G5 are a second, compact display layer added 2026-08-18 for
## table/figure headers where the full names are unwieldy (e.g.
## heatmap axis labels); prose spells out "G1 (Unadjusted)" etc. at
## first use per section, then uses the short form.
##
##   E1 -> G1 -> Unadjusted             Sx ~ bm + t + Db  + bm:Db
##   E3 -> G2 -> Lag-adjusted           Sx ~ bm + t + Db  + bm:Db + L
##   E2 -> G3 -> Exposure-weighted      Sx ~ bm + t + Dbc + bm:Dbc
##   E7 -> G4 -> AIC-selected t1/2      E2's formula, half-life chosen
##                                      by AIC over {0.25,0.5,1.0,2.0}
##   E9 -> G5 -> Paired-difference      diff ~ bm (patient-level OLS,
##                                      no repeated-measures model)
##
## Display order for the Tier 1 three is Unadjusted, Lag-adjusted,
## Exposure-weighted rather than E1/E2/E3: the first two share the
## estimand bm:Db and are directly comparable on every performance
## measure, while the third targets bm:Dbc and is comparable only on
## power and Type I error. G4/G5 (E7/E9) are Tier 2 additions (Blocks
## S7-S9) and are not part of the Tier 1 grid; spec_order/spec_labels
## below remain the Tier 1 three only. g_labels/g_order below cover
## all five, for Tier 2 S7-S9 tables and figures.

spec_order <- c('E1', 'E3', 'E2')

spec_labels <- c(E1 = 'Unadjusted',
                 E3 = 'Lag-adjusted',
                 E2 = 'Exposure-weighted')

## Nine-specification G-code layer (G1-G5: Tier 2 Blocks S7-S9;
## G6-G9: CR2 cluster-robust variants, Blocks S10, S11, and the
## 18-run-sensitivity-s6-g9.R / 17-run-sensitivity-s1234-g9.R
## extensions of S1-S4/S6 to the full nine-specification set). G8
## (E2cr2) is the same specification as the standalone `lme+CR2`
## fitter used in Section 2.6/Block S6; where G8 is spliced in from
## an independently-seeded run (Block S10) rather than fit directly
## alongside the rest (S1-S4/S6/S11's g9 extensions), the surrounding
## text says so.
g_order <- c('E1', 'E3', 'E2', 'E7', 'E9',
            'E1cr2', 'E3cr2', 'E2cr2', 'E7cr2')

g_code <- c(E1 = 'G1', E3 = 'G2', E2 = 'G3', E7 = 'G4', E9 = 'G5',
           E1cr2 = 'G6', E3cr2 = 'G7', E2cr2 = 'G8', E7cr2 = 'G9')

g_labels <- c(E1 = 'G1: Unadjusted',
             E3 = 'G2: Lag-adjusted',
             E2 = 'G3: Exposure-weighted',
             E7 = 'G4: AIC-selected t1/2',
             E9 = 'G5: Paired-difference',
             E1cr2 = 'G6: Unadjusted + CR2',
             E3cr2 = 'G7: Lag-adjusted + CR2',
             E2cr2 = 'G8: Exposure-weighted + CR2',
             E7cr2 = 'G9: AIC-selected t1/2 + CR2')

g_labels_short <- c(E1 = 'G1', E3 = 'G2', E2 = 'G3', E7 = 'G4', E9 = 'G5',
                    E1cr2 = 'G6', E3cr2 = 'G7', E2cr2 = 'G8', E7cr2 = 'G9')

## Referee-report variants (2026-10-27; 36-run-referee-variants.R).
## Added as a separate layer so g_order/g_code/g_labels above, and
## every stored table built from them, are unchanged.
##
##   E7null_cr2 -> G10 -> half-life chosen by AIC on the null model
##                 Sx ~ bm + t + Dbc, refit with bm:Dbc, CR2 (M1);
##                 displayed as G9-null before 2026-10-30, renamed G10
##                 when paper 02 adopted it as the recommended analysis
##   E3fix_cr2  -> G8-fixed -> G8 at a fixed analysis half-life that
##                 need not equal the truth; the half-life used is in
##                 the per-replicate `h` column (M9)
g_order_referee <- c(g_order, 'E7null_cr2', 'E3fix_cr2')

g_code_referee <- c(g_code, E7null_cr2 = 'G10', E3fix_cr2 = 'G8-fixed')

g_labels_referee <- c(
  g_labels,
  E7null_cr2 = 'G10: null-model AIC-selected t1/2 + CR2',
  E3fix_cr2  = 'G8-fixed: Exposure-weighted at a fixed t1/2 + CR2')

g_labels_short_referee <- c(g_labels_short, E7null_cr2 = 'G10',
                            E3fix_cr2 = 'G8-fixed')

g_factor_referee <- function(x) {
  factor(x, levels = g_order_referee,
         labels = unname(g_labels_referee[g_order_referee]))
}

g_factor <- function(x) {
  factor(x, levels = g_order, labels = unname(g_labels[g_order]))
}

spec_factor <- function(x) {
  factor(x, levels = spec_order, labels = unname(spec_labels[spec_order]))
}

spec_colours <- c('Unadjusted'        = '#1f78b4',
                  'Lag-adjusted'      = '#e31a1c',
                  'Exposure-weighted' = '#33a02c')

spec_linetypes <- c('Unadjusted'        = 'dotted',
                    'Lag-adjusted'      = 'longdash',
                    'Exposure-weighted' = 'solid')

spec_shapes <- c('Unadjusted'        = 16,
                 'Lag-adjusted'      = 4,
                 'Exposure-weighted' = 17)

## Paper 02 short list (author decision 2026-11-11; plan in
## analysis/report/02-carryover-sensitivity/revisions/
## short-list-refactor-plan-2026-11-11.md). Paper 02 shows only the
## five rungs of its analysis ladder, labeled by rung number. Keys
## cover both the stored method codes and the G display codes, since
## some stored outputs (the ladder CSVs) already carry G codes. The
## G vectors above are unchanged because papers 01 and 15 use them.
a_order <- c('A0b', 'A1b', 'A2b', 'A3b', 'A4b')

a_code <- c(E0 = 'A0b', E1 = 'A1b', E1cr2 = 'A2b', E2cr2 = 'A3b',
            E7null_cr2 = 'A4b',
            G1 = 'A1b', G6 = 'A2b', G8 = 'A3b', G10 = 'A4b')

a_labels <- c(A0b = 'A0b: starting analysis',
              A1b = 'A1b: binary indicator',
              A2b = 'A2b: binary indicator + CR2',
              A3b = 'A3b: exposure-weighted, true t1/2 + CR2',
              A4b = 'A4b: exposure-weighted, AIC t1/2 + CR2')

## Map stored or G codes to A codes; codes outside the short list
## become NA so callers can filter them out.
to_a <- function(x) unname(a_code[x])

a_factor <- function(x) factor(to_a(x), levels = a_order)
