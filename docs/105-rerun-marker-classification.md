# Rerun marker classification for M1 to M7
*2026-12-12 09:36 PST*

Author: pmsimstats team. Classification is from the marker text. No
cost has been timed.

## A. Read or edit only

M7 R2, R8, R12. M2 R10. M3 P2. M6 R4. M4 R7, R8. M1 R11, R12.

## B. Cheap runs (minutes)

M3 P5, P6 (done 2026-12-12, below). M2 R2, R11. M4 R2. M5 R3, R4,
R8, R10. M7 R1, R7.

## C. Expensive runs (hours, simrun)

M1 R1 to R10. M2 R3 to R9, R13. M3 P3, P4, P8 to P11. M4 R1, R3, R4,
R5, R9, R10, R11, R13. M5 R2, R5 to R7, R9. M6 R1 to R3, R5 to R10.
M7 R4, R5. Most depend on M1 R1 (port to the base specification). The
paper 10 drivers lack OL, N = 140 and mean moderation.

## D. Blocked

gxn1 release: M5 R1, M6 R1, R12. Container rerun: M2 R12, M3 P12, M4
R12, M5 R11. M7 R3 depends on M7 R4.

## Done

- M2 R1 (one cell): `diagnose-null-type1-cr2.R --bl-row`, Hybrid, N =
  70, 3,000 replicates. A4 size 0.048 (MCSE 0.004) with and without
  the row. Power 0.881 to 0.986. The grid remains open.
- M3 P5, P6: `32-check-cbm-bounds.R` and
  `33-check-cbm-bounds-production.R`. Closed form and eigenvalue
  bisection agree to 1e-15 in 12 cells. The package `buildSigma`
  gives the same bounds (Hybrid 0.480 and 0.518, OL+BDC 0.474 and
  0.508 at half-lives 0 and 0.5). With c_x = 0.1 the Hybrid bound is
  0.492, not paper 13's 0.456 or 0.469. The paper 13 difference is
  not traced.

## Archive location (decided 2026-12-12)

Superseded papers 03 to 17 move to `analysis/report/archive/` in the
repo, with `git mv` so history follows. No paper moves until its
content is absorbed and checked in the matching M-manuscript, because
the new drafts cite papers by number and read some of their stored
results by path. Papers 01 and 02 stay in place.

## Group A progress (2026-12-12)

- M7 R2 done. The driver `12-referee-rerun.R` takes its parameter set
  from `--params`, then `PMSIM_PARAMS`, then `simcore2026`. The stored
  run used `published`. Header comment corrected.
- M7 R12 done. `14-check-mixture-formula.R`, fresh 20,000-participant
  draws: formula 0.335 against draw 0.330 (MCSE about 0.006) at gating
  slope 1.5, and 0.258 against 0.251 at slope 1.
- M7 R8 not resolvable without a rerun. The driver writes `git_sha`
  from `git rev-parse`, and the stored field is empty.
- M2 R10 resolved as not reproducible. The 2 percent difference comes
  from the referee report of 2026-10-28. The stored ratio is 1.0000.
  The optimizer tolerance is a possible cause and is untested.
- Open: M3 P2, M6 R4, M4 R7 and R8, M1 R11 and R12.

- M3 P2 resolved in part. The stored fixture and published cell grids
  (Studies A, B and 2) are identical, including replicate counts. The
  2026-11-03 commit c7ad1b2bd states the fixture default reproduced
  stored results. That claim was not re-run. Study 3 was not rerun.
- M4 R8 resolved by reading: the stored dual-channel summaries carry
  `mcse_power`, and `01-combined-summary-hl02.rds` is the 0.2 week
  panel. The marker was stale.
- Not group A after all: M1 R11 and R12 depend on the code changes of
  M1 R1 to R3. M4 R7 is a derivation, not a read. M6 R4 needs gxn1
  preset knowledge. All three stay open.

## Group B progress (2026-12-12)

- M2 R11 done. Output of `check-null-architecture-equivalence.R` stored in
  `analysis/data/carryover-sensitivity/architecture-equivalence/`. At
  c_bm = 0 the CO and Hybrid correlation matrices and data are identical
  at half-lives 0 and 1. At c_bm = 0.45 they differ.
- M4 R2 partly done. The same output backs the null-cell statement.
  OL+BDC and null rejection rates of both encodings remain open.
- M2 R2 partly done. `diagnose-kappa-analytic.R --bl-row` (new flag) gives
  the population kappa with the row. Refined process, Hybrid, half-life
  1, simcore2026 set, M3 working covariance, E2: expectancy mean 1.058
  without and 1.023 with the row, free visit mean 1.008 and 1.020. The
  no-row run reproduces the stored file to 6e-9. Other designs,
  half-lives and the published set remain open.
- Reclassified as not cheap: M5 R3, R4, R8 and R10 need gxn1 and the
  paper 02 driver, and the 500-replicate output of R10 was not kept.
  M7 R1 and R7 need hlme fits. All stay open.
