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
