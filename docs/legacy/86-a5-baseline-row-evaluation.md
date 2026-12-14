---
geometry: margin=1in
header-includes:
  - \AtBeginDocument{\fvset{fontsize=\footnotesize}}
  - \usepackage{float}
  - \floatplacement{table}{H}
---

# A4b, the Recommended Analysis With the Baseline Row, Across the Scenario Families {.unlisted .unnumbered}
*2026-12-04 20:07 PST*

**Author.** pmsimstats team

**Purpose.** `docs/77` compared A4 with and without the baseline row on
the base grid only. Here we ask the same question in every scenario
family of paper 02. We label A4 plus the baseline row A4b. This note
first called that analysis A5. The label A4b replaced A5 on 2026-12-11,
because paper 02 and `NOTATION.md` use A4b and reserve A5 for A4 plus
the expectancy terms. The file name keeps the old label.

**Status.** Exploratory. Paper 02's text is unchanged.

## Summary

1. A4b gains power in every family (Table 1). The gain is 4 points under
   serial correlation, 7 under misspecified decay, 10 under a patient
   slope, 12 under dropout and 17 on the base grid.
2. No family shows a size difference beyond 2 paired standard errors.
3. The gain rests on a noise-free baseline, so these gains are upper
   bounds. With baseline error equal to the visit error, the gain
   shrinks to roughly a third to a half in families 1, 2 and 4 and is
   lost in family 3 (Section 4).

## 1. Method

**Analyses.** A4 is the stored `E7null_cr2`. The half-life is chosen by
ML-AIC over $\{0.25, 0.5, 1, 2\}$ weeks on the model without the
interaction, the model is refitted by REML, and the interaction is tested
with CR2 standard errors and Satterthwaite degrees of freedom. A4b adds
one outcome row per patient with $Y = BL$, $t = 0$ and $D_b = D_{bc} =
L = t_{sd} = D_e = 0$. The row enters the half-life selection and the
final fit.

**Trials.** Every trial was regenerated with its stored job's seed under
the published parameter set: family 1 (job 27, 30 cells), family 2
(Stage 4 cells and the shape and half-life blocks), family 3
(serial correlation $\rho \in \{0.5, 0.9\}$), family 4 (patient-level
dropout, completely at random or by baseline severity) and family 5
(patient slope). There were 92 cells and 47,000 trials. Family S and the
large-$N$ size cells were not run.

**Guard.** The plain A4 refit must reproduce the stored estimate within
$10^{-4}$ and select the same half-life. It did in 46,996 of 47,000
trials. The four exceptions are $N = 35$ trials in which the AIC choice
flipped between close candidates. They are included in the pooled
numbers.

**Pooling.** Size pools all null cells of a family. Power pools the
family's reference alternative ($c_{bm}$ 0.45 for families 1, 4 and 5,
0.25 for family 2, 0.30 for family 3). Paired differences use the same
trial. Cells within a source share seeds, so the paired SE is that of the
per-replicate means taken over the cells of a (source, replicate) unit.

## 2. Results

| Family | Scenario | Size A4 | Size A4b | Power A4 | Power A4b | Power gain (SE) |
|:--|:--|--:|--:|--:|--:|--:|
| 1 | Base grid | 0.051 | 0.052 | 0.372 | 0.543 | +0.171 (0.008) |
| 2 | Misspecified half-life and shape | 0.055 | 0.048 | 0.222 | 0.291 | +0.068 (0.008) |
| 3 | Serial correlation | 0.044 | 0.044 | 0.434 | 0.475 | +0.041 (0.009) |
| 4 | Patient-level dropout | 0.042 | 0.040 | 0.507 | 0.631 | +0.125 (0.010) |
| 5 | Patient slope | 0.042 | 0.043 | 0.737 | 0.837 | +0.100 (0.011) |

: Table 1. Size and power of A4 and A4b by family. Size pools the null
cells; power pools the reference alternative. The gain is A4b minus A4,
paired, with its SE.

Over the 57 alternative cells, 52 gain more than 2 paired SE and none
lose. Size differences are at most 0.007 in absolute value at the family
level (SE 0.004 to 0.006). Several single null cells fall outside the
0.04 to 0.06 band for both analyses, which is within cell-level Monte
Carlo error. The ratio of mean SE to empirical SD is at least as close to
1 for A4b as for A4 in 9 of 10 family and null groupings.

By the rule set before the run (positive paired power gain and size no
worse), A4b is superior to A4 in every family covered.

## 3. Why the gain is an upper bound

**In words.** The simulation builds each patient's score at each visit
from a personal starting level, $BL_i$, minus three components that vary
from visit to visit: natural drift ($TV$, SD about 10), placebo response
($PB$, SD about $10\eta_t$) and drug response ($BR$, SD about 8). $BL_i$
differs between patients (SD 18.5) and is fixed within a patient:

$$Y_{it} = BL_i - (TV_{it} + PB_{it} + BR_{it}).$$

The baseline row is defined as $Y_{i0} = BL_i$. It hands the model the
quantity it must otherwise estimate, with none of the visit-level noise.
A real baseline is a measurement, $Y_{i0} = BL_i + e_i$, with error
variance $s^2$ that is usually of the same order as at any other visit.

**With numbers.** Take two patients with true levels 50 and 70. Their
visits scatter by 5 to 12 points around those levels. The simulated
baseline row reads 50 and 70 exactly. A real baseline might read 55 and
64.

**As information.** Each visit carries noise with SD of roughly 14 to 16
($\sqrt{10^2 + (10\eta)^2 + 8^2}$). If we ignore the correlation between
visits, which overstates the benefit of averaging, three off-drug visits
estimate a patient's level with error about $14/\sqrt{3} \approx 8$. The
simulated row has error 0. A real row with $s \approx 14$ is worth about
one more ordinary visit.

A precise level helps because the interaction test compares on-drug with
off-drug scores within each patient, and that contrast is only as sharp
as the patient's level is well known. This agrees with `docs/77`, where
the largest gains occur in the designs with the fewest off-drug visits.

**Limits of this picture.** Visits within a patient are correlated (AR(1),
$\rho = 0.7$), so averaging helps less than $1/\sqrt{k}$. The component
SDs are those of `docs/77`, and we treated the components as independent.
Neither figure was computed from the simulation's covariance matrix.

## 4. The noisy-baseline sensitivity run

**Method.** The baseline row's outcome becomes $BL + e$, with
$e = m \, s_{visit} \, z$, where $z \sim N(0,1)$ is drawn once per trial and
shared across levels. Here $s_{visit}$ is the SD of the visit-level
deviations from $BL$ in that trial (mean 16.3), and $m$ is 0.5, 1 or 1.5.
The trials, cells and seeds are those of Section 1 (47,000 trials). For
replicates 1 to 20 of every cell, a refit at $m = 0$ was compared with
the stored A4b. The guard passed (script 61).

| Family | A4 | $m=0$ | $m=0.5$ | $m=1$ | $m=1.5$ |
|:--|--:|--:|--:|--:|--:|
| 1 Base grid | 0.372 | +0.171 | +0.132 | +0.066 | -0.012 |
| 2 Misspecified decay | 0.222 | +0.068 | +0.054 | +0.026 | -0.011 |
| 3 Serial correlation | 0.434 | +0.041 | +0.023 | -0.030 | -0.083 |
| 4 Dropout | 0.507 | +0.125 | +0.109 | +0.060 | -0.001 |
| 5 Patient slope | 0.737 | +0.100 | +0.074 | +0.015 | -0.065 |

: Table 2. Power of A4b minus power of A4, paired, by baseline noise
multiple $m$. The paired SE is 0.008 to 0.013.

**Findings.**

1. A4b gains power in every family at $m = 0.5$.
2. At $m = 1$ A4b still gains in families 1, 2 and 4. The gain in family 5
   is 0.015 (about 1.4 SE). In family 3 A4b loses 0.030 (about 2.7 SE).
3. The gain reaches zero near $m = 1.5$ in families 1, 2 and 4. At
   $m = 1.5$, A4b power is below A4 in 18 of 24 alternative cells of
   family 1.
4. Size differs from A4 by no more than 2 paired SE, except in family 2,
   where A4b is conservative (0.042 at $m = 1$ and 0.039 at $m = 1.5$,
   against 0.055 for A4). The SE-to-SD ratio stays between 0.95 and 1.03.

**Reading.** If the baseline error is about as large as a visit's error
($m = 1$), A4b keeps roughly one third to one half of the noise-free gain
in families 1, 2 and 4, and less in families 3 and 5. The gains in
Table 1 are upper bounds.

**Limits.** The noise is independent, normal and scaled to the visit SD.
Real baseline error may be correlated with later visits or smaller. We
did not take $s$ from published reliability of the outcome measure. The
grid was 0.5, 1 and 1.5 (not 0.25 to 1.5). Half-life selection under
noise was not examined separately. A prognostic biomarker was not
studied.

## 5. Limitations

- Noise-free baseline in Table 1; Section 4 adds independent noise only.
- Predictive-only biomarker in every cell.
- Dropout: the baseline row is kept for every patient with at least one
  visit. Baseline is measured before dropout, but this choice has not
  been reviewed.
- Family S and the large-$N$ size cells were not run.
- Four of 47,000 trials failed the half-life guard (Section 1).

## Reproducibility

- `analysis/scripts/carryover-sensitivity/59-run-a5-baseline.R`
  regenerates the trials and fits A4 and A4b. The run of 2026-12-04 took
  58 minutes on 8 cores.
- `analysis/scripts/carryover-sensitivity/60-a5-summary.R` prints every
  number in this note.
- `61-run-a5-noise.R` and `62-a5-noise-summary.R` run and summarize the
  noisy-baseline sensitivity (Section 4); output in
  `analysis/data/carryover-sensitivity/published/a5-noise/`.
- Output: `analysis/data/carryover-sensitivity/published/a5-baseline/`
  (`all.rds`, `guard.rds`, `meta.rds`, `a5-family.csv`, `a5-cell.csv`).
  The per-trial checkpoints under `trials/` are not tracked.
