---
linestretch: 1.2
geometry: 'left=0.5in,right=2in,top=1in,bottom=1in'
---

# The null-rate difference between paper 02's engine and gxn1
*2026-12-16 11:17 PST*

pmsimstats team

## 1. What was compared

Section 3.4.2 of `draft.Rmd` reports a pooled null-rate difference
between the gxn1 rerun of the dropout block and the stored paper 02
rates. The difference is 0.009 (standard error 0.003) without the
baseline row and 0.010 (0.003) with it. The text then says 'We have no
explanation.' This note finds the explanation.

The two runs are the following.

- Stored side (inspected). Script `59-run-a5-baseline.R` regenerated
  the 24 dropout settings of the supplementary study with seeds
  `26102700 + rep`. It wrote `published/a5-baseline/all.rds` on
  2026-12-04 at 500 trials per setting. A4 is `E7null_cr2` and A5 is A4
  with the baseline row. These are A4 and A4b in the draft's labels.
- gxn1 side (inspected). The gxn1 script
  `analysis/scripts/03-missing-paper02-dropout.R` ran the same 24
  settings at 1,500 replicates. Its output is
  `analysis/tables/missing-paper02-dropout-reps1500.csv`. The seed is
  `5900 + cell index`, so the gxn1 cells are independent of each other.
- The draft's numbers (verified). The 12 stored null settings average
  0.0420 (A4) and 0.0397 (A5). The gxn1 settings average 0.0507 and
  0.0500. The differences are 0.0086 and 0.0103. The gxn1 note
  (`docs/missingness-validation-2026-12-08.md`, section 8.5) computed
  the standard error as the root sum of squares of 12 per-setting
  binomial errors. That formula treats the 12 settings as independent.

## 2. Differences between the engines

Each item below was checked for the Hybrid design at half-life 0.5 week,
$\rho = 0.7$ and cross-process correlations 0.2 and 0.2.

- Data-generating law (verified). For all four paths, the means and the
  covariance matrix of `build_sigma_matrix()` in paper 02's engine equal
  those of gxn1's `build(spec_package(...))`. The largest absolute
  differences are $9 \times 10^{-16}$ in the means and $4 \times
  10^{-16}$ in the covariance, at $c_{bm} = 0$ and $c_{bm} = 0.45$. The
  visit times, drug indicators, times since discontinuation and
  expectancies agree. The anchored carryover, the graded link and the
  cross-process structure are therefore the same here.
- Pre-exposure variance (inspected). It does not apply. Every Hybrid
  path starts on drug.
- Path allocation (verified). Both engines give 9, 9, 9, 8 at $N = 35$
  and 18, 18, 17, 17 at $N = 70$.
- Biomarker scale (inspected). Paper 02 centers and scales the biomarker
  and gxn1 does not. The map is affine, so the test of `bm:Dbc` is
  unchanged.
- Drawing (inspected). Paper 02 draws one trial at a time. gxn1 draws
  all replicates of a path at once. Both use the Cholesky factor of the
  positive-variance block. The law is the same and the random streams
  differ.
- Dropout (inspected). Both use the paper 02 hazard
  $h = 1 - (1 - r)^{1/7}$ from the second visit. Under MAR, paper 02
  ranks baseline severity within the trial and gxn1 ranks it against a
  reference population. Neither depends on the biomarker.
- Analysis model (verified). Both fit `Sx ~ bm + t + Dbc + bm:Dbc` with
  `nlme::lme`, a random intercept, `corCAR1(~ t | ptID)` and the `optim`
  optimizer. Both choose the half-life from 0.25, 0.5, 1 and 2 weeks by
  the ML AIC of the model without `bm:Dbc`. Both refit by REML and test
  with CR2 and Satterthwaite degrees of freedom. Neither has a `De` term.
- Non-converged fits (inspected). Both drop them from the denominator.
  gxn1 also stops a fit after 30 seconds. About 0.1 to 0.3 percent of
  fits were lost on either side.
- Software version (inspected). The gxn1 rerun was made on 2026-12-08,
  at commits `3f95d03` and `e2f910b`. The draft names version 0.2.0,
  commit `346a36c`, which came later.
- Seeds (inspected). This is the difference that matters. The stored
  settings share the seed `26102700 + rep`. At one $N$, the six dropout
  settings start from the same draw of complete data. They differ only
  in which visits are removed. The gxn1 settings use distinct seeds.

## 3. Tests

**Test 1: the same trials through both analysis codes (verified).** We
regenerated the 6,000 stored null trials with script 59's seeds. The
local estimates equal the stored estimates exactly (largest difference
0), and every rejection agrees. We then passed each trial to gxn1's
`analysis('a4')` and `analysis('a4b')`. The p values and estimates equal
those of paper 02's code exactly (largest difference 0). On the same
data the two analysis codes are identical. Run time 13 minutes on 10
cores. Script: `02-analysis-swap-p02data.R`.

**Test 2: correlation of the stored settings (verified).** For each
trial index, the A4 rejection indicators of the six dropout settings at
one $N$ have a mean pairwise correlation of 0.71 at $N = 35$ and 0.61 at
$N = 70$. The design effect of the pooled stored rate is 4.3 (A4) and
4.5 (A5). The stored pooled standard error is therefore 0.0054, not
0.0026. With the clustered error the differences are as follows.

| Analysis | Stored | gxn1 | Difference | SE, independent | SE, clustered | z, clustered |
|---|---|---|---|---|---|---|
| A4 | 0.0420 | 0.0507 | 0.0086 | 0.0031 | 0.0056 | 1.54 |
| A5 | 0.0397 | 0.0500 | 0.0103 | 0.0030 | 0.0056 | 1.85 |

The clustered error groups the 12 settings by trial index. Grouping by
trial index and $N$ gives the same values. Script:
`03-stored-clustering.R`.

**Test 3: paper 02's engine with fresh, independent seeds (verified).**
We ran paper 02's own data generation, dropout and analysis code on the
12 null settings, 1,000 trials each, with a different seed for each
setting. The pooled null rate of A4 is 0.0506 (SE 0.0020, 11,988 fits).
The pooled rate of A5 is 0.0477 (SE 0.0019, 11,996 fits). The gxn1 rates
minus these rates are 0.0000 (SE 0.0026) for A4 and 0.0023 (SE 0.0025)
for A5. Per setting, the rates range from 0.037 to 0.059. Run time 17
minutes on 10 cores. Script: `05-p02-fresh-seeds.R`.

The same run measured the realized share of incomplete series in paper
02's engine (verified). Under MCAR it is 0.101, 0.199 and 0.298 at the
nominal 0.1, 0.2 and 0.3, averaged over $N$. Under MAR it is 0.100, 0.201
and 0.292. The MAR shortfall at 0.3 is about 0.008. That is smaller than
the 0.015 found in gxn1, which ranks against a reference population.

All scripts and outputs are in
`/private/tmp/claude-501/s/052649946273/scratchpad/engine-gap/`. That
folder is temporary.

## 4. Explanation

The difference is not an engine difference (verified). The two engines
draw from the same law and apply the same test. On new, independent
draws, paper 02's engine gives the same null rate as gxn1 within 0.003.

The stored null rates are low by chance (inferred from tests 2 and 3).
The 12 stored settings reuse one random stream. They therefore act
like about three independent settings, not twelve. A shortfall of
0.008 to 0.010 in that stream is 1.5 to 1.9 clustered standard errors.
The reported errors of 0.003 assumed independent settings and are about
half the correct size. That made the difference look like 2.8 and 3.5
standard errors. We did not rerun the stored seeds on another
platform. The exact reproduction in test 1 makes a platform effect
unlikely.

The same shared stream also affects the stored power settings at
$N = 70$, where gxn1 was lower by 0.024 on average (inferred, not
tested). Those settings share the stream too, so the pooled comparison
there has the same error.

## 5. What paper 02 should say or rerun

1. Delete 'We have no explanation' and the pooled difference with its
   standard errors. Both rest on the independence assumption.
2. Report the null rates of the dropout settings from a run with a
   distinct seed for each setting. Test 3 gives such a run at 1,000
   trials per setting for A4 and A4b. A rerun of the full dropout block
   (24 settings, A0b to A4b) at 1,000 trials per setting in paper 02's
   engine would take about 1.5 to 2 hours on 10 cores (an estimate
   scaled from test 3, not measured). Use the
   `simrun` host if the draft numbers must come from the stored-run
   pipeline.
3. Wherever the text pools settings that share seeds, state that they
   share seeds and give a clustered standard error. The supplementary
   B grids use the same seed formula, so this applies there too.
4. Replace 'We did not measure the realized fraction in the stored
   settings' with the measured shares above. The MAR shortfall in paper
   02's engine is 0.008 at the nominal 0.3, not 0.6 to 1.5 points.
5. Per decision F10, describe the dropout runs by mechanism only. If an
   engine comparison stays in the supplement, cite test 1 (identical
   analysis output on the same trials) and test 3 (equal null rates on
   independent draws). Name the gxn1 commit actually used, `e2f910b`.

Phrases that may still read as shorthand: 'stored settings' (the
2026-12-04 run of script 59), 'design effect' (variance ratio of the
clustered to the independent error) and 'A4' and 'A5' (A4 and A4b in
the draft's labels).
