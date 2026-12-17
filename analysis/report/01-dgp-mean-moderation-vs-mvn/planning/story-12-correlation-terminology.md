---
linestretch: 1.2
geometry: 'left=0.5in,right=2in,top=1in,bottom=1in'
---

# Paper 01: the settable correlations and variances, and their names
*2026-12-16 08:39 PST*

pmsimstats team

## 1 Purpose and status

This note lists every correlation and every variance that gxn1 lets a user
set, gives the name paper 01 uses for each, and reads the variances in
Senn's terms. The names were adopted on 2026-12-16 in the draft, the
supplement, NOTATION.md, STYLE.md and the lint list (section 5). The facts
about gxn1 were checked by running it (section 6). Section 7 lists the
decisions that remain. They change numbers in the paper or the package, and
none has been applied.

## 2 The settable correlations

The joint vector of the data-generating process holds the biomarker, the
baseline, and every process at every visit. The function `build_general()`
in `gxn1/R/build.R` fills its correlation matrix in four blocks. Table 1
lists what each block links and the name the paper uses for it.

**Table 1.** The settable correlations of gxn1.

| # | What it links | Name | Symbol | gxn1 argument |
|---|---|---|---|---|
| 1 | one process with itself at two visits | serial correlation | $A$; $\rho$ per week or $\rho_{cs}$ | `kernel` (`'ar1'`, `'cs'`, a function); `rho` for all processes or per process in `process_def(rho = )`; `cov_fn` for a full covariance of one process |
| 1a | the share of a process variance that is the same at every visit for a participant | repeatable share | $f$ | the repeatable-share argument of `progression()`, from 0 to 0.9 (Table 1b, V7) |
| 2 | two processes at the same visit | same-visit cross-process correlation | $c_1$ | `c1` |
| 3 | two processes at different visits | lagged cross-process correlation | $c_\times$ and the cross-process form | `cx`; `cross` = `'separable'`, `'decaying'`, `'constant'` or a function |
| 4 | the biomarker and the drug response | biomarker-response correlation | $c_{bm} g_t$ | `links$br`, with strength `c` and profile `rule` |
| 5 | the biomarker and the placebo response or natural course | prognostic correlations | $c_{bm,PB}$, $c_{bm,TV}$ | `links$pb`, `links$tv` in `sigma_spec()`, each with strength `c` and profile `rule`; covariance encoding only (fact d) |
| 6 | the baseline and any other element | none | | not settable |

Rows 1 to 3 together make up the correlation structure of the processes.
Under the separable form they combine as

$$
\mathrm{Cor}(U_{\ell,t}, U_{m,s}) = K_{\ell m} A_{ts},
$$

where $K$ is the cross-process matrix, with 1 on its diagonal and $c_1$ off
it, and $A$ is the serial correlation matrix. The separable form ignores
$c_\times$. The lagged cross-process correlation is then $c_1 A_{ts}$, so
rows 2 and 3 are tied through $A$. Under the decaying form it is
$c_\times A_{ts}$, and under the constant form it is $c_\times$ at every gap.

Four facts about gxn1 bear on the wording of the paper. Each was read in
the source. Facts a), c) and d) were also checked by running gxn1
(section 6).

a) Each process may have its own serial correlation. `process_def()`
accepts its own `rho` and its own `cov_fn`. The kernel type is set once for
all processes. In the examples of the paper every process uses
$\rho = 0.7$, by choice and not by necessity. Section 2.1.4 of the draft
now says so.

b) The cross-process correlations are scalars. One $c_1$ applies to every
pair of processes, so the same-visit correlation of the drug and placebo
responses cannot be set apart from that of any other pair. The lagged
correlation of a pair is $c_\times$, or $c_1$ under the separable form,
times the serial correlation of the process observed first
(`earlier_kernel()`). It differs between pairs only when their serial
correlations differ. A user function for `cross` is called with the
kernel, $c_1$ and $c_\times$ only, and is not told which pair it fills.
Editing the matrix after `build()` would bypass the specification and its
checks, so it is not a setting.

c) The baseline row is left at the identity in `build_general()`, and no
code in `gxn1/R/` sets it. The baseline is therefore independent of the
processes and of the biomarker. NOTATION.md now records that $c_{bm,BL}$
is not settable in gxn1, and the draft no longer lists the baseline among
the prognostic correlations.

d) The prognostic correlations are settable, with three limits. They are
entries of `links` in `sigma_spec()`, for example
`links$tv <- list(c = 0.2, rule = 'constant')`. The rule is `'constant'`,
`'step'`, `'graded'`, `'on_only'`, `'trajectory'`, `'none'` or a function
of the clocks and the mean. First, they are set by hand: `spec_construct()`
has no argument for them, and `spec_package()` refuses the older
package's prognostic parameters with an error. Second, links enter the
matrix only under the covariance or combined encoding. Under the
mean-shift encoding a prognostic link is ignored, and gxn1 has no
prognostic shift of the mean, so a prognostic biomarker cannot be
combined with the mean-shift encoding. Third, `coupling_ceiling()` gives
the feasibility bound for the drug-response link only, with the other
links fixed. There is no bound for a prognostic strength, although the
positive-definiteness check on the full matrix still refuses an
infeasible combination.

### 2.1 The settable variances

Table 1b lists the settings that fix a variance or a standard deviation.
The last column names the source of variation in Senn's terms (section 3):
B between participants, C participant-by-treatment interaction, D within
participants. The standard deviation at a visit is computed in
`build_general()` as the process standard deviation, times $\eta_t$ when
`scale_by_e` is set, times zero before first exposure when
`pre_exposure = 'zero'` and the process runs on the time-on-drug clock.

**Table 1b.** The settable variances of gxn1. Values are those of the
paper.

| # | Setting and value | Argument | Senn's source |
|--|----------------|--------|-----------------|
| V1 | Standard deviation of the drug response, $\sigma_{BR} = 8$ at every visit | `sd` of `br` | C and D, divided by V7 and by the biomarker-response correlation |
| V2 | Standard deviation of the placebo response, $10\eta_t$ | `sd` of `pb` | D, or B through V7 |
| V3 | Standard deviation of the natural course, $\sigma_{TV} = 10$ | `sd` of `tv` | D, or B through V7 |
| V4 | Scaling by expectancy $\eta_t$: placebo response only; 0.5 in blinded segments, 1 in open-label ones | `scale_by_e` | multiplies V2 |
| V5 | Standard deviation of the baseline, $\sigma_{BL} = 18.48$ | `bl` | B |
| V6 | Standard deviation of the biomarker, $\sigma_{bm} = 15.36$ | `bm` | none: not part of the outcome; sets the interaction per biomarker unit |
| V7 | Repeatable share $f$: 0 for every process | repeatable-share argument of `progression()` | moves V1 to V3 from D to C (drug response) or B (others) |
| V8 | Full covariance of one process over its visits: not used | `cov_fn` | overrides V1 to V3 and the serial correlation of that process |
| V9 | Drug-response variance before first exposure: present | `pre_exposure` | with `'zero'`, V1 is zero until first exposure |
| V10 | Mean-shift encoding $\beta_{bm}$: not used (0) | `mean_c` | adds $(\beta_{bm}\sigma_{BR})^2$ of C on drug, all explained by the biomarker. At $\beta_{bm} = 0.25$ the drug-response variance is 68 on drug and 64 off drug |

Arguments: `sd`, `scale_by_e` and `cov_fn` belong to `process_def()`;
`bl`, `bm`, `pre_exposure`, `moderation = 'mean'` and `mean_c` to
`sigma_spec()`. In gxn1 the repeatable-share argument of `progression()`
still carries an older name (section 7, item f).

Three points follow from the table. First, V1 applies at every visit
under the default `pre_exposure = 'full'`, including visits before the
first dose and after the drug is stopped. Second, no setting gives a
process a standard deviation that changes with time other than through
V4, V8 and V9. Third, the correlation encoding (Table 1, row 4) adds no
variance. It moves part of V1 into C by correlating it with the biomarker.
The mean-shift encoding (V10) adds variance instead, 4 on drug at
$\beta_{bm} = 0.25$. The paper says that the two encodings give the same
conditional structure on drug (sections 2.1.6 and 2.2.1). It does not say
that their marginal variances differ (section 7, item h).

## 3 Variance components

### 3.1 Senn's four sources of variation

Senn (2016, *Statistics in Medicine* 35:966-977) divides the variation in a
trial outcome into four sources. A is the variation between treatments,
averaged over patients. B is the variation between patients given the same
treatment. C is the patient-by-treatment interaction, the extent to which
the effect of treatment varies from patient to patient. D is the variation
within patients, from occasion to occasion under the same treatment. He
adds a fifth source for healthcare systems, the variation between
providers.

His central point is that replication at the level of the patient is needed
to identify C. A parallel-group trial identifies A, and B, C and D form its
error. A classical crossover identifies A and B, and C and D form its error.
Only a design that repeats a treatment within a patient, such as a repeated
crossover or a series of N-of-1 trials, separates C from D. He shows the
point with two simulated double crossovers. In one, the two treatment
differences of a patient correlate at 0.9, and there are stable responders.
In the other they correlate at 0.02, and '100% of the patients respond 85%
of the time'. The marginal distributions of the two cases are the same, so a
single crossover cannot tell them apart. He also notes that the
within-patient variance may differ by treatment, for example when
absorption of a drug varies from occasion to occasion. The paper keeps
'participant' where Senn writes 'patient' and cites him for the labels.

### 3.2 The four sources in gxn1

Table 2 maps each source to the parts of the data-generating process that
set it. The settings themselves keep their names. Each process standard
deviation feeds more than one source, so Senn's labels name derived
quantities only.

**Table 2.** Senn's sources of variation and the gxn1 settings that set them.

| Source | Part of the data-generating process | gxn1 settings |
|---|---|---|
| A, between treatments | the drug-response mean, including carryover | Gompertz $m$, $d$, $r$ of $BR$; half-life |
| B, between participants | the baseline; the repeatable share of the placebo and natural-course processes | V5; V7 for `pb` and `tv` |
| C, participant-by-treatment interaction | the part of the drug response that is stable within a participant: the part carried by the biomarker, and the repeatable share of $BR$ | $c_{bm}$ and the profile $g_t$; V7 for `br`; V10 |
| D, within participants | the rest of each process variance, which changes from visit to visit | V1 to V3; the serial correlation |
| Providers or centres | none | not settable |

The serial correlation sets how fast the D part of a process changes. A
serial correlation close to 1 over the length of a trial makes the D part
behave like a B or C part within that trial.

A process with repeatable share $f$ has covariance
$\sigma^2\{f J + (1 - f) I\}$ over its visits, where $J$ is a matrix of ones
and $I$ the identity (`gxn1/R/progression.R`). Its serial correlation is
then compound symmetry with $\rho_{cs} = f$, in place of the kernel, and the
rest of its variance is independent from visit to visit. The share is the
intraclass correlation of the process. A process cannot have both a
repeatable share and an autoregressive remainder through this option. That
needs a user-supplied `cov_fn`.

### 3.3 What the settings of the paper imply

In the examples of the paper, $BR$ has standard deviation 8, a first-order
autoregressive serial correlation of $\rho = 0.7$ per week, and no
repeatable share. The serial correlation of the drug response between two
visits is then $0.7^{|w_t - w_s|}$.

- Within one drug period, visits 2.5 weeks apart correlate at
  $0.7^{2.5} = 0.41$.
- In the Hybrid design, the drug response at week 10, the end of the first
  exposure, and at week 16, the re-exposure, correlate at
  $0.7^6 = 0.118$. Week 4 against week 16 gives 0.014.
- The stable part carried by the biomarker has variance share
  $c_{bm}^2 g_t^2 \le 0.25^2 = 0.0625$ of the drug-response variance, a
  standard deviation of at most $0.25 \times 8 = 2$ outcome units. Of the
  correlation of 0.118 between weeks 10 and 16, the biomarker carries
  $0.25 \times 0.105 = 0.026$, the product of its correlations with the
  drug response at the two visits.

The settings therefore describe almost no stable individual response apart
from the biomarker. In Senn's terms they are close to his second case, in
which every participant responds some of the time, and not to a population
of stable responders. Section 2.1.4 of the draft now states this, with the
numbers above. A repeatable share for $BR$ is how gxn1 represents stable
responders (section 7, item a).

### 3.4 Treatment-specific within-participant variance

The drug-response process adds variance only where it is active when
`pre_exposure = 'zero'`. It then adds none before the first exposure. This
is the heteroscedasticity by treatment that Senn describes, and gxn1
produces it without a separate setting.

Under the default `pre_exposure = 'full'`, a participant who never takes the
drug still carries drug-response variance, with standard deviation 8. In
Senn's terms, a participant-by-treatment component then exists without
treatment, and it enlarges the error of the placebo arm. His framing
supports `'zero'`. The choice would change the parallel-group and AB/BA
results, in Tables 8 and 10 to 12 of the draft, since the placebo arm and
the second AB/BA sequence start off drug. It would not change the Hybrid
results. All four Hybrid paths are on drug at their first visit, week 4
(checked in gxn1).

### 3.5 What each design can identify

Senn's classification applies to the three example designs.

- The parallel-group design identifies A. B, C and D form its error.
- The AB/BA design identifies A and B. C and D form its error.
- The Hybrid design re-exposes each participant at one visit, week 16 or
  20. It can begin to separate C from D, but with one re-exposure visit per
  path the separation is weak.

The estimand table of the draft now names this quantity the
participant-by-treatment interaction variance, citing Senn. Only designs
that repeat the drug can identify it. The AB/BA example now says that the
paired contrast removes B from its error and keeps C and D.

### 3.6 A possible diagnostic

gxn1 could report the implied correlation between a participant's treatment
differences in two separate drug periods. This is the quantity on the axes
of Senn's Figures 2 and 3. With contrast weights $\mathbf a$ for the first
period and $\mathbf b$ for the second, it is

$$
\frac{\mathbf a^\top \Sigma_S \mathbf b}
{\sqrt{(\mathbf a^\top \Sigma_S \mathbf a)(\mathbf b^\top \Sigma_S \mathbf b)}},
$$

from the closed-form moments, in the same way that `observed_correlation()`
gives the observed biomarker-response correlation. It is defined only for
designs with two separate drug periods, such as the Hybrid design and
multi-cycle N-of-1 series. It would show at once whether a specification
describes stable responders. We have not checked whether gxn1 already
computes it (section 7, item c).

## 4 The names adopted

One name is used for each setting in prose, captions and tables.

- **Serial correlation.** The correlation of one process with itself at two
  visits (Table 1, row 1). The kernel is its form: first-order
  autoregressive or compound symmetry. It replaces 'temporal correlation',
  'temporal kernel', 'temporal matrix' and 'within-process structure'.
  'Serial correlation' is the more common term in longitudinal analysis.
- **Repeatable share** (row 1a). The share of a process variance that is
  the same at every visit for a participant and differs between
  participants. It equals the intraclass correlation of the process. The
  name follows Senn's 'repeatable variation'. The earlier name was dropped
  for three reasons. In time-series usage it means slowly decaying
  autocorrelation, the opposite of what the setting does. The draft's
  definition, 'fixed for each participant', could be read as a fixed
  effect. And gxn1 uses the same word for an unrelated argument of
  `missing_process()`.
- **Same-visit cross-process correlation**, $c_1$ (row 2).
- **Lagged cross-process correlation**, $c_\times$ (row 3), and the
  **cross-process form**: separable, decaying or constant. 'Lagged' follows
  time-series usage and is defined once in the terms table.
- **Biomarker-response correlation**, $c_{bm} g_t$ (row 4).
- **Prognostic correlations** (row 5), replacing 'prognostic links'.
- **Correlation structure.** Rows 1 to 3 together. It replaces 'correlation
  between visits', which read literally means row 1 only.
- **Participant-by-treatment interaction variance.** Senn's source C, the
  variance of the individual drug effect. NOTATION.md writes it $\tau^2$.

## 5 Where the names were applied (2026-12-16)

**Draft.**

- Notation table: the rows for $\rho$ and $\rho_{cs}$, for $c_1$ and
  $c_\times$, and for $K$, $A$ and $M$.
- Terms table: rows for serial correlation, cross-process correlation,
  correlation structure and prognostic correlation added. The Process row
  now lists clock, mean, standard deviation, repeatable share and serial
  correlation. The repeatable-share row gives the definition above.
- Abstract, introduction, section 2.1.1 and section 4.1: 'serial
  correlation' and 'correlation structure' in place of the older names. The
  abstract stays at 250 words.
- Section 2.1.3: the repeatable-share paragraph, citing Senn.
- Section 2.1.4: rewritten as three settings, with the per-process $\rho$
  and the scalar $c_1$ and $c_\times$, and a paragraph on Senn's sources of
  variation with the numbers of section 3.3.
- Section 2.1.1: 'the process variances carry the within-participant
  variation, apart from any repeatable share'.
- Section 2.1.6: 'prognostic correlations', without the baseline.
- Section 2.1.8, Table 8 caption, section 3.2 (paragraph heading 'The
  correlation structure') and the heading of section 3.3.3: the new names.
- Estimand table: 'Participant-by-treatment interaction variance', with
  the Senn citation in the sentence before the table. A citation inside the
  raw LaTeX table is not processed.
- AB/BA example: one sentence on the sources of variation that the paired
  contrast keeps.

**Supplement.** The notation table ($\rho_t$); the table of gxn1
capabilities, where the repeatable share also replaces the older name; the
table of simulation-study steps and gxn1 support; the reporting checklist;
and two prose phrases on the same-visit cross-process correlation.

**NOTATION.md.** The correlation symbols renamed to serial and
cross-process correlations, with the per-process $\rho$ and scalar $c_1$
and $c_\times$ noted; prognostic couplings renamed prognostic correlations,
with the baseline finding; $TV_{it}$ marked as the natural-course process in
paper 01 prose; $\tau^2$ tied to Senn's source C.

**STYLE.md.** A 'Paper 01 vocabulary (2026-12-16)' block in section 2. The
definition of the separable form corrected for all papers: the
cross-process correlation is $c_1$ times the serial correlation at every
lag, not a constant. The 'process' row of the terminology map marked as not
applying to paper 01. The other papers keep the map until each is revised.

**Lint list.** `tools/notation-lint.pl` reports 'temporal correlation',
'temporal kernel', 'temporal matrix', 'within-process structure',
'correlation between visits', 'prognostic link' and the older name of the
repeatable share. The last also matches the unrelated argument of
`missing_process()` where other papers name it.

**Checks.** The draft and supplement render through `tools/render.sh`,
have no unresolved references, and lint clean. Pages 5, 13 and 20 of the
draft were inspected.

## 6 Verification in gxn1 (2026-12-16)

We ran `spec_construct('sep', 'cov_gradual', cbm = 0.25, rho = 0.7,
average_matched = FALSE)` in the Hybrid design at a half-life of 0.5 week,
with gxn1 loaded from source. Path 1 has visits at weeks 4, 8, 9, 10, 11,
12, 16 and 20.

- The serial correlation of $BR$ was 0.1176 between weeks 10 and 16,
  equal to $0.7^6$, and 0.0138 between weeks 4 and 16.
- The biomarker-response correlations on path 1 were 0.105, 0.226, 0.240,
  0.250, 0.062, 0.016, 0.105 and 0 at the eight visits.
- The baseline row of the correlation matrix was zero off the diagonal.
- At week 16 the outcome variance was 598.6 with the cross-process
  covariances and 530.6 without them ($341.6 + 100 + 25 + 64$; the placebo
  standard deviation is 5 there, since $\eta_t = 0.5$).
- With a repeatable share of 0.3 for $BR$, set through
  `spec_progression()`, the serial correlation of $BR$ was 0.30 at every
  pair of visits, and the natural-course correlations were unchanged. A
  repeatable share therefore combines with `spec_construct()`.
- With the mean-shift encoding at $\beta_{bm} = 0.25$, the shift was 2
  outcome units per biomarker standard deviation on drug and 0 off drug,
  so the drug-response variance was 68 on drug and 64 off drug.
- With prognostic links of 0.20 to the natural course and 0.15 to the
  placebo response, rule `'constant'`, the biomarker correlations were
  0.20 and 0.15 at all eight visits. The smallest eigenvalue on any path
  was 0.151. The closed-form expected paired interaction estimate moved
  from $-0.080$ to $-0.102$, and its power from 0.138 to 0.196, so the
  prognostic correlations bias the paired estimator. The sign is negative
  because the processes are subtracted from the outcome. The feasibility
  bound for $c_{bm}$ with these links fixed was 0.702. Monte Carlo was not
  run with prognostic links.
- Under the mean-shift encoding a natural-course link left the
  biomarker-natural course correlations at 0.
- All four Hybrid paths are on drug at week 4. The second AB/BA sequence
  is off drug for its first four visits.

## 7 Decisions that remain

a) **A repeatable share for $BR$ in the examples**, so that the paper shows
a population with stable responders as well as the default. This changes
numbers.

b) **`pre_exposure = 'zero'` for the whole paper.** Senn's framing supports
it. It changes the parallel-group and AB/BA results (section 3.4).

c) **The repeatability diagnostic of section 3.6**, as a gxn1 function.

d) **The variance decomposition as a gxn1 function.** It is now a paragraph
in section 2.1.4 of the draft, for one visit of one design.

e) **The missing provider or centre component**, as one sentence in the
limits of the paper.

f) **The gxn1 argument name.** The repeatable share is set by
`progression(persistence = )`, and `missing_process(persistence = )` is an
unrelated logit coefficient. Renaming the first to `repeatable` would match
the paper and remove the clash. It is a package change.

g) **'On/off correlation difference'.** STYLE.md approves it for the
difference between the on-drug and off-drug means of the profile. Using it
would shorten several sentences of the draft.

h) **Marginal variances of the two encodings.** One sentence in section
2.1.6 would say that the mean-shift encoding adds $(\beta_{bm}\sigma_{BR})^2$
of variance on drug and the correlation encoding adds none.

i) **Random effects.** Senn (2014, 'A note regarding random effects',
*Statistics in Medicine* 33:2876-2877) notes two senses of the term. The
repeatable share is the variance share of a random participant effect
within one process. The terms table could say so. The reference is not in
`references.bib`.

j) **Citation for the separable form.** Galecki (1994) is the usual
reference for Kronecker covariance structures with two repeated factors. It
is not in `references.bib`, and the reference has not been verified.

k) **Figure legend.** Script 93 labels the third process 'Natural history'
in the figure of the three designs. The text says 'natural course'.

l) **Prognostic correlations in the paper.** Section 2.1.6 of the draft
says they are set separately. One sentence could add that they act only
under the correlation encoding. A `spec_construct()` argument and a
feasibility bound for them would be package changes.
