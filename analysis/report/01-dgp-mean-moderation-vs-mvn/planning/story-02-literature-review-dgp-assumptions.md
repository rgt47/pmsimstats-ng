---
linestretch: 1.2
geometry: 'left=0.5in,right=2in,top=1in,bottom=1in'
---

# Paper 01 story discussion, part 2: literature review of DGP assumptions
*2026-12-14 17:11 PST*

The central finding is that the literature on simulation methodology
supports the demand for fuller reporting of the data-generating
mechanism (DGM) but says almost nothing about the two specific claims
under test. No source found states that partitioning the response into
latent processes, or building a custom covariance matrix, adds
information. The strongest support is indirect (reporting guidance,
sensitivity of conclusions to covariance choices, pharmacometric
practice). The strongest opposing evidence is also indirect, and it
includes a statement in Hendrickson et al. (2020) that the placebo
trajectory could not be separated into its two components from data.
This review is a bounded, single-reviewer exercise; Section 8 lists
what was not done.

## 1 Scope and method

**Sources of evidence.** Four channels were used.

- The project bibliography, `analysis/report/references.bib` (296
  entries), was scanned by key and inspected for the entries named in
  `draft.Rmd`.
- The Zotero library (zotero-mcp) was queried by keyword and by
  full-text term. The semantic search tool failed (HTTP 401 from the
  embedding service), so only keyword and full-text search were
  available.
- Local full-text PDFs from the library were converted with
  `pdftotext` and read for the passages cited: Morris, White and
  Crowther (2019); Burton et al. (2006); Boulesteix et al. (2020);
  Pawel et al. (2024, preprint-era PDF); Hendrickson et al. (2020).
- Web search (about 17 standard-mode queries, no author
  contact details or identifiers sent) returned summaries, not full
  texts. Web fetch of PubMed Central failed (browser verification
  page); one PLOS ONE page and one arXiv listing returned usable text
  or summaries.

**Queries (topics).** ADEMP and simulation reporting; questionable
research practices in simulation; STRATOS simulation introduction;
simulation-template for preregistration; crossover covariance
misspecification; pharmacometric clinical trial simulation and
placebo or disease-progression models; MMRM covariance and missing
data simulation; survival-time generation; the OCTAVE framework;
carryover identifiability and the two-stage procedure; N-of-1
simulation with autocorrelation and carryover; Senn on variance
components; Hendrickson et al.

**Counts.** About 85 distinct records were screened (titles and
snippets in search results plus bibliography keys inspected). Twenty-one
sources are listed in Section 7. Of these, five were read in full text
for the passages cited (verified), eleven are abstract-only or known
only through a search-tool summary, and five are unverified (named but
not retrieved). The ten studies of the draft were not read in full
text by this review.

**Important limitation.** Search-tool summaries are produced by a
model and are secondary to the papers. Anything marked 'abstract-only'
below should be confirmed against the paper before it is cited.

## 2 Findings by theme

### 2.1 Reporting and design of simulation studies

Morris, White and Crowther (2019) define the data-generating
mechanism as 'how random numbers are used to generate a dataset' and
say it is usual to 'spend more time deciding on data-generating
mechanisms than any other element of ADEMP' (Section 3.2; verified,
local PDF). They distinguish proof-of-concept simulation from
simulation intended to break a method, note that 'unrealistically
extreme' mechanisms can be useful, and raise the questions 'Does the
data-generating mechanism favor certain methods over others? How can
this be checked and justified?' (verified). They list pitfalls,
including 'failing to distinguish between what the simulator can know
and what the estimator can know' and data-generation tricks that
produce 'data [that] are not what was desired' (verified). In their
review of 100 articles, 97 used a parametric DGM; 27 based parameter
values on data and 69 on no data; 91 of 97 gave the parameters used
(verified). This is evidence that parameter provenance, not the
number of parameters, is the commonly missing element.

Burton et al. (2006) state that simulated data 'should have some
resemblance to reality', that 'the rationale for any choices made
regarding the distributions of the data, parameters of any
statistical models and the covariate correlation structure ... should
accompany their specifications', and that generated data 'should be
verified to ensure they resemble what is being simulated' (verified).
In their review of 58 simulation articles in Statistics in Medicine
2004, parameters were based on a real data set in 8, intended to be
typical in 16, and 'had no clear justification' in 34 (verified). This
is the earliest source found that names the correlation structure as
a specification item requiring a rationale and a validity check.

Boulesteix et al. (2020, STRATOS panel) say scenarios should cover
'the range of situations congruent with the expected structure of real
data', may differ in 'the correlation structure of the variables', and
that for a specific application the aim is to 'simulate data sets that
are as similar as possible to the relevant real data set', which
'may necessitate making some plausible assumptions' when data are not
yet collected, as in power calculation (verified, local PDF).

Pawel et al. (2024) list 'not/vaguely defining data-generating
process' (D2) and 'adapting data-generating process to achieve desired
outcomes' (E2) as questionable research practices, and show an
example in which tweaking the DGP changed which method looked
superior (verified, local PDF; passages read were the table and
Section 2 text). This supports the paper's reporting-checklist aim
and also cuts the other way: a richer, more flexible DGP offers more
degrees of freedom.

Siepe et al. (2024, Psychological Methods) adapt ADEMP into a
preregistration template and review 321 psychology-methods articles,
finding incomplete reporting of repetitions, Monte Carlo error, and
code (abstract-only, via search summary). Lee et al. (2026, Statistics
in Medicine) propose OCTAVE for planning clinical trial simulations
and, per the search summary, discuss specification of the DGM for
complex adaptive designs (abstract-only; the DGM section was not
read).

### 2.2 Covariance structure and its misspecification

Wang et al. (2019, PLOS ONE) simulated two- and three-treatment
crossover trials and report that misspecified period, carryover, or
covariance structures 'can induce inflated type I error, declined
power, or biased treatment effect estimates'; in a three-period
unbalanced design, compound symmetry failed to control type I error
when the true structure differed, and when the truth was unstructured,
misspecification cost more than 20% power; they recommend an
unstructured covariance when confidence is low (read via fetched
page text; treated as abstract-level, status abstract-only). This is
direct evidence that covariance choices, on the analysis side, change
conclusions in crossover simulations.

A covariance-selection thesis (GUPEA, authors not recorded) reports
that structured models inflated type I error when the generating
covariance was unstructured and the sample was large (abstract-only,
search summary; not suitable for citation until authorship is
confirmed). Tang (arXiv 1611.00087) is summarized as stating that an
unstructured matrix usually controls type I error and that assuming a
specific structure is hard to justify to regulators (abstract-only).

Hendrickson et al. (2020) note that Chen and Chen's work may be
limited 'by the assumption of compound symmetry and auto-regressive
covariance structure', and that Araujo et al. criticized models
lacking a treatment-by-patient interaction (verified, local PDF). In
their own DGP, the covariance matrix 'was assembled based on a set of
modifiable parameters' (biomarker-response correlation,
autocorrelation over time, and cross-factor correlations), and the
resulting matrix was 'coerced to be positive definite' before use with
`MASS::mvrnorm` (verified). The analysis assumed an unstructured
covariance (verified).

### 2.3 Partitioned latent processes in trial simulation

Hendrickson et al. (2020) generated three factors per time point: a
biologic response to drug (BR), an expectancy-related response (ER),
and a time-varying component unrelated to drug (TR), each with a
Gompertz mean and variance, with carryover applied to BR only
(verified). They state that BR was taken as the prazosin-minus-placebo
trajectory and the placebo trajectory as the sum of TR and ER, and
that 'in the absence of any data to separate the trajectory of the
placebo group into the TR and ER components, the maximum response,
rate and variance of the TR and ER factors were assumed to be equal',
varied only in sensitivity analyses (verified). This is the single
most relevant passage found: it confirms that the partition is
partly an assumption, not a data-supported decomposition, for at
least one component pair.

Pharmacometric sources describe the same decomposition as standard.
Holford (2015, bib key `holford2015`) frames clinical pharmacology as
'disease progression plus drug action' (title verified from the
bibliography; content abstract-only through a search summary
reporting that natural progression, placebo effect, and drug effect
are hard to separate). Wang et al. (2019, CPT: Pharmacometrics & Systems
Pharmacology) address placebo response in quantitative systems
pharmacology models (bibliographic entry verified; content
unverified). Goldenholz et al. (2015, Annals of Neurology) argue,
by simulation on a large data set, that placebo effect has been
confused with natural history in epilepsy (title and DOI verified in
the bibliography; content abstract-only). Later work from the same
group built a synthetic seizure-diary generator for placebo-arm
simulation (abstract-only, search summary).

Senn's treatment of variance components (abstract-only, via search
summaries of a 2015 Statistics in Medicine paper and talks) is
relevant to identifiability by design: in a parallel-group trial the
patient-by-treatment and within-patient components are not
separable; in a standard crossover the patient-by-treatment term is
not identifiable; replicate crossovers identify it. This is a
design-level statement of what can and cannot be partitioned.

### 2.4 Carryover, serial correlation and N-of-1 simulation

Wang and Schork (2019, Healthcare) examined serial correlation and
carryover in crossover-based N-of-1 trials and report that the
influence of serial correlation on power can be substantial and can be
mitigated by design choices (abstract-only). Blackston et al. (2019,
Healthcare) simulated 5,000 trials with three cycles comparing
aggregated N-of-1, parallel, and crossover designs, varying
heterogeneity and error structures (abstract-only). A 2023 BMC
Medical Research Methodology paper (the draft's Gaertner et al.,
bibliography key `gartner2023` and `gaertnerCarryover2023`) is
summarized as using a generator that combines stochastic processes,
time-varying and covariate-dependent effects, and lagged
dependencies, with a causal graph (abstract-only; this suggests a
component-style generator exists outside the Hendrickson line and
should be checked against the claim of novelty in the draft).
Liao et al. (2023, Statistics in Medicine) propose a Bayesian
distributed-lag model with autoregressive errors for N-of-1 carryover
(abstract-only).

On identifiability of carryover, Freeman (1989) is reported to show
that the two-stage procedure for AB/BA trials has minimum coverage far
below nominal, and Senn (2022, Pharmaceutical Statistics) argues it
should not be resurrected (both abstract-only, via search summaries;
neither was retrieved). In an AB/BA design carryover is aliased with
sequence effects, so a DGP that encodes carryover in the mean or in
the covariance cannot be validated against data from that design.

### 2.5 Missing data, dropout, survival and other areas

Hendrickson et al. generated dropout by a censoring filter with a
hazard that is flat plus proportional to the squared change in
symptoms since baseline (verified), so dropout depends on the latent
outcome, a missing-not-at-random mechanism built into the DGP. The
bibliography contains the standard missing-data references (Little and
Rubin 2019; Molenberghs and Kenward 2007; Carpenter and Kenward 2013;
National Research Council 2010; Mallinckrodt et al. 2001, 2003, 2008),
which were not read in this review (unverified here). A search
summary states that pattern-mixture models are under-identified by
construction (Little 1993, 1994; abstract-only, secondhand), which
parallels the identifiability issue for any latent partition.

For survival simulation, Bender, Augustin and Blettner (2005,
Statistics in Medicine) give the standard inversion method for
generating Cox-model event times from exponential, Weibull, or
Gompertz baselines (abstract-only, via search summary). Austin
(2012) extended this to time-varying covariates (abstract-only,
secondhand). These show that, in survival work, the DGM is specified
at the level of the hazard and its covariates, and the reporting
literature treats the choice of baseline family as a DGM element.

No source was found that tests, across designs, how much a
simulation's conclusion changes when the DGM structure (latent
partition, covariance form) is varied while the observed marginal
moments are held fixed. This is the gap the draft claims to fill.

## 3 Arguments for the contention

### 3.1 Sub-claim 1: partitioning into latent processes adds information

**Argument from estimands.** Carryover, expectancy, and natural
history act through different time clocks (time since discontinuation,
expectancy by blinding state, calendar time). Directly simulating
the observed response requires a single mean function that implicitly
fixes how those clocks combine. A partition makes each clock
explicit and lets the designer vary one without touching the others.
The draft's own results (Hybrid design: 33 of 51 points of
treatment-effect bias from carryover, the remainder from the
time-varying contrast) are an example that a direct specification of
the observed mean would not attribute. This argument rests on the
draft's results, not on external literature.

**Argument from design confounding.** In a crossover or hybrid
design the time-varying, placebo and drug contrasts are confounded in
the observed response. The partition lets a simulation ask which
estimator absorbs which component. Pharmacometric practice supports
this as a standard approach: disease progression plus placebo plus
drug action (Holford 2015, title verified, content abstract-only).
Goldenholz et al. (2015) is an example in which separating natural
history from placebo changed the interpretation of data.

**Argument from reporting.** Morris et al. and Burton et al. ask for
the rationale and verification of the DGM. A partitioned DGP supplies
named parameters whose provenance can be stated one by one (for
example, BR from the drug-minus-placebo trajectory), which is more
auditable than a single fitted trajectory.

**Argument from carryover mechanics.** Carryover is a property of the
drug exposure, not of the observed outcome. Applying it to the
drug-response component only (Hendrickson et al.) prevents a
simulation from decaying the placebo and natural-history components
by mistake, which a direct observed-response specification would
have to hard-code.

### 3.2 Sub-claim 2: a custom covariance matrix adds information

**Argument from where the correlation arises.** In the draft's
framework the biomarker moderates the response through its
correlation with the drug-response component. That interaction is
not representable by a stock matrix imposed on the whole response: a
single compound-symmetry or AR(1) structure has no component to
which a biomarker correlation can attach, and a covariance-moderation
architecture has no counterpart. The custom matrix is then the
construct under study, not an implementation detail.

**Argument from known sensitivity.** Wang et al. (2019) show that
the covariance specification changes type I error, power, and bias in
crossover analyses, and Wang and Schork (2019) show the same for
serial correlation in N-of-1 designs (both abstract-only). If the
analysis is sensitive, the DGP's covariance is a driver of the
conclusion and warrants explicit design.

**Argument from validity.** A custom matrix built from several
correlation parameters can be infeasible (not positive definite).
The draft finds that silent repair attenuates the reported
interaction. Hendrickson et al. state the matrix was 'coerced to be
positive definite' (verified). Stock structures are positive
definite by construction, so the custom matrix forces the question
of feasibility to be reported. Burton et al. ask that the generated
data be verified; a feasibility bound is a concrete verification.

## 4 Arguments against the contention

### 4.1 Sub-claim 1: partitioning adds information

**Unidentifiability.** The observed data constrain only the sum of the
components. Hendrickson et al. had to set the TR and ER components
equal because 'no data' separated them (verified). The partition then
encodes the modeler's assumption and does not add information about
the world; it adds degrees of freedom that a simulation can vary
without being checked against data. Senn's variance-component
discussion (abstract-only) is a general statement that the design
determines what is separable.

**Observational equivalence.** Two partitions with the same total
mean and covariance generate the same observed-response distribution
(under a multivariate normal DGP, the sum of components is normal
with the summed mean and covariance). For estimators that use only the
observed response, the simulation result depends only on those
moments. The partition then adds convenience for specifying the
moments, not information for the estimator. This is an inference from
standard properties of the normal distribution, not a cited source,
and holds only for the analysis step, not for censoring rules that
depend on a latent component (see 5.2).

**Complexity and researcher degrees of freedom.** Pawel et al.
(verified) document how adapting the DGP can produce the desired
result; Morris et al. (verified) caution that tricks in data
generation can have unintended side effects. Each additional latent
component adds parameters whose values are rarely estimable. In the
review by Morris et al., 69 of 97 parametric studies based their
parameters on no data (verified), so added structure will often be
filled with unverified values.

**Counterexamples where simple DGPs sufficed.** Chen and Chen (as
described by Hendrickson et al.; verified secondhand) simulated a
mean-level carryover with standard error structures and drew a
conclusion; Hendrickson's own analysis used a model-based test whose
type I error was inflated for single-condition designs when the wrong
model was used (verified, 'data not shown'), which is a statement
about the analysis, not about the DGP. Many methodology simulations
draw valid conclusions about an estimator's properties from a
single-component DGP, since the target is a property of the estimator
given the observed-response moments (Morris et al.'s framing; the
inference is the reviewer's).

**Estimand dependence.** The draft itself shows that the partition
matters for the interaction and for the treatment effect in different
ways. If the partition is needed only for some estimands, the claim
that it 'adds information' is conditional and cannot be stated
generally.

### 4.2 Sub-claim 2: custom covariance adds information

**Unidentifiability and unverifiability.** Cross-component
correlations (for example, 0.2 at the same visit and 0.1 elsewhere in
the draft) and the biomarker-response correlation are rarely
estimable from available trial data. Hendrickson et al. used values
without data support for the TR and ER pair (verified, for variances
and rates). A custom matrix with many unestimated entries is a
choice of unverifiable values, and the simulation conclusion then
depends on them.

**Robust analyses blunt the effect.** The analysis can be made robust
to the working covariance: sandwich or CR2 standard errors, or an
unstructured covariance, which Wang et al. recommend as a safe default
(abstract-only) and Hendrickson et al. used (verified). If the
analysis is robust to the covariance, the DGP covariance matters less
to the conclusion, and the information added is mostly in the
interaction effect size, not in the covariance. This inference is the
reviewer's and depends on the sample size; Kenward-Roger and related
small-sample work (bibliography key `kenward1997small`) was not read.

**Stock structures may be adequate or conservative.** Wang et al.'s
results show misspecification harms analysis, which supports varying
the structure in the DGP, not necessarily building a custom matrix.
A grid over stock structures (CS, AR(1), Toeplitz, unstructured) is
the more common sensitivity design in the sources found, and is
cheaper to report.

**Complexity and feasibility.** The positive-definiteness problem the
draft emphasizes is created by the custom construction. A stock
structure never fails. Whether a failure is evidence that custom
construction adds information, or only that it adds risk, depends on
whether the biomarker moderation is the target; if the estimand is a
mean-level interaction, a mean-moderation DGP achieves it without a
feasibility bound (the draft's own mean-moderation architecture).

**Conditioning equivalence.** The draft (and the project notes) state
that conditional on the biomarker, covariance binding is mean
moderation with a smaller residual variance. If so, the custom matrix
is a different parameterization of a conditional mean shift, and the
information added is in the residual variance and the exposure profile
of the interaction, which should be stated rather than claimed as new
information.

## 5 Other DGP angles to consider

The following list marks literature support (L) or reviewer
suggestion (S). Support is only as strong as the source status in
Section 7.

- **Parameter provenance and calibration (L).** Burton et al. (2006)
  and Morris et al. (2019) both report that many studies base
  parameters on no data (verified); Boulesteix et al. ask that
  scenarios be tied to substantive knowledge (verified). Hendrickson
  et al. fit Gompertz parameters to a parallel-group trial and
  assumed the rest (verified).
- **Estimand defined relative to the DGP (L).** Morris et al. state
  the distinction between what the simulator and the estimator can
  know, and that the truth must be defined in the DGM (verified for
  the pitfall wording; the full estimand section was not read). The
  draft's estimand work (ICH E9(R1) mapping, marked [verify]) is
  consistent with this but was not checked here.
- **Validity checks of the covariance matrix (L, partly).** Burton et
  al. ask that generated data be verified (verified). Specific
  guidance on positive-definiteness checks was not found; this is a
  literature gap and a possible contribution (S).
- **Marginal versus conditional specification (S, with textbook
  support).** The mixed-model and marginal-model literature
  distinguishes subject-specific from population-averaged effects
  (Diggle et al. 2002, bibliography key `diggle2002`; Zeger et al.
  1988, `zeger1988`; unverified here). A DGP built from random
  effects and one built from a marginal covariance can imply
  different estimands for non-linear links; for a Gaussian linear
  model they coincide for the mean.
- **Error distribution (L, partly).** Boulesteix et al. suggest
  alternative distributions and outliers in scenarios (verified).
  Box (1953, 1954; keys `box1953nonnormality`, `box1954i`) is in the
  bibliography but not read here.
- **Missingness and dropout entry (L).** Hendrickson et al. build
  outcome-dependent dropout into the DGP (verified); the missing-data
  texts in the bibliography treat the mechanism as a modeling
  decision with untestable assumptions (unverified). Section 2.5
  notes the under-identification of pattern-mixture models
  (abstract-only).
- **Time scale (S).** Component clocks (calendar time, time on drug,
  time since discontinuation) imply that the AR(1) decay is defined
  on a stated scale; a stock AR(1) on visit index and one on calendar
  weeks are different DGPs. No source found addresses this directly.
- **Randomization and allocation (S, partial support).** The draft
  includes allocation to sequences as a DGP choice. Morris et al.
  (verified for general DGM guidance) do not discuss it. Allocation
  matters for what cancels (the draft's mirror-image sequences).
- **Misspecification robustness (L).** Morris et al. describe
  robustness-to-misspecification simulations as a standard aim
  (verified); Wang et al. (2019) show it for crossover covariances
  (abstract-only). The converse, misspecification of the DGP relative
  to the true process, is rarely studied in the sources found.
- **Reproducibility and reporting (L).** ADEMP (verified), the
  preregistration template of Siepe et al. (abstract-only), Pawel et
  al. (verified), OCTAVE (abstract-only). A DGP reporting checklist
  that is specific to partitioned and covariance-built DGPs was not
  found.
- **Fixed-factor design of the DGM (L).** Morris et al. describe
  factorial and fractional-factorial DGM designs and report that
  none of the 100 reviewed studies used alternatives to full or
  partial factorials (verified). This bears on how the draft varies
  half-life, correlation, and design.
- **Monte Carlo error (L).** Morris et al. and Siepe et al. (the
  latter abstract-only). The draft's comparison of power at
  0.093 to 0.096 versus 0.050 depends on replicate counts; not
  checked.

## 6 Implications for the paper's story

These are options, not a recommendation.

1. **Frame the contribution as reporting and sensitivity, not as
   'added information'.** The reporting literature (verified) supports
   asking authors to state and justify each DGM element. The claim
   that partitioning or custom covariance 'adds information' is not
   supported by any source found, and the Hendrickson passage on TR
   and ER suggests a reviewer could object that part of the partition
   is assumed. A narrower claim is that the partition makes the
   assumption explicit and variable.
2. **State the equivalence conditions.** Where the observed-response
   moments are the same, the partition does not change an
   analysis-only simulation (reviewer inference). Report where it
   does matter: carryover applied to one component, outcome-dependent
   censoring, and biomarker moderation through one component.
3. **Treat the two sub-claims separately in the text.** Sub-claim 2
   has more adjacent evidence (Wang et al.; Wang and Schork;
   Hendrickson on positive-definite coercion) than sub-claim 1.
   Sub-claim 1 has pharmacometric precedent but explicit
   unidentifiability in the source DGP.
4. **Consider a falsification test.** Compare, at matched marginal
   moments, results from the partitioned DGP and a direct
   observed-response DGP. If they agree for an estimand, the partition
   adds nothing for that estimand; if they differ, the difference is
   the quantitative content of the claim. This is a suggestion, not a
   result from any source.
5. **Check the novelty statement.** The draft states that no other
   framework combines mechanism-specific processes, carryover on the
   drug process, and a predictive biomarker. The 2023 BMC paper's
   generator (stochastic processes, lagged dependencies, causal
   graph; abstract-only) and Percha et al.'s stochastic time-series
   model (secondhand via Hendrickson) should be read to see how close
   they come.

## 7 Source table

Status key: V = verified (passage read in full text); A = abstract-only
(search summary, abstract, or fetched page text, not the full paper);
U = unverified (named from memory, bibliography, or secondhand).

| Author, year | Venue | Status | Relevance |
|---|---|---|---|
| Morris, White, Crowther 2019 | Stat Med 38:2074. doi:10.1002/sim.8086 | V (Sec 1, 3.2; local PDF) | ADEMP; DGM pitfalls; review of 100 articles |
| Burton, Altman, Royston, Holder 2006 | Stat Med 25:4279. doi:10.1002/sim.2673 | V (Secs 2, 3; local PDF) | Rationale for correlation structure; review of 58 articles |
| Boulesteix et al. 2020 | BMJ Open 10:e039921. doi:10.1136/bmjopen-2020-039921 | V (DGM section; local PDF) | STRATOS guidance on scenarios |
| Pawel, Kook, Reeve 2024 | Biom J 66. arXiv:2203.13076 | V (table and Sec 2; local PDF) | QRPs, including DGP tweaking |
| Hendrickson et al. 2020 | Front Digit Health 2:13. doi:10.3389/fdgth.2020.00013 | V (Methods; local PDF) | Source DGP; TR and ER assumption; dropout; positive-definite coercion |
| Siepe et al. 2024 | Psychol Methods. doi:10.1037/met0000695 | A | ADEMP-PreReg; review of 321 articles |
| Lee et al. 2026 | Stat Med 45:e70449. doi:10.1002/sim.70449 | A | OCTAVE for trial simulation |
| Wang, Cong, Chen, Zhang, Zhang 2019 | PLOS ONE 14:e0213436. doi:10.1371/journal.pone.0213436 | A (fetched summary) | Covariance and carryover misspecification in crossover |
| Wang, Schork 2019 | Healthcare 7 (PMC6787650) | A | Serial correlation and carryover in N-of-1 power |
| Blackston et al. 2019 | Healthcare 7:137. doi:10.3390/healthcare7040137 | A | Aggregated N-of-1 simulation; in draft's ten |
| Gaertner et al. 2023 | BMC Med Res Methodol 23 (doi:10.1186/s12874-023-02012-5, from URL) | A | Generator with lagged dependencies; in draft's ten |
| Liao et al. 2023 | Stat Med; arXiv:2112.13991 | A | Distributed lag with AR errors; in draft's ten |
| Goldenholz et al. 2015 | Ann Neurol. doi:10.1002/ana.24470 | A (title and DOI from bib) | Placebo versus natural history |
| Holford 2015 | Br J Clin Pharmacol. doi:10.1111/bcp.12170 | A | Disease progression plus drug action |
| Wang, Shen, Heathman, Chan 2019 | CPT Pharmacometrics Syst Pharmacol. doi:10.1002/psp4.12412 | U (bib only) | Placebo response in QSP models |
| Bender, Augustin, Blettner 2005 | Stat Med 24:1713. doi:10.1002/sim.2059 (not verified) | A | Survival-time generation |
| Austin 2012 | Stat Med | U | Time-varying survival simulation |
| Freeman 1989; Senn 2022 | Stat Med; Pharm Stat | A (search summary) | Two-stage procedure; carryover identifiability |
| Senn 2015 (Mastering variation) and talks | Stat Med 35:966 | A | Variance components and design identifiability |
| Chen and Chen 2014; Araujo et al.; Percha et al. 2019 | various | U (described only via Hendrickson text, which was read) | Prior N-of-1 DGPs |
| Little and Rubin 2019; Molenberghs and Kenward 2007; Carpenter and Kenward 2013; NRC 2010; Mallinckrodt 2001, 2003, 2008; Diggle et al. 2002; Zeger et al. 1988; Kenward and Roger 1997 | books and articles in bib | U | Missing data; marginal versus conditional; small-sample inference |

## 8 Gaps and what was not checked

- **The ten studies in the draft were not read.** Statements about
  their carryover form, covariance, and estimands rest on the draft's
  own extraction, on Hendrickson's description of Chen and Chen,
  Araujo and Percha, and on search summaries for Blackston, Gaertner,
  and Liao. The draft's two [verify] claims (carryover never acts
  through the covariance; no validity check of the covariance)
  were not confirmed or refuted. The only relevant observation is that
  Hendrickson et al. did report a positive-definite coercion
  (verified), which is a statement about the matrix, though not a
  validity check in the draft's sense.
- **Draft claim on the estimand framework (E9(R1) mapping)** was not
  checked.
- **Bibliography defect found.** `references.bib` contains two
  different entries with the key `wang2019` (Wang and Schork, Healthcare
  crossover N-of-1 power; Wang, Shen, Heathman, Chan, placebo response
  in QSP). Citations to `@wang2019` in the draft are ambiguous and the
  second entry will shadow or collide in BibTeX; this was verified by
  inspecting the file but not by running a build. The draft attributes
  `@wang2019` to pharmacometric trial simulation; the intended entry
  should be confirmed.
- **No systematic search.** No database (PubMed, OpenAlex, Europe PMC)
  was queried programmatically, and no search was pre-registered or
  screened by a second reviewer. Recall is unknown.
- **Areas not searched in depth:** dose-finding, non-inferiority, and
  treatment-effect heterogeneity simulation practice; adaptive-design
  DGM specification (only the OCTAVE summary); error-distribution and
  non-normality robustness in trial simulation; quantitative studies of
  how DGP choices change simulation conclusions (a gap in the
  literature as far as this search could tell, not proof of absence).
- **Tools that failed.** Zotero semantic search (401); PubMed Central
  fetch (verification page). The Morris PDF in Zotero storage was
  missing; a local copy elsewhere in the library was used.
- **Pharmacometric textbook sources** (for example, on clinical trial
  simulation guidance by regulatory or consortium bodies) were not
  retrieved.
- **Privacy.** No personal details or email were sent in any request.
