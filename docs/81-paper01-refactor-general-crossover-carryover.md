# Refactoring paper 01 into a general treatment of simulation studies for crossover designs with carryover
*2026-12-03 11:47 PST*

Author: pmsimstats team. Status: working draft for discussion. Nothing
in `analysis/report/01-dgp-mean-moderation-vs-mvn/report.Rmd` has been
changed; the pre-refactor text is archived at
`analysis/report/01-dgp-mean-moderation-vs-mvn/archive/
report-2026-12-03-pre-refactor.Rmd` (3,097 lines).

Revision 2 (2026-12-03 11:49 PST): the estimand is now a selectable
element of the framework, not fixed to the biomarker interaction
(Sections 3, 5, 6A, 7, 9 and 10 changed).

Revision 39 (2026-12-04): Section 6N records a diagnosis of why the stored `04` output does not reproduce exactly: the difference is in the simulated data, not the script version or the analysis; the likely cause (LAPACK-dependent eigendecomposition in `MASS::mvrnorm`) was not tested.

Revision 38 (2026-12-04): the Statistics in Medicine author guidelines were pasted by the user and are summarized in `docs/82` section 0. No length limit is stated for research articles; abstract at most 250 words (draft: 250 with labels, 246 without), short title at most 70 characters, at most six keywords; Free Format submission, so the NJD template is optional; the AI-use, data and code, sponsor, ORCID and data accessibility requirements are not yet met in the draft. `docs/82` (page-length evidence) and its scripts and data are written but not committed.

Revision 37 (2026-12-04): five figures added to `report.Rmd`, all drawn by `analysis/scripts/quick-sim/carryover-closed-form/43-paper01-figures.R` into `analysis/figures/paper01/`. Figure 1 (section 4.2): interaction power and bias against half-life, three designs, three encodings, with Monte Carlo points. Figure 2 (4.2): the Figure 4B layout of Hendrickson et al., panels A published code, B published code with decaying correlation (stored `fig4b-graded` run, analysis A0), C extended process with analysis A4 (stored `g10-planning` run); 250 replicates per cell; panel C differs from B in correlation structure, carryover rule, and analysis, so it is not a controlled comparison; the N = 35 version is saved but not in the paper. Figure 3 (4.3): treatment-effect bias split into carryover, natural-history, and placebo parts (sum checked to 1e-6). Figure 4 (5.3): N for 80% power against half-life. Figure 5 (5.3): new closed-form power grid by N (30 to 400), half-life, c_bm (0.10 to 0.25), and encoding, compound symmetry, Hybrid; it reproduces the stored N = 70 power to 4e-16 and is written to `matrix-cells/int-power-grid-n-halflife.csv`. Not done: a heatmap for the treatment effect, a separable-correlation version of Figure 5, and a Monte Carlo check of Figure 5 off N = 70. The paper renders at 45 pages.

Revision 36 (2026-12-04): duplication between section 1.1 and the introduction cut in `report.Rmd`: 1.1 now keeps only the errors, estimands, and detailed conclusions; the forms list points to Table 7 (section 2.8); the ADEMP sentence, already in 3.1, was dropped. About 150 words removed (12,432 to 12,281 by a pandoc word count). Appendices A and B keep the earlier text.

Revision 35 (2026-12-04): section 3.7 (estimators and closed forms, with derivations) added to the main text; derivation of the feasibility bound added to 2.5, monotonicity to 4.2, decomposition to 4.3; new check script `42-check-moment-formulas.R`.

Revision 34 (2026-12-04): section 2.8 drafted (Appendix K): Hendrickson's process and the ten reviewed studies as special cases, with the level of support for each; section 7.4 shortened.

Revision 33 (2026-12-04): abstract drafted (Appendix J); banner of the assembled draft updated.

Revision 32 (2026-12-04): introduction and section 2 now list seven choices; roadmap updated; section 7 drafted (Appendix I). Correction: the sentence in section 5.3 saying the design ranking depends on the correlation structure was wrong (the ranking is the same, the gap differs); fixed in `report.Rmd` and Appendices B, C and G.

Revision 31 (2026-12-04): section 6 (reporting checklist) drafted in `report.Rmd` and Appendix H.

Revision 30 (2026-12-04): section 5 (worked illustration) drafted in `report.Rmd` and Appendix G; new script `41-worked-illustration-planning.R` (closed-form N for 80% power).

Revision 29 (2026-12-04): section 4 (failure modes) drafted in `report.Rmd` and Appendix F; sources and gaps in the notes after it.

Revision 28 (2026-12-04): Section 6N, half-life 1 week rerun with 4,000
replicates (`40-old01-comparison.R --items 3`): constant rule 0.085 and
decaying rule 0.467 agree with the old table (z -0.7 and 0.2); the two
borderline 500-replicate cells were Monte Carlo tails.

Revision 27 (2026-12-03): Monte Carlo comparison with the old paper 01
(Section 6N, `40-old01-comparison.R`): 62 feasible cells of the `04` grid
and the Table 'patch' cells agree within Monte Carlo error; exact
reproduction of the stored `04` output fails on this host for `04` itself.

Revision 26 (2026-12-03): paper 02's A4 fitting code run on builder data
(Section 6M, `39-check-paper02-fit-on-builder-data.R`): 24 runs agree
with the core's own generator under a common seed.

Revision 25 (2026-12-03): builder checked against paper 02's own generator
(Section 6L, `38-check-builder-vs-paper02-core.R`): 120 cells agree to
rounding; negative controls detect the wrong cross-factor constant and
decay form.

Revision 24 (2026-12-03): two estimands (TE and INT), one definition each,
both on the drug effect during exposure (Section 6J rewritten; 'primary'
and 'secondary' dropped). INT target -0.1302 in all cells; the original
constant rule is now bias (50, 75, 100 percent), not a change of truth.
Appendix D 3.3 and 3.4 and the introduction revised; `37-int-on-drug-target.R`.

Revision 23 (2026-12-03): decay functions, distributed lag, state model and
Wiener drift added to the builder (Section 6K, `36-check-extended-forms.R`);
Appendix E shortened to the three remaining limits.

Revision 22 (2026-12-03): section 7 draft (carryover forms not covered, as
future work) added as Appendix E; the special-case check saved as
`35-check-special-cases.R`.

Revision 21 (2026-12-03): treatment-effect estimand settled in a proposal
(Section 6J): primary target net of carryover, secondary target the
on-minus-off contrast. Awaiting confirmation. Section 6H rounding
corrected (-0.89, not -0.90, D1 at 2 weeks).

Revision 20 (2026-12-03): section 3 (the estimand) drafted as Appendix D.
Finding used there: the true value of the E9 interaction slope depends on
the DGP rule (0.000 in the Hybrid design under the constant rule).

Revision 19 (2026-12-03): the citation keys of Appendices A to C added to
`references.bib` (ten entries; fields from Zotero, DOIs checked against
Crossref). Open points are listed under 'Citation keys' at the end.

Revision 18 (2026-12-03): section 2 (the framework) drafted as Appendix
C, with the largest feasible correlation recomputed for the Hybrid design.

Revision 17 (2026-12-03): introduction drafted as Appendix B. Section
6H clarified: the 51 percent treatment-effect bias in D3 is total bias, of
which carryover is 33 points.

Revision 16 (2026-12-03): the package options added to the builder
(unequal rho by process, links to PB, TV and BL, other BR families,
combined moderation, reduced components, lambda_cor, draw-time shifts)
and checked against the package (Section 6I).

Revision 15 (2026-12-03): general correlation-matrix builder specified
and prototyped (Section 6I); it reproduces `build()` of `04` exactly in
288 cells and the stored ceilings in 60 rows. Drivers `01` and `30`
switched to it and rerun; closed-form and `30` outputs unchanged.

Revision 14 (2026-12-03): all six cells run (Section 6H). Interaction
predictions held; the 2-cycle compounding prediction did not. A first
TE power formula was wrong and was corrected.

Revision 13 (2026-12-03): usability of the closed form across the
matrix assessed (Section 6G).

Revision 12 (2026-12-03): design-by-estimand matrix (three designs,
two estimands) added as Section 6F. The two-cycle design D2 and the
whole treatment-effect column are new work.

Revision 11 (2026-12-03): the constant-versus-decaying correlation
result checked (Section 6E). It holds for Hybrid under E9; 'equals the
test size' is E9 only, and 'any carryover' fails for the crossover design.

Revision 10 (2026-12-03): Ramesh 2026 and Araujo et al. 2016 read; four
records still unread (access blocked). Variance-component estimand
added to the list of gaps.

Revision 9 (2026-12-03): pharmacometric records and paper 03 read;
results added to Section 6D. Additive partition has explicit precedent
(Wang 2019); paper 03's summary is superseded by its manuscript.

Revision 8 (2026-12-03): systematic novelty search (OpenAlex and Europe
PMC, boolean queries, citation chaining) added to Section 6D, with its
limits. The partition idea has precedent in pharmacometric trial
simulation; the claim that survives is the specific combination.

Revision 7 (2026-12-03): targeted novelty search results added to
Section 6D. Concept of the partition found to predate Hendrickson et al.
in the placebo-response literature; no precedent found for it as a
simulation framework for design evaluation (screening search only).

Revision 6 (2026-12-03): Section 6D added. The framing now credits the
partition and simulation workflow to Hendrickson et al. and emphasizes
what the framework lets a crossover evaluation do, with novelty
relative to the literature explicitly left unestablished.

Revision 5 (2026-12-03): Section 6C added, on treatment effect
partitioning into the three latent processes and what it lets a
simulation refine.

Revision 4 (2026-12-03): Percha et al. 2019 and Liao et al. 2023 added
to Section 6B (ten papers). Two earlier statements corrected: the count
of carryover forms (it summed to nine for eight papers) and the claim
that no study had a correlation estimand (Liao et al. estimate AR
coefficients). Appendix A redrafted to match.

Revision 3 (2026-12-03): Section 6B added, a literature overview of
ten simulation studies and its Zotero record problems.

Evidence labels used below: **inspected** (read in the source),
**inferred** (follows from the surrounding material), **unverified**
(not checked), **open** (a decision not yet made).

## 1. Purpose of this document

A referee-style critique holds that a paper refining the data-
generating process (DGP) for Hendrickson's Hybrid design is too niche
for *Statistics in Medicine*. The proposal is to recast paper 01 as a
general discussion of the issues that arise when simulation studies
are run for any crossover-type design in which drug carryover is
anticipated. This document records the argument for the change, the
proposed thesis and structure, what the existing material can and
cannot support, and the decisions still needed. It is meant to be
revised until the open items in Section 9 are closed.

## 2. Diagnosis of the current paper

**Inspected.**

- The title, abstract and Aims are organized around one DGP and one
  design: the paper builds a 'recommended DGP' in seven stages and
  uses the Hybrid design as the primary case.
- The Aims are to judge each DGP element against three requirements
  (valid joint distribution, interaction that survives carryover,
  flexibility for stress conditions), derive closed forms, and collect
  the choices into a recommended DGP with planning sample sizes.
- A full section compares the recommended DGP with Hendrickson et al.'s
  code. The abstract concedes that the DGP's parameter values are not
  calibrated, so the paper is 'a step toward' an optimal DGP.
- The biomarker is assumed predictive only; the prognostic case is
  delegated to a companion paper.

**Inferred.** The niche reading is fair as to framing. The paper's
questions (how does carryover enter the dependence structure, what
bounds a feasible effect, what does silent repair do) are not specific
to Hybrid, but the paper does not present them as general, and every
simulation result is for Hybrid or its closest comparators.

**Unverified.** Whether the length (3,097 lines including appendices)
and the single-design evidence base would be acceptable to the journal
even after reframing. Journal scope and length limits were not checked
for this document.

## 3. Proposed thesis

In a crossover or withdrawal-type design with anticipated carryover,
the DGP, not the analysis model, determines what a simulation can
show. Several common DGP choices remove or distort the very effect
under study, without any warning from the software. The paper
catalogs the decisions every such simulation makes, shows with closed-
form results and Monte Carlo checks how each choice changes feasibility
or power, and states what a simulation report should disclose.

The contribution is therefore a framework plus quantified failure
modes plus a reporting standard. It is not a new design or a new test.

**Estimand as a selectable element (revision 2).** The framework
treats the estimand as a choice made before the DGP is specified, from
a menu that includes at least the treatment effect, the biomarker-by-
treatment interaction, the carryover parameters, and the correlation
parameters (within-person serial correlation, the biomarker-response
correlation, the intraclass correlation). The central claim becomes
two-sided: the DGP element that is a nuisance for one estimand can be
the target of another, and a DGP choice that is harmless for one
estimand can invalidate another. The paper's core exhibit is therefore
a matrix of DGP decisions against estimands (Section 6A), not a
single power curve.

This is a stronger and more general contribution than the interaction-
only version, but it changes what 'performance' means (Section 6A) and
it exceeds the evidence now in hand (Section 7, item 2).

## 4. Intended reader and venue fit

**Reader.** A statistician who plans a crossover, N-of-1, withdrawal
or hybrid trial by simulation and must decide how carryover enters the
generating model.

**Venue.** *Statistics in Medicine* is the stated target. The journal's
current scope statements, article types and length limits are
**unverified** and should be checked before the outline is frozen.
The critique that triggered this work implies the venue values
methodological generality; a tutorial-only paper would likely be weaker
than one that includes new closed-form or simulation results.

## 5. Proposed structure

| New section | Content | Source in report.Rmd |
|---|---|---|
| 1. Introduction | Simulation as the planning tool for crossover designs with carryover; lack of guidance on DGP choice | Background (trimmed) |
| 2. A framework of DGP decisions | The response model (one outcome process or a partition into drug, placebo-belief and natural-history processes, Section 6C); where carryover enters (mean, effect, dependence), decay rule, serial correlation, feasibility, handling of invalid matrices, allocation, dropout | Requirements; Methods |
| 2a. Choosing the estimand | Menu of estimands (treatment effect, interaction, carryover parameters, correlation parameters); attributes of each; performance measure that fits each | Estimands (Methods); docs/76 |
| 3. Failure modes with demonstrations | One subsection per pitfall, each with a short derivation and a numeric check, and each tagged by the estimands it affects (Section 6A) | Results Stages 1 to 6; Appendix A |
| 4. Worked illustration | One design as an example of the framework | Stage 7; planning section |
| 5. Reporting checklist | What a crossover simulation report must state | New; from Recommendations |
| 6. Discussion | Limits, calibration, extension to other designs | Discussion; Limitations |

## 6. Candidate failure modes and their current evidence

Each row states what the existing paper supports. Evidence status
refers to this document's reading of the abstract and section headings
only; the numbers have **not** been re-verified against the drivers in
this session.

| Failure mode | Claim in current paper | Source | Status |
|---|---|---|---|
| Constant biomarker-response correlation after first exposure | Power falls nearly to the test size under any carryover; decaying it at the half-life restores power at 0.1 to 0.2 week | Abstract; Stage 2; A.3 | Checked 2026-12-03 against stored output and an independent recomputation (Section 6E); holds with design and analysis qualifications; drivers not re-run |
| Serial correlation bounds the feasible effect | Bound 0.256 under compound symmetry, 0.474 under separable AR(1) at rho 0.7, 0.34 at rho 0.9 | Abstract; Stages 1, 4; A.4 | Reported in abstract; not re-run |
| Silent repair of non-positive-definite matrices | Two paper 02 jobs reported an attenuated interaction as a power loss | Stage 1; B.2; project CLAUDE.md | Described in project notes; not re-checked |
| Compounding versus anchored decay of the carryover mean | Published code compounds the decay; anchored form is the default in the drivers | Stage 3; B.3 | Described in project notes; not re-checked |
| Analysis model's drug indicator ignores carryover | Exposure-decayed indicator is used in the analysis | B.4 | Described only; evidence not examined |

Two entries need care. The 'silent repair' item rests partly on
paper 02 job results, so it must be cited to a live source and not to
project notes. The 'any carryover' wording in the first row should be
checked against the Stage 2 tables before it is generalized.

## 6A. The estimand dimension (revision 2)

**Menu of estimands (proposed; open to revision).**

- Treatment effect: on-drug versus off-drug contrast, with a choice of
  target (current-period effect, period-averaged effect, effect net of
  carryover).
- Biomarker-by-treatment interaction.
- Carryover parameters: the carryover half-life, or a carryover effect
  at a stated washout length.
- Correlation parameters: serial correlation (rho), the biomarker-
  response correlation, the intraclass correlation, and the between-
  person variance of the treatment effect.

**Why this changes the argument.** In the current paper the correlation
structure is a DGP input that decides whether the interaction is
detectable. Under a correlation estimand the same structure is the
target, and the question becomes whether the analysis recovers it.
Treating the estimand as selectable lets one framework say which DGP
choices are nuisance, which are target, and which are identified at all
under a given design. The last point matters: the paper's own CSP 563
reanalysis already notes that some parameters cannot be identified from
a parallel-group trial.

**Performance measures depend on the estimand.** Power and size fit a
test of a treatment effect or interaction. Bias, coverage and RMSE fit
estimation of a half-life or a correlation. The paper already cites the
simulation-study reporting structure of Morris et al. (2019); the
framework can be organized as aims, DGP, estimand, methods and
performance measures, with the estimand as an explicit, varied element.

**Estimand attributes.** For the treatment effect, the attributes that
the E9(R1) estimand framework names (population, treatment, variable,
handling of intercurrent events, summary measure) map naturally onto
carryover and dropout. This mapping is **inferred**, and the E9(R1)
wording and its fit to crossover designs have not been checked against
the guidance text in this session.

**Draft matrix (to be filled and verified; entries are hypotheses
unless marked).**

| DGP decision | Treatment effect | Interaction | Carryover parameter | Correlation parameter |
|---|---|---|---|---|
| Biomarker-response correlation constant vs decaying after exposure | Not affected (**inferred**) | Power falls toward test size if constant (reported) | Unknown | Is the target (definition changes) |
| Serial correlation structure (CS vs AR(1)) | Affects variance of the estimate | Bounds the feasible effect (reported) | Unknown | Is the target |
| Silent repair of non-PD matrices | Unknown | Attenuates the effect (reported) | Unknown | Biases the target (**inferred**) |
| Compounding vs anchored carryover on the mean | Changes the true estimand under carryover (**inferred**) | Unknown | Changes the target | Unknown |
| Analysis drug indicator ignores carryover | Bias, inflated type I error or lost coverage under carryover (Blackston, Shi and Ye, Gärtner, Cruz; **extracted**, Section 6B) | Unknown | Not estimable if omitted (**inferred**); mixed-model estimates of the carryover parameter had negligible bias in one study (Sturdevant and Lumley; **extracted**) | Unknown |

'Unknown' means no result in the current paper addresses the cell. The
number of unknown cells is the amount of new work the generalization
requires.

## 6B. How simulation studies of crossover designs with carryover have been done (revisions 3 and 4)

**Basis and limits.** Ten papers: eight from the author's Zotero
library (`nof1` and `pmsimstats-ng` collections) and two (Percha et
al.; Liao et al.) from open-access web copies. They are a convenience
sample, not a systematic search. Nine were extracted by delegated
readers of the full text, with a verbatim quote required per field and
'NOT STATED' where the paper is silent; Carrozzo et al. was read
directly. The extractions were **not independently checked** against
the papers. Statements below are therefore 'extracted', not
'verified'. Ten papers do not support a claim about the literature as
a whole; the wording in a manuscript should be 'among the studies we
examined'.

| Paper | Design | Carryover form | Correlation in DGP | Estimand | Measures (replicates) | DGP validity check |
|---|---|---|---|---|---|---|
| Chen and Chen 2014, PLOS ONE | 3 or 4 cycle N-of-1 | Fixed 0% or 20% of previous period effect, in the mean | CS (0, 0.5, 0.8); AR(1) (0.5, 0.8) | Treatment effect difference | Type I error, power, bias, MSE, percent error (3000) | Not stated |
| Blackston et al. 2019, Healthcare | Aggregated N-of-1, crossover, parallel | Fixed additive shift 0.05, 0.10, 0.15 after new therapy, no decay | Random intercept, independent errors (inferred) | Treatment effect | Power, type I error, sample size (5000) | Not stated |
| Carrozzo et al. 2025, Biom J | Parallel, 2-period crossover, 3-cycle N-of-1 | Fixed 10% of treatment effect, in the mean | Independent errors | Treatment effect | Type I error, power (5000) | Not stated |
| Gärtner et al. 2023, BMC MRM | Aggregated N-of-1 (ABBA, ABAB) | Exponential wash-in and wash-out, two settings only | Not parametrized (baseline drift plus noise) | Treatment effect difference | Bias, spread of estimates (100 per cell) | Not stated |
| Sturdevant and Lumley 2021, CCTC | Parallel group with open-label treatment | Linear decay over 0 to 2 years, in the mean | Independent errors | Carryover parameter; risk ratio | Bias; test-rejection proxy for coverage (100 to 400) | Not stated |
| Cruz, Mylona and Melo (SiM) | 2-period AB/BA, repeated measures | Smooth time-varying functions of within-period time, in the mean | Independent errors (exchangeable working) | Treatment effect; carryover functions | Mean estimate, coverage, RMSE (500) | Not stated |
| Shi and Ye 2024, Biometrics | 2-period crossover, parallel comparison | Constant behavioral carryover lambda, in the mean | ICC only (0.3 to 0.7) | Average treatment effect, bias from carryover | Type I error, power, relative sample size (theory plus 2000 to 10000) | Not stated |
| Grenet et al. 2020, BCPT | 2-period crossover, parallel | Assumed absent (analytic) | CS with ICC | Biomarker-by-treatment interaction | Variance, approximate power (analytic) | Not stated |
| Percha et al. 2019, JMIR | Blocks of randomized periods, 1 to 6 blocks, varied sampling frequency | Exponential wash-in and wash-out toward a target, time constants fixed per setting (for example 6.0 and 2.0 days in, 3.0 and 10.0 out), in the mean | Wiener-process baseline drift plus process and observation noise; AR(1) not stated | Treatment effect (E2 minus E1) | Power, effect estimate and its deviation from truth (50 trials per setting) | Not stated; parameter plausibility discussed |
| Liao et al. 2023 (arXiv v1 read), Stat Med | Single-person N-of-1, 120 daily measurements, two sequences | Lagged effects over 7 lags in the mean; five coefficient shapes, one geometric (5, 2.5, 1.25, ...) | AR errors, phi = 0.5 or 0.2, sigma = 10 or 20 | Immediate effect, total carryover, lag coefficients and AR coefficients | Bias, RMSE (100 trials) | Not stated for the DGP; stationarity enforced in the prior |

**Patterns in these ten (extracted).** A count in the first version of
this section was wrong (it listed nine forms for eight papers); the
counts below sum to ten.

- Carryover is a term in the mean in every study that states where it
  enters (all ten). None builds it into the dependence structure, the
  element on which paper 01's result about the decaying
  biomarker-response correlation depends.
- No study sweeps a half-life or decay rate over a grid. Forms are a
  fixed fraction or shift (three: Chen and Chen, Blackston, Carrozzo),
  a constant (Shi and Ye), a linear decay over a stated period
  (Sturdevant and Lumley), an exponential at fixed settings (Gärtner,
  Percha), lagged coefficients of which one curve is geometric (Liao),
  a smooth function of time (Cruz), or absent (Grenet). Sturdevant and
  Lumley vary the carryover length, and Liao varies the curve shape,
  but neither varies a rate.
- Serial correlation in the DGP: AR errors in two (Chen and Chen;
  Liao), compound symmetry or an ICC in three (Chen and Chen, Shi and
  Ye, Grenet), a Wiener-process drift with noise in one (Percha), and
  independent errors in four (Carrozzo, Sturdevant and Lumley, Cruz,
  Blackston by inference); Gärtner does not parametrize it.
- The treatment effect is an estimand in seven of the ten. The
  carryover parameter or functions are an estimand in three
  (Sturdevant and Lumley, Cruz et al., Liao et al.), the
  biomarker-by-treatment interaction in one (Grenet et al., analytic),
  and a correlation parameter (the AR coefficients) in one (Liao et
  al.). This corrects an earlier statement that no study had a
  correlation estimand. Liao et al. is a Bayesian single-person
  analysis method paper, so it is a weaker precedent for a
  frequentist design-stage framework.
- No study states a check that its DGP is valid (positive definite or
  feasible). Shi and Ye assume a covariate covariance is positive
  definite, and Liao et al. enforce stationarity in the prior of the
  analysis model; neither is a check on the simulated data. Percha et
  al. discuss the difficulty of choosing plausible parameters.

**Findings about carryover disagree, which is itself a result.**

- Chen and Chen: 20% carryover 'has a little influence'; the authors
  conclude carryover is usually ignored.
- Blackston et al.: carryover of 0.15 gave type I error of 25 to 27%
  for N-of-1 and 15 to 17% for crossover.
- Carrozzo et al.: type I error stayed near 0.05 and crossover power
  fell (about 0.70 to 0.65 at n = 100).
- Shi and Ye: type I error of a one-sided test is controlled when
  lambda0 + lambda1 >= 0 and the power falls; it is inflated otherwise.
- Percha et al.: adding more than four blocks increased the effect of
  wash-in and carryover on the estimate; the authors list the
  difficulty of identifying reasonable simulation parameters as a
  limitation of the approach.

**Inferred, not tested here.** The sign and direction of the carryover
relative to the treatment effect, the sidedness of the test, and
whether the analysis adjusts for carryover may reconcile these results.
Shi and Ye's sign condition is consistent with this reading. This is a
hypothesis for the Discussion, not a finding.

**Library record problems found while extracting (to correct in
Zotero).**

- Item `2NDXTKIR` is cited as 'Banzato et al., Statistics in Medicine,
  2024'. The attached PDF is Carrozzo, Zimmermann, Bathke, Neunhaeuserer,
  Niebauer and Kulnik, *Biometrical Journal* 2025; 67:e70045, DOI
  10.1002/bimj.70045 (read directly from the PDF).
- Item `9MPDR7TX` (Chen and Chen 2014) lists a third author, Xia, who
  is the journal editor on the printed paper.
- Item `DEDFYGBL` is tagged as a fabricated duplicate of `4QBWVK5Q`
  (Blackston et al.); cite only the latter. Its attached PDF is a
  standalone attachment (`94A9T97J`), not a child of the parent.
- Items `LYB32BXU` and `SV6A4CNW` (Shi and Ye) are duplicates with the
  same DOI. Per one extraction, the PDF is a child of `LYB32BXU`
  (`DHTESDVM`), and attachment `9R39A66M` resolves to the Cruz et al.
  paper. This last point is an extraction report and is unconfirmed.
- Item `SZ53S2VQ` is Cruz, Mylona and Melo, not Hossain et al.; a
  Zotero note records that the old metadata was corrected on
  2026-10-09. The published version is item `HV4LVZGU`.

**Read after the first eight, from open-access copies.** Percha et al.
2019 and Liao et al. 2023 were read by a delegated reader (Percha in
full; Liao Sections 1 to 4.3 only) and
are rows 9 and 10 of the table. For Liao et al. only the arXiv v1
preprint (December 2021) was read, not the published *Stat Med* version
(42(13):2044-2060), and the later sections of the HTML were not
available verbatim. Entries for it are limited to Sections 1 to 4.3.

**Still not read, from the web search (snippets only; none opened).**

- A *PLOS ONE* 2019 note on misspecification in crossover analysis
  with correlated errors (PMC6417712) and a 2023 *Frontiers in
  Neurology* simulation for Parkinson's disease crossover trials
  (carryover term costs power; keep the original table values checked
  against the paper, as the extracted text was garbled).
- Morris, White and Crowther 2019, *Stat Med* 38(11):2074-2102, DOI
  10.1002/sim.8086, open access. The aims, data-generating mechanisms,
  estimands, methods and performance measures (ADEMP) reporting
  structure, with emphasis on Monte Carlo standard errors. Already
  cited by the paper; it is the natural organizing reference for the
  estimand-selectable framework.
- Still unread from the library: Wang and Schork 2019, De Bock et al.
  2021, Tang and Landes 2020, the optimal-design literature (Kunert,
  Stufken, Hedayat and others), and Jones and Kenward 2014.

The web search did not find a single study combining exponential-decay
carryover, AR(1) errors and frequentist type I error and power. This
is a search result, not a proof that none exists.

## 6C. Treatment effect partitioning as the structural device (revision 5)

Evidence labels for this section. **Inspected**: the DGP description in
`report.Rmd` (lines 402 to 431), `analysis/report/NOTATION.md` and
`docs/series/ch12-decomposition.md`. Results quoted from ch12 are the
project's own and were **not re-derived or rerun here**.

### What the partition is

The observed symptom score is not simulated as one process. It is
partitioned into a participant baseline and three latent longitudinal
processes, each simulated separately and then summed:

$$
Y_{it} = \mathrm{BL}_i - \left(BR_{it} + PB_{it} + TV_{it}\right)
  + \varepsilon_{it},
$$

where larger response lowers the score. The three processes are:

| Process | Meaning | Mean curve and clock | Variance | What attaches to it |
|---|---|---|---|---|
| $BR$ | Biological (pharmacological) response | Modified Gompertz in time on drug $t_{od}$, restarting at zero when the drug is resumed | SD 8 (default) | Carryover (the off-drug mean decays from the last on-drug mean); the biomarker moderation $c_{bm}$ |
| $PB$ | Placebo-belief response | Same curve family in time in the trial, scaled by the expectancy multiplier $\eta_t$ (1 open label, 0.5 blinded) | SD $10\eta_t$ | Expectancy, which differs by phase and is the lever for blinding and open-label placebo |
| $TV$ | Time-variant natural history | Same curve as $PB$ in time in the trial | SD 10 | Natural course independent of exposure |

The default values are those of Hendrickson et al. (their code at commit
58b32a9), as stated in the manuscript. The Gompertz curve is
$G(x; m, d, r) = m [\exp(-d e^{-rx}) - e^{-d}] / (1 - e^{-d})$, so that
$G(0) = 0$ and $G(\infty) = m$. The three processes and the baseline are
drawn jointly from one multivariate normal distribution, so the
partition is also a partition of the covariance matrix (the paper's
Stage 5 separable cross-component structure).

A non-additive generalization adds a $\gamma\, BR_{it} PB_{it}$ term
(subadditivity or superadditivity of drug and placebo); additivity
($\gamma = 0$) is the default.

### Provenance: whose contribution is the partition?

**The three-factor partition is Hendrickson et al.'s (inspected in
their paper, `docs/references/hendrickson.pdf`, Frontiers in Digital
Health 2020, vol 2, article 13).** They describe a model 'that presumed
there were three basic factors that linearly combine to describe the
trajectory of participants' symptoms over time': the direct biologic
response to drug (BR), an expectancy-related response (ER) and a
time-dependent response unrelated to drug (TR). Specifics stated there:

- Each factor has a modified three-parameter Gompertz mean and its own
  variance. The sum of the three is subtracted from baseline.
- BR was taken as the prazosin trajectory minus the placebo
  trajectory in a parallel-group trial; the placebo trajectory was
  taken as the sum of TR and ER. With 'no data to separate' the two,
  their maximum, rate and variance were set equal (the 'tabula rasa'
  parameter set) and varied in sensitivity analyses.
- ER is scaled by expectancy (1 open label, 0.5 blinded). BR is zero
  before first exposure, and its last on-drug value decays
  exponentially off drug with a half-life parameter.
- The covariance matrix is built from the biomarker-BR correlation,
  the autocorrelation over time, the correlation between the three
  factors, and each factor's variance, with the result 'coerced to be
  positive definite'.
- The analysis was a single-drug-indicator mixed model. Expectancy as a
  fixed effect was tried and dropped for collinearity.

Their ER and TR are the project's PB and TV. The project notes
(`docs/28`, section 2.1 to 2.3) describe the same structure and call
it a decomposition used 'only as a data-generating device'.

**What is the project's, as the project's own documents state it (not
checked against Hendrickson beyond the above):**

- the analysis-side consequence: the lumped estimate converges to
  the drug effect plus the placebo and natural-history contrasts
  (paper 06, ch12);
- identification limits, such as only $\eta m_{PB}$ being identified
  from a two-phase design, and design dependence of recovery;
- the refinements to the DGP in paper 01: a decaying biomarker-response
  correlation, anchored carryover, separable AR(1), and a stop in place
  of silent repair.

**Implication for the framing.** The refactored paper should credit
the partition to Hendrickson et al. and present it as an adopted
device. Its own contribution is showing what the partition makes
possible and what it cannot identify. Hendrickson et al. themselves
acknowledge the split of the placebo trajectory into ER and TR was
assumed, which is the same identification point.

**What the literature search says about the partition.** Little, and
nothing decisive:

- The ten-paper survey (Section 6B) was built to extract carryover
  specification, correlation, estimand and performance measures. It had
  no field on whether the response is partitioned, so it cannot show
  that others did not partition it.
- By my reading of the extractions, Percha et al. and Gärtner et al.
  combine a baseline drift process with treatment effects (a partial
  partition); none of the ten reports separating a placebo-belief
  process. This is inferred from fields that were not designed to
  detect it.
- The `pmsimstats-ng` Zotero collection holds items that are plausible
  sources for the conceptual basis of the partition and that I did not
  read: Kaptchuk et al. 2008 (components of placebo effect), Kube and
  Rief 2017 (are placebo and drug-specific effects additive), Senn 2004
  (randomization and additivity), Muthén and Brown 2009 (placebo
  response, growth mixture modeling) and Dayneka et al. 1993 (indirect
  response models). Hendrickson et al. cite Kube and Rief.
- A targeted screening search was run on 2026-12-03; see the 'Targeted
  novelty search' subsection of Section 6D. It was not systematic and no
  paper was opened.

### What the partition allows a simulation to do

Each DGP decision in Section 2 can be attached to one process, and not
to the outcome as a whole.

- **Carryover acts on the drug process only.** The off-drug mean decay
  and the decay of the biomarker-response correlation are applied to
  $BR$. Placebo and natural history do not carry over because they are
  tied to trial time, not exposure. A one-process DGP cannot make this
  distinction.
- **Blinding and expectancy act on $PB$ only.** Changing the design
  phase changes $\eta_t$ and so the placebo-belief mean and variance
  without touching $BR$.
- **A biomarker can be predictive or prognostic by construction.**
  Predictive means correlated with $BR$ only. Prognostic means
  correlated with $PB$, $TV$ or baseline. The manuscript's primary case
  is predictive only, and the prognostic pathways are delegated to a
  companion paper.
- **Serial correlation and cross-process correlation can differ by
  process.** Each process has its own within-process serial correlation,
  and the correlations between processes are a separate choice.
- **The estimand can be tied to a process.** The target can be the
  drug-specific quantity (for example the slope of $BR$ on the
  biomarker, $\beta_{bm}^{BR}$) or the lumped quantity an analysis of
  the observed score returns.

### Why the choice of target matters (reported in ch12, not rerun)

Per `docs/series/ch12-decomposition.md`, a one-component analysis has
probability limit

$$
\operatorname{plim}\hat\beta_D = m_{BR} + \Delta_{PB} + \Delta_{TV},
$$

so the lumped treatment effect overstates the drug-specific effect
whenever the placebo or natural-history contrast is positive. The
lumped biomarker slope is likewise $\beta_{bm}^{BR} + w_{PB}\beta_{bm}^{PB}
+ w_{TV}\beta_{bm}^{TV}$, an identity that more participants cannot
resolve. The operative confound is the biomarker's correlation with
individual variation in placebo response, not with its mean. Because
$\eta$ scales both the mean and the SD of $PB$, only the product
$\eta m_{PB}$ is identified from a two-phase design.

The chapter also reports that recovery of the drug-specific slope is
design dependent. Under the standard Hybrid design, $D_{bc}$ and $\eta$
correlate at about +0.6 and the decomposition analyses it tested did
not recover the drug-specific slope. A balanced-placebo design lowered
that correlation to about -0.66 and restored recovery in a stored
1,000-replicate production run. The chapter labels the first point as
reported and the second as verified from a stored summary file.

### What this adds to the refactored paper

1. **A response-model decision in the framework (Section 2).** Before
   choosing a carryover form, the simulation chooses whether the
   response is one process or several, and which process carryover
   attaches to. Hendrickson et al. make this decision (see the
   provenance subsection above). Whether any of the ten studies in
   Section 6B does is **unknown**: the extraction form had no field on
   the response model, so the survey is silent on it. An earlier draft
   of this item said none did, which the survey does not support.
   (Percha et al. and Gärtner et al. include a baseline drift process
   alongside treatment effects, which is a partial partition by my
   reading of the extractions.)
2. **A component dimension in the estimand menu (Sections 2a and 6A).**
   An estimand is then (a) a function of the observed total, (b) a
   function of one process, or (c) a contrast that isolates one process
   under a stated design. The Section 6A matrix gains a third axis, the
   process, for the cells where it matters.
3. **A design-identification message.** A partition that is simulated
   but cannot be recovered under the design at hand is a result in its
   own right. The same DGP under different designs shows when a process
   is identified, which is a general point for crossover designs and
   not specific to Hybrid.

### Cautions

- The partition is a modeling assumption about latent processes. Data
  cannot verify the split, only the sum, so the manuscript should say
  that the partition expresses scenarios and not observed quantities.
- The default parameter values are Hendrickson et al.'s. Their
  provenance is the subject of a referee comment (M1) and the values
  are not calibrated to a trial. A general paper should present them as
  illustrative.
- Additivity is the default. Whether a placebo-by-drug term is needed
  is a scenario choice, and paper 06 distinguishes true subadditivity
  from apparent subadditivity generated by responder-class gating.
- The number of processes is three in most project papers and two in
  papers 13 and 14 (NOTATION.md). The refactor should state the
  general form (a set of processes) and treat three as the working
  case.
- For a general audience, the names should be defined without project
  jargon: drug response, placebo-belief response and natural history.

### Open questions for the author

1. Is 'treatment effect partitioning' the preferred term? The project
   uses 'decomposition' in ch12 and 'partitioning' in the compendium
   section title; NOTATION.md says 'latent components'.
2. Should the paper present the partition as part of its own
   contribution or cite paper 06 and the compendium for it and use it
   as a tool?
3. Is the BR by PB interaction term in scope for the general paper?
4. Should the general framework allow more than three processes, for
   example a separate process for a period effect?

## 6D. The innovation of Hendrickson's framework for evaluating crossover designs (revision 6)

**Decision recorded.** The refactored paper credits the partition and
the simulation workflow to Hendrickson et al. (2020) and emphasizes
what that framework makes it possible to evaluate. The paper's own
contribution is then the evaluation it enables and the refinements and
limits found along the way, not the invention of the structure.

**What 'innovation' can and cannot be claimed here.** Everything in the
table below is taken from Hendrickson et al.'s own text (inspected) or
from the project's description of their code (`docs/28`, inspected).
That a feature is *present in their framework* is established. That it
is *new relative to the literature* is **not** established: the
ten-paper survey did not look for it (Section 6C), and no targeted
search has been run. Until it is, the manuscript should say 'we build
on the framework of Hendrickson et al.', not 'first'.

| Capability | Stated in the source | What it lets a crossover evaluation do | Caveat |
|---|---|---|---|
| Response partitioned into mechanisms, each with its own clock | Three factors that 'linearly combine': direct biologic response (BR), expectancy-related response (ER), time-dependent response (TR); each a Gompertz mean with its own variance | Attach carryover to the drug process only, vary expectancy by phase, and keep a known component-level truth to score estimators against (the project notes that the raw simulated data retain component values) | The split of the placebo trajectory into ER and TR was assumed, not estimated |
| Predictive biomarker as a correlation with the drug process | Covariance built from the biomarker-BR correlation, autocorrelation, correlation between factors and each factor's variance | A biomarker-by-treatment interaction that exists only through drug response, so predictive and prognostic roles can be separated by construction | Positive definiteness was imposed by coercion; the project later replaced this with a stop |
| Carryover as a parameterized decay of the drug process | BR zero before first exposure; last on-drug value decays exponentially off drug with a half-life parameter | Carryover as a quantity that can be varied and swept, not a fixed fraction | The project reports that the published rule for the biomarker-response correlation removes the interaction at any positive half-life (project notes, `CLAUDE.md`; paper 01 Stage 2). Hendrickson et al.'s headline power loss under short carryover should not be repeated without that caveat |
| Design as an input | Four designs matched in length and assessments (open label; open label plus blinded discontinuation; traditional crossover; hybrid), with titration and blinded-discontinuation timing specified | Comparison of designs under one common truth, with exposure state, expectancy and carryover generated from the design | Parameter values are partly from one prazosin trial and partly assumed |
| Three-level simulation workflow | One simulated trial; 1,000 replicates for power and bias; repetition across the parameter and design space | A routine for evaluating designs and for sensitivity to carryover and dropout | Bias was measured against the same analysis without censoring |
| Stress conditions | Dropout hazard with a flat part and a part scaled by the squared change in symptoms | Dropout that depends on response, as an option | Not examined further here |
| Disclosed assumptions and sensitivity | Parameters that could not be estimated (for example equal TR and ER, the 'tabula rasa' set) were varied in sensitivity analyses | A model for transparent reporting of what the data could and could not fix | None |
| Open implementation | R functions and vignettes at the `pmsimstats` repository | Reproducible evaluation by others | Not independently run here |

**Why this serves the general paper.** Of the ten studies in
Section 6B, carryover is a term in the mean of a single outcome process
in all that state where it enters. A mechanism-specific carryover and a
correlation-encoded predictive effect are the features that let an
evaluation ask questions those studies could not. That comparison is
**inferred** from the extractions, which were not built to compare
response models.

**Framing for the manuscript.**

1. Introduce the framework as a general structure (a set of mechanism
   processes with their own clocks, a design that generates exposure
   states, a covariance that encodes who benefits), and give Hybrid as
   one design it can evaluate.
2. State the paper's own contributions in terms of the framework: the
   closed forms and bounds, the failure modes of specific rule choices,
   and the identification limits (Sections 6A to 6C).
3. Keep the credit exact: the partition, the correlation encoding of
   the interaction and the exponential carryover parameter are
   Hendrickson et al.'s. The changes to the rules (graded decay of the
   correlation, anchored carryover, separable AR(1), stop in place of
   repair) are the project's and should be described as refinements.

**Risks of this framing.**

- **The niche critique may return.** Centering a named framework can
  read as a paper about that framework. The counter is to show the
  framework evaluating a design other than Hybrid, which is also the
  evidence gap in Section 7 (a standard 2x2 or multi-period crossover).
  Whether the framework extends to those designs without change is
  **unverified**.
- **Overlap of authors.** Ronald G. Thomas is a co-author of
  Hendrickson et al. If the authorship overlaps with this team, the
  paper can describe the framework as earlier work of the team, and the
  journal's expectations about incremental contribution should be
  checked. This is a question for the author, not a finding.
- **Reviewers may ask what is new over the original.** The answer has
  to be concrete: the closed forms, the bounds, the identified
  failure modes, and the estimand and partition analysis. The
  manuscript should not rely on the refinement alone.

**Added to the work plan.**

1. Read Hendrickson et al. in full (only the abstract, methods
   description of the factors, carryover and dropout were read here).
2. A screening novelty search has been run (see below); run a
   systematic one (databases, citation chaining, forward citations of
   Hendrickson et al.) before using any word such as 'novel' or
   'first'.
3. Check each row of the table against `implementations/original`
   (the file `R/generateData.R` is cited by `docs/28`).
4. Decide whether the framework is demonstrated on a second design.

### Targeted novelty search (revision 7)

**Scope and limits.** Four web searches (two in the extended mode) and
two semantic searches of the Zotero library, run on 2026-12-03. The web
results are snippets from a US-only search tool; **no paper was
opened**. The Zotero semantic search returned mostly unrelated items
with low similarity scores and several keys that no longer resolve, so
it adds little. This is a screening search, not a systematic one.

**What it found.**

1. **The idea of partitioning a response into a drug-specific part, an
   expectancy or placebo part and a natural-history part is long
   established as a concept.** The additive model (the drug-arm effect
   equals the specific drug effect plus the same unspecific response as
   in the placebo arm) underlies the standard drug-minus-placebo
   comparison, and the literature lists expectancy, setting,
   measurement and natural history (spontaneous remission, regression
   to the mean) as sources of the placebo response. Examples surfaced:
   'A Model of Placebo Response in Antidepressant Clinical Trials'
   (*Am J Psychiatry* 2013, PMC3628961) and 'Novel study designs to
   investigate the placebo response' (Enck and colleagues, *BMC Med Res
   Methodol* 2011;11:90).
2. **Additivity is contested.** 'Randomised Controlled Trials May
   Underestimate Drug Effects: Balanced Placebo Trial Design' (*PLOS
   ONE*, journal.pone.0084104) argues against additivity, and the
   open-hidden and balanced-placebo designs (PMC6179351, PMC5129641,
   PMC9545282) are the design tools for separating the parts. The
   interaction term $\gamma\,BR\,PB$ in the project's non-additive
   option corresponds to this debate.
3. **An analysis-side latent separation exists.** Muthén and Brown 2009
   (already in the library) use growth mixture models to estimate drug
   effects in the presence of placebo response by treating the drug and
   placebo responses as latent quantities; related trajectory-class
   analyses were also surfaced (duloxetine, antipsychotic trials).
   These are estimation methods applied to observed trial data, not
   simulation frameworks for comparing designs.
4. **No simulation framework like Hendrickson's was found.** The
   searches returned no study that simulates a response as separate
   drug, expectancy and natural-history processes with their own clocks
   and with carryover on the drug process, in order to compare crossover
   or N-of-1 designs for a predictive biomarker. One search tool
   explicitly reported finding nothing on simulation-based
   decomposition of the three components. The other aggregated N-of-1
   simulation studies that surfaced (Blackston et al.; Wang and Schork
   2019) are among the ten extracted in Section 6B and, by the
   extractions, simulate a single outcome process.

**What can be said.** The *concept* is not new to Hendrickson et al.;
the placebo literature treats the response as a sum of drug-specific,
expectancy and natural-history parts and debates additivity. What the
screening search did not find is a precedent for turning that concept
into a *simulation data-generating process for evaluating crossover and
aggregated N-of-1 designs*, with mechanism-specific clocks, carryover on
the drug process and a biomarker correlated with the drug process only.
That is consistent with Hendrickson et al. having made that step, but a
screening search cannot establish it.

**Wording for the manuscript.**

- Safe: 'Hendrickson et al. operationalized a long-standing conceptual
  model of the response to treatment (a drug-specific part, an
  expectancy-related part and a natural-history part) as a simulation
  data-generating process for comparing crossover and aggregated
  N-of-1 designs.' This needs the sources above cited and checked.
- Not supported yet: 'first', 'novel' or 'no previous simulation'.
  A systematic search (databases, citation chaining from Hendrickson
  et al. and from the placebo-response model papers, and a check of
  forward citations of Hendrickson et al.) is needed before that.

**Consequence for the framing in this section.** The conceptual credit
for the partition belongs to the placebo-response literature, and the
operationalization for design evaluation to Hendrickson et al. The
refactored paper's contribution then sits one level up: using that
operationalization to show which simulation choices change conclusions
(Sections 6A to 6C), and tying it to the estimand.

**Other observation.** The Zotero library contains several items
co-authored by Ronald G. Thomas, an author of Hendrickson et al. This is
consistent with authorship overlap with this team but does not establish
it, and it is not a finding about novelty.

### Systematic novelty search (revision 8)

**Question.** Has anyone, before or alongside Hendrickson et al. (2020),
simulated trial data in which the response is generated as separate
mechanism processes (drug-specific, expectancy or placebo, natural
history or time) in order to evaluate crossover, N-of-1, withdrawal or
similar designs, particularly for a predictive biomarker with carryover?

**Protocol (run 2026-12-03; scripts and record lists in
`docs/references/novelty-search-2026-12-03/`).**

- Sources: OpenAlex and Europe PMC, by script. Not searched: Embase,
  Scopus, Web of Science, PsycINFO, IEEE Xplore, regulatory sources and
  the grey literature.
- Eight boolean title-and-abstract queries (B1 to B8) combining N-of-1
  or crossover, simulation, carryover or washout, placebo components,
  predictive biomarker, blinded discontinuation, and drug-specific
  trajectories. Result sets were retrieved in full for OpenAlex. Europe
  PMC returned 1,443 hits for B1 and only the first 1,000 were
  retrieved.
- Citation chaining: the 39 references of Hendrickson et al., and the
  works citing it (17 in OpenAlex, 6 in Europe PMC).
- Screening: automatic term filters on title and abstract, followed by
  reading titles and the first 520 characters of abstracts of the
  filtered records, by one reviewer (an AI assistant). No full texts
  were read and no second reviewer checked.
- Inclusion rule: a study that simulates trial data with the response
  generated as separate mechanism components and uses the simulation to
  evaluate trial designs or analyses.

**First attempt, reported because it failed.** A first search with long
free-text queries returned 674 records and found 1 of 11 papers known
to be relevant (the recall check). It was discarded and replaced by the
boolean queries above, which returned 2,024 unique records and found 7
of 12 known items. The five missed (Shi and Ye; Carrozzo et al.; Cruz
et al.; Liao et al.; Sturdevant and Lumley) are papers whose abstracts
do not use the screening terms or that the sources index without
abstracts, so recall for this question is probably better than 7/12 but
is **unmeasured**. Recall on the one known positive for the question
(Hendrickson et al.) was 1 of 1.

**Results.**

1. **No other record combined all of the following:** a mechanism-
   partitioned response, a crossover, N-of-1 or withdrawal design, a
   predictive biomarker and carryover. Only Hendrickson et al. did.
   Grenet et al. (2019 to 2020) address a binary predictive biomarker
   in crossover against parallel designs, analytically and without a
   mechanism partition.
2. **Forward citations of Hendrickson et al. (titles only):** reviews and
   commentaries on N-of-1 trials and precision medicine (mostly by
   Schork and by Kaput), plus journal peer-review records attached to
   one of them. None was a study that builds on the partition framework.
3. **Adjacent literatures that partition a response for trial
   simulation, and that weaken any claim that the idea is new:**
   - *Pharmacometric and model-informed trial simulation.* Disease-
     progression (natural history) models combined with a drug effect,
     used in clinical trial simulation tools to plan designs (for
     example in Duchenne muscular dystrophy, progressive supranuclear
     palsy, autosomal dominant tubulointerstitial kidney disease and
     centronuclear myopathy), and work on incorporating placebo response
     into quantitative systems pharmacology models (Wang 2019). By
     abstract these are parallel-group or disease-progression
     settings; whether any carries separate expectancy and carryover
     processes was not read.
   - *Epilepsy trial simulators* (Goldenholz and colleagues, 2015 to
     2026) that separate placebo response from natural history and
     regression to the mean in simulated parallel trials.
   - *Classical crossover models*, which partition the response into
     direct treatment, period, carryover and subject terms
     (Jones and Kenward; the treatment-by-period and misspecification
     literature surfaced in group P). This is a different partition
     from Hendrickson's: it is defined on the analysis side by design
     indicators and not by mechanism processes with their own clocks.
4. **Hendrickson et al.'s own sources for the concept** (their reference
   list): Kube and Rief on additivity, Bingel and colleagues on
   treatment expectation and drug efficacy, Rief and colleagues on
   placebo and nocebo mechanisms, and Senn on crossover trials, among
   others.

**What can and cannot be claimed.**

- Supported by this search: among the records retrieved from these two
  sources, we found no other simulation framework with mechanism-
  specific processes, carryover on the drug process and a predictive
  biomarker, for crossover or N-of-1 designs. This is the strongest
  defensible statement and it is conditional on the limits above.
- Not supported: that partitioning a response for trial simulation is
  new. Pharmacometric trial simulation and the epilepsy simulators do
  it for other designs. A claim of novelty should be limited to the
  combination: mechanism clocks (exposure-driven, time-driven and
  expectancy-driven), carryover and the biomarker acting on the drug
  process only, applied to crossover and aggregated N-of-1 designs.
- Not supported: 'first'.

**Positioning consequence.** The pharmacometric trial-simulation
literature is the nearest neighbor and a natural bridge for readers of
a general methods journal: it simulates natural history plus drug
effect to evaluate designs, but (by abstract) not crossover carryover
or a biomarker interaction. The paper should cite and distinguish it
and should not present the partition as unprecedented.

**Limits.** Two databases, abstract-level screening by one reviewer,
automatic term filters whose recall is unmeasured for this question,
one truncated query, no full-text reading of the adjacent studies, no
grey literature, and no check of Hendrickson et al.'s citing works
beyond their titles. A negative result from these methods does not
exclude a relevant paper.

**Next steps if the claim matters.** Run the same boolean queries in
Scopus or Web of Science; read the full abstracts of the group F
(pharmacometric) records for placebo and carryover content; check the
forward citations of Wang 2019 and the epilepsy simulators; and have a
second reviewer screen the records.

### Reading the pharmacometric records and paper 03 (revision 9)

**Evidence labels.** 'Read' means the text itself was read, by me or by a
delegated agent whose quotes I have not independently checked.
'Abstract only' means no more than the abstract was read.

| Record | What was read | Partition of the response? | Design | Carryover | Biomarker by drug |
|---|---|---|---|---|---|
| Goldenholz 2015 (Ann Neurol 78:329) | Author manuscript, Methods to Discussion (agent) | No. Real diaries are resampled; the placebo arm keeps its diaries unchanged, so the placebo response is observed change, not an input | Two-arm parallel; single-arm multiple-baseline | Not stated | Not stated |
| Lorenzi 2026 (SimulAD, medRxiv) | Methods, limitations, supplement S1 to S3 (agent); equations are images and were not read | No. One latent ODE; drug is an additive clearance term on one latent variable; the placebo arm is the untreated ODE | Parallel, two-arm | Not stated (a cessation phase is mentioned) | Not stated |
| Wang 2019 (CPT Pharmacometrics Syst Pharmacol, DOI 10.1002/psp4.12412) | Commentary text as supplied in the database abstract field; supplement not read | Yes, conceptually (see below) | None | None | None |
| Park 2026, Morales 2024, Ramesh 2026 (two items), NatHis-MTM 2021, Hibma 2023 | Abstract only | Disease progression plus an assumed drug effect, by abstract | Parallel placebo-controlled or single-arm | Not stated | Covariates affect progression; no drug interaction stated |

The two Ramesh records are a conference abstract and a journal article
on one tool; only the abstracts were read.

**Wang 2019 is the closest precedent for the additive partition.** The
commentary describes the standard empirical practice of a placebo-
response model to which the pharmacological effect is added in drug-
treated patients, 'generally assumed' to hold in both arms. It notes
that the placebo time course may contain natural progression and that
progression may need separate treatment in longer studies. For binary
responses it offers a potential-outcomes formula under independence of
the placebo and biological responses; I could not reconcile the
arithmetic of its numeric example and do not use it. The commentary
concerns QSP calibration, not crossover, carryover or biomarkers.

**Conclusions from the reading.**

- None of the records simulates separate drug, expectancy and natural-
  history processes with carryover to compare crossover or N-of-1
  designs. Goldenholz resamples data; SimulAD is a single mechanistic
  system. The statement in revision 8 stands, with the same limits.
- The additive drug-plus-placebo-plus-progression structure is
  standard in pharmacometric trial simulation (Wang 2019 states it
  explicitly). The novelty claim must therefore rest on the clocks,
  the carryover on the drug process only, the biomarker as a
  correlation with the drug process, and the use for crossover and
  aggregated N-of-1 designs.
- Goldenholz 2015 supports a narrower point useful for the paper: the
  apparent placebo response in a simulated trial can be mostly natural
  history, which is the argument for a separate time-driven process.
- Seven of the ten records were not read beyond the abstract. 'Not
  stated' for them means 'not in the abstract'.

### Second reading round (revision 10)

Agents were sent to read the remaining records and Araujo et al. Quotes
are the agents' and are unchecked by me.

| Record | Outcome | Findings |
|---|---|---|
| Ramesh 2026, CPT Pharmacometrics Syst Pharmacol (10.1002/psp4.70258) | Read in full on PMC (PMC13274743); supporting-information equations not read | NLME progression model with the drug effect applied as percentage changes in progression parameters. No separate placebo or expectancy component stated. Placebo and treatment arms, 50 virtual subjects per arm, 100 replicates, power as the measure. Crossover, withdrawal, carryover and covariate-by-drug interaction not stated. A baseline SNP is an inclusion criterion only |
| Araujo, Julious and Senn 2016 (PLoS ONE 11:e0167167) | About 70 percent verbatim (Methods, simulation, example, most of the Discussion); the Conclusions were a model summary; equations are images | Simulated: patient effect, cycle effect, error and a random patient-by-treatment effect, all normal and independent. Six periods per patient (three cycles of one A and one B). Carryover assumed absent by design ('best not to include a carry-over term'; long enough periods). No placebo, expectancy or time-trend component in the simulation; period effects appear only in an alternative model. No biomarker. Estimand: variance of the treatment estimate against the interaction variance, 1,000 simulations per value, no power, bias or coverage by simulation. Conclusion: Chen and Chen's matched-pairs approach is valid for the strict null; intervals should allow a random patient-by-treatment interaction |
| Park 2026, Morales 2024 (PAGE abstracts) | Not read: host returned HTTP 403 | Unchanged from the abstract-only reading |
| NatHis-MTM 2021 (Orphanet J Rare Dis) | Not read: redirected to a login page | Unchanged |
| Hibma 2023 (CPT Pharmacometrics Syst Pharmacol) | Not attempted: the agent had no DOI or PMCID | Unchanged |

**Consequences.**

- Araujo et al. is a crossover and N-of-1 simulation study, so it joins
  the literature table as an eleventh study. It strengthens the
  existing pattern: carryover is assumed away, the response is not
  partitioned by mechanism, and the interest is the patient-by-treatment
  variance, an estimand outside the treatment-effect and
  biomarker-interaction menu in Section 6A. Add a row for variance
  components (patient-by-treatment interaction) to the estimand matrix.
- Ramesh 2026 adds no precedent for the partition beyond the
  progression-plus-drug structure already recorded.
- Four of the seven earlier abstract-only records remain unread
  (Park, Morales, NatHis-MTM, Hibma). Park and Morales are conference
  abstracts, so the abstract is probably most of the content, but that
  is unverified. The novelty statement is unchanged and still rests on
  the limits listed under revision 8.

### Paper 03 (latent-class and mixture formulations)

Source: `analysis/report/archive/03-latent-class-mixture-application/report.Rmd`
(manuscript dated 2026-10-28), read in full, and the two-page summary
`whitepaper-latent-class-mixture-summary.md` (2026-07-29), read in full.

**The summary and the manuscript disagree.** The summary says the
linear mixed model 'held nominal Type I' and that 'the standard
analysis dominates'. The manuscript states that both claims were wrong.
On the open-label design every post-baseline visit is on drug, so
`lme_analysis()` fitted a biomarker-by-time term, not the
biomarker-by-drug interaction; that test rejected 0 of 240 null
replicates and is severely conservative (a size of zero is not
evidence of control). The class-aware and linear arms also fitted
different fixed effects. The manuscript's pilot results are therefore
reported 'for the record' and superseded by a corrected Hybrid-design
study whose results are still pending (a placeholder in the source).
**Do not cite the summary's results.** The summary should be marked
superseded or regenerated; I have not changed it.

**What paper 03 contributes to the general paper.**

- *A third interaction encoding.* Paper 03 sets correlation (covariance
  moderation), mean shift and a discrete latent class side by side as
  encodings of one estimand. This supports the thesis that the DGP
  specification of the effect modifier is a design choice of a
  simulation study and should be reported and varied, not fixed.
  Whether this belongs in the general paper or in a companion is open.
- *Worked failure modes for Section 6.* All three occurred in the
  project's own simulations: (1) a design without the contrast the
  estimand needs (no off-drug visit) made the analysis fit a different
  term than the one named, and carryover settings had no effect;
  (2) a test that rejected 0 of 240 null replicates was read as
  'controlled'; (3) a Wald test on a parameter that exists only under
  the alternative was anti-conservative at every N examined and was
  misattributed at first to a different mechanism (overextraction).
  These are concrete, citable examples of 'check that the design
  identifies the estimand' and 'report realized size with MCSE'.
- *Partition use.* The class-scaling DGP multiplies the drug-response
  component only (BR), leaving PB and TV untouched, which is a direct
  use of the partition for a new purpose. The random-slopes DGP draws a
  class-conditional drug slope.
- *Related work.* Paper 03 cites Muthen et al. 2002 (growth mixture
  model on a trial), Senn 2004 and 2016 on patient-by-treatment
  variance in repeated crossover, and Araujo, Julious and Senn 2016,
  which paper 03 describes as extending Senn's result by simulation.
  The last is a crossover and N-of-1 simulation study that is not among
  the ten in Section 6B. **Not yet read; add to the reading list.**

**Inconsistency to resolve.** Paper 03's Background states that at a
matched total N = 70 carryover reduced power by 15.4 percent under the
correlation encoding and 6.9 percent under mean shift, and attributes
this to the companion paper 01. Project guidance (CLAUDE.md) says that
figure is no longer narrated in any live manuscript and should be cited
to NOTATION.md Part 2. Paper 03's citation points at a source that does
not contain it. This is outside the refactor but should be corrected
in paper 03.

**Limits of this reading.** Paper 03's corrected-study numbers do not
exist yet, so nothing about class-aware power versus the linear model
can be used. I did not run any code or open the drivers.

## 6E. Check of the constant-versus-decaying correlation result (revision 11)

**Claim checked** (report.Rmd Stage 2 and abstract): under the
constant rule (biomarker-response correlation stays at `c_bm` wherever
the drug-response mean is nonzero) the interaction vanishes at every
positive half-life; the decaying rule restores power at 0.1 to 0.2 week.

**What was done (2026-12-03).** No driver was rerun. Three checks:

1. *Inspected* the stored closed-form and Monte Carlo output
   (`analysis/data/quick-sim/carryover-closed-form/e9-closed-form-vs-mc.csv`,
   `e9-power-vs-gap.csv`, `e9-vs-lmer.csv`).
2. *Recomputed* the on/off correlation gap from the Hybrid path
   definitions in `04-power-simulation.R`, independently of the stored files.
3. *Inspected* the cached published code (commit 58b32a9,
   `generateData.R`) and its stored end-to-end runs
   (`hendrickson-problems/graded-patch/`).

**Verified or inspected results.**

- The published code sets the correlation to `c.bm` wherever the BR mean
  is nonzero (inspected). The constant rule in the paper is this rule.
- Hybrid, N = 70, c_bm = 0.25, compound symmetry, statistic E9: power is
  0.721 at no carryover and exactly 0.050 at 0.1 to 2 weeks under the
  constant rule (mean estimate about 1e-17). Under the decaying rule it
  is 0.721, 0.712, 0.631, 0.473 and 0.278 at 0.1, 0.2, 0.5, 1 and 2 weeks.
  Monte Carlo (5,000 replicates) agrees: all 12 table cells within 2 MCSE.
  Across all 566 stored cell-variants 16 exceed 2 MCSE (about 26 expected).
- Gap values recomputed from the design: 0.9997, 0.991, 0.906 to 0.908,
  0.755 to 0.757 and 0.551 to 0.553 at 0.1 to 2 weeks (the paper states
  0.9997, 0.991, 0.906, 0.754 and 0.551; differences are at the third
  decimal and depend on path weighting). The statement that the mean
  off-drug coupling is at most 2^-10 at 0.1 week holds (0.0003).
- Power read off the stored gap curve at these gaps matches the decaying-
  rule powers to within 0.002, which supports 'power depends on the
  profile only through the gap' for E9 in this cell.
- End to end with the published code and published analysis (Hybrid,
  c_bm = 0.25): power 0.668 at no carryover, then 0.126, 0.092 and 0.094
  at 0.1, 0.2 and 1 week (500 replicates, MCSE about 0.013 to 0.015);
  a 4,000-replicate run at 0.1 week gives 0.090 (MCSE 0.0045). The graded
  patch gives 0.638, 0.656 and 0.462 at 0.1, 0.2 and 1 week.

**Qualifications the general paper must state.**

1. *The exact value 0.050 is specific to E9.* With the baseline visit
   counted as off-drug (E9b, the published coding) power under the
   constant rule is 0.081, and the published mixed model gives 0.08 to
   0.11. 'Falls to near the test size' is accurate; 'equals the test size'
   holds only for E9.
2. *The loss depends on the design.* In the traditional crossover
   design under the constant rule, E9 power falls from 0.622 to 0.198
   (not to 0.05), and the published mixed model from 0.708 to 0.31 to
   0.35, because placebo-first participants have off-drug visits before
   any exposure, where the correlation is zero. The abstract's 'any
   carryover' wording should be limited to designs in which every
   off-drug visit follows an exposure (Hybrid, OL+BDC).
3. *The mean-moderation rule is not affected.* Under the mean rule power
   is nearly flat in the half-life (for example Hybrid E9 0.681 at 0 to
   1 week), so the loss is a property of the correlation rule and the
   analysis, not of carryover, as the paper says.
4. *Underflow.* Below about 0.007 week the computed mean underflows and
   the constant rule behaves as no carryover (paper's own caveat; not
   checked).
5. *Independence.* The closed form and the Monte Carlo come from the same
   DGP builder, so their agreement checks the algebra, not the DGP. The
   end-to-end run of the published code is the independent evidence.

**Consequence for generalization.** The transferable lesson is a rule,
not a number: an effect-modifier rule keyed to whether the mean effect is
nonzero cannot represent a decaying effect, and the resulting power loss
varies with design (whether off-drug visits precede exposure) and with
how the analysis codes the drug indicator. The paper can state this with
the three-design contrast above.

**Not done.** I did not rerun any driver or regenerate the figures.
Compound symmetry and c_bm = 0.25 only were examined in detail; the
`covar` and `sep` structures were read only for the crossover design.
The OL+BDC design appears only in the closed-form table.

## 6F. Design-by-estimand matrix (revision 12)

**Proposal under discussion.** Three designs and two estimands, six
cells. This is a proposal agreed in conversation, not a decision.

**Designs (all with 8 visits over 20 weeks, so power is comparable).**

| Code | Design | Paths (drug state by visit) | Status in the repository |
|---|---|---|---|
| D1 | Single-cycle crossover, AB/BA, no washout | 11110000, 00001111; 2.5-week visits; expectancy 0.5 | Exists as `CO` in `04-power-simulation.R` and in the stored closed-form output |
| D2 | Two-cycle crossover, ABAB/BABA | Proposed 11001100, 00110011 (periods of two visits); expectancy 0.5 | **Does not exist.** Paths are not yet defined in any driver. The exact schedule is open |
| D3 | Hybrid (open label, blinded discontinuation, brief crossover) | 11110010, 11110001, 11100010, 11100001 | Exists; verified for the interaction in Section 6E |

OL+BDC (paths 11111100, 11111000) stays as a supplementary design
because its closed-form output already exists. Whether to drop it from
the core set is open.

**Estimands.** TE: the treatment (drug) effect. INT: the
biomarker-by-treatment interaction. Carryover and correlation
parameters stay in the Section 6A matrix as discussed, not demonstrated.

**The matrix.** 'Exists' means stored output was inspected (Section 6E
for INT). 'Needed' means no output exists. 'Prediction' is my
expectation and has not been computed.

| | INT, interaction | TE, treatment effect |
|---|---|---|
| **D1 single cycle** | **Exists** (E9, E9b and mixed model; compound symmetry, covar and sep; c_bm = 0.25; constant and graded rules). Constant rule leaves power at about 0.20, not 0.05 | **Needed.** No simulation exists. Carryover contaminates the on-minus-off contrast whenever off-drug visits follow exposure; no washout makes this the stress case. Prediction: bias grows with half-life |
| **D2 two cycle** | **Needed.** Add the paths to the design list, rerun the closed-form driver and the Monte Carlo. Prediction: the constant-rule loss falls between D1 and D3; compounding versus anchored decay matters more with repeated switches | **Needed.** Same. Prediction: carryover enters at three transitions; time and period effects are confounded, so the analysis needs a time term |
| **D3 Hybrid** | **Exists** and verified: constant rule gives power 0.05 under E9, 0.08 to 0.11 under the published analysis | **Needed.** The paper 04 rebuild protocol covers Hybrid, OL+BDC and CO (not D2) |

**State of the TE column.** The paper 04 working protocol
(`analysis/scripts/treatment-main-effect/00-ademp-protocol.md`, revised
2026-10-09) states that it is a planning document, that no code has been
written for it and that nothing has been simulated. It also records
that the current paper 04 study used a different design (a random 4 + 4
weekly multi-crossover, not the Hybrid) and is to be replaced. I did not
recheck whether this status has changed since. The protocol defines
three candidate estimands of the drug effect (full, expectancy-adjusted
and baseline-based) and treats closed-form analysis first. So the TE
column is new work in this paper, with an existing protocol to reuse.

**Failure modes by estimand (what each column would demonstrate).**

| Failure mode | INT | TE | Source of evidence now |
|---|---|---|---|
| Constant versus decaying effect-modifier rule | Yes | No | Section 6E |
| Serial correlation bounds the feasible effect | Yes | No (no correlation-moderated effect) | Not yet checked |
| Silent repair of non-positive-definite matrices | Yes | Possibly, if the matrix is repaired | Project notes only |
| Compounding versus anchored carryover on the mean | Possibly | Yes | Project notes only |
| Carryover contaminating the on-minus-off contrast | No | Yes | Needs a run |
| Analysis half-life fixed or chosen from the data | Yes | Yes | Project documents; not read |
| Process confounded with design (expectancy identified only as eta times the placebo amplitude) | Possibly | Yes | docs/series ch12; not rerun |
| Design cannot identify the estimand (for example no off-drug contrast) | Yes | Yes | Paper 03 pilot, Section 6D |

Entries marked 'Possibly' are my judgment and unchecked.

**Order of work (a suggestion).**

1. Define the D2 paths and add them to the design list, then rerun the
   closed-form and Monte Carlo drivers for the interaction. This
   completes the INT column and tests the predictions above.
2. Write the TE cells from the paper 04 protocol, closed form first.
3. Check the remaining 'not re-run' rows, beginning with the
   serial-correlation bound.

**Open points.**

- The D2 schedule: periods of two visits (5 weeks) are long relative to
  the pharmacological half-lives (0.1 to 0.2 week) but short relative to
  behavioral ones (a week or more).
- Whether to add a washout variant of D1 and D2.
- Whether a design outside the Hendrickson family is needed for the
  paper to read as general; D1 and D2 partly address this.
- Whether the TE column should use the paper 04 estimand definitions.

## 6G. Is the closed-form test usable across the matrix? (revision 13)

**Evidence labels.** The script `01-e9-closed-form.R` was *inspected*.
The comparison with the mixed model was *computed* from stored output
(`e9-vs-lmer.csv`, 30 cells, lmer arm 500 replicates). Nothing was run
for D2 or for the treatment effect.

**What the closed form is.** For each randomization path it computes,
exactly under the multivariate normal DGP, the mean and variance of the
per-participant statistic Delta = (on-drug mean) minus (off-drug mean),
using fixed contrast weights over visits and the DGP's covariance
matrix. For the interaction it regresses Delta on the biomarker and
pools the paths with a noncentral-t power calculation.

**Usable as is.**

- *Interaction, D1 and D3:* yes (Sections 6E and 6F).
- *Interaction, D2:* yes in principle. The weights are defined for any
  path with at least one on-drug and one off-drug post-baseline visit,
  and ABAB/BABA has four of each. The design must be added to the
  design list and have eight visits (the script checks this). Pre-
  exposure off-drug visits (the first block of BABA) are counted as off
  visits, with zero coupling under the graded rule.

**Usable with a small addition.**

- *Treatment effect, Delta-based:* the script already stores the per-path
  mean of Delta and its variance. Power for the pooled mean is a paired
  t-test with a noncentral t, which needs a new pooling function; it is
  not written. The mean of Delta includes carryover, expectancy and time
  differences, so this is the 'full' contrast, and it gives carryover
  bias directly (the mean minus the target).

**Not covered.**

- The recommended analysis (mixed model with expectancy terms, CR2 and
  Satterthwaite) is not represented. For known covariance a generalized
  least squares version is exact in mean and variance, but it ignores
  estimation of the variance parameters and the degrees-of-freedom
  correction. This is an extension, not written.
- The other two paper 04 estimands (expectancy-adjusted and baseline-
  based) need regression-type weights, not the simple contrast.
- Dropout, censoring and randomized allocation are not in the closed
  form; allocation is fixed (N divided across paths).

**How close it is to the analysis actually used.** Against the
published mixed model (E9b arm, 30 cells): the effect estimates agree
(means within about 0.01) but the closed form gives lower power in 29
of 30 cells, by 0.06 on average (maximum 0.14; the mixed-model arm has
Monte Carlo SE of about 0.02). The empirical standard deviation of the
mixed-model estimate is 0.82 to 1.05 times that of E9b. So the closed
form is conservative in absolute power, and it reproduces the direction
and the size of the rule effect, not the mixed-model power itself. The
gap was largest in OL+BDC and the crossover design with the mean rule
(0.07 to 0.14). I did not diagnose why.

**Consequence.** Use the closed form to show how a DGP choice moves the
estimand and the on/off contrast, and report Monte Carlo with the actual
analysis for absolute power. State this limit in the paper. The
'closed form agrees with Monte Carlo' evidence in the original paper
refers to E9, which is the same statistic, so it does not validate the
closed form as a power predictor for the mixed model.

## 6H. Results for the six cells (revision 14)

**Status update for 6F.** All six cells were run on 2026-12-03 with
`analysis/scripts/quick-sim/carryover-closed-form/30-matrix-cells.R`
(outputs in `analysis/data/quick-sim/carryover-closed-form/matrix-cells/`).
The 'Needed' entries in the 6F matrix are superseded by this section.

**Evidence labels.** *Verified* means computed in this run. The closed
form was checked against the stored closed-form output (144 overlapping
cells, maximum power difference 1e-15) and against Monte Carlo (5,000
replicates per cell). The mixed-model arm has 300 replicates per cell
(Monte Carlo SE about 0.03) and uses `nlme::lme` with a random
intercept, not `lmerTest` with Satterthwaite degrees of freedom as the
published code does (`lmerTest` is not installed here). Not run:
dropout, CR2 inference, expectancy-adjusted models, the paper 04
estimands.

**Definitions used.** INT: pooled paired-difference slope on the
biomarker (E9, and E9b with the baseline counted off drug), c_bm = 0.25,
N = 70, rules step (constant) and graded (decaying) plus the
mean rule, compound symmetry (CS) and separable AR(1) (sep), half-lives
0 to 2 weeks. TE: the paired on-minus-off contrast of the symptom
reduction, tested with a one-sample t test; the target theta is the mean
BR response over on-drug post-baseline visits (**my definition, not
paper 04's**). Size is measured with the BR mean set to zero and the BR
variance kept.

**Cell checks.**

- INT closed form against Monte Carlo: 11 of 216 cells beyond 2 MCSE
  (about 10 expected; maximum |z| 2.9).
- TE closed form against Monte Carlo: 4 of 144 beyond 2 MCSE (about 6
  expected; maximum |z| 3.0). **A first version of the TE power formula
  was wrong** (65 of 144 cells off) because it ignored that, with fixed
  allocation to paths, the numerator of the t statistic varies only
  within paths while the sample variance includes the spread between path
  means. It was corrected before any result below was used.

**INT cells (CS, E9, closed-form power; Monte Carlo agrees).**

| Design | No carryover | Constant rule, 0.1 to 2 wk | Decaying rule: 0.5 / 1 / 2 wk | Mean rule, 0 to 2 wk |
|---|---|---|---|---|
| D1 single cycle | 0.622 | 0.20 to 0.18 | 0.615 / 0.578 / 0.480 | 0.59 to 0.53 |
| D2 two cycle | 0.738 | 0.096 to 0.093 | 0.726 / 0.655 / 0.488 | 0.70 to 0.67 |
| D3 Hybrid | 0.721 | 0.050 | 0.631 / 0.473 / 0.278 | 0.68 |

- The prediction in 6F held: under the constant rule D2 falls between
  D1 and D3 (0.096). The residual power in D1 and D2 comes from the
  pre-exposure off-drug block of the placebo-first sequence, where the
  correlation is zero.
- With the baseline counted as off drug (E9b), constant-rule power is
  0.279 (D1), 0.173 (D2) and 0.081 (D3).
- The mean rule is nearly flat in the half-life in all designs.
- Separable AR(1) lowers absolute power at c_bm = 0.25 (no-carryover E9:
  D1 0.19, D2 0.39, D3 0.33) but shows the same pattern: the constant
  rule loses all but 0.05 to 0.08 at 0.5 week.
- No cell exceeded the feasibility ceiling at c_bm = 0.25.
- Against the random-intercept mixed model (18 cells, 300 replicates) the
  closed-form E9b power differs by +0.03 on average (mean absolute 0.04,
  maximum 0.13 in D1 at the 1-week half-life; Monte Carlo SE about 0.03).
  This is closer than the 0.06 reported in 6G against the earlier
  lmerTest runs, and it is a different fitting routine, so the two are
  not directly comparable.

**TE cells (CS, anchored carryover, drug scenario).** Bias is estimate
minus theta; all of it comes from carryover in D1 and D2, and from
carryover plus natural history in D3.

| Design | theta | Bias at 0.5 / 1 / 2 wk | Relative to theta at 1 wk | Power at 2 wk |
|---|---|---|---|---|
| D1 | 6.70 | -0.04 / -0.27 / -0.89 | 4 percent | 1.00 |
| D2 | 3.88 | -0.07 / -0.46 / -1.33 | 12 percent | 0.91 |
| D3 | 7.23 | -2.23 / -3.69 / -5.57 | 51 percent | 0.54 |

- The 51 percent for D3 is total bias. The carryover part at 1 week
  is -0.333 of theta (stored `carry_part`), the natural-history part is
  the rest (-1.29 over 7.23 is 0.178 with no carryover). For D1 and D2
  all of the 4 and 12 percent is carryover.
- D3 has a bias of -1.29 even with no carryover, from the natural-history
  contrast (time part -1.36, expectancy part +0.07). D1 and D2 have none,
  because their two sequences are mirror images and the time and
  expectancy contrasts cancel when pooled.
- **Size.** With no drug effect, the contrast test rejects 0.016 (D1) and
  0.032 (D2), conservative because the path means differ and the allocation
  is fixed. In D3 it rejects 0.356 (CS) or 0.165 (sep), and this does not
  depend on the half-life. The random-intercept mixed model with a linear
  time term, which includes the baseline row, rejects 0.04 to 0.07 in D1
  and D2 and 0.25 to 0.27 in D3 (300 replicates).
- **Power is not the issue for TE.** With theta of 4 to 7 points power is
  near 1 except in D3 at the 2-week half-life, so under carryover the
  threat to the treatment effect is bias and, in D3, size.
- **Anchored versus compounding carryover.** The compounding rule gives
  smaller carryover bias (at 2 weeks: D1 0.64 against 0.89, D2 1.10
  against 1.33, D3 3.46 against 4.28). The 6F prediction that compounding
  matters more in the two-cycle design was **not supported**: the
  relative difference is 29 percent in D1, 17 percent in D2 and 19 percent
  in D3. It depends on the length of the off-drug block (four visits in
  D1, two in D2), since the published recursion compounds through the
  cumulative time since discontinuation.

**Caveats that change how the cells can be compared.**

1. theta differs by design (3.88 in D2 against 6.70 in D1) because the
   Gompertz response restarts at each on-drug block, so absolute power
   and bias are not like for like across designs; use the relative bias.
2. The TE column uses a paired contrast and a mixed model without
   expectancy terms. The recommended analysis (expectancy term, CR2)
   would remove part of the D3 natural-history bias; that was not run.
3. CS only for the mixed-model arm and for the lme cells; sep for the
   closed form and Monte Carlo of the contrast.
4. Parameters are the published ones with the recommended covariance
   forms; no calibration to a real trial.

**Consequences for the paper.**

- The same DGP rule choice and the same design change which estimand is
  affected: the constant rule damages INT; carryover biases TE; design
  asymmetry (D3) confounds TE with natural history. This is the case for
  the matrix in one table.
- A mirror-image (counterbalanced) design is robust to the time and
  expectancy contrasts, and an unbalanced design is not. That argues for
  stating which contrast the analysis targets before the simulation.

## 6I. A general correlation-matrix builder (revision 15)

**Question.** Can the construction of the correlation and covariance
matrix be generalized, so that the paper states the DGP as a set of
choices instead of one fixed recipe? Answer: yes for the Hendrickson
family of constructions. A prototype reproduces the existing builders
exactly (below). It has not been wired into the closed-form or Monte
Carlo drivers, and it does not cover every option the package offers.

### What exists now (inspected)

Three places build the matrix, each with the choices fixed inside:

- `buildSigma()` in `R/generateData.R`: separable-in-time AR(1) within
  a process, a decaying cross-process block (`c.cf1t` at the same
  visit, `c.cfct` times the temporal kernel elsewhere), a graded
  biomarker link, anchored carryover; optional links of the biomarker
  to PB, TV and BL; non-Gompertz BR families; a 'combined' mode.
- `build()` in `analysis/scripts/quick-sim/hendrickson-problems/
  04-power-simulation.R`: six arms A to F that switch the within-process
  kernel, the cross-process block, the link rule and the moderation
  type by `switch()` on a letter; constants fixed at the top of the file.
- The published code at commit 58b32a9 (compound symmetry, step link,
  recursive carryover), reproduced by arm A with `carryover =
  'recursive'`.

### Seven independent choices

| # | Choice | Published | Refined | Other values the builder accepts |
|---|---|---|---|---|
| 1 | Schedule and clocks (calendar, time on drug, time since discontinuation, expectancy time) | `buildtrialdesign()` | same | any visit spacing and drug-state sequence, including washout and several cycles |
| 2 | Processes (mean curve, clock, amplitude, SD, whether expectancy scales it, whether carryover applies) | TV, PB, BR, Gompertz | same | any list of processes |
| 3 | Mean carryover | recursive | anchored | either |
| 4 | Temporal kernel within a process | compound symmetry | AR(1) in calendar weeks | any function of the gap matrix |
| 5 | Cross-process block | constant (`c1` same visit, `cx` elsewhere) | decaying (`cx` times kernel) or separable (`c1` times kernel) | any function |
| 6 | Biomarker links (process, strength, rule) | BR, step | BR, graded | step, graded, on-drug only, constant, none, or a function; several processes at once |
| 7 | Feasibility | silent repair | refusal | refusal, with the ceiling reported |

Choice 5 'separable' is the Kronecker product of the process
correlation matrix with the temporal kernel. The three constructs in
Hendrickson's configurations differ only in how the cross-time part of
that block is filled.

### Feasibility in closed form

With the biomarker at unit variance and correlated with the nodes by
$c\,\mathbf{u}$ ($\mathbf{u}$ the link profile, zero where it is not
linked), the full matrix is positive definite if and only if the node
matrix $M$ is and $c^2\,\mathbf{u}^\top M^{-1}\mathbf{u} < 1$ (Schur
complement). The ceiling is $(\mathbf{u}^\top M^{-1}\mathbf{u})^{-1/2}$,
taken as a minimum over paths. This is the calculation already used in
`01-e9-closed-form.R`; the builder exposes it as `link_ceiling()`.
Several links with their own strengths need the full eigenvalue check
(`check_pd()`), which refuses a non-positive-definite matrix, ignoring
zero-variance nodes as the package does.

### Files

- `analysis/scripts/quick-sim/carryover-closed-form/
  31-general-sigma-builder.R`: functions only (`path_clocks`,
  `process_def`, `process_mean`, `temporal_kernel`, `cross_block`,
  `link_profile`, `sigma_spec`, `build_general`, `link_ceiling`,
  `check_pd`, `spec_arm`, `spec_hendrickson`).
- `32-check-general-builder.R`: checks against `04`'s `build()` and the
  stored ceilings.
- `33-check-builder-vs-package.R`: check against `buildSigma()`.

### Evidence

| Check | Result | Status |
|---|---|---|
| Clocks, mean, correlation and covariance equal `build()` of `04` | 288 cells (4 designs by arms A to F by half-lives 0, 0.2, 1 by both carryover rules by $c_{bm}$ 0 and 0.25), all paths; largest differences 0 | verified (ran it) |
| Ceiling equals stored `pd-ceilings.csv` | 60 of 80 rows (configurations A, B, C, F; CO, Hybrid, OL+BDC); largest difference $1.3\times10^{-15}$. The 20 `OL` rows were not compared because `04` has no `OL` design | verified for the 60 rows |
| Refusal | $c_{bm}$ = 0.5, published construct, no carryover: minimum eigenvalue $-0.25$, refused; 0.2 accepted | verified (one case) |
| Agreement with the package `buildSigma()` | Hybrid paths A and D, half-lives 0.2 and 1, refined construct (arm F, all processes at $\rho$ = 0.8): mean differs by $4.5\times10^{-6}$, covariance by $3.1\times10^{-7}$ relative | verified; the difference is the six-digit rounding of the Gompertz constants in `04` against full-precision `data/extracted_rp.rda` (read both) |
| Two constructions no existing builder offers (graded BR link plus a prognostic link to TV; a design with a two-visit washout) | positive definite (minimum eigenvalues 0.095 and 0.225) | structural check only, not a correctness test |

### What it does not do

1. It builds matrices; it does not draw data or analyze. The mean
   moderation shift is applied at draw time, as in `04`.
2. (Done, see 'Package options added' below.) Not covered: the
   package's other draw-time confounds, if any, beyond those listed
   there; I read `generateData()` for them but did not search the
   other collections (`original-extended`, `tidyverse`, `nof1power`).
3. The package check used the refined construct and anchored carryover
   only. The recursive rule is validated against `04`, not against the
   package.
4. (Done, see 'Drivers switched and rerun' below.)
5. No dropout, no heterogeneity of variance across participants.

### Drivers switched and rerun

`01-e9-closed-form.R` and `30-matrix-cells.R` now call
`use_general_builder()` (end of `31-general-sigma-builder.R`), which
replaces `build()` and `path_info()` of `04` in the driver's environment.
No other line of either driver changed. Both were rerun in full
(5,000 Monte Carlo replicates; 300 for the mixed-model arm; 6 cores) with
the Monte Carlo cache of `01` moved aside so that every cell was redrawn.

| Output | Result (ran it) |
|---|---|
| `30`: all five CSVs (INT and TE closed form, INT and TE Monte Carlo, mixed model; 756 rows) | identical to the earlier run to 1e-9 in every column, Monte Carlo included |
| `01`: closed-form outputs (ceilings, curves, factorization, per-path, heatmap, gap curve, lmer comparison; 12 files) | identical to 1e-9 |
| `01`: Monte Carlo columns of `e9-closed-form-vs-mc.csv` (566 cells) | differ from the stored values by Monte Carlo noise: largest power change 0.018; cells with $|z|>2$ 17 against 16 before (about 26 expected by chance); largest $|z|$ 3.27 against 2.83 |

The Monte Carlo difference in `01` does not come from the builder. For
one cell (Hybrid, compound symmetry, graded rule, $c_{bm}$ 0.25,
half-life 0.5) the old and the new builder gave identical output for the
same seed (E9 mean -0.117438, power 0.6294), while the stored cached
cell differs from both (-0.117375, 0.6314). Why the stored cache differs
from a fresh run at the same seed is not established; a different
platform or code version when it was written is one possibility
(unverified). Of the 566 cells, 36 came from an older legacy cache and
were redrawn with the key-based seeds; 482 of the other 530 also changed.

Consequence: the Section 6E and 6H numbers do not move. The stored
`01` Monte Carlo cells (in `mc-cells-reps5000/`) were replaced by the new
draws; the old ones are in git history.

### Package options added (revision 16)

`31-general-sigma-builder.R` now covers: a temporal parameter for each
process; links of the biomarker to PB, TV and BL; any BR trajectory
(a `curve` function replaces the Gompertz; the package families are
passed through `trajectoryShape()`); the 'mean' and 'combined'
moderation types; any subset of the processes that includes BR; an
explicit decay rate `lambda_cor`; and the draw-time shifts
(`moderation_shift()`: BR constant or trajectory scaling, TV constant
and TV trend). `spec_package()` turns the arguments of `buildSigma()`
and `generateData()` into a specification.
`34-check-package-options.R` compares each option with the package
(R files sourced).

| Check | Result (ran it) |
|---|---|
| Mean and covariance, 15 configurations: refined construct; unequal $\rho$ (0.5, 0.7, 0.9); links to PB and TV; link to BL, also under mean moderation; mean moderation; combined, also with PB and TV links; components (pb, br), (tv, br), (br); `lambda_cor` = 3; logistic, hyperbolic-tangent and piecewise-linear BR families | largest differences $8.9\times10^{-16}$ (mean) and $6.5\times10^{-19}$ (relative covariance); the Gompertz constants now come from the package dataset, so the rounding seen in the first comparison is absent |
| Draw-time shifts: BR constant and trajectory under mean moderation and under combined; TV constant; TV trend | `generateData()` run at one seed with the shift off and on; the difference of the draws equals $z \times$ `moderation_shift()` to $4.4\times10^{-15}$ |
| Earlier checks (`32`, `33`) after the change | unchanged: 288 cells exact; 60 stored ceilings to $1.3\times10^{-15}$ |

**Finding about the package, not the builder.** With unequal temporal
parameters the package takes the cross-process correlation of a pair at
two visits from the process observed earlier (the later assignment in
its loop overwrites only the entries where the other process is
earlier). The block is therefore not symmetric in time. The builder
reproduces this rule (`earlier_kernel()`), and in the unequal-$\rho$
configuration the correlation matrix has minimum eigenvalue
$-0.015$, so the package refuses it under `stopOnNonPD = TRUE`
(inspected the loop in `R/generateData.R`; the refusal itself was
observed in an earlier run of this check). Whether unequal $\rho$ with
this rule is intended is a question for the package author. With equal
$\rho$ the rule has no effect.

Because the arm path of the builder is unchanged (exact agreement with
`04` in 288 cells), the outputs of `01` and `30` were not rerun.

### Consequence for the paper

The DGP section can be a table of the seven choices with the values used
in each experiment, followed by a statement that a published matrix is a
point in that space. Section 6E (choice 6) and Section 6H (choices 1, 3
and 5 across designs) become one-choice-at-a-time contrasts of the same
object. The builder also gives the feasibility ceiling for any new
design before a simulation is run, which answers part of the
serial-correlation failure mode in Section 6.

### Decisions needed

- Where it lives: a function in the package (replacing the fixed
  recipe in `buildSigma()`), a vendored file for this paper only, or
  left as analysis code. A package change touches every collection and
  the parity tests.
- Whether to switch `01` and `30` to it and rerun, or leave them as the
  record of what was run.
- Whether to add the missing package options (item 2 above) before the
  paper relies on the builder for them.

## 6J. The two estimands: treatment effect and interaction (revision 24)

**Decision (2026-12-03, confirmed).** The study assesses two
estimands, the treatment effect (TE) and the biomarker-by-treatment
interaction (INT). Each has one definition, and both are defined on
the drug effect during exposure. This replaces the primary and
secondary targets of revision 21.

**Definitions.** For design $d$ with allocation weights $w_p$ over
paths $p$:

- **TE** is the allocation-weighted mean over paths of the mean
  drug-response component $\mathbb{E}[BR_t]$ over the path's on-drug
  post-baseline visits. It excludes carryover, placebo response (PB)
  and natural history (TV). Values: 6.70 (single cycle), 3.88 (two
  cycle), 7.23 (Hybrid), whatever the half-life or the carryover rule.
- **INT** is the slope of that on-drug effect on the standardized
  biomarker: $-c_{bm}\,\sigma_{BR}/\sigma_B$ times the mean of the
  coupling profile over the on-drug visits. Because the coupling on drug
  is $c_{bm}$ under every rule, the value is $-0.1302$ at
  $c_{bm} = 0.25$ for every rule, design, half-life and construct
  (verified: one distinct value in all 216 stored cells).

**The design contrast is a decomposition, not an estimand.** The
on-minus-off contrast (paper 04's second definition) is what the
plain estimators target in expectation. It is reported only to split
bias into its sources.

**Treatment effect against the design contrast (CS, anchored
carryover, closed form).**

| Design | Half-life | Drug effect during exposure | Design contrast | Expected value of the contrast | Bias against drug effect (relative) | Bias against design contrast (relative) |
|---|---|---|---|---|---|---|
| Single cycle | 0.5 | 6.70 | 6.66 | 6.66 | -0.04 (-1%) | 0.00 (0%) |
| Single cycle | 1.0 | 6.70 | 6.43 | 6.43 | -0.27 (-4%) | 0.00 (0%) |
| Single cycle | 2.0 | 6.70 | 5.81 | 5.81 | -0.89 (-13%) | 0.00 (0%) |
| Two cycle | 0.5 | 3.88 | 3.81 | 3.81 | -0.07 (-2%) | 0.00 (0%) |
| Two cycle | 1.0 | 3.88 | 3.42 | 3.42 | -0.46 (-12%) | 0.00 (0%) |
| Two cycle | 2.0 | 3.88 | 2.56 | 2.56 | -1.33 (-34%) | 0.00 (0%) |
| Hybrid | 0.5 | 7.23 | 6.29 | 5.01 | -2.23 (-31%) | -1.29 (-20%) |
| Hybrid | 1.0 | 7.23 | 4.83 | 3.54 | -3.69 (-51%) | -1.29 (-27%) |
| Hybrid | 2.0 | 7.23 | 2.95 | 1.66 | -5.57 (-77%) | -1.29 (-44%) |

At a half-life of 1 week the bias of the TE estimate is 4%, 12% and
51% of the target. In the Hybrid design 33 points of the 51 are
carryover and the remainder is placebo and natural history, which do
not depend on the half-life ($-1.29$: PB $+0.07$, TV $-1.36$). The
identity design contrast = TE + `carry_part` holds on the 72 drug
cells of `te-closed-form.csv` (largest difference $1.1\times10^{-14}$).

**Interaction (CS, E9, $c_{bm} = 0.25$): expected value of the
estimator against the INT target $-0.1302$.**

| Coupling rule | Single cycle | Two cycle | Hybrid |
|---|---|---|---|
| Original constant rule (step) | -0.065 (bias 50%) | -0.033 (bias 75%) | 0.000 (bias 100%) |
| Decaying correlation, half-life 0.5 week | -0.130 (0.4%) | -0.129 (1.2%) | -0.118 (9.4%) |
| Decaying correlation, half-life 1 week | -0.127 (2.7%) | -0.120 (7.8%) | -0.098 (24.6%) |
| Decaying correlation, half-life 2 weeks | 8.8% | 22.4% | 44.9% |
| Mean shift | 0% | 0% | 0% |

The step-rule bias is the same at every half-life from 0.1 to 2 weeks
(verified from `int-targets.csv`). The estimates come from the stored
closed form; no simulation was rerun. The script is
`37-int-on-drug-target.R`; output `matrix-cells/int-targets.csv`.

**What this changes (important).**

1. Revision 20 stated that the DGP rule changes the true value of the
   interaction. Under the on-drug definition it does not. The rule
   changes what the estimator returns, so the loss under the original
   constant rule is bias toward zero (and the power loss follows from
   that bias). Appendix D, section 3.4, and the introduction are revised
   accordingly.
2. TE and INT are now treated alike: carryover and the coupling rule
   enter as bias against a fixed target.
3. The mean-shift encoding gives no INT bias because it acts only on
   drug, so the contrast and the on-drug definitions coincide.

**Limits.**

- The INT target equals $-c_{bm}\sigma_{BR}/\sigma_B$ by construction
  of the DGP (coupling equals $c_{bm}$ on drug). It is a property of
  the data-generating process, not an independent measurement.
- The estimator is unchanged. A model that estimates the on-drug slope
  directly (the F1 analysis with a decayed indicator) was not scored
  here.
- The TE bias against the drug effect during exposure includes
  natural history and placebo in the Hybrid design. Whether an
  analysis can be blamed for that part is a separate question.
- Coverage was not computed for either estimand.
- The statement that paper 04 should be left unchanged stands. Its
  'main effect' is the design contrast.

## 6K. Extended carryover and covariance forms in the builder (revision 23)

Implemented in `31-general-sigma-builder.R`, checked in
`36-check-extended-forms.R`. Defaults are unchanged.

| Form | Argument | Check (verified) |
|---|---|---|
| Decay as a function of time since discontinuation: exponential, linear, Weibull, or any function | `decay` in `sigma_spec()`; `decay_exponential`, `decay_linear`, `decay_weibull(k)` | Each equals its direct formula; each has fraction 0.5 at one half-life; Weibull with k = 1 equals the exponential |
| Cumulative carryover (distributed lag) | `lag` in `process_def()`; `lag_geometric()` | Equals the direct convolution; one coefficient gives the on-drug indicator |
| State model with separate wash-in and wash-out time constants | `state` in `process_def()` | Equals its recursion; instant wash-in equals the anchored rule; gradual wash-in resumes from the current level |
| Wiener-process drift with observation noise | `cov_fn` in `process_def()`; `wiener_cov()` | Equals sigma_w^2 min(w_s, w_t) + sigma_e^2 I; PD; variance grows |

**Regression (verified).** Checks 32, 33 and 34 pass unchanged after the
edits, so the defaults reproduce `04`, the stored ceilings and the
package as before. The drivers were not rerun, since their code path is
unchanged.

**Limits.**

- The checks compare each form with its definition. They do not show
  that a form reproduces a given paper's simulation, which would need
  that paper's parameters and code.
- The linear decay is scaled so that the fraction is 0.5 at one
  half-life (zero at two). Papers that parameterize linear decay by a
  washout length need a conversion.
- Graded correlation links use the same decay function. This was not
  checked for the new decay functions beyond the shared code path.
- The closed forms of section 4 were not rerun for these mean forms.
  The treatment-effect decomposition (carry, PB, TV parts) assumes the
  carryover is the off-drug part of the BR mean, which holds for the
  decay functions but not necessarily for the lag and state forms.
- Not implemented: binary biomarker, second active drug, threshold
  outcome with censoring.

## 6L. Builder against paper 02's own simulation core (revision 25)

`38-check-builder-vs-paper02-core.R` compares `build_general()` with
`build_sigma_matrix()` of `implementations/tidyverse/R/functions.R`,
which is the generator that `simulation-core.R` of paper 02 calls.

**Settings (inspected from the core):** published response set, rho 0.7
for all three processes, `c.cf1t = c.cfct = 0.2`, the five design
presets (OL, CO, MCO, OLBDC, Hybrid), exponential, linear and Weibull
(shape 0.7) carryover, half-lives 0.2 and 1 week, covariance and
mean-moderation architectures, and both the decaying and the separable
cross-factor form of the builder.

**Result (verified).** 120 cells, every path: largest mean difference
1.8e-15, largest relative covariance difference 2.6e-18. The builder's
linear and Weibull decay functions use the same scaling as the core's
`carryover_decay()` (0.5 at one half-life). A negative control confirms
the comparison can fail: `c.cfct = 0.1`, the value the core used before
the docs/61 fix, gives a relative covariance difference of 0.0205, and
exponential decay in place of linear gives a mean difference of 2.55.

**What this establishes.** Paper 02's refined process is a special case
of the builder, as far as the mean vector and covariance matrix are
concerned. Because `c.cf1t = c.cfct`, the decaying and separable
cross-factor forms coincide in these cells, and both match.

**What it does not establish.** The comparison covers the covariance
and mean only. It does not cover the drawn data, the path allocation,
dropout, the patient-specific slope variance (`sd_slope`), the
prognostic options (`c_bl`, `c_tv`, `b_tv`), the combined architecture
or the analysis models. Script 33 used rho 0.8 and `c.cfct` 0.1, so it
did not cover these settings.

## 6M. Paper 02's fitting code on builder data (revision 26)

`39-check-paper02-fit-on-builder-data.R` draws data from `build_general()`
and passes it through paper 02's own `prepare_long_data()` and the A4
fit (`fit_spec_s7(., 'E7null_cr2')`: half-life chosen by AIC on the model
without the interaction, then the interaction tested with CR2 and
Satterthwaite degrees of freedom; G10 in the companion papers).

**Interface (inspected).** The fitting code needs the wide data of
`generate_data()` (columns `bm`, `BL`, the component columns by
timepoint, the outcome columns named by timepoint, `ptID`, `path`) and
the design set. It does not call the generator. The adapter in the
script reproduces the core's draw recipe (Cholesky of the
positive-variance block, then the means) and uses the core's
`process_participant_data()` for the outcome.

**Result (verified).** 24 runs: three designs (Hybrid, CO, MCO), the
covariance and mean-moderation architectures, exponential and Weibull
(shape 0.7) carryover, two seeds, $c_{bm} = 0.2$, $N = 70$, half-life 1
week, rho 0.7, `c.cf1t = c.cfct = 0.2`. Under a common seed the core's
data and the builder's data agree to below 1e-9 (wide and long form),
and the A4 estimate, p-value and selected half-life agree to below 1e-6
in every run. All fits converged.

**What this establishes.** An A4 arm in the matrix can take its data from
the builder with no change to paper 02's fitting code. Any matrix cell
(a different coupling rule, correlation construct or carryover rule) can
be analyzed with A4 once the builder draws its data.

**What it does not establish.**

- Two seeds per cell is an equality check on identical draws, not a
  statistical comparison; it says nothing about A4's size or power in
  the new cells.
- Dropout, the patient-specific slope variance, the prognostic options
  and the combined architecture were not exercised.
- The analysis half-life is built with the exponential form in the AIC
  selection (inspected in `select_half_life_aic()`), whatever the DGP's
  carryover form.
- The paper 02 cell wrappers (`simulate_cell`, `simulate_cell_g10`)
  couple generation and fitting, so an arm in the matrix needs a small
  wrapper that swaps the generator. I did not write it.
- The core was sourced as is, and nothing in it was changed.

## 6N. Comparison with the Monte Carlo results of the old paper 01 (revisions 27 and 28)

`40-old01-comparison.R` draws data from the builder and analyzes it with
the published model (`lmerTest::lmer`, outcome on `bm + Db + t + bm * Db`
with a random intercept by participant, baseline as a row with the drug
indicator off, Satterthwaite p). Installed for this run: `lmerTest` 3.2.1 (the old study 1 version),
`mmrm` 0.3.19 (old paper: 0.3.17; not used here). Output:
`analysis/data/quick-sim/carryover-closed-form/old01-comparison/`.

**Item 2: the `04-power-simulation.R` grid (Hybrid, arms A to E, c_bm
0.25, 0.3, 0.6, half-lives 0 to 1 week, 500 replicates, recursive
carryover, the same cell seeds).**

- The feasible set is identical: 62 of 75 cells are positive definite in
  both the new run and the stored file (the other 13 have negative minimum
  eigenvalues, for example arm A at c_bm 0.3 and no carryover, -0.038).
- Power differs from the stored values by -0.044 to +0.060; mean $z$ =
  0.02, SD of $z$ = 0.80, 2 of 62 cells beyond 2 combined Monte Carlo SE
  (maximum 2.93), none beyond 3 (verified). Arms A to C have SD of $z$
  about 1.0 to 1.1; arms D and E (mean moderation) about 0.4.
- Exact reproduction fails (8 of 62 identical), but not because of the
  builder. Running `04`'s own original `build()` with the same seeds in
  four cells (arms A and C, c_bm 0.25, half-lives 0.1 and 0.5) gives
  exactly the builder's numbers (for example 0.064 and 0.390), and all
  four differ from the stored values (0.108, 0.402 at 0.5 week; 0.080,
  0.402 at 0.1 week against 0.082 and 0.448). Cause **not established**:
  the stored file does not reproduce on this host with `04` itself (R
  4.6.2, MASS 7.3.66, lme4 2.1.0, lmerTest 3.2.1). A version or
  random-number difference is plausible; I did not test it.
- Diagnosis of 2026-12-04 (one cell: arm A, Hybrid, c_bm 0.25, half-life
  0.1 week, seed 20261028, recursive carryover, `04`'s own functions,
  500 replicates compared with `replicates-reps500.rds`). Verified: 0 of
  500 replicate estimates match (largest difference 0.16) and the
  estimates correlate at 0.55, so the difference is in the simulated
  data, upstream of `lmerTest`; the cell's power agrees (0.080 stored,
  0.082 new). Inspected: between the commit that made the stored file
  (32389168e, 2026-10-07) and the current script (84fbeed95,
  2026-10-09), `04` changed only in the carryover default, the file tag,
  the output directory and the core count; the allocation logic did not
  change, so the script history does not explain the mismatch. Inferred,
  not tested: `MASS::mvrnorm` uses an eigendecomposition whose
  eigenvector signs and order depend on the LAPACK build, so the same
  seed gives the same normal numbers transformed differently. This fits
  partial correlation, matching distributions and agreement within Monte
  Carlo error. Not done: other cells, and any test of the eigenvector
  explanation. Consequence: exact reproduction of the stored `04` output
  is probably not possible on this host.
- Reading: statistical agreement, not draw-for-draw agreement.

**Item 1: Hendrickson's code, constant against decaying rule (the old
Table 'patch'): Hybrid, N = 70, c_bm = 0.25, 500 replicates, builder
data (compound symmetry, constant cross form, recursive carryover).**

| Half-life | Constant: power, new / old ($z$) | Decaying: power, new / old ($z$) |
|---|---|---|
| 0 | 0.662 / 0.668 (-0.2) | 0.644 / 0.668 (-0.8) |
| 0.1 | 0.086 / 0.126 (-2.1) | 0.660 / 0.638 (0.7) |
| 0.2 | 0.092 / 0.092 (0.0) | 0.626 / 0.656 (-1.0) |
| 1 | 0.060 / 0.094 (-2.0) | 0.494 / 0.462 (1.0) |

- Mean estimates, constant rule: -0.128, -0.027, -0.032, -0.027 (old
  -0.131, -0.028, -0.029, -0.033); decaying: -0.128, -0.128, -0.129,
  -0.108 (old -0.131, -0.129, -0.131, -0.107).
- The 4,000-replicate constant-rule cell at 0.1 week: 0.0925 (new) against
  0.0898 (stored 4,000-replicate run); the stored 500-replicate 0.126 was
  the high draw the old paper said it was.
- Two of eight 500-replicate cells lay at about 2 combined SE (both
  constant rule, both below the old value). The half-life 1 week pair was
  rerun with 4,000 replicates (seeds 20261401+.I, `--items 3`, output
  `item1-th1-reps4000.csv`): constant rule 0.085 (MCSE 0.004) against the
  old 0.094 ($z$ = -0.7); decaying rule 0.467 (MCSE 0.008) against 0.462
  ($z$ = 0.2). Mean estimates -0.030 and -0.106. The 500-replicate values
  (0.060 and 0.494) were therefore draws from the tails, and no
  discrepancy remains at 1 week (verified). The 0.1 week constant-rule
  cell had already been checked at 4,000 replicates (above); the 0.2 week
  cell agreed at 500 replicates and was not rerun.
- The old runs used the 58b32a9 generator's own random-number stream, so
  agreement here is statistical by design.

**What this supports.** The builder-based pipeline reproduces the old
paper's headline results within Monte Carlo error: constant coupling loses
almost all interaction power at any positive half-life, and decaying
coupling keeps it until the half-life reaches about a week.

**What it does not show.** No new evidence about the old results beyond
agreement, no test of the stress-test (study 2) cells or of A0 fitted
with `mmrm`, and no explanation of why the stored `04` output does not
reproduce exactly on this host.

## 7. Gaps between the current evidence and a general claim

1. **Single-design evidence.** All simulation results are for the
   Hybrid design and its comparators (open label, crossover, OL+BDC).
   A claim about crossover designs in general needs at least one
   standard design (for example 2x2 AB/BA or a multi-period design).
   Whether the closed-form paired-difference power result extends to
   those designs is **unverified**.
2. **Estimand specificity.** The closed forms are for the biomarker-
   by-treatment interaction. With a selectable estimand, the treatment
   effect, carryover parameters and correlation parameters each need
   their own demonstration, and the draft matrix in Section 6A has many
   'unknown' cells. Closed forms for these estimands may not exist; if
   not, the evidence for them is Monte Carlo only, and performance
   measures change from power to bias, coverage and RMSE. Paper 04
   (treatment main effect) and paper 02 (carryover sensitivity) hold
   related results that could be cited; whether they cover these cells
   is **unverified**.
2a. **Risk of breadth without depth.** A framework that covers four
   estimand families can end up asserting more than it demonstrates. A
   mitigation is to demonstrate each family on at least one failure
   mode and mark the remaining matrix cells as 'not studied'
   explicitly.
3. **Calibration.** Parameter values are labeled default, chosen or
   uncalibrated. A general framework can treat this as a reporting
   item, but the illustration will still rest on uncalibrated values.
4. **Prognostic biomarkers.** Excluded by assumption and delegated to
   paper 15. The general paper should state the exclusion in its
   scope.
5. **Mean versus covariance encoding.** The mean-moderation comparison
   was removed from paper 01 on 2026-10-07 and its matched-N figures
   have not been rerun. The framework must at least acknowledge that an
   interaction can be encoded in more than one way, without restoring
   the comparison.
6. **Length.** A general methods paper needs the derivations in an
   appendix and the Hybrid-specific material in supplements.

## 8. Material to cut, move or keep

**Keep in the main text (reframed):** the three requirements as a
general set of DGP desiderata; the decaying-correlation result; the
feasibility bound; the stop-instead-of-repair result; the reporting
checklist.

**Move to supplement:** the point-by-point comparison with Hendrickson's
code (or reduce to one case study); the separable cross-component
structure; optional features (measurement error, decay form, dropout);
the responder-class reading; the CSP 563 reanalysis.

**Reduce:** the prazosin and blood-pressure example to a motivating
paragraph with the explicit caveat that blood pressure is not an
established predictive biomarker.

**Open:** whether the Hybrid-specific planning sample sizes remain in
the paper or move to a companion software or planning note.

## 9. Open decisions

1. Scope of estimand: resolved in direction (selectable estimand,
   revision 2). Still open: the final menu, which estimands get a
   demonstration and which are only discussed, and how to handle the
   overlap with paper 04.
1a. Is a correlation parameter an estimand in its own right here, or a
   nuisance parameter whose misspecification is studied through its
   effect on another estimand? The matrix in Section 6A assumes both
   readings are needed; confirm.
1b. Is the estimand framework (E9(R1) attributes) to be used formally,
   or only as an organizing analogy?
2. Evidence base: add a standard crossover demonstration (new work), or
   argue generality from theory with Hybrid as the sole simulation?
3. Framing: drop the biomarker from the title and abstract, or keep it
   as the leading application?
4. Planning sample sizes: keep in this paper or relocate?
5. Hendrickson comparison: case study in the main text, or supplement?
6. Relationship to papers 02 (carryover sensitivity) and 15 (prognostic
   biomarkers): which results are cited and which are reproduced, to
   avoid duplicate claims?
7. Journal constraints: article type, word limit, supplement policy
   (to be checked, currently unverified).

## 10. Work plan

1. Resolve the Section 9 decisions with the author.
2. Check *Statistics in Medicine* scope and length requirements.
2a. Fix the estimand menu and fill the Section 6A matrix, marking each
   cell as derived, simulated, cited from another paper, or not
   studied.
3. Re-verify each Section 6 claim against its driver output and record
   the verified figure and the driver path.
4. If decision 2 is 'add a standard crossover', scope the extra
   simulation and closed-form extension before drafting.
5. Draft a section-level outline with target lengths.
6. Restructure `report.Rmd` section by section, rendering through
   `tools/render.sh` and running `perl tools/notation-lint.pl`.
7. Update the project CLAUDE.md and `analysis/report/NOTATION.md` if
   the paper's scope statement or vocabulary changes.

## 11. Scope of this document

Revision 3 adds Section 6B (extended to ten papers in revision 4). Its ten-paper table rests on full-text
extractions that were not independently checked, and the sample is a
convenience sample from the author's library.

The original scope, for Sections 1 to 10: based on reading the abstract, Background, requirements and Aims of
`report.Rmd`, its heading structure, and the project notes. The
Methods, Results, Discussion and appendices were not read in detail,
and no code or simulation was run. Section 6 statuses reflect that.

## Appendix A. Draft text for the manuscript: prior simulation studies

Draft only. Citation keys are entries of
`analysis/report/references.bib`. The wording follows the extraction in Section 6B and
inherits its limits: ten studies, a convenience sample, extractions
not independently checked. Items marked [verify] should be rechecked
against the papers before submission.

> **Prior simulation studies of crossover designs with carryover.**
> We reviewed ten simulation or analytic studies of crossover,
> N-of-1 and related designs in which carryover is considered
> [chen2014; blackston2019; carrozzoTwoArm2025; gartner2023; sturdevant2021;
> cruz2026; shi2024; grenet2020; percha2019; liao2023]. They were
> identified from our reference library and a limited web search, not
> by a systematic search, so we describe them as examples and make no
> claim about the literature as a whole.
>
> In these studies carryover entered the data-generating process as a
> term in the mean. It took the form of a fixed fraction of the
> preceding treatment effect [chen2014; carrozzoTwoArm2025], a fixed shift
> [blackston2019], a constant [shi2024], a linear decay over a stated
> period [sturdevant2021], an exponential wash-in and wash-out at fixed
> parameter settings [gartner2023; percha2019], lagged coefficients
> including a geometric curve [liao2023], or a smooth function of time
> within the period [cruz2026]. One analytic treatment assumed no
> carryover [grenet2020]. In none of these studies did carryover act
> through the covariance structure, and none varied a carryover decay
> rate or half-life over a grid [verify]. Autoregressive errors were
> simulated in two studies [chen2014; liao2023]; four used independent
> errors. The estimand was the treatment effect in seven studies, the
> carryover parameter or carryover functions in three
> [sturdevant2021; cruz2026; liao2023], a biomarker-by-treatment
> interaction in one [grenet2020], and a correlation parameter in one
> [liao2023]. We did not find a statement in any of them that the
> covariance matrix of the simulated data had been checked for
> validity [verify].
>
> Their conclusions about the effect of carryover differ. One study
> reported that carryover of 20% of the treatment effect had little
> influence on estimates [chen2014]. Others reported inflated type I
> error for N-of-1 and crossover designs [blackston2019] or lost power
> with type I error controlled only under a sign condition on the
> carryover [shi2024; carrozzoTwoArm2025]. A simulator study reported that
> adding blocks beyond four increased the effect of carryover on the
> estimate [percha2019]. These differences coincide with differences
> in how carryover was specified and analyzed, which is the reason we
> organize this paper around the choices a simulation makes and not
> around a single design.
>
> We follow the aims, data-generating mechanisms, estimands, methods
> and performance measures structure for simulation studies
> [morris2019simulation], and we treat the estimand as a choice made
> before the data-generating process is specified.

## Appendix B. Draft text for the manuscript: introduction

Draft only. Citation keys are entries of
`analysis/report/references.bib`. Voice follows `analysis/report/STYLE.md`. Items marked
[verify] rest on evidence with stated limits. The notes after the quoted
text give the source of each claim. Numbers are from Sections 6E, 6H and
6I and were computed with the published parameter values, N = 70 and
$c_{bm}$ = 0.25. The studies are exploratory.

> **1. Introduction**
>
> Crossover and N-of-1 designs estimate an effect from comparisons within a participant. When the effect of a treatment persists after withdrawal, the comparison in the next period is contaminated. This is carryover. A design that switches treatment without a washout meets it at every switch.
>
> Investigators plan such trials by simulation when the design, the carryover, and the analysis do not fit a standard power formula. A simulation can answer only the question that its data-generating process poses. It cannot show an effect that the process removes, and it cannot show a loss of power that the process creates. The choices made in writing the process therefore carry the result. We shall argue that these choices deserve the same care as the choice of analysis.
>
> Seven choices appear to matter most. The first is how the response is divided into processes. The second is where carryover enters, whether in the mean, in the effect, or in the dependence between visits. The third is how the correlation between visits is built. The fourth is how the effect modifier is encoded. The fifth is what the software does when an effect modifier is specified so strongly that the covariance matrix is not valid. The sixth is the design, including its schedule and its allocation to sequences. The seventh is which quantity the simulation is meant to estimate.
>
> What have others done? We reviewed ten simulation or analytic studies of crossover, N-of-1, and related designs in which carryover is considered [chen2014; blackston2019; carrozzoTwoArm2025; gartner2023; sturdevant2021; cruz2026; shi2024; grenet2020; percha2019; liao2023]. They came from our reference library and a limited web search, so we regard them as examples and make no claim about the literature as a whole. Where a study states how carryover entered, it was a term in the mean. In none of them did carryover act through the covariance structure, and none varied a decay rate or half-life over a grid [verify]. We found no statement that the covariance matrix had been checked for validity [verify].
>
> Their conclusions differ. One study reported that carryover of 20% of the treatment effect had little influence on the estimates [chen2014]. Others reported inflated type I error [blackston2019] or lost power [shi2024; carrozzoTwoArm2025]. These differences coincide with differences in how carryover was specified and analyzed. Unfortunately, the reports rarely give enough detail for the reader to separate the two.
>
> Hendrickson et al. [hendrickson2020] described a data-generating process that divides the response into a drug-response component, a placebo-response component, and a natural-history component. Each component has its own time clock. Carryover attaches to the drug-response component only. A biomarker effect is encoded as a correlation between the biomarker and that component. Dividing a response in this way is not new. Pharmacometric trial simulation and epilepsy trial simulators combine natural history, placebo response, and drug effect, although for other designs [wang2019; goldenholz2015]. Classical crossover models divide the response into direct, period, carryover, and subject terms, but on the analysis side [jones2014crossover].
>
> To the best of our knowledge, no other simulation framework for crossover or N-of-1 designs combines mechanism-specific processes, carryover on the drug process, and a predictive biomarker. We reached this view from a search of two bibliographic databases, and the search has limits that we describe in the supplement [verify]. We take the structure of the original DGP as our basis because it separates mechanisms that a crossover design confounds. We treat it as a framework for any crossover-type design and not as the description of one design.
>
> We make three contributions. First, we state the data-generating process as a set of independent choices. A single builder reproduces the original DGP and the package implementation exactly in the cases we tested. Second, we measure how selected choices change what a simulation shows. The measurements form a matrix of three designs and two estimands. The designs are a single-cycle crossover, a two-cycle crossover, and the Hybrid design. The estimands are the biomarker-by-treatment interaction and the treatment effect. Third, we propose what a simulation report should state.
>
> The same choices affect the two estimands differently. The original DGP keeps the biomarker-response correlation constant after first exposure. For the interaction, power at any half-life above zero was 0.18 to 0.20 in the single-cycle design, 0.093 to 0.096 in the two-cycle design, and 0.050 in the Hybrid design. Without carryover the corresponding values were 0.62, 0.74, and 0.72. When the correlation decays at a half-life of 0.5 week, power was 0.62, 0.73, and 0.63. Measured against the interaction during exposure, the expected value of the estimator was biased by 50%, 75%, and 100% under the original rule at every half-life from 0.1 to 2 weeks, and by 0.4%, 1.2%, and 9% under the decaying correlation at 0.5 week.
>
> The treatment effect behaves otherwise. Carryover biased the estimate of the drug effect during exposure. At a half-life of one week the bias was 4%, 12%, and 51% of that effect in the three designs. In the Hybrid design, 33 points of the 51 came from carryover and the remainder from the natural-history contrast. With no drug effect, that contrast rejected the null hypothesis in 36% of replicates under compound symmetry and in 17% under separable first-order autoregressive correlation. The two crossover designs show no such bias, because their mirror-image sequences cancel the time and expectancy contrasts.
>
> These studies are exploratory. We used the published parameter values, a total sample size of 70, and a biomarker-response correlation of 0.25, and we did not calibrate to a real trial.
>
> We begin in section 2 with the framework. In section 3 we discuss the choice of estimand. Section 4 presents the failure modes, each with a derivation and a numerical check. Section 5 gives a worked illustration, section 6 contains the reporting checklist, and section 7 discusses what the results show, the limits of the work, and the forms of carryover that we leave to future work.

### Notes on Appendix B

| Statement | Source | Status |
|---|---|---|
| Ten studies, carryover a term in the mean where stated, no covariance route, no half-life grid, no validity check; conclusions differ | Appendix A and Section 6B | Extractions were not independently checked; the sample is a convenience sample |
| The partition, the clocks, carryover on the drug process and the correlation encoding are Hendrickson et al.'s | Sections 6C and 6D | Inspected from the paper's description and the project's notes; the paper was not read in full |
| Pharmacometric and epilepsy simulators, classical crossover models | Section 6D | By abstract only; whether any carries separate placebo and carryover processes was not read |
| No other framework found | Section 6D (two databases, one screener, unmeasured recall) | The strongest statement the search supports; 'first' and 'novel' are not claimed |
| Interaction power, constant rule: 0.18 to 0.20, 0.093 to 0.096, 0.050 | Section 6H, closed form, E9, compound symmetry, half-lives 0.1 to 2 weeks | Verified against 5,000-replicate Monte Carlo; reproduced after the drivers were switched to the builder |
| No carryover 0.622, 0.738, 0.721; decaying rule at 0.5 week 0.615, 0.726, 0.631 | Section 6H table | Same |
| TE bias 4%, 12%, 51% at one week; 33 of the 51 points from carryover; null rejection 0.356 and 0.165 | Section 6H; the carryover share is the stored `carry_part` over the target (-0.333) | Verified; the target is this project's definition, not paper 04's |
| Builder reproduces the original DGP and the package | Section 6I | 288 cells exact against `04`; 15 package configurations and six shift cases to rounding error; the package comparison covers the refined construct and the listed options only |
| Section numbers in the last paragraph | Section 5 outline of this document | The outline may change |
| 'the search has limits that we describe in the supplement' | Section 6D limits (two databases, one screener, unmeasured recall) | The supplement does not exist yet; either write it or state the limits in the text |
| 'a limited web search' and 'reference library' as the source of the ten studies | Section 6B | As stated there |

**Not yet in the text.** The reporting checklist (contribution three) is
not drafted. The introduction promises it. The treatment-effect target
is not yet defined by paper 04. The mixed-model results (25% to 27%
rejection in the Hybrid design) are not in the introduction because the
arm has 300 replicates and a random intercept only.


## Appendix C. Draft text for the manuscript: section 2, the framework

Draft only, in the `use_rgtvoice` register. Citation keys are
entries of `analysis/report/references.bib`. Items marked [verify] rest on project records that were not
rechecked. Notation follows `analysis/report/NOTATION.md`. The text
follows the introduction in Appendix B, whose roadmap assigns section 2
to the framework and section 3 to the estimand.

**2. A framework for the data-generating process**

The introduction named seven choices that determine what a simulation can show. Six of them concern the process and the design and are taken up in this section. The seventh, the estimand, is the subject of section 3. We begin with the response model and proceed to carryover, the dependence between visits, the effect modifier, and feasibility.

**2.1 The response model**

We do not simulate the observed score as a single process. For participant $i$ at visit $t$ we write

$$
Y_{it} = BL_i - \left(BR_{it} + PB_{it} + TV_{it}\right),
$$

where $BL_i$ is the baseline level and a larger response lowers the score. The drug-response component $BR$ has a modified Gompertz mean $G(t_{od}; m, d, r)$ in the cumulative time on drug $t_{od}$, which restarts at zero when the drug is resumed. The placebo-response component $PB$ has a mean of the same family in the time under positive expectancy, multiplied by the design expectancy $\eta_t$, and a standard deviation of $\sigma_{PB}\eta_t$. The natural-history component $TV$ has a mean of the same family in the time in the trial. Each component therefore runs on its own clock, one driven by exposure, one by expectancy, and one by time alone. The model has no separate error term, since the component variances carry the residual variation.

This division follows Hendrickson et al. [hendrickson2020]. Its value for a crossover design is that the design confounds the three clocks in a known way. A simulation that keeps them apart can attach carryover to the drug and to nothing else. It can also score an estimator against a truth that is known for each component. We shall treat the three components as additive, although a product term for the drug and the placebo is a possible extension.

**2.2 Where carryover enters**

In the studies we reviewed, carryover was a term in the mean. We follow that convention for the drug-response component, and in section 2.4 we shall let it enter the dependence as well. At an off-drug visit after exposure, the anchored form of the mean is

$$
\mu_{BR,t} = \mu_{BR,\mathrm{last}}\, 2^{-t_{sd}/t_{1/2}} = \mu_{BR,\mathrm{last}}\, e^{-\lambda t_{sd}},
$$

where $\mu_{BR,\mathrm{last}}$ is the mean at the last on-drug visit, $t_{sd}$ is the time since discontinuation, $t_{1/2}$ is the half-life, and $\lambda = \ln 2 / t_{1/2}$. The original DGP applies the decay to the previous adjusted mean while $t_{sd}$ already accumulates the elapsed time. The elapsed time is then counted twice after the first off-drug visit in a run. We call this the compounding form. It lowers the carryover that a design carries. In our single-cycle, two-cycle, and Hybrid designs, the bias of the treatment effect at a two-week half-life was 29%, 17%, and 19% smaller than under the anchored form. Other decay families, such as linear or Weibull, may be substituted for the exponential. We use the exponential because it is tied to a half-life that can be varied over a grid.

**2.3 Dependence between visits**

The baseline, the biomarker, and the three components are drawn jointly from a multivariate normal distribution. The correlation matrix therefore carries two kinds of dependence. Within a component, the original DGP uses a common correlation $\rho_{cs}$ at every lag (compound symmetry). The alternative is first-order autoregressive correlation $\rho^{|w_t - w_s|}$ in calendar weeks. Between components, the correlation is $c_1$ at the same visit and $c_\times$ at different visits. It can be held constant at $c_\times$, decay as $c_\times \rho^{|w_t - w_s|}$, or follow the separable form $c_1 \rho^{|w_t - w_s|}$. In the separable form the response block is the Kronecker product $M = K \otimes A$ of the cross-component matrix $K$ and the temporal matrix $A$.

But does the choice matter? It does for two quantities. It changes the largest correlation that the matrix can support, as section 2.5 shows. It also changes the absolute power of every design. In our matrix, separable correlation lowered the interaction power without carryover from 0.62, 0.74, and 0.72 to 0.19, 0.39, and 0.33 in the three designs. The pattern across the rules for the effect modifier stayed the same.

**2.4 The effect modifier**

We consider a biomarker $B_i$ that modifies the drug response. The correlation encoding places the modifier in the covariance, as $\mathrm{Cor}(B_i, BR_{it}) = c_{bm} g_t$. The profile $g_t$ states how much of the on-drug correlation remains at visit $t$. The original DGP sets $g_t = 1$ wherever the mean drug response is not zero. Under carryover this holds at every visit after the first exposure, and we call it constant correlation after first exposure. The extended DGP sets $g_t = 1$ on drug, $g_t = \phi_t = e^{-\lambda t_{sd}}$ off drug after exposure, and $g_t = 0$ before the first exposure. We call this the decaying correlation. The mean-shift encoding leaves the covariance alone and adds $\beta_{bm}\sigma_{BR} z_i$ to $BR_{it}$ at on-drug visits, where $z_i$ is the standardized biomarker.

Unfortunately, the constant correlation removes most of the effect it is meant to carry. At a half-life above zero, interaction power under that rule fell to 0.050 in the Hybrid design and to 0.096 in the two-cycle design, against 0.72 and 0.74 without carryover. In the single-cycle design it fell to 0.18 to 0.20, against 0.62. We present the evidence in section 4. The biomarker may also correlate with the placebo response, the natural history, or the baseline. These correlations are confounds of the interaction and not part of it, and the framework treats them as separate settings.

**2.5 Feasibility**

A correlation matrix must be positive definite, and a strong effect modifier can violate this. For a given profile $\mathbf{g}$ the matrix is positive definite if and only if the correlation matrix $M$ of the components is positive definite and $c_{bm}^2\, \mathbf{g}^\top M^{-1} \mathbf{g} < 1$ (the Schur complement). The largest feasible correlation is therefore

$$
c_{bm}^{\ast} = \left(\mathbf{g}^\top M^{-1} \mathbf{g}\right)^{-1/2},
$$

taken as the minimum over the paths of a design. For the Hybrid design without carryover we computed $c_{bm}^{\ast} = 0.256$ under compound symmetry, 0.480 under separable correlation with $\rho = 0.7$, and 0.340 with $\rho = 0.9$. A simulation that specifies a correlation of 0.30 under compound symmetry has asked for a matrix that does not exist.

What the software does next is a choice. The original DGP repairs the matrix silently and the simulation proceeds on an altered matrix. The extended DGP stops. In our experience the repair is problematic, because an attenuated interaction can then be read as a loss of power [verify]. One further point needs care. The placebo component has zero variance at a visit with zero expectancy, so the matrix is singular there by construction. We check the positive-variance block only and leave the degenerate components at their means.

**2.6 The design as input**

A design enters through its visit schedule, its expectancy at each visit, and the drug state at each visit along each path. These give the clocks $t_{od}$, $t_{sd}$, and the time under positive expectancy, and so the means and the profile $g_t$. Participants are allocated to paths in fixed numbers, as in the original DGP. We have not examined dropout or randomized allocation in this paper.

**2.7 The choices together**

| Choice | Original DGP | Extended DGP | Other values |
|---|---|---|---|
| Components | $BR$, $PB$, $TV$ | same | any set that includes $BR$ |
| Carryover in the mean | compounding | anchored | other decay families |
| Correlation within a component | compound symmetry | first-order autoregressive | any function of the lag |
| Correlation between components | constant | separable | decaying or other |
| Effect modifier | constant correlation after first exposure | decaying correlation | mean shift; correlations with $PB$, $TV$, $BL$ |
| Invalid matrix | repair | stop | none |
| Design | schedule and paths | same | washout, several cycles |

A published matrix is one point in this space. We have written a builder that takes each choice as an argument. It reproduces the original DGP in 288 cells and the package implementation in the configurations we tested, to rounding error. The choice that governs which row of the table matters is the estimand, and we turn to it in section 3.

### Notes on Appendix C

| Statement | Source | Status |
|---|---|---|
| No separate error term; $Y = BL - (BR+PB+TV)$ | `R/generateData.R` (outcome is `BL - rowSums(components)`), and `build()`/`draw_path()` in `04` | Inspected. Section 6C writes an $\varepsilon$ term that the code does not have |
| Component means, clocks, SDs | `buildSigma()`, `04` `build()`, Section 6C | Inspected; the builder reproduces them to rounding error (Section 6I) |
| Anchored and compounding carryover forms; the double counting of elapsed time | Code comment in `buildSigma()` and `04`; Section 6H | Inspected |
| Compounding versus anchored difference in TE bias at 2 weeks: 29%, 17%, 19% | Section 6H (relative difference of the compounding bias from the anchored bias) | Verified in the 6H run; the text above says 'of the anchored value', which is how the percentage was computed |
| Separable correlation lowers no-carryover interaction power from 0.62, 0.74, 0.72 to 0.19, 0.39, 0.33 | Section 6H (CS against separable, E9, no carryover) | Verified; E9 only |
| Interaction power under the constant rule: 0.050, 0.096, 0.18 to 0.20, against 0.72, 0.74, 0.62 without carryover | Section 6H (E9, compound symmetry, half-lives 0.1 to 2 weeks) | Verified; the numbers replace an earlier looser phrase, 'almost indistinguishable from no interaction', which the single-cycle result does not support |
| Largest feasible correlation, Hybrid, no carryover: 0.256 (CS), 0.480 ($\rho$ 0.7), 0.340 ($\rho$ 0.9) | Computed with the builder on 2026-12-03 for the four Hybrid paths; the minimum over paths | Verified. The 0.474 in the project notes is a different design's value and was not recomputed |
| Repair makes an attenuated interaction look like lost power | Project notes (two paper 02 jobs) | [verify]; not rechecked here |
| Zero-variance placebo block at zero expectancy | `buildSigma()` comment and the 2026-10-26 note in the project guidelines | Inspected |
| Builder agreement: 288 cells, package configurations | Section 6I | Verified |
| 'In our experience the repair is problematic' | The author's voice register; not a measurement | Reword if a measurement is wanted |

**Gaps in the draft.**

- The dual-channel (combined) moderation is deliberately not
  mentioned. The project guidelines say paper 01 must not reference it
  (it belongs to paper 11). The general paper may revisit this, which is
  a decision for you.
- The introduction lists five choices and does not list the encoding of
  the effect modifier or the design. Section 2 treats both. The
  introduction should be amended to match.
- The product term for the drug and the placebo is mentioned without
  evidence that it has been examined.
- Section 4 is promised for the evidence on the constant rule. It does
  not exist yet.


### Citation keys (revision 19)

Keys in Appendices A to C now exist in `analysis/report/references.bib`
(ten entries added 2026-12-03; fields from Zotero, checked against
Crossref by DOI). Changes of key: `cruz2024` to `cruz2026` (the journal
version, *Statistics in Medicine* 2026; the arXiv record `SZ53S2VQ` is
dated 2024); `carrozzo2025` to `carrozzoTwoArm2025` (the existing
`carrozzo2025` entry has 'and others' and a shortened title and is used
by other manuscripts, so it was left alone); `jones2014` to
`jones2014crossover`; and 'pharmacometric records' to `wang2019` and
`goldenholz2015`. The other pharmacometric records of Section 6D are not
cited in the introduction.

**Points to check.**

- Zotero item `DEDFYGBL` (Blackston et al. 2019) carries the tag
  `FABRICATED-no-such-paper` and a Zotero citation key
  `chenComparisonAggregatedNof12020`. Crossref returns the paper under
  DOI 10.3390/healthcare7040137 with the same title and authors, so the
  tag appears to be wrong. I did not change it.
- Grenet et al.: Zotero lists the second author as Claire Blanc and
  Crossref as Corentin Blanc. The entry follows Crossref. Not resolved.
- Cruz et al.: the journal record lists Cruz, Melo, Mylona. Section 6B
  writes 'Cruz, Mylona and Melo', from the arXiv version.
- The entries were not compared with the PDFs.


## Appendix D. Draft text for the manuscript: section 3, the estimand

Draft only, in the `use_rgtvoice` register. Citation keys are entries of
`analysis/report/references.bib`. Items marked [verify] rest on sources
that were not rechecked. Notation follows `analysis/report/NOTATION.md`.
The text follows Appendices B and C.

**3. The estimand**

**3.1 Why the estimand comes first**

Section 2 described the process without saying what the simulation is meant to estimate. The omission was deliberate. A choice in the process may be a nuisance for one estimand, the target of a second, and unidentified under a third. We therefore fix the estimand before the process, following the structure of aims, data-generating mechanisms, estimands, methods, and performance measures [morris2019simulation]. The performance measures follow from the estimand. Size and power fit a test of a treatment effect or an interaction. Bias, coverage, and root mean square error fit the estimation of a half-life or a correlation.

**3.2 A menu of estimands**

We consider four families. The first is the treatment effect, the on-drug versus off-drug contrast. The second is the biomarker-by-treatment interaction. The third comprises the carryover parameters, namely the half-life, or the carryover effect at a stated washout length. The fourth comprises the correlation and variance parameters, namely the serial correlation, the intraclass correlation, the biomarker-response correlation, and the between-participant variance of the drug effect. The menu is not exhaustive.

For the treatment effect, the attributes named in the E9(R1) estimand framework are the population, the treatment, the variable, the handling of intercurrent events, and the summary measure. They map naturally onto a crossover design with carryover. Carryover and dropout play the role of intercurrent events. We have not checked this mapping against the guidance text [verify].

**3.3 The treatment effect is not one number**

Under carryover the drug effect is not a single quantity. It rises on the Gompertz curve, restarts at re-exposure, and decays after discontinuation. An analysis with one drug coefficient therefore targets some weighted average of a response that varies across visits. The working protocol for our treatment-effect study considers three definitions. The full-effect contrast is the reduction after long exposure. It is free of the design, but no design observes it. The second is the on-minus-off difference in the mean drug response over the design's own visits. The third restricts that difference to blinded visits, so that expectancy is matched.

The second and third definitions depend on the schedule. Two designs therefore have different estimands for the same drug. It follows that power can be compared across designs at a common drug response, but bias and coverage only against each design's own value.

We take the drug effect during exposure as the treatment effect. It is the mean drug response over the design's on-drug post-baseline visits. Its value was 6.70 in the single-cycle design, 3.88 in the two-cycle design, and 7.23 in the Hybrid design, and it does not change with the half-life or the carryover rule. This matches the usage in the earlier simulation studies we reviewed, where the effect is a constant parameter of the process. The on-minus-off contrast, which is the second definition above, is not a second estimand. It equals the treatment effect plus the carryover term, and we use it only to split the bias into carryover and the placebo and natural-history contrasts. In the Hybrid design the contrast was 4.83 at a half-life of one week, against 7.23 for the treatment effect. This choice differs from the working protocol for the treatment-effect study, which prefers the second definition as its estimand.

**3.4 The interaction: the process changes what the estimator returns**

We define the interaction as the slope of the on-drug drug effect on the standardized biomarker. In the data-generating process its value is

$$
-\,c_{bm}\,\frac{\sigma_{BR}}{\sigma_B}\; \bar g_{\mathrm{on}},
$$

where $\bar g_{\mathrm{on}}$ is the mean over the on-drug visits of the profile of the biomarker-response correlation, and $\sigma_B$ is the standard deviation of the biomarker. Every coupling rule we consider sets the correlation to $c_{bm}$ on drug, so $\bar g_{\mathrm{on}} = 1$ in units of $c_{bm}$ and the value is $-0.130$ at $c_{bm} = 0.25$. It does not depend on the rule, the half-life, or the design.

The estimator we study is the slope of the within-participant on-minus-off difference. Its expected value is

$$
-\,c_{bm}\,\frac{\sigma_{BR}}{\sigma_B} \sum_t a_t\, g_t,
$$

where $a_t$ is the contrast weight at visit $t$. The weights sum to $+1$ over the on-drug visits and to $-1$ over the off-drug visits. Under the original rule, $g_t = 1$ at every visit after first exposure, and the two sums cancel. Only the off-drug visits before first exposure, where $g_t = 0$, remain.

The stored values show the consequence. At $c_{bm} = 0.25$ and a half-life of 0.5 week, the expected value was 0.000 in the Hybrid design, $-0.065$ in the single-cycle design, and $-0.033$ in the two-cycle design. These are biases of 100%, 50%, and 75% of the target, and they are the same at every half-life from 0.1 to 2 weeks. With the decaying correlation the values were $-0.118$, $-0.130$, and $-0.129$, which are biases of 9%, 0.4%, and 1.2%, and with the mean shift there was no bias. In the Hybrid design every path starts on drug, so no off-drug visit precedes exposure and the cancellation is exact. We read the single-cycle and two-cycle values as the surviving contribution of the placebo-first path, which is an inference and not a separate test.

This changes how the loss of power should be described. Under the original rule the interaction is not detected less often because its value has changed. The value is fixed by the process, and the estimator returns a quantity that is smaller or zero. Power follows from that bias. We add a point of scale. The coefficient of a decayed drug indicator depends on the half-life at which the indicator is built, so it cannot be compared across analyses. The difference estimand avoids this.

**3.5 Carryover, correlation, and variance parameters**

The half-life is estimable only if the design has off-drug visits after exposure. We distinguish the half-life of the process from the half-life assumed by the analysis, and we do not treat the two as interchangeable. The performance measures are bias, root mean square error, and coverage. We have not simulated these estimands in this paper.

The correlation and variance parameters are second moments, and the covariance is the only channel that can carry them. The between-participant variance of the drug effect needs one further statement. A given design observes only an average of the drug effect over its exposure. The variance that an analysis can target is then the between-participant variance multiplied by the square of the design's average on-minus-off exposure weight. This derivation is in the working protocol and we have not rechecked it [verify].

**3.6 Which part of the process carries which estimand**

The estimand also decides whether its true value sits in the mean, in the covariance, or in either. A first moment sits in the mean. A second moment sits in the covariance. The interaction is exceptional, because the moderator is a random covariate, and under joint normality its conditional mean follows from the covariance. A correlation between the biomarker and the drug response and a mean shift by the standardized biomarker are then two parameterizations of the same on-drug conditional structure.

| Estimand | Carried by | Null for size | Performance measure |
|---|---|---|---|
| Average treatment effect | Mean of the drug response | Drug mean set to zero, variance kept | Size, power, bias |
| Interaction | Covariance (correlation) or mean (shift) | $c_{bm} = 0$ or shift of zero | Size, power |
| Carryover half-life | Mean; the correlation profile if a biomarker is present | Not a test | Bias, error, coverage |
| Correlation parameters | Covariance only | Not a test | Bias, error, coverage |
| Variance of the drug effect | Covariance (random effect), or a covariate-driven mean shift | Variance of zero | Bias, error, coverage |

The part that does not carry the estimand must still be valid. A treatment-effect simulation needs a covariance that is positive definite and realistic, since the covariance sets the variance of the contrast. In our Hybrid design, a natural-history contrast with no drug effect rejected the null in 36% of replicates under compound symmetry. With the estimand fixed, we turn in section 4 to the choices that distort it.

### Notes on Appendix D

| Statement | Source | Status |
|---|---|---|
| Menu of four families; performance measures fit the estimand | Section 6A | Proposed menu; not exhaustive |
| E9(R1) attributes and the mapping to carryover and dropout | Section 6A | Inferred; the guidance text was not read |
| Three definitions of the drug effect; schedule dependence; power comparable at a common drug response but bias and coverage only against each design's own value | `analysis/scripts/treatment-main-effect/00-ademp-protocol.md`, Section 4.1 | Inspected. The protocol is a planning document revised 2026-10-09; whether code now exists was not rechecked. Its values were computed there as arithmetic, not rerun here |
| Matrix target: mean drug response over on-drug post-baseline visits, 6.70, 3.88, 7.23 | Section 6H; `te-closed-form.csv` | Verified for the cells; the definition is this project's and differs from the protocol's second definition |
| Protocol definition 2 for our cells (the design contrast) | Section 6J: equals the treatment effect plus the stored `carry_part` | Verified identity on 72 cells; values in Section 6J. Used for bias decomposition, not as an estimand (decision confirmed 2026-12-03) |
| Estimator expected value (contrast weights summing to +1 and -1), cancellation under the constant rule; the INT target uses on-drug weights only | `path_moments()` in `01-e9-closed-form.R` (`gamma = -cbm * sd_BR / sd_B * sum(a * g)`) | Inspected; the stored slopes below are consistent with it |
| INT target -0.1302 in all 216 cells; step-rule bias 50%, 75%, 100% at every half-life 0.1 to 2; graded 0.4%, 1.2%, 9.4% at 0.5 | `matrix-cells/int-targets.csv`, from `37-int-on-drug-target.R` | Verified from stored closed-form means. The target is the DGP's own coupling on drug, not an independent measurement |
| Estimator expected values at $c_{bm}$ 0.25, half-life 0.5, compound symmetry, E9: step 0.000, -0.065, -0.033 (Hybrid, single, two-cycle); no carryover -0.130; graded -0.118, -0.130, -0.129; mean -0.130 | `matrix-cells/int-closed-form.csv`, column `mean`, read 2026-12-03 | Verified. The values are closed-form means, agreed with Monte Carlo in Section 6H |
| The single-cycle and two-cycle slopes are the surviving contribution of the placebo-first path | Section 6H explanation; the slopes are exactly one half and one quarter of the no-carryover value to three digits | Inferred; not tested separately |
| Coefficient of a decayed indicator depends on the analysis half-life | `analysis/scripts/treatment-main-effect/00-ademp-protocol.md`, 'The scale of a $D_{bc}$ coefficient' | Inspected |
| Variance of the design-averaged drug effect equals the between-participant variance times the squared average exposure weight | Protocol Section 4.3 | Reported there as derived; not rechecked |
| Section 3.6 table (channels by estimand) | The argument in conversation of 2026-12-03 | Inferred from model structure; only the treatment effect and the interaction rows were exercised by runs |
| Hybrid null rejection 36% under compound symmetry | Section 6H | Verified |

**Gaps in the draft.**

- Paper 04's estimand is not the one used in the matrix. A decision is
  needed between adopting the protocol's definition 2 and keeping the
  simpler target, and the cells would need recomputation for the former.
- Carryover-parameter, correlation, and variance estimands are described
  and not simulated.
- The E9(R1) mapping is a hypothesis.
- The introduction's list of five choices should add the effect-modifier
  encoding to match section 2.


## Appendix E. Draft text for the manuscript: section 7, future work on carryover forms

Draft only, in the `use_rgtvoice` register. This is the part of the
discussion that states what the framework does not cover, as agreed on
2026-12-03. Other limits (dropout, calibration, the estimand definition,
the mixed-model arm) are not included here.

**7. Discussion: carryover forms that the framework does not cover**

The framework contains several earlier carryover forms as special cases. With one visit per period and a constant drug effect, a fixed fraction of the previous period's effect corresponds to one half-life. That half-life is the period length divided by $\log_2$ of the reciprocal of the fraction. A constant carryover corresponds to a very long half-life, and the absence of carryover corresponds to a half-life of zero. We checked these three cases numerically for the mean in an example with alternating periods. This accounts for the forms in several of the studies we reviewed [chen2014; carrozzoTwoArm2025; shi2024].

Some forms are implemented as extensions (decay as a function of time since discontinuation, a distributed lag, a state model with separate wash-in and wash-out, and a Wiener-process drift). We checked each against its definition, but we did not use them in the matrix of section 4. Other forms are not covered, and we leave them to future work. We list three.

First, the outcome or the biomarker may not be normal. Examples are a threshold-crossing outcome [sturdevant2021] and a binary biomarker [grenet2020]. Our process is multivariate normal throughout.

Second, a design may compare two active treatments, each with its own carryover. This requires a second drug process with its own clocks, which the present construction does not provide.

Third, we have not examined whether the closed forms of section 4 extend to the cumulative and state forms, because the treatment-effect decomposition assumes that carryover is the off-drug part of the mean.

### Notes on Appendix E

| Statement | Source | Status |
|---|---|---|
| Fixed fraction, constant, and no carryover are reproduced for the mean | `analysis/scripts/quick-sim/carryover-closed-form/35-check-special-cases.R`: ABAB, one visit per period, constant effect 10; means 10, 2, 10, 2 (fraction 0.2), 10, 10, 10, 10 (very long half-life), 10, 0, 10, 0 (half-life 0) | Verified for the mean only; the covariance and the analysis were not part of the check |
| These forms are those of Chen and Chen, Carrozzo et al., and Shi and Ye | Section 6B extraction table | Inferred from the extraction; the papers were not rechecked for whether each form applies to both treatment orders. Blackston's fixed shift is similar but was not tested |
| Cumulative geometric lag gives 15 against 10 at the third visit | The same script, a toy geometric lag over earlier exposures | Verified for that toy form. Liao et al.'s lag coefficients are five shapes over seven lags; the toy is one geometric case and is not their model |
| Percha and Gärtner use a state model | Section 6B extraction table ('exponential wash-in and wash-out toward a target') | Inferred from the table; the instant-restoration case agreeing with the builder was verified in the same script |
| Our Gompertz curve restarts at zero on re-exposure | `path_clocks()`/`process_mean()` in `31-general-sigma-builder.R`; Section 6C | Inspected |
| Sturdevant and Lumley: linear decay and a threshold-crossing outcome; Cruz et al.: smooth time-varying carryover; Grenet et al.: binary biomarker | Section 6B | Extraction, not independently checked |
| Two active treatments need a second drug process with its own clocks | `path_clocks()` has one drug-state sequence | Inspected |



## Appendix F. Draft text for the manuscript: section 4, failure modes

Draft only, in the `use_rgtvoice` register. The text is in `analysis/report/01-dgp-mean-moderation-vs-mvn/report.Rmd`, section 4, and is reproduced here with its source notes.

# 4. Failure modes

Section 2 listed the choices that define the process, and section 3 fixed the two estimands. We now ask what each choice does to an estimate. We call a choice a failure mode when it moves the result of a simulation away from the quantity the simulation is meant to measure. The result may be a bias, a rejection rate that departs from its nominal value, or a covariance matrix that cannot exist. For each mode we state the choice, derive its consequence where a derivation is available, and give the numerical check.

## 4.1 The evidence and its limits

Unless we say otherwise, the results use the published parameter values, a total sample size of 70, a biomarker-response correlation $c_{bm} = 0.25$, and the three designs of the matrix: the single-cycle crossover, the two-cycle crossover, and the Hybrid design. The estimators are paired contrasts. For these the expected value and the power follow in closed form from the covariance matrix, and we computed them exactly. We checked the closed forms against Monte Carlo at 5,000 replicates per cell. For the interaction, 11 of 216 cells lay beyond two Monte Carlo standard errors, against about 10 expected. For the treatment effect, 4 of 144 lay beyond, against about 6 expected.

These checks have a limit. The closed form and the Monte Carlo draw on the same builder, so their agreement tests the algebra and not the process. The evidence for the process is of another kind. The builder reproduces the original code in 288 cells, the package implementation in the configurations we tested, and the generator of the carryover-sensitivity study in 120 cells, all to rounding error. In section 4.2 we add a Monte Carlo comparison with the published code itself.

A second limit concerns the analysis. A paired contrast is not the analysis we would recommend for a trial, and we return to this in section 4.7. A third concerns scope. We examined one parameter set, one value of $c_{bm}$, and no dropout.

## 4.2 Constant correlation after first exposure

**The choice.** The original process keeps the biomarker-response correlation at $c_{bm}$ at every visit where the mean drug response is not zero. Under carryover that is every visit after the first exposure, on drug or off. The extended process lets the correlation decay with time since discontinuation (section 2.4).

**What it implies.** The interaction, as defined in section 3.4, is the on-drug slope of the drug effect on the standardized biomarker, and it equals $-0.130$ at $c_{bm} = 0.25$ under every rule. The paired-contrast estimator has expected value

$$
-\,c_{bm}\,\frac{\sigma_{BR}}{\sigma_B} \sum_t a_t\, g_t ,
$$

where the weights $a_t$ sum to $+1$ over the on-drug visits and to $-1$ over the off-drug visits. If $g_t = 1$ at every on-drug and off-drug visit, the two sums cancel. In the Hybrid design every off-drug visit follows an exposure, so the cancellation is exact at any half-life above zero. The estimator then has expected value zero, and the power of its test equals the test size. In the crossover designs the placebo-first path has off-drug visits before any exposure, where $g_t = 0$. A fraction of the signal survives there.

**The numbers.** Table 1 gives the closed-form power and the bias of the expected value against the target, for compound symmetry.

| Rule for the correlation | Half-life (weeks) | Single cycle | Two cycle | Hybrid |
|---|---|---|---|---|
| No carryover | 0 | 0.622 / 0% | 0.738 / 0% | 0.721 / 0% |
| Constant after first exposure | 0.1 to 2 | 0.20 to 0.18 / 50% | 0.096 to 0.093 / 75% | 0.050 / 100% |
| Decaying | 0.5 | 0.615 / 0.4% | 0.726 / 1.2% | 0.631 / 9.4% |
| Decaying | 1 | 0.578 / 2.7% | 0.655 / 7.8% | 0.473 / 24.6% |
| Decaying | 2 | 0.480 / 8.8% | 0.488 / 22.4% | 0.278 / 44.9% |
| Mean shift | 0 to 2 | 0.59 to 0.53 / 0% | 0.70 to 0.67 / 0% | 0.68 / 0% |

Table 1. Power of the interaction test and relative bias of the estimator's expected value against the target. Cells show power / bias. Compound symmetry, $c_{bm} = 0.25$, $N = 70$, closed form.

Three features deserve comment. First, under the constant rule the bias is the same at every half-life from 0.1 to 2 weeks. The loss does not grow with the carryover, because the cancellation is exact as soon as the carryover is positive. Second, the loss is not a loss of the interaction. The target did not change, and the estimator stopped returning it. Third, the decaying rule is not free of bias. The estimator's off-drug visits retain part of the coupling at longer half-lives, so the bias rises from 9.4% at 0.5 week to 44.9% at 2 weeks in the Hybrid design. We read this as a property of the contrast and not of the process. An analysis that estimates the on-drug slope directly may avoid it, but we did not score such an analysis here.

**Independent check.** Do the numbers survive a run of the published code? In the Hybrid design the published code and analysis gave power of 0.668 without carryover, and 0.126, 0.092, and 0.094 at half-lives of 0.1, 0.2, and 1 week under the constant rule (500 replicates; Monte Carlo standard error about 0.013). The decaying correlation gave 0.638, 0.656, and 0.462. We redrew these cells from the builder and analyzed them with the published model. The results agreed within Monte Carlo error. At 1 week, 4,000 replicates gave 0.085 (standard error 0.004) under the constant rule and 0.467 (0.008) under the decaying rule. The agreement is statistical. The stored runs could not be reproduced draw for draw, even with the original script, on the machine we used [verify].

**Qualifications.** The value 0.050 is specific to the contrast that excludes the baseline visit. If the baseline is counted as off drug, power under the constant rule is 0.081 in the Hybrid design, and the published mixed model gives 0.08 to 0.11. 'Falls to near the test size' is accurate, and 'equals the test size' is not. The statement 'under any carryover' holds only for designs in which every off-drug visit follows an exposure. The mean-shift encoding is unaffected, because it acts only on drug.

**The lesson.** A rule that keys the correlation to whether the mean effect is nonzero cannot represent an effect that decays. The loss it produces depends on the design, through the placement of off-drug visits, and on how the analysis codes the drug indicator. We state the rule and not a number because the number is specific to our design and parameters.

## 4.3 Carryover bias in the treatment effect

**The choice.** Carryover enters the mean of the drug-response component. The treatment effect of section 3.3 is the mean drug response over the on-drug visits, which carryover does not change.

**What it implies.** The paired on-minus-off contrast has expected value equal to the design contrast. That is the treatment effect plus a carryover term, plus the contrasts of the placebo response and the natural history. We computed the three parts separately. The identity design contrast = treatment effect + carryover term held in all 72 drug cells, to $10^{-14}$.

**The numbers.** Table 2 gives the bias of the expected value against the treatment effect.

| Design | Treatment effect | 0.5 week | 1 week | 2 weeks |
|---|---|---|---|---|
| Single cycle | 6.70 | -0.04 (1%) | -0.27 (4%) | -0.89 (13%) |
| Two cycle | 3.88 | -0.07 (2%) | -0.46 (12%) | -1.33 (34%) |
| Hybrid | 7.23 | -2.23 (31%) | -3.69 (51%) | -5.57 (77%) |

Table 2. Bias of the expected value of the paired contrast against the treatment effect, by half-life. Compound symmetry, anchored carryover, relative bias in parentheses.

In the crossover designs all of the bias is carryover. In the Hybrid design it is not. At one week, 33 of the 51 points are carryover. The remaining 18 points, $-1.29$ in outcome units, come from the placebo and natural-history contrasts ($+0.07$ and $-1.36$), and this part does not depend on the half-life. The crossover designs have no such part, because their two sequences are mirror images and the time and expectancy contrasts cancel when the sequences are pooled. A design without that symmetry confounds the treatment effect with the natural history of the disease.

**Size.** The confound also appears under the null hypothesis. With no drug effect, the contrast test rejected in 0.016 of replicates in the single-cycle design and 0.032 in the two-cycle design, which is conservative. In the Hybrid design it rejected in 0.356 under compound symmetry and 0.165 under separable correlation, whatever the half-life. A random-intercept mixed model with a linear time term and the baseline row rejected in 0.25 to 0.27 of 300 replicates in the Hybrid design. That arm is small, and we treat it as indicative.

**Power is not the issue.** The treatment effect is large relative to its variance, and power is near 1 in all cells except the Hybrid design at two weeks (0.54). The threat to this estimand under carryover is bias and, in the Hybrid design, size. A report that gives power alone would miss both.

**Qualifications.** The three designs have different treatment effects, because the Gompertz response restarts at each on-drug block. Relative bias is the comparison that we can make across designs. The recommended analysis includes an expectancy term. That would remove part of the Hybrid bias, and we did not run it.

## 4.4 Compounding carryover

The original code applies the decay to the previous adjusted mean while the elapsed time already accumulates, so the elapsed time is counted twice after the first off-drug visit in a run (section 2.2). This lowers the carryover that a design carries. At a half-life of 2 weeks, the carryover bias of the treatment effect was 0.64 under the compounding form against 0.89 under the anchored form in the single-cycle design, 1.10 against 1.33 in the two-cycle design, and 3.46 against 4.28 in the Hybrid design. The relative differences were 29%, 17%, and 19%. We had expected the difference to be largest in the two-cycle design, and it was not. It appears to depend on the length of the off-drug block. A simulation that adopts the compounding form understates carryover by an amount that varies with the design, and it should say which form it uses.

## 4.5 Serial correlation structure

The choice of correlation within a component changes absolute power and the feasibility bound, and it leaves the pattern across rules intact. For the interaction without carryover, separable first-order autoregressive correlation lowered power from 0.62, 0.74, and 0.72 to 0.19, 0.39, and 0.33 in the three designs. Under separable correlation the constant rule still lost nearly everything, leaving 0.05 to 0.08 at 0.5 week. For the treatment effect, the null rejection in the Hybrid design was 0.356 under compound symmetry and 0.165 under separable correlation. These differences are large enough that a power statement without its correlation structure is not interpretable. They are also not evidence that one structure is correct. We have not calibrated either to a trial.

## 4.6 Infeasible effect sizes and silent repair

**The choice.** What the software does when the requested correlation does not define a valid covariance matrix.

**What it implies.** The largest feasible correlation in the Hybrid design without carryover is 0.256 under compound symmetry, 0.480 under separable correlation with a serial correlation of 0.7, and 0.340 at 0.9 (section 2.5). A simulation that asks for more has asked for a matrix that does not exist. The builder refuses it. At $c_{bm} = 0.5$ under compound symmetry without carryover, the smallest eigenvalue was $-0.25$ and the matrix was refused, and at 0.2 it was accepted.

**What the original code does.** It repairs the matrix and proceeds. We counted the matrices in the grid of Hendrickson et al. [@hendrickson2020] at effect sizes of 0.3 and 0.6, in four designs at half-lives of 0, 0.1, and 0.2 week. Of 54 matrices, 20 (37%) were replaced by a nearby valid matrix. At 0.3 the repair changed no correlation by more than 0.007, and we regard the results as those of the stated process. At 0.6 it lowered the on-drug correlation to 0.54 to 0.57 and moved other correlations by as much as 0.10. Those results describe a different process from the one stated. The count reproduced that of their code exactly. It comes from an earlier analysis and we did not rerun it here [verify].

**An interaction with the constant rule.** The constant rule passes more cells at positive half-lives, because a constant correlation does not switch between on-drug and off-drug visits. Those are the cells in which the estimator returns no interaction (section 4.2). A grid that survives its feasibility check under the constant rule is therefore not evidence that the design has power.

**A check on the grid.** In our re-run of the 75 cells of the original power grid, 62 were positive definite and 13 were refused, and the feasible set was the same as in the stored output. One example is the published construct at $c_{bm} = 0.3$ without carryover, with smallest eigenvalue $-0.038$.

## 4.7 The analysis model

The matrix arm uses paired-contrast estimators, whose behavior we know exactly. Do these stand in for the model a trial would use? Only in part. The mixed-model arm (random intercept, 300 replicates) differed from the closed-form power of the baseline-inclusive contrast by 0.03 on average (mean absolute difference 0.04), with a maximum of 0.13. The Monte Carlo standard error was about 0.03. We read that as agreement within noise and not as equivalence.

We took two further steps toward the recommended analysis. First, the fitting code of the carryover-sensitivity study (an AIC-chosen half-life with cluster-robust inference) ran on data from our builder. Under a common seed its estimate, p value, and selected half-life agreed with the study's own generator to below $10^{-6}$ in all 24 runs. That shows that a cell of the matrix can be analyzed with that model without changing its code. It says nothing about the model's size or power in the new cells. Second, the half-life in that model is chosen with the exponential form whatever the carryover form of the process, which is a mismatch a simulation of other forms should report.

A coefficient of a decayed drug indicator depends on the half-life at which the indicator is built. A power figure for that coefficient is a figure for a particular analysis half-life. We therefore state the analysis half-life separately from the half-life of the process.

## 4.8 Summary

| Failure mode | Estimand | Size of the effect (Hybrid unless stated) | Status of the evidence |
|---|---|---|---|
| Constant correlation after first exposure | Interaction | Bias 100%; power 0.721 to 0.050 | Closed form and Monte Carlo; published code reproduced within error |
| Decaying correlation at long half-lives | Interaction | Bias 9.4% (0.5 week) to 44.9% (2 weeks) | Closed form; one estimator |
| Carryover in the mean | Treatment effect | Bias 51% at 1 week (33 points carryover) | Closed form and Monte Carlo |
| Design asymmetry | Treatment effect | Bias $-1.29$ and null rejection 0.356 | Closed form and Monte Carlo; mixed model at 300 replicates |
| Compounding carryover | Treatment effect | 17% to 29% smaller bias | Closed form |
| Serial correlation structure | Both | Power 0.72 to 0.33; null rejection 0.356 to 0.165 | Closed form |
| Silent repair | Interaction | 37% of matrices repaired in one grid | Earlier count, not rerun |
| Analysis half-life | Interaction | Not measured | Not measured |

Table 3. Summary of failure modes. 'Closed form' means exact for the contrast estimator.

**What section 4 does not show.** We did not compute coverage for either estimand. We did not compute the Monte Carlo bias of the interaction against its target. Its bias is the closed-form expected value. We ran a single value of $c_{bm}$ and one parameter set, and we examined no dropout. We did not run the recommended analysis, with its expectancy term and cluster-robust errors, across the matrix. The carryover forms listed in section 7.4 were not used in these calculations.

### Notes on Appendix F

| Statement | Source | Status |
|---|---|---|
| Closed form against Monte Carlo: INT 11 of 216, TE 4 of 144 beyond 2 MCSE | Section 6H | Verified; both arms use the same builder, so agreement tests the algebra |
| Builder agreement: 288 cells (original), package configurations, 120 cells (paper 02 generator) | Sections 6I and 6L | Verified for mean and covariance only |
| Table 1 (power and bias, constant, decaying, mean shift) | Sections 6H and 6J; `int-closed-form.csv`, `int-targets.csv` | Verified; the mean-shift row gives power only from 6H and bias 0% from 6J |
| Hybrid off-drug visits all follow exposure, so the sums cancel | Section 6E; Appendix D, section 3.4 | Inspected |
| Published-code power 0.668, 0.126, 0.092, 0.094, and 0.638, 0.656, 0.462 | Section 6E; stored `graded-patch` output | Inspected stored output |
| Rerun from the builder: 4,000 replicates at 1 week, 0.085 and 0.467 | Section 6N, `item1-th1-reps4000.csv` | Verified; statistical agreement only. The reference to the supplement is not yet written |
| Exact 0.050 specific to E9; 0.081 with baseline off; mixed model 0.08 to 0.11 | Section 6E, qualification 1 | Verified for the Hybrid design |
| Table 2 and the 33 of 51 points split; PB +0.07, TV -1.36 | Section 6J | Verified from the closed form |
| Null rejection 0.016, 0.032, 0.356, 0.165; mixed model 0.25 to 0.27 | Section 6H | Verified; mixed model at 300 replicates, random intercept |
| Compounding against anchored at 2 weeks; 29%, 17%, 19% | Section 6H | Verified; the 6F prediction was not supported and the text says so |
| Separable correlation power 0.19, 0.39, 0.33; constant rule 0.05 to 0.08 at 0.5 week | Section 6H | Verified, E9 only |
| Feasibility ceilings and the refusal at c_bm 0.5 | Sections 6I and 2.5 | Verified |
| 20 of 54 matrices repaired; 0.007; 0.54 to 0.57; 0.10 | Pre-refactor report, section 'Repaired matrices in their grid' (archived) | Not rerun; marked [verify] in the text |
| 62 of 75 feasible; 13 refused; minimum eigenvalue -0.038 | Section 6N | Verified |
| Mixed-model difference 0.03, 0.04, 0.13 | Section 6H | Verified; 18 cells, 300 replicates |
| A4 fitting code on builder data, 24 runs to 1e-6 | Section 6M | Verified; equality on identical draws |
| Analysis half-life built with the exponential form | Section 6M (inspected `select_half_life_aic()`) | Inspected |

**Gaps in the draft.**

- Coverage was not computed. Monte Carlo bias of INT against its target was not computed.
- The 'earlier analysis' of repaired matrices should be rerun or cited from a stored file.
- Section 4.2 refers to the supplement for the comparison with the published code. The supplement does not exist.
- A4 was not run on the matrix.
- The summary table row 'Analysis half-life' has no measurement behind it.


## Appendix G. Draft text for the manuscript: section 5, worked illustration

Draft only, in the `use_rgtvoice` register. The text is in `analysis/report/01-dgp-mean-moderation-vs-mvn/report.Rmd`, section 5.

# 5. Worked illustration

We now use the framework for a planning question. The illustration is meant to show how the choices of section 2 enter a decision, and not to recommend a trial. The parameters are the published ones, they are not calibrated to any trial, and the estimators are those of section 4.

## 5.1 The question

A team plans a Hybrid trial of a drug with a putative predictive biomarker. In the Hybrid design every path starts on drug, so every off-drug visit follows an exposure. The team asks two questions. How many participants are needed for 80% power to detect the biomarker-by-treatment interaction at a biomarker-response correlation of 0.25, with a two-sided test of size 0.05? And what will the trial report as the treatment effect?

The team expects carryover but does not know its half-life. For a drug of short pharmacological action, such as prazosin, we take half-lives of 0.1 to 0.2 week as the plausible range. Longer values, up to 2 weeks, we treat as behavioral scenarios and label them so.

## 5.2 The choices

We follow the order of section 2 and record each choice, since each is a line of the report that section 6 will ask for.

| Element | Setting | Reason |
|---|---|---|
| Estimands | Interaction and treatment effect, as defined in section 3 | The two questions above |
| Components | $BR$, $PB$, $TV$ with the published parameters | Hendrickson et al. [@hendrickson2020] |
| Carryover | Anchored exponential, half-lives 0, 0.1, 0.2, 0.5, 1, 2 weeks | A grid, since the half-life is unknown |
| Correlation between visits | Compound symmetry and separable first-order autoregressive, serial correlation 0.8 | Both appear in the literature; absolute power differs (section 4.5) |
| Effect modifier | Constant correlation after first exposure (original), decaying correlation, and mean shift | The three rules compared in section 4.2 |
| Invalid matrices | Refuse | Section 2.5 |
| Analysis | Paired contrast on the biomarker | Closed form, exact (section 4.1) |

A feasibility check comes before any power calculation. The biomarker-response correlation of 0.25 lies just below the compound-symmetry bound of 0.256 for this design, and no cell of the matrix exceeded its bound at 0.25. Had the team asked for 0.30 under compound symmetry, the builder would have refused the matrix, and the calculation would stop there.

## 5.3 The interaction

At a total sample size of 70, the power of the interaction test depends on the rule, as Table 1 of section 4 showed. The team wants the sample size for 80% power. We computed it from the closed form by varying $N$ and holding the path proportions fixed. Table 4 gives the result for the Hybrid design.

| Rule | Correlation | 0 | 0.1 | 0.2 | 0.5 | 1 | 2 |
|---|---|---|---|---|---|---|---|
| Constant after first exposure | Compound symmetry | 85 | none | none | none | none | none |
| Constant after first exposure | Separable | 229 | none | none | none | none | none |
| Decaying | Compound symmetry | 85 | 85 | 87 | 104 | 151 | 285 |
| Decaying | Separable | 229 | 229 | 233 | 279 | 404 | 760 |
| Mean shift | Compound symmetry | 93 | 93 | 93 | 93 | 93 | 93 |
| Mean shift | Separable | 237 | 237 | 237 | 236 | 236 | 236 |

Table 4. Total sample size for 80% power of the interaction test in the Hybrid design, by rule, correlation structure, and carryover half-life (weeks, columns). 'None' means that no sample size up to 5,000 reaches 80% power, because the estimator has expected value zero. $c_{bm} = 0.25$, closed form.

Three points follow. First, the answer depends on the rule more than on any single number in it. A team that uses the original rule and any positive half-life would find that no sample size works, which is the failure of section 4.2 seen from the planner's side. A team that uses the decaying rule at 0.2 week would plan for 87 participants under compound symmetry. A team that uses the mean shift would plan for 93.

Second, the half-life matters from about 0.5 week onward. Under the decaying rule the sample size at 0.2 week is within 2 participants of the no-carryover value under compound symmetry. At 1 week it is 151, and at 2 weeks 285. The plausible pharmacological range of 0.1 to 0.2 week therefore costs almost nothing. The behavioral scenarios cost a great deal.

Third, the correlation structure matters more than the carryover. Separable correlation raised the sample size from 85 to 229 without carryover, a factor of 2.7. We do not know which structure holds for a given trial, and the team should report both.

The comparison with the other designs is informative. At a half-life of 0.5 week under the decaying rule, compound symmetry needed 108 participants in the single-cycle design, 84 in the two-cycle design, and 104 in the Hybrid design. Under separable correlation the figures were 458, 194, and 279. The ranking of the designs was the same under both structures, with the two-cycle design lowest. The gap was not. The single-cycle design needed 4% more participants than the Hybrid design under compound symmetry and 64% more under separable correlation. A planner who tested only one structure would misjudge that cost.

## 5.4 The treatment effect

The treatment effect is the mean drug response over the on-drug visits, 7.23 in this design. What does the paired contrast return? Table 5 gives the expected value at the half-lives of the team's plausible range.

| Half-life (weeks) | Expected value of the contrast | Bias | Relative bias | Of which carryover |
|---|---|---|---|---|
| 0 | 5.95 | -1.29 | 18% | 0 |
| 0.1 | 5.94 | -1.29 | 18% | 0.003 |
| 0.2 | 5.85 | -1.38 | 19% | 0.095 |
| 0.5 | 5.01 | -2.23 | 31% | 0.94 |
| 1 | 3.54 | -3.69 | 51% | 2.41 |

Table 5. Expected value of the paired contrast against the treatment effect of 7.23 in the Hybrid design, anchored carryover, compound symmetry. Carryover is the share of the bias due to the drug carried into off-drug visits, in outcome units.

Within the pharmacological range the bias is almost entirely the confound of the design, and not carryover. At 0.2 week carryover accounts for 0.095 of the 1.38 units. The remainder, $-1.29$, comes from the placebo and natural-history contrasts of an unbalanced design and is present with no carryover at all. Under the null hypothesis the contrast test rejected in 0.356 of replicates under compound symmetry and 0.165 under separable correlation, at every half-life. A team that attended only to carryover would conclude that a half-life of 0.2 week is harmless. In the interaction that is nearly true. In the treatment effect it is not, because the design contributes a bias of 18% of the effect that no half-life can remove.

## 5.5 What the illustration shows and what it does not

The illustration supports three statements. First, the sample size for the interaction is a function of choices that a report seldom states, namely the rule for the correlation, the correlation structure, and the half-life. Second, a half-life that is harmless for one estimand is not harmless for the other. Third, the cost of one design relative to another depends on the correlation structure.

It does not support a recommendation about any trial. The values are not calibrated. The paired contrast is not the analysis we would use in practice, and we did not run the recommended analysis. We computed the sample sizes in closed form and did not check them by simulation at the larger sizes. The path proportions were held fixed, so allocation rounding at each size is ignored. We did not model dropout, and a trial of 85 participants would lose some. Section 6 collects what a report of such a planning exercise should state.

### Notes on Appendix G

| Statement | Source | Status |
|---|---|---|
| Table 4: total N for 80% power of E9, by rule, construct and half-life | `41-worked-illustration-planning.R`; `matrix-cells/planning-n80-illustration.csv` | Computed from the stored closed-form cells (ncp, mean, residual variance); the function reproduces the stored power at N = 70 in all 108 cells to 1e-6. Not checked by simulation at the larger N. The path proportions are held fixed, so allocation rounding is ignored |
| 'None': step rule, positive half-life | Estimator expected value is zero in the Hybrid design (Section 6E) | Verified |
| Single-cycle, two-cycle, Hybrid at 0.5 week: 108, 84, 104 (CS); 458, 194, 279 (sep) | Same script and file | Computed |
| Table 5: expected value, bias, carryover part | `te-closed-form.csv`, Hybrid, CS, anchored, drug scenario (`estimate`, `bias`, `carry_part`) | Verified from the stored closed form |
| Null rejection 0.356 and 0.165 at every half-life | `te-closed-form.csv`, null scenario | Verified |
| 0.25 just below the CS bound 0.256; no cell above its bound | Sections 2.5 and 6H | Verified for the Hybrid design |
| Serial correlation 0.8 in both constructions | `RHO <- 0.8; C1 <- 0.2; CX <- 0.1` in `04-power-simulation.R`, used by the matrix | Inspected; the sep construct uses `dgp$RHO`. Not stated as 0.7 because the 0.7 value belongs to the refined process of paper 02 |
| Half-lives 0.1 to 0.2 week pharmacological (prazosin); longer values behavioral | Project guidelines (CLAUDE.md, 'Carryover half-life') | Stated there; the prazosin range was not rechecked |
| 'Every path starts on drug' in the Hybrid design | Appendix D, section 3.4 | Inspected |

**Gaps in the draft.**

- The sample sizes are closed-form only. A simulation at N near 85, 150 and 285 would confirm them.
- The recommended analysis (expectancy term, cluster-robust errors) was not used.
- The illustration has no dropout, no calibration, and one value of $c_{bm}$.
- The team is hypothetical. The text says so.


## Appendix H. Draft text for the manuscript: section 6, reporting checklist

Draft only, in the `use_rgtvoice` register. The text is in `analysis/report/01-dgp-mean-moderation-vs-mvn/report.Rmd`, section 6.

# 6. Reporting checklist

The failure modes of section 4 share a feature. Each one changes a result, and none of them is visible in a report that gives only a design, a sample size, and a power. We therefore propose a checklist of what a simulation report for a crossover-type design with carryover should state. The checklist follows the structure of aims, data-generating mechanisms, estimands, methods, and performance measures [@morris2019simulation]. Each item is tied to a failure mode or a choice that we examined. We did not derive the items from a survey of reports, and we have not tested the checklist with authors or reviewers.

## 6.1 The checklist

| # | Item | Guards against |
|---|---|---|
| **Aims and estimands** | | |
| 1 | The estimand or estimands, each with its definition and its true value in the simulated process. State whether the treatment effect is the effect during exposure or the on-minus-off contrast | Reading a bias against the wrong target (3.3, 4.3) |
| 2 | The performance measures, matched to the estimand: size and power for a test, bias, coverage, and error for an estimate | Reporting power for a quantity that is biased (4.3) |
| **Data-generating mechanism** | | |
| 3 | The components of the response, their clocks, and the mean functions with all parameter values. Label each value as published, chosen, or calibrated | Untraceable parameter values (2.1) |
| 4 | The carryover form (anchored or compounding), the decay family, and the half-life or grid of half-lives. Label long half-lives as behavioral scenarios | Understating carryover by a design-dependent amount (4.4) |
| 5 | The correlation within each component and between components, with parameters. If the structure was chosen for convenience, say so | Power that is not interpretable without its structure (4.5) |
| 6 | The encoding of the effect modifier, and its profile on drug, off drug after exposure, and before exposure. Give the true value of the interaction | A rule that cannot represent a decaying effect (4.2) |
| 7 | The feasibility bound for each design, and what the software did when a matrix was infeasible. Report the number of cells refused or repaired | Silent repair of the stated process (4.6) |
| 8 | The design: schedule, expectancy, path allocation, which visits are on drug, and whether every off-drug visit follows an exposure. State whether the sequences are mirror images | Confounding of the treatment effect with natural history (4.3) |
| 9 | Dropout and measurement error, or a statement that none was simulated | Silent omission (2.6) |
| **Methods** | | |
| 10 | The analysis in full: the contrast or model, its terms, random effects, residual correlation, the covariance estimator and degrees of freedom, and the software with versions | An analysis that cannot be rerun |
| 11 | How the baseline visit and the drug indicator were coded. State the analysis half-life apart from the process half-life, and whether it was chosen from the data | A power figure for one analysis half-life read as general (4.7) |
| 12 | For each estimator, the expected value against the target, in closed form where available. A report of power without this can hide a bias that causes the power loss | Loss that comes from the estimator, not the effect (4.2) |
| **Performance measures** | | |
| 13 | The number of replicates, the Monte Carlo standard error of each reported number, the seeds, and the platform. Results from different numerical libraries are not draw-for-draw identical | Differences that are Monte Carlo noise (4.1) |
| 14 | Size under a null with the drug effect set to zero and the variance kept, for each estimand that is tested | A confounded contrast that rejects without an effect (4.3) |
| 15 | A sensitivity grid over the half-life and the correlation structure, with the pharmacological and behavioral ranges shown separately | A conclusion that holds for one setting only (5.3) |
| **Verification** | | |
| 16 | How the generator was checked: against a reference implementation, with a negative control that the check can fail | A generator that differs from its description (4.1) |
| 17 | The closed form against Monte Carlo, where both are given | Algebra errors (4.1) |
| 18 | Limits: calibration, dropout, the carryover forms not covered, and the analyses not run | Claims beyond the evidence |

Table 6. Reporting checklist for simulation studies of crossover-type designs with anticipated carryover. The last column names the failure mode or choice that each item guards against, with the section in which it is examined.

Do all eighteen items belong in the main text? In our view they do not. Items 1, 2, 6, 7, 12, 13, and 14 belong in the methods or results, because a reader cannot interpret a power figure without them. The others can go to a supplement, provided the report says where.

## 6.2 An example

We apply the checklist to the illustration of section 5, as a methods paragraph. The data-generating process had three components with the published parameters, which are not calibrated to a trial. Carryover was anchored and exponential, with half-lives of 0 to 2 weeks, of which 0.1 to 0.2 week is pharmacological and the rest behavioral. The correlation within each component was compound symmetric or separable first-order autoregressive, with a serial correlation of 0.8. The correlation between the biomarker and the drug response was 0.25 on drug. It decayed at the half-life off drug after exposure and was zero before exposure, so the interaction target was $-0.130$ outcome units per standard deviation of the biomarker. The mean-shift encoding and the original constant rule were compared. A matrix that was not positive definite would have been refused, and none was at 0.25. The design was the Hybrid design, in which every off-drug visit follows an exposure and the sequences are not mirror images. Dropout was not simulated. The analysis was the paired contrast, and its expected value was computed in closed form against both targets. Power and sample size were computed in closed form and checked against Monte Carlo at a sample size of 70, with 5,000 replicates and a Monte Carlo standard error of at most 0.007. The treatment effect was reported with its bias and its size under the null.

That paragraph runs to about 230 words. It does not say how the closed forms were checked at larger samples, because they were not, and item 18 would require the report to say so.

## 6.3 Limits of the checklist

Three limits apply. First, the items come from the failure modes that we found, and other failure modes may exist, especially in the carryover forms that section 7.4 leaves out. Second, a checklist can be satisfied without improving a study, since a report can state a bad choice clearly. Third, items 12 and 16 assume that a closed form or a reference implementation exists. When neither does, the report should say what was used in their place.

### Notes on Appendix H

| Statement | Source | Status |
|---|---|---|
| Structure of aims, data-generating mechanisms, estimands, methods, performance measures | Morris, White and Crowther (`morris2019simulation`) | As cited in Appendix A; the paper was not reread for this draft |
| Each item's 'guards against' section | Sections 2 to 5 of the manuscript | Cross-referenced to the draft text; the checklist is derived from our failure modes, not from a survey of reports or from an existing guideline |
| Different numerical libraries give results that are not draw-for-draw identical | Project guidelines (CLAUDE.md, 'Simulation server') | Stated there; not retested |
| Example paragraph (section 6.2) | Section 5 settings; no cell exceeded the bound at 0.25 (Section 6H) | Consistent with Section 5; Monte Carlo standard error of at most 0.007 is the binomial value at power 0.5 with 5,000 replicates, computed here |
| Which items belong in the main text | The author's judgment, in the draft's voice | Proposal; no evidence |

**Gaps in the draft.**

- The checklist was not compared item by item with CONSORT, CENT, or other reporting guidelines, nor with ADEMP extensions. Whether it duplicates them is unknown.
- It was not tried on any published simulation report. A test on the ten reviewed studies would show which items they meet.
- Items 10 and 11 are generic and carry no failure mode of ours.


## Appendix I. Draft text for the manuscript: section 7, discussion

Draft only, in the `use_rgtvoice` register. The text is in `analysis/report/01-dgp-mean-moderation-vs-mvn/report.Rmd`, section 7. Subsection 7.4 is the former Appendix E text.

# 7. Discussion

## 7.1 What the results show

The matrix of three designs and two estimands gives three results. First, the two estimands respond to different choices. The interaction is sensitive to the rule for the biomarker-response correlation. The treatment effect is sensitive to carryover and to the symmetry of the design (sections 4.2 and 4.3). Second, in both cases the loss is a bias of the estimator against a fixed target. The target does not move. Under the original rule the interaction estimator returned 50%, 75%, and 100% too little in the three designs, and the power loss followed from that bias. Third, a value that is harmless for one estimand need not be harmless for the other. A half-life of 0.2 week changed the sample size for the interaction by 2 participants under compound symmetry. It left the treatment effect biased by 19% in the Hybrid design, almost all of it the confound of the design and not carryover (section 5).

## 7.2 Implications

**For planners.** We would advise fixing the estimand before the process, because a choice that is a nuisance for one estimand may be the target of another. A planner who reports power alone for a treatment effect would miss the bias and, in an unbalanced design, the size. A planner who tests one correlation structure may misjudge what a design costs. At a half-life of 0.5 week the single-cycle design needed 4% more participants than the Hybrid design under compound symmetry and 64% more under separable correlation (section 5.3). The half-life should be a grid, with the pharmacological and behavioral ranges shown apart.

**For those who write simulators.** The choices of section 2 should be arguments of one builder and not constants inside it. That makes each choice visible, and it allows the builder to be checked against a reference implementation. The check should include a negative control. We found that a control which changed one constant, or one decay form, was detected at once, and a check without such a control proves less. A matrix that is not valid should stop the run and be reported.

**For the literature.** Studies of carryover reached different conclusions (section 1). Our results suggest one mechanism. A carryover of the same size can leave an interaction test nearly unaffected and bias a treatment effect, or the reverse, depending on the rule and the design. We did not apply this to the reviewed studies, and we offer it as a hypothesis.

## 7.3 Limits

The evidence has the following limits.

1. *Calibration.* The parameter values are the published ones and are not calibrated to a trial. The sample sizes of section 5 describe the process, not a trial.
2. *Scope of the runs.* We examined one parameter set, one value of $c_{bm}$, a total sample size of 70 in the matrix, and no dropout. The sample sizes at other values were computed from the closed form and not simulated.
3. *The analysis.* The estimators are paired contrasts. We did not run the recommended analysis across the matrix. The mixed-model arm has 300 replicates and a random intercept only. The fitting code of the carryover-sensitivity study ran on our data, but we did not score its size or power in the new cells.
4. *Coverage.* We computed no coverage, and the bias of the interaction is the closed-form expected value, not a Monte Carlo estimate.
5. *The definition of the treatment effect.* We took the effect during exposure. The working protocol for the treatment-effect study uses the on-minus-off contrast. Against that contrast the bias at one week was 0%, 0%, and 27% in the three designs, in place of 4%, 12%, and 51%. The numbers in section 4.3 depend on this choice, and we have stated it, but the reader who prefers the contrast should expect a different table.
6. *The encoding of the effect modifier.* We considered the correlation encoding and the mean shift. Under joint normality they describe the same on-drug conditional structure (section 3.6). We did not rerun the comparison of the two at matched sample sizes, and we make no claim about which is preferable in general.
7. *Predictive biomarkers only.* The biomarker was correlated with the drug response and not with the baseline, the placebo response, or the natural history. Correlations with these are confounds of the interaction. They need their own settings, and we leave them to separate work.
8. *The prior studies.* The ten studies are a convenience sample. We describe them as examples and make no claim about the literature as a whole.
9. *The published code.* Our Monte Carlo agreement with it is statistical. The stored output of the original script did not reproduce draw for draw on the machine we used, even when we ran that script, and we did not establish the cause [verify].

## 7.4 Carryover forms that the framework does not cover

The framework contains several earlier carryover forms as special cases. With one visit per period and a constant drug effect, a fixed fraction of the previous period's effect corresponds to one half-life. That half-life is the period length divided by $\log_2$ of the reciprocal of the fraction. A constant carryover corresponds to a very long half-life, and the absence of carryover corresponds to a half-life of zero. We checked these three cases numerically for the mean in an example with alternating periods. This accounts for the forms in several of the studies we reviewed [@chen2014; @carrozzoTwoArm2025; @shi2024].

Some forms are implemented as extensions (decay as a function of time since discontinuation, a distributed lag, a state model with separate wash-in and wash-out, and a Wiener-process drift). We checked each against its definition, but we did not use them in the matrix of section 4. Other forms are not covered, and we leave them to future work. We list three.

First, the outcome or the biomarker may not be normal. Examples are a threshold-crossing outcome [@sturdevant2021] and a binary biomarker [@grenet2020]. Our process is multivariate normal throughout.

Second, a design may compare two active treatments, each with its own carryover. This requires a second drug process with its own clocks, which the present construction does not provide.

Third, we have not examined whether the closed forms of section 4 extend to the cumulative and state forms, because the treatment-effect decomposition assumes that carryover is the off-drug part of the mean.

## 7.5 Conclusions

Three points are to be emphasized. First, the choices of a data-generating process carry the result of a simulation of a crossover-type design, and they deserve the same care as the choice of analysis. Second, the choices act on the two estimands differently, so the estimand should be fixed first and the report should give bias and size as well as power. Third, a report should state the choices of section 2 and the checks of section 6, since a reader cannot interpret a power figure without them. The values in this paper are uncalibrated, and we regard them as an illustration of the method and not as a planning guide.

### Notes on Appendix I

| Statement | Source | Status |
|---|---|---|
| Seven choices in the introduction and section 2 | Section 2.7 table (components, carryover, within and between correlation, effect modifier, invalid matrix, design) plus the estimand | The seven are a regrouping of the six rows of the table and the estimand; the list in the introduction merges the two correlation rows |
| 50%, 75%, 100% too little; 19% bias at 0.2 week; sample size within 2 participants | Sections 6J and 6H; Table 5 of the draft; `planning-n80-illustration.csv` (CS, graded: 85 against 87) | Verified from stored closed forms |
| Single-cycle needed 4% and 64% more than Hybrid at 0.5 week | `planning-n80-illustration.csv`: CS 108 and 104; sep 458 and 279 | Computed. **This corrects Section 5.3 of the first draft**, which said the ranking of designs depended on the structure. The ranking is the same (two-cycle lowest); the gap differs. Appendix G has been corrected |
| Bias against the design contrast 0%, 0%, 27% at one week | Section 6J table | Verified |
| Under joint normality the two encodings are the same on-drug conditional structure | Appendix D, section 3.6 | Inferred from model structure |
| Negative control detected a changed constant or decay form | Section 6L (0.0205 covariance difference; mean difference 2.55) | Verified in that check |
| Hypothesis that differing conclusions in the literature arise from rule and design | Section 6B and the matrix | Hypothesis; the reviewed studies were not tested against it |
| The stored output of the original script did not reproduce on this host | Section 6N | Verified; cause not established; marked [verify] |
| Prognostic biomarkers delegated to separate work | Section 7 gap 4 of this document | The text says 'separate work' and names no paper |

**Gaps in the draft.**

- Section 7.2 gives advice (for planners, simulator authors) that rests on one design set and uncalibrated values.
- The abstract is not written.
- The conclusion repeats earlier points and adds no new result.


## Appendix J. Draft text for the manuscript: abstract

**Background.** Trials with carryover are planned by simulation, and a simulation shows only what its data-generating process (DGP) allows. We identify the DGP choices that change what a simulation shows, for the treatment effect and for the biomarker-by-treatment interaction.

**Methods.** We reviewed ten simulation studies. A DGP builder with seven choices as arguments matched the original code, a package, and a second generator to rounding error. We computed closed-form results, confirmed by Monte Carlo (5,000 replicates), for a single-cycle crossover, a two-cycle crossover, and a Hybrid design (published parameters, N = 70).

**Results.** None of the reviewed studies varied the half-life over a grid or checked the covariance matrix. Holding the biomarker-response correlation constant after first exposure biased the interaction estimator by 50%, 75%, and 100% in the three designs at every half-life from 0.1 to 2 weeks, and Hybrid power fell to 0.050. A decaying correlation restored power at 0.1 to 0.2 week. The treatment effect was biased by 4%, 12%, and 51% at a half-life of 1 week. The Hybrid design carried a further 18% bias from natural history and rejected a true null in 36% (compound symmetry) or 17% (separable correlation) of replicates. For 80% power for the interaction at 0.2 week, 87 participants were needed under compound symmetry and 233 under separable correlation.

**Conclusions.** The estimand should be fixed before the DGP, and reports should give bias and size as well as power. We propose an 18-item checklist. Parameter values are not calibrated to a trial.

**Keywords:** crossover design; N-of-1 trial; carryover; simulation; data-generating process; effect modifier

### Notes on Appendix J

| Statement | Source | Status |
|---|---|---|
| Ten studies; none varied the half-life over a grid or checked the covariance matrix | Appendix A | Convenience sample; marked [verify] in the body, not in the abstract |
| Builder matched the original code, a package, and a second generator | Sections 6I and 6L | Mean and covariance only |
| Closed forms confirmed by Monte Carlo at 5,000 replicates | Section 6H | 11 of 216 and 4 of 144 cells beyond 2 MCSE |
| Biases 50%, 75%, 100%; power 0.050; restoration at 0.1 to 0.2 week | Sections 6E, 6H, 6J | Verified from stored closed forms |
| Treatment-effect bias 4%, 12%, 51%; further 18%; null rejection 36% and 17% | Section 6J; 6H | Verified; 16.5% rounded to 17% |
| 87 and 233 participants | `planning-n80-illustration.csv`, Hybrid, graded, half-life 0.2 | Computed from the closed form; not simulated at those N |
| 18-item checklist | Section 6, Table 6 | Proposal, untested |

The abstract has 246 words without headings and keywords. Structured, impersonal passive voice, as the journal genre expects; the `use_rgtvoice` register is not applied to the abstract.


## Appendix K. Draft text for the manuscript: section 2.8, earlier processes as special cases

Draft only, in the `use_rgtvoice` register. The text is in `analysis/report/01-dgp-mean-moderation-vs-mvn/report.Rmd`, section 2.8. The first paragraphs of section 7.4 were replaced by a pointer to it.

## 2.8 Earlier data-generating processes as special cases

We call the framework a generalization in a limited sense. For a given earlier process, we ask whether some setting of the seven choices produces the same mean and covariance structure. Where it does, the earlier process is a special case. We distinguish two kinds of support. A form is *checked* if we compared the builder's output with the form's definition written out directly. A form is *not tested* if it may be representable and we did not try. A form is *not covered* if the builder cannot produce it. Checking a form against its definition is not the same as reproducing a study. For that we would need the study's parameters and code, and we did not attempt it.

**Hendrickson's process.** The original DGP is one setting of the seven choices. It uses the published schedule and clocks, the components $TV$, $PB$, and $BR$ with Gompertz means, compounding carryover, compound symmetry within a component, a constant correlation between components ($c_1 = 0.2$ at the same visit and $c_\times = 0.1$ elsewhere), a step rule for the biomarker-response correlation, and silent repair of an invalid matrix. The builder reproduces the script that implements this setting in 288 cells, with a largest difference of zero. We compared that script with the published code in two ways. First, data drawn from the builder and analyzed with the published model gave power within Monte Carlo error of the published code in the cells we reran (section 4.2). Second, an earlier count of invalid matrices in the published grid agreed exactly with the published code [verify]. We did not compare the published code's covariance matrices with the builder's directly. The extended DGP of section 2.7 changes five of the seven settings: carryover, the correlation within a component, the correlation between components, the rule for the biomarker, and the treatment of an invalid matrix.

**The ten reviewed studies.** Table 7 gives the setting of the builder that corresponds to the carryover form of each study, and the level of support. The table concerns the mean and the covariance. It does not concern the analysis, which differs among the studies and which the builder does not change.

| Study | Carryover form in the study | Setting in the builder | Support |
|---|---|---|---|
| Chen and Chen [@chen2014] | Fixed 20% of the previous period's effect; compound symmetry or first-order autoregressive errors | Half-life equal to the period length divided by $\log_2 5$; either correlation structure | Mean form checked; correlation structures as in the original construct; their designs not run |
| Carrozzo et al. [@carrozzoTwoArm2025] | Fixed 10% of the treatment effect; independent errors | The same relation with a fraction of 0.1; no correlation between visits | Mean form checked at a fraction of 0.2 only; independent errors not tested |
| Shi and Ye [@shi2024] | Constant carryover; intraclass correlation | A very long half-life; compound symmetry | Mean form checked; their two-period designs not run |
| Blackston et al. [@blackston2019] | Fixed additive shift after a new therapy, no decay | A constant carryover resembles it, but a shift of fixed size does not scale with the drug effect | Not tested |
| Gärtner et al. [@gartner2023] | Exponential wash-in and wash-out at two settings; baseline drift and noise | State model with separate time constants | State model checked against its recursion; their parameters and drift not tested |
| Percha et al. [@percha2019] | Exponential wash-in and wash-out; Wiener-process drift and noise | State model and a Wiener covariance | Each checked against its definition; their combination not tested |
| Sturdevant and Lumley [@sturdevant2021] | Linear decay over a stated period; threshold-crossing outcome | Linear decay scaled to a half-life (a washout length needs conversion), or a function | Mean form checked; the outcome is not covered |
| Cruz et al. [@cruz2026] | Smooth functions of time within a period | A function of time since discontinuation | Accepted as a function; their functions not tested |
| Liao et al. [@liao2023] | Lagged effects over seven lags; autoregressive errors | A distributed lag; first-order autoregressive correlation | Lag checked against direct convolution, with one geometric case; their five shapes not run |
| Grenet et al. [@grenet2020] | No carryover; binary biomarker; compound symmetry | A half-life of zero; compound symmetry | No carryover checked; the binary biomarker is not covered |

Table 7. Carryover forms of the reviewed studies and their setting in the framework. 'Checked' means compared with the form's definition written out directly. The study entries come from our extraction of the papers, which was not independently checked.

Three points follow. First, none of the ten studies was reproduced with its own parameters and code. Doing so would test their results, and that is a different task. Second, eight of the ten forms were checked against their definitions, and the carryover checks cover the mean in every case and the covariance of the Wiener form. The correlation structures of three studies are the compound symmetry and autoregressive constructs of section 4.1. The remaining two are not tested (Blackston) or accepted as an arbitrary function (Cruz). Third, we ran no check of one study's form in combination with another's, so a claim about a combination is unsupported. The forms that the framework does not cover are listed in section 7.4.

### Notes on Appendix K

| Statement | Source | Status |
|---|---|---|
| Hendrickson's DGP as one setting of seven choices | 'Seven independent choices' table in Section 6I (Published column) | Inspected; `04` arm A with `carryover = 'recursive'` |
| Builder reproduces that setting in 288 cells, largest difference zero | `32-check-general-builder.R`, Section 6I | Verified |
| Power within Monte Carlo error of the published code | Section 6N, items 1 and 2 | Verified; statistical, not draw for draw; stored 04 output did not reproduce on this host |
| Earlier count of invalid matrices agreed exactly with the published code | Archived pre-refactor report, 'Repaired matrices in their grid' | Not rerun; marked [verify] |
| Published code's covariance matrices not compared directly with the builder | Absence of such a check in Sections 6I and 6N | Stated as a limit |
| Table 7, columns 2 | Section 6B extraction table | Extracted, not independently checked |
| Fixed fraction, constant, none | `35-check-special-cases.R` (fraction 0.2 only) | Verified for the mean in one alternating example |
| Linear decay, state, lag, Wiener | `36-check-extended-forms.R` | Verified against direct formulas; the lag check is a geometric case |
| Linear decay needs conversion from a washout length | Section 6K limits | Inspected |
| Blackston's shift not tested; Cruz's functions accepted as arbitrary function | Appendix E notes; `decay` accepts any function (Section 6K) | Inspected; not tested |
| Grenet's binary biomarker not covered | Section 6K ('Not implemented') | Verified absence |
| Five of seven settings differ between published and refined | Section 6I table | Inspected |
| Eight of ten forms checked against definition | Count from Table 7 | Derived from the table |

**Gaps in the draft.**

- No study was reproduced with its own parameters or code.
- Designs of the ten studies (AB/BA, three- and four-cycle N-of-1, parallel group, 120 daily measurements) were not run through the builder.
- Independent errors (Carrozzo, Cruz, Sturdevant, Blackston) are assumed representable by zero correlation between visits, not tested.
- The earlier repair count should be rerun or cited from a stored file.


## Appendix L. Draft text for the manuscript: section 3.7, estimators and closed forms

Draft only, in the `use_rgtvoice` register. Derivations are in the main text at the user's request (2026-12-04).

## 3.7 The estimators and their closed forms

Both estimands are estimated here from a paired contrast, and power is computed from the distribution of that contrast. We state the results and derive them in this section, because section 4 rests on them.

**The contrast.** Let $S_{it} = TV_{it} + PB_{it} + BR_{it}$ be the summed response of participant $i$ at post-baseline visit $t$, so that $Y_{it} = BL_i - S_{it}$. On a path $p$, let $a_t = 1/n_{on}$ at the on-drug visits and $a_t = -1/n_{off}$ at the off-drug visits, where $n_{on}$ and $n_{off}$ count the post-baseline visits of that path. The weights sum to zero, so the baseline level cancels and

$$
\Delta_i = \sum_t a_t Y_{it} = -D_i, \qquad D_i = \sum_t a_t S_{it}.
$$

The estimator of the treatment effect is the mean of $D_i$, the on-minus-off improvement. The estimator of the interaction is the least-squares slope of $\Delta_i$ on the biomarker $B_i$. We call the contrast E9 when it uses the post-baseline visits only. A variant, E9b, counts the baseline as one more off-drug visit, as the published analysis does.

**Mean and variance.** Let $\boldsymbol{\mu}_S$ and $\Sigma_S$ be the mean and covariance of $(S_{it})_t$. Then

$$
\mathbb{E}[D] = \mathbf{a}^\top \boldsymbol{\mu}_S, \qquad \mathrm{Var}(D) = \mathbf{a}^\top \Sigma_S\, \mathbf{a},
$$

whatever the structure of $\Sigma_S$. Under compound symmetry with common correlation $\rho_{cs}$ and cross-component correlations $c_1$ (same visit) and $c_\times$ (other visits), write $m_1 = \sum a_t$, $m_2 = \sum a_t^2$, $m_\eta = \sum a_t \eta_t$, $m_{\eta\eta} = \sum a_t^2 \eta_t^2$, and $m_{2\eta} = \sum a_t^2 \eta_t$, with $\eta_t$ the design expectancy. Then

$$
\begin{aligned}
\mathrm{Var}(D) = {} & (\sigma_{TV}^2 + \sigma_{BR}^2)\big[\rho_{cs} m_1^2 + (1 - \rho_{cs}) m_2\big]
 + \sigma_{PB}^2 \big[\rho_{cs} m_\eta^2 + (1 - \rho_{cs}) m_{\eta\eta}\big] \\
& + 2\sigma_{TV}\sigma_{BR}\big[c_\times m_1^2 + (c_1 - c_\times) m_2\big]
 + 2(\sigma_{TV} + \sigma_{BR})\sigma_{PB}\big[c_\times m_1 m_\eta + (c_1 - c_\times) m_{2\eta}\big].
\end{aligned}
$$

For E9, $m_1 = 0$. Under the separable form of section 2.3, $\mathrm{Cov}(S_t, S_s) = (\mathbf{s}_t^\top K \mathbf{s}_s) A_{ts}$, with $\mathbf{s}_t$ the vector of component standard deviations at visit $t$, and the variance is the corresponding double sum.

**The half-life does not enter the variance.** In the expression above no term depends on $t_{1/2}$. The half-life enters the response block neither through a variance nor through a correlation. It enters through the means $\boldsymbol{\mu}_S$, and under the correlation encoding through the profile $g_t$ of the correlation between the biomarker and the drug response. Hence $\mathrm{Var}(D)$ is free of the half-life. The argument holds for matrices that are not repaired. A repair changes the response block, and the change depends on the half-life through the profile.

**The slope.** Only $BR_t$ is correlated with $B$, with $\mathrm{Cov}(BR_t, B) = c_{bm} g_t \sigma_{BR}\sigma_B$. Therefore $\mathrm{Cov}(\Delta, B) = -\sum_t a_t\, c_{bm} g_t \sigma_{BR}\sigma_B$, and the population slope of $\Delta$ on $B$ is

$$
\beta = -\,c_{bm}\,\frac{\sigma_{BR}}{\sigma_B} \sum_t a_t g_t = -\,c_{bm}\,\frac{\sigma_{BR}}{\sigma_B}\,(1 - \bar g_{\mathrm{off}}),
$$

where the second form uses $g_t = 1$ on drug and $\bar g_{\mathrm{off}}$ is the mean of $g_t$ over the post-baseline off-drug visits. The slope is specific to a path. The pooled slope is the allocation-weighted average over paths. The residual variance of the slope regression is $\sigma_\Delta^2 = \mathrm{Var}(D) - \beta^2\sigma_B^2$. For E9b the baseline carries weight $-1/(n_{off}+1)$ and a profile value of zero, so the factor $1 - \bar g_{\mathrm{off}}$ becomes $1 - n_{off}\bar g_{\mathrm{off}}/(n_{off}+1)$.

**Power within a path.** Given the biomarker values of the $n$ participants on a path, $\Delta$ is normal with a mean that is linear in $B$ and a residual variance $\sigma_\Delta^2$ that does not depend on $B$. The least-squares slope is then exactly normal, and its $t$ statistic is exactly noncentral $t$ with $n - 2$ degrees of freedom and noncentrality $\lambda = \beta\sqrt{SS_B}/\sigma_\Delta$, where $SS_B = \sum_i (B_i - \bar B)^2 \sim \sigma_B^2 \chi^2_{n-1}$. Power is the tail probability

$$
\Pr\big(|T_{n-2}(\lambda)| > t_{n-2,\,1-\alpha/2}\big),
$$

averaged over the law of $SS_B$. The profile $g_t$ enters only through $\beta$, that is, through $\bar g_{\mathrm{off}}$, and through $\sigma_\Delta^2$, which depends on $g_t$ only through $\beta$. The power of a path depends on the correlation profile only through the gap $1 - \bar g_{\mathrm{off}}$.

**Power for the pooled statistic.** The analysis pools the paths under a common intercept. Let $w_p$ be the share of participants on path $p$, $\beta_p$ the path slope, $\mu_p = -\mathbf{a}_p^\top \boldsymbol{\mu}_{S,p}$ the path mean of $\Delta$, and $\tau_p^2 = \mathrm{Var}(D_p) - \beta_p^2\sigma_B^2$ the residual variance of the path. We treat the differences between path means and path slopes as extra residual variance, so that

$$
\bar\beta = \sum_p w_p \beta_p, \qquad
\sigma_{\mathrm{res}}^2 = \sum_p w_p\Big[\tau_p^2 + (\mu_p - \bar\mu)^2 + \sigma_B^2(\beta_p - \bar\beta)^2\Big],
$$

and the noncentrality is $\lambda = \bar\beta\sqrt{SS_B}/\sigma_{\mathrm{res}}$ with $SS_B \sim \sigma_B^2\chi^2_{N-1}$ and $N - 2$ degrees of freedom. This is an approximation, because it ignores the differences in residual variance between paths. The per-path result is exact. In the Hybrid design the between-path term is under 0.7% of the total residual variance.

**Power for the treatment effect.** Participants are allocated to paths in fixed numbers. Let $m_p = \mathbf{a}_p^\top \boldsymbol{\mu}_{S,p}$ and $v_p = \mathrm{Var}(D_p)$, and let $\bar m = \sum_p w_p m_p$. The estimate $\bar D$ has expected value $\bar m$ and variance $\sum_p w_p v_p / N$, since the path means are fixed by the allocation and do not vary between trials. The sample variance in the $t$ statistic has expected value $V = \sum_p w_p [v_p + (m_p - \bar m)^2]$, because it also contains the spread between path means. With $s^2 = \sum_p w_p v_p / V \le 1$, the statistic is approximately $(\bar m\sqrt{N}/\sqrt{V} + sZ)/\sqrt{\chi^2_{N-1}/(N-1)}$ for a standard normal $Z$. Dividing by $s$ gives a noncentral $t$ with $N - 1$ degrees of freedom and noncentrality $\bar m\sqrt{N}/(s\sqrt{V})$. The test rejects when $|T_{N-1}(\cdot)| > t_{N-1,\,1-\alpha/2}/s$. The approximation is that the sample variance is treated as a scaled chi-square variable. We checked the formula against Monte Carlo in 144 cells (section 4.1). Two consequences follow. If $\bar m = 0$ and the path means differ, as in the crossover designs under the null, then $s < 1$ and the rejection rate is below the nominal level. If $\bar m \ne 0$ under the null, as in the Hybrid design, it can exceed the nominal level, and it did.

**What the means contain.** Write $\theta_p$ for the mean of $\mu_{BR,t}$ over the on-drug visits of path $p$, $\kappa_p = -$ the mean of $\mu_{BR,t}$ over the off-drug visits, $\pi_p = \mathbf{a}_p^\top\boldsymbol{\mu}_{PB}$ and $\nu_p = \mathbf{a}_p^\top\boldsymbol{\mu}_{TV}$. Then $m_p = \theta_p + \kappa_p + \pi_p + \nu_p$, and with $\theta = \sum_p w_p\theta_p$ the treatment effect of section 3.3, the bias of the estimate is $\bar m - \theta = \kappa + \pi + \nu$. The three parts are the carryover, the placebo contrast, and the natural-history contrast. The first depends on the half-life and the other two do not.

### Notes on Appendix L

Text inserted in `report.Rmd` as section 3.7, with additions to sections 2.5, 4.1, 4.2 and 4.3 (derivation of the feasibility bound, the monotonicity result, and the decomposition of the contrast).

| Statement | Source | Status |
|---|---|---|
| Compound-symmetry variance of the contrast | Archived pre-refactor report, Appendix A.1; `42-check-moment-formulas.R` check 1 | Verified: the formula equals the builder's value for arm A on every path of three designs, relative difference 6e-16 |
| Variance free of the half-life | Same; check 2 | Verified numerically for arms A and C over half-lives 0 to 2 weeks (range 0). The separable-form double sum was not checked separately |
| Slope $\beta$ and the gap form | Archived Appendix A.1, Proposition 2; code `path_moments()` | Inspected; stored estimates agree (Section 6J) |
| Within-path exact noncentral t | Archived Appendix A.2 | Inspected argument (joint normality); the stored per-path closed forms agree with Monte Carlo in Section 6H |
| Pooled power approximation; under 0.7% between-path term | Archived Appendix A.2; `pooled()` in `01-e9-closed-form.R` | Approximation as stated there; the 0.7% figure was not rechecked |
| Treatment-effect power with rescaled noncentral t, the factor s | `te_closed()` in `30-matrix-cells.R` (comments and code) | Inspected; the first version of this formula was wrong (Section 6H) and the corrected version agrees with Monte Carlo in 140 of 144 cells |
| Conservative size in the crossover designs from s below 1; excess in the Hybrid design from a nonzero mean | Follows from the formula; stored null rejections 0.016, 0.032, 0.356 | Consistent with the stored values; derivation is mine |
| Decomposition of the contrast mean into four parts | `te_path()` in `30-matrix-cells.R`; check 3 | Verified in 72 drug cells to 1e-14 |
| Monotonicity derivative and proof | Archived Appendix A.3, Proposition 3; check 4 | Derivative checked numerically on 7 paths; stored power non-increasing in 6 design-structure combinations; pooled monotonicity not proved |
| Schur complement, Kronecker factorization, bound term | Archived Appendix A.4 and A.5; check 5 | Algebra checked numerically for one profile; eigenvalue statements are standard results |

**Gaps in the draft.**

- The decaying-rule monotonicity is not proved for the pooled statistic.
- The separable variance double sum and the 0.7% figure were not rechecked.
- The treatment-effect power formula is approximate, and its size at the nominal level has not been verified for designs other than those of the matrix.
- Length: the additions take the rendered draft from 37 to 41 pages. The journal's limit is not known (the author guidelines could not be fetched).
