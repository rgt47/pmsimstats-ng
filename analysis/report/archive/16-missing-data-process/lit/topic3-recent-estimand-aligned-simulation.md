# Topic 3: recent work on estimand-aligned missing-data generation and sensitivity scenarios
*2026-12-10 09:36 PST*

Paper 16 literature base, topic 3. This note is task T1 of
`gxn1/docs/plan-missingness-comprehensive-2026-12-10.md`. It asks whether the
checklist of that plan (items B3 to B9, B13) needs more or better sources, using
work from 2020 to 2026 that the topic 1 and topic 2 notes (2026-12-09) did not
cover.

## 1. Search record and limits

- Four web searches on 2026-12-10 (standard mode, US-only results): (1) simulation
  and intercurrent events with post-discontinuation outcomes; (2) tipping-point,
  reference-based and delta-adjusted imputation in simulation; (3) competing
  reasons for discontinuation, cause-specific hazards and estimands; (4) generating
  monotone and intermittent missing data in longitudinal simulations.
- Verification of the candidates: arXiv API records (title, authors, abstract,
  posting date); the Crossref REST API for DOIs; Europe PMC for one abstract.
  Crossref returned HTTP 429 for one query, Europe PMC timed out on two, and the
  publisher page of Mitroiu et al. returned 403. PubMed has no record of that
  paper.
- 'Basis' below says what text each statement rests on. 'Abstract' means the
  abstract was read in this task. 'Title' means the verified bibliographic record
  only. 'Snippet' means a search-engine excerpt that was not checked against the
  paper; do not cite a snippet-only statement.
- Many items are arXiv preprints, not peer-reviewed. A preprint is marked
  'preprint'. A published version may exist that this task did not find.
- The search was small. It is not a systematic review, and a statement that
  nothing was found means only that these four searches did not return it.

## 2. Table

| key | citation | what it establishes | basis, status | relevance to the plan |
|---|---|---|---|---|
| mitroiu2024 | Mitroiu M, Teerenstra S, Oude Rengerink K, Petavy F, Roes KCB (2024) Possible data-generating models of longitudinal continuous outcomes and intercurrent events to investigate estimands. Stat Biopharm Res 17(2):247-259, DOI 10.1080/19466315.2024.2369266 | Title: data-generating models for longitudinal continuous outcomes together with intercurrent events, for studying estimands. Snippet only, not verified: four candidate models, including a selection model and a pattern-mixture mixed model, applied to a short-term depression trial | Title (Crossref); abstract not obtained | The closest match to items 1 and 3. Read before relying on it |
| drury2024 | Drury T, Abellan JJ, Best N, White IR (2024) Estimation of treatment policy estimands for continuous outcomes using off-treatment sequential multiple imputation. Pharm Stat 23(6):1144-1155, DOI 10.1002/pst.2411 | Abstract: analyses that ignore treatment discontinuation can be biased when outcomes after discontinuation differ from those of patients still on treatment and missingness is more common after discontinuation; MI models that allow different behavior before and after discontinuation can correct the bias at the cost of variance; evaluated by simulation for a planned phase 3 respiratory trial | Abstract (arXiv 2308.10857 v2 and Crossref) | Supports item 3: outcomes after discontinuation must be allowed to differ from on-treatment outcomes |
| bell2025 | Bell J, Drury T, Mutze T, Pipper CB, Guizzaro L, Mitroiu M, et al. (2025) Estimation methods for estimands using the treatment policy strategy: a simulation study based on the PIONEER 1 trial. Pharm Stat 24(2), DOI 10.1002/pst.2472 | Abstract: retrieved-dropout approaches suffer large variance inflation, are less biased than reference-based approaches, and fit poorly when post-discontinuation data are sparse; jump-to-reference has higher power but conservative bias | Abstract (arXiv 2402.12850 v1 and Crossref) | Supports a retrieval-rate factor (`retrieve`) in item 3 and the choice of jump-to-reference as a post-event option |
| nansereko2026 | Nansereko B, Wolbers M, Carpenter JR, Bartlett JW (2026) Bayesian analysis of the causal reference-based model for missing data in clinical trials, accommodating partially observed post-intercurrent event data. arXiv 2603.27010 | Abstract: simulation with partially observed post-ICE data; retrieved-dropout methods give larger standard errors when post-ICE data are sparse | Abstract; preprint | Same as bell2025: sparse post-event data is a design factor |
| rehal2026 | Rehal S, Best N, Watts S, Drury T (2026) Using off-treatment sequential multiple imputation for binary outcomes to address intercurrent events handled by a treatment policy strategy. Pharm Stat 25(2), DOI 10.1002/pst.70070 | Abstract: extends off-treatment sequential MI to binary outcomes; treatment discontinuation as the main intercurrent event | Abstract (arXiv 2507.14006 v1 and Crossref) | Continuous outcomes only in the plan; noted as out of scope |
| liuqu2024 | Liu R, Qu Y (2024) Retrieved dropout imputation considering administrative study withdrawal. arXiv 2410.06774 | Abstract: administrative study withdrawal (site closure, pandemic) censors the ordinary intercurrent events a patient would otherwise have had; two retrieved-dropout methods proposed; simulation and a diabetes trial | Abstract; preprint | Supports a separate, uninformative 'administrative withdrawal' reason in proposed item 7 |
| lu2025 | Lu S, Yi Y, Qu Y, Liu HK, Ye T, Ding P (2025) Estimating treatment effects with competing intercurrent events in randomized controlled trials. arXiv 2503.03049 v3 | Abstract: classifies intercurrent events as effect-informative (discontinuation for adverse events or lack of efficacy) or effect-uninformative (pandemic, relocation); uses a composite strategy for the first and a hypothetical strategy for the second; the first event censors all later ones (competing events); weighting, outcome-regression and doubly robust estimators | Abstract; preprint | Directly supports proposed item 7 and links it to item 1: one strategy per reason, and competing reasons that end the series |
| olarteparra2025 | Olarte Parra C, Daniel RM, Bartlett JW (2025) Dealing with multiple intercurrent events using hypothetical and treatment policy strategies simultaneously. arXiv 2502.03329 | Abstract: estimands that apply the treatment policy strategy to one intercurrent event and the hypothetical strategy to another, defined with potential outcomes; different causal assumptions have different implications for estimation, shown by simulation | Abstract; preprint | Item 1 should let the strategy differ by reason |
| deng2025 | Deng Y, Han S, Zhou X-H (2025) Inference for cumulative incidences and treatment effects in randomized controlled trials with time-to-event outcomes under ICH E9 (R1). Stat Med 44(10-12), DOI 10.1002/sim.70091 | Abstract: intercurrent events as semi-competing or competing events; defines the five strategies by intervening on cause-specific hazards | Abstract (Crossref and arXiv 2401.14684) | Time-to-event outcomes; relevant to the structure of proposed item 7, not to continuous outcomes |
| oodally2025 | Oodally A, Wang C, Li Z, Morris T, Mutze T, Chakravartty A (2025) Tipping point sensitivity analysis for missing data in time-to-event endpoints. arXiv 2506.19988 v3 | Abstract: tipping-point analysis for departures from independent censoring under treatment policy estimands; model-based and ad hoc approaches | Abstract; preprint | Time-to-event; supports the form of item 4's tipping-point output |
| wang2022 | Wang T, Liu Y (2022) Remiod: reference-based controlled multiple imputation of longitudinal binary and ordinal outcomes with non-ignorable missingness. arXiv 2203.02771 | Abstract: delta-based and reference-based controlled imputation are popular for continuous outcomes under MNAR, and tools for binary and ordinal outcomes are limited | Abstract (first part); preprint | Context for B6 only |
| tang2018 | Tang Y (2018) A monotone data augmentation algorithm for multivariate nonnormal data: with applications to controlled imputations for longitudinal trials. Stat Med (journal reference from arXiv 1811.08042) | Abstract: controlled pattern imputation that assumes the treatment effect reduces or disappears after discontinuation in the experimental arm | Abstract (arXiv record); no DOI checked | Supports the 'effect disappears or decays after discontinuation' option of item 3 |
| rbmi2022 | Gower-Page C, Noci A, Wolbers M (2022) rbmi: a R package for standard and reference-based multiple imputation methods. J Open Source Softw 7(74):4251, DOI 10.21105/joss.04251 | Title: an R package for standard and reference-based multiple imputation | Title (Crossref); package not inspected | A candidate engine for the imputation-based analyses of decision 8; not assessed |
| blozis2024 | Blozis SA (2024) Bayesian pattern-mixture models for dropout and intermittently missing data in longitudinal data analysis. Behav Res Methods, DOI 10.3758/s13428-023-02128-y | Abstract: random-effects pattern-mixture models for nonignorable missingness, extended to dropout and intermittently missing data | Abstract (Europe PMC, PMID 37221346) | Supports pattern-mixture options for intermittent data (items 2 and 4) |
| liukost2017 | Liu GF, Kost J (2017) Applications of simulation for missing data issues in longitudinal clinical trials. In: ICSA Book Series in Statistics, pp 211-232, DOI 10.1007/978-981-10-3307-0_11 | Title: applications of simulation to missing data in longitudinal clinical trials. Snippet only, not verified: a way to generate monotone MCAR, MAR and MNAR data with a user-set expected cumulative dropout rate at each visit; intermittent missingness treated separately | Title (Crossref) | A precedent for the cumulative-rate calibration of item 2 and the per-visit rate; read before citing |
| satty2017 | Satty A, Mwambi H, Molenberghs G (2017) Statistical methodologies for dealing with incomplete longitudinal outcomes due to dropout missing at random. In: ICSA Book Series in Statistics, pp 179-209, DOI 10.1007/978-981-10-3307-0_10 | Title only | Title (Crossref) | Companion chapter; background |

Not verified and not included: the CAMIS tutorials on tipping-point analysis, the
statistical analysis plans of registered trials that the search returned, and the
EMA-catalogued ROC36 simulation protocol and report. They were seen as search
results only.

## 3. Effect on the checklist of the plan

| Id | Change |
|---|---|
| B3 | Strengthened. Olarte Parra et al. and Lu et al. (abstracts read) show that strategies are assigned per intercurrent event and can differ by reason. Item 1 should take a strategy per reason, as a named list, and not one strategy for the whole process |
| B6 | Strengthened as a practice. Tang (2018) and the abstracts above support an 'effect decays or disappears after discontinuation' scenario and a jump-to-reference scenario in item 3. The delta shift of item 4 rests on Cro et al. (2020, topic 1 note) |
| B7 | Unchanged in substance. rbmi (title only) is a candidate engine for the imputation analyses of decision 8; its use would add a dependency |
| B9 | Now supported by abstracts: Lu et al. (effect-informative and effect-uninformative reasons, competing events), Liu and Qu (administrative withdrawal as a separate reason) and Deng et al. (cause-specific hazards for time-to-event outcomes). The basis in the checklist changes from 'recalled' to 'abstract read' |
| B13 | One further source on pattern-mixture handling of intermittent data (Blozis 2024, abstract read) and one on simulating cumulative dropout (Liu and Kost 2017, title only). Neither gives a hazard-based intermittent generator |
| New B14 | Sparse post-event data as a design factor. Bell et al. and Nansereko et al. (abstracts read) vary how much data are observed after the event, and the retrieved-dropout methods degrade as it falls. The `retrieve` parameter of item 3 should be a grid factor of `missing_study()` |
| B8 | No new source. Calibration to a target rate and reporting of the realized rate remain unsupported by a review in the sources found |

## 3a. Full-text update (2026-12-10, later the same day)

Open-access copies were downloaded and the data-generation sections read
(text extracted with `pdftotext`; the PDFs are not stored in the repository).
This section supersedes the 'basis' column of section 2 for the papers below.
Evidence status: 'read' means the passage was read in the extracted text.

| Paper | What was read | What it establishes (read) |
|---|---|---|
| Mitroiu et al. 2024/2025 (publisher version, CC BY; the file is the published article, not a manuscript) | Whole text except the last discussion lines | The paper searched PubMed on 2023-09-03 and found no article that simulates outcomes together with intercurrent events. It develops four generators for observable intercurrent events (IEs): a selection model (IE depends on outcomes, by deterministic rule or logistic model), a pattern-mixture mixed model (outcomes conditional on IE type and timing; the only one that fixes IE counts exactly and lets the weighted treatment effect match a target at each visit), a shared-parameter model (logistic IE model on shared random effects) and a joint model (Weibull time to IE on the random effects). Two IE types (lack of efficacy, adverse event) compete, and the earlier one takes priority. Only the selection and pattern-mixture models can be missing not at random (MNAR); the shared-parameter and joint models are 'at random' given the random effects, and separate IE types poorly. Verification was visual; no quantitative criterion was set. It states that it did not treat missing data after an IE and did not choose among models by fit, since the choice cannot be decided from observed data. Code is on GitHub (link in the paper) |
| Drury et al. 2024 | Section 4 (simulation) | Generates potential on-treatment and off-treatment outcomes for all visits jointly from a multivariate normal. Discontinuation is chosen by ranking a propensity score (previous value for 'DAR', next potential value for 'DNAR1') and taking the worst-ranked, so the fraction is fixed; a third mechanism discontinues the best-ranked early (tolerability) and the worst-ranked later. Rates 10/10, 10/20, 20/20 and 50/50 percent, spread 5:3:2 over visits. Study withdrawal among discontinuers is a separate stage, MCAR, balanced, more early or more late (fixed 50 percent). Off-treatment mean: return to baseline or same as active. 72 scenarios by 1000 trials. Note: fixed-fraction rank selection is the practice Zhang 2023 advises against; paper 16's rank form belongs to this family |
| Bell et al. 2025 | Summary of the data generation and Appendix 4 | Four steps: (1) on-treatment outcomes jointly multivariate normal by arm; (2) discontinuation by a logistic hazard in a recursive form, 'DAR' on arm, visit, baseline and previous value, 'DNAR' adding the current potential value; (3) off-treatment outcomes by shifting the on-treatment path by a delta, 'instant' or 'gradual' over up to three visits; (4) monotone study withdrawal only among discontinuers, with the per-visit probability varied on the logit scale (0.1 to 0.6), giving six scenarios from 70 to 75 percent of discontinuers observed down to 10 to 30 percent. This is the closest published analogue to items 1, 3 and 7: two stages, a shared logistic predictor family, and a shift. The paper itself notes the limitation that outcome and IE association is only as informed by summary statistics |
| Nansereko et al. 2026 (preprint) | Section 3 | Adapts the Bell design: 500 per arm, the same discontinuation logistic hazard with intercepts calibrated to a target discontinuation rate (low 25 and 15 percent, high 60 and 50 percent), post-discontinuation outcomes under jump to reference or copy increments in reference in the active arm and unchanged in control, and MCAR withdrawal among discontinuers (an all-or-none draw per person) |
| Liu and Qu 2024 (preprint) | Simulation steps 2 to 6 | Discontinuation per visit from a Bernoulli with a logistic term in the previous outcome (lack of efficacy) plus an arm-specific constant per visit (adverse events and other reasons); a washout of the active-arm effect over 24 weeks after discontinuation, with the control effect unchanged; administrative study withdrawal as an independent exponential time with constant hazard; extra missingness at the last visit with different probabilities for adherent and discontinued subjects. Two settings, the second with purely random discontinuation and more withdrawals. Supports separating an uninformative administrative reason (proposed item 7) |
| Lu et al. 2025 (preprint) | Supplement C.1 | Generates potential outcomes, a potential time to the effect-informative IE from a Weibull-type survival function with covariate effects, and a potential time to the effect-uninformative IE from a second survival function; the first IE to occur censors the other. Misspecification regimes are crossed for four nuisance models. Time-to-event IEs, not visit-wise hazards |
| Olarte Parra et al. 2025 (preprint) | Section 6 | Two IE types at two time points, each drawn from a logistic model in baseline, treatment and the current covariate; scenarios in which one IE type affects the other, with either order. Simulation is a small structural illustration (K = 2), not a template for a visit-wise generator |

Consequences for the plan:

- **The two-stage structure is the published norm.** Drury, Bell, Nansereko and
  Liu and Qu all separate (a) treatment discontinuation, which is the IE, from
  (b) study withdrawal, which creates missing data. Item 3 (`discontinue_spec()`
  nested in `missing_spec()`, with `retrieve`) matches this. The plan's wording
  should say that withdrawal is conditional on discontinuation, as in Bell.
- **The Bell hazard is the family gxn1 already has.** Logistic on baseline,
  previous value and (for the not-at-random version) the current value, with an
  intercept calibrated to a target rate. Item 3 therefore adds the post-event
  stage (delta shift, washout, reference), not a new hazard family.
- **Three post-event options appear repeatedly:** a shift (instant or gradual),
  a washout of the active-arm effect, and jump to reference or copy increments
  in reference. Items 3 and 4 should offer all three, with the control arm
  unchanged by default.
- **Fixed-fraction versus Bernoulli selection.** Drury selects by rank; Bell,
  Nansereko and Liu and Qu draw Bernoulli with a calibrated intercept. This
  confirms Zhang's advice and shows the literature uses both. Document which
  presets use which.
- **Rate factors:** the discontinuation rate (rows of 10 to 60 percent) and the
  share of discontinuers who stay observed are the two design factors that
  these papers vary, and the second is the proposed B14.
- **Mitroiu's finding applies to the whole plan:** the choice among generators
  cannot be made from observed data. Paper 16 should say that its presets are
  assumptions, not fitted models.

Downloaded but not read beyond the abstracts: Rehal et al. 2026 (binary
outcomes), Deng et al. 2025 (time-to-event), Oodally et al. 2025 (time-to-event
tipping point) and the rbmi note. Only the simulation sections of the other
papers were read, not their estimation methods or results. Blozis 2024 could not be downloaded here (every route returned an HTML
page), but it was later read from the Zotero full text: its simulation draws an
independent logistic missing indicator per wave from wave 2 on, depending on a
measured and an unmeasured covariate, which yields monotone and intermittent
missingness together (100 data sets of 400 subjects, four fitted models
compared). Matthews 2023 and Cro 2020 were also read from Zotero (see the plan,
items 1 and 4). Liu and Kost 2017 is closed access and unread.

## 4. What this note does not establish

- No source found simulates data-generating models of this kind for N-of-1,
  aggregated N-of-1 or crossover designs. This agrees with topic 2.
- Mitroiu et al. was read in full (section 3a); the title-level statements for it
  in the table of section 2 are superseded.
- The newest items are preprints, and the search engine's dating of results was not
  checked beyond the arXiv and Crossref records above.
- Nothing here compares how these papers calibrate the rate of intercurrent events
  to a target, which is the practice that paper 16 reports.

## 5. BibTeX (verified entries; preprints as eprints)

```
@article{mitroiu2024possible,
  author  = {Mitroiu, Marian and Teerenstra, Steven and {Oude Rengerink}, Katrien and P{\'e}tavy, Frank and Roes, Kit C. B.},
  title   = {Possible Data-Generating Models of Longitudinal Continuous Outcomes and Intercurrent Events to Investigate Estimands},
  journal = {Statistics in Biopharmaceutical Research},
  year    = {2024}, volume = {17}, number = {2}, pages = {247--259},
  doi     = {10.1080/19466315.2024.2369266}
}
@article{drury2024estimation,
  author  = {Drury, Thomas and Abellan, Juan J. and Best, Nicky and White, Ian R.},
  title   = {Estimation of Treatment Policy Estimands for Continuous Outcomes Using Off-Treatment Sequential Multiple Imputation},
  journal = {Pharmaceutical Statistics},
  year    = {2024}, volume = {23}, number = {6}, pages = {1144--1155},
  doi     = {10.1002/pst.2411}
}
@article{bell2025estimation,
  author  = {Bell, James and Drury, Thomas and M{\"u}tze, Tobias and Pipper, Christian Bressen and Guizzaro, Lorenzo and Mitroiu, Marian and others},
  title   = {Estimation Methods for Estimands Using the Treatment Policy Strategy; a Simulation Study Based on the {PIONEER} 1 Trial},
  journal = {Pharmaceutical Statistics},
  year    = {2025}, volume = {24}, number = {2},
  doi     = {10.1002/pst.2472}
}
@article{rehal2026using,
  author  = {Rehal, Sunita and Best, Nicky and Watts, Sarah and Drury, Thomas},
  title   = {Using Off-Treatment Sequential Multiple Imputation for Binary Outcomes to Address Intercurrent Events Handled by a Treatment Policy Strategy},
  journal = {Pharmaceutical Statistics},
  year    = {2026}, volume = {25}, number = {2},
  doi     = {10.1002/pst.70070}
}
@article{deng2025inference,
  author  = {Deng, Yuhao and Han, Shasha and Zhou, Xiao-Hua},
  title   = {Inference for Cumulative Incidences and Treatment Effects in Randomized Controlled Trials With Time-to-Event Outcomes Under {ICH} {E9} ({R1})},
  journal = {Statistics in Medicine},
  year    = {2025}, volume = {44}, number = {10--12},
  doi     = {10.1002/sim.70091}
}
@article{gowerpage2022rbmi,
  author  = {Gower-Page, Craig and Noci, Alessandro and Wolbers, Marcel},
  title   = {rbmi: A {R} package for standard and reference-based multiple imputation methods},
  journal = {Journal of Open Source Software},
  year    = {2022}, volume = {7}, number = {74}, pages = {4251},
  doi     = {10.21105/joss.04251}
}
@article{blozis2024bayesian,
  author  = {Blozis, Shelley A.},
  title   = {Bayesian pattern-mixture models for dropout and intermittently missing data in longitudinal data analysis},
  journal = {Behavior Research Methods},
  year    = {2024},
  doi     = {10.3758/s13428-023-02128-y}
}
@incollection{liu2017applications,
  author    = {Liu, G. Frank and Kost, James},
  title     = {Applications of Simulation for Missing Data Issues in Longitudinal Clinical Trials},
  booktitle = {ICSA Book Series in Statistics},
  publisher = {Springer}, year = {2017}, pages = {211--232},
  doi       = {10.1007/978-981-10-3307-0_11}
}
@misc{lu2025estimating,
  author = {Lu, Sizhu and Yi, Yanyao and Qu, Yongming and Liu, Huayu Karen and Ye, Ting and Ding, Peng},
  title  = {Estimating treatment effects with competing intercurrent events in randomized controlled trials},
  year   = {2025}, eprint = {2503.03049}, archivePrefix = {arXiv}
}
@misc{olarteparra2025dealing,
  author = {Olarte Parra, Camila and Daniel, Rhian M. and Bartlett, Jonathan W.},
  title  = {Dealing with multiple intercurrent events using hypothetical and treatment policy strategies simultaneously},
  year   = {2025}, eprint = {2502.03329}, archivePrefix = {arXiv}
}
@misc{liu2024retrieved,
  author = {Liu, Rong and Qu, Yongming},
  title  = {Retrieved dropout imputation considering administrative study withdrawal},
  year   = {2024}, eprint = {2410.06774}, archivePrefix = {arXiv}
}
@misc{nansereko2026bayesian,
  author = {Nansereko, Brendah and Wolbers, Marcel and Carpenter, James R. and Bartlett, Jonathan W.},
  title  = {Bayesian analysis of the causal reference-based model for missing data in clinical trials, accommodating partially observed post-intercurrent event data},
  year   = {2026}, eprint = {2603.27010}, archivePrefix = {arXiv}
}
@misc{oodally2025tipping,
  author = {Oodally, Ajmal and Wang, Craig and Li, Zheng and Morris, Tim and M{\"u}tze, Tobias and Chakravartty, Arunava},
  title  = {Tipping Point Sensitivity Analysis for Missing Data in Time-to-Event Endpoints: Model-Based and Ad hoc Approaches},
  year   = {2025}, eprint = {2506.19988}, archivePrefix = {arXiv}
}
```

The preprints of Wang and Liu (2022) and Tang (2018) are listed in the table only;
their records were not verified beyond arXiv.

---
*Source: ~/prj/res/36-pmsimstats-ng/pmsimstats-ng/analysis/report/16-missing-data-process/lit/topic3-recent-estimand-aligned-simulation.md*
