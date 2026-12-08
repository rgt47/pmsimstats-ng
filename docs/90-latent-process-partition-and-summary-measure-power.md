# Latent-Process Partition and the Power of Summary Measures: Literature Survey and Positioning
*2026-12-07 20:30 PST*

pmsimstats team

## 1. Question

The longitudinal-trial literature compares summary measures of a
repeated-measures outcome (last visit, time-averaged mean, slope,
MMRM contrast) and asks which has the most power. The question here is
whether that literature, or a neighboring one, builds the mean response
from latent processes (natural course, placebo or expectancy response,
drug response with onset and carryover) and then asks how the partition
and the visit schedule change the power of each summary.

This matters for pmsimstats-ng and gxn1 because both build the mean
that way. The consequence is concrete. In a parallel design, natural
course and placebo cancel between arms, so only the drug-response curve
reaches the contrast, and its shape matters for the average and slope
summaries but not for the last-visit summary.

## 2. Method and evidence status

Four searches were run on 2026-12-07 by delegated agents: clinical
trials and biostatistics; pharmacometrics; psychology, psychiatry and
placebo research; and a local survey (Zotero library, `references.bib`,
the manuscripts and the gxn1 code).

Evidence status of this document:

- Bibliographic records marked 'Crossref' were matched by title, first
  author, year and DOI against the Crossref API. This confirms that the
  record exists. It does not confirm what the paper says.
- Descriptions of content are 'recalled' (from memory) unless marked
  'abstract'. No full text was read for any item below.
- Crossref rate-limited two searches. Items without a Crossref mark are
  unverified and must be checked before they enter a manuscript.
- The search was not exhaustive (no systematic PubMed or Scholar
  protocol). Absence of a paper here is moderate-confidence evidence.

One correction to an earlier statement in this session: Rochon's
GEE sample-size paper is 1998 (Stat Med 17:1643), not 1991.

## 3. Findings by field

### 3.1 Clinical trials and biostatistics

The summary-measure and power literature treats the mean as one
marginal trajectory, linear or user-specified.

- Matthews, Altman, Campbell and Royston (1990), BMJ,
  doi:10.1136/bmj.300.6719.230 (Crossref, first author and title).
  Choose a summary that matches the question; shape guides the choice
  in words.
- Frison and Pocock (1992), Stat Med, doi:10.1002/sim.4780111304
  (Crossref). Compares post-treatment mean, slope-type and ANCOVA
  summaries under assumed covariance structures. The mean effect is a
  single assumed difference. Frison and Pocock (1997) on linearly
  divergent effects is in the Zotero library (key ZVSAHVW6); not
  checked here.
- Overall and Doyle (1994), Control Clin Trials,
  doi:10.1016/0197-2456(94)90015-9 (Crossref); Hedeker, Gibbons and
  Waternaux (1999), J Educ Behav Stat 24:70,
  doi:10.3102/10769986024001070 (Crossref); Rochon (1998), Stat Med
  17:1643 (Crossref). Sample-size formulas for linear-in-time contrasts
  or user-supplied mean patterns, with attrition.
- Ashbeck and Bell (2016), BMC Med Res Methodol,
  doi:10.1186/s12874-016-0144-0 (Crossref). Single-time-point analyses
  under missingness, with scenarios in which the effect is large early
  and attenuates (search summary only). Shapes are written directly as
  marginal effects.
- Zotero also holds Dawson (1998), Laird and Wang (1990), Zhao and
  Edland (2021), Nash et al. (2021) and the long-power collection. Their
  treatment of shape was not examined in this survey.
- Textbooks (Diggle et al.; Fitzmaurice, Laird and Ware): marginal mean
  models, recalled, not verified.

Verdict: no paper found that derives the mean from latent components
and compares summary-measure power. Simulation studies of slope against
MMRM against spline models (found by search; authors and DOIs not
captured) vary the marginal effect shape only.

### 3.2 Pharmacometrics

This field has the partition but not the power question.

- Holford and Peace (1992), PNAS 89:11466,
  doi:10.1073/pnas.89.23.11466, and the companion Results paper,
  PNAS 89:11471, doi:10.1073/pnas.89.23.11471 (both Crossref). Tacrine
  in Alzheimer's disease: linear progression plus an exponential-onset
  symptomatic effect (recalled).
- Chan and Holford (2001), Annu Rev Pharmacol Toxicol 41:625,
  doi:10.1146/annurev.pharmtox.41.1.625 (abstract, not Crossref).
  Symptomatic treatments leave the progression rate unchanged;
  protective treatments slow it; delayed-start and withdrawal designs
  separate the two.
- Mould (2012), Clin Pharmacol Ther, doi:10.1038/clpt.2012.53
  (Crossref). Review of baseline, progression, placebo and drug
  structures. Published in CPT, not CPT:PSP.
- Ito et al. (2010), Alzheimer's & Dementia 6:39 (search only).
  Meta-analysis model of ADAS-cog with progression, placebo and
  symptomatic components. The Coalition Against Major Diseases (CAMD)
  trial-simulation tool (Romero et al., Clin Pharmacol Ther, year
  recalled as 2015, unverified) varies symptomatic and disease-modifying
  effects.
- Karlsson, Vong, Bergstrand, Jonsson and Karlsson (2013), CPT
  Pharmacometrics Syst Pharmacol 2:e23, doi:10.1038/psp.2012.24 (search
  only). Model-based analysis against a t-test in simulated stroke and
  diabetes trials, with large sample-size savings. Power depends on the
  model assumptions. This is the nearest approach to a power comparison,
  and it compares a full model with one test rather than ranking summary
  measures by which component dominates.
- Ueckert et al. (2014), Pharm Res, doi:10.1007/s11095-014-1315-5
  (from a URL only). Item-response modeling gains power over total
  score.

Verdict: the decomposition is routine here. The power work compares a
full mechanistic model with a conventional test, or varies design
(parallel against delayed start). No paper found asks which
conventional summary is most powerful, given the component structure
and the schedule.

### 3.3 Psychology, psychiatry and placebo research

Each component has a literature. The links to power are indirect.

- Rutherford and Roose (2013), Am J Psychiatry,
  doi:10.1176/appi.ajp.2012.12040474 (Crossref). Placebo response as
  expectancy plus regression to the mean plus natural course plus trial
  context, tied to design features such as the probability of receiving
  placebo and the number of visits.
- Papakostas and Fava (2009), Eur Neuropsychopharmacol,
  doi:10.1016/j.euroneuro.2008.08.009 (Crossref). A higher placebo
  assignment probability is associated with a larger placebo response
  and a smaller drug-placebo difference (recalled).
- Kirsch (2000), Biol Psychiatry, doi:10.1016/s0006-3223(00)00832-5
  (Crossref). The additivity assumption of drug and placebo effects. It
  concerns the validity of the estimand under subtraction, not power.
  The latent-process model here assumes additivity on the score scale,
  so this is a stated limitation of the framework.
- Benedetti and colleagues (open against hidden administration;
  Amanzio et al. 2001, doi:10.1016/s0304-3959(00)00486-3) and Enck et
  al. (2013), Nat Rev Drug Discov, doi:10.1038/nrd3923 (all Crossref).
  Expectancy as a separable component and its implications for design.
- Bland and Altman (1994), BMJ, doi:10.1136/bmj.308.6942.1499; Morton
  and Torgerson (2003), BMJ, doi:10.1136/bmj.326.7398.1083 (Crossref).
  Regression to the mean as a component that a control arm removes.
- Hendrickson et al. (2020), Front Digit Health,
  doi:10.3389/fdgth.2020.00013 (Crossref). The only verified work found
  that jointly simulates placebo, carryover and design for a
  biomarker-interaction power question. It is the source of the
  pmsimstats model.
- Senn (2002), Cross-over Trials in Clinical Research (Crossref):
  period and carryover effects. Single-case multilevel work (Moeyaert,
  Ugille, Ferron, Beretvas and Van den Noortgate 2013; Hedges,
  Pustejovsky and Shadish 2012; all Crossref) treats trend and
  autocorrelation as nuisance terms (recalled, not verified).
- Caution on Blackston et al. (2019), Healthcare 7(4):137,
  doi:10.3390/healthcare7040137. The local Zotero entry carries a tag
  reading 'FABRICATED-no-such-paper', and the DOI was taken from a
  search URL. `references.bib` cites it. Verify before any further use.

Verdict: the components are well documented separately. No verified
work formalizes the partition and derives its effect on the power of
conventional summary analyses.

### 3.4 What the project already has

Inspected by the local survey (paths from the agent report; line
numbers not rechecked):

- gxn1 builds the mean from tv, pb and br processes
  (`R/progression.R`, `R/processes.R`).
- Average, last-visit and slope contrasts, with and without baseline
  adjustment, are implemented as closed-form between-arm estimands
  (`R/parallel.R`, `estimand_between()`). The survey did not confirm that
  `simulate()` can run a between-arm summary, and found no tests for
  `estimand_between()`.
- Paper 01, section 3.7, already reports the three summaries on a
  parallel design (5 weekly visits, N = 70), with closed forms checked
  against 20,000 replicates in 24 cells. Treatment power by summary
  (two baseline-handling variants where given): mean 0.081 and 0.140,
  last 0.170 and 0.332, slope 0.261. Slope interaction power is zero by
  construction when coupling is constant on drug.
- Paper 06 (component decomposition) holds a lumped-slope identity.
  Papers 04 and 12 treat main-effect and design efficiency.

## 4. The gap, stated cautiously

To our knowledge, the power literature for longitudinal-trial summary
measures treats the mean as a single marginal trajectory, and the
pharmacometric and placebo literatures that decompose the mean do not
use the decomposition to rank conventional summary analyses. The
combination (a component-built mean, a visit schedule, and the power of
each summary) was not found in this survey.

A mechanism worth stating is that the partition determines which
components survive the contrast. In a parallel design, tv and pb cancel
in expectation, so the summary power reflects the br curve and the
visit schedule alone. In a crossover or N-of-1 design they do not
cancel, and carryover enters. The consequence is that the same
last-visit effect gives different average and slope power depending on
the br shape (onset speed, plateau, delayed or dose-ramped response).

## 5. Which paper

Three options, with the survey's evidence:

1. A short extension of paper 01, section 3.7. It is natural, because
   paper 01 already holds the parallel summaries. However, paper 01 is
   narrowed to the covariance-moderation specification, is labeled an
   assembled working draft, and states that it has no calibration to a
   real trial. A shape-by-summary study would push it beyond that scope.
2. An extension of paper 02. Not suitable. It concerns the interaction
   under carryover, is already about 3,600 lines, and does not take
   parallel summaries.
3. A new paper (the survey suggests number 16, or an extension of
   paper 04). The question is self-contained, the closed forms exist in
   gxn1, and the literature gap is the paper's motivation.

Recommendation: a new paper, with a one-paragraph pointer in paper 01
section 3.7 and in the Phase B standard-setup panel text of the app.
This is a judgment from the survey, not a verified fact. Reasons:

- Both existing papers are at capacity.
- The audience differs. The new paper addresses trialists choosing a
  primary summary, not N-of-1 biomarker-interaction designers.
- The gxn1 app can serve as the software companion.

Suggested framing: a methodological synthesis with simulation. Title
direction: how the latent-process partition and the visit schedule
determine the power ranking of last-visit, average and slope summaries.
Target journals are those that carry the Frison and Pocock lineage
(Statistics in Medicine, Pharmaceutical Statistics, Trials). The
pharmacometric audience (CPT:PSP, J Pharmacokinet Pharmacodyn) is a
second option if a model-based comparator is added.

## 6. Study outline for the new paper

1. Closed forms for the three summaries under the component-built mean
   (extend `closed_form_between()` if needed; add tests with known
   truth).
2. Factors: br form (Gompertz, emax, weibull, step, dose ramp) at a
   matched week-8 or last-visit effect; visit count and spacing; N;
   covariance (random intercept, AR(1), ratio of signal to noise);
   carryover for crossover arms.
3. Outcomes: power, size, and bias against the closed-form target, with
   Monte Carlo SE, reported in ADEMP form (Morris, White and Crowther
   2019; citation from memory, to be verified).
4. Comparators: MMRM contrast, ANCOVA at the last visit, and, if time
   permits, a model-based analysis in the sense of Karlsson et al.
   (2013).
5. Limitations to state: additivity of drug and placebo components
   (Kirsch 2000); no calibration to a specific disease; missing data
   handled only in the simulation arm.

## 7. Open items before any manuscript use

1. Verify every item not marked Crossref, and read the full text of the
   six closest papers: Frison and Pocock 1992 and 1997, Ashbeck and Bell
   2016, Karlsson et al. 2013, Rutherford and Roose 2013, Hendrickson et
   al. 2020.
2. Run a targeted search on 'placebo response' with 'mixed model' and
   'power', on delayed-treatment-effect work in longitudinal (not
   survival) settings, and on the Mallinckrodt MMRM papers.
3. Resolve the Blackston citation. (Holford and Peace DOIs verified
   2026-12-08.)
4. Confirm that `simulate()` runs between-arm summaries, and add tests
   for `estimand_between()`.
5. Check which of the Zotero items above are already in
   `analysis/report/references.bib` before adding entries.

## Revision history

- 2026-12-07: first version, from four delegated searches. No full texts
  were read.
- 2026-12-08: Holford and Peace DOIs verified against Crossref.
