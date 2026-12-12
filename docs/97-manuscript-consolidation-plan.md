# A Plan to Consolidate Papers 03 to 17 into Seven Manuscripts
*2026-12-11 18:35 PST*

**Author.** pmsimstats team

**Purpose.** This plan proposes to reduce the 15 working papers 03 to 17
to seven manuscripts and one tutorial. Each proposed manuscript
either extends papers 01 and 02 or reports a new direction. Papers 01
and 02 are fixed and are not changed. The plan names a target journal
for each manuscript.

## Method and evidence

Five read-only review agents each read three papers in full. They also
read the READMEs, the 2026-10-28 referee reports and the stored summary
files. Several agents loaded stored results with read-only R scripts.
No agent edited, rendered or reran anything.

| Label | Meaning |
|----------|---------------------------------------------------------|
| agent | reported by a review agent that read the source |
| stored | an agent loaded the stored file and read the number |
| inferred | a judgment by the author of this plan from the reports |

Table: Evidence labels

Almost every statement below is labeled agent or inferred. I did not
reread the manuscripts myself for this plan. Word counts are agent
estimates. Journal fit is my judgment and was not checked against the
journals' current author instructions. Note that *Controlled Clinical
Trials* was renamed *Contemporary Clinical Trials* in 2005, so the plan
uses the current title.

## 1. Findings

### 1.1 Novel content is about half of the total

The 15 papers hold about 146,000 words. The agents estimate the novel
content at roughly 58,000 words (agent, summed from the per-paper
estimates). The rest is restated definitions, glossaries, literature
review, tutorial text and boilerplate.

| Paper | Total words | Novel words | Main novel content |
|-------|-------------|-------------|-------------------------------|
| 03 | 7,400 | 2,800 | class-aware tests fail size |
| 04 | 6,600 | 3,300 | closed-form main-effect power |
| 05 | 7,400 | 3,500 | Hybrid versus parallel sweeps |
| 06 | 8,100 | 3,500 | omitted-component identity |
| 07 | 7,000 | 3,500 | curve family does not matter |
| 08 | 8,500 | 3,000 | dichotomization versus test |
| 09 | 7,900 | 4,500 | dropout by design |
| 10 | 7,100 | 5,000 | exact kappa, mean misfit |
| 11 | 6,500 | 4,500 | dual-channel projection |
| 12 | 3,900 | 0 | retired |
| 13 | 9,400 | 2,000 | drop PB, feasibility bound |
| 14 | 9,400 | 800 | differs from 13 by 800 words |
| 15 | 20,300 | 11,500 | prognostic pathways |
| 16 | 18,900 | 8,500 | calibrated dropout process |
| 17 | 7,500 | 3,800 | bootstrap, slopes, GEE |

Table: Total and novel words per paper (agent estimates)

### 1.2 Five redundancy clusters

1. **Main-effect power.** Papers 04 and 05 ask the same question with
   different data-generating processes (DGPs). They share the carryover
   rules, the ANCOVA comparator and the literature review.
2. **Interaction-test calibration.** Papers 08, 10 and 17 each study why
   the model-based Wald test is conservative and which correction helps.
   Papers 07 and 08 both defer the cause to paper 10. Paper 17 overlaps
   paper 10 on CR2 and GEE and paper 08 on GEE and MMRM.
3. **Prognostic and component structure.** Papers 06, 13, 14 and 15 all
   concern a biomarker correlated with placebo (PB), time-varying (TV)
   or baseline components. The Schur-complement feasibility bound
   appears in papers 06, 13, 14 and 15 and in `docs/65`.
4. **DGP structure.** Papers 03, 07, 11, 13 and 14 each vary one choice
   in the DGP specified by paper 01: the response curve, the component
   set or the moderation encoding.
5. **Dropout.** Papers 09 and 16 each define a dropout process. Paper 09
   defers general machinery to paper 16.

### 1.3 Paper-specific findings

- Paper 12 is retired and has no verified novel content. Its exact
  results sit in the compendium and paper 01.
- Paper 14 differs from paper 13 by about 800 words. Its premise that no
  biomarker-TV parameter exists is false (`c.bm.tv` has existed since
  2026-10-22).
- Paper 05 stores results from an engine DGP that differs from paper 01
  (cross-component correlations 0.1 and 0.05, serial correlation 0.3,
  compounded carryover). Three reruns are pending.
- Paper 06 reports only the unit-test fixture parameter set. Published
  set reruns exist and are not read.
- Papers 07 and 08 cite three power values for the same OL+BDC cell at
  N = 70 (0.782, 0.831 and 0.852). Four setting differences are
  unreconciled.
- No paper among 08, 09, 10, 11 fits A4b, the analysis paper 02
  recommends.
- The labels collide. Paper 15 uses A5 for A4 plus expectancy terms.
  Paper 16 and `docs/86` use A5 for A4b.
- The papers use at least four DGP versions: the fixture set, the
  published set, the extended DGP of paper 01 and the gxn1 package.

## 2. Principles for the consolidation

1. Every manuscript declares one DGP and one analysis ladder. The default
   is paper 01's extended DGP, the published parameter set, anchored
   carryover and the non-PD stop. The default analysis is A4b with CR2
   and Satterthwaite degrees of freedom.
2. Restated material is cut to a citation. Papers 01 and 02 and the
   compendium own the definitions.
3. Each result has one home. The feasibility bound, the omitted
   component identity and the calibration decomposition each appear
   once.
4. A manuscript is merged only when the merged question is single and
   stated in one sentence.
5. No manuscript describes the studies as confirmatory.

## 3. Proposed manuscripts

| ID | Working title | Absorbs | Role |
|----|--------------------------------|------------------|-----------|
| M1 | Power for the main effect | 04, 05 | extends |
| M2 | Calibration of the interaction test | 10, 08, 17, part of 07 | extends |
| M3 | Prognostic biomarkers and omitted components | 15, 06, App. C of 13 | extends |
| M4 | Structural sensitivity of the DGP | 07, 13, 14, 11 | extends |
| M5 | A calibrated dropout process | 16 (Sec. 5, 6.2 to 6.5, 6.11) | new |
| M6 | Dropout, bias and design choice | 09, 16 (Sec. 6.6 to 6.9) | new |
| M7 | Class-aware tests for latent classes | 03 | new |
| T1 | Missing data in N-of-1 trials, a tutorial | 16 (Sec. 2 and 3) | drafted |

Table: Proposed manuscripts

Paper 12 is dropped. Any surviving derivation moves to the compendium
(decided 2026-12-11).

### M1. Power for the treatment main effect of aggregated N-of-1 designs

**Question.** How much of the power advantage of an aggregated N-of-1
design over a parallel group comes from repeated observation, and how
do the carryover rule and the design change the answer?

**Content.** From paper 04 take the closed-form power, the five
carryover rules and the matched-observation comparator. From paper 05
take the estimand-matching device, the Hybrid sweeps over half-life,
heterogeneity, correlation, N and misspecification, and the null-shift
diagnosis. Cut the two literature reviews to one.

**Work needed.** Rerun the paper 05 sweeps on paper 01's DGP with CR2.
Add a random slope or CR2 arm for the heterogeneity sweeps. Add one
Hybrid cell to the paper 04 closed-form check. Estimated length 8,000
words (inferred).

**Target.** *Trials* is the primary target because the audience plans
designs. *Statistics in Medicine* and *Clinical Trials* are
alternatives.

### M2. Calibration of the interaction test in aggregated N-of-1 trials

**Question.** Why is the model-based Wald test conservative, and which
correction restores size without losing power?

**Content.** From paper 10 take the exact population kappa, the
working-covariance and mean-model ladders, and the finding that a
degrees-of-freedom correction cannot repair conservatism. From paper 08
take the dichotomization contrast and the Mancl-DeRouen t-reference
finding as one short section. From paper 17 take the selection-aware
bootstrap interval, the random-slope factorial and the GEE and MMRM
comparison. From paper 07 take the size-deficit paragraph and its
pointer to this paper.

**Work needed.** Fit A4b across the paper 10 ladder. Reconcile the
0.782, 0.831 and 0.852 power values in one run. Move paper 17 to the
published parameter set. Estimated length 10,000 words (inferred).

**Target.** *Statistics in Medicine* is the primary target. *Biometrical
Journal* and *Pharmaceutical Statistics* are alternatives.

### M3. Prognostic biomarkers and omitted components

**Question.** Which analyses of the biomarker-by-drug interaction stay
calibrated when the biomarker is also prognostic, and what does the
omitted-component identity predict?

**Content.** Paper 15 supplies the joint feasibility bounds, the
pathway grid, the trend pathway, the baseline-row sign reversal and the
second stress test. Paper 06 supplies the omitted-variable identity and
the balanced-placebo recovery demonstration. The Schur-complement bound
appears here once, as Appendix C of paper 13 is merged with Appendix B
of paper 15. Paper 17's prognostic cells move here.

**Work needed.** Rerun paper 06 on the published set (stored reruns
exist). Run A4b and A5b under the placebo pathway at N = 280. Rename the
labels to remove the A5 collision. Condense paper 15 from 20,000 to
about 11,000 words (agent estimate of condensed length 8,000 to 9,000,
plus the paper 06 material).

**Target.** *Pharmaceutical Statistics* is the primary target.
*Biometrical Journal* and *Journal of Clinical Epidemiology* are
alternatives.

### M4. Structural sensitivity of the DGP

**Question.** How much do the response-curve family, the component set
and the moderation encoding change power, size and bias?

**Content.** Paper 07 reports that the logistic and piecewise-linear
curves give the same decisions as the Gompertz curve in nearly all 1,000
paired seeds. Papers 13 and 14 merge into one component-drop study
under a single rerun. Paper 11 supplies the dual-channel projection and
the equal-total-line carryover sweep. The merged paper is the sensitivity
companion to paper 01. It could also re-narrate the matched-N
comparison of the two encodings that paper 01 removed (inferred from
`CLAUDE.md`, which says the 15.4% and 6.9% figures are narrated nowhere
live).

**Work needed.** Run one merged grid for the component drops under
c_1 = 0.2, CR2, common seeds and the non-PD stop. Add a three-component
reference grid. Fit A4b and F1 in the paper 11 cells. Estimated length
9,000 words (inferred).

**Target.** *Journal of Statistical Computation and Simulation* is the
primary target. *BMC Medical Research Methodology* is an alternative.

### M5. A calibrated, mechanism-based dropout process for simulation

**Question.** Can one hazard-based process represent the standard
missingness mechanisms, reproduce stated rates and match known
properties?

**Content.** Paper 16, Section 5 (specification and calibration),
Sections 6.2 to 6.5 (calibration, known-mean property, agreement with
paper 02) and Section 6.11 (Figure 4 reproduction). About 6,000 words
(agent).

**Work needed.** The simulation code lives in the external gxn1 package.
Either place the process code in this repository with a tagged release
or write the paper as a software paper. Explain the unresolved
+0.01 offset in null rejection against paper 02.

**Target.** *BMC Medical Research Methodology* is the primary target.
*Journal of Statistical Software* and *The R Journal* are alternatives if
gxn1 is released.

### M6. Dropout, bias and design choice in aggregated N-of-1 trials

**Question.** How do dropout rate and mechanism change bias, precision
and power across designs, and which estimators correct the bias?

**Content.** Paper 09 supplies the paired design comparison and the
finding that rate sets precision while mechanism sets bias. Paper 16
Sections 6.6 to 6.9 supply the interaction bias, IPW and
doubly-robust results. M5 defines the process, so M6 does not.

**Work needed.** Rerun paper 09 on the shared DGP and A4b. Add a
sweep over N and effect size. The paper 09 results use one parameter
point.

**Target.** *Clinical Trials* is the primary target. *Trials* and
*Contemporary Clinical Trials* are alternatives.

### M7. Class-aware tests for latent classes in the Hybrid design

**Question.** Do mixture-based tests hold size and gain power against
the linear mixed model when responders form latent classes?

**Content.** Paper 03 trimmed to the mixture DGP with the marginal
approximation, the size evidence for the `hlme` tests and the
single-resample bootstrap likelihood ratio test. The pilot, the
extended literature review and the taxonomy are cut. The supplement
becomes an online appendix. About 4,500 words (agent).

**Work needed.** Diagnose the rising bootstrap rejection rate.
Fit the A4b comparator. Decide whether to keep the prazosin
application. The `RESULTS-PENDING` marker at line 676 of the current
text must be resolved (docs/95).

**Target.** *Biometrical Journal* is the primary target. *BMC Medical
Research Methodology* and *Statistics in Medicine* are alternatives.

### T1. Missing outcome data in aggregated N-of-1 and crossover trials

**Status.** A first draft exists at
`analysis/report/18-missing-data-tutorial/report.Rmd` (2026-12-11, 14
pages, about 4,600 words with code). It was written from paper 16
Sections 2 and 3 and its literature review of crossover and N-of-1
designs. It no longer depends on the dropout process of M5.

**Open items.** The worked example is a parallel-group trial, because
that is the stored run. An N-of-1 version has not been run. The
literature claims were carried over from paper 16 and not rechecked.
The gxn1 release URL, version and license are placeholders. The author
list, declarations and journal choice are not set.

**Target.** The Tutorial in Biostatistics category of *Statistics in
Medicine*.

## 4. Target journals

| ID | Primary target | Alternatives |
|----|--------------------------|------------------------------------|
| M1 | Trials | Statistics in Medicine; Clinical Trials |
| M2 | Statistics in Medicine | Biometrical Journal; Pharm. Statistics |
| M3 | Pharmaceutical Statistics | Biometrical Journal; J Clin Epidemiol |
| M4 | J Stat Comput Simul | BMC Med Res Methodol |
| M5 | BMC Med Res Methodol | J Stat Software; R Journal |
| M6 | Clinical Trials | Trials; Contemporary Clinical Trials |
| M7 | Biometrical Journal | BMC Med Res Methodol; Stat Med |
| T1 | Stat Med (Tutorial) | Trials |

Table: Target journals (judgment, not checked against author guidance)

## 5. Dependencies and order of work

1. **Fix the shared base first.** Declare the DGP, the analysis ladder
   and the label map in one short side file. Resolve the A5 collision.
   Every later step depends on it.
2. **M3 and M2.** These carry the largest share of verified novel
   content and share the A4b and CR2 machinery. Paper 06 and paper 10
   reruns are partly stored.
3. **M1.** The paper 05 engine rerun gates it.
4. **M4.** One merged component-drop grid gates it. Run it on the
   simulation host with the repair option off.
5. **M5 then M6.** Decide on the gxn1 release before writing M5.
6. **M7.** It is independent of the rest and can proceed in parallel.

Estimated effort is not given. The agents' per-paper estimates in
`docs/95` ranged from 1 day to 2 weeks and do not sum reliably.

## 6. Decisions needed

Decided on 2026-12-11:

1. The target is seven manuscripts, with M5 and M6 kept separate.
2. The gxn1 package will be released. M5 can be written as a software
   and validation paper once a tagged release exists.
3. M4 will rerun the matched-N comparison of the two moderation
   encodings under paper 01's DGP and report it as a main result.
4. Paper 03 stays a stand-alone negative-result note (M7).
5. Paper 12 is retired. Any surviving derivation moves to the
   compendium, not to M4.
6. The tutorial T1 is written (first draft).

Still open:

1. The release of gxn1. Making the repository public, tagging a
   version and choosing a license are not done. Confirm first that the
   repository and its history hold no confidential data. These steps
   gate M5, M6 and the Availability section of T1.

## 7. What was not checked

- I did not reread any manuscript for this plan.
- No agent reran any simulation. Stored numbers were read, not
  regenerated.
- Referee reports dated 2026-10-28 are mostly stale. No referee has read
  the current text of papers 03 to 17.
- Journal author instructions, scope statements and word limits were not
  checked.
- Papers 01 and 02 were not reread. Statements about them come from the
  agents and `docs/95`.
- The novel-word counts are estimates by the agents and are not
  measured.
