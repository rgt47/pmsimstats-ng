# D1. Orientation: question, designs, conventions
*2026-12-12 08:12 PST*

Author: pmsimstats team

Status: second draft, after a referee pass and a cross-document pass. Written from `docs/29`, `analysis/report/NOTATION.md`,
`series/fm2`, `series/ch01`, `series/ch02`, `docs/legacy/50`, the corrected
drafts D2 to D9 and the registers of D10 as read on 2026-12-12.
Derivations are cited to the mathematics
compendium (CM) and to D2 to D9 and are not repeated.

## 1. Purpose, prerequisites and evidence regime

### 1.1 Purpose

This document is the first of the ten consolidated documents of the
pmsimstats-ng program. It tells the reader which of the other nine to open. It states the clinical question and the trial
designs that the program studies. It gives a summary written against the
evidence that exists on 2026-12-12. It tells three kinds of reader where to
start. It fixes the conventions that D2 to D10 share, and it holds the
lexicon and the one table of response-parameter sets.

The program asks whether a baseline measurement predicts how much a drug
helps an individual. It does so by simulating aggregated N-of-1 trials. The
simulations plan the trial and rank the analyses. They do not analyze real
trial data, with one exception that D9 Section 3.5 reports.

We begin with the evidence regime in this section. Section 2 gives the
summary. Section 3 holds the main text in nine parts. Section 3.1 states the
question. Sections 3.2 and 3.3 describe the designs and the exposure clocks.
Section 3.4 states the two processes that generate data. Section 3.5 is the
reading guide. Section 3.6 gives the conventions, Section 3.7 the lexicon
and Section 3.8 the parameter-set table. Section 3.9 gives the evidence
regime of each finding and the open decisions. Sections 4 to 8 hold limitations,
the annex, reproduction notes, open items and closing points. A number trace
closes the document.

### 1.2 Prerequisites and levels

The reader needs no prior document. We write for three levels. Level 1
assumes no statistics beyond the idea of an average. Level 2 assumes one
course in regression. Level 3 assumes mixed models and simulation studies.
Sections 2, 3.1 and 3.2 are level 1 to 2. Section 3.3 is level 2 to 3, and its
first two subsections are level 2. Sections 3.4, 3.6, 3.8 and 3.9 are level 2
to 3. Sections 3.5 and 3.7 serve all levels.

### 1.3 Evidence labels

We use the labels of D2 to D9 and add 'quoted' and 'argued' from `series/fm2`.

- 'Verified (docs/N)' means the cited source ran the computation and stored
  the output. We read the source and did not rerun it.
- 'Reproduced' means we reran arithmetic or a closed form for this document.
  The script is named.
- 'Inspected' means we read code, a stored file or a document.
- 'Quoted' means the value comes from a document that we did not open. We
  cite the document that reports it.
- 'Derived' means the statement follows from an equation in the cited source.
- 'Argued' means a reasoned position that no computation checked.
- 'Inferred' means a judgment from the pattern of the evidence.
- 'Unverified' means we did not check the statement.

The drafts use some labels in different senses. D1 uses 'quoted' for a value
in a document that we did not open. D6 and D9 use it for a value that a source
gives and that we did not check. D1 uses 'reproduced' for closed-form
arithmetic. D7 also counts reruns from stored replicates. We name the sense
whenever it matters. The regime identifiers R1 to R6 and T1 to T5 are local
to each draft in D5 to D9. D1 uses the master identifiers of D10 Section 3.4.

Closed-form values are exact and carry no Monte Carlo standard error (MCSE).
Every simulated value carries its replicate count, and its MCSE where the
source gives one.

### 1.4 Evidence regime of this document

D1 reports no new simulation. Section 6 lists the arithmetic that we
reproduced. It covers the exposure clocks of the Hybrid design, the decay of
the exposure indicator, three Monte Carlo standard errors and the
blood-pressure slopes of CSP 563. Every other number in D1 comes from a
corrected draft, and we name the draft and its section beside the number.
We copied no value that a draft marks unverified.

Four decisions of `docs/96` Section 7 are open. They are decision 4, the rule
for the onset of the biomarker interaction. They are decision 5, which
stress-test numbers survive. They are decision 7, the null rate of analysis
G10 in paper 01 against paper 15. They are decision 10, which closed form D4
reports. D1 carries no number that depends on decisions 4, 7 or 10. It carries
one pair of stored 0.5-week values in finding 7 that touches decision 5. We
label that pair as a value of the stored run. D1 states each open finding as
open and names the documents that hold both sides.

Seven decisions are settled and shape the text. F1 at a fixed 0.2-week
analysis half-life is the recommended analysis, and F1A0B is provisional
(decision 1). The F1A0B power results of two sources are reported by cell and
are not reconciled (decision 2). The 29%, 17% and 19% compounding figures are
kept as values of the published process (decision 3). The 0.2-week policy
holds throughout (decision 6). `docs/legacy/23` is retired (decision 8). The
series moves to `docs/legacy/` and is not deleted (decision 9). CM is
extended with a new Part (decision 11). Decision 12, on who corrects CM, is
decided in part, and Section 3.9.2 states what remains.

All studies in the program are exploratory. None was pre-registered, and none
is confirmatory.

## 2. Summary for a clinician

### 2.1 The question

A participant with posttraumatic stress disorder takes prazosin and improves
by twelve symptom points. One participant cannot tell us how much of the
twelve points the drug produced. The program therefore studies groups of
participants. It asks whether standing blood pressure, measured before
treatment, predicts how much prazosin helps a participant.

An answer needs a trial in which every participant is observed on the drug
and off the drug several times. We call this an aggregated N-of-1 trial,
because the series of all participants are pooled in one analysis. The
difference between the on-drug and off-drug scores removes the participant's
own symptom level. The remaining variation can then be related to the
biomarker. We call this relation the biomarker-by-treatment interaction,
written $\beta_{bm:D}$.

The program compares four designs. Each lasts 20 weeks and has eight visits.
The open-label design (OL) gives the drug throughout. The crossover (CO)
gives drug in one half and placebo in the other. The open-label design with
blinded discontinuation (OL+BDC) starts on drug and then replaces the drug
by placebo without telling the participant. The Hybrid design combines an
open-label start, a blinded discontinuation block and a short crossover. We
use a Hybrid trial of $N = 70$ participants as the running example.

### 2.2 Terms used in the findings

We define here every term that the findings need. Section 3.7 holds the full
lexicon.

- **Carryover and half-life.** Carryover is the drug effect that remains
  after the drug stops. The half-life is the time in which half of that
  remaining effect disappears. The simulations use half-lives of 0 to 2
  weeks. A half-life of 0.1 or 0.2 week describes a response that returns to
  baseline within a day or two (D3 Section 3.3.1). The value for prazosin in
  this disorder is not known.
- **Power and size.** Power is the share of simulated trials in which a test
  finds an effect that is present. Size is the share in which it finds an
  effect that is absent. The target size is 0.05.
- **Replicates and MCSE.** Each simulated result comes from a number of
  replicate trials. The Monte Carlo standard error (MCSE) is the sampling
  error of the result. For a rate of 0.5 over 500 replicates it is 0.022.
- **Closed form.** A closed-form value comes from a formula and not from
  simulated trials. It is exact and has no MCSE.
- **Biomarker-response correlation $c_{bm}$.** The correlation between the
  biomarker and the drug response while on drug. A larger value means a
  stronger interaction. We use 0.25 as the running value.
- **Covariance patterns.** Compound symmetry gives every pair of visits the
  same correlation, here 0.8. The AR(1) pattern lets the correlation fall by
  a fixed factor for each week between visits, here 0.7. The separable form
  applies the same weekly fall to the correlations between the response
  components.
- **Ceiling.** The largest $c_{bm}$ that a valid covariance matrix can carry.
- **Mixed model.** A regression that gives each participant a random
  intercept, which is a personal shift in the average score. Cluster-robust
  standard errors do not rely on the assumed correlation pattern being
  correct.
- **Expectancy.** The participant's belief that the drug is being given. The
  design weight is 1 in open-label visits and 0.5 in blinded visits.
- **AIC and bootstrap.** AIC is a score for choosing among models fitted to
  the same data. A bootstrap resamples the data to correct the size of a
  test.
- **CAPS and CSP 563.** CAPS is the Clinician-Administered PTSD Scale. CSP 563
  is a Veterans Affairs trial that randomized 304 veterans with chronic
  disorder to prazosin or placebo (D9 Section 3.5.2).
- **Contrast.** The contrast of a participant is the average on-drug score
  minus the average off-drug score. A lower variance of the contrast means
  higher power.

### 2.3 Findings

We give each finding with its source and evidence label. Section 2.4 says
which findings predate the parameter-set remediation.

1. **The published code loses the interaction under any carryover.** The code
   of Hendrickson et al. (2020) keeps the biomarker coupled to the drug
   response at full strength at every visit after first exposure, whenever
   any drug response remains. The coupling is then equal on and off drug.
   The closed-form power of the paired-difference test E9 equals the size,
   0.050, at every positive half-life. The variant E9b, which counts baseline
   as an off-drug visit, gives 0.081 (derived, D2 Section 3.3, from `docs/37` Section
   5.1). In the published pipeline with $N = 70$ and $c_{bm} = 0.25$,
   simulated Hybrid power was 0.628 to 0.670 without carryover. At a
   half-life of 0.1 week it was 0.078 to 0.126 in three runs. Each run had
   500 replicates and an MCSE of at most 0.0224 (verified, D2 Section 3.4,
   from `docs/55` Section 7.3).

2. **The published covariance cannot hold the published effect sizes.**
   Compound symmetry with a correlation of 0.8 allows a $c_{bm}$ of at most
   0.256 in the Hybrid design. The published effect sizes were 0.3 and 0.6.
   The published code repaired the invalid matrices without a message
   (quoted, D2 Section 4.1, and D4 Table 5, where D4 reproduced 0.2555).

3. **The ceiling belongs to a covariance pattern and a correlation.** Under
   the separable AR(1) pattern the Hybrid ceiling is 0.440 at a correlation
   of 0.8 and 0.480 at 0.7. The OL+BDC design gives 0.468 and 0.474. A
   higher ceiling does not mean higher power (quoted, D4 Table 5, closed form
   reproduced by D4 and `docs/37` Section 5.8).

4. **Compounding carryover counts elapsed time twice.** The published
   recursion lowers the carryover part of the treatment-effect bias at a
   half-life of 2 weeks. The reduction is 28.8% in the single-cycle design,
   17.2% in the two-cycle design and 19.1% in the Hybrid design. The
   reduction in the total Hybrid bias is 14.7%. These closed-form values
   belong to the published process (quoted, D2 Section 5.4, reproduced by D2
   on 2026-12-11). At the half-lives of the published power results the
   effect on the data is below 0.011 points (quoted, D2 Section 1).

5. **The refined process repairs these defects.** The recommended data
   generator fades the coupling off drug and not only on drug. It makes the
   correlation between visits fall by a factor of 0.7 per week. It fades
   carryover from the last on-drug mean. It stops when a requested effect
   size is impossible. A 500-replicate power file compares the published
   covariance and coupling rules with the refined rules, with anchored
   carryover in both. The published rules gave Hybrid power 0.59 without
   carryover and 0.08 at a half-life of 0.1 week. The refined rules gave 0.51
   and 0.48 at the same two half-lives. The MCSE of each value is at most
   0.022. The published cell has a size of 0.032, and its size-adjusted power
   is 0.74 (quoted, D3 Section 3.9.1, from `docs/36`, binary exposure indicator, published
   parameter set). Finding 1 gives 0.628 to 0.670 for the same cell from
   other runs. D3 does not reconcile the spread.

6. **The recommended analysis is F1 at a fixed half-life of 0.2 week.** F1 is
   a mixed model that includes an exposure indicator, which decays after the
   drug stops, and terms for the expectancy of each visit and its product
   with the biomarker. It uses cluster-robust standard errors. The expectancy
   terms keep the test at its size when the biomarker also predicts the
   placebo response or the natural course. They lower power when the
   biomarker predicts only the drug response. The amount of the lowering
   differs between simulation regimes, and D7 Section 2 gives three values
   side by side. D1 does not carry them, because Section 3.9 lists the choice
   among them as open.

7. **Letting the data choose the half-life needs care.** For the
   interaction, a fixed half-life keeps the size at 0.05. A choice by AIC
   that looks at the tested term raises the size. A choice made without that
   term, with a bootstrap correction, is the provisional analysis F1A0B (D8
   Section 3.10). Two sources report its power. The first is a stored run
   with F1 fixed at 0.5 week. It found size-adjusted power 0.500 for F1A0B
   and 0.352 for F1 at a true half-life of 2 weeks and $c_{bm} = 0.45$, with
   500 trials and an MCSE of about 0.02 per value. Decision 6 says stored
   0.5-week runs are not carried as results, so this pair is a value of that
   run. The second source fixed F1 at 0.2 week. It found a raw rejection rate
   of 0.269 for F1A0B and 0.193 for F1 at a true half-life of 2 weeks and
   $c_{bm} = 0.25$, with about 497 trials and an MCSE of about 0.02. It found
   no gain in the other cells. The metrics, drivers and F1 half-lives differ,
   and the two sources are not reconciled (D8 Section 3.7, decision 2).

8. **The main effect behaves differently.** For the question of whether the
   drug works at all, any choice of the half-life by AIC looks at the tested
   term. The closed-form size of that choice is 0.088 in the Hybrid design.
   A simulation of 600 trials gave 0.093 with an MCSE of 0.012. The
   closed-form size of a fixed 0.2-week analysis is 0.058 at $N = 70$ and
   0.068 at $N = 150$ (D8 Section 1.2, Section 4.4 and Section 9). No
   simulation checks the value at $N = 150$ (D8 open item 9).

9. **The Hybrid design has a lower contrast variance than the crossover.** At
   a within-participant correlation of 0.7 per week, the closed-form contrast
   variance of the Hybrid design is 0.66 to 0.75 of the crossover's (quoted,
   D5 Section 2, reproduced by the D5 referee and not rerun by us). The result
   depends on the correlation pattern. Under compound symmetry the order of
   visits does not matter, and only the balance of on-drug and off-drug visits
   does (D5 Section 2). Stored simulations give absolute powers for the two
   designs. We do not quote them here, because their parameter set was not
   audited (Section 3.9).

10. **The blood-pressure biomarker did not replicate in CSP 563.** The trial
    estimated an interaction of +0.25 CAPS points per 10 mm Hg between arms,
    with a 95% interval of $-2.72$ to 3.21, in 279 participants. The
    prazosin-arm slope was $-0.89$ points per 10 mm Hg, with an interval of
    $-3.14$ to 1.35. The published association of $-14$ points per 10 mm Hg
    lies outside that interval. The interval for $c_{bm}$ is $-0.57$ to 0.48,
    so the trial cannot test the effect sizes of 0.25 to 0.45 that the
    simulations use (quoted, D9 Section 3.5.3, from `docs/69`).

### 2.4 Which results predate the parameter-set remediation

Simulation drivers used three sets of response parameters. Two descend from
a synthetic unit-test fixture and have no scientific basis (`docs/70`). On
2026-11-02 the project chose the published set as the target.

Findings 1 to 4 and 9 use closed forms or the published pipeline, so the
remediation does not change them. Finding 3 uses correlations only. Finding 5
uses the published set. Finding 6 rests on stress-test runs from October 2026
that used the published set, and one rerun of December 2026. The set of the
covariance study rests on an inference of D7, not on a direct listing. The
F1A0B evaluation of finding 7 that fixed F1 at 0.2 week probably used the
affected set. The stored simulation grids of finding 9 probably used it too.
Finding 10 reports observed data. Table 1 in Section 3.9 gives the family,
the parameter set and the status of each. The reruns that the remediation
plan ordered have not been read into any consolidated document.

### 2.5 What is undecided

Four questions remain open. We state both sides in Section 3.9 and do not
choose.

1. How fast the biomarker effect builds up in the first weeks on drug. Two
   rules give different power and sample sizes.
2. Which of the stored stress-test numbers are kept as results.
3. Which of two manuscripts has the correct false-positive rate for the
   analysis that chooses the half-life from the data and corrects the test.
4. Which of two closed-form power formulas D4 reports.

A fifth question, who corrects the mathematics compendium, is treated in
Section 3.9.

## 3. Main text

### 3.1 The question (level 1 to 2)

#### 3.1.1 What a symptom score contains

Imagine a participant in a prazosin trial. After eight weeks the symptom score
has fallen by twelve points. Three processes could have produced the fall.

- The drug could act on the physiology of nightmares. Prazosin blocks
  alpha-1 receptors, which are receptors for norepinephrine on blood vessels
  and in the brain. It lowers noradrenergic tone, the arousal signal of
  norepinephrine, during REM sleep, the sleep stage in which most vivid
  dreams occur.
- The participant could expect the treatment to work. Expectation activates
  documented neurobiological pathways.
- The illness could change by itself. Severity drifts with life events and
  with the time of year.

A single treatment effect cannot separate the three. A split of eight drug
points, three expectation points and one natural point has the same total as
a split of two, eight and two. The clinical meaning differs. The program
therefore writes the score as the baseline minus three response components
(quoted, `series/ch01`, from `docs/24`).

$$
Y_{it} = \mathrm{BL}_i - \bigl(TV_{it} + PB_{it} + BR_{it}\bigr).
$$

Here $\mathrm{BL}_i$ is the baseline score of participant $i$. The component
$BR$ is the biological drug response. The component $PB$ is the
placebo-belief, or expectancy, response. The component $TV$ is the
time-varying natural course. Each component is a reduction in symptoms, so
each enters with a negative sign. Drug effects and interaction coefficients
are negative, and moderation parameters are positive (NOTATION Part 1, rule
5).

#### 3.1.2 The estimand

The estimand is not a treatment effect. It is the interaction of a baseline
biomarker with the drug. A biomarker is predictive if its relation to the
outcome differs between on-drug and off-drug visits. A biomarker is
prognostic if it relates to the outcome whatever the treatment. Only a
predictive biomarker guides the choice of therapy. The core estimand is the
coefficient $\beta_{bm:D}$ of the product of the biomarker and the drug
indicator (NOTATION Part 1).

Hendrickson et al. designed the simulation to plan a trial of prazosin for
posttraumatic stress disorder, registered as NCT03539614. The hypothesis was
that standing systolic blood pressure predicts the symptom reduction that
prazosin produces. A post hoc analysis of an earlier parallel-group trial
had suggested it (quoted, `series/ch01`, from `docs/40` Section 2).

A parallel-group trial answers this question poorly. A participant on placebo
carries no information about that participant's own drug response. In a
design where each participant is on and off drug, the on-minus-off contrast
$\Delta_i$ removes the participant's own level. The interaction is then the
slope of $\Delta_i$ on the biomarker. `docs/68` cites Brookes et al. (2004)
for a rule that an interaction test needs about four times the sample of a
main-effect test of equal size. We took the rule from the source and did not
check it (D5 Section 3.1).

#### 3.1.3 How Hendrickson et al. encoded the biomarker

The published process draws the biomarker, the baseline and the three
responses at every visit from one multivariate normal distribution. It gives
the biomarker a correlation $c_{bm}$ with the drug response at on-drug visits.
It gives the biomarker no correlation with the drug response elsewhere. A
predictive biomarker is then one whose association with the outcome differs
between on-drug and off-drug visits. We call this covariance moderation.

The alternative is mean moderation. The biomarker shifts the drug-response
mean for each participant, in proportion to the centered biomarker. The two
architectures are not rivals in kind. Conditional on the biomarker,
covariance binding is mean moderation with a smaller residual variance
(quoted, `docs/legacy/50`, repeated in `CLAUDE.md`). D3 Section 3.4 states
both and their units.

#### 3.1.4 Why carryover is central

Carryover is the persistence of a drug effect after the drug stops. If the
effect persists, the off-drug visits still show a drug effect, and the
contrast between on and off shrinks. The simulation therefore needs a
statement of how the effect fades. The program describes it by a half-life
$t_{1/2}$, the time in which half the remaining effect is gone.

The plasma half-life of prazosin is about 2.3 hours. The simulation half-life
is a response half-life, which describes how long the improvement persists
after the drug is gone. The project policy takes 0.1 to 0.2 week for it, which
is 17 to 34 hours (quoted, D3 Section 3.3.1, and `CLAUDE.md`). The true
response half-life for prazosin is not known. Longer values are labeled
behavioral scenarios. After one week an effect with half-life 0.2 week has
3.1% of its last on-drug value left. One with half-life 0.1 week has 0.098%
(reproduced, Section 6).

Reusing the published code exposed three defects. All come from the
implementation and not from the idea. The coupling rule removed the
interaction under any carryover. The joint distribution often did not exist,
because the compound-symmetry ceiling was below the published effect sizes.
The carryover recursion counted elapsed time twice. In the published saved
results, Hybrid power at $N = 70$ and a biomarker correlation of 0.3 fell from
0.74 to 0.12 at a half-life of 0.1 week. That is a fall of 84%. At that
half-life 0.1% of the drug effect remains after a week (verified, D2 Section
3.4, from `docs/36` Section 5.1).

#### 3.1.5 What the program adds, and what it assumes

The component split, with its own curve and random effects for the
expectancy response, is an innovation of the Hendrickson framework. It makes
a question askable. A candidate biomarker may predict the pharmacological
response or only the expectancy response. The program also assumes that the
two can be separated. The empirical placebo literature regards them as
separable only with a no-treatment arm, and no design here has one. We
state the assumption and do not defend it (quoted, `series/ch01`, from
`docs/31` Section 16).

### 3.2 The four designs (level 1 to 2)

#### 3.2.1 Common structure

Each design lasts 20 weeks and has eight assessment visits after a baseline
at week 0. The designs differ in blinding, in the number of randomization
paths and in the share of visits on drug. A path is one sequence of drug
states that a participant can follow. Table 2 summarizes them (inspected,
`series/ch02`, `implementations/original/`).

| Design | Paths | Visit weeks | Expectancy $\eta_t$ | On-drug visits | Off-drug visits |
|---|---|---|---|---|---|
| OL | 1 | 2.5, 5, 7.5, 10, 12.5, 15, 17.5, 20 | 1 at every visit | 8 | 0 |
| CO | 2 | same as OL | 0.5 at every visit | 4 per path | 4 per path |
| OL+BDC | 2 | 4, 8, 12, 16, 17, 18, 19, 20 | 1 at visits 1 to 4, 0.5 at 5 to 8 | 6 and 5 | 2 and 3 |
| Hybrid | 4 | 4, 8, 9, 10, 11, 12, 16, 20 | 1 at visits 1 and 2, 0.5 at 3 to 8 | 5, 5, 4, 4 | 3, 3, 4, 4 |

Table 2: The four designs. OL is open label. CO is the traditional
crossover. OL+BDC is open label followed by blinded discontinuation. The
expectancy $\eta_t$ is the design weight for the participant's belief that
the drug is being given. A path is one sequence of drug states.

The Hybrid on-drug counts follow from the drug-state vectors of Section
3.2.3 (reproduced, Section 6). `series/ch02` gives 5 of 8 for paths A and C.
The vectors give 5, 5, 4 and 4 for paths A to D, so path C has four visits.
We corrected this entry.

The OL design has no off-drug visit, so it supplies no within-participant
interaction information. It tests whether the biomarker predicts the rate of
improvement. The CO design has two 10-week blocks, one on drug and one on
placebo, in randomized order. The OL+BDC design gives 16 weeks of open-label
drug and then a 4-week blinded block. In the block, participants stay on drug
for one or two more weeks and then switch to placebo. The text of
`series/ch02` that assigns discontinuation at week 17 to path A and week 18 to
path B is inconsistent with its own vectors. The vectors show that path A is on
drug at weeks 17 and 18 and path B only at week 17 (inspected, `series/ch02`).

#### 3.2.2 The Hybrid design in detail

The Hybrid design was chosen for the prazosin trial. It has three phases
(quoted, `series/ch02`, from `docs/40` Section 2).

- **Open label, weeks 0 to 8.** Every participant starts on active drug and
  knows it. Hendrickson et al. included the phase so that acutely ill
  participants, who would decline a chance of placebo, could enroll. The
  phase adds on-drug visits at full expectancy. Drug response and expectancy
  response cannot be separated inside it.
- **Blinded discontinuation, weeks 8 to 12.** Participants are told that they
  may be switched to placebo. Every path is on drug at week 9. A first
  randomization decides whether the drug stops after week 9 or after week 10.
  Expectancy is 0.5.
- **Crossover, weeks 12 to 20.** Two 4-week blinded periods follow, one on
  drug and one on placebo, in an order set by a second randomization. Each
  period has one assessment at its end, at week 16 and week 20.

The four paths are the two stopping times crossed with the two crossover
orders. The published code allocates participants in fixed numbers, 18, 18,
17 and 17 at a total of $N = 70$, and generates each path separately. The
refined process keeps this allocation (decision of 2026-10-21, inspected,
`CLAUDE.md`). Some stress-test runs randomized the allocation instead, and D10
conflict C-01 records the dispute about one of them.

#### 3.2.3 Drug states and clocks of the four Hybrid paths

The next table gives the drug state and the two exposure clocks at each visit.
Time on drug, $t_{od}$, is the weeks since the current on-drug period began.
Time since discontinuation, $t_{sd}$, is the weeks since the last on-drug
visit, and it is 0 before the participant first takes the drug.

| Path | Drug state, visits 1 to 8 | $t_{od}$ in weeks | $t_{sd}$ in weeks |
|---|---|---|---|
| 1 | 1 1 1 1 0 0 1 0 | 4 8 9 10 0 0 4 0 | 0 0 0 0 1 2 0 4 |
| 2 | 1 1 1 1 0 0 0 1 | 4 8 9 10 0 0 0 4 | 0 0 0 0 1 2 6 0 |
| 3 | 1 1 1 0 0 0 1 0 | 4 8 9 0 0 0 4 0 | 0 0 0 1 2 3 0 4 |
| 4 | 1 1 1 0 0 0 0 1 | 4 8 9 0 0 0 0 4 | 0 0 0 1 2 3 7 0 |

Table 3: Drug state and clocks by visit for the Hybrid paths (reproduced,
Section 6, in agreement with `series/ch02`)

The paths differ in drug state only at weeks 10, 16 and 20. At weeks 4, 8, 9,
11 and 12 every path is in the same state. On re-exposure in the crossover the
time-on-drug clock restarts at zero, so it is 4 weeks at the re-exposure visit.
A participant's drug response restarts its curve at that point (inspected,
`series/ch02`).

### 3.3 Exposure clocks, expectancy and carryover (level 2 to 3)

#### 3.3.1 One clock for each component

A clock is a running count of weeks that starts at an event. Each response
component has its own clock and its own mean curve (quoted, `series/ch02`,
`docs/40` Section 3).

| Component | Clock | Mean at visit $t$ | SD |
|---|---|---|---|
| $BR$ | $t_{od}$, time on drug | Gompertz curve in $t_{od}$, plus carryover | 8 |
| $PB$ | $t_{pb}$, time under expectancy | $\eta_t$ times a Gompertz curve in $t_{pb}$ | $10\,\eta_t$ |
| $TV$ | $w_t$, calendar week | Gompertz curve in $w_t$ | 10 |

Table 4: Clock, mean and standard deviation of the components under the
published parameter set

The modified Gompertz curve starts at zero and rises slowly at first. It then
rises faster and levels off at a ceiling. The curve describes a response that
builds up over several weeks and then stops growing. It is $G(t; m, d, r)$ with ceiling $m$ in points,
displacement $d$ and rate $r$ per week. It is offset to pass through the
origin. NOTATION Part 3 gives the form, and D3 Section 3.2.3 gives its
landmarks. The published drug response has $m = 10.99$, $d = 5$ and
$r = 0.42$. With these values the curve reaches 96.8% of its ceiling at
12 weeks on drug (reproduced, Section 6). The natural-course and expectancy
curves share $m = 6.51$, $d = 5$ and $r = 0.35$. No data identify the two
separately (D2 Section 2.3).

Expectancy acts twice. The design expectancy $\eta_t$ scales both the mean
and the standard deviation of the expectancy response. Blinding at week 9
halves the response and halves its variability. In the Hybrid design every
path has the same visit weeks and positive expectancy throughout. The natural
course and the expectancy response then have the same mean in all four paths.
Only the drug response differs between paths.

#### 3.3.2 Carryover on the mean

After the drug stops the drug-response mean falls. The refined process
anchors the fall at the last on-drug mean $\mu_{\text{last}}$.

$$
\mu_{BR,t} = \mu_{\text{last}}\, 2^{-t_{sd}/t_{1/2}}.
$$

Consider Hybrid path 1. The drug-response mean at week 10 is 10.19 points
with $m = 10.986$. At week 11 the time since discontinuation is 1 week. With
a half-life of 0.2 week the mean is 0.32 points. With a half-life of 1 week
it is 5.09 points (reproduced, Section 6, closed form).

The published code multiplies the previous visit's mean by a decay factor
computed from the cumulative time since discontinuation. Elapsed time is then
counted twice from the second off-drug visit of a run. We call this the
compounding recursion. D2 Section 5 treats it and D3 Section 3.3 states the
anchored form.

#### 3.3.3 The analysis indicator and two half-lives

The analysis does not know the drug response. It builds a continuous
exposure indicator $D_{bc}$. The indicator is 1 on drug. Off drug after first
exposure it is $2^{-t_{sd}/t_{1/2}^a}$, where $t_{1/2}^a$ is the half-life that
the analyst assumes. Before first exposure it is 0. NOTATION rule 1 keeps the
binary state $D_{it}$ and the continuous indicator $D_{bc,it}$ apart.

Two half-lives must never be confused. The data-generating half-life
$t_{1/2}$ describes the simulated drug. The analysis half-life $t_{1/2}^a$ is
an input of the model. The policy of 2026-10-11 fixes $t_{1/2}^a$ at 0.2 week
when it is fixed. The grid for data-chosen values in new runs is 0, 0.2, 0.5,
1 and 2 weeks (quoted, `CLAUDE.md`).

The next table gives $D_{bc}$ at $t_{1/2}^a = 0.2$ week for the Hybrid paths.
It corrects one entry of `series/ch02`, which gives about $1.2 \times 10^{-6}$
for a four-week gap. The value is $2^{-20}$, which is $9.5 \times 10^{-7}$
(reproduced, Section 6).

| Visit | Week | Path 1 | Path 2 | Path 3 | Path 4 |
|---|---|---|---|---|---|
| 4 | 10 | 1 | 1 | 0.031 | 0.031 |
| 5 | 11 | 0.031 | 0.031 | 0.00098 | 0.00098 |
| 6 | 12 | 0.00098 | 0.00098 | 0.000031 | 0.000031 |
| 7 | 16 | 1 | $9 \times 10^{-10}$ | 1 | $3 \times 10^{-11}$ |
| 8 | 20 | $9.5 \times 10^{-7}$ | 1 | $9.5 \times 10^{-7}$ | 1 |

Table 5: Exposure indicator at $t_{1/2}^a = 0.2$ week, visits 4 to 8
(reproduced, Section 6). Visits 1 to 3 equal 1 on every path.

#### 3.3.4 Sample size and paths (level 2 to 3)

$N$ is the total number of participants across all paths. A design with $P$
paths allocates about $N/P$ to each. In the package, `generateData` treats its
`N` as the count for one path. `generateSimulatedResults` treats `N` as the
total and splits it. Three driver families fix the per-path count instead, so
the reported $N$ cannot be taken on trust (NOTATION Part 1, rule 4, and the
sample-size section of Part 2).

A comparison across designs with different numbers of paths must match the
total. In 2026-08 papers 01 and 09 were rerun with every design at a total of
$N = 70$, and Hybrid power changed materially. An unmatched comparison can
manufacture a robustness finding out of a ceiling effect (quoted, NOTATION
Part 2). We do not repeat the stored percentages. They used non-comparable
absolute-power baselines, and no live manuscript narrates them (D10 open item
23).

### 3.4 The two processes in brief (level 2 to 3)

The published process is Hendrickson's `generateData()` and
`buildtrialdesign()` at commit `58b32a9`. A snapshot of its `generateData.R`
is at `analysis/data/quick-sim/hendrickson-58b32a9/R/generateData.R`. The
directory `implementations/original/` is neither the published code nor the
2024 head. The 2024 head, commit `06dac83`, is vendored at
`analysis/scripts/quick-sim/hendrickson-original-comparison/vendored-hendrickson-generateData.R`.
That head defaults to a scale factor of 2 in the carryover exponent
(inspected, D2 Section 2.1). The refined process is the recommended
generator. Table 6 lists the differences that matter for reading
D2 to D9. D2 Section 9 holds the full reconciliation ledger with the 2024
head as a third column.

| Component | Published process | Refined process |
|---|---|---|
| Within-component correlation | compound symmetry, 0.8 at every lag | AR(1), 0.7 per week |
| Cross-component correlation | 0.2 at the same visit, 0.1 elsewhere | separable, 0.2 times the AR(1) decay |
| Biomarker coupling | step rule, full strength while any drug mean remains | graded, full on drug and fading off drug, 0 before first exposure |
| Carryover on the mean | compounding recursion | anchored at the last on-drug mean |
| Invalid matrices | silent repair | stop with an error |
| Allocation to paths | fixed numbers | fixed numbers, as published |
| Analysis | `lmer`, binary indicator, random intercept | F1, fixed half-life 0.2 week |

Table 6: Published and refined process (inspected, D2 Sections 2.4 and 9, D3
Section 3.1.2)

Two features of the refined process need a note. The coupling is computed
from $t_{sd}$ and not from the response mean, so it does not depend on the
carryover correction. The refined process also keeps the restart of the
drug-response curve at each re-exposure, as the published code does (D3
Section 3.1.2).

Silent repair is locked off in the package. Since 2026-10-26 the argument
`stopOnNonPD` defaults to `TRUE`. Since 2026-10-28 the repair branches run
only when the session sets `options(pmsimstats.allow_repair = TRUE)` and
`stopOnNonPD = FALSE` (quoted, `CLAUDE.md`). The directory `implementations/original` is a third variant and not a
frozen copy of the published code (D10 errata E-39 and E-41). It is not part
of the lock.

### 3.5 Reading guide (all levels)

#### 3.5.1 The eleven documents

| Document | Content | Level |
|---|---|---|
| D1 | question, designs, conventions, lexicon, parameter sets | 1 to 3 |
| D2 | the published process, its three defects, the 2024 revision | 3 |
| D3 | the refined process, carryover, architectures, onset rules | 3 |
| D4 | covariance, coupling ceiling, closed-form power | 3 to 5 |
| D5 | design efficiency, schedules, Hybrid against crossover | 3 |
| D6 | the analysis model, F1, inference, the baseline row | 3 to 4 |
| D7 | evidence from the covariance study and the stress test | 3 |
| D8 | choosing the half-life, and the main effect | 3 to 4 |
| D9 | tutorials, recipe, real trials, software | 1 to 3 |
| D10 | registers and project record | 2 to 3 |
| D11 | the Hybrid design, its components, the biomarker band under the refined process (added 2026-12-15, from `docs/40`) | 2 to 3 |

Table 7: The consolidated documents

Most documents from D2 to D9 follow one skeleton. Section 2 is a summary for
a clinician. Section 3 is the main text. Limitations, a mathematical annex,
reproduction notes, open items and closing points follow. D2 and D7 deviate
in their section order, and D2 has no number trace. D10 Section 3.1 joins the
traces that exist.

#### 3.5.2 Path for the clinician or trialist

This path needs levels 1 and 2 and no derivation. Read the documents in the
order below.

1. D1 Sections 2 and 3.1 to 3.3, for the question and the designs.
2. D9 Section 2, then Section 3.1 (building the analysis one component at a
   time), Section 3.2 (designing the trial) and Section 3.4 (the recipe for
   F1 with two worked examples).
3. D5 Section 2 and Section 3.12, the design procedure with ten steps.
4. D9 Section 3.5, for what CSP 563 and the prazosin trial show.
5. D7 Section 2 and D8 Section 2, for which analysis is safe and how the
   half-life enters.
6. D10 Section 2 and Section 3.6, for what is undecided.

A clinician who plans a trial should read three caveats first. The effect
sizes of the simulations are an order of magnitude below the published
association, and CSP 563 did not replicate that association. The half-life of
benefit after prazosin stops is not known. No source reports an analysis of
real aggregated N-of-1 data with these methods (D9 Section 3.5).

#### 3.5.3 Path for the statistician

This path needs level 3. Read the documents in the order below.

1. D1 Sections 3.6 and 3.8, for conventions and parameter sets.
2. D2, for what the published code does and why its power collapses.
3. D3 Sections 3.1, 3.3, 3.5 and 3.6, for the specification and the two onset
   rules.
4. D4 Sections 3.1 to 3.4, for the estimand, the ceiling and closed-form power.
   CM holds the derivations.
5. D6 Sections 3.2 to 3.7, for exposure coding, baseline, inference and F1.
6. D7 Sections 3.1, 3.4 and 3.7, for the size and power criterion, the stress
   protocol and the 0.2-week rerun.
7. D8, for the half-life selection and the main effect.
8. D5 Sections 3.3 to 3.8, for design efficiency.
9. D10 Sections 3.1, 3.4 and 3.6, for the number trace, the regime register
   and the open items.

Regime labels differ between drafts. D10 Section 3.4 maps them to one set of
identifiers, and a statistician should cite that register.

#### 3.5.4 Path for the developer

This path concerns the code and the run infrastructure.

1. D1 Sections 3.6.6 and 3.8, for software conventions and the parameter sets
   that the drivers use.
2. D3 Section 3.7, which holds the roadmap table. Its status column is checked
   against `R/generateData.R`. Also D3 Section 3.5.8, on stopping and not
   repairing.
3. D9 Section 3.6 (the package `gxn1`) and Section 3.7 (the simulation-host
   workflow).
4. D10 Section 3.10 and open items 17, 18, 43, 44 and 45, for the status of the
   implementations.
5. D2 Section 2.1, for the location of the published code, the 2024 head and
   the third variant in `implementations/original/`.

The compounding carryover remains in `implementations/original-extended` and
in `implementations/nof1power`, the engine of paper 05. The package and the
`tidyverse` collection anchor it (D10 open item 17). D10 open item 18 records
that the package still builds the compound-symmetry and non-separable forms in
`R/generateData.R` and builds the separable form only in the drivers.

### 3.6 Conventions

#### 3.6.1 Notation

`analysis/report/NOTATION.md` is the single source of truth for symbols, code
identifiers and controlled vocabulary. Where a consolidated document and
NOTATION differ, NOTATION governs. The five rules that the symbols encode are
the following.

1. $D_{it}$ is binary and $D_{bc,it}$ is continuous. Never use one for the
   other.
2. $c_{bm}$ is a correlation and $\beta_{bm}$ is a multiplier. They are
   calibrated to a common numeric scale, but they are not interchangeable.
3. Use mathematics in model definitions and code identifiers in code contexts.
   Do not mix the two in one expression.
4. $N$ is the total sample size across all paths.
5. State the sign convention. The components are reductions, so treatment
   effects are negative and moderation parameters are positive.

Two renames of 2026-12-11 affect the reading of D2 to D9. The exposure
profile of mean moderation is $\Pi_t$, and it was $h_t$. The condition effect
of the repeated-measures ANOVA model is $\vartheta_j$, and it was $\phi_j$.
The first collided with the drug-response time course $h(t)$, and the second
with the decay family $\phi$. The same revision registered $\chi_A$ for the
mixing weight of the dual-channel family, $\operatorname{gap}$ for the
coupling-gap factor of paper 12 and $d_t$ for the calendar-week spacing of
visits. The letters $\omega$, $G$, $R$ and $a$ were reviewed on 2026-12-13.
The pharmacodynamic sensitivity $\omega_i$ is now $\varsigma_i$, the product $G$
is now $\Gamma$, the responder label $R_i$ is $Z_i$, and the ceiling scalar $a$
is $\mathsf{a}$. The letters $\omega$ and $R$ keep two local meanings each
(NOTATION, Revision 2026-12-11).

Seven decisions of 2026-10-09 settle other collisions. The main ones follow.

- $\tau^2$ is the between-participant variance of the drug effect. The
  residual variance of the paired contrast is $\sigma_\Delta^2$.
- $\eta_t$ is the design expectancy, with 1 for open label, 0.5 for blinded
  and 0 at baseline.
- $\rho$ is the AR(1) correlation per week. The common correlation of a
  compound-symmetry construct is $\rho_{cs}$.
- $\beta_T$ is the coefficient of linear time in calendar weeks.
- The Gompertz curve uses $m$, $d$ and $r$ in mathematics and `maxr`, `disp`
  and `rate` in code.
- The normal law is written with a script $\mathcal N$, because plain $N$ is
  the total sample size.

The linter `perl tools/notation-lint.pl` checks a manuscript for four
things. It flags a bare `Dbc` or `Sx` outside a code span. It flags the legacy
specification labels in the A series outside paper 02. It flags a value of $N$
qualified as a per-path count. It flags the plain letter $N$ used for the
normal law.

#### 3.6.2 Prose terms and process names

Prose terminology follows `series/fm2` and `docs/30`. We write 'participant'
and never 'patient', 'visit' and never 'occasion', and 'off-drug period' and
never 'washout' for the span after discontinuation. Designs are OL, CO, OL+BDC
and Hybrid, with the last capitalized. The estimand is the biomarker-treatment
interaction.

Process names are fixed. The published process is the code at `58b32a9`. The
2024 revision is the commits `8609f12`, `f6ee86d`, `f70f86d` and `325314f`.
The refined process is the recommended generator of Table 6. The published
construct is the covariance construct of the published process alone, with
whatever coupling the context states. Configurations A to F label covariance
and coupling constructs, and a document always gives $\rho$ with a
configuration. Configuration C is separable AR(1) with graded coupling. It
is not the refined process, because it omits anchored carryover and the stop
rule. The letter C in 'Architecture C' is retired and means nothing now.

Manuscript prose says 'biomarker-response correlation' and avoids 'coupling'.
Paper 01 describes extensions to the original process and does not critique
Hendrickson et al. (`CLAUDE.md`, Documentation conventions).

#### 3.6.3 Units

The carryover half-life is in weeks in the interaction manuscripts and in the
main-effect track. The test-procedure manuscripts quote it in days on a
pharmacokinetic scale, with a units paragraph that gives the conversion of
7 days to 1 week (NOTATION Part 1, Units). Visits are weekly in both
conventions.

#### 3.6.4 Monte Carlo conventions

Every simulation study follows ADEMP, the framework of Morris, White and
Crowther (2019). It states aims, data-generating mechanisms, estimands,
methods and performance measures. The rules below come from `series/fm2`,
from `docs/45` Section 2, `docs/46` Section 3 and `docs/57` Section 8.1, and
from the CM section 'Shared performance measures'.

- **MCSE with every number.** A rejection rate $\hat\pi$ over $n$ replicates
  has $\mathrm{MCSE} = \sqrt{\hat\pi(1-\hat\pi)/n}$. A difference between
  independent runs has $\sqrt{\mathrm{MCSE}_1^2 + \mathrm{MCSE}_2^2}$. A paired
  comparison within a run uses McNemar's test.
- **Size band.** For a pooled null rate over $n$ null trials the band is
  $0.05 \pm 2\sqrt{0.05 \times 0.95/n}$. For 12,000 trials it is 0.046 to
  0.054. The per-cell cap is 0.075, and a prognostic cell above the cap raises
  a flag.
- **Distance from nominal.** The phrase 'k MCSE above 0.05' uses the MCSE at
  0.05 and not at the observed rate.
- **Replicate bands.** A number that enters a decision needs at least 1,000
  null replicates and at least 500 alternative replicates. Smaller runs are
  labeled 'illustration' or 'pilot'.
- **Size-adjusted power.** CM defines it in the section 'Size-adjusted
  power'. Maximin shortfall states its cell set in the caption.
- **Warp-speed bootstrap.** A rate from one resample per trial, after
  Giacomini, Politis and White (2013), is labeled warp-speed. Its MCSE is
  computed by resampling trials and exceeds the binomial value. The binomial
  value is never quoted alone for such a rate.
- **Platform.** Results from the container and from a local session are not
  draw-for-draw identical because the linear-algebra libraries differ. Arms
  that must be paired trial by trial run on one platform.
- **Allocation.** Every study table states whether allocation is fixed or
  randomized.

Table 8 gives the MCSE values that recur in D2 to D9. We reproduced them in
Section 6.

| Rate | $n = 250$ | 500 | 1,000 | 2,000 | 11,000 | 12,000 |
|---|---|---|---|---|---|---|
| 0.05 | 0.0138 | 0.0097 | 0.0069 | 0.0049 | 0.0021 | 0.0020 |
| 0.5 | 0.0316 | 0.0224 | 0.0158 | | | |

Table 8: Binomial MCSE at the nominal size and at power 0.5 (reproduced,
Section 6)

#### 3.6.5 Analysis labels

The stress-test labels are keys in stored files, so they are kept. These are
S, F1, F1A, F1A0, F1A0B, G1, G2 and the others in the label map of D10
Section 3.2. New and local labels follow the scheme of decision DQ-5.
Main-effect analyses carry the prefix `M-`, as in `M-F1`. Paper-local codes
carry a paper prefix, as in `02-G1`. The prefixes `CV-` and `PUB-` for
covariance-study and published analyses were proposed on 2026-10-11 and are
not yet applied. A document names the track at first use, for example
'interaction analysis F1'.

Four collisions need a warning. Paper 02 uses G1 and G2 for other analyses
than the stress test. We write 'stress-test G1' for the second pair. The run
labels C1 and C2 of the covariance study in Table 1 also collide with the
analysis labels C1 and C2 of the stress test.

The display ladder A0 to A6 and A0b to A4b of papers 01, 02 and 15 maps to the
stored codes through `to_a()` in `spec-labels.R`. The label A5 meant A4 with
the baseline row until 2026-12-11. It now means A4 plus the expectancy
terms, and we write A4b for the baseline-row analysis (D10 Section 3.2).

F1 is 'S plus `De + bmc:De`'. S is `Sx ~ bmc + t + Dbc + bmc:Dbc` with a
random intercept, `corCAR1` residuals, CR2 standard errors and the baseline
row. The F-family names extend F1 with a half-life chosen from the data. D8
Section 1.2 explains them.

#### 3.6.6 Software and workflow

The tests use `tinytest`, placed in `inst/tinytest/`, and `make test` runs
them. Documents render through `bash tools/render.sh <path>`, which stamps
provenance and stages a dated copy in `share/`. Whitepapers render from inside
`docs/` so that figure paths resolve.

Long runs go to the simulation host with `simrun`. The default host, zeus,
gives each job 8 cores and 24 GB, enforced by a cgroup. Worker pools size
themselves with `parallelly::availableCores()`, because
`parallel::detectCores()` overstates what a job may use. The job numbers of the
two hosts are separate, so a bare job number is ambiguous (D10 Section 3.1.1).
All of this is quoted from `CLAUDE.md`.

### 3.7 Lexicon (level 1 to 3)

The full lexicon is `docs/29`. It has 13 sections with cross-field synonyms,
and `CLAUDE.md` counts 241 terms in it. It was mined from 72 articles of the project Zotero
library, and it is a working glossary (quoted, `docs/29`, Provenance). This
section keeps the terms that D2 to D9 use. Each entry has one sentence.

**Designs and conduct**

- **N-of-1 trial.** A controlled experiment in one patient who switches
  between treatments several times.
- **Aggregated N-of-1 trial.** Many single-patient series pooled into one
  mixed model.
- **Open label (OL).** Every participant and clinician knows the drug is
  given.
- **Blinded discontinuation (BDC).** A phase in which active drug is
  secretly replaced by placebo.
- **Crossover (CO).** Each participant receives drug and placebo in
  sequence, in randomized order.
- **Hybrid design.** Open label, then blinded discontinuation, then a short
  crossover. It is the reference design.
- **Path.** One sequence of drug states that a participant can follow.
- **Period, cycle, washout.** A period is a block on one treatment. A cycle
  is one pass through the treatments. A washout is a gap that lets effects
  clear.

**Exposure and response**

- **Carryover.** Persistence of a drug effect after the drug stops.
- **Half-life $t_{1/2}$.** The time in which half of the remaining effect is
  gone.
- **Analysis half-life $t_{1/2}^a$.** The half-life the analysis assumes when
  it builds $D_{bc}$.
- **Anchored carryover.** Decay from the last on-drug mean.
- **Compounding carryover.** The published recursion, which counts elapsed
  time twice.
- **Expectancy $\eta_t$.** The design weight of the belief in treatment, 1
  open label and 0.5 blinded.
- **Drug response $BR$.** The pharmacological improvement.
- **Placebo-belief response $PB$.** The improvement from expecting
  treatment.
- **Natural course $TV$.** Improvement that would occur without treatment.
- **Gompertz curve.** A saturating curve for each component, with ceiling,
  displacement and rate.
- **Time on drug $t_{od}$, time since discontinuation $t_{sd}$.** The two
  clocks of Section 3.2.3.

**Biomarkers and interaction**

- **Biomarker.** A baseline measurement, here standing systolic blood
  pressure.
- **Predictive biomarker.** One that forecasts differential benefit from the
  drug.
- **Prognostic biomarker.** One that predicts the outcome whatever the
  treatment.
- **Biomarker-treatment interaction $\beta_{bm:D}$.** The estimand. It is
  also called heterogeneity of treatment effects.
- **Covariance moderation.** The interaction lives in the biomarker-response
  correlation.
- **Mean moderation.** The interaction lives in the drug-response mean.
- **Coupling $g_t$.** The fraction of $c_{bm}$ present at visit $t$.
- **Step rule, graded rule.** The step rule keeps full coupling while any drug
  mean remains. The graded rule fades it off drug.
- **Coupling gap.** The mean on-drug coupling minus the mean off-drug
  coupling.
- **Coupling ceiling $c_{bm}^{\ast}$.** The largest $c_{bm}$ for which the
  covariance matrix is positive definite.

**Covariance**

- **Compound symmetry.** Every pair of visits has the same correlation.
- **AR(1).** Correlation falls by a factor $\rho$ per week of separation.
- **Separable.** The covariance of the whole trial is built from two smaller
  matrices, one for the correlation between components and one for the
  correlation between visits. A Kronecker product multiplies each entry of
  the first matrix by the whole second matrix.
- **Positive definite.** A valid covariance matrix has this property. It means
  that every weighted sum of the variables has a positive variance.
- **Nugget.** Visit-specific measurement error that no other visit shares.

**Analysis and inference**

- **Linear mixed model (LME).** A regression with participant-level random
  effects.
- **Random intercept.** A participant-specific shift of the mean.
- **`corCAR1`.** Continuous-time AR(1) residual correlation.
- **Working covariance.** The residual covariance that the model assumes,
  which may differ from the true one.
- **Cluster-robust standard error.** A standard error that treats each
  participant's rows as one cluster and does not rely on the working
  covariance being correct.
- **CR2.** A small-sample corrected cluster-robust variance estimator.
- **Kenward-Roger (KR).** A small-sample degrees-of-freedom correction.
- **Baseline row.** The week-0 score kept as an outcome row.
- **Paired contrast E9.** Each participant's on-drug mean minus off-drug
  mean, regressed on the biomarker. E9b counts baseline as an off-drug visit.
- **F1.** The recommended analysis, S plus the expectancy terms.
- **F1A, F1A0, F1A0B.** F1 with the half-life chosen by AIC, chosen on the
  null model, and chosen on the null model with a bootstrap calibration.
- **AIC.** An information criterion that ranks models by fit and penalty.

**Performance and missing data**

- **Size.** The rejection rate under the null. The nominal value is 0.05.
- **Power.** The rejection rate under a stated alternative.
- **Size-adjusted power.** Power after a correction for the size of the test.
- **MCSE.** The Monte Carlo standard error of a simulated rate.
- **Maximin shortfall.** The worst gap between an analysis and the best
  analysis over a set of cells.
- **$\kappa$.** The ratio of mean reported standard error to empirical
  standard deviation.
- **MCAR, MAR, MNAR.** Missing completely at random, at random given observed
  data, and not at random.

**Same concept, different name.** Biostatistics writes 'patient-by-treatment
interaction'. Psychometrics writes 'subject-by-treatment interaction'.
Precision medicine writes 'heterogeneity of treatment effects'. Biostatistics
writes 'serial correlation', and single-case research writes
'autocorrelation' (quoted, `docs/29` Section 12).

### 3.8 The table of response-parameter sets

Four sets appear in the sources, and `docs/70` Section 2 defines three of them.
The set decides whether an absolute power or size can be carried to the refined
process. The ceilings do not depend on it, because they use only the
correlation matrix.

| Set | TV curve, max and rate | SD of TV, PB, BR | Biomarker mean and SD | Baseline mean and SD | SD of change from baseline | Results that used it |
|---|---|---|---|---|---|---|
| Published, `58b32a9`, `extracted_rp.rda`, `extracted_bp.rda` | 6.506, 0.35 | 10, $10\eta_t$, 8 | 124.3, 15.4 | 83.1, 18.5 | 16.1 to 19.1 simulated | closed form and studies 2 and 3 of paper 01, papers 07, 11, 13, 14, `04-power-simulation.R`, `11-strawman-stress-test.R`, `figure4/`, all D7 runs |
| simcore2026, `default_*()` of `simulation-core.R` | 10.986, 0.42 | 6, $2\eta_t$, 8 | 0, 1 | 70, 10 | about 11.5 by hand | paper 01 driver 19 and `26-co-dbc-fix-paired.R`, paper 02 drivers `01`, `06`, `27`, `32`, `36`, `38`, `41`, `cr2-olbdc-check`, paper 10, probably the grids of jobs 40 and 27 |
| Unit-test fixture of 2026-03-25 | 10.986, 0.42 | 5, $2\eta_t$, 5 | 0, 1 | 70, 10 | about 8.5 by hand | papers 03, 06, 08, 09 |
| CSP 563 observed | not identifiable | not identifiable | mean 129.8, SD 14.2 | mean 81.1, SD 16.0 (estimated) | 17 to 24, increasing | sensitivity arm for papers 01 and 02 only |

Table 9: Response-parameter sets and the results that used them (inspected,
`docs/70` Sections 2 and 4, `docs/74` Sections 1 and 3, D10 Section 3.3)

Six remarks qualify Table 9.

1. The TV curve column follows `docs/70`. The drug-response curve of the
   published set is $m = 10.99$ and $r = 0.42$ (D2 Section 2.3). `docs/70`
   lists no separate drug-response curve for the other sets, and D3 Section
   3.1.3 notes that simcore2026 gives the natural course the drug-response
   curve.
2. `docs/69` lines 342 and 343 label the CSP 563 entries. The biomarker mean
   is 129.8 and its SD is 14.2 mm Hg. The baseline mean is 81.1 and its SD is
   16.0, labeled estimated (inspected). The TV, PB and BR
   split, the expectancy weight and the half-life cannot be identified from
   CSP 563 (`docs/69`).
3. With the published values passed in, the `simulation-core.R` generator
   reproduces the closed form. E9 power is 0.280 with MCSE 0.014 against
   0.285. The SD of change is 19.1 and 16.1 against 19.2 and 16.0 (verified,
   `docs/70` Section 2). The sets differ only in their parameters.
4. Two papers use their own sets and are out of scope of the remediation.
   Paper 04 uses its main-effect parameters, and paper 05 uses a unit-scale
   set.
5. `docs/70` recommends Option A, the published set, as the target. Option B
   would calibrate to CSP 563 and could not identify the components. The
   working protocol `csp563-calibrated/00-plan.md` treats it as a sensitivity
   arm. `docs/74` extends the plan to papers 01, 02, 03, 06, 08, 09 and 10.
   Wave 1 was submitted on 2026-11-03 at commit `9d7821e` (D10 Section 3.3.1).
6. A second defect sits beside the parameter error. The paper 02 drivers set
   `c.cfct` to 0.1 and the refined process specifies 0.2. The drivers of
   papers 05, 06, 13 and 14 still set 0.1 (`docs/95`, quoted in D10 Section
   3.3.1).

### 3.9 Evidence regimes and open decisions (level 3)

#### 3.9.1 Regimes of the headline findings

Table 1 states for each family of results in Section 2.3 which parameter set
it used and whether the remediation changes it. It uses the master
identifiers of D10 Section 3.4. The identifiers are these.

- C1 to C4 are the passes of the covariance study of `docs/45`. C1 is the
  main pass with recursive carryover. C2 holds the follow-up and exposure
  passes. C3 is the anchored rerun of the main pass. C4 is the pre-exposure
  coding check. The labels C1 and C2 also name two analyses in the label map of
  D10 Section 3.2, and the two uses are unrelated.
- T1 to T5 are runs of the stress test of `docs/46` and `docs/47`. T1 is the
  stored run of 2026-10-07. T2 is the anchored rerun of jobs 15, 21 and 22.
  T3 is a run on fresh trials. T4 is a run with fixed allocation, and D10
  records it as undated. T5 is the rerun at the 0.2-week analysis half-life.
- X57 is the extension of `docs/57` Section 8, run as job 14. X64 is the
  evaluation of `docs/64` with the paper 02 driver.
- G9A and G9B are the stored tutorial grids of paper 01 (job 40) and paper 02
  (job 27).

| Family of results | Parameter set | Status against the remediation |
|---|---|---|
| Findings 1, 2, 4, closed forms and the published pipeline | published | not applicable, no driver set involved |
| Finding 3, ceilings | correlations only | unaffected, because ceilings use no response SD (inspected, `docs/70` Section 4) |
| Finding 5, 500-replicate power file | published | unaffected (inspected, `docs/70` Section 4) |
| Finding 6, stress-test runs T1 to T3, T5 | published | T1 to T3 predate 2026-11-02 and `docs/70` Section 4 lists the stress-test driver as published with no action. T5 was run after that date with the same set |
| Finding 6, T4 | published, inferred | undated in D10, so 'predate' is not established |
| Finding 6, covariance study C1 to C4 | published | the listing of `docs/70` Section 4 has no row for the covariance-study driver. D7 infers 'published' from `docs/45` and a script header |
| Finding 7, X57 | published | same listing as T1 to T3 |
| Finding 7, X64 | simcore2026 (inferred) | affected if so, status not checked (D10 Section 3.4) |
| Finding 9, closed forms | published or correlations only | unaffected |
| Finding 9, G9A and G9B | probably simcore2026 (inferred) | probably affected, gap G-01 of D10 |
| Finding 10, CSP 563 | observed data | not a simulation |

Table 1: Evidence regime of the headline findings (inspected, D10
Sections 3.3 and 3.4). We did not audit the listing of `docs/70` Section 4
(D7 open item 14)

The stored grids G9A of finding 9 gave Hybrid power 0.663 and crossover power
0.351 without carryover at $N = 70$ and $c_{bm} = 0.25$. Each value has an
MCSE of 0.015. At a one-week half-life the difference was 0.031 with an MCSE
of 0.022 (quoted, D5 Section 2, finding 4). These are unaudited G9A values.
D5 states only that their parameter set was not audited. The inference that
it was simcore2026 comes from D10 alone.

Three limits apply to Table 1. The remediation reruns of `docs/74` waves 1
and 2 have not been read into any consolidated document (D10 open item 46).
The cross-factor correlation constant `c.cfct` was 0.1 in the paper 02
drivers where the refined process specifies 0.2. Every cross-factor
correlation beyond the same visit was therefore half its documented value
(derived, `docs/61`). Whether this changed any reported power or ranking of
paper 02 has not been assessed (D10 open item 45). The stress-test runs T1
to T4 also used a 0.5-week analysis half-life. The 0.2-week policy of
decision 6 asks for a rerun, and run T5 is a partial answer.

#### 3.9.2 The open decisions, both sides

1. **Onset of the interaction (decision 4).** Rule 1 holds the coupling at
   full strength from the first on-drug visit and fades it off drug. Rule 2
   makes the coupling proportional to the drug response, so it is small early
   in titration. `docs/91` records Option A, which replaces Rule 1 by Rule 2
   in paper 01, as the decision of 2026-12-09. It recommends Option B, which
   adds Rule 2 and keeps Rule 1. D3 Section 3.6 and D4 Section 3.6 hold both
   rules, their closed-form power and their sample sizes.
2. **Which stress-test numbers survive (decision 5).** The stored runs T1 to
   T4 are the evidence that selected F1. Decision 6 says stored 0.5-week runs
   are not carried as results. Run T5 repeats the stress test at 0.2 week on
   the driver grid {0, 0.25, 0.5, 1, 2}. The policy grid is {0, 0.2, 0.5, 1,
   2}. D7 Sections 3.5 to 3.7 show the three regimes side by side. Findings 6
   and 7 touch this decision, and D1 labels the values of finding 7 as values
   of the stored run.
3. **The null rate of G10 (decision 7).** G10 is the analysis that chooses
   the half-life by AIC on the null model and uses CR2 standard errors. Paper
   01 reports a null rate of 0.108 and 0.110. Paper 15 reports 0.038 to 0.062
   (`docs/75`). `docs/95` does not resolve it. Only D3 open item 3 and D5 open item 7 name
   this decision. D4 calls it outside its scope, D9 reports no G10 rate and D7
   has no text on it.
4. **Which closed form D4 reports (decision 10).** The decaying rule with
   correlation encoding and the correlation encoding of `docs/92` with
   design-wide normalization give different Hybrid power at the same
   half-life. D4 Section 3.6 holds both.

Decision 12 of `docs/96` asks who corrects the compendium. D10 Section 3.11
lists seven decisions as decided and records that the correction of CM was
applied on 2026-12-11. The remaining question is whether the 37 notes outside
the corrected groups move (D10 open item 51). We do not settle it.

## 4. Limitations where they apply

D1 inherits the limits of the documents it summarizes. Five apply here.

1. D1 carries no result that depends on decisions 4, 7 or 10. It carries one
   pair of stored 0.5-week values that touches decision 5, the F1 reference
   of finding 7, and labels it as a value of the stored run. The summary gives
   no power cost of F1. A reader who needs it must read D7 Sections 3.5 to 3.7.
2. The parameter-set listing of `docs/70` Section 4 was not audited. Table 1
   rests on it (D7 open item 14). The listing has no row for the
   covariance-study driver.
3. All simulations use a Gaussian outcome and one design family. All are
   exploratory (D6 Section 2, finding 8).
4. The remediation reruns of `docs/74` are not read. Statements about which
   results are affected are inspected and inferred, and none is confirmed by a
   rerun.
5. The reading guide names sections by the drafts of 2026-12-12. A change in
   the section numbers of D2 to D10 needs a change here.

## 5. Mathematical annex

D1 states few formulas and derives none. Table 10 lists those used in the text
and where each is derived.

| Statement | Where derived |
|---|---|
| $Y_{it} = \mathrm{BL}_i - (TV_{it} + PB_{it} + BR_{it})$ | CM, 'Trial designs and treatment exposure'. D3 Section 3.2 |
| $\mathrm{Cor}(B_i, BR_{it}) = c_{bm}\,g_t$ | CM, 'Biomarker coupling under carryover and the closed-form power'. D4 Section 3.1 |
| $\mu_{BR,t} = \mu_{\text{last}}\,2^{-t_{sd}/t_{1/2}}$ | D3 Section 3.3.2 |
| $D_{bc,it} = 2^{-t_{sd}/t_{1/2}^a}$ off drug after exposure | NOTATION Part 1. D6 Section 3.2 |
| $\mathrm{MCSE}(\hat\pi) = \sqrt{\hat\pi(1-\hat\pi)/n}$ | CM, 'Shared performance measures' |
| ceiling $c_{bm}^{\ast} = (\tilde g^\top M^{-1}\tilde g)^{-1/2}$ | D4 Section 3.3. D5 Annex 5.3 and 5.4 |
| $\beta_{bm:D} = -c_{bm}(\sigma_{BR}/\sigma_{bm})\,\mathcal G$ | D4 Section 3.1.1, from `docs/76` Section 5 |

Table 10: Formulas of D1 and their sources

The slope formula gives the CSP 563 conversions of D9 Section 3.5.3. With
$\sigma_{BR} = 8$ and a biomarker SD of 14.2 mm Hg, a correlation of 0.25
implies $-1.41$ points per 10 mm Hg, and 0.45 implies $-2.54$. The published
$-14$ points per 10 mm Hg implies a correlation of about 2.5, which a
correlation cannot reach (reproduced, Section 6, in agreement with D9).

## 6. Reproduce

The script is `analysis/scripts/whitepaper-checks/d01-check.R`. The README in
that directory maps the scripts to the drafts. Run it with
`Rscript analysis/scripts/whitepaper-checks/d01-check.R`. It prints the following,
all closed form and deterministic.

- The time-on-drug and time-since-discontinuation clocks of the four Hybrid
  paths, and the on-drug counts 5, 5, 4 and 4. They agree with Table 3.
- $D_{bc}$ at $t_{1/2}^a = 0.2$ week. The values are $2^{-5} = 0.03125$,
  $2^{-10} = 0.00098$, $2^{-15} = 3.05 \times 10^{-5}$ and
  $2^{-20} = 9.54 \times 10^{-7}$. The last differs from the $1.2 \times 10^{-6}$
  of `series/ch02`.
- The residual fraction one week after stopping, 0.03125 at half-life 0.2 week
  and 0.00098 at 0.1 week, which is 0.098% of the last on-drug mean.
- The Gompertz fraction of the ceiling at 12 weeks, 0.968, for $d = 5$ and
  $r = 0.42$. The BR mean at 10 weeks on drug is 10.19 points at
  $m = 10.986$. The carryover mean one week later is 0.318 points at
  half-life 0.2 week and 5.094 points at half-life 1 week.
- The binomial MCSE values of Table 8 and the size band of 0.046 to 0.054 at
  12,000 trials.
- The CSP 563 slopes $-1.408$ and $-2.535$ per 10 mm Hg and the implied
  correlation of 2.485.

We did not rerun any stored simulation, and we did not recompute any D2 to D9
table.

## 7. Open items

The merged list of D10 Section 3.6 holds 59 open items, OI-01 to OI-59. We list those that change
what D1 can say.

1. **Decisions 4, 5, 7 and 10 are open.** Section 3.9.2 states both sides of
   each. D1 holds no number that depends on 4, 7 or 10. The F1 reference of
   finding 7 is a stored 0.5-week value that touches decision 5.
2. **Allocation of the anchored stress test, job 15 (conflict C-01).** D3 infers
   randomized in a table caption ('randomized, inferred') while its body says
   not to infer the allocation. D6 and D7 state randomized as
   fact. A reading of the job record would settle it.
3. **Run and regime of the F1 and F1A0B figures (conflict C-02).** `docs/47`
   credits the anchored rerun to job 15 and `docs/57` credits its figures to
   job 14.
4. **Parameter set of jobs 40 and 27 (gap G-01 of D10).** D5 and D9 say 'not
   audited'. `docs/71` and `docs/74` suggest the grids used simcore2026. We
   inferred this and did not check it.
5. **Regime labels differ between drafts (conflict C-03).** D5 R4 means the
   feasibility bound, and D6 and D8 R4 mean the anchored extension. D9 T5 is
   the stored stress test and D7 T5 is the 0.2-week rerun. D10 Section 3.4
   gives the master identifiers. D1 uses the master identifiers only in
   Section 3.9.
6. **Published power at no carryover.** D2 Section 3.4 gives 0.668, 0.628 and
   0.670 in three runs. D3 Section 3.9.1 gives 0.59 in the quick-simulation
   file with a different analysis. D3 notes that the spread of 0.08 exceeds the
   MCSE of 0.022 and does not reconcile it. Finding 1 of Section 2.3 uses the
   first family and finding 5 uses the second.
7. **F1A0B power.** The values of Section 2.3, finding 7, come from different
   cells, metrics and drivers. D8 Section 3.7 lists seven differences, and
   decision 2 settles only how to report them.
8. **Corrections needed in `series/ch02`.** Path C has four on-drug visits and
   not five. The $D_{bc}$ value for a four-week gap is $9.5 \times 10^{-7}$.
   The OL+BDC path labels are inconsistent with the drug-state vectors. We did
   not edit the source file.
9. **Hybrid-to-crossover noise ratio of CSP 563.** The sources give 0.37 to
   0.41 and the ratio over four Hybrid paths is 0.37 to 0.43 (D10 error E-02).
   D1 does not use the ratio.

## 8. Closing points

Four points follow for the reader who has finished the orientation.

1. The question is the interaction of a baseline biomarker with the drug. A
   design in which every participant is on and off the drug answers it, and the
   Hybrid design with $N = 70$ is the running example. Its answer depends on
   how fast the drug effect fades, which is unknown for prazosin.
2. The published code loses the interaction under any carryover and cannot
   hold the published effect sizes. The refined process repairs both defects.
   The refined covariance and coupling rules kept Hybrid power at 0.48 and
   0.52 at half-lives of 0.1 and 0.2 week in a 500-replicate simulation. The
   published rules gave 0.08 and 0.08.
3. The recommended analysis is F1 at a fixed 0.2-week half-life, and F1A0B is
   provisional. A reader who plans a trial should take the power lost to the
   expectancy terms from D7 and state which regime supplied it. Four decisions
   remain open, and D1 states them without choosing.
4. A result is safe to quote when its table has a row in D10 Section 3.1 and its
   regime in Section 3.4 is stated. A result that used the simcore2026 or
   fixture parameter sets needs the published-set rerun before it is quoted as
   an absolute value.

## Number trace

The table gives one row for each number family of D1. The draft section
holds the number, and the source file is the document that D2 to D9 cite.
'None' means a closed form or a derivation. 'Scratch' means the script of
Section 6. Regime identifiers follow D10 Section 3.4.

| Number in D1 | Source draft and section | Source file | Script | Output file | Run id | Regime |
|---|---|---|---|---|---|---|
| Power 0.050 at positive half-life | D2 3.3 | docs/37 5.1 | `CCS/01-e9-closed-form.R` | `CCF/e9-closed-form-curves.csv` | none | CF |
| 0.628 to 0.670, 0.078 to 0.126, 500 replicates | D2 3.4 | docs/55 7.3 | `14-graded-patch-58b32a9.R`, `55-power-check.R` | not stated | 500 replicates | PUB |
| Fall 0.74 to 0.12 | D2 3.4 | docs/36 5.1 | published saved results | not stated | none stated | PUB |
| Ceilings 0.256, 0.440, 0.480, 0.468, 0.474 | D4 Table 5 | docs/35 6, docs/37 5.8 | `cbm-ceiling/01-cbm-ceiling.R` | `design.csv`, `rho.csv` | quoted from D4, which reproduced them | CF |
| 28.8%, 17.2%, 19.1%, 14.7% | D2 5.4 | docs/53 9.1, docs/81 6H | `CCS/50-matrix-cells-gxn1.R` | `te-closed-form.csv` | rerun 0a, 2026-12-11 | CF |
| Effect below 0.011 points | D2 1 | docs/53 | not stated | not stated | none | CF |
| Power 0.59, 0.08, 0.51, 0.48 | D3 3.9.1 | docs/36 6.8 via ch10 | `hendrickson-problems/04-power-simulation.R` | `power-summary-reps500-car1-anchored.csv` | 500 replicates, none stated | QS1 |
| Power 0.500, 0.352, 0.269, 0.193 | D8 3.7 | docs/57 8, docs/64 | `12-strawman-stress-decision.R`, `05-f1a0b-evaluation.R` | `decision-power-f1-nosym-ext3-anchored.csv`, `summary.rds` | job 14, none recorded | X57, X64 |
| Size 0.088, 0.093, 0.058, 0.068 | D8 1.2, 4.4 | docs/58 9.1, 11 | `58-plim-and-power.R`, `58-mc-check.R` | `58-cf-*.csv`, `58-mc-summary-*.csv` | 600 trials, MCSE 0.012 | RM |
| Contrast ratios 0.66 to 0.75, 0.31 | D5 2, 3.4.2 | docs/39, scripts 22 and 23 | `whitepaper-checks/d05-checks.R`, run by the D5 referee, not rerun by us | console | quoted from D5 | CF |
| Power 0.663, 0.351, difference 0.031 | D5 2, 3.10 | docs/68 9.1 | `tutorial-design/01-co-vs-hybrid-heatmaps.R` | `g9-power-n70.csv` | simrun job 40, host not stated | G9A |
| Bound 0.415 at 2.5 weeks | D5 2, 3.8 | docs/34 5 | `whitepaper-checks/d05-sep.R`, not rerun by us | console | quoted from D5 | CF |
| CSP 563 +0.25, interval $-2.72$ to 3.21, 279 | D9 3.5.3 | docs/69 3.1 | compendium scripts 01 to 04, outside this repository | `results.md`, in the CSP 563 project under `~/prj/alz/14-murray-nejm/` (`04-sbp-caps-replication/`), not in this repository | none | CSP |
| Slopes $-1.41$, $-2.54$, 2.5 | D9 3.5.3 | docs/69 3.2 | `whitepaper-checks/d01-check.R` | console | reproduced 2026-12-12 | CSP, CF |
| Parameter sets of Table 9 | D10 3.3 | docs/70 2, 4 | none | none | none | inspected |
| Clocks, counts, $D_{bc}$ of Tables 3 and 5 | Section 3.2.3, 3.3.3 | series/ch02 | `whitepaper-checks/d01-check.R` | console | reproduced 2026-12-12 | CF |
| MCSE of Table 8 | Section 3.6.4 | series/fm2 | `whitepaper-checks/d01-check.R` | console | reproduced 2026-12-12 | CF |
