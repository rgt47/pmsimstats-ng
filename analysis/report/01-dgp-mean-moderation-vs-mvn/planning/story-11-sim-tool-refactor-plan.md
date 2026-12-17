---
linestretch: 1.2
geometry: 'left=0.5in,right=2in,top=1in,bottom=1in'
---

# Paper 01 as a method and tool paper for Statistics in Medicine: refactor plan
*2026-12-15 16:01 PST*

pmsimstats team

This note plans a refactor of `draft.Rmd` to a new aim. The paper would
present a general, checked procedure for generating multivariate normal
trial data. N-of-1 and crossover trials become one use of the tool, not the
subject of the paper. The plan supersedes the story of `story-06` where they
differ. Nothing in `draft.Rmd` has been changed for this plan.

## 1 The new aim

The paper describes a way to specify and generate longitudinal trial data
from a multivariate normal distribution. It is more flexible than the usual
generators and checks its own inputs. The specification has five parts:

- **The design**, with paths, visits, clocks and expectancy.
- **The mean profile**, either one process or a sum of processes, each on
  its own clock.
- **The covariance**, built from temporal kernels and cross-process
  structure.
- **Effect modifiers**, carried in the covariance, in the mean, or both.
- **Carryover.**

The specification covers parallel-group, crossover, multi-cycle N-of-1 and
hybrid designs. From the specification, the design and the estimand, the
tool computes the following in closed form before any data are drawn:

- the exact mean and covariance of every path;
- the moments and power of the contrast estimators;
- bounds on the parameters;
- gates that refuse a specification the construction cannot represent.

The overview should have the moderate technical level of Zhang (2023). The
derivations move to a supplement.

The present draft compares one refined DGP with a conventional DGP for one
class of trials. Under the new aim, that comparison becomes a worked
illustration of why the choice of generator matters. It is no longer the
central result.

## 2 What the two model papers suggest

### 2.1 Zhang (2023), 'How to generate missing data for simulation studies'

Zhang's argument has a structure that transfers directly.

1. **Name the generating model and its parameters before coding.** Zhang
   calls it the 'missing data rule'. Its counterpart here is the
   specification.
2. **Derive the properties of the generated data from that model, not from
   a sample.** Zhang derives the expected percentage missing, the number of
   patterns, and the strength of dependency (ARD, OR). Our counterparts are
   the exact means and covariances, the observed-response correlation, the
   feasibility bound, and the power of the contrast.
3. **Compare the ways to implement each choice in one summary table.**
   Zhang's Table 4 lists each rule with an example, its advantages and its
   disadvantages. Ours would list each building block and its options in
   the same layout.
4. **Warn about algorithms that change the target.** Zhang's example is
   shifting the cutoff in each sample. Ours is repairing a matrix that is
   not positive definite, which changes the correlation the user asked for.
5. **Close with numbered recommendations, and publish the code.**

The parallel is close: gxn1's missing-data layer already computes Zhang's
expected number of patterns (`missing_pattern_count()`).

### 2.2 Morris, White and Crowther (2019)

Morris et al. are the frame for the whole paper, not only for its methods
section. The tool should be presented as support for a rigorous simulation
study in their sense. It helps the user design the study, generate the data,
estimate performance and report. Section 2.3 maps each of their steps to the
tool. Their specific points:

- **ADEMP.** Aims, data-generating mechanisms, estimands, methods and
  performance measures.
- **Pitfalls.** Their pitfall 4 is a generation 'trick' with side effects.
  It supports the gates.
- **Estimands.** Methods can target different estimands. This supports the
  shortfall argument.
- **Monte Carlo SE.** $n_{sim}$ should be chosen from the Monte Carlo SE
  the user needs. gxn1's `sim_trials_needed()` does this.
- **Factorial designs.** They recommend varying factors factorially. The
  present one-at-a-time comparison needs a stated justification.

### 2.3 Morris's steps and what the tool supplies

The table follows Morris's Table 1, step by step. 'Status' was taken from the
gxn1 source on 2026-12-15 (`R/simulate.R`, `R/design.R`, `R/analysis.R`,
`R/estimand*.R`).

| Morris step | What the tool supplies | Status |
|---|---|---|
| Aims | The specification states the target: estimand, design and process | Exists (`estimand()`, `estimand_between()`, `design_*()`) |
| D: data-generating mechanisms | The specification grammar, with each factor an argument. A grid of mechanisms via `simulate_grid()` | Exists |
| D: varying factors | Grid cells are independent. Factorial or one-at-a-time is the user's choice | Exists. The paper must justify its own one-at-a-time illustration |
| D: realism and parameter sources | Named presets with their sources, and calibration to a trial | Exists (presets). Calibration is in illustration 5.4 only |
| D: pitfall 4, generation tricks | A gate that refuses a non-positive-definite matrix and never repairs | Exists (`check_pd()`, stop by default) |
| E: estimand and its true value | The true value in closed form from the specification, not estimated from one large draw | Exists for the contrast estimands (`estimand()`, `path_moments()`, `closed_form()`) |
| E: estimand identified by the design | Notes when the design cannot identify a term | Exists, informational only (`design.R`) |
| M: methods matched to the estimand | An analysis specification per estimand. A stop when the engine cannot target it | Exists (`analysis_spec()`, stops in `analysis.R`) |
| M: same data for all methods | `simulate_multi()` applies several analyses to the same trials | Exists |
| M: non-convergence | A failed fit is kept as a missing estimate with a status ('error' or 'timeout'), not dropped | Exists (`simulate()`) |
| P: performance measures | Power and its Monte Carlo SE. Mean estimate, empirical SE, model SE and their ratio, each with its Monte Carlo SE | Exists (`sim_performance()`). Coverage and bias-eliminated coverage are not computed |
| P: choice of $n_{sim}$ | $n_{sim}$ from a target Monte Carlo SE, Morris equation (1) | Exists (`sim_trials_needed()`) |
| P: check against theory | Closed-form power and moments against which the Monte Carlo is checked | Exists for the contrast estimator only |
| Coding: seed set once | One seed per cell, set at the start | Exists |
| Coding: store the generator state per repetition | Not stored | Gap |
| Coding: streams for parallel runs | Parallel across cells, each with its own seed. No separate streams within a cell | Partly. This is allowed by Morris when cells are separate mechanisms [verify that cell seeds are distinct] |
| Reporting: ADEMP methods section | The application has an ADEMP reporting panel | Exists in gxn1shiny [verify its content] |
| Reporting: code and versions | A release of the package is still needed | Gap (section 7, item 5) |

The paper can make Morris's case in a way that most generators cannot. The
true value of the estimand and the operating characteristics are known
exactly before the simulation runs. So the Monte Carlo becomes a check of
the code and of the parts of the analysis outside the closed form. It is
no longer the only source of the numbers.

**Gaps to close before submission.** If the paper claims full Morris
support, the gaps need either code or a stated limit:

- storing the generator state per repetition;
- coverage and bias-eliminated coverage;
- distinct seeds across parallel cells.

### 2.4 What Statistics in Medicine papers look like

We scanned 24 *Statistics in Medicine* articles from the Zotero library,
published 2010 to 2025. We chose methods, design, power and simulation
papers, and four tutorials. Page and word counts come from the PDFs.
Words were counted up to the reference list, so they include tables,
equations and captions. The counts are therefore an upper bound on the text.

| Type | n | Pages, median (range) | Words, median (range) |
|---|---|---|---|
| Research articles | 17 | 14 (6 to 23) | about 8,700 (4,000 to 14,200) |
| Reviews | 3 | 21 to 27 | 11,300 to 15,800 |
| Tutorials and practical guides | 4 | 18, 28, 29 and 61 | 12,200 to 41,700 |

The tutorials are Mehta and Pocock 2011, Lipkovich et al. 2017, Morris et
al. 2019, and Cro et al. 2020.

**Headings.** Sections are numbered and named by content, not by
Methods and Results. A typical research article runs:

1. Introduction;
2. a motivating example;
3. the model, its notation and its estimators;
4. analytic results, such as power or a closed-form variance;
5. a simulation study, then its results;
6. an application or example;
7. Discussion or Concluding remarks.

Examples: Gurka et al. 2011 (Introduction, Previous research, Analytic
results, Simulation study, Application, Discussion), and the four-level
cluster trial paper of 2022 (Introduction, Statistical model, Statistical
power and sample size, Simulation studies, Optimal allocation, Application,
Concluding remarks).

Tutorials add an overview of methods, a worked example with code, and
practical recommendations. Papers since about 2019 end with a data
availability statement and supporting information.

**Voice.** The papers use 'we' throughout ('In this article, we derive',
'We propose', 'In Section 2, we describe'). Most end the Introduction with a
section-by-section roadmap. Use of 'we' rose over time. It was 2 to 5 per
1,000 words in the 2010 to 2013 papers and 7 to 15 in most papers from 2018
on. Across all 24 the median was 5.9. Passive verb phrases ran at 5 to 19
per 1,000 words, median about 11, so the active and passive voices are
mixed. Sentences are longer than our own style. A crude split gave medians
of 22 to 31 words. The measure is rough because of line breaks and
equations in the extracted text, but the difference is large enough to
note.

**Implications for this paper.**

- **Length.** A research article should aim for about 14 to 20 pages and
  8,000 to 9,000 words, with derivations in the supporting information.
  A tutorial can run to about 30 pages.
- **Headings.** The outline of section 4a already uses content-named
  sections. That matches the journal better than the present Methods and
  Results headings.
- **Voice.** Our 'we', active voice and roadmap paragraph match the
  journal. Our shorter sentences are a deliberate style choice and need no
  change.

## 3 The contributions, restated

1. **A specification grammar for trial data.** It combines design, mean
   processes on clocks, covariance kernels, cross-process structure,
   effect-modifier links, and carryover. The usual generator is a special
   case: one process, a standard kernel, and carryover as a term in the
   mean (`spec_conventional()`).
2. **Checks computed from the design and the estimand before drawing.**
   - A positive-definiteness gate that refuses and never repairs.
   - A closed-form feasibility bound on the biomarker-response correlation,
     which factors into a component term and a schedule term.
   - Link ceilings.
   - Notes on what the design identifies, such as no off-drug visit or a
     constant expectancy.
   - Stops when the analysis is incompatible with the estimand.
3. **Closed-form operating characteristics of the contrast estimators.**
   These are the exact moments, power and sample size, available before
   simulating. They support planning, a check on the Monte Carlo, and the
   choice of $n_{sim}$.
4. **Support for the whole Morris workflow.** The tool supports designing,
   running and reporting a simulation study in the ADEMP structure (section
   2.3):
   - the exact true value of the estimand;
   - methods matched to estimands on the same trials;
   - failed fits kept as missing estimates;
   - Monte Carlo SEs;
   - $n_{sim}$ chosen from a target SE;
   - a closed-form check of the Monte Carlo.
5. **Open software on CRAN.** The paper describes both the R package gxn1
   and the Shiny application package gxn1shiny as available from CRAN,
   installed with `install.packages()`. Both are at version 0.1.0 and
   neither has been submitted yet. Until both are accepted, every such
   sentence carries [verify: CRAN acceptance] (section 7, item 5).

**What is verified.** Contribution 2 is drawn from the gxn1 source:

- `check_pd()`, `coupling_ceiling()` and `link_ceiling()` exist.
- The design notes in `design.R` are informational: they warn and do not
  stop.
- The stops are in `analysis.R` and `analysis-spec.R`.

A sentence that says the gates depend on the estimand must keep that
distinction. Only the analysis-compatibility checks stop. The identification
checks inform.

## 4 Decision of 2026-12-15: a tutorial of about 25 pages

The paper will be a *Statistics in Medicine* Tutorial in Biostatistics of
about 25 typeset pages. We could not read the journal's guidelines, because
the page refused automated access. So no stated length limit is known. The
four tutorials in the sample ran to 18, 28, 29 and 61 pages.

**Word budget.** In the sample, tutorials ran at 560 to 680 words per
typeset page. These counts include tables, equations and captions. At about
575 words per page, 25 pages is about 14,400 words, references included. The
present draft has about 17,700 words, table of contents and references
included. So the main text must shrink by about a fifth while it gains new
material: the specification sections, the Morris walk-through, the N-of-1
section and the code. Most of the room comes from moving the derivations
and the full comparison tables to the supporting information.

**The tutorial form.** The journal describes a tutorial as presenting the
topic, defining its vocabulary, reviewing its uses and illustrating them with
numerical examples and software. For this paper that means:

- a key-steps table near the start, in the manner of Morris's Table 1;
- a glossary of terms;
- short gxn1 code blocks beside each building block and each worked example;
- numerical examples at every step;
- numbered recommendations at the end;
- the full code for every figure and table in the supporting information.

**Page budget.**

| Section | Pages |
|---|---|
| Title, abstract (at most 250 words), keywords | 0.5 |
| 1 Introduction, with the key-steps table | 1.5 |
| 2 The specification: overview figure, designs, mean profiles, covariance, effect modifiers, special cases and summary table | 5.5 |
| 3 Estimands, exact moments, gates, power and $n_{sim}$ | 4 |
| 4 A simulation study with the tool: the Morris walk-through and the verification | 3 |
| 5 Worked example: parallel group, with code | 1.5 |
| 6 N-of-1 trials: the focused case, with the Hybrid examples and the band figures | 4 |
| 7 Software: gxn1 and gxn1shiny from CRAN | 1 |
| 8 Discussion, recommendations, reporting checklist | 2.5 |
| References | 1.5 |
| **Total** | **25** |

At most about seven figures and seven tables in the main text. The
supporting information has no stated limit. It takes the derivations (S-A),
the full comparisons (S-B), the verification details (S-C) and the code.

## 4a Proposed outline

Section numbers are those of the new draft. 'From' gives the present
location of the material.

| New section | Content | From |
|---|---|---|
| Abstract | Rewritten for the tool | new |
| 1 Introduction | Simulation for trial planning, and what the generator decides. Current generators and their limits. What this paper adds, and the roadmap | 1, condensed. 1.1 (prior studies) shortened to one paragraph |
| 2.1 Overview | Pipeline: design, clocks, processes, mean and covariance, gates, draw, analysis. New schematic, Figure 1 | new |
| 2.2 Designs | Parallel, crossover, multi-cycle, hybrid. Paths, clocks, expectancy, allocation. Design gallery figure | 2.2.6, 2.5 (Table 5) |
| 2.3 Mean profiles | One process or a sum of processes. Progression forms (Gompertz, Emax, Weibull, step, dose ramp). Carryover anchored at the last on-drug mean, with decay profiles | 2.2.1, 2.2.2 |
| 2.4 Covariance | Temporal kernels (compound symmetry, AR(1), user function, Wiener). Cross-process structure. Scaling by expectancy | 2.2.3 |
| 2.5 Effect modifiers | Correlation encoding with link rules and profiles. Mean shift. Both. Prognostic links. Band figure (present Figure 1) | 2.2.4 |
| 2.6 Special cases | The usual generator and other cited constructs as settings of the grammar. Summary table in the form of Zhang's Table 4 | 2.2.7, Table 8 |
| 2.7 Missing data (optional) | Missingness as a layer, a short description only | gxn1 MIS-01 to MIS-08 |
| 3.1 Estimands | Treatment effect during exposure or as a contrast. Interaction. Between-arm contrasts. E9 mapping. Why the estimand is fixed before the DGP | 2.3 |
| 3.2 Exact moments | Results stated, derivations in the supplement | 3.1.1 to 3.1.5 (statements only) |
| 3.3 Gates and bounds | Refusal, feasibility bound, link ceilings, identification notes | 2.2.5, 3.1.6 |
| 3.4 Power, sample size and $n_{sim}$ | `closed_form()`, `n_for_power()`, `sim_trials_needed()` | 3.1.4, part of 2.6 |
| 3.5 Scope of the closed forms | What they do not cover, such as the mixed-model analyses | 3.1.9 |
| 4 A simulation study with the tool | The ADEMP workflow of Morris (2019), step by step with the tool (section 2.3 table, condensed). Then the verification: closed form against Monte Carlo, crossover and parallel, and reproduction of a published power value | 2.1, 2.6, 2.7, 3.1.7, 3.1.8. gxn1shiny vignette `reproduce-published-power` |
| 5 Illustrations | Each is reported in ADEMP form, with $n_{sim}$, its justification, and Monte Carlo SEs. 5.1 Parallel group, against a published calculator. 5.2 Crossover and hybrid: the interaction and the correlation profile, with both band figures and Table 10. 5.3 Hybrid: the parts of the treatment-effect bias. 5.4 Calibration to a trial (optional) | 3.3, 3.4, 3.5, 3.7 |
| 6 N-of-1 trials: a focused case | Why the tool is especially useful for N-of-1 and aggregated N-of-1 trials (section 5.6 of this plan). Illustrations 5.2 and 5.3 sit under it, or are cross-referenced | 1.1, 3.3, 3.4, 3.7, 4.5 |
| 7 Software | gxn1 and gxn1shiny, both described as available from CRAN. The gxn1 workflow with a short code example. The application, launched from the installed package. Version numbers and an archived DOI | 2.7 |
| 8 Discussion | What the tool adds, relation to existing generators, numbered recommendations, reporting checklist, limits, conclusions | 4.1 to 4.6 |
| Supplement S-A | All derivations: moments, half-life invariance, slope and gap, feasibility factorization, between-arm | 3.1.x algebra, Appendix A, story-08 |
| Supplement S-B | Element-by-element comparisons, refined against conventional (Tables 8 to 10 in full) | 3.2, 3.6 |
| Supplement S-C | Verification details and Monte Carlo SEs | 3.1.8 |

## 4b Methods and Results headings for collaborator review

Decided 2026-12-15. *Statistics in Medicine* papers rarely use top-level
Methods and Results headings: 0 of the 24 in our sample did. The review
draft will use them anyway, so that collaborators can see at a glance what
is method and what is finding.

The content-named sections of section 4a sit inside the two groups as
subsections. Their titles do not change. At submission the two group
headings can be removed and the subsections promoted one level, with no
rewriting. Section numbers in the rest of this plan refer to section 4a.

| Review draft | Sections of 4a | Pages |
|---|---|---|
| Abstract | Abstract | 0.5 |
| 1 Introduction | 1 | 1.5 |
| **2 Methods** | | |
| 2.1 The specification | 2.1 to 2.7 (overview, designs, mean profiles, covariance, effect modifiers, special cases, missing data) | 5.5 |
| 2.2 Closed-form properties | 3.1 to 3.5 (estimands, exact moments, gates and bounds, power and $n_{sim}$, scope) | 4 |
| 2.3 A simulation study with the tool | 4, the ADEMP walk-through only | 2 |
| 2.4 Software | 7 | 1 |
| **3 Results** | | |
| 3.1 Verification of the closed forms | 4, the verification part | 1 |
| 3.2 Worked example: a parallel-group trial | 5.1 | 1.5 |
| 3.3 N-of-1 trials: a focused case | 6, with the Hybrid examples 5.2 and 5.3 | 4 |
| **4 Discussion** | 8 | 2.5 |
| References | | 1.5 |
| **Total** | | **25** |

**Two changes from section 4a.**

- **Software moves into Methods.** It describes the method's
  implementation, not a finding.
- **Section 4 splits.** Its ADEMP walk-through stays in Methods as 2.3. Its
  verification against Monte Carlo moves to Results as 3.1, because the
  agreement it reports is a finding.

**The tutorial voice is kept.** Each Methods subsection still pairs a
building block with a numerical example and code. Each Results subsection
opens with what was done and then what was found, as STYLE.md requires.

## 4c The breadth of the tool: a capability table

**The gap.** Neither the present draft nor the outline above shows how
broad gxn1 is:

- The draft mentions progression forms, missing data or the
  discontinuation estimands only in passing, about nine times in all.
- The outline lists the progression forms in one line, makes missing data
  optional, and names only three estimands.

A reader would not learn that the tool generates missing data under many
mechanisms or targets several E9 strategies. A tutorial on a tool should
state its scope.

**The proposal.** Add a capability table of about one page in Methods
2.1, organized by Morris's ADEMP elements. For each capability it gives the
options, the gxn1 function, whether a closed form exists, and where the
paper uses it. The full catalog, from the gxn1shiny capability roadmap,
goes to the supporting information as S-D. The options below were taken
from the gxn1 source on 2026-12-15.

| ADEMP element | Capability | Options in gxn1 |
|---|---|---|
| D: design | Designs and schedules | Parallel, alternating, crossover with AB and BA orders, multi-cycle, open-label, blinded discontinuation and washout segments in any order, the named designs of paper 01. Visits per period separate from period length. Allocation of N over paths |
| D: mean profile | Number of processes | One process (non-partitioned, the usual generator) or several, each on its own clock (calendar, expectancy, time on drug) |
| D: mean profile | Progression forms | Drug response: Gompertz, state, step, Emax, Weibull, dose ramp, dose ramp with lag. Time-varying and placebo: Gompertz, constant, zero, Emax, Weibull. Persistence. Named presets (`progression_preset()`) |
| D: carryover | Carryover | Anchored at the last on-drug mean. Exponential, linear or Weibull decay. Geometric lags |
| D: covariance | Temporal kernels | Constant (compound symmetry), AR(1), a user function, Wiener drift |
| D: covariance | Cross-process structure | Constant, decaying or separable. Variance scaled by expectancy |
| D: effect modifier | Biomarker links | Correlation encoding, mean shift, or both. Link rules: step, graded, constant, trajectory, none, or a function. Peak or average-matched scale. Prognostic links to other components |
| D: missing data | Missingness mechanisms | Logistic, rank, cutoff and Hendrickson forms. Units: occasion, patient or outcome. Predictors include baseline, previous and current outcome, drug state and a latent drug response. 15 presets from MCAR to MNAR, including responder-dependent dropout |
| D: missing data | Patterns and after-discontinuation outcomes | Monotone and intermittent, with persistence. After discontinuation: continue, shift, slope, reference, decay, copy increments, copy reference. Competing causes. Retrieved dropouts |
| E: estimands | Within-participant | Treatment effect and biomarker interaction. Target during exposure or of the contrast. Baseline counted or not (E9, E9b). A null with the variance kept, for size |
| E: estimands | Between-arm | Treatment effect and interaction, summarized as the average over visits, the last visit or the slope, with or without change from baseline |
| E: estimands | E9 strategies after discontinuation | Hypothetical and treatment-policy targets (`discontinue_targets()`). Principal stratum target (`principal_stratum_target()`) |
| M: analyses | Engines and options | Engines: lmer, lme, glmmTMB, mmrm, the contrast. Random intercept or none. Independent or CAR(1) residuals. Model-based or CR2 inference. Half-life binary, fixed or chosen by AIC. Named presets |
| M: missing data | Weighting and sensitivity | Oracle, IPW and doubly robust weights with a participant bootstrap. Tipping-point analysis |
| P: performance | Measures and planning | Closed-form power and N. Monte Carlo power, mean, empirical and model SE with Monte Carlo SEs. $n_{sim}$ for a target SE. Paired analyses on the same trials |
| Checks | Gates and bounds | Positive-definiteness gate. Feasibility bound and link ceilings. Identification notes. Stops on analysis and estimand mismatch |

**What the table changes in the plan.**

1. **Missing data (section 7, item 3).** The recommendation becomes: list
   the scope in the table, with one short paragraph in 2.1 and one example
   cell in S-D. The evaluation stays with paper 16.
2. **The estimands subsection (2.2) gains the E9 strategies.** It needs
   one sentence on each strategy and a reference to the table, not new
   results. The closed forms cover the within-participant and between-arm
   contrasts only. The discontinuation and principal-stratum targets are
   computed by simulation (`n_path`, `reps`). The table must say so.
3. **Closed form or not, for every row.** The table needs a column saying
   whether each capability has a closed form. Those entries have not been
   checked yet [verify].
4. **Page budget.** The table takes about one page from the 5.5 pages of
   2.1, so the prose of 2.1 must shrink to fit.
5. **Uncommitted code.** Some options are in uncommitted gxn1 code: the
   average-matched scale and `spec_conventional()`. Some are newer than the
   0.1.0 tag [verify]. The table must describe the version that is
   released to CRAN.

## 5 Section notes

### 5.1 Abstract and title

**Title, decided 2026-12-15:** 'Generating data for simulated clinical
trials: a tutorial, with N-of-1 trials as a focused case'. It names the task
and the format, and keeps N-of-1 trials visible without making the paper
look narrower than it is.

The abstract would follow Background, Methods, Results, Conclusions. Results
would state what the closed forms deliver, illustrated by one or two
numbers. It would not lead with the refined-against-conventional comparison.

### 5.2 Introduction

Open with the role of the generator in a simulation study (Morris 2019).
State the gap as the absence of one generator that does all of the
following:

- couples the design, the mean profile, the covariance and the estimand;
- computes the implied properties before drawing;
- refuses what it cannot represent.

This claim needs the landscape review of section 7, item 1. Without it the
introduction cannot say 'more flexible than the usual methods'.

### 5.3 Methods sections 2 and 3

Write each building block in the same form:

- what it encodes;
- its options, with the gxn1 argument;
- one example;
- what the closed forms give for it.

This is Zhang's per-rule layout. The summary table in 2.6 collects the
blocks. Keep one display equation per block. The algebra goes to S-A.

### 5.4 Illustrations

Each illustration should show something only the tool's checks reveal:

- **Parallel group.** Agreement with an established calculator, `longpower`.
- **Crossover and hybrid interaction.** The correlation profile changes
  power, and the shortfall is a difference of estimand, not a bias.
- **Treatment-effect bias in the hybrid design.** It splits into carryover,
  placebo and time-varying parts.

Each illustration reports its Monte Carlo SE.

### 5.5 Section 4, a simulation study with the tool

This section shows the tool as support for Morris's workflow. It does not
introduce a new workflow. Write one short paragraph per ADEMP element:

- **Aims.** What the specification fixes.
- **Data-generating mechanisms.** The grammar and the grid.
- **Estimands.** The exact true value.
- **Methods.** The analysis specification, paired trials, and failed fits.
- **Performance measures.** The measures and their Monte Carlo SEs, and
  $n_{sim}$ from `sim_trials_needed()`.

Add a final paragraph on coding and reporting: seeds, versions, and the
reporting checklist. Present the closed-form check of the Monte Carlo as
the step Morris recommend, checking algebra and code, done here for every
cell rather than once. State the gaps of section 2.3 plainly.

The reporting checklist of present section 4.3 already cites Morris. Keep
it, with each item tied to an ADEMP element and the tool function that
produces it.

### 5.6 Section 6, N-of-1 trials as a focused case

The tool was built for N-of-1 trials. This section returns to them as the
case where its features matter most. It states the features of N-of-1 and
aggregated N-of-1 trials that the usual generators handle poorly, and the
part of the tool that handles each.

| Feature of N-of-1 trials | What the tool does |
|---|---|
| Repeated crossovers within each participant, with carryover between periods | Carryover anchored at the last on-drug mean, with a half-life and decay profile. Its effect on the bias of the treatment effect is in closed form |
| Placebo response and expectancy that differ between open-label and blinded segments | A placebo process on an expectancy clock, separate from the drug process |
| Few participants, many visits, high serial correlation | Exact path moments and power from the closed forms, so small trials need no large Monte Carlo to plan |
| Individual treatment effects that vary with a biomarker | Correlation or mean-shift effect modifiers, the profile of the correlation over exposure, and the feasibility bound |
| Hybrid designs (open label, blinded discontinuation, crossover) | Designs built from segments in any order, with path-level clocks |
| Questions about which estimand the design identifies | Notes when a term is not identified, such as a constant expectancy in a two-period crossover |

The section uses the existing N-of-1 material:

- the prior simulation studies of present section 1.1, reduced to the facts
  the tool addresses;
- the Hybrid illustrations, which are the interaction and the bias of the
  treatment effect;
- the calibration to a trial, if it is kept.

It ends with what the tool does not cover for N-of-1 trials: individual-level
inference for one participant, Bayesian aggregation, and non-normal
outcomes. Present section 4.5 already lists the forms the framework does not
cover.

**Placement.** Two placements are possible. In the first, section 6 holds
the N-of-1 illustrations, and section 5 keeps only the parallel-group
illustration. In the second, section 6 is a shorter overview that refers
back to illustrations 5.2 and 5.3. The first gives N-of-1 trials a section
of their own, which is what is wanted. The second keeps all the
illustrations together. The recommendation is the first.

### 5.7 Discussion

- **Numbered recommendations**, in the form of Zhang's final list:
  1. Fix the estimand first.
  2. Specify the mean and covariance by processes on clocks.
  3. Compute the bounds before choosing parameters.
  4. Refuse and do not repair.
  5. Check the Monte Carlo against the closed form.
  6. Report with the checklist.
- **Limits.** Normality. The closed forms cover the contrast estimators
  only. Parameter values are not calibrated.

## 6 What moves out of the main text

- **The derivations of present section 3.1.** Keep the results, with one
  sentence of intuition each.
- **The element-by-element comparison tables**, Tables 8 to 10 in full.
  The main text keeps one illustration and one summary row per element.
- **The N-of-1-specific literature of present section 1.1.** It moves to
  the supplement or to one paragraph of the Discussion.
- **Existing supplements S1 to S7.** These need review:
  - S1 (CSP 563 re-analysis) may stay, for illustration 5.4.
  - S2 to S4 (stress test) appear to belong to paper 02 [verify].
  - S5 to S7 can be folded into S-A.

## 7 Risks and open decisions

1. **The novelty against existing generators has not been checked.** A
   software and literature review is needed before the claim can stand.
   Candidates to cover:
   - general simulation packages: simstudy, faux, SimDesign;
   - longitudinal power tools: longpower, the mmrm simulation helpers;
   - crossover and N-of-1 packages;
   - SAS and Stata practice.

   `story-02` reviewed DGP assumptions in published simulations. It did not
   review tools.
2. **Article type: decided 2026-12-15.** A Tutorial in Biostatistics of
   about 25 pages (section 4). A tutorial presents methods to a broad
   audience. The new results, the closed forms and the feasibility
   factorization, must still be marked as new where they appear, so that
   readers and reviewers see them. It is not known whether the journal
   wants a tutorial proposed to the editor first. An email to the editorial
   office would settle this and the length question.
3. **Scope and length.** Adding the missing-data layer (2.7) widens the
   paper and overlaps paper 16. The recommendation is a short description
   with the evaluation left to paper 16.
4. **Overlap with paper 02** (carryover sensitivity). Illustration 5.2
   must not duplicate its results.
5. **Software readiness and CRAN.** The paper will say that both packages
   are on CRAN. That sentence is true only after both are accepted, so
   CRAN release is a precondition for submission. The steps are:
   - Commit the average-matched scale and `spec_conventional()`, which are
     uncommitted in gxn1.
   - Run `R CMD check --as-cran` with no errors or warnings, and review the
     notes. The project skills `review-r-package` and `pack_review` fit
     this step.
   - Fix what CRAN policy forbids. Two examples are the hard dependency on
     mmrm or longpower, if it is not optional, and writing outside
     `tempdir()` in the grid checkpoints [verify].
   - Make gxn1shiny depend on the CRAN version of gxn1, not the `renv` pin.
   - Submit gxn1 first. Submit gxn1shiny after gxn1 is accepted.
   - Archive each release with a DOI for the citation.
   - gxn1's default link scale is the peak scale, while the paper uses the
     average-matched scale.
6. **Pending reruns remain.** The refactor does not remove any [rerun] tag.
   In particular, at the section 2.5 settings interaction power with no
   carryover is 0.290, against 0.721 under the earlier settings. The
   illustrations must use the new numbers.
7. **Naming.** 'The refined DGP' names one configuration. The paper may
   need a name for the specification framework as a whole, distinct from
   any one configuration.
8. **`report.Rmd`.** It mirrors the current outline and would need to be
   regenerated after the refactor.

## 8 Execution order

1. **Decisions.** Settle items 3 and 7 of section 7 (item 2 is decided), and approve the
   outline of section 4a.
2. **Landscape review** (section 7, item 1). Done by a subagent, with
   sources from Zotero and the web, and no personal details sent to
   literature APIs.
3. **Skeleton.**
   - Copy `draft.Rmd` to `archive/` with a date.
   - Reorder it to the new headings, moving text without rewriting.
   - Mark each moved block [rewrite].
   - Create `supplement/S-A-derivations.Rmd` from present section 3.1 and
     Appendix A.
4. **Rewrite in this order:** 2, 3, 5, 6, 4, 7, 1, 8, then the abstract.
   Section 2 sets the vocabulary for the others.
5. **New figures.** The pipeline schematic, the design gallery, and the
   building-block summary table.
6. **Morris gaps in gxn1** (section 2.3). Add storage of the generator
   state per repetition, and coverage with bias-eliminated coverage in
   `sim_performance()`. Check that parallel cells get distinct seeds. Each
   change needs tests and an agreed commit.
7. **Reruns.** Fill the [rerun] tags needed by the illustrations, through
   scripts 91 and 10 and the Monte Carlo of the new cells. Report each in
   ADEMP form.
8. **Sync.** Regenerate `report.Rmd`, update the D10 number trace, and run
   `notation-lint`.

## 9 References

- Morris TP, White IR, Crowther MJ. Using simulation studies to evaluate
  statistical methods. Stat Med. 2019;38(11):2074-2102.
- Zhang X. How to generate missing data for simulation studies. Quant
  Methods Psychol. 2023;19(2):100-122. doi:10.20982/tqmp.19.2.p100.
