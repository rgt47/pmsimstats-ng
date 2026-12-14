---
geometry: 'left=133pt,right=67pt'
---

# A Parameterized Design Framework for Crossover-Type and N-of-1 Simulation Studies
*2026-12-04 11:14 PST; section 11 added 2026-12-09 16:45 PST*

Author: pmsimstats team

Status: proposal, with version 1 now implemented in gxn1 (section 11,
updated 2026-12-09). The proposal text of sections 1 to 10 is
unchanged. It extends `docs/84` (design plan for the next generation of
the code), and supplies the design layer that `docs/84` leaves as
`design()`.

## 1. Summary

The simulation code now describes a design as a visit schedule, a
vector of expectancies, and a list of on-drug paths. That
representation is general, but each design is a hand-written list. We
propose a two-level design layer: an explicit low-level specification
(visits, phases, treatment states, expectancy, analysis flags, paths
with weights) and a set of constructors that build it from design
parameters (open-label visits, discontinuation options, washout,
cycles, visits per period, orders, spacing, expectancy, allocation).

We reviewed the project's Zotero library for the designs that appear
in the crossover, N-of-1, single-case and related literatures. The
main findings are as follows.

- The parameterization proposed in the previous discussion covers the
  designs used in practice for two-treatment N-of-1 work, and the
  designs in this project. These are single-cycle and multi-cycle
  crossover, open-label, open-label with blinded discontinuation, the
  Hendrickson 'N-of-1' hybrid, paired-cycle aggregated N-of-1,
  single-patient multi-period series, ABAB reversal, multiple
  baseline with staggered starts, blocked and alternating orders, and
  parallel groups.
- The most common published design (a randomized series of about six
  periods of about two weeks, with two treatments, often with a
  washout) is a paired-cycle design and is covered.
- Four features are not covered and need extensions: more than two
  treatments, carryover that depends on the treatment sequence
  (self, mixed, and transition-specific carryover), decision rules
  (adaptive allocation, interim stopping, run-in selection and
  enrichment), and cluster-level units.
- Several papers report numbers that can serve as external validation
  targets for the new design layer (section 7).

The evidence base is uneven. Full text was available for 26 of the
65 papers assigned, and several of those were read only in part. The
rest were read from an abstract or from metadata only, and every
statement about them is labeled as inferred from the title.

## 2. Evidence base and limits

### 2.1 Source

The project Zotero library (a copy made 2026-12-03) has no collection
named 'nof1'. The relevant collection is `pmsimstats-ng`, with 421
records. About 170 records have design-related titles (crossover,
N-of-1, single-case, withdrawal, run-in, enrichment, adaptive,
biomarker, stepped-wedge, and related terms). We assigned 65 of them,
in three groups, to three reading agents, with instructions to report
only what the source states, to say when only an abstract or
metadata was available, and not to edit Zotero.

| Group | Content | Items | Full text | Abstract only | Metadata only |
|---|---|---|---|---|---|
| A | crossover design theory | 15 | 9 | 2 | 4 |
| B | N-of-1 design and analysis | 25 | 13 | 2 | 10 |
| C | single-case, placebo, enrichment, master protocols | 25 | 4 | 3 | 18 |

The counts are the agents' own tallies. Group A's agent reported one
further mismatch (an attached full text belonging to a different
paper), counted here under metadata only. Group B's agent listed 13
full-text items but noted that several were skimmed or keyword-read;
Group C's full-text items were partly read. The Group C abstract and
metadata split is our count from its per-paper blocks.

### 2.2 Limits

1. Items read by title only cannot support a design claim. We list
   them in section 9 and do not use them to argue coverage.
2. Many records have no PDF attached in Zotero. A reading with the
   PDFs attached could change the findings for the single-case and
   placebo designs in particular.
3. The assignment was by title keywords, so designs described in
   papers with other titles are missed. Percha and colleagues (2019),
   a simulator study of N-of-1 designs, were not read; the
   description in section 3 comes through a secondary source.
4. Several agents skimmed rather than read end to end. Where this was
   reported it is noted.
5. The library is a project library, not a systematic sample, so the
   frequency of a design in it says nothing about its frequency in
   the field. The only frequency evidence is the methodological
   review in section 3.3.

## 3. Designs in the literature

### 3.1 Crossover theory (group A)

| Design family | Sources (evidence) | Parameters needed |
|---|---|---|
| Two-period AB/BA | Grizzle 1965, Lim 2021, Shi 2024 (full text); Senn 1994 (metadata) | 2 treatments, 2 periods, 2 sequences, 1 measurement per period, possibly unequal sequence sizes, washout |
| Two-period with baseline or run-in | Kunert 2008, Liang 2010 (full text; abstract) | baseline periods or measurements, with a stated carryover assumption during baseline |
| Three- and four-period, two treatments (ABA, ABB, AAB, ABBA, AABB, ABAB, with duals) | Hedayat 2003, Kunert 2008, Ozan 2010 (full text) | sequences including repeated treatments, sequence proportions |
| Replicate cycles (ABAB/BABA) | Kabaila 2012 (abstract) | cycles of AB, sequences by cycle |
| Williams and totally balanced designs, more than two treatments | Bailey 2006, Hedayat 2006, Ozan 2010 (full text) | t treatments, p periods, equal frequency of treatments per period |
| Parallel then cessation, with monitoring | Sturdevant 2021 (full text) | treatment duration, carryover length, rescue rule |

Two points matter for the framework.

- **Carryover model changes which designs are valid.** Hedayat and
  colleagues show that the optimal design depends on the carryover
  model. Under the 'traditional' model (carryover depends on the
  previous treatment) and the 'self and mixed' model (a separate
  effect when the treatment repeats) the same design can have 25%
  or 100% efficiency (their examples ABA and ABB). Kunert and
  colleagues show that tA minus tB is not estimable in any two-period
  two-treatment design under self and mixed carryover. Therefore a
  design layer that does not state its carryover model cannot say
  whether a design is identifiable.
- **Carryover can be treatment-sequence specific.** Cruz and
  colleagues (2024) model a smooth function of within-period time for
  each ordered pair of treatments. They show that a design in which a
  transition never occurs (their ABC/BAC example, where C to B never
  occurs) is not identifiable.

### 3.2 N-of-1 and aggregated N-of-1 (group B)

| Design family | Sources (evidence) | Parameters needed |
|---|---|---|
| Open-label; open-label then blinded discontinuation; two-period crossover; 'N-of-1' hybrid (open-label, blinded discontinuation, two crossover blocks) | Hendrickson 2020 (full text) | durations, titration, expectancy by phase, two randomization points, biomarker |
| Paired-cycle aggregated N-of-1 (k cycles, each AB or BA, so 2^k sequences) | Senn 2024, Araujo 2016, Yang 2021, Carrozzo 2025, Blackston 2019 (full text; see section 9 on Blackston) | cycles, order randomized per cycle or by sequence, number of sequences and participants |
| Single-patient multi-period series with a fixed total number of observations | Wang 2019, Schork 2022 (full text) | periods (1 to 40), observations per period, washout as extra observations, AR(1) |
| Blocked randomization (for example ABBAABAB), alternating order | Chatters 2024, Yang 2021 (full text) | block size equal to the number of treatments |
| Parallel group against crossover for a predictive biomarker | Grenet 2020 (full text) | biomarker prevalence, one measurement per period, ICC |
| Daily on-off sequences with lagged effects | Liao 2023 (full text) | day-level schedule, lag structure |
| Sequential monitoring of individual N-of-1 trials | Schork 2022 (full text); Selukar 2025, Jiang 2025 (metadata) | interim looks, stopping rules |
| Bayesian adaptive and bandit N-of-1 | Senarathne 2020, Shrestha 2021 (metadata) | decision rule |

### 3.3 Practice (the center of the design space)

Hawksworth and colleagues (2024) reviewed 74 randomized N-of-1 trials
published 2011 to 2023 (full text). Medians and shares reported:

- 6 periods (interquartile range 4 to 8), each of 14 days (5 to 28);
- washout in 43.2% (median 7 days);
- two treatments in 82.4%;
- blinded in 77%;
- a median of 9 participants (16.2% were single-patient);
- repeated measures per period in 54.1%;
- pooled analysis in 64.9%.

A secondary figure quoted there for an earlier review (Gabler 2011,
108 trials; metadata only) gives washout in 38% and blinding in 98%.

This supports treating the paired-cycle and multi-period series with
an optional washout as the default family, with the open-label and
discontinuation segments as optional front matter.

### 3.4 Single-case, placebo and enrichment designs (group C)

| Design family | Sources (evidence) | Note |
|---|---|---|
| (AB)^k, ABAB reversal | Hedges 2023 (full text) | m cases, n observations per phase, 2k phases |
| Multiple baseline AB with staggered, randomized start | Bouwmeester 2020 (full text); Moeyaert 2013 (abstract); Swan 2018 (abstract) | start time is the randomized quantity, with a minimum baseline and treatment length |
| Two-phase interrupted time series with a change point | Natesan Batley 2021 (full text, partly read) | change point is a parameter |
| Balanced placebo, overt versus covert administration, open-label placebo | Rohsenow 1981, Colloca 2004, Lembo 2021, Nurko 2022, Kube 2017, Müller 2023 (title or partial abstract only) | told state differs from given state; inferred from titles |
| Response run-in, biomarker enrichment, master protocols, adaptive enrichment | Berger 2003, Simon 2010, Freidlin 2014, Renfro 2017 (metadata only); Li 2025 (full text, partly read) | parallel, between-subject, data-dependent |
| Stepped wedge | Tong 2024 (metadata only) | clusters |

Hedges' power analysis (full text) assumes a pure mean shift with
first-order autoregressive errors and a person effect; it has no
carryover, trend or expectancy terms, and says that other effect
forms are not covered. Swan and colleagues' gradual effects model
(abstract) treats effects that build up and fade, an analogue of
carryover and onset lag.

## 4. The framework

### 4.1 Principle

A design is data. It has three parts that the current code keeps in
separate places or merges.

1. **Where observations fall:** visit times, with phase labels.
2. **What each unit receives and believes at each visit:** treatment
   state (given) and expectancy (believed).
3. **How units are assigned:** the randomization points and the paths
   they generate, with allocation weights.

A fourth part, **which visits the analysis uses**, belongs to the
analysis but must be declared with the design (washout visits and
baseline visits).

### 4.2 The low-level specification

The low-level object lists, for each path (a drug-state sequence):

| Field | Content | Current code |
|---|---|---|
| `t_wk` | spacing in weeks, explicit for every visit | present (`path_clocks`) |
| `phase` | label for each visit (open_label, blinded, washout, baseline, period k) | absent |
| `state` | treatment given at each visit: 0 or 1 now, an integer treatment identity in the extension | present as `on` (0 or 1) |
| `expectancy` | believed probability of active treatment at each visit | present as `e` |
| `analyzed` | whether the visit enters the estimand and the estimator | absent (washout and baseline handling is hard-coded in analysis scripts) |
| `weight` | allocation weight of the path | present only as fixed counts in `Ns` |

The designs in `04-power-simulation.R` and paper 05 (`CO`, `Hybrid`,
`OL+BDC`, alternating, parallel, `RCT-OL`, `Compact2`) are all
instances.

### 4.3 Randomization points

A **randomization point** has a visit at which it acts, a set of
options (each a continuation of the state sequence from that visit),
and option probabilities. The paths of a design are the product of its
randomization points, with weights equal to the product of the
probabilities. This is how the Hybrid arises: one point chooses the
discontinuation time, a second chooses the crossover order, giving 2
by 2 paths. A paired-cycle design with k cycles has k points (the
order within each cycle) and 2^k paths. A multiple-baseline design has
one point whose options are start times.

### 4.4 The high-level constructor

For the family open-label, discontinuation, washout, crossover cycles:

| Parameter | Meaning |
|---|---|
| `open_label` | visits on drug before any randomization |
| `discontinue_after` | one or more visit counts at which drug may stop |
| `washout` | visits off drug between phases, with an `analyzed` flag |
| `cycles` | number of crossover cycles |
| `period_visits` | visits in each period |
| `orders` | allowed orders of the periods |
| `reorder_each_cycle` | whether order is re-randomized in each cycle (gives 2^k sequences) |
| `spacing` | weeks between visits, constant, a vector, or by phase |
| `expectancy` | value by phase, and the visit at which blinding starts |
| `baseline` | whether a baseline visit is observed, and where |
| `allocation` | weights over the paths, equal or specified |

### 4.5 Presets as parameter lists

The values below are provisional and untested. They state what each
design would be, so that the reproduction tests in section 7 have
targets.

| Design | `open_label` | `discontinue_after` | `washout` | `cycles` | `period_visits` | Notes |
|---|---|---|---|---|---|---|
| open label | 8 | none | 0 | 0 | not applicable | one path |
| single-cycle crossover | 0 | none | 0 | 1 | 4 | two orders |
| two-cycle crossover | 0 | none | 0 | 2 | 2 | two orders, as in `docs/81` |
| OL then blinded discontinuation | 6 | 5 or 6 | 2 | 0 | not applicable | as in `04` (`OL+BDC`) |
| Hybrid | 2 (expectancy 1), then 1 blinded | 3 or 4 | to the crossover | 1 | 1 | weeks 4, 8, 9, 10, 11, 12, 16, 20 |
| paired-cycle aggregated | 0 | none | optional | 3 | 1 | `reorder_each_cycle` true |
| multi-period series | 0 | none | optional | 1 to 40 | 5 to 200 | single unit, as in Wang |
| (AB)^k reversal | 0 | none | 0 | k | n per phase | phases alternate, order fixed |
| parallel | 0 | none | 0 | 0 | not applicable | two paths: always on, never on |

### 4.6 Extensions

| Extension | What it adds | Needed for |
|---|---|---|
| E1 treatment identity | `state` becomes a factor; each treatment may own a response process | Williams, totally balanced, three-treatment designs |
| E2 sequence-specific carryover | carryover indexed by previous treatment, by self versus mixed, by ordered pair, or proportional to the direct effect | the carryover models of section 3.1; identifiability checks |
| E3 told versus given | expectancy is already separate from state; add a mapping from the told state to expectancy | balanced placebo, open-label placebo, overt and covert administration (inferred from titles) |
| E4 selection stage | a pre-randomization rule on run-in outcome | response run-in, enrichment |
| E5 decision rules | interim looks, stopping, adaptive allocation | sequential, Bayesian and bandit designs, adaptive enrichment |
| E6 staggering | start time as a randomization option with minimum phase lengths | multiple baseline |
| E7 clusters | a cluster-level unit and random effect | stepped wedge |

E1, E2 and E6 are static: they change what is generated, not what is
decided during a run. E4, E5 and E7 are structural and would sit in
the runner (`simulate()` in `docs/84`), not in the design object.

### 4.7 Validity checks that the constructor should make

- All paths have the same number of visits.
- Every transition needed by the carryover model occurs in at least
  one path (the Cruz counterexample).
- If expectancy is constant across visits, warn that the expectancy
  term is not identifiable (paper 02's `CO` preset).
- If no off-drug visit follows an exposure, or no on-drug visit
  exists, warn that the contrast and the interaction are not
  estimable for that design.
- Report the carryover model next to the design, because
  identifiability depends on both (section 3.1).

## 5. Coverage

'Covered' means that the design can be written as paths on a visit
grid with the low-level fields of section 4.2, with the carryover and
expectancy in the generator as it is. It does not mean that every
analysis in the source paper is supported.

| Design | Covered | Needs | Evidence |
|---|---|---|---|
| open label, OL+BDC, single-cycle crossover, Hybrid | yes | none | already in code |
| two-cycle crossover, alternating, parallel, `RCT-OL` | yes | none | already in code or paper 05 |
| paired-cycle aggregated N-of-1 | yes | `reorder_each_cycle` | full text |
| single-patient P by 2i series | yes | washout visits flagged `analyzed = false` | full text |
| ABAB, (AB)^k | yes | none | full text |
| blocked and Latin-square orders | yes | explicit sequence list | full text (Chatters) |
| multiple baseline AB | yes | E6 | full text (Bouwmeester) |
| two-period with baseline or run-in, before-after | yes | baseline visits; the carryover assumption during baseline | full text (Kunert); abstract (Liang) |
| Williams and totally balanced designs | no | E1, E2 | full text |
| carryover self, mixed, transition, proportional | no | E2 | full text |
| balanced placebo, open-label placebo, covert administration | partly | E3 | titles only |
| response run-in, enrichment | no | E4 | titles only (Berger, Freidlin); abstract partly (Li) |
| adaptive, Bayesian, bandit, sequential | no | E5 | metadata only (most) |
| stepped wedge, cluster crossover | no | E7 | metadata only |
| distributed lag carryover (daily data) | no | the builder has a `lag` option; the design layer does not | full text (Liao) |

## 6. Recommended order of work

1. **Version 1: static two-treatment designs.** The low-level
   specification, the constructor of section 4.4, the presets, the
   validity checks, and the reproduction tests of section 7. This
   covers every design used in the project and the center of the
   practice distribution in section 3.3.
2. **Version 2: E1, E2, E6.** More than two treatments and
   sequence-specific carryover. This is a change to the generator as
   well as the design, because the builder carries one drug process
   with one carryover rule. It is the largest extension.
3. **Version 3: E3 to E5, E7.** Decision rules and selection belong to
   the runner. These should wait until a manuscript needs them.

## 7. Acceptance tests

Internal (exact):

- the constructor reproduces the stored `CO`, `2-cycle`, `Hybrid`,
  `OL+BDC` and `OL` designs, including schedule, expectancy and every
  path;
- the paper 05 comparators (alternating, parallel, `RCT-OL`,
  `Compact2`) are reproduced.

Decided 2026-12-04: the first release uses three external targets,
Grenet 2020, Hedges 2023 and the Hendrickson-based stored runs. Wang
2019 is skipped, so the `analyzed` flag has no external check in the
first release. Carrozzo 2025 and Kunert 2008 are deferred (Kunert
needs E1 and E2), and Blackston 2019 is excluded until its record is
resolved.

External (numbers reported in the sources, full text read):

| Source | Target | Notes |
|---|---|---|
| Wang 2019 | single-patient series, T = 400, AR(1) rho 0.75, 0.3 SD effect: power 0.126 with 1 period and 0.681 with 40 periods and washout | the washout is modeled as extra observations |
| Carrozzo 2025 | aggregated N-of-1 (3 cycles by 2 periods) reaches 80% power at about 30 per sequence, about 40 with 10% carryover | independent errors; effect 0.15 |
| Hedges 2023 | (AB)^k: detecting 0.75 at 80% power with k = 2, n = 3, rho 0.5, phi 0.5 needs 7 cases against 15 with k = 1 | pure mean shift |
| Grenet 2020 | variance ratio crossover to parallel (1 - rho) N_PG / (2 N_CO) | no carryover, closed form |
| Kunert 2008 | best crossover variance 4 p sigma^2 / (n (p - 1)) for two treatments under self and mixed carryover | needs E1, E2 |
| Hendrickson 2020 | power with half-life 0.1 week falls sharply for the hybrid and OL+BDC, less for the crossover | no numbers were extracted; the stored paper 01 runs are the target |

These are reproduction targets, not claims that the sources are
correct. A mismatch would first be examined as a difference in
assumptions (carryover form, error structure, analysis), as the
agents' notes record for each source.

## 8. Relation to other documents

- `docs/84` lists `design()` as a name-only object. This document
  replaces that with the specification above. The design layer
  would be built in phase 1 of `docs/84`, alongside `dgp_spec()`.
- Paper 01's seven choices include the design as choice six. The
  framework gives that choice a parameter list and checks.
- The reporting checklist (paper 01, item 8) asks for the design
  schedule, expectancy, path allocation and which visits are on drug.
  The low-level specification contains exactly these fields.

## 9. Evidence status, open items and decisions

### 9.1 Read from title or metadata only

These items are in the table of section 3 only where marked, and are
not used to support any coverage claim above 'partly' or 'no':
Senn 1994 (AB/BA), Senn 2002 and Jones 2014 (books), Nason 2020,
Senn 2011 (replicate crossover), Schmid 2014 and Kravitz 2014 (AHRQ
guides), Percha 2019, Senarathne 2020, Shrestha 2021, Selukar 2025,
Jiang 2025, Diaz 2021, Stunnenberg 2022, Gabler 2011, Defelippe 2026,
Smith 2012 and Lobo 2017 and Wambaugh 2014 (single-case reviews),
Levin 2012 (ABAB and alternating tests), Rohsenow 1981, Colloca 2004,
Lembo 2021, Nurko 2022, Kube 2017, Berger 2003, Simon 2010,
Freidlin 2014, Renfro 2017, Tong 2024, Guyatt 1986, Miller 1999.

### 9.2 Items to resolve

- **Blackston 2019** (`DEDFYGBL`): the Zotero record carries the tag
  'FABRICATED-no-such-paper', although the stored text has a DOI and a
  PubMed Central identifier and another source (Schork 2022) cites it.
  Resolve before relying on the Blackston numbers.
- **Nason and Follmann**: the Zotero metadata gives Biometrics
  76(4), 2020 for the absorbing-endpoint crossover paper, while
  another source cites Biometrics 66, 2010. The attached full text is a
  different paper. Check the record.
- **Miller 1999** ('The n = 1 randomized controlled trial'): the only
  title match for the 1999 request; not confirmed to be the intended
  paper.
- **Percha 2019**: described only through Hendrickson et al. as a
  stochastic time-series simulation that varies the number of blocks,
  the order within blocks, the duration and the sampling frequency.
  Treat as inferred.
- **Hendrickson 2020** numbers for the half-life 0.1 week comparison
  were not extracted; the paper 01 runs supply them.
- Several full-text readings were partial (Yang, Tueller, Natesan
  Batley, Li, Hendrickson discussion section). Re-read before citing
  specific numbers from them.

### 9.3 Decisions needed

Decided 2026-12-04 (items 1, 2 and 4 below): version 1 is static
two-treatment designs only; `analyzed` is a design field; designs
outside the on-off structure stay on the roadmap as runner
extensions. Item 5 was decided the same day (three external targets,
section 7). Item 3 ('told versus given') was decided as an expectancy
mapping.

1. Whether version 1 stops at static two-treatment designs, or
   whether Williams-type designs (E1, E2) belong in the first release.
2. Whether `analyzed` is a design field or an analysis argument.
3. Whether 'told versus given' (E3) is modeled as an expectancy
   mapping or as a separate channel. Decided: an expectancy mapping.
4. Whether designs outside the on-off structure (parallel enrichment
   trials, stepped wedge) are in scope. Decided: they are kept on the
   roadmap as runner extensions (E4, E5, E7), not excluded.
5. Which external reproduction targets (section 7) are worth the
   effort, given that each needs matching the source's analysis.

## 10. Related documents

- `docs/84-new-generation-code-design-plan.md`
- `docs/83-paper01-repo-map-and-dependency-test.md`
- `docs/81-paper01-refactor-general-crossover-carryover.md`
- `docs/29-nof1-precision-medicine-lexicon.md` (terminology)

## 11. Implementation status in gxn1 (2026-12-09)

Version 1 of section 6 is built in gxn1 (`R/design.R`, `R/presets.R`,
tests in `inst/tinytest/test-design.R`). We read the source and the
tests for this section. We did not rerun the suite for this update; the
last full run we made, on 2026-12-09, passed (754 checks). Each item
below says whether it was inspected in the source or exercised by a
test.

### 11.1 What is built

| Proposal | In gxn1 | Evidence |
|---|---|---|
| Low-level specification (4.2) | `design()`: spacing, expectancy, paths, weights, phase, analyzed; class `gxn1_design` with a print method | inspected |
| Constructor (4.4) | `design_trial()`: `open_label`, `bdc_visits`, `discontinue_after`, `washout`, `cycles`, `period_visits`, `orders`, `reorder_each_cycle`, `spacing`, `expectancy`, `analyze_washout`, `allocation` | inspected; tested |
| Spacing by phase (4.4, `spacing`) | `spacing_by`: weeks before a visit of each type (open label, blinded, period, washout) | tested |
| Segment order | `segment_order` puts the open-label, blinded and crossover segments in any order. This goes beyond the proposal. | tested |
| Randomization points (4.3) | Not an object. The paths are the product of the discontinuation options and the crossover options; `reorder_each_cycle` gives 2^k sequences | inspected |
| Allocation weights | `weights` in `design()`, `allocation` in `design_trial()`, normalized to sum to 1 | inspected |
| Presets (4.5) | `design_paper01()`: CO, 2-cycle, Hybrid, OL+BDC, OL. `design_parallel()` and `design_alternating()` add two more | tested |
| Validity notes (4.7) | `design_notes()`, informational only (see 11.2) | inspected |

The internal acceptance tests of section 7 pass. The constructors
reproduce the stored CO, 2-cycle, Hybrid, OL+BDC and OL designs, and
the comparators alternating, parallel, `RCT-OL`, Compact2 and the
two-visit crossover, in schedule, expectancy and every path (tested).
The Hybrid also gets equal allocation weights, the phase labels, no
`analyzed` exclusions and no notes.

### 11.2 What is built only in part

1. **Validity checks.** Four of the five checks in 4.7 are present. A
   mismatch in path length is an error. Constant expectancy, no
   on-drug or off-drug visit, and no off-drug visit after an exposure
   are notes. The transition check (the Cruz counterexample) and the
   report of the carryover model beside the design are not built,
   because they need E2.
2. **The `analyzed` flag is stored but not used.** `design_trial()`
   sets it (washout visits are false unless `analyze_washout` is
   true), but no function in `R/analysis.R`, `R/simulate.R` or
   `R/estimand.R` reads it (grep of the package, inspected). A washout
   visit therefore still enters the fit. Section 9.3 decided that
   `analyzed` is a design field. The decision is not yet carried
   through to the analysis. This needs a fix, or a statement that the
   flag is metadata for now.
3. **Baseline.** The baseline row is not a visit of the design.
   `analysis_model()` lists `'add_baseline'` as a row option that is
   refused. The row rules `as_given`, `post`, `covariate` and `free_bm`
   work on a baseline row that the data generator supplies.

### 11.3 What is not built

- E1 (treatment identity), E2 (sequence-specific carryover), E3 (told
  versus given), E6 (staggered starts), and the runner-level E4, E5
  and E7. Designs with more than two treatments stay outside the
  package, as section 6 expected for version 1.
- The external targets of section 7 (Grenet 2020, Hedges 2023, and the
  stored Hendrickson runs). A search of gxn1 for the source names found
  no check against them. The between-arm closed forms that Grenet's
  comparison needs now exist (`estimand_between()`,
  `between_weights()`, `between_moments()`, with Monte Carlo checks),
  so that target can be attempted.

### 11.4 Features added to gxn1 since the proposal

These sit beside the design layer. They were not in this document, and
three of them bear on design choices.

- **Analysis as parameters.** `analysis_model()` has axes for engine
  (`nlme`, `glmmTMB`, `mmrm`), random effects, residual structure,
  inference (model-based or CR2), half-life choice (binary, fixed,
  AIC without or with the interaction) and rows. The paper 02 ladder
  A0 to A4b and the variants A4c and A5s are presets. `simulate_multi()`
  fits several analyses to the same trials, for paired comparisons.
- **Missing data.** `missing_spec()` defines a hazard, with the
  Hendrickson form, response-dependent terms and block-dependent terms
  (`prev_off`, `prev_on`). Calibration, inverse-probability weights
  (oracle and estimated), analyses on incomplete data and a study
  layer are included. Design choice matters here because the hazard
  depends on the visit schedule.
- **Progression.** `progression()` adds Emax, Weibull, dose-ramp and
  dose-ramp-lag shapes and a persistent per-patient deviation.
- **Gradual onset of the interaction.** `mean_rule = 'carryover'` for
  the mean-shift form, and a trajectory link for the covariance form
  (`'cov_gradual'`), whose correlation follows the mean divided by its
  design-wide maximum. The second is uncommitted and, as of this date,
  its closed forms are checked only against the covariance structure,
  not against a simulation of the package generator.
- **Observed-response correlation.** `observed_correlation()` returns
  the correlation of the biomarker with the observed response by visit,
  and `coupling_ceiling()` returns the largest feasible `c_bm` for a
  design.
- **Parallel-group closed forms** for the between-arm estimand.
- **Prognostic components removed** from the DGP (2026-12-06).
- **The app moved** to a separate package, `gxn1shiny`.

### 11.5 Open items for the design layer

1. Make the analysis read `analyzed`, or document it as metadata.
2. Add a test that a design with a washout flagged `analyzed = FALSE`
   differs in fit from one with it true.
3. Run the Grenet 2020 target, then the Hedges 2023 target, as
   section 7 decided.
4. Decide whether the baseline visit should become a design field.
