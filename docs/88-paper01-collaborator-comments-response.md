---
geometry: margin=1in
fvset: ['-fontsize=\small']
---

# Paper 01: collaborator comments on the November 18 draft, with responses {.unlisted .unnumbered}
*2026-12-06 17:40 PST (manuscript status added 2026-12-09 07:45 PST)*

**Author.** pmsimstats team

**Purpose.** This document records the 81 annotations that a collaborator made
on the November 18 render of paper 01, each followed by a response. It is the
counterpart of docs/79 for paper 02. The plan for acting on the comments is
docs/89.

**Source.**
`analysis/report/01-dgp-mean-moderation-vs-mvn/01-dgp-mean-moderation-vs-mvn-2026-11-18-1045-whitepapers-pre-series-199-gf5fe355ea-wip
rchcomments.pdf` (75 highlights and 6 text notes, all by one annotator). The
comments are quoted exactly as they appear in the PDF, including the garbled
mathematical symbols that the PDF text layer produced. The page and margin
line numbers are those of the November 18 render.

## How the responses were prepared

The comments were made on the November 18 draft ('Toward an optimal
data-generating process ... aggregated N-of-1 trials'), which used a
'recommended DGP', seven 'Stages', a glossary and a bulleted limitations list.
Between December 3 and 5 the paper was rewritten as a general treatment of
simulation studies for crossover designs with carryover (docs/81). Many
highlighted sentences therefore no longer exist.

For each comment I checked whether the highlighted phrase occurs in the
current `report.Rmd` (commit b627f9162, December 5) by a text search, and
where it did, I read the surrounding section. A search that returns no match
shows only that the phrase is absent; it does not show that the underlying
problem has been resolved. Where a response depends on a fact that I did not
check, it is marked [verify]. Where a response relies on my reading of a
comment or of the model and not on a computation, it says 'inferred'. No
simulation was run and no manuscript text was changed in preparing this
document.

The 81 comments are grouped into 31 items by topic, in the order of the draft
where possible. Each item lists its comment numbers. The author of the
comments is not named in the file, and they are treated as a collaborator's.

## Status key


- **Agreed**: the comment is accepted and the change is not yet made.
- **Partly addressed**: the December refactor removed or changed part of the
  text; the remainder is accepted.
- **Decision needed**: the comment raises a question that the authors must
  settle.
- **Noted**: no change is needed.

## Summary

| No. | Comments | Page | Topic | Status |
|----|--------|----|--------------------------|----------|
| 1 | 1 | 1 | Signposting throughout | Agreed |
| 2 | 2, 6, 7 | 5 | Framing of the opening and the statement of purpose | Agreed |
| 3 | 3, 4, 36 | 5 to 10 | 'Start from', 'building on', and the wrapper story | Agreed |
| 4 | 5, 9, 10, 11, 12 | 5 to 6 | Sentences that are unclear without context; intuitive pairing | Partly addressed |
| 5 | 8, 15 | 5 to 7 | The Hybrid design as the primary case; treatments compared | Partly addressed |
| 6 | 13, 14, 19 | 6 to 8 | Latent response components and the time-varying component | Agreed |
| 7 | 16, 17, 20, 21, 22, 23 | 7 to 9 | Prior methods: what they do, what gap this paper fills | Agreed |
| 8 | 18 | 8 | What the model is: a generator and a package, not three parts | Agreed |
| 9 | 24, 25, 26, 27, 28, 34 | 9 to 10 | The 'joint distribution' form: name it, and avoid referring to the Discussion | Partly addressed |
| 10 | 29, 30 | 9 | Grammar of lists and vague sentences | Partly addressed |
| 11 | 31, 42, 43, 59 | 10 to 29 | A separate methods section for the examples we model | Agreed |
| 12 | 32, 33, 71, 69 | 10 to 46 | The 'feasibility bound': one term, and modeling versus reality | Agreed |
| 13 | 35 | 10 | Novelty caveat: introduce prior parts where they appear | Agreed |
| 14 | 37 | 10 | A distinct term for the choices that are varied | Decision needed |
| 15 | 38, 60, 62 | 11 to 37 | The 'Stage' terminology and the structure of the results | Partly addressed |
| 16 | 39, 74, 61 | 11 to 48 | Accuracy versus power; default versus recommended | Agreed |
| 17 | 40, 41 | 11 | Wording: 'must remain one'; 'options' in the package | Partly addressed |
| 18 | 44, 45, 46, 73 | 11 to 48 | The reference drug, half-life lookback, and the prognostic biomarker | Agreed |
| 19 | 47, 63, 67, 72 | 26 to 47 | Correlation with the drug response compared with correlation with the observed response | Agreed |
| 20 | 48, 49, 50 | 26 to 27 | Example sample sizes, power range, and a fair comparator | Agreed |
| 21 | 51, 77 | 27 to 50 | Why short half-lives, and the grid of half-lives | Agreed |
| 22 | 52, 53, 78 | 27 to 50 | The asymmetric correlation rule and the double decay | Decision needed |
| 23 | 54, 55 | 27 | 'The sensitivity model' and references to companion papers in the results | Agreed |
| 24 | 56, 57 | 28 | Recursive and anchored carryover; restarting the onset curve | Decision needed |
| 25 | 58 | 29 | Figure legends | Agreed |
| 26 | 64 | 37 | The notation '(Discussion)' and similar cross-references | Agreed |
| 27 | 65, 79 | 37 to 50 | Prazosin and the CSP 563 reanalysis: include only what makes a general point | Agreed |
| 28 | 66 | 41 | Framing of the comparison with the earlier publication | Agreed |
| 29 | 68, 70, 81 | 44 to 51 | Reminder of repaired matrices; take-home paragraph; modeling versus reality | Agreed |
| 30 | 75 | 48 | Labels that require the reader to look back | Agreed |
| 31 | 76, 80 | 49 to 50 | Limitations as paragraphs; what belongs in future directions | Agreed |

Counts of items by status: Agreed 22; Partly addressed 6; Decision needed 3.

## Manuscript status (2026-12-09)

The responses above describe the draft of 2026-12-06. Four later commits
changed `report.Rmd`: `97caadcd3` and `41db24e22` (2026-12-07), and
`fae32dac0` and `5a656579f` (2026-12-08). The manuscript now has sections
1 to 8, with a new section 4, 'Settings used to compare the DGP choices'.
The section numbers quoted in the responses are therefore stale.

Each item was checked against `report.Rmd` at HEAD. A subagent read the
whole manuscript and the responses, and returned the status and line
references below. I checked a few of them by text search and did not
recheck the rest. Line numbers refer to HEAD. The figure images and
NOTATION.md were not opened, and the rendered PDF was not read.

| No. | Manuscript status | Evidence or what is missing |
|---|---|---|
| 1 | Partly made | Sections open with orienting text. Many paragraphs still end on technical detail; no plain closing sentences. |
| 2 | Made | Opening states that a predictive biomarker needs a different trial and that the DGP matters (lines 53 to 62). |
| 3 | Made | Now says the paper builds on the original DGP and is not a critique (lines 101 to 104). |
| 4 | Partly made | Some plain pairing. Sections 2.3, 2.5 and 3.7 give algebra with no plain sentence. |
| 5 | Made | Hybrid is now described where it first appears in the body (every path starts on drug). Scope is stated at lines 61 to 62. |
| 6 | Made | Premise paragraph on the latent components (lines 165 to 173). NOTATION.md was not checked. |
| 7 | Made | Plain statement of the gap added after the review of prior studies (Introduction). |
| 8 | Made | The Introduction now says the builder is the generator of the R package gxn1, with each DGP choice as an argument. |
| 9 | Partly made | Uses the terms correlation encoding and mean-shift encoding. The usual mixed-model form is unnamed. |
| 10 | Partly made | Lists are introduced by sentences. A full search for vague sentences was not done. |
| 11 | Made | Section 4, settings used to compare the DGP choices. Reasons for some values are thin. |
| 12 | Partly made | Term defined with the model-versus-reality caveat. Line 249 says the share of the power difference due to the bound was not measured. |
| 13 | Partly made | Novelty is still conceded up front; prior parts are not each justified where introduced. |
| 14 | Made | Defines DGP choice and component (lines 74 to 78). |
| 15 | Made | The roadmap lists sections 2 to 8 (lines 132 to 138). |
| 16 | Made | 'Recommended analysis' is defined as A4b in section 5.7, and section 5.3 no longer says it has an expectancy term. Accuracy-versus-power sentence is in 8.2. |
| 17 | Made | The wording 'must remain one' and 'options' no longer occurs. |
| 18 | Partly made | Section 4 clarifies the example parameters. No look-back window and no prognostic-biomarker sentence in the methods. |
| 19 | Partly made | Observed-response correlation computed and reported (line 217: 0.125, 0.104 to 0.125, 0.208 at 0.45). Not beside every cell; no matched-correlation power comparison. |
| 20 | Decision made | Comment 49 goes to the reviewer first, and nothing is added until they say which comparator they mean. The power grid crossing 0.9 is not yet checked. |
| 21 | Decision made (2026-12-09) | The grid becomes {0, 0.2, 0.5, 1, 2} weeks, with the reason and the look-back window stated. Not yet applied to the text, tables and figures. |
| 22 | Decision made (2026-12-09) | Adopt the gradual-onset process of docs/91. Needs the computations of docs/91 section 7 before the text changes. |
| 23 | Partly made | The phrase sensitivity model is gone. A reference to the carryover-sensitivity study remains in the results and the limits. |
| 24 | Decision open | No rescaling check reported. Residual response and onset restart are not separated. The 0.006 claim is gone from the text. |
| 25 | Made | Each of the five captions now says what the figure shows and how to read it. |
| 26 | Made | No '(Discussion)' cross-references remain. |
| 27 | Made | CSP 563 is gone. Prazosin appears once, as a worked-example parameter (line 726). |
| 28 | Partly made | Section 2.8 frames the original DGP as a special case. No opening on how much technical detail matters. |
| 29 | Made | Section 8 opens with take-home points and defines a repaired matrix. |
| 30 | Made | Section 2.10 and Table 12 define the terms, including A0 and A4. |
| 31 | Made | Section 8.3 is four paragraphs. The encoding comparison moved to 8.4. No literature on random-coefficient forms was added. |

Counts at the audit: Made 10 (items 2, 3, 6, 11, 14, 15, 17, 26, 27, 29);
Partly made 15; Not made 4 (8, 25, 30, 31); Decision open 2 (22, 24).
After the edits and decisions of 2026-12-09: Made 17 (adding items 5, 7, 8,
16, 25, 30 and 31); Partly made 10 (items 1, 4, 9, 10, 12, 13, 18, 19, 23,
28); Decisions made but not applied 3 (items 20, 21, 22); Decision open 1 (item 24).

**Still needing a decision or a computation.**

- Item 22: defend the correlation rule as a modeling choice, and draw the
  mean and correlation curves together.
- Item 24: check whether the recursive form is a rescaled anchored form,
  and separate residual response from onset restart.
- Item 20: ask which comparator comment 49 means; check whether any power
  cell exceeds 0.9.
- Items 12 and 19: the share of the power difference due to the bound, and
  power at matched observed-response correlation.
- Items 18 and 21: the look-back window, and whether the grid replaces the
  range 0.1 to 0.2 (decision 7).
- Items 8, 25, 30 and 31 need prose work only.

## Comments and responses

### 1. Signposting throughout (p. 1, l. 1)

**Comment 1** (p. 1, l. 1).

*Highlighted:*

> Toward

*Comment:*

> Overall, I think we want to significantly increase the signposting - ie,
> starting paragraphs/sections with an orienting topic sentence (not a pithy
> sounding takehome as the LLM generated text often does) and ending
> paragraphs/sections with a sentence or so about what the conclusion means in
> more pain languge, intuitive terms, or for the overall arc of the story not
> just that detail.

**Response (Agreed).**

The criticism applies to the Nov 18 draft and, in my reading, to the current
text as well. Many paragraphs of the current draft open with a result and
close on the last technical detail. We should write each section and paragraph
to a fixed pattern: an orienting sentence that says what the paragraph is
about, the content, and a closing sentence that says what it means for the
argument in plain terms.

This is a prose pass over the whole manuscript, not a local edit. It is
workstream W1 of docs/89 and is done last, after the structural changes, so
that the signposts are written once against the final order.

### 2. Framing of the opening and the statement of purpose (p. 5, l. 153)

**Comment 2** (p. 5, l. 153).

*Highlighted:*

> A predictive biomarker is validated by an interaction test. In an aggregated
> N-of-1 every participant is observed on and off drug.

*Comment:*

> maybe frame with idea that ideal design of both trials and their analyses
> are different for predictive biomarkers vs drug efficacy; the trial designs
> optimal for predictive biomarkers are likely to be more complex taking forms
> under the umbrella of aggregated n-of-1 trial designs. But comparison of the
> properties of such designs, such as power, or impact of biased dropout,
> requires simulation. This means the outcomes are heavily dependent on the
> appropriteness of the DGP.

**Comment 6** (p. 5, l. 159).

*Highlighted:*

> We compare candidate choices for each element of the DGP against

*Comment:*

> somewhere in here we need a much more general statement of the purpose -
> e.g., to identify the design elements of the DGP that are optimized to __
> situation, or something

**Comment 7** (p. 5, l. 161).

*Comment:*

> Probably should start with a more general sentence about the approach then
> these details

**Response (Agreed).**

The suggested framing is better than the one in the draft. The argument runs
in four steps. The best designs and analyses for a predictive biomarker differ
from those for drug efficacy. The designs suited to a biomarker are more
complex, and aggregated N-of-1 trials are one family. Comparing the properties
of such designs, such as power or the effect of biased dropout, needs
simulation. The simulation results therefore depend on how appropriate the
data-generating process (DGP) is.

The current abstract and introduction (December refactor) already lead with
the claim that the DGP determines what a simulation can show, but they do not
state the biomarker rationale in this order, and they do not give the general
purpose sentence requested in comment 6. I shall add both: one general
sentence of approach first, then the particulars (comment 7). The purpose
sentence will name the situation each choice is meant to serve, in the form
'to identify which choices in the DGP matter for X when planning Y'.

### 3. 'Start from', 'building on', and the wrapper story (p. 5, l. 155)

**Comment 3** (p. 5, l. 155).

*Comment:*

> separately on this sentence, what does it mean to "start from" - I think
> this is part of the later noted confusion about whether we're separably
> testing 3 decisions that we'd previously wrapped together vs we're starting
> from the prior model and testing 3 refinements of it

**Comment 4** (p. 5, l. 155).

*Highlighted:*

> We from a multivariate normal DGP in which the predictive biomarker is a
> correlation with the response (Hendrickson et al. 2020).

*Comment:*

> use "building on work from" framing?

**Comment 36** (p. 10, l. 317).

*Highlighted:*

> candidate choices

*Comment:*

> Reading through, I'm getting mixed up between what are elements of the
> overall design that we're keeping and just explaining as part of the static
> model we're exploring, vs what parts we're saying we're going to test the
> implications of. We want the wrapper story to be crystal clear even to
> non-statistical readers

**Response (Agreed).**

Comment 3 identifies a real ambiguity. The Nov 18 text could be read as
testing three refinements of a prior model, or as testing three decisions that
had been bundled together. The December refactor changed the framing again:
the paper now treats seven choices that every such simulation makes, and
treats Hendrickson et al. as one setting of them (section 2.8). I verified
this by reading the introduction and section 2.8 of the current draft.

Even so, comment 36 stands. A reader who is not a statistician needs one
paragraph that separates what the model fixes (the static machinery: the
components, the clocks, the Gompertz means) from what the paper varies (the
seven choices) and from what it evaluates (two estimands in three designs). I
propose that this paragraph open section 2 and that the introduction use the
wording 'building on' (comment 4) for the relation to Hendrickson et al.,
since the paper extends the process and is not a critique of it (STYLE.md).

### 4. Sentences that are unclear without context; intuitive pairing (p. 5, l. 158)

**Comment 5** (p. 5, l. 158).

*Highlighted:*

> an interaction that survives carryover,

*Comment:*

> not clear to me the way it's stated here

**Comment 9** (p. 5, l. 166).

*Comment:*

> This is hard to make sense of without more info; ideally the primary terms
> and concepts here should be common knowledge for the reader base, introduced
> above, or explained in context. Eg, "the first element" - of what? there's
> no context; "the biomarker-response correlation at off-drug visits" - this
> also is underspecified" etc

**Comment 10** (p. 6, l. 175).

*Highlighted:*

> The DGP’s parameter values are not yet so it is a step toward an optimal
> DGP.

*Comment:*

> I don't understand what this means - just that the parameters will change by
> context, or somethign else?

**Comment 11** (p. 6, l. 180).

*Comment:*

> as much as possible, it would be nice to pair technical specifications with
> intuitive explanations throughout at least the intro/discussion, and
> methods/results when feasible

**Comment 12** (p. 6, l. 187).

*Highlighted:*

> elements

*Comment:*

> be clearer what this means in this context?

**Response (Partly addressed).**

Comments 5, 9 and 12 each quote a sentence that names a concept ('an
interaction that survives carryover', 'the first element', 'the
biomarker-response correlation at off-drug visits', 'elements') before the
reader has been given it. The phrase 'survives carryover' is no longer in the
manuscript (grep count 0 against the current report.Rmd), so comment 5 is moot
as worded. The underlying problem is not moot: the current introduction still
uses compressed terms before defining them.

Comment 10 asked what 'the parameter values are not yet [calibrated], so it is
a step toward an optimal DGP' means. The answer is that the values are the
published ones and are not matched to any trial, so a user must replace them.
The phrase 'step toward an optimal DGP' is gone from the current draft (grep
0), and the replacement should say plainly that the values are placeholders
chosen for illustration.

For comment 11 I agree to pair every technical specification in the
introduction, discussion and, where feasible, methods and results with one
plain sentence. The rule for the edit is: no symbol or label appears before a
sentence that says what it means in words.

### 5. The Hybrid design as the primary case; treatments compared (p. 5, l. 164)

**Comment 8** (p. 5, l. 164).

*Highlighted:*

> The Hybrid design is the primary

*Comment:*

> This doesn't make sense as is, unless room to describe family of designs
> just say something about a complex design that incorporates multiple types
> of treatment blocks is used as the primary case, or something

**Comment 15** (p. 7, l. 199).

*Highlighted:*

> drug,

*Comment:*

> would describe as beween 2 or more treatment conditions, then specify that
> here we're only looking at drug vs placebo or no drug

**Response (Partly addressed).**

The sentence 'the Hybrid design is the primary case' is no longer in the
manuscript (grep 0). The December refactor made the paper a general treatment
with three designs, and Hybrid now appears as the worked case (section 5).
Comment 8 is therefore moot as worded. I shall keep the suggestion's content:
describe Hybrid in words as a design with several types of treatment block
before using its name.

Comment 15 is accepted. The text will describe the setting as a comparison
between two or more treatment conditions and then state that this paper treats
drug against placebo or no drug only. That is a scope statement, and it
belongs in the introduction and again in section 7.

### 6. Latent response components and the time-varying component (p. 6, l. 192)

**Comment 13** (p. 6, l. 192).

*Highlighted:*

> and three latent response

*Comment:*

> need to introduce the idea of having latent response components (which isn't
> necessarily typical, right?) and clarify this work builds entirely on this
> structure, right?

**Comment 14** (p. 6, l. 195).

*Highlighted:*

> the drug response.

*Comment:*

> until the idea that we separately model the drug response & what the other 2
> components are I think this statement isn't clear

**Comment 19** (p. 8, l. 234).

*Highlighted:*

> component (TV)

*Comment:*

> esp if keep "TV" would call the time-varying component and note that it
> includes other effects that are a function of time in the trial but not
> treatment condition, e.g. regression to the mean or non-specific effects of
> participating in a clinial trial

**Response (Agreed).**

Comment 13 is correct that a model with latent response components is not the
typical construction, and that the paper builds entirely on it. The current
draft introduces the components $TV$, $PB$ and $BR$ in section 2.1 but never
says that this decomposition is the premise of the work. I shall add a short
paragraph at the start of section 2 that says so, and a sentence in the
introduction. The word 'latent' does not appear in the current draft (grep 0).

Comment 14 follows from the same omission. A statement about 'the drug
response' needs the reader to know that the drug response is modeled
separately from the two other components.

For comment 19 I propose the name 'time-varying component' and a sentence
saying that it carries every effect that depends on time in the trial but not
on the treatment condition, for example regression to the mean and the
non-specific effects of taking part in a trial. NOTATION.md currently calls
$TV$ the 'time-variant natural-history component', and the draft uses 'natural
history' (15 occurrences) and never 'time-varying' (0). The rename is a
decision for the authors (item 6 of the decisions list).

### 7. Prior methods: what they do, what gap this paper fills (p. 7, l. 227)

**Comment 16** (p. 7, l. 227).

*Comment:*

> this comment really interacts with the comment below re: giving a
> non-technical explanation of to what extent these prior methods also answer
> different questions vs the same questions with different methods, ie, flush
> out in plain language the way(s) our approach is different - can be done
> here by clarifying what gap there is in what the previously published
> methods can do, and below by specifying what's differnet about the way we're
> implementing things, maybe?

**Comment 17** (p. 7, l. 227).

*Highlighted:*

> model.

*Comment:*

> Add a summary/concluding sentence re: why our next step is needed

**Comment 20** (p. 8, l. 238).

*Comment:*

> I guess, keep only if we put something at the end of the prior paragraph
> about how this design is different than existing designs

**Comment 21** (p. 8, l. 238).

*Highlighted:*

> also

*Comment:*

> why is it also?

**Comment 22** (p. 8, l. 248).

*Comment:*

> before or after this section would help to add in plain/non-technical
> language: 1) to what extent there are alternative methods to answer hte same
> questions we're asking, pragmatically, and we're just getting there a
> different way, vs whether this is filling a new niche; and 2) either way,
> some explanation of why this way of encoding the interaction (or another
> part of our methods) is expected to be conceptually different in the result
> it produces - or, if there is no such reason to expect this, state that and
> that it is then important to explore whether the results depend on this
> aspect of the process

**Comment 23** (p. 9, l. 265).

*Comment:*

> oh, this gets at some of what I was asking for above; ok to leave things
> here, just include brief comments summarizing what the prior methods DO do
> and can reference below if/as needed

**Response (Agreed).**

These six comments make one request. State in plain language to what extent
the earlier methods answer the same question by other routes and to what
extent this work fills a gap, and state whether the way we encode the
interaction is expected to give a different result. If no difference is
expected, say so, and say that it is then important to check whether the
results depend on it.

The current section 1.1 reviews prior studies and states that, to the best of
our knowledge, no other framework combines mechanism-specific processes,
carryover and the estimand choice (line 65). It does not give the two
plain-language statements asked for in comments 16 and 22. I shall write them
in three places: a closing sentence at the end of 1.1 (comment 17), one
sentence at the start of section 2 on what is different in the implementation
(comments 20, 21 and 22), and a short orienting remark where earlier methods
are described (comment 23). Comment 20 asked to keep a sentence only if the
earlier paragraph says how the design differs; the same condition governs the
edit. Comment 21 ('why is it also?') is a fault of the Nov 18 wording, and I
could not find the sentence in the current draft.

### 8. What the model is: a generator and a package, not three parts (p. 8, l. 229)

**Comment 18** (p. 8, l. 229).

*Highlighted:*

> has three parts.

*Comment:*

> I'm not sure why these would be described as 3 parts of a model? Would it
> make sense to describe it as a model for generating data given a particular
> trial design, and an R package that implements this model (and if we need to
> specify, can mention that this includes a mechanism to specify trial
> design(s), but I think that's implied?)

**Response (Agreed).**

I agree. The framing as three parts of one model is confusing. The proposed
description is better: a model that generates data for a given trial design,
and an R package (gxn1) that implements it, including a way to specify the
design. The current draft no longer says 'has three parts' (grep 0), but
section 2.9 still maps arguments of the package to sections. I shall check
that the introduction describes model and package in the proposed way.

### 9. The 'joint distribution' form: name it, and avoid referring to the Discussion (p. 9, l. 265)

**Comment 24** (p. 9, l. 265).

*Highlighted:*

> the joint distribution is built from the design

*Comment:*

> this statement is not very clear to me

**Comment 25** (p. 9, l. 268).

*Highlighted:*

> that form

*Comment:*

> would the writing be clearer if we name this (ideally something intuitive so
> we can refer to it explicitly)?

**Comment 26** (p. 9, l. 269).

*Highlighted:*

> assumes it.

*Comment:*

> presumably models plural? and, "assumes it" is super AI sounding, would
> reword to something more like are structured for this type of simulated
> data, or something

**Comment 27** (p. 9, l. 270).

*Highlighted:*

> it

*Comment:*

> would be better to have name above to use

**Comment 28** (p. 9, l. 270).

*Highlighted:*

> The simple form stays usable, because model with a random
> participant-by-treatment slope (6,27) is the conditional equivalent of form
> (Discussion).

*Comment:*

> no idea what this means, or why there's the note "Discussion" in parentheses

**Comment 34** (p. 10, l. 301).

*Highlighted:*

> The Discussion that, conditional on the biomarker, the correlation encoding
> reduces to the mean-term form a smaller residual variance. The standard form
> therefore remains available within it.

*Comment:*

> would try to avoid referencing discussion other than if it's important to
> note something will be addressed, would definitely not claim the discussion
> "shows" things

**Response (Partly addressed).**

Comments 24 to 28 concern one passage in the Nov 18 text that described the
joint distribution as 'built from the design', called the standard mixed-model
form 'it' without a name, and then referred to a conditional equivalence 'in
the Discussion'. The passage is not present in the current draft (the key
phrases return 0 matches), so the specific sentences are moot. The general
points stand and I accept them.

First, every form that is compared needs a short, intuitive name, used
consistently. I propose 'covariance form' for encoding the interaction in the
correlation, and 'mean form' for encoding it as a shift in the mean. The older
labels 'mvn' and 'mean_moderation' remain only in code. Second, 'assumes it'
will not return; I shall write that the usual models are structured for this
type of simulated data. Third, comment 34 is accepted without reservation: the
text will not claim that the Discussion 'shows' anything, and will cite the
Discussion only to say that a point is taken up there. The parenthetical
'(Discussion)' in comment 28 is dropped (see item 26).

### 10. Grammar of lists and vague sentences (p. 9, l. 273)

**Comment 29** (p. 9, l. 273).

*Highlighted:*

> How

*Comment:*

> it's not clear what this list is - it's not grammatically a response to the
> header of hte section, so should have a sentence prior that this is a
> response to - eg (if accurate), "this impelmentation strategy produces 3
> distinct characteristics of the model" or such

**Comment 30** (p. 9, l. 285).

*Highlighted:*

> Existence becomes a question with an answer.

*Comment:*

> reword to be less vague

**Response (Partly addressed).**

Comment 29 notes that a list under a section heading was not grammatically an
answer to the heading. The rule for the revision is that a list is always
introduced by a sentence it completes. Comment 30 ('Existence becomes a
question with an answer') quoted a vague sentence that is not in the current
draft (grep 0); I shall still search the current text for statements of that
kind when I do the prose pass.

### 11. A separate methods section for the examples we model (p. 10, l. 289)

**Comment 31** (p. 10, l. 289).

*Highlighted:*

> joint-distribution form,

*Comment:*

> Really not sure but starting to wonder if some of the content below should
> be in methods

**Comment 42** (p. 11, l. 334).

*Comment:*

> maybe consider having a separate section for how we selected the parameters
> to use for comparing outputs, which is distinct from the section (most of
> above) that is discussing the overall machinery and goals etc? That would
> also feel more natural than having a section heading of "The reference drug"
> out of nowhere

**Comment 43** (p. 11, l. 334).

*Comment:*

> now that I've read even further, I think having a clear separate section re:
> both the trial design and the response parameters chosen to test the design
> choices, together, makes sense; still working to keep it clearly deliniated
> from the design choices and underlying machinery parts above

**Comment 59** (p. 29, l. 678).

*Highlighted:*

> Only one PTSD symptom series is available to us. It is the total CAPS score
> in CSP section), and its correlation decays slowly with lag. Matching its 4-
> and 20-week within this DGP’s structure would need 𝜌 of about 0.87 to 0.91
> per week (Additional Because that series is a total score, it constrains the
> component-level 𝜌 without determining

*Comment:*

> would pull out stuff like this back to the methods section specific to the
> choices about the specific situations we're modeling in our comparisons

**Response (Agreed).**

Comments 31, 42, 43 and 59 converge on one structural change. The machinery
and goals (the choices, the components, the estimands) should be separate from
the specific situations used to compare the choices: the trial designs, the
response parameters and the reason for each value. A heading such as 'The
reference drug', which appeared without preparation in the Nov 18 draft, would
then not occur.

The current draft has no heading of that name (grep 0), but it still mixes the
two. The set-up of the examples is spread over sections 2.9, 3 and 5.2. I
propose a new section, placed after the framework and the estimand and before
the failure modes, called 'Settings used to compare the choices'. It would
hold the designs, the Gompertz and correlation parameters, the half-life grid,
and the material that comment 59 asks to pull back from the results. Whether
this section is numbered 4 or sits within section 2 is for the authors
(decision 3).

### 12. The 'feasibility bound': one term, and modeling versus reality (p. 10, l. 293)

**Comment 32** (p. 10, l. 293).

*Highlighted:*

> common block.

*Comment:*

> what does this mean?

**Comment 33** (p. 10, l. 293).

*Highlighted:*

> largest feasible interaction

*Comment:*

> clarify here or earlier whether this is feasability for modeling vs it
> reflects something about actual reality

**Comment 71** (p. 46, l. 978).

*Highlighted:*

> feasibility

*Comment:*

> should we try to use a clear specific consistent term for this concept
> throughout, e.g. modeling feasibility bound?

**Comment 69** (p. 46, l. 967).

*Comment:*

> Can we put an impact statement here to make it clear what this means in
> terms of a) why the results differ (ie how much of the differences it may
> explain) and b) how absolute the cap on how high a correlation you can model
> is?

**Response (Agreed).**

Comment 33 asks whether the largest feasible interaction is a property of the
model or of reality, and comment 71 asks for one consistent term. I agree with
both, and the answer to comment 33 matters. The bound is a property of the
covariance construction: a correlation matrix that is not positive definite
does not describe any population, so it limits what the simulation can
represent. It does not by itself say that a stronger real biomarker effect
cannot exist. Real data can show a stronger association than the model can
carry, and that would signal a different structure (for example a mean shift)
and not an impossible effect.

I propose the term 'modeling feasibility bound' throughout, defined at first
use as the largest biomarker-response correlation for which the construction
yields a valid covariance matrix. The current draft uses 'feasibility bound'
twice and 'largest feasible' twice (grep), so the change is small and can be
done mechanically.

Comment 69 asks for an impact statement under the bound, stating (a) how much
of the difference between processes it may explain and (b) how absolute the
cap is. For (b), the draft already gives values: 0.256 under compound
symmetry, 0.480 under separable correlation with serial correlation 0.7, and
0.340 at 0.9 (section 4.6, in the Hybrid design without carryover). The cap
moves with the construction, so it is not absolute, and the statement should
say so. For (a) I have no number yet. It requires comparing, at matched
settings, the correlation that each process can actually carry (workstream W6
of docs/89).

### 13. Novelty caveat: introduce prior parts where they appear (p. 10, l. 305)

**Comment 35** (p. 10, l. 305).

*Highlighted:*

> not new in its parts.

*Comment:*

> would it be better to include these contextual background points as we
> introduce these parts, to justify them, instead of as a "caveat" to novelty?
> not sure, just a thought

**Response (Agreed).**

This is a good suggestion. A sentence of the form 'this is not new in its
parts' reads as a concession. If each part is introduced where it is first
used, with its source and the reason for including it, the contextual point is
made at the right moment and the novelty claim can be stated once, positively,
as the combination of the parts and the estimand framework. The phrase is no
longer in the draft (grep 0), but the same device is used in section 1.1 and
will be checked.

### 14. A distinct term for the choices that are varied (p. 10, l. 317)

**Comment 37** (p. 10, l. 317).

*Highlighted:*

> one element

*Comment:*

> I think we want to try to come up with a specific term here that's distinct
> from eg the "elements" of the model (BR, PR, TV), etc. Ideally a term that
> describes the specific type of choice elements that we're varying. And we
> want to use this term each time we introduce, specify, refer to them

**Response (Decision needed).**

I agree that 'element' is used for two different things in the Nov 18 draft
(the components $BR$, $PB$ and $TV$, and the objects being varied). The
current draft uses 'choices' for the seven items (introduction and section
2.7) and 'components' for $BR$, $PB$ and $TV$, which already separates the
two. The remaining risk is the word 'element' itself, which still occurs in
section 5.2's table header. I propose 'DGP choice' for the seven and
'component' for the three, applied everywhere and defined once in a boxed
sentence in the introduction. The authors may prefer another term (decision
2).

### 15. The 'Stage' terminology and the structure of the results (p. 11, l. 322)

**Comment 38** (p. 11, l. 322).

*Highlighted:*

> Stage 5

*Comment:*

> wait, did I miss the introduction of a "stage" terminology? What stages are
> we talking about and why are we starting out talking about stage 5? Ah, I
> see the first sentence of this section says "Each stage..." - if we want to
> use this terminology this way I think we want to include a specific
> statement of the type "The results are divided into N stages, each of
> which..."

**Comment 60** (p. 35).

*Highlighted:*

> each

*Comment:*

> just to note this is a lot more elements than I think were described as
> being evaluated above - somehow we should adjust the framing above or
> categorization here to make it coherent

**Comment 62** (p. 37, l. 810).

*Highlighted:*

> the recommended DGP to plan a trial

*Comment:*

> I really like having a section like this; if it's in results, should
> probably include in the planned structure described at the end of hte
> introduction

**Response (Partly addressed).**

There is no 'Stage' terminology in the current draft (grep 0), so comment 38
is moot. The paper now has numbered sections 1 to 7. The principle behind the
comment remains: if results are divided into parts, say how many and why
before the first one. Comment 62 asks that a planning section be listed in the
structure described at the end of the introduction; in the current draft that
role belongs to section 5. I shall check that the closing paragraph of the
introduction lists every numbered section, including section 5 and the
checklist of section 6.

Comment 60 observed that the categorization in the later results contained
more elements than the introduction had announced. I could not locate that
table in the current draft. The remedy is to build the introduction's list
from the final section headings after the restructuring, not before.

### 16. Accuracy versus power; default versus recommended (p. 11, l. 325)

**Comment 39** (p. 11, l. 325).

*Highlighted:*

> An interaction that survives carryover.

*Comment:*

> This seems like it's describing how much we like the answers this DGP gives
> us, not how accurately they represent reality...? Are we mixing those two
> goals (power, which is obviously the goal we want to maximize for our
> analysis methods) vs accuracy (which is maybe more what we want to maximize
> here)?

**Comment 74** (p. 48, l. 1031).

*Highlighted:*

> preferable

*Comment:*

> Continues to occur to me that we want to keep trying to frame things in
> terms of accuracy in predicting real world phenomena not nice modeled
> properties

**Comment 61** (p. 35).

*Highlighted:*

> Default

*Comment:*

> do we want to call it default if it's really the recommendation?

**Response (Agreed).**

These three comments make the most important conceptual point of the set. A
DGP is judged by how accurately it represents the real world, and not by how
much power it gives. A sentence of the form 'an interaction that survives
carryover' judges a DGP by whether it gives an answer we like. Comment 74 asks
us to keep framing everything in terms of accuracy in predicting real
phenomena, not of convenient modeled properties.

I agree, and I think this is a defect of the Nov 18 draft that the refactor
partly removed. Section 4 now frames each choice as a bias of an estimator
against a fixed target, which is an accuracy criterion. I have not checked
every sentence of the current draft against this standard; the word
'preferable' remains once (line count from grep). The revision will test each
use of 'preferable', 'better' and 'recommended' for the criterion behind it.

For comment 61, the words 'default' and 'recommended DGP' do not occur in the
current draft (grep 0 for each), so the labeling problem is moot in the
manuscript. It remains live in the package, where a preset is labeled a
default. The package documentation should state that a default is a
convenience and not a recommendation.

### 17. Wording: 'must remain one'; 'options' in the package (p. 11, l. 326)

**Comment 40** (p. 11, l. 326).

*Highlighted:*

> must remain one.

*Comment:*

> had to read twice, would specify "retain this contrast" or somethign

**Comment 41** (p. 11, l. 333).

*Highlighted:*

> These are options, off by default,

*Comment:*

> maybe when we we refer to things being options be clear that we mean in the
> developed implementation package?

**Response (Partly addressed).**

Comment 40 asked for 'retain this contrast' in place of 'must remain one'. The
phrase is not in the current draft (grep 0). For comment 41 I agree that
'option' needs a referent. The revision will say 'an option of the gxn1
package' where that is meant, and 'a possible choice' where the statement is
about the method.

### 18. The reference drug, half-life lookback, and the prognostic biomarker (p. 11, l. 334)

**Comment 44** (p. 11, l. 334).

*Highlighted:*

> choices are left open by the requirements. For these we use pharmacological
> plausibility for a titrated drug such as prazosin. We say so where it
> decides a stage.

*Comment:*

> 1) it's not clear in the language whether this is talking about the way the
> model is built or the examples we're using to test (I think it's the later,
> but would specify); 2) this phrasing sounds super AI, should reword

**Comment 45** (p. 11, l. 344).

*Highlighted:*

> No symptom-response half-life for prazosin in PTSD has been reported, range
> is an assumption.

*Comment:*

> have to acknowledge the signifiacnce of the lookback period of the outcome
> assessment here, otherwise it's kind of silly

**Comment 46** (p. 12, l. 358).

*Highlighted:*

> biomarker is assumed not to be prognostic.

*Comment:*

> most of this should go in discussion in a limitations/future directions
> section, I think; here can just note somewhere in the introduction and
> methods both this design choice

**Comment 73** (p. 48, l. 1028).

*Highlighted:*

> Its response half-life for prazosin in PTSD is not known.

*Comment:*

> I'm confused whether this sentence is referring to something specific to the
> simulation or something about prazosin in the real world...

**Response (Agreed).**

Comment 44 asks whether the sentence on choices 'left open by the
requirements' concerns the model or the examples used to test it. It concerns
the examples. The sentence is not in the current draft (grep 0 for
'requirements'), but the same ambiguity can recur in section 5.2, so the new
settings section (item 11) will say so explicitly. Comment 44 also calls the
phrasing 'super AI'; I agree that the wording was stiff and I shall rewrite
it.

Comment 45 is correct that a half-life for prazosin cannot be discussed
without the look-back period of the outcome measure. A weekly symptom score
summarizes a window of days to weeks, so the measured response lags the
pharmacology even if the drug acts quickly. The text will state the look-back
window beside every half-life. The same point resolves comment 73: the
sentence that no half-life has been reported is a statement about the real
world, and the draft should separate it from statements about the simulation.

Comment 46 (prognostic biomarker) is accepted. Most of that material belongs
in the limitations and future directions. The introduction and methods each
need one sentence stating that the biomarker is assumed not to be prognostic.
The companion paper on prognostic biomarkers is the place for the rest.

### 19. Correlation with the drug response compared with correlation with the observed response (p. 26)

**Comment 47** (p. 26).

*Comment:*

> as an aside, somewhere in both papers we should address how to think about
> the correlation strength between the biomarker and the BR as compared to
> what that ends up looking like for the overall correlation between biomarker
> and raw treatment response (what we're used to think about in trials)

**Comment 63** (p. 37, l. 811).

*Highlighted:*

> 𝑐 means. 𝑏𝑚

*Comment:*

> ah this addresses what I was asking about above; may also want to include
> some of the clarification I suggested re: correlation with the BR vs with
> the total response, but this is really good too

**Comment 67** (p. 44, l. 946).

*Highlighted:*

> the recommended DGP.

*Comment:*

> I'm not totally sure I understand this section yet but I obviously want to.
> Would it make sense to try to extract a "true" correlation value describing
> the relationship of the biomarker to observed treatment response (so related
> to power but subtracting out variance, I guess) - which would not only be
> the units we're used to thinking in with real data (as noted above), but
> also could let us check whether we're in essence just programming in a lower
> correlation using one DGP versus another? I think the idea is this shouldn't
> explain it (right?) but would it make sense to make that explicit? And as I
> write that - somewhere above there's already descriptionos of the variance I
> think (observed in the simulated observations of actual data points i mean)
> but I'm not sure it's quite in teh same form, could be pulled forward here
> as well to round out trying to let folks wrap their heads around this part?

**Comment 72** (p. 47, l. 1016).

*Highlighted:*

> depends on 𝜎 , which is not estimated. 𝐵𝑅

*Comment:*

> Oh, I see, this is related to what I keep asking for above....

**Response (Agreed).**

Four comments ask for the same thing, and it is the most useful technical
addition in the set. The parameter $c_{bm}$ is the correlation between the
biomarker and the latent drug-response component $BR$. Trial investigators
think in terms of the correlation between the biomarker and the observed
treatment response, which includes the variance of the other components and of
measurement. The two differ, and the paper should give the translation.

From the construction as described, the covariance of the biomarker with the
observed response at an on-drug visit is $c_{bm}\sigma_{bm} \sigma_{BR}$ if
the biomarker is correlated only with $BR$. Dividing by $\sigma_{bm}$ and the
standard deviation of the observed response gives an observed-scale
correlation that is smaller than $c_{bm}$ by the ratio of $\sigma_{BR}$ to the
standard deviation of the observed response. This is inferred from the
definition and has not been checked numerically against the builder. I propose
to compute it from the built covariance matrix for every cell reported, and to
give it a name, for example 'observed-response correlation'.

This also answers comment 67. If two DGPs are compared at the same $c_{bm}$
but carry different variances, they imply different observed-response
correlations, and the difference in power could come from that alone. Making
the observed-response correlation explicit lets the reader check whether one
DGP simply programs in a weaker association. My expectation is that the effect
of the correlation rule is not explained by this scaling, but I have not
tested it, and the comparison at matched observed-response correlation is what
would show it (W6 of docs/89). Comment 72 notes that dependence on
$\sigma_{BR}$, which is not estimated, is the same issue. The variance
information that comment 67 saw earlier in the text can be moved forward to
this point.

### 20. Example sample sizes, power range, and a fair comparator (p. 26)

**Comment 48** (p. 26).

*Highlighted:*

> Power

*Comment:*

> should adjust example Ns to have more useful range of calculated power, and
> give some intuitive contextual info about how strong of a biomarker
> correlation we're talking about here

**Comment 49** (p. 26).

*Highlighted:*

> 𝑏𝑚 Gray cells (n/e): the open-label design, in which every visit is on and
> the interaction is not estimable under A4.

*Comment:*

> not really the most important place for this comment, but, should we have an
> adapted "fair comparator" here? we want it in our comparisons (in the other
> paper if not this one)

**Comment 50** (p. 27, l. 633).

*Highlighted:*

> 70,

*Comment:*

> here also adjust to get a range that crosses .9 for at least a cell or two

**Response (Agreed).**

Comment 48 asks for example sample sizes that give a more useful range of
power, together with intuitive context on how strong a correlation of the
stated size is. Comment 50 asks for a grid that crosses 0.9 in at least a cell
or two. Both requests are reasonable. I have not checked whether the
closed-form power grid of the current draft crosses 0.9 [verify]. The
observed-response correlation of item 19 supplies the context requested in
comment 48.

**Question for the reviewer.** Comment 49 asks for an adapted 'fair
comparator' and adds 'in the other paper if not this one'. The highlight is
the note on the gray open-label cells, and the comment does not say what the
comparator is. I do not know what is intended, and I have not chosen between
the readings I can think of (a parallel-group trial of the same total size, or
a measure of what the open-label design loses because the interaction is not
estimable). The question to ask is: which comparator do you mean, and does it
belong in paper 01 or paper 02? No comparator will be added until the reviewer
answers.

### 21. Why short half-lives, and the grid of half-lives (p. 27, l. 636)

**Comment 51** (p. 27, l. 636).

*Highlighted:*

> We note two limitations of the choice here. First, at the pharmacological
> half-lives of 0.2 week the on/off correlation difference is within 0.01 of
> 1. The decaying rule therefore the no-carryover result.

*Comment:*

> is this because we're sticking with low half lives because our N are too low
> for what's actually needed for this situation, or is this because of some
> charateristics of the DGP itself (what's implied here), which could include
> that we picked a suggestion based on the fact it maximizes preserved power
> with carryover rather than, say, accuracy compared to the reality of what
> we're modeling?

**Comment 77** (p. 50, l. 1072).

*Highlighted:*

> At pharmacological half-lives the recommended DGP shows no carryover effect.

*Comment:*

> As mentioned elsewhere, a) the half life of prazosin IS short enough that we
> wouldn't expect meaningful carryover with week-apart timepoints if those
> timepoints are truly point in time, but b) most of the 'carryover' in this
> case is really related to the inability of people or our assessments to
> measure point in time symptoms - ie, if you have nightmares on average 3
> times a week, you can't give a today-vs-yesterday assessment, you're really
> smearing out over the last ~2 weeks when you try to describe the change. The
> crazy-short half-lives given in the last pub were really picked because
> otherwise power went to zero almost immediately and you couldn't even see a
> dose-response type effect as it did so, not because they legit made sense.
> So we should just expand the tested half-lives to more legitimate numbers
> (e.g. .5, 1, 2) even if we continue to include the shorter ones to allow the
> contrast, I think, and not describe it as a failure or even feature of the
> model?

**Response (Agreed).**

Comment 77 gives an account that I had not stated in the draft, and I accept
it. A half-life of 0.1 to 0.2 week in the earlier publication was chosen
because longer values reduced power to nearly zero, and not because the values
were pharmacologically realistic. In addition, the look-back window of a
symptom assessment smears the response over about two weeks. The text should
therefore not call the absence of carryover at short half-lives a failure or a
feature of the model.

The current section 5.1 takes 0.1 to 0.2 week as the plausible range for
prazosin and labels longer values up to 2 weeks as behavioral scenarios (line
505). That conflicts with comment 77. The proposed change is to present the
grid {0, 0.2, 0.5, 1, 2} weeks (the project policy grid in CLAUDE.md) as the
range of interest, to retain the short values only for contrast with the
earlier work, and to describe longer values as reflecting the measurement
window as well as pharmacology.

Comment 51 asked whether the choice reflects the sample sizes or a property of
the DGP. From the account in comment 77, it reflects a choice made in the
earlier work to preserve power. This is stated here as inferred from the
collaborator's comment; I did not check the original publication.

### 22. The asymmetric correlation rule and the double decay (p. 27, l. 640)

**Comment 52** (p. 27, l. 640).

*Highlighted:*

> Second, the decaying rule is asymmetric. Off drug the moderation fades with
> the drug On drug it is the full 𝑐 𝜎 𝜎 𝑏 𝑏 at every visit. 𝑏𝑚 𝐵𝑅 𝑖

*Comment:*

> is it fair to say it this way? this makes it sound like the full max effect
> of the drug kicks in immediately, when actually there's a gradual building
> built into our BR, right? So we're saying there's a double disontinuation
> curve ( the not exact mirror but match of the on effect, which is really the
> shape of the carryover decay itself, plus the decay in the correlation?),
> versus the single on-effect curve? Also, if it's a limitation that the
> vanishing BR can't be correlated at as high a correlation with the biomarker
> why doesn't this apply to the early points as the drug is just starting to
> have an effect and BR is still really small, also, actually? I still worry
> I'm fundamentally misunderstanding this point...

**Comment 53** (p. 27, l. 641).

*Highlighted:*

> This includes the first weeks of titration, when mean is a small fraction of
> its maximum.

*Comment:*

> ah you do next sentence clarify part of what I was just saying, so that's
> fine; can disregard part of the prior comment

**Comment 78** (p. 50, l. 1076).

*Highlighted:*

> Full moderation during the first weeks on drug is a modeling choice, not a
> consequence of the pharmacology.

*Comment:*

> I know we talked about this last week but I'm not understanding it reading
> this sentence and can't recall how it made sense when we were talking...! I
> think maybe this looks like it's talking about just the first weeks of the
> first time on drug vs later times on drug, but I think what we talked about
> was all on-drug periods the correlation kicks in fully immediately vs fades
> as you get further from drug...?

**Response (Decision needed).**

These three comments ask for a correct description of what the decaying
correlation rule does, and they show that the Nov 18 sentence was easy to
misread. I think the collaborator has read the rule correctly in comment 78:
during all on-drug periods the correlation applies at full strength
immediately, and off drug it fades with time since discontinuation. The
sentence on 'the first weeks on drug' described a consequence of this (the
mean of $BR$ is small during titration, yet the correlation is already at full
strength) and was misleading as a statement of the rule itself. This is
inferred from the quoted text and from the description in CLAUDE.md ('graded
coupling'); I have not re-derived it.

Comment 52 raises two points. First, is there a double discontinuation curve,
the decay of the mean (carryover) and the decay of the correlation? As
described, yes: the mean of $BR$ decays through the carryover rule, and the
correlation decays through a separate factor $\exp(-\lambda\, t_{sd})$.
Second, if a vanishing $BR$ cannot be strongly correlated with the biomarker,
why does the same logic not apply early, when $BR$ is still small? This is a
fair challenge and I do not have a settled answer. The correlation is a
property of the standardized components, so a small mean does not limit it,
and the same would hold off drug; the reason for fading is a modeling choice
about exposure, not a mathematical necessity. Whether that choice is
defensible is a question for the authors (decision 5). The revision will
present the rule as a choice, give the reason for it, and use a figure of the
two curves together.

Comment 53 withdraws part of comment 52 and needs no response.

### 23. 'The sensitivity model' and references to companion papers in the results (p. 27, l. 644)

**Comment 54** (p. 27, l. 644).

*Highlighted:*

> The sensitivity model of the is the form that addresses it.

*Comment:*

> ?

**Comment 55** (p. 27, l. 645).

*Highlighted:*

> the mixed-model power of DGP at half-lives of 0.5 to 2 weeks

*Comment:*

> what does the mixed-model part mean, it's not just having plugged in longer
> half lives, right? Would not refer to companion papers/future directions in
> the results, save for discussion

**Response (Agreed).**

Comment 54 questioned a sentence that said the sensitivity model of the
companion paper addresses the limitation. Comment 55 asked what 'mixed-model
power' means there and whether it just means longer half-lives, and advised
against citing companion papers or future directions in the results. I agree
with the advice. Neither phrase is in the current draft (grep 0). The revision
will keep results free of forward references and will place them in the
Discussion.

### 24. Recursive and anchored carryover; restarting the onset curve (p. 28, l. 653)

**Comment 56** (p. 28, l. 653).

*Highlighted:*

> The stated half-life then understates how fast the mean

*Comment:*

> could this difference in structure just be mimiced by scaling the half-life
> value somehow,or does it actually change the shape in a way different than
> changing the half-life value? If the former, maybe doesn't seen to be
> discussed at such length, can just be noted how we're doing it?

**Comment 57** (p. 28, l. 671).

*Highlighted:*

> Time restarts at zero at re-exposure. For prazosin this matches re-titration
> after an interruption. choice rests on pharmacological plausibility, as a
> judgment. For drugs without titration the should instead rebuild from its
> residual level. That is an option, not the default. The consequence of
> either choice is at most 0.006 in power.

*Comment:*

> 1) this seems like a different conceptual point than the first half of this
> paragraph...? 2) I think we're maybe mixing two concepts here as well,
> although I'm not sure I'm following fully - one is whether there's residual
> 'response' from the last on drug period that's still left when you start the
> next on-drug portion (probably always the 'right' option just sometimes it
> doesn't matter because the design+half life means it's vanishingly small);
> the other is whether you're restarting the gradual onset curve, which is a
> very different question, and is drug specific, but presumably is often the
> case both if you're titrating up or if there's a delay in efficacy due to
> the mechanism (eg if we're right that SSRI effects are mostly due to a
> homeostatic change made in response to the increased 5HT levels that kicks
> in on the time scale of weeks, etc)

**Response (Decision needed).**

Comment 56 asks whether the difference between the two carryover forms is only
a rescaling of the half-life. I do not know. The anchored form decays from the
last on-drug mean, and the recursive form compounds the decay at each visit
(CLAUDE.md, docs/53). Whether one is a rescaled version of the other for a
given set of visit times is a question that can be answered by fitting a
half-life to the curve of the other form over the visits of a design. If the
fit is close, the long discussion is not needed and a single note will do. If
it is not, the shape differs and the discussion stays. I propose to run that
check (W5 of docs/89) before deciding.

Comment 57 is correct that two concepts are being conflated. The first is
residual response from the previous on-drug period that remains when the next
one starts; the second is whether the gradual onset curve restarts. They are
different questions. The first is a question about carryover and is usually
handled without difficulty, even if it is negligible when the half-life is
short. The second is drug specific and would be expected under titration or
under a delayed mechanism such as the weeks-long homeostatic adaptation cited
for serotonergic drugs. The revision will separate them and say so at the
start of the paragraph. The claim in the Nov 18 text that the choice changes
power by at most 0.006 comes from the earlier analysis and has not been
re-verified here. The current draft keeps a statement on restarts at zero
(line 99).

### 25. Figure legends (p. 29, l. 676)

**Comment 58** (p. 29, l. 676).

*Comment:*

> I think we want to increase the information in the figure legends, so that
> more context is given re: the point/interpretation of what's being shown;
> want someone to be able to read the introduction/background then skip to
> reading figure by figure and be able to follow the story

**Response (Agreed).**

I agree. A reader should be able to read the introduction and then read the
figures in order and follow the argument. The current draft has five figures
with captions (fig.cap in report.Rmd). Each caption will be extended to state
what is shown, why it matters, and how to read it, in two or three sentences.
This can be done independently of the other changes and is part of W7 of
docs/89.

### 26. The notation '(Discussion)' and similar cross-references (p. 37, l. 812)

**Comment 64** (p. 37, l. 812).

*Highlighted:*

> (Discussion).

*Comment:*

> this notation still seems odd to me, is this somethign stats-journals
> specific that I'm just not used to?

**Response (Agreed).**

This is not a convention of statistics journals. It is an artifact of the
cross-reference style in the draft, and it is odd. I shall remove
parenthetical cross-references of this form and use a sentence ('we return to
this in section 7.3') only when a pointer helps the reader.

### 27. Prazosin and the CSP 563 reanalysis: include only what makes a general point (p. 37, l. 822)

**Comment 65** (p. 37, l. 822).

*Highlighted:*

> association did not replicate in our reanalysis of CSP 563

*Comment:*

> would make sure only including discusisons of prazosin specifically if it
> makes a point relevant to general readers about the methods stuff?

**Comment 79** (p. 50, l. 1078).

*Highlighted:*

> Parameter values are not estimated. The Gompertz parameters, correlations
> and 𝜎 𝐵𝑅 are default values or chosen values. A reanalysis of CSP 563
> estimates the total-score variance and correlation. Both differ from the
> DGP’s. It cannot identify the component split, the expectancy weight or the
> half-life. The motivating blood-pressure association did not replicate
> there.

*Comment:*

> I'm not understanding this point either. It seems like it's saying multiple
> things in one bullet point and I'm not sure how they relate. Any time we
> bring up the specific example it seems like we should be doing so because it
> makes a general point, not just because we're invested in the example? And,
> I'm unclear whether we're saying the total-score variance and correlation
> are different from the CSP bc it's some error in the way the model creates
> data (but we didn't even have the CSP data when we picked the paraemters the
> first time, I was working from the active duty soldiers study data I think,
> which was v different) or because we just picked them wrong and it's
> inserting a musing about why the CSP data looks different than what we
> modeled. For the "cannot identify the component split, the expectancy weight
> or the half-life" I think these are actually really relevant points that
> almost make more sense as future directions - ie, once you have DGPs you
> understand and can work with, testing strategies for extracting these types
> of parameters (which actually matter a lot in and of themselves, one thing I
> hope to do is eventually have strategies to try to calculate the effect of
> expectancy directly). We've done that in a way with the analysis strategy
> that estimates half life, right? It's not a property of the DGP whether it
> can estimate the parameters - it's that prior DGPs may have included more
> observable (but perhaps less meaningful in terms of actually understanding
> mechanism) parameters, and this DGP is tryign to work in "real" units of
> underlying mechanism but it means that if you want to extract parameters you
> need more complex analytic methods that have only partially been implemented
> at this point, and which are likely to tell you important things about how
> large a population you need with what trial design (likely: large, and
> complex).

**Response (Agreed).**

The collaborator's rule is sound: a specific example belongs only if it makes
a point that a general reader needs. The current draft mentions prazosin once
(line 505) and does not mention CSP 563 at all (grep 0). The CSP reanalysis is
in supplement S1. Comment 65 is therefore moot for the main text.

Comment 79 raises several points about a limitation that no longer appears in
the draft. I respond to the substance, because it bears on how the revised
limitations are written.

First, the statement that total-score variance and correlation differ from the
DGP's values was not a claim of an error in the data generation. It was an
observation that real data from one series differ from the chosen parameters.
The comment records that the parameters were chosen from a different study
(active-duty soldiers) before the CSP data were available. That history should
be stated if the comparison is kept at all; otherwise it reads as an apology.

Second, I agree with the comment that identifying the component split, the
expectancy weight and the half-life is not a property of the DGP. It is a
property of the analysis methods needed to estimate parameters in units of the
underlying mechanism. Those methods are more complex and are only partly
implemented, and the estimated parameters would show how large and how complex
a trial must be. This belongs under future directions, not limitations. The
half-life estimation in the analysis ladder (A4) is a partial step in that
direction.

Third, the blood-pressure association that did not replicate is a statement
about one example, and it should be dropped from the limitations unless it
makes a general point.

### 28. Framing of the comparison with the earlier publication (p. 41, l. 879)

**Comment 66** (p. 41, l. 879).

*Comment:*

> I initially thought maybe this should be supplementary but actually it seems
> like the points here are important not because of the prior pub per se but
> because it makes it clear the implications of these details, which matters
> generally for realizing how critical these technical decisions are for
> getting answers that are actually useful (the point) - we should frame the
> section that way

**Response (Agreed).**

I agree with the reframing. The section on the earlier code matters not for
the prior publication but because it shows how much the technical details of a
DGP matter for obtaining answers that are useful. The current draft places
this material in sections 2.8 and 4 (the original code as one setting of the
choices, and the counts of repaired matrices). I shall write the opening of
the section in terms of the general point (technical details decide whether
the simulation answers the question) and use the earlier code as the evidence.

### 29. Reminder of repaired matrices; take-home paragraph; modeling versus reality (p. 44, l. 956)

**Comment 68** (p. 44, l. 956).

*Comment:*

> Dont' recall exactly but imagine this section needs some reminding of what
> it's talking about in terms of repaired matricies, even just a sentence

**Comment 70** (p. 46, l. 968).

*Comment:*

> should start with at least a brief paragraph of take-home points of results
> above before moving to the rest of the meat of the discussion

**Comment 81** (p. 51, l. 1107).

*Highlighted:*

> a matrix outside the bound should be refused rather than repaired.

*Comment:*

> here or above should have some statement re: how this limitation relates to
> details of how we're implementing things vs something about the actual
> underlying reality we're modeling

**Response (Agreed).**

Comment 68 is accepted: the section needs one sentence at its start on what a
repaired matrix is. Section 4.6 of the current draft states what the original
code does (it repairs and proceeds) but a reader who arrives at the discussion
needs the reminder there too.

Comment 70 is accepted. The discussion will begin with a short paragraph of
take-home points drawn from the results. Section 7.1 of the current draft
summarizes the results in three statements, so most of this is present; I have
not checked that it is the first paragraph of the discussion or that its
wording is plain enough [verify].

Comment 81 asks that the limitation that a matrix outside the bound should be
refused, not repaired, be stated as a property of the implementation and not
of reality. I agree. The refusal rule is a policy of the software (CLAUDE.md,
2026-10-26: refusal is the default). The real-world content is the question of
whether a stronger association can exist that the construction cannot carry,
as in item 12.

### 30. Labels that require the reader to look back (p. 48, l. 1035)

**Comment 75** (p. 48, l. 1035).

*Highlighted:*

> requirements 1 and 2

*Comment:*

> comment on readability: here / elsewhere I think the text tends to define
> numbering systems or other types of conceptual referencing (eg analysis
> rungs, etc) and then refer to them only by label in ways that make it hard
> to track without constantly trying to flip back and find the defintions -
> which weren't always clearly identified as critical definitions at the time.
> Would be better to have many of these - eg here - just acutally give the
> concepts again rather than just the label like this, and when we do need to
> have a reference system because something is used frequently and/or is too
> hard to explain every time, have a clearly thought through identifiable name
> we're giving it and make it obvious when the term is introduced that this is
> something that's being defined for later use

**Response (Agreed).**

This is a readability finding that applies to the whole paper. The draft
defines numbered or lettered systems (the seven choices, the analyses A0 to
A4, the section numbers of the failure modes) and then refers to them only by
label. The terms 'requirements 1 and 2' of comment 75 are no longer in the
draft (grep 0), but the analyses A0 to A4 and the sections 4.2 to 4.7 are used
in the same way.

The revision will follow the rule that the collaborator states. When a label
is used once or twice, I shall restate the concept in words. When a label is
used often, I shall give it an identifiable name, mark the sentence that
defines it, and add a single table of defined terms that the reader can
consult. The glossary of the Nov 18 draft was removed in December; a short
defined-terms table would take its place.

### 31. Limitations as paragraphs; what belongs in future directions (p. 49, l. 1058)

**Comment 76** (p. 49, l. 1058).

*Comment:*

> I've never seen limitations written as bullet points before - probably nice
> for the LLM written draft but we should by hand rewrite in paragraph
> presumably? Unless this is more standard for stats pubs?

**Comment 80** (p. 50, l. 1090).

*Highlighted:*

> The correlation encoding is not compared with the alternative. The random-
> coeﬀicient form of the Discussion has no feasibility bound and no off-drug
> drug-response noise. We have not compared the two at a matched implied
> slope.

*Comment:*

> 1) this also sounds like future directions not limitations; 2) I'm a little
> confused about how this alternative fits into the existing literature

**Response (Agreed).**

Comment 76 notes that limitations were written as bullet points. Section 7.3
of the current draft is still a numbered list of 10 items, so the comment
applies without change. Statistics journals do print limitations as lists on
occasion, but I have not checked the target journal's practice [verify], and a
paragraph is the safer form. I shall rewrite it by hand as connected
paragraphs, grouped by what each limitation constrains.

Comment 80 has two parts. The first, that the missing comparison with the
random-coefficient form is a future direction, is accepted. The second asks
how the alternative fits into the literature. The random-coefficient (random
participant-by-treatment slope) mixed model is the conventional way to
represent heterogeneity of treatment effect in N-of-1 and crossover analyses.
In the data-generating role, it encodes an interaction as a slope that varies
by person. I recall this literature but did not retrieve citations for this
document [verify]. The revision will add two or three sentences placing the
alternative in that literature and will move the comparison at a matched
implied slope to future directions.

## Decisions for the authors


1. Does the paper keep the Nov 18 framing in any form, or is the December
   general treatment the base for the response? This document assumes the
   December text.
2. Name for the seven varied items: 'DGP choice' (chosen 2026-12-06, because
   'design' means the trial schedule in gxn1) (item 14).
3. Whether the settings used for comparisons form a new numbered section or a
   subsection of section 2 (item 11).
4. Comment 49 (fair comparator) is a question for the reviewer: which
   comparator is meant, and in which paper (item 20). It is not a decision for
   the authors until the reviewer answers.
5. Whether the full-strength on-drug correlation with fading off drug is
   defended as a modeling choice and on what grounds (item 22).
6. Whether to rename $TV$ the 'time-varying component' in the paper and in
   NOTATION.md (item 6).
7. Whether the half-life grid {0, 0.2, 0.5, 1, 2} weeks replaces 0.1 to 0.2 as
   the range of interest (item 21).

## What was changed

When this document was written, nothing in the manuscript, code or data had
changed. The manuscript has changed since, in the four commits named under
"Manuscript status (2026-12-09)". The per-item status is in that section.

## What was not made or not addressed


- No computation was run to answer any technical comment. The
  observed-response correlation (item 19), the half-life rescaling of the
  recursive form (item 24) and the power grid crossing 0.9 (item 20) are
  proposals that need checks.
- The sentences of the November 18 draft were compared with the current draft
  by text search. A phrase that is absent may have been rewritten, not removed,
  and the problem may persist.
- No literature was retrieved for item 31. Citations are marked [verify].
- The journal's practice on limitations and on the placement of methods was
  not checked [verify].

## What this document does not cover

It does not respond to the line edits that the same annotator may have made on
other drafts. It does not assess whether the December rewrite is itself
acceptable to the collaborator, and it does not cover papers 02 or 11.
