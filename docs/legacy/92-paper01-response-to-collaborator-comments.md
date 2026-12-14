---
geometry: left=0.5in,right=1in,top=1in,bottom=1in
---

# Paper 01: response to the collaborator's comments on the November 18 draft
*2026-12-09 12:55 PST*

**Author.** pmsimstats team

**To the collaborator.** Thank you for the careful annotations on the November
18 draft of paper 01. There were 81 comments (75 highlights and 6 text notes).
This document gives each comment as you wrote it, with the garbled
mathematical symbols that the PDF text layer produced, and then our response.
We grouped the comments into 31 items by topic.

**How the paper changed.** Between December 3 and 8 we rewrote the paper as a
general treatment of simulation studies for crossover designs with carryover.
The 'Stage' structure, the 'recommended DGP', the glossary and the bulleted
limitations are gone. Many of the sentences you highlighted therefore no
longer exist. Where a sentence is gone, we say so and respond to the point
behind it. Section numbers in our responses refer to the revised manuscript.

**Status.** *Changed*: the change is in the revised manuscript. *Partly
changed*: part of it is in, and we say what remains. *Decided; tables in preparation*: we
have decided on a change and tested its effect, and the tables are not yet
recomputed. *Question for you*: we need an answer before we act.

**What remains.** Items 18, 20 and 22 are open. Item 18 asks whether the
look-back window should be repeated beside the tables. Item 20 needs your
answer on the comparator. For item 22 we have decided on the rule and have
not yet recomputed the tables and figures that depend on it.

## Summary

| Item | Comments | Topic | Status |
|--|--|--------------------|--|
| 1 | 1 | Signposting throughout | Changed |
| 2 | 2, 6, 7 | Framing of the opening and the statement of purpose | Changed |
| 3 | 3, 4, 36 | 'Start from', 'building on', and the wrapper story | Changed |
| 4 | 5, 9, 10, 11, 12 | Sentences that are unclear without context; intuitive pairing | Changed |
| 5 | 8, 15 | The Hybrid design as the primary case; treatments compared | Changed |
| 6 | 13, 14, 19 | Latent response components and the time-varying component | Changed |
| 7 | 16, 17, 20, 21, 22, 23 | Prior methods: what they do, what gap this paper fills | Changed |
| 8 | 18 | What the model is: a generator and a package, not three parts | Changed |
| 9 | 24, 25, 26, 27, 28, 34 | The 'joint distribution' form: name it, and avoid referring to the Discussion | Changed |
| 10 | 29, 30 | Grammar of lists and vague sentences | Changed |
| 11 | 31, 42, 43, 59 | A separate methods section for the examples we model | Changed |
| 12 | 32, 33, 71, 69 | The 'feasibility bound': one term, and modeling versus reality | Changed |
| 13 | 35 | Novelty caveat: introduce prior parts where they appear | Changed |
| 14 | 37 | A distinct term for the choices that are varied | Changed |
| 15 | 38, 60, 62 | The 'Stage' terminology and the structure of the results | Changed |
| 16 | 39, 74, 61 | Accuracy versus power; default versus recommended | Changed |
| 17 | 40, 41 | Wording: 'must remain one'; 'options' in the package | Changed |
| 18 | 44, 45, 46, 73 | The reference drug, half-life lookback, and the prognostic biomarker | Partly changed |
| 19 | 47, 63, 67, 72 | Correlation with the drug response compared with correlation with the observed response | Changed |
| 20 | 48, 49, 50 | Example sample sizes, power range, and a fair comparator | Question for you |
| 21 | 51, 77 | Why short half-lives, and the grid of half-lives | Changed |
| 22 | 52, 53, 78 | The asymmetric correlation rule and the double decay | Decided; tables in preparation |
| 23 | 54, 55 | 'The sensitivity model' and references to companion papers in the results | Changed |
| 24 | 56, 57 | Recursive and anchored carryover; restarting the onset curve | Changed |
| 25 | 58 | Figure legends | Changed |
| 26 | 64 | The notation '(Discussion)' and similar cross-references | Changed |
| 27 | 65, 79 | Prazosin and the CSP 563 reanalysis: include only what makes a general point | Changed |
| 28 | 66 | Framing of the comparison with the earlier publication | Changed |
| 29 | 68, 70, 81 | Reminder of repaired matrices; take-home paragraph; modeling versus reality | Changed |
| 30 | 75 | Labels that require the reader to look back | Changed |
| 31 | 76, 80 | Limitations as paragraphs; what belongs in future directions | Changed |

Counts: Changed 28; Partly changed 1; Decided, tables in preparation 1; Question for you 1.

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

**Response.**

We agree. Many paragraphs opened with a result and closed on a technical
detail. We made two passes. The first gave each section an orienting opening
sentence and closed the technical paragraphs with a sentence in plain terms.
It covered the framework, the estimand, the failure modes and the worked
illustration. The second read the longest technical sections in full (2.5,
3.4, 3.7, 5.2 and 5.5) and added a plain sentence where a paragraph still
ended on a formula. We did not add a sentence to every paragraph, and we left
those that already end on their conclusion. If a paragraph still ends on a
detail, please point to it and we will add the sentence.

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

**Response.**

We adopted the suggested framing. The Introduction now opens with three
points. A predictive biomarker is validated by a different trial and a
different analysis from those of a drug effect. The designs suited to a
biomarker are usually more complex. Comparing them needs simulation, and the
answer depends on how well the data-generating process (DGP) represents the
trial. The purpose sentence follows: the paper asks which DGP choices change
what a simulation shows, so that investigators can state and defend them. A
general sentence of approach comes before the particulars (Section 1).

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

**Response.**

The paper now says that it builds on the structure of the original DGP because
that structure separates mechanisms that a crossover design confounds. It says
that the paper extends the process and does not criticize it. The Introduction
separates what the paper varies (seven DGP choices) from what it evaluates
(two estimands in three designs). The opening of Section 2 states the premise
that the response is a sum of latent components. That premise is the fixed
machinery on which the choices act.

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

**Response.**

The sentences in comments 5 and 10 are no longer in the manuscript. We agree
with the point behind them: the Introduction used compressed terms before
defining them. The Introduction and Section 8.3 now say plainly that the
parameter values are those of Hendrickson et al. and are not calibrated to a
trial. For comment 11 we paired each technical specification with one plain
sentence. A sentence in words now follows the algebra in Sections 2.3, 2.4,
2.5 and 3.7. The rule for the edit was that no symbol or label appears before
a sentence that says what it means in words.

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

**Response.**

The sentence that the Hybrid design is the primary case is no longer in the
paper. Where the Hybrid design is first named in the Introduction, we now say
what it is: every path starts on drug, so every off-drug visit follows an
exposure. For comment 15, the Introduction states that the paper compares a
drug with placebo or with no drug, and not other pairs of treatments. The
Discussion does not repeat this scope.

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

**Response.**

You are right that latent response components are not the usual construction
and that the paper depends on them. Section 2 opens with a paragraph that says
so. It defines the drug-response component (BR), the placebo-response
component (PB) and the time-varying component (TV), and states that every
result depends on this decomposition. For comment 19 we use the name
'time-varying component' and define it as the part of the response that
depends on time in the trial and not on the treatment, such as regression to
the mean. The phrase 'natural history' now occurs once, in the description of
other authors' simulators.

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

**Response.**

We added a plain statement of the gap at the end of the review of earlier
studies (Section 1). The earlier studies report what they found. They do not
report how much of it came from the process they wrote. Their conclusions
differ, and the reports rarely give enough detail to separate the effect of
the specification from the effect of the analysis. The three requests in
comments 16, 22 and 23 are addressed in that paragraph and in Section 1.1.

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

**Response.**

We adopted the proposed description. The Introduction now says that the
builder is the generator of an R package, gxn1, and that each DGP choice is
one of its arguments. Section 2.9 maps each argument of the package to the
section of the paper that defines it.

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

**Response.**

The passages in comments 24 to 28 are no longer in the paper, and we accept
the general points. The two encodings of the interaction have consistent short
names, the correlation encoding and the mean-shift encoding. The labels used
in the code remain only in the code. The usual mixed-model structure is now
named the regression form in Section 3.6, and the paper says how each encoding
relates to it. The text no longer says that the Discussion shows anything. It
cites the Discussion only to say that a point is taken up there (comment 34).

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

**Response.**

We follow the rule in comment 29: a list is always introduced by a sentence
that it completes. The manuscript has no bulleted or numbered lists. The
limitations, which were a numbered list, are now paragraphs (item 31). The
sentence in comment 30 is no longer in the paper, and we searched the whole
text for statements of that kind and found none.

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

**Response.**

We separated the machinery from the settings. Section 4, 'Settings used to
compare the DGP choices', follows the framework and the estimand. It holds the
three designs, the response and baseline parameters with their sources, the
half-lives, the sample size and the number of replicates. The reasons for some
parameter values are brief. We can expand them if you wish.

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

**Response.**

We use one term, 'modeling feasibility bound', and define it at first use
(Section 2.5) as the largest correlation between the biomarker and the drug
response for which the construction yields a valid covariance matrix. The text
states that the bound belongs to the construction and not to the world. A
matrix that is not positive definite describes no population. Real data may
show a stronger association than the construction can carry, and that would
indicate a different structure, such as a mean shift. The paper gives the
values of the bound (0.256 under compound symmetry, 0.480 under separable
correlation at 0.7) and says that it moves with the construction.

For comment 69(a) we asked how much of the difference in power between the
rules the bound explains. At $c_{bm} = 0.25$ every rule and both correlation
structures gave a valid matrix, so the bound does not explain the differences.
Section 5.2 reports the comparison at the same observed-response correlation
(item 19).

### 13. Novelty caveat: introduce prior parts where they appear (p. 10, l. 305)

**Comment 35** (p. 10, l. 305).

*Highlighted:*

> not new in its parts.

*Comment:*

> would it be better to include these contextual background points as we
> introduce these parts, to justify them, instead of as a "caveat" to novelty?
> not sure, just a thought

**Response.**

We agree that a sentence conceding that the parts are not new reads as an
apology. The Introduction now introduces each prior part where it first
appears, with its source and the reason for including it. The division of a
response into components, for example, is introduced with its sources in
pharmacometric simulation and in the classical crossover models. The
contribution is stated once, positively, as the combination of the parts and
the estimand framework.

### 14. A distinct term for the choices that are varied (p. 10, l. 317)

**Comment 37** (p. 10, l. 317).

*Highlighted:*

> one element

*Comment:*

> I think we want to try to come up with a specific term here that's distinct
> from eg the "elements" of the model (BR, PR, TV), etc. Ideally a term that
> describes the specific type of choice elements that we're varying. And we
> want to use this term each time we introduce, specify, refer to them

**Response.**

We adopted 'DGP choice' for the seven decisions made in writing a process and
'component' for the three parts of the simulated response. The Introduction
defines both once and gives a plain sentence for each. A DGP choice is
something the investigator decides. A component is something the simulation
produces.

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

**Response.**

The 'Stage' terminology is no longer in the paper. The closing paragraph of
the Introduction now lists every numbered section from 2 to 8, including the
settings, the worked illustration and the reporting checklist.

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

**Response.**

We agree that a DGP is judged by how well it represents the real world and not
by the power it gives. Section 8.2 now says so, and adds that a choice that
raises power but misrepresents carryover is not an improvement. Section 5
frames each choice as the bias of an estimator against a fixed target. The
words 'default' and 'recommended DGP' no longer occur as claims in the paper.
The 'recommended analysis' is defined in Section 5.6 as A4b: a mixed model
with an exposure-weighted drug indicator at a half-life chosen by AIC,
cluster-robust standard errors and the baseline row. We will add a sentence to
the package documentation that a default is a convenience and not a
recommendation.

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

**Response.**

Neither 'must remain one' nor 'options' appears in the current text. Where we
mean an argument of the package, we say so.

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

**Response.**

The sentence in comment 44 concerned the examples and not the model. Section 4
now states that the settings are examples used to compare the choices. For
comment 46, the text states that the biomarker is correlated with the drug
response and not with the baseline, the placebo response or the time-varying
component (Sections 2.4 and 8.3). We agree that a half-life cannot be
discussed without the look-back period of the outcome. Section 4.3 now says
that a weekly symptom score summarizes a window of days to about two weeks, so
the measured response lags the pharmacology, and that every half-life should
be read with that window in mind. We state this once and not beside every
table. What the literature reports is now kept apart from what the simulated
process does (comment 73). Please tell us if you want the window repeated
beside the tables.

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

**Response.**

This was the most useful technical request, and we computed the translation.
Section 2.4 explains the difference between $c_{bm}$ and the correlation of
the biomarker with the observed response, and gives values from the built
covariance matrix. At $c_{bm} = 0.25$ the mean on-drug observed-response
correlation, weighted by the allocation to paths, is 0.124 in the single-cycle
design, 0.115 in the Hybrid design and 0.109 in the open-label design with
blinded discontinuation. The values are the same under every rule and both
correlation structures. The captions of Tables 1 and 4 carry them, and the
other tables hold $c_{bm}$ at 0.25 throughout.

For comment 67 we compared the rules at the same observed-response correlation
(Section 5.2). For each design, correlation structure and half-life, we
rescaled $c_{bm}$ under each rule until its mean on-drug observed-response
correlation equalled that of the mean shift confined to on-drug visits at
$c_{bm} = 0.25$. The rescaling changed $c_{bm}$ by less than 0.002 and the
power by at most 0.004 under separable correlation and 0.007 under compound
symmetry. The rules agree on drug and differ off drug, where the correlation
is at most 0.08. The differences in power between rules therefore arise from
the off-drug profile, and not from one process programming in a weaker
association. The comparison is a closed-form calculation for the paired
contrast at N = 70.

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

**Response.**

For comments 48 and 50 we agree that the examples should show a more useful
range of power, with context for how strong the stated correlation is. The
observed-response correlation of item 19 supplies the context. We have not yet
extended the power grid to a cell above 0.9, and we will do so. For comment 49
we need a clarification. The highlighted note concerns the open-label cells,
and the comment does not say what the comparator is. We can think of two
readings: a parallel-group trial of the same total size, or a measure of what
the open-label design loses because the interaction is not estimable. Which
comparator do you mean, and does it belong in this paper or in the
carryover-sensitivity paper? We will add nothing until we hear.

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

**Response.**

We accept the account in comment 77. The earlier work used half-lives of 0.1
to 0.2 week because longer values reduced power to nearly zero, and not
because the values were pharmacologically realistic. The look-back window of a
symptom assessment also smears the response over about two weeks.

Section 4.3 now presents the grid of 0, 0.2, 0.5, 1 and 2 weeks as the range
of interest. It does not label any part of the grid as pharmacological or
behavioral. It keeps 0.2 week for contrast with the earlier work, and it
states the reason for the grid and the look-back window. We dropped the
0.1-week values from Tables 4 and 5, the planning grid of Section 6.2, the
checklist, the illustration and the four closed-form figures. The statements
about the constant rule hold on the grid from 0.2 to 2 weeks, and the
closed-form power is the same at 0.1 and 0.2 week. We also ran the recommended
analysis at 0, 0.5 and 2 weeks, which the earlier runs lacked. The sample
sizes for the gradual rule at 1 and 2 weeks are provisional until item 22 is
settled.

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

**Response.**

You read the rule correctly in comment 78. At every on-drug visit the
correlation applies at full strength, and off drug it fades with the time
since discontinuation. The sentence about the first weeks of titration
described a consequence of the rule and was misleading as a statement of it.
Comment 52 raises two further points, and we agree with both. The mean of the
drug-response component builds up gradually, so the full interaction at the
first on-drug visit is hard to defend. The current rule also adds a factor on
the correlation off drug that we cannot justify separately from the decay of
the mean.

We will replace the rule by one in which the biomarker scales the amplitude of
the drug response. The interaction then follows the mean curve of the
response. It is small early in titration, largest at the plateau, and it
declines with carryover, on one curve and with no separate decay of the
correlation. The constant rule remains as the comparator that reproduces the
original code. The accompanying note sets out the rule and its alternatives in general.

The rule has two encodings, and we implemented both in our software with
tests. In the mean-shift encoding the shift in the drug response is
proportional to the mean curve, averaged to the nominal strength over the
on-drug visits. In the correlation encoding, which is the encoding of the
paper, the correlation is the nominal strength times the mean curve divided by
its largest value over the whole design. The peak correlation then equals
$c_{bm}$. In every design and half-life we computed, $c_{bm} = 0.25$ gives a
valid covariance matrix, and the largest feasible $c_{bm}$ is above that of
the current rule in all cells but one (OL+BDC at 2 weeks, 0.467 against
0.469).

We tested the effect before rewriting the tables. In the mean-shift encoding,
in the Hybrid design at $N = 70$ and $c_{bm} = 0.25$, with 1,000 replicates
per cell and the recommended analysis, size stayed between 0.040 and 0.060 at
every half-life, as it must, because the data do not depend on the rule when
$c_{bm} = 0$. Power was within 0.011 of the current rule up to 0.5 week. It
was lower by 0.05 at 1 week and by 0.09 at 2 weeks.

The correlation encoding costs more power at the same $c_{bm}$. The
closed-form power of the paired contrast in the Hybrid design is 0.427 with no
carryover and 0.110 at 2 weeks, against 0.721 and 0.278 under the current
rule. The reason is that the correlation is at its nominal value only at the
peak, so the average strength during exposure is lower. We have not isolated
this from the effect of carryover. The tables will therefore state $c_{bm}$ as
the peak correlation, and the revised paper will report the observed-response
correlation by visit and choose values of $c_{bm}$ accordingly.

The tables and figures that depend on the rule are not yet recomputed under
the correlation encoding. The rows for the mean-shift encoding in Tables 1 and
4 are provisional.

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

**Response.**

We agree that the results should not refer to companion papers or to future
directions. The phrases in comments 54 and 55 are no longer in the paper. The
one remaining reference to the carryover-sensitivity study has moved to the
limits in Section 8.3, where we now report the agreement of its fitting code
with our builder.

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

**Response.**

We removed the recursive form. The paper now uses the anchored form of
carryover only, in which the decay runs from the last on-drug mean. The
section that compared the two forms, the claim about the size of the
difference and every mention of the other form are gone (Sections 2.2 and 2.7,
the checklist and the summary table). We therefore did not run the check of
whether one form is a rescaling of the other.

Comment 57 separates two questions that the text had conflated: residual
response from the previous on-drug period, and whether the gradual onset curve
restarts. The paper keeps the second at zero as a stated choice, and says that
carryover is the first. The original code uses the other form of carryover. We
no longer claim that the builder reproduces the original code or that our
power results agree with a rerun of it, and the layout figure that showed this
is removed.

### 25. Figure legends (p. 29, l. 676)

**Comment 58** (p. 29, l. 676).

*Comment:*

> I think we want to increase the information in the figure legends, so that
> more context is given re: the point/interpretation of what's being shown;
> want someone to be able to read the introduction/background then skip to
> reading figure by figure and be able to follow the story

**Response.**

Each of the four captions now says what the figure shows and how to read it,
in addition to its settings.

### 26. The notation '(Discussion)' and similar cross-references (p. 37, l. 812)

**Comment 64** (p. 37, l. 812).

*Highlighted:*

> (Discussion).

*Comment:*

> this notation still seems odd to me, is this somethign stats-journals
> specific that I'm just not used to?

**Response.**

We removed parenthetical cross-references of this form. The paper points to a
section only where the pointer helps the reader.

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

**Response.**

We follow your rule. The CSP 563 reanalysis is no longer in the paper, and
prazosin no longer appears. Comment 79 bears on how the limitations are
written. The observation that real data from one series differ from the chosen
parameters is not a claim of an error in the data generation, and we do not
present it as one. We agree that identifying the component split, the
expectancy weight and the half-life is a property of the analysis methods and
not of the DGP, and that it belongs under future directions. Section 8.4 now
says so. The blood-pressure association that did not replicate was one example
and is not in the text.

### 28. Framing of the comparison with the earlier publication (p. 41, l. 879)

**Comment 66** (p. 41, l. 879).

*Comment:*

> I initially thought maybe this should be supplementary but actually it seems
> like the points here are important not because of the prior pub per se but
> because it makes it clear the implications of these details, which matters
> generally for realizing how critical these technical decisions are for
> getting answers that are actually useful (the point) - we should frame the
> section that way

**Response.**

We agree with the reframing. The earlier code matters because it shows how
much the technical details of a DGP matter for an answer to be useful. Section
5.5 now opens with that general point, that a technical detail can decide
whether a simulation answers the question it was built for, and uses the
earlier code as the evidence. Section 2.8 treats the original DGP as one
setting of the framework.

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

**Response.**

The Discussion now opens with a paragraph of four take-home points. The same
paragraph states what a repaired matrix is: one that the software alters to
make it valid. The paper states that refusing a matrix outside the bound is a
policy of the software, and that the real-world question is whether a stronger
association exists that the construction cannot carry (Sections 2.5, 5.6 and
8).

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

**Response.**

We added Section 2.10 and Table 12, a table of the terms that the paper
defines, with the section of each definition. It includes the analyses A4b and
the other terms that readers met only by label.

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

**Response.**

The limitations are four paragraphs, grouped by what each constrains:
calibration and scope, the analysis, the definition of the treatment effect,
and the evidence from others. The comparison of the correlation and mean-shift
encodings at matched sample sizes is under future directions (Section 8.4).
Section 8.4 now also places the random-coefficient form in the literature on
heterogeneity of treatment effect in N-of-1 and crossover analyses, with four
citations from our bibliography [Zucker 1997; Zucker 2010; Senn 2011; Araujo
2016]. We took these from the project bibliography and did not reread them for
this response. The comparison at a matched implied slope is future work.

## What this document does not cover

It does not respond to line edits that you may have made on other drafts. The
numbers in the revised manuscript for item 22 are provisional until the
recomputation is done. The statements about what the revised manuscript
contains were checked against the text of the manuscript, and the rendered
pages have not been read.
