---
linestretch: 1.2
geometry: 'left=0.5in,right=2in,top=1in,bottom=1in'
---

# Independent referee review of 'Generating data for simulated clinical trials: a tutorial, with N-of-1 trials as a focused case'
*2026-12-16 10:35 PST*

pmsimstats team

Reviewed: `draft.Rmd` and the rendered, line-numbered `draft.pdf`
(render stamp 2026-12-16 10:26 PST). The supplement was consulted only to
judge what was moved there. Line references take two forms. 'L123' is a
line number printed in the PDF margin. 'R456' is a line of `draft.Rmd`.
The review was written without reading the authors' planning notes.

## 1. Summary

**Main message, as read from the text.** A trial simulation is only as
informative as its data-generating process. The paper proposes to build
that process from named latent processes, namely the drug response, the
placebo response and the natural course. Each process runs on its own
clock and has its own progression curve. The construction is checked
by gates, and closed forms give power and bias before any simulation.
The N-of-1 examples are meant to show that assumptions the usual
single-mean Gaussian model hides change the reported power and bias.

**Verdict.** The technical content is substantial and mostly correct
where I could check it. The clock idea, the bias decomposition and the
feasibility bound would be of use to Statistics in Medicine readers.
The manuscript does not yet work as a tutorial. I would ask for a major
revision. The problems, in order of weight, are these.

1. The tutorial teaches by specification and not by example. Twenty
   PDF pages of Methods precede the first worked result (L624). Code
   appears once (L865 to L867). The reader never follows one trial
   through design, clocks, processes, gates, draw and analysis.
2. The headline bias results are biases of an estimator that the paper
   itself says it would not use (L883 to L885). The 18% Hybrid bias
   comes from an on-minus-off contrast with no period or time term. A
   referee will read this as a property of a naive estimator, not of
   the data-generating process.
3. The abstract overstates. It says that 'in each example, an
   assumption that the usual model hides changed the answer' (L77 to
   L78). The parallel-group result it then cites is a change of
   correlation structure, which the usual model states openly. The
   claim that the earlier timing of on-drug visits biased the Hybrid
   estimate by 18% (L80 to L81) does not match section 3.3.2, where
   timing contributes about 28% and expectancy offsets about 10%.
4. Several numbers disagree between text, tables and the stored
   results. The most serious is in section 4.3 (L918 to L919). Section
   6 lists all of them.
5. The claimed new result that 'the half-life does not enter the
   variance' (L481 to L487, L563 to L564) follows from a modeling
   choice that the main text never states. The drug-response variance
   stays at its full value at every off-drug visit after first
   exposure, whatever the half-life. The result is therefore a property
   of this specification, not a general fact.
6. Concepts are used before they are defined. Section 2.1 opens with
   two forward references (L169 to L170). The terms 'paired contrast',
   'expectancy', 'Hybrid', 'separable' and 'feasibility bound' appear
   in the Introduction or Table 1 before any definition.
7. Display equations are unnumbered. Table numbers do not follow the
   order of first citation. Two tables are cited as having a 'panel
   (a)' that does not exist.

The strengths are real. The clock table (Table 5) is the clearest
device in the paper. The bias decomposition (Figure 3) is simple and
convincing. The longpower comparison in section 3.2 is a model of how
to reconcile a tool with a standard calculation. The authors are
careful to state what was not checked.

## 2. Key concepts and their map

### 2.1 The concepts, in the order a reader needs them

- **C1.** The answer of a simulation depends on its data-generating
  process, and the usual process merges distinct effects into one mean.
- **C2.** A design is a set of paths, each a schedule of visits with a
  drug state and an expectancy.
- **C3.** The outcome is baseline minus a sum of latent processes, here
  the drug response, the placebo response and the natural course.
- **C4.** Each process mean runs on its own clock, a count of weeks that
  advances only while a condition holds.
- **C5.** Each process mean follows a progression curve of its clock,
  by default a rescaled Gompertz curve.
- **C6.** Off drug after exposure, the drug-response mean decays from
  its last on-drug value at a stated half-life.
- **C7.** The placebo mean and standard deviation scale with the
  expectancy, the participant's probability of being on drug.
- **C8.** The correlation structure has a serial kernel, same-visit and
  lagged cross-process correlations, and an optional repeatable share,
  which together fix Senn's sources of variation.
- **C9.** A biomarker can modify the drug response by a correlation with
  a profile over exposure or by a mean shift.
- **C10.** Gates refuse a matrix that is not positive definite, and the
  feasibility bound gives the largest biomarker-response correlation in
  closed form.
- **C11.** The estimands are the treatment effect, the mean on-drug drug
  response, and the interaction, the slope of that effect on the
  biomarker.
- **C12.** The estimators are the paired on-minus-off contrast and the
  between-arm contrast of a per-participant summary.
- **C13.** The contrasts have exact moments, and the interaction reaches
  power only through the on/off correlation difference.
- **C14.** The expected contrast splits into the target plus carryover,
  placebo and natural-course parts, so asymmetric designs carry bias.
- **C15.** Closed-form power gives sample size and the number of
  simulated trials needed.
- **C16.** The usual process, the standard parallel-group calculation
  and several carryover forms are special cases.
- **C17.** The closed forms agree with Monte Carlo.

C11 is placed first in the manuscript. I list it after C10 because its
definition needs C2, C6 and C9. Section 3 below returns to this point.

### 2.2 Map of first mention, definition, use and evidence

| Concept | First mention | Defined | Used | Evidenced |
|---|---|---|---|---|
| C1 | Abstract L66 | 1, L97 to L106 | 3.2, 3.3, 4.1 | Table 1 asserts |
| C2 | 2.1 L177 | 2.2.2, Table 4 | throughout | Table 4 |
| C3 | Abstract L72 | 2.2.1, eq. Y | 2.3, 3.3.2 | Figure 3 |
| C4 | Abstract L72 | 1 L123, 2.2.1 L244 | 2.2.4, 3.3.2 | Table 5 |
| C5 | Abstract L72 | 2.2.3, Gompertz eq. | 3.2, 3.3.1 | Supp. S-H1 |
| C6 | 1, L102 | 2.2.4, carryover eq. | 2.3, 3.3 | Tables 9, 10, Fig. 3 |
| C7 | 1, L109 | 2.2.1, L235 | 3.3.2 | Fig. 3, L760 |
| C8 | Abstract L73 | 2.2.5 | 3.2, 3.3.4, 3.3.5 | Tables 6, 11 |
| C9 | 1, L103 | 2.2.6 | 2.1, 2.3.2, 3.3.3 | Fig. 2, Table 10 |
| C10 | Abstract L73 | 2.2.7, bound eqs. | 3.3.4, 3.3.6 | Table 11 |
| C11 | 1, L139 | 2.1, beta eq. | 3.x | Table 3 |
| C12 | 1, L142 | 2.3.1, Delta eq. | 3.x | Tables 8, 9 |
| C13 | Abstract L74 | 2.3.2 | 3.3.3 | Table 10 |
| C14 | Abstract L80 | 2.3.3, m_p eq. | 3.3.2, 3.3.6 | Fig. 3 |
| C15 | 2.3.3 | 2.3.3, n_sim eq. | 3.3.5, 3.3.6 | Table 12 |
| C16 | Abstract L76 | 2.4 | 3.2 | Supp. S-C |
| C17 | 1, L138 | 3.1 | none | 3.1, Supp. S-C |

## 3. Order and proposed outline

### 3.1 Used before defined

- 'Paired contrast' is used at L142 and defined at L456.
- 'Expectancy' is used at L109 and in Table 1, and defined at L236.
- 'AB/BA' and 'Hybrid design' carry numbers at L177 to L178. The
  designs are defined at L282 to L288 and in Table 4.
- The profile, $\bar g_{\mathrm{on}}$, $\sigma_{BR}$ and $c_{bm}$ enter
  the first display equation at L183. They are defined in sections
  2.2.5 and 2.2.6. Section 2.1 admits this in its first sentence
  (L169 to L170).
- Table 1 at L166 to L191 uses 'separable', 'feasibility bound',
  'contrasts' and 'identification notes'. None is defined before
  section 2.2.
- 'Compound-symmetry construct' appears only in the rows and caption of
  Table 11 (PDF p. 35). Methods never defines
  how it differs from separable compound symmetry. Table 7 lists it as
  'Alternative: compound symmetry' without the word 'construct'.
- 'The usual model' and 'hybrid' appear in the abstract undefined.
  'Hybrid' is lower case there and capitalized elsewhere.

### 3.2 Introduced and never used

- Identification notes (L445 to L449). No example triggers one.
- Prognostic correlation (L401 to L403, Table 2). Section 4.3 confirms
  it was never used (L910 to L911).
- The baseline-as-off-drug-visit variant (L463 to L464).
- The average-over-on-drug scale for the proportional profile (L390 to
  L392). Section 3.3.3 rescales by a different rule.
- The missing-data layer (L620 to L623) is described and then excluded.
- Three of the five rows of Table 3 are marked 'No'.
- The gate that refuses a matrix is never shown firing. The harm of a
  silent repair (L418 to L419) is asserted, not demonstrated.

### 3.3 Results whose purpose is not stated beforehand

- The mixed-model size check at L773 to L779 appears without a stated
  aim. Its finding, that a random-intercept model rejects in 0.176 of
  null AB/BA trials, is left unexplained.
- Section 3.3.5 on stable responders has no aim beyond a pointer at
  L361 to L362.
- 'When the response has a shape' (L671 to L676) reports a supplement
  result in the middle of the longpower comparison.
- Section 3.1 opens Results with software verification. A tutorial
  reader does not yet know what is being verified or why it matters.

### 3.4 Repeated explanations

- The clock is defined three times: L123 to L124, L244, and Table 2.
- The expectancy is defined three times: L236 to L238, Table 2, and in
  effect again in Table 4.
- 'A Gaussian model for the observed response cannot separate the
  processes' recurs at L262 to L264, L531, L768 to L769 and L894 to
  L895.
- The longpower agreement is described in 2.3.4 (L547 to L549), in 2.4
  (L582 to L586) and in full in 3.2.
- The Hybrid bias of $-1.29$ and 18% is given at L751, L757 and again
  at L875 to L882.
- Senn's sources of variation are explained at L351 to L362 and again
  at L719 to L722.

### 3.5 Breaks in the line of argument

- Section 2.4 on special cases sits between the closed forms and the
  settings. It interrupts the path from closed forms to examples. Its
  content is positioning, which belongs after the examples or in the
  Discussion.
- Section 2.3.4 claims two new results before the reader has seen any
  result.
- Section 3.3 opens with a literature review of ten studies (L707 to
  L715). That material belongs in the Introduction.
- Section 3.3.1 ends with a period-term paragraph (L742 to L746) that
  previews section 3.3.2. The period term is then never fitted.
- Section 3.3.6 repeats the bias of section 3.3.2 rather than adding to
  it.
- Section 4.1 is one paragraph. It restates results and gives no
  guidance on choosing a profile, a half-life or a repeatable share.

### 3.6 Is the current order right for a tutorial

The current order follows a methods paper. It states estimands, then
the full specification, then estimators and closed forms, then special
cases, then settings, then verification, then examples. For a
tutorial the reader needs a concrete trial early. Each element of the
specification should be introduced as it is needed to build that trial.
The estimand-first principle can be kept as a short statement in words.
The formulas need the design and the profile, so they should follow
them. Verification and the catalog of special cases serve the
software and the claim of generality. Neither teaches the method.

### 3.7 Proposed outline

1. **Introduction.** The problem, the usual process, the N-of-1 case,
   the literature now in section 3.3, and the contribution. End with
   the running question: plan a Hybrid trial for a treatment effect
   and a biomarker interaction.
2. **The running example and its estimands in words.** The Hybrid
   design with Table 4 and the two estimands stated without formulas.
3. **Building the data-generating process step by step.** Each step
   gets a short gxn1 call and its output for path 1 of the Hybrid
   design.
   a) Design and clocks, with Table 5.
   b) Processes and progression curves, with a new figure of the three
      process means and their sum on path 1.
   c) Carryover.
   d) Variances and correlations, with Table 6.
   e) The biomarker, the profiles and Figure 2(a).
   f) Gates and the feasibility bound, with an example that fails.
4. **Estimands and estimators formally.** The beta equation, the
   contrasts and the targets of each design.
5. **Closed forms.** Moments, the on/off correlation difference, the
   bias decomposition, power and sample size. Derivations and the
   factorization of the bound go to the supplement.
6. **Worked examples.** Parallel-group with longpower as calibration,
   then AB/BA, then the Hybrid planning example. Each subsection opens
   with its question.
7. **What the closed forms and the special cases cover.** The current
   2.3.4 and 2.4, with a one-paragraph summary of verification and
   the detail in the supplement.
8. **Discussion.** Practical guidance on choosing settings, the
   limits, and the relation to other software.

The effect on length should be neutral or a reduction of about two
pages. The added figure and code lines are offset by moving the
verification detail, the factorization of the bound, the $n_{sim}$
formula and the repeated explanations.

## 4. Readability findings

**Section openings.** Sections 2.2.2, 2.2.4, 2.2.7, 3.3.2 and 3.3.6
state their purpose at the start. Section 2.1 opens with forward
references instead (L169 to L170). Section 2.2.5 opens with a list of
settings and states why they matter only at its end (L363 to L365).
Sections 3.2 and 3.3.1 state their question. Sections 3.3.4 and 3.3.5
state what was done but not why.

**The clock convention at a change of state.** Table 5 shows a time on
drug of 4 at week 16, although the drug state at week 12 is 0. The
carryover clock reads 1 at week 11, although the text says the
participant 'is withdrawn at week 11' (L256 to L257). Both imply that
the drug state changes just after a visit. The text never says so. A
reader new to N-of-1 designs will stumble here.

**'Stops' against 'returns to zero'.** The Introduction says 'The
time-on-drug clock stops when the drug is withdrawn' (L126 to L127).
Section 2.2.1 says it 'returns to zero' (L246). A stopped clock would
resume from its value. These are different rules.

**Sign of the interaction.** The display at L183 is negative. Section
2.1 then gives $-0.130$, $-0.092$ and $-0.086$, and for the
parallel-group design 'its size is 0.104' (L190). Tables 8, 9 and 10
report positive values. The stored results keep a positive sign for the
between-arm contrast and a negative sign for the paired contrast. The
phrase 'the drug effect falls by 2.0 outcome units per standard
deviation of the biomarker' (L187 to L188) is hard to square with a
positive correlation between the biomarker and the improvement. One
sign convention, stated once, would remove the confusion.

**Overloaded symbols.** $\Delta_i$ denotes the paired contrast at L460
and a different between-arm summary at L465. The supplement uses $D$,
$\sigma_B$, $\beta$ and $\theta$ for the main text's $\Delta$,
$\sigma_{bm}$, $\tilde\beta_p$ and $\beta_D$.

**The drug-response variance after exposure.** Section 2.2.5 says that
'Before a participant's first exposure the drug response has neither
mean nor variance' (L356 to L357). It does not say what happens after.
The supplement makes clear that the variance stays at $8^2$ at every
later visit, on or off drug, at any half-life. At a half-life of zero a
participant who has stopped the drug therefore still carries the full
drug-response variance. This choice drives the result at L481 to L487.
It needs one explicit sentence and a short justification.

**Gaps for a reader trained in biostatistics but new to N-of-1 trials.**

- Why a blinded segment has expectancy 0.5 and how expectancy
  differs from the allocation probability (L237 to L238).
- What 'aggregated' means at first use (L107).
- How the four Hybrid paths arise and why they are allocated equally
  (Table 4).
- Why the paired contrast is the estimator, given that section 3.3.6
  says it is not the analysis one would use (L883 to L884).
- What a practitioner should do about the 18% design bias. The text
  shows it but never says which analysis removes it.

**Vocabulary that may still be shorthand.** 'gate', 'construction',
'construct', 'shortfall', 'profile', 'the usual model', 'focused
case', 'design-wide peak', 'the grid of section 2.2.4', 'panel (a)'.
The gxn1 calls use `coupling_ceiling()`, `'cov_gradual'` and
`design_paper01()`. None maps visibly to the paper's terms
'feasibility bound' and 'proportional profile'. A function named for
this paper is not a general tool.

## 5. Equations and floats

Codes: Intro = introduced in text before or at the item. Interp = the
text interprets the item rather than letting it carry the argument.
Order = numbered in order of first citation. Place = main text or
supplement. Y, N and P mean yes, no and partly.

| Item | Concept | Intro | Interp | Cited near | Order | Place | Note |
|---|---|---|---|---|---|---|---|
| Table 1 | C1 | Y | P | Y | Y | Main | a |
| Table 2 | glossary | Y | n/a | Y | Y | Main | b |
| Table 3 | C11 | Y | P | Y | Y | Shorten | c |
| Table 4 | C2 | Y | Y | Y | N | Main | d |
| Table 5 | C4 | Y | Y | Y | N | Main | d |
| Table 6 | C8 | Y | P | Y | Y | Main | e |
| Table 7 | settings | Y | P | N | N | Main | f |
| Table 8 | C12, C17 | Y | P | Y | Y | Main | g |
| Table 9 | C6, C12 | Y | Y | Y | Y | Main | g |
| Table 10 | C9, C13 | Y | Y | Y | Y | Fig. | h |
| Table 11 | C8, C10 | Y | Y | Y | N | Main | i |
| Table 12 | C15 | Y | Y | Y | Y | Main | j |
| Figure 1 | pipeline | Y | Y | Y | Y | Main | k |
| Figure 2 | C9 | Y | Y | P | Y | Main | l |
| Figure 3 | C14 | Y | Y | Y | Y | Main | m |
| Eq. beta, L183 | C11 | P | Y | Y | n/a | Move | n |
| Eq. Y, L207 | C3 | Y | Y | Y | n/a | Main | |
| Eq. Gompertz, L298 | C5 | Y | Y | Y | n/a | Main | |
| Eq. carryover, L315 | C6 | Y | Y | Y | n/a | Main | |
| Eq. bound, L427 | C10 | Y | Y | Y | n/a | Main | |
| Eq. factor, L432 | C10 | Y | P | Y | n/a | Supp. | o |
| Eq. g'A^-1 g, L435 | C10 | Y | Y | Y | n/a | Supp. | o |
| Eq. Delta, L460 | C12 | Y | Y | Y | n/a | Main | |
| Eq. moments, L479 | C13 | Y | P | Y | n/a | Inline | p |
| Eq. slope, L490 | C13 | Y | Y | Y | n/a | Main | |
| Eq. bias, L527 | C14 | Y | Y | Y | n/a | Main | |
| Eq. n_sim, L540 | C15 | Y | P | Y | n/a | Inline | q |
| Code, L865 | C15 | Y | Y | Y | n/a | Expand | r |

Notes.

a) Table 1 is cited at L112 and placed on p. 5. Several of its cells
use terms not yet defined. It is also a claim, not evidence. Its last
row, 'Power ... by simulation', is not accurate for the usual model,
which has closed-form power in many cases.

b) Table 2 is a one-page glossary. It is useful. Its entry for
repeatable share runs to four sentences and duplicates section 2.2.5.

c) Table 3 lists five estimands and studies two. Keep the two rows and
move the rest to a sentence.

d) Tables 4 and 5 are first cited in the same sentence at L255, with
Table 5 named first. Table 2 cites Table 5 earlier still. Renumber so
that the design table is cited first.

e) Table 6 is placed one page after its citation. Its 'Value in the
examples' column cites Table 7 before Table 7 is introduced.

f) Table 7 is first cited inside Table 6 and in text only at L606.
Its alternative correlation row does not say 'construct', which
Table 11 uses.

g) Tables 8 and 9 are both described in text as having a 'panel (a)'
(L678, L736). Neither has panels. The text discusses bias in the
parallel-group design, but Table 8 has no bias column.

h) Table 10 is the paper's main interaction result. Supplement Figure
S-G1 shows the same numbers as a figure. In a tutorial the figure
teaches better. Move the table to the supplement and the figure in.

i) Table 11 is first cited at L700 in section 3.2, before Tables 9 and
10. The numbering therefore does not follow first citation.

j) Table 12 panel (b) duplicates numbers given in section 3.3.5 and
L871 to L874.

k) Figure 1 is clear. It shows an 'Estimand' box that the text at L216
to L221 does not mention.

l) Figure 2 panel (a) is cited at L393 and placed on p. 18. Panel (b)
is first cited at L792 in section 3.3.3, fifteen pages later. Split the
figure, or move panel (b) to section 3.3.3.

m) Figure 3 is the most effective float in the paper. The axis labels
are rotated and hard to read in the PDF.

n) The beta equation at L183 uses quantities defined later. Move it to
after section 2.2.6, or define them inline.

o) The factorization of the bound and the sum over steps are one of the
two claimed new results. They are worth keeping, but in the
supplement with one sentence in the text. The main text uses neither
equation to compute any reported number.

p) The moment equations are elementary. They can be stated inline.

q) The $n_{sim}$ formula is standard and is cited to Morris et al. The
worked value uses $\pi = 0.23$, which matches no example in the paper.
The examples use 5,000 and 20,000 trials without reference to it.

r) The code block is the only one in the paper. A tutorial needs at
least one complete call sequence that builds, checks, draws and
analyzes one trial.

**Missing floats.** No figure shows the central object of the paper,
the three process means on their clocks and their sum along one path
with carryover. That figure would carry concepts C3 to C7 at once and
would make Table 5 easier to read. No float compares a refused matrix
with a repaired one, although the paper argues that repair misleads.
No float shows the Hybrid treatment power falling from 0.986 to 0.213
(L781 to L782), a striking number given only in text.

**Numbering.** None of the display equations is numbered. The text
therefore cites sections where it should cite equations, as at L790.

## 6. Other issues of clarity and correctness

**Numbers that disagree.**

1. Section 4.3 (L918 to L919) says that the bias at one week was '4%,
   12% and 51%' in the three designs. The stored results
   (`treatment.csv`) give 0.0% for the parallel-group design, 4.1% for
   AB/BA and 51.1% for Hybrid. No design has 12%.
2. The abstract gives 0.804 for compound symmetry in the
   parallel-group trial (L79). That value is the separable
   compound-symmetry row of Table 11. Section 3.3.4 gives 0.831 for
   'compound symmetry with $\rho_{cs} = 0.8$' in the same design
   (L833), which is the construct row. Table 7 names the construct as
   the alternative. The same label carries two numbers.
3. The abstract attributes the 18% Hybrid bias to 'the earlier timing
   of the on-drug visits' (L80 to L81). Section 3.3.2 splits the
   $-1.29$ units into natural course $-1.36$ and placebo $+0.07$. The
   placebo part itself is timing $-0.68$ plus expectancy $+0.75$
   (L760 to L762). Timing alone is therefore about $-2.04$ units, or
   28% of 7.23. The 18% is a net of timing and expectancy. L752 to
   L753 repeats the misattribution.
4. Section 3.1 refers to 'the four profiles of section 2.2.6' (L631).
   Section 2.2.6 defines three profiles. The stored grid shows that the
   fourth is the mean shift.
5. Section 3.1 calls nine of 96 mean estimates beyond two Monte Carlo
   standard errors 'small' (L635 to L636). Against 4.4 expected, the
   binomial probability of nine or more is 0.031. The excess deserves
   a sentence of explanation, not a characterization.
6. Section 3.2 reports the last-visit interaction power at 2.3 Monte
   Carlo standard errors (L679). From the rounded table values, 0.086
   against 0.091 with a standard error of about 0.002, the distance is
   about 2.5. The difference may come from rounding. It should be
   checked.

**Claims without evidence or with weak evidence.**

- 'Closed forms make each comparison exact' (L137) conflicts with
  L554 to L555, which call the pooled and treatment-effect power
  approximations.
- 'Only separate processes distinguish the two sources' (L82) needs
  the qualifier that this is a property of the specification. Section
  2.2.1 states that the division adds no information about the
  observed data (L262 to L264).
- 'For this estimand the threat under carryover is bias and, in the
  Hybrid design, size' (L782 to L783). The Hybrid size of 0.146 does not
  depend on the half-life (L772). It is a threat from the design, not
  from carryover.
- The novelty claims at L562 to L566 rest on a search the authors call
  non-systematic. The first claim depends on the variance convention
  noted in section 4 above.
- The statement that a repaired matrix 'can then be read as a loss of
  power' (L418 to L419) has no example in the paper.

**The estimator problem.** The paired contrast has no period or time
term. In the Hybrid design it carries an 18% bias from the natural
course and a null rejection rate of 0.146. A random-intercept mixed
model with a linear time term also rejected in 0.149 to 0.240 of null
trials. The paper leaves the reader with no analysis that works. A
tutorial should show at least one analysis that removes the design
bias, such as a contrast with a period term or the mixed model with
serial correlation. It should report its size and bias. Otherwise the
lesson reads as 'the naive contrast is biased', which is not new.

**The examples barely separate the placebo process from the natural
course.** In all three designs the expectancy clock equals calendar
time (L260 to L261). The placebo and natural-course curves share their
parameters (Table 7). The two processes then differ only by the factor
$\eta_t$. The separation the paper argues for is therefore exercised
only through the expectancy step in the Hybrid design.

**Low power throughout.** Interaction power at $N = 70$ lies between
0.069 and 0.437. The planning example needs 717 participants. A reader
may conclude that the Hybrid design cannot detect this interaction. The
Discussion should say what the example values imply for practice, or
choose a setting whose power is in a useful range.

**Software.** gxn1 version 0.2.0 is 'under development' (L920 to L921).
Supplement Figure S-F1 is a placeholder. A tutorial in this journal
usually needs a released, versioned package.

## 7. Prioritized recommendations

1. **Teach with one running trial.** Restructure Methods as in section
   3.7. Build the Hybrid example step by step with short gxn1 calls and
   outputs. Add a figure of the process means and their sum on path 1.
   Effect on length: about plus one page before the cuts in items 7
   and 8.
2. **Add an analysis that removes the design bias.** Report the bias,
   size and power of a contrast with a period term, or of the mixed
   model with serial correlation, in the AB/BA and Hybrid designs.
   Present the naive contrast as the reference. Effect: plus about one
   page, one table.
3. **Correct the abstract.** Replace the parallel-group example with a
   result that the usual model hides. Restate the 18% as the net of a
   timing part and an expectancy part. Qualify 'only separate processes
   distinguish'. Effect: none.
4. **Fix the numbers in section 6.** Correct section 4.3, align the
   compound-symmetry labels and values across the abstract, Table 7,
   section 3.2, section 3.3.4 and Table 11, and fix 'four profiles'.
   Effect: none.
5. **State the variance convention.** Say in section 2.2.5 that the
   drug-response variance stays constant after first exposure, justify
   it, and qualify the novelty claim at L562 to L564 accordingly. If
   possible, show one alternative in the supplement. Effect: plus a
   short paragraph.
6. **Define before use.** Reduce section 2.1 to the estimands in words.
   Move the beta equation after section 2.2.6. Define paired contrast,
   expectancy, Hybrid, separable and the compound-symmetry construct
   before their first use. Effect: none.
7. **Move material to the supplement.** Move the verification detail of
   3.1, the factorization and step formula of the bound, the $n_{sim}$
   formula, Table 3 rows 3 to 5, and Table 10 in exchange for Figure
   S-G1. Move the literature review from 3.3 to the Introduction.
   Effect: about minus two pages.
8. **Remove repetition.** Define clocks and expectancy once. State the
   'one Gaussian model cannot separate' point once. Do not repeat the
   Hybrid bias in 3.3.6. Effect: about minus one page.
9. **Fix floats and equations.** Number the display equations.
   Renumber tables in order of first citation. Remove the references
   to nonexistent panels. Split Figure 2 or move panel (b). Effect:
   none.
10. **Unify sign and notation.** Use one sign for the interaction in
    text and tables. Align symbols between the main text and the
    supplement. Rename or alias `coupling_ceiling()`,
    `'cov_gradual'` and `design_paper01()` to match the paper's terms.
    Effect: none.
11. **Strengthen the Discussion.** Add practical guidance on choosing a
    profile, a half-life and a repeatable share, and on what the low
    power of the examples implies. Show a gate refusing a matrix.
    Effect: plus about half a page.

## Evidence status

**Verified by reading.** All of `draft.Rmd`. The text layer of
`draft.pdf`, extracted with `pdftotext`, for line numbers, page
placement and float positions. Sections S-A.1 to S-A.5 of
`supplement.Rmd` and its section headings. `STYLE.md`.

**Verified against stored results or by arithmetic.**

- The one-week biases of 0.0%, 4.1% and 51.1% from `treatment.csv`.
- The Hybrid bias parts, $-1.287$, $-1.355$ and $+0.069$, from
  `treatment.csv`.
- The verification grid contains the mean shift as a fourth 'profile'
  (`verification-grid.csv`).
- The stored interaction means are positive for the parallel-group
  design and negative for the crossover designs.
- The parallel-group last-visit standard deviations of 16.03, 12.04 and
  14.18, the standard error of 3.39 and the normal-approximation power
  of 0.899, by hand from the settings of Table 7.
- The Hybrid spread of 1.68 at week 4 and 0.25 two weeks after
  discontinuation, by hand.
- The binomial probability of 0.031 for nine or more exceedances in
  96, computed in R.

**Inferred.** That the timing part of the Hybrid bias is about 28%
rests on adding the natural-course part to the timing share of the
placebo part as given in the text. That a tutorial reader would
stumble at the clock convention, the sign of the interaction and the
estimator choice is a judgment. The estimate of the effect on length
is approximate.

**Not checked.** I did not rerun any simulation or closed form. I did
not verify the derivations in S-A.6 and S-A.7, the claims of novelty,
the literature summary of ten studies, or the agreement with longpower
beyond the arithmetic above. I did not inspect the figures at full
resolution beyond the PDF text layer.
