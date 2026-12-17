---
linestretch: 1.2
geometry: 'left=0.5in,right=2in,top=1in,bottom=1in'
---

# Paper 02: plan to reduce the main text to 10,000 words
*2026-12-16 16:50 PST*

pmsimstats team

## 1 Purpose and summary

The target is a main text of about 10,000 words for *Statistics in
Medicine*, with an abstract of 250 words or fewer. This plan says what to
move to the supplement, what to delete and what to shorten. It edits no
file. It builds on `plan-02-finish-and-teaching-order.md` (decisions A to
K of its section 5a) and on `engine-null-rate-gap.md`. It follows the
format of paper 01's `story-15-length-review.md`.

Line numbers are those of `draft.Rmd` (3,410 lines). The file appears
unchanged since the 10:16 render, because its line numbers match those
of plan-02. That is inferred, not checked by a diff. S-numbers are
tables of `supplement.Rmd`.

The main text now holds about 22,700 words on the basis of section 2.
The target needs a cut of about 12,700 words, or 56 percent. The cuts
fall in three layers.

a) *Settled cuts* (section 3) follow from decisions A to J or are pure
repetition. They remove about 6,300 words and leave about 16,400.

b) *Judgment calls* (section 8, Q1 to Q16) need the user's answer. With
the recommended answers they remove about 6,250 more and leave about
10,150.

c) *Tightening* within the paragraphs that stay brings each section to
the budget of section 7. That removes about 1,000 more. The result is
about 9,150 words, with a reserve of about 850 for the rewrites that
decisions A and J require.

Settled cuts alone do not reach the target. Q3, Q5, Q8, Q9, Q10 and Q11
carry most of the rest.

## 2 Counting basis

The basis is the main text from the Introduction to the end of the
Conclusions, as it renders. It includes table text and captions. It
excludes the abstract, the references, the Declarations and the
Reproducibility section, which decision H moves to the supplement. It
also excludes text inside figures.

| Part | Words now | Source |
|---|---|---|
| Prose, Introduction to Conclusions | 18,317 | Rmd text outside code chunks |
| Tables, 16, text and captions | 3,626 | `draft.tex`, table environments |
| Figure captions, 9 | 770 | `draft.tex`, figure environments |
| **Main text** | **22,713** | |
| Reproducibility section | 673 | excluded (decision H) |
| Abstract | 665 source, 616 rendered | separate target |

How the numbers were checked.

- The brief's 29,500 is the raw `pdftotext` count before 'References'.
  It includes about 2,000 line-number and footer tokens, 3,239 words of
  title page, contents and the lists of figures and tables, the abstract,
  the Declarations (219) and the Reproducibility section (845). Without
  line numbers and footers, the Introduction to the Conclusions holds
  22,561 rendered words. That agrees with the 22,713 above within one
  percent.
- The rendered count also holds the cell values of the two heatmap
  figures (Figures 4 and 5), which are vector PDFs. Figure text is not
  counted here.
- Per-section `pdftotext` counts are not used for the budget. Floats
  drift between sections in the layout. Section 3.2.1, for example,
  renders 1,062 words against 433 of prose, because the heatmaps land
  there.
- Rmd prose counts inline R code as several words where it renders as
  one number, and display mathematics the other way. Rmd prose plus
  float words is 22,713 against 22,561 rendered. The rendered count
  also holds heatmap text, so the two effects appear to cancel only
  roughly. The difference does not change the plan.

At the 575 words per typeset page measured for paper 01 (story-11), 10,000
words is about 17 to 18 SIM pages before references and figures. This
rate is from paper 01 and was not measured on paper 02.

## 3 Settled cuts

Each item follows from a decision of plan-02 section 5a or is repetition
of text kept elsewhere. Savings are estimated from the source.

| No. | Cut | Lines | Basis | Words |
|---|---|---|---|---|
| C1 | Delete Section 2.9 and every correction narrative | 1152 to 1195, 353 to 358, 901 to 902, 2917 to 2919, 3105 to 3106 | B | 440 |
| C2 | Delete starting-DGP framing, commit hash, reviewer and collaborator history | 138, 142, 274 to 277, 296 to 297, 580 to 581, 606 to 610, 822, 990 to 997, 1028 to 1030, 1058 to 1059, 1969 to 1970, 2065, 2876 to 2877, 3133 to 3134, 3051 | B, C | 250 |
| C3 | Delete the side analysis and its mentions | 965 to 975, 533 to 534, 2936 to 2937 | E | 130 |
| C4 | Delete the graded study, Figure 7 and the best-case claim | 2081 to 2130, 1779 to 1785, 'graded' at 2292, 1656 to 1662, 2914 to 2916 | D | 640 |
| C5 | Delete unshown results | 2550 to 2554, 2942 to 2944, 2423 to 2430, 1842 to 1843 | E, F, G | 190 |
| C6 | Delete the engine comparison and 'We have no explanation' | 1858 to 1877 | J, engine note | 200 |
| C8 | Delete roadmaps and restated questions | 370 to 379, 383 to 388, 1199 to 1210, 1219 to 1226, 1367 to 1370, 1396 to 1401, 1476 to 1478, 1789 to 1796, 2437 to 2443, 2560 to 2566, 3034 to 3036, 3116 | repetition | 600 |
| C9 | Define the four analyses once (Table 4 and 2.5.2 to 2.5.5) | 285 to 332 to about 160, 520 to 534 to about 70, 804 to 825 deleted, 832 to 837 | repetition | 650 |
| C10 | Report each Results number once | 1403 to 1412 in part, 1461 to 1472, 1679 to 1685, 1687 to 1695, 1734 to 1738, 2702 to 2714 | repetition | 470 |
| C11 | Replace the recaps of 4.1 by a short statement of principal findings | 2864 to 2952 | repetition | 500 |
| C12 | Delete the model restated in 4.2 | 2959 to 2973 | repetition of 921 to 952 and Table 4 | 150 |
| C13 | Shorten the Conclusions from 930 to about 300 words | 3166 to 3267 | repetition | 630 |
| C14 | Delete 'In plain terms' and 'In sum' restatements in kept text | 310, 1361 to 1363, 1752 to 1756 in part, 1843 to 1846, 1961 to 1965, 2554 to 2556, 2825 to 2827, 3110 to 3112, 3161 to 3164 | plan-02 3.3 | 250 |
| C15 | Replace code and file vocabulary in prose | see section 4.3 | plan-02 3.4 | 120 |
| C16 | Methods detail | 415 to 418, 858 to 868, 1135 to 1140, 1115 to 1123 in part, 696 to 701, 652 to 671 in part, 731 to 740 in part | F9, repetition | 470 |
| C17 | Scoreboard (Table 14) to the supplement | 2568 to 2625 | plan-02 4.4, repeats Table 6 | 270 |
| C18 | Remove history and code words from captions | captions of Tables 3, 7, 13 and Figures 1, 3, 4, 5 | B, C, I | 120 |
| C19 | Retire terms-table rows named by C and I | 491, 493, 496, 497, and the code-label clauses of 473, 479, 480 | C, I | 230 |
| | **Total** | | | **about 6,300** |

C-numbers name the settled cuts, so that S-numbers stay free for the
supplement tables. A draft of this plan had a settled cut C7, the
deletion of the single-setting scenario runs. It deletes shown results
that no decision covers, so it is now question Q16. The numbering keeps
the gap.

Some items overlap with the judgment calls, for example the A0b sentences
of C11 and Q3. The totals are therefore good to about 10 percent.

Six passages change under decision A and are rewrites, not cuts. They
must say that A4b is recommended in every design, state where it gains
and where it does not (a mean gain of about 1.1 points), and say what A4b
does in the crossover design, whose expectancy is constant. The passages
are L174 to L175, L2295, L2371 to L2373, L3008 to L3014, L3024 to L3029
and L3219. Their budget is part of the reserve.

## 4 Close read

### 4.1 Repeated material

Each row names one piece of content, every place it appears, the place to
keep, and the words saved there. Savings are already counted in section 3
or section 8.

| No. | Content | Where it appears | Keep | Saved |
|---|---|---|---|---|
| R1 | Definition of A1b to A4b and the two groups | 285 to 332, 520 to 534, 749 to 753, 804 to 825, Table 4 and caption, 1219 to 1226, 1367 to 1370, 1396 to 1401, 1476 to 1487, 1699 to 1705, 2956 to 2980, Conclusions 2 to 5 | Table 4 and 2.5.2 to 2.5.5 | 900 |
| R2 | CR2 size step (A1b to A2b) | 1350 to 1353, 1403 to 1407, 1461 to 1466, 2894 to 2903, Conclusion 2 | 1350 to 1353 | 200 |
| R3 | CR2 power change by design (`cg()`) | 1445 to 1455, 1470 to 1472, 2903 to 2907, 3178 to 3182 | 1445 to 1455 | 150 |
| R4 | Share of the loss that A3b recovers (`rec_txt()`) and the claim that analysis cannot recover the rest | 1650 to 1662, 2909 to 2916, 3183 to 3190, abstract 180 to 182 | 1650 to 1656, without the claim | 150 |
| R5 | A4b against A3b in size and power (`inc_rng('G8>G10')`) | 1707 to 1732, 2691 to 2700, 2708 to 2710, 2924 to 2934, 2975 to 2980, 3195 to 3202, 3207 to 3209 | 1707 to 1732 with the equivalence result | 250 |
| R6 | A4b against A2b | abstract 145 to 150, 1740 to 1756, 2289 to 2295, 3008 to 3014, 3209 to 3214 | 1740 to 1756, rewritten under A | 150 |
| R7 | $\kappa$ of A1b, A2b and A4b at the reference setting | 1408 to 1411, 1679 to 1685, 1727 to 1729, 2473 to 2475, Table 7 | Table 7 and one sentence in 3.7 | 120 |
| R8 | Power values are upper bounds (noise-free baseline, shared biomarker effect, no repeatable share) | abstract 179 to 180, 669 to 671, 1975 to 1977, 2420 to 2433, 3056 to 3063, 3258 to 3263, terms rows 502 and 504 | one paragraph in Limitations | 250 |
| R9 | A0b is liberal | 295 to 300, 751 to 753, 821 to 825, 1224 to 1226, 1372 to 1392, 1407, 1823 to 1825, 1938 to 1940, 2200 to 2201, 2354 to 2357, 2716 to 2755, 2884 to 2892, 3168 to 3172, 3215 to 3218, captions of Figures 2 to 6 and Table 7 | supplement (Q3) | 700 |
| R10 | The analysis model is near the conditional mean, so a correct regressor wins | 910 to 917, 2869 to 2874, 2919 to 2922, 3069 to 3072, 3263 to 3267 | 910 to 917 and one Limitations sentence | 120 |
| R11 | Predictive-only biomarker and the prognostic companion study | abstract 183 to 187, 338 to 351, 2997 to 3006, 3074 to 3076, 3230 to 3240 | 338 to 351 shortened, one Discussion sentence | 250 |
| R12 | Shared random-number streams | 1142 to 1149, captions at 1258 and 1340, 1811 to 1814, 2686 to 2687, 3098 to 3101 | 1142 to 1149 and the Table 6 caption | 100 |
| R13 | Two-MCSE band and single-setting caution | 1125 to 1133, 1211 to 1215, 1750 to 1751, Figure 2 caption, terms row 510 | 1125 to 1133 | 80 |
| R14 | Scenario families described | 334 to 336, 536 to 539, 999 to 1064, Table 5, 1789 to 1796, 1800 to 1806 | Table 5 and a shortened 2.7 | 150 |
| R15 | Size at $N = 300$ and 600 | abstract 165 to 167, 2787 to 2803, 2946 to 2952, 3249 to 3252, 3255 to 3257, 3064 to 3065 | 2787 to 2803 shortened | 120 |
| R16 | Coverage of the A4b interval | abstract 169 to 172, 2532 to 2556, 2988 to 2993, 3221 to 3224, 3078 to 3083, Table 14 | 2532 to 2549 and Table 13 | 150 |
| R17 | Sample-size numbers | abstract 154 to 161, 2763 to 2777, 3241 to 3248 | 2763 to 2777 | 80 |
| R18 | Unevaluated analysis approaches | 979 to 988, 3114 to 3164 | 4.4, shortened | 70 |

The heaviest pattern is R1 together with R2 to R6. Each result is stated
in Results 3.1, again in the subsection that develops it, again in 4.1 or
4.2, and again in the Conclusions, often with the same inline R call.
The rule for the edit is one statement of each number in Results. The
Discussion interprets without restating, and the Conclusions give four
points without numbers beyond the recommendation.

### 4.2 Unnecessary text

- **Working notes and procedure.** L1135 ('No simulation runs while this
  manuscript renders'), L1750 to L1752 ('We did not raise the number of
  replicates'), L860 ('every stored simulation output uses it'), L1872
  to L1877 (realized fractions inferred from another engine), L2203 to
  L2205 (paired SEs not computed), L2524 to L2528 (degrees of freedom
  recovered from stored $t$ and $p$, which moves to the supplement with
  the method).
- **Hedges repeated.** 'somewhat too small' for the A4b standard error
  appears at L168, L1730, L2470, L2805, L2985 and L3078. 'within Monte
  Carlo error' and 'cannot resolve' recur in 3.3.2, 3.4.1 and 4.2. State
  each hedge once, with its number.
- **History.** Section 2.9, 'starting DGP', 'earlier draft', 'reviewer',
  'collaborator', 'corrected simulation code' in captions (L1419,
  L1423) and the archive note at L3398. All are under C1, C2 and C18.
- **Run-set names (decision I).** 'scenario study' (L1015, L1761),
  'supplementary study' (L1028, L1779, L1780, L1852, L2491, L2524),
  'graded study' (L1779, L1781, L2084), 'scenario grids' (L1798, L1801,
  L1844, L1925, L2938, L3097), 'dropout block' (L1925, L1949, L2487,
  L2523, L3093). Replace by 'the base grid', 'family 2' to 'family 4'
  and 'the dropout settings'.

### 4.3 Code and file vocabulary in prose

| Term | Lines | Replace by |
|---|---|---|
| `corCAR1`, `lme`, `nlme::lme(...)` | 133, 301, 732, 810, 841, 843, 905, 923, 1380, 2966 | the model as an equation, software named once in the supplement |
| `tv`, `c_bm`, `coupling`, `mvn`, `gap-fill` | terms rows 473, 479, 480, 491 | delete the clauses |
| README crosswalk | 493, 3397 | delete from the main text |
| 'parameter set 1' | 2763, 2845, 2851, 2856, 3242, 3254 | 'the values of Table 3' |
| `gxn1` | 1858, 1864, 1870, 1877, 2184, 2224 | delete (C6, Q5) |
| `censordata()` | 2137 | delete |
| script names in captions | 2528, S289, S316 | delete |
| 'Part 1', 'Part 2' in Figure 3 | 1251 to 1252 and the image | 'ignore carryover', 'model carryover' (figure regenerated) |
| 'published' | 390 caption, 641 caption | delete |

## 5 Float inventory

The rendered draft has 16 tables and 9 figures. An earlier grep for
'Table N:' in the PDF text found only 4 captions. The inventory below is
from the
`fig.cap` and `caption =` arguments in `draft.Rmd`, checked against the
lists of tables and figures of the PDF. Words are rendered words of the
table body and caption from `draft.tex`. Page fractions are not given,
because the layout was not measured.

| PDF no. | Label | Content | Words | Action | Reason |
|----|-----------------|----------|----|---------|---------|
| Fig 1 | `fig-components` | three processes for one patient | 78 | keep, caption to 60 | the only picture of the process |
| Tab 1 | `tab-notation` | 21 symbols | 188 | supplement (Q1) | as paper 01 |
| Tab 2 | `tab-terms` | 42 terms | 1,040 | shrink to 16 rows, about 380 (Q2) | section 6 |
| Tab 3 | `tab-params` | parameter values | 150 | keep, caption to 110 | needed for every result |
| Tab 4 | `tab-spec-summary` | the four analyses | 208 | keep, caption to 170 | defines A1b to A4b |
| Tab 5 | `tab-families` | four scenario families | 95 | keep, caption to 90 | defines families |
| Fig 2 | `fig-ladder-size` | size by family | 119 | keep, caption to 80 | size result (K4) |
| Fig 3 | `fig-ladder-power` | power and paired steps | 170 | keep, regenerate labels, caption to 110 | central result |
| Tab 6 | `tab-ladder-inc` | paired increments | 143 | keep, caption to 120 | the paired SEs |
| Fig 4 | `fig-hendrickson-a` | heatmap, $c_{bm}$ | 78 | supplement (Q6) | Figure 6 and Table 7 carry the message |
| Fig 5 | `fig-hendrickson-b` | heatmap, half-life | 45 | supplement (Q6) | as Figure 4 |
| Tab 7 | `tab-ref-cell` | Hybrid reference setting | 272 | keep, caption to 200 without A0b | bias, $\kappa$, MCSE in one place |
| Fig 6 | `fig-power-by-half-life` | power against half-life | 81 | keep, caption to 60 | the loss carryover causes (K3) |
| Tab 8 | `stage4-dropout` | family 4 dropout | 197 | supplement (Q11) | numbers will change |
| Fig 7 | `fig-graded` | graded misspecification, empty | 82 | delete | decision D |
| Tab 9 | `tab-block-dropout` | block-dependent dropout | 122 | supplement (Q5) | extension, other engine |
| Tab 10 | `tab-extensions` | extension power | 252 | supplement (Q5) | extension |
| Tab 11 | `tab-famco` | families on CO and MCO | 201 | supplement (Q5) | extension |
| Tab 12 | `tab-baseline-visit` | baseline as a visit | 61 | supplement (Q7) | check of an assumption |
| Fig 8 | `fig-ladder-calibration` | $\kappa$ by family | 53 | supplement (Q8) | Table 7 and one sentence suffice |
| Tab 13 | `stage3-coverage` | coverage of A3b and A4b | 150 | keep, caption to 100 | interval shortfall (K8) |
| Tab 14 | `tab-ladder-score` | scoreboard | 269 | supplement (C17) | repeats Table 6 |
| Tab 15 | `tab-size-equiv` | A4b against A3b size | 120 | keep, caption to 85 (Q10) | size evidence for A4b |
| Tab 16 | `tab-sample-size` | $N$ for 80 percent power | 158 | keep, caption to 130 (Q9) | planning value |
| Fig 9 | `fig-sample-size` | power curves | 64 | supplement (Q9) | Table 16 summarizes it |

After the cuts the main text has 9 tables and 4 figures, against 16 and 9.
Their rendered words fall from 4,396 to about 1,700. Tables carry about
1,390 and figure captions about 310.

## 6 Notation and terms tables

The notation table moves to the supplement, as paper 01 did (story-15,
decision a). Each symbol is already defined where it first appears in
the text.

The terms table keeps 16 rows of about 380 words. Rows are merged where
one definition covers several entries.

| Keep (16) | Merge into it |
|---|---|
| Processes ($BR$, $PB$, $TV$) | Process, Drug response, Placebo response, Natural course |
| Correlation structure | Serial correlation, Cross-process correlation, Separable form |
| Repeatable share | (alone, if Q15 keeps the paragraph) |
| Biomarker-response correlation ($c_{bm}$) | (code names dropped) |
| Correlation encoding | (code names dropped) |
| Decaying profile | |
| Predictive-only biomarker | |
| Carryover half-life | |
| Expectancy | |
| Setting | |
| Base grid and scenario family | Base grid, Scenario family |
| Common random numbers | |
| Exposure-weighted predictor | |
| Baseline row | Latent-level row |
| Working-covariance and CR2 standard errors | Working-covariance SE, CR2, Satterthwaite degrees of freedom |
| Calibration ratio and two-MCSE band | Calibration ratio, MCSE, Two-MCSE band |

Rows to drop, with the reason:

- Data-generating process: a standard term.
- Supplementary study: decision I.
- Analysis labels, Analyses that ignore carryover, Analyses that model
  carryover, True-half-life benchmark, A4b: Table 4 defines them.
- Starting analysis (A0b): moves to the supplement with A0b.
- Starting DGP: decision C.
- CO, OL+BDC, Hybrid design: Section 2.3 defines each in a bold lead.
- Generated visit: moves with the baseline-visit check (Q7).
- Shared biomarker effect at baseline: stated once in Limitations (R8).

The row for the two-MCSE band keeps only the 500-replicate band. The
1,000 and 2,000 bands belong to runs that are not reported (plan-02 F9).

## 7 Budget by section

'Prose now' is Rmd prose. 'Floats' are rendered words of the tables and
captions that sit in the section. Targets are after all three layers of
section 1.

| Section | Prose now | Floats now | Prose target | Floats target | Main action |
|---|---|---|---|---|---|
| 1 Introduction | 1,646 | 0 | 950 | 0 | C1, C2, C9, R11, delete roadmap |
| 2 Simulation design, lead | 369 | 78 | 200 | 60 | C8, C16 |
| 2.1 Notation and terms | 14 | 1,228 | 15 | 380 | Q1, Q2 |
| 2.2 Aims | 212 | 0 | 70 | 0 | C9 |
| 2.3 Trial designs | 387 | 0 | 280 | 0 | trim role sentences, C2 |
| 2.4 Data-generating mechanism | 617 | 150 | 370 | 110 | C2, C16, Q15 |
| 2.5 Estimand and analyses, with 2.5.1 to 2.5.6 | 1,760 | 208 | 900 | 170 | C3, C9, C16, $\kappa$ to 2.8 |
| 2.6 Choice of specifications | 183 | 0 | 40 | 0 | C2, R18 |
| 2.7 Base grid and settings | 777 | 95 | 450 | 90 | Q16, decision I, Q9 |
| 2.8 Performance measures | 390 | 0 | 280 | 0 | C16, R12, R13 |
| 2.9 Corrections | 335 | 0 | 0 | 0 | C1 |
| 3 Results, lead | 149 | 0 | 30 | 0 | C8 |
| 3.1 Four analyses at a glance | 396 | 432 | 250 | 310 | C8, C10 |
| 3.2 Ignore carryover | 246 | 0 | 80 | 0 | Q3 |
| 3.2.1 CR2 (A2b) | 433 | 123 | 130 | 0 | C10, Q6 |
| 3.3 Model carryover, lead | 38 | 0 | 15 | 0 | C8 |
| 3.3.1 A3b | 599 | 353 | 300 | 260 | C4, C10 |
| 3.3.2 A4b | 510 | 0 | 380 | 0 | C10, absorbs equivalence (Q10), rewrite under A |
| 3.3.3 Wrong half-life or shape | 218 | 0 | 0 | 0 | C4, Q16, family 2 result to 3.4.1 |
| 3.4 Stress scenarios, lead | 73 | 0 | 20 | 0 | C8 |
| 3.4.1 Serial correlation and families 2 and 3 | 434 | 0 | 260 | 0 | decision I, C14 |
| 3.4.2 Dropout | 601 | 197 | 180 | 0 | C6, Q11, do not polish yet |
| 3.5 Extension studies, all | 1,964 | 657 | 250 | 0 | C4, Q5 |
| 3.6 Baseline row | 510 | 61 | 60 | 0 | C5, Q7 |
| 3.7 Calibration and coverage | 649 | 203 | 250 | 100 | C5, Q8 |
| 3.8 Which analysis to use | 689 | 389 | 0 | 85 | C17, Q3, Q10 |
| 3.9 Sample size | 647 | 222 | 250 | 130 | Q9 |
| 4.1 What each part changed | 799 | 0 | 300 | 0 | C11 |
| 4.2 Recommendation | 650 | 0 | 330 | 0 | C12, rewrite under A |
| 4.3 Limitations | 650 | 0 | 330 | 0 | absorbs R8, C1 |
| 4.4 Related approaches | 442 | 0 | 190 | 0 | Q13 |
| 5 Conclusions | 930 | 0 | 300 | 0 | C13, Q12 |
| **Total** | **18,317** | **4,396** | **7,460** | **1,695** | |

The targets sum to 9,155 words. The reserve to 10,000 is about 850. It is
for the text that decisions A and J add: the statement of where A4b
gains, the crossover caution, and the dropout numbers of the pending
rerun.

By part, prose falls from 1,646 to 950 in the Introduction, from 5,044 to
2,605 in Methods, from 8,156 to 2,455 in Results, and from 3,471 to
1,450 in the Discussion and Conclusions. Results take the largest cut,
because they hold the extension studies and three restatements of each
headline number.

## 8 Judgment calls

Each question gives a recommended answer and the words it removes. The
totals of section 1 assume every recommended answer.

**Q1. Notation table to the supplement?** Recommended: yes, as the first
section of the supplement, as paper 01 did. Removes 188 words.

**Q2. Terms table to 16 rows?** Recommended: yes, as in section 6. Beyond
the rows C19 retires, removes about 460 words.

**Q3. All A0b material to the supplement?** This covers the A0b
paragraphs of 3.2 (L1372 to L1392), the size-adjusted comparison of 3.8
(L2716 to L2755, already backed by Table S8), the A0b sentences in 3.4,
3.5 and 4.1 (R9), and Conclusion 1. The main text keeps one sentence in
2.5 and one in 3.2. Recommended: yes. A0b is not a candidate analysis,
and decision C removes the framing that made it the starting point.
Removes about 700 words.

**Q4. Demote A1b, or A1b to A3b, to the supplement?** Recommended: no.
The four analyses form the paired ladder of Table 6 and Figures 2 and 3.
A1b is the evidence that the working-covariance test is conservative
(K4). A3b is the benchmark against which the cost of selection is
measured. Demoting them would save about 400 words but leave A4b without
its comparators. Keep all four and cut their prose per C9 and C10.

**Q5. Extension studies to the supplement?** This covers the multiple
crossover in both forms, dropout on the previous outcome and on the
treatment block, the natural-course amplitude, and the scenario families
on the crossover designs (L1967 to L2373 except the graded study, which
C4 deletes). The main text keeps one paragraph of about 250 words. It
says that the crossover and multiple crossover gain little from modeling
carryover under any stress (K10), and that the other extensions leave
size and ordering unchanged. Tables 9, 10 and 11 move with the text.
Recommended: yes. Removes about 1,270 prose words and 575 table words.
The dropout parts are 'do not polish yet'.

**Q6. Heatmap figures 4 and 5 to the supplement?** Recommended: yes.
Figure 6 and Table 7 carry the design-dependent loss. The heatmaps also
carry the layout of Hendrickson et al.'s Figure 4 (L1415 to L1416), which
decision C does not need. Removes 160 words and about one page of
figures.

**Q7. The baseline-row section to the supplement?** The generated-visit
check (L2390 to L2418, Table 12) moves. Its assumptions (R8) become one
paragraph of Limitations. C5 has already deleted the technical note and
the 300-trial run. Recommended: yes. Removes about 450 words.

**Q8. Calibration and coverage: shorten in place?** Keep $\kappa$ in one
paragraph (A1b above one, CR2 near one, A4b below one at the alternative
with the selection's share of the variance), keep Table 13 with a shorter
caption, and move Figure 8 and the dropout and family-level $\kappa$
paragraph (L2485 to L2504) to the supplement. Recommended: yes. Moving
Table 13 too would save 100 more words, but the interval shortfall is in
the abstract and needs its table. Removes about 510 words.

**Q9. Sample size: keep a shortened section?** Keep L2759 to L2785 in
about 170 words, the size check at $N = 300$ and 600 in about 60 words,
and Table 16. Move Figure 9, the curve diagnostics (L2814 to L2827) and
the calibration at large $N$ (L2805 to L2812) to the supplement.
Recommended: keep shortened. SIM readers use planning numbers, and the
size check at large $N$ qualifies the recommendation. Removes about 460
words. Moving the whole section would remove about 650 more.

**Q10. Dissolve Section 3.8?** C17 moves the scoreboard and Q3 the
size-adjusted comparison. What remains is the equivalence of A4b's size
to A3b's (L2691 to L2700, Table 15). Move it into the size paragraph of
3.3.2 and delete the section. The recommendation sentence (L2708 to
L2714) is stated in 4.2 only. Recommended: yes. Removes about 490 words.

**Q11. Family 4 dropout table to the supplement?** Table 8 moves. The
main text keeps about 180 words: the two mechanisms, the size of A4b, A1b
below the band, and the fall in power with the rate. Recommended: yes.
Mark the text 'do not polish yet: numbers will change', because the
24-setting rerun with distinct seeds is pending (engine-null-rate-gap,
section 5). Removes about 450 words.

**Q12. Conclusions as four numbered points, or one closing Discussion
paragraph?** Four points of about 300 words follow plan-02 section 4.5.
They are that carryover costs power and not size, with a loss that
depends on the design, that CR2 gives a correctly sized test, that A4b is
recommended, with where it gains, and the limits. A closing paragraph of
about 150 words would save 150 more. Recommended: four points.

**Q13. Shorten Related approaches to about 190 words?** Keep Gärtner et
al., Liao et al., Blackston et al., Chen and Chen, and Schmid and Yang,
one sentence each. Group Tang and Landes, Daza, Wang and Schork, Percha
et al., Zucker et al. and the classical crossover references in one
citation sentence. Absorb the list of L979 to L988. Delete 'motivated a
paired-difference analysis in earlier drafts' (L3133 to L3134).
Recommended: yes. Removes about 250 words.

**Q14. Scenario families 2 to 4 in the main text?** Recommended: keep.
They are the robustness evidence (K9). They cost few words, because they
appear as columns of Figures 2 and 3 and Table 6 and in the short text of
3.4. Moving them would save about 450 prose words but leave the
recommendation tested on the base grid only.

**Q15. The sources-of-variation paragraph (L652 to L671)?** Keep it in
about 80 words: the baseline variance, no repeatable share, and the
consequence that power values are upper bounds. Drop the numerical walk.
Recommended: keep short. It ties the paper to Araujo, Julious and Senn
and to paper 01. Counted in C16.

**Q16. Delete the single-setting scenario runs?** Section 3.3.3 (L1758
to L1785) and L1014 to L1026 report one setting each of a four-fold
half-life misspecification and of a Weibull $k = 2$ decay, from a
separate run, with Tables S3 and S4. Family 2 covers the same kinds of
misspecification on a grid at $N = 35$ and 70. Plan-02 F7 asked only to
describe the reported settings correctly and fix the two captions. That
the family-2 grid contains each single setting is not verified. L1842 to
L1843 say that the Weibull $k = 2$ alternative at $c_{bm} = 0.25$ is not
in the printed family-2 table. Recommended: delete, after checking that
the family-2 output holds each setting, and state the family-2 result in
two sentences in 3.4.1. If the check fails, keep 3.3.3 in about 80 words
with Tables S3 and S4. Removes about 280 words.

## 9 The abstract

The abstract has 665 words in the source and must fall to 250 or fewer.
It should be written last, after decisions A and J and the dropout rerun.

| Part | Words | Content |
|---|---|---|
| Background | about 45 | the interaction test in aggregated N-of-1 trials, carryover attenuates it, the half-life is unknown, the question |
| Methods | about 70 | simulation under the tutorial's process with the correlation encoding, three designs, $N$, $c_{bm}$ and half-life ranges, 500 trials per setting, the four analyses in one phrase each, four scenario families |
| Results | about 90 | the loss carryover causes by design, CR2 restores size, the share A3b recovers, A4b's size against A3b and its gain over A2b where it gains |
| Conclusions | about 45 | recommend A4b in every design with its two cautions, the interval runs narrow, power values are upper bounds under the encoding |

Delete from the abstract: A0b (L138, L142 to L143), `corCAR1` (L133),
'five scenario families' (L132), the margin chosen after the results
(L153 to L154), sample-size numbers (L154 to L161), size at $N = 300$ and
600 (L165 to L167), the coverage value (L169 to L170), the advice on A2b
(L174 to L175, decision A), the range of power (L175 to L178), the
recovery claim (L180 to L182, decision D) and the prognostic pointer
(L183 to L187).

## 10 Supplement destinations

The supplement has no section numbers now. Its tables are S1 (A0b size),
S2 (selected half-lives), S3 and S4 (single-setting scenarios), S5 and S6
(families 2 and 3), S7 (sample size of A2b), S8 (size-adjusted power) and
S9 (size at large $N$). The plan adds or changes the following.

- New first section: notation (Q1).
- A0b section: absorbs the main-text A0b paragraphs and the
  size-adjusted comparison (Q3). Delete 'We did not use this project's
  vendored copy' (S70 to S76) under decision C.
- Stress scenarios: delete Tables S3 and S4 if Q16 is answered yes. Add
  Table 8 and its text
  (Q11).
- New section, further results: Figures 4 and 5 (Q6), the scoreboard
  (C17), Figure 8 and the family-level $\kappa$ text (Q8), the
  $\kappa$ root-mean-square note (C16), Table 12 and the generated-visit
  check (Q7).
- New section, extension studies: Tables 9 to 11 and their text (Q5).
- Sample size: Figure 9 and the curve diagnostics (Q9).
- New last section, software and data: the Reproducibility section, cut
  per decision H.

Supplement tables will be renumbered. Every main-text pointer to an S
number must be checked after the move.

## 11 Constraints

- **Cross-references to moved material.** Bookdown references cannot
  reach the supplement. Each becomes static text such as
  'Supplementary Table S10'. Found by grep: `sec-baseline-row` (L291,
  L503, L671, L747, L1206, L1977, L3006, L3057, L3261, L3379),
  `sec-extensions` (L1205, L3045, L3366), `sec-mco` (L3027),
  `sec-resp-dropout` (L3090), `sec-which` (L1208, L1391, L3362),
  `sec-calibration` where 3.7 shrinks (L1207, L1732, L2812, L2993, L3082,
  L3358), the figure references at L1414 (heatmaps), L2441 (Figure 8) and
  L2761 (Figure 9), and the table references at L364, L432, L1856, L2063,
  L2186, L2289, L2337, L2561, L2691 and L2903.
- **Cross-references to deleted material.** These are removed, not made
  static: `sec-corrections` (L621, L902), `sec-comparators` (L3384),
  `sec-graded` (L1782), `fig-graded` (L2085), `sec-part2-wrong` (L1203,
  L1796, L1803, if Q16 is answered yes) and `sec-parts-def` (L292).
- **Raw `\ref{}`.** Captions and the terms table use raw LaTeX
  references: L1267 (`stage3-coverage` in the Figure 8 caption), L1419
  and L1423 (`tab-ref-cell` in the heatmap captions), L2606
  (`tab-size-equiv` in the scoreboard caption) and L503. They break
  silently when the target moves.
- **Chunks feed inline R elsewhere.** A chunk cannot be deleted with its
  section if later text uses its objects. `stage3-numbers` defines `cg()`,
  used at L2903 to L2907 and L3179 to L3182. `ref-cell-compute` defines
  `c27()` and `pair27()`, used in 3.7. `rung3-numbers` defines
  `rec_txt()`, used at L2913 and L3186. `stage4-dropout-numbers` defines
  `g10n`, `g10a` and `kap`, used at L2486 to L2499. `which-numbers`
  defines `eq10`, used at L2977 and L3209. `ext-data` defines `mco_a4`,
  used at L3028, and `ext_size_all` (L1997), which pools the graded
  settings. The `stopifnot()` at L2031 to L2032 tests the graded settings
  and must go with C4. Run a full render after each move.
- **Moved text needs its chunks.** `supplement.Rmd` sources only
  `shared-data.R`. Text moved under Q5, Q7, Q8 and Q11 carries inline R
  from chunks local to the draft: `ext-data`, `ext-block`, `famco-data`,
  `stage4-dropout-numbers` and `baseline-row-data`. Those chunks move
  with the text. Objects used on both sides, such as `mco_a4` (L3028),
  `g10n`, `g10a`, `kap` and `c27()`, move into `shared-data.R`.
- **Numbers keep their MCSE.** Every rate or difference that stays keeps
  its Monte Carlo or paired standard error. A cut sentence takes its
  number with it, it does not leave a bare number behind.
- **Dropout is not polished yet.** L1848 to L1965, L2132 to L2227, Tables
  8 and 9, the dropout rows of Tables 10 and 11, L2485 to L2490, L3085 to
  L3095 and L3224 to L3229 get placeholder budgets only. Their numbers
  change with the pending rerun. The rerun also moves every pooled
  family-4 number in floats that stay: the family-4 panels of Figures 2
  and 3, the family-4 columns of Tables 6 and 15, the 'families 2 to 4'
  rows of Table 13, and every range or count 'across the four families'
  in the text and the abstract.
- **No rhetorical restructuring.** The plan keeps the current order of
  sections. It merges only where a cut leaves a stub: 3.3.3 into 3.4.1,
  3.8 into 3.3.2, 3.6 into 4.3. Plan-02's teaching order (section 4.5)
  coincides with several cuts, notably 3.8 to the supplement, 2.9 deleted
  and 3.6 into the Discussion, but this plan does not adopt its outline.
- **Style.** STYLE.md and NOTATION.md apply to every rewritten sentence.
  Run `perl tools/notation-lint.pl` on the edited draft.

## 12 Order of work

1. Settled cuts C1 to C19, with a render after each section.
2. The user's answers to Q1 to Q16, then the moves to the supplement,
   with static references.
3. Tightening of each section to the budget of section 7.
4. The rewrites under decision A, and the dropout text after the rerun
   (decision J).
5. The abstract.
6. A recount on the basis of section 2.

## 13 Evidence status

- Verified by running scripts: the prose count by section (Rmd text
  outside chunks, 18,317 words from the Introduction to the
  Conclusions), the float words from `draft.tex` (16 tables, 9 figures,
  4,396 words), the rendered count of 22,561 from `pdftotext` with line
  numbers and footers removed, and the front-matter, Declarations and
  Reproducibility counts.
- Verified by inspection: the heatmap cell text in the `pdftotext`
  output, the 42 rows of the terms table (the brief said 43), the 21
  rows of the notation table, and the cross-reference list (grep). Line
  numbers were read from the source. The edges of a range for a whole
  cut are approximate to a line or two.
- Inferred: that `draft.Rmd` is unchanged since the 10:16 render (line
  numbers match plan-02, but its file time is 16:06), and that the
  count differences of inline R and mathematics nearly cancel.
- Estimated: every saving in sections 3 and 8 and every target in
  section 7. They come from reading the source, not from edited text.
  Overlaps between settled cuts and judgment calls make the layer totals
  good to about 10 percent.
- Not measured: page fractions of floats, and the typeset page count.
  The 575 words per page rate is from paper 01.
- The section-count script in the scratchpad was replaced by a different
  version during this work. The counts above come from its earlier
  version and from two scripts written for this plan.

## 14 Decisions and merge with the independent review (2026-12-16 17:19 PST)

The independent review of 2026-12-16 (review/independent-review-2026-12-16.md)
read the draft without this plan. It reached the same verdict on length.
This section records the user's decisions and adds what the review found
that this plan lacks. Where the two differ, the decision is stated.

### 14.1 Decisions

a) **Names of the analyses.** The labels A0b to A4b are replaced by
descriptive names. The suffix b is dropped, because every main-text fit
includes the baseline row. Fits without it are described as fitted
without the baseline row.

| Label | Name in prose | Short form in tables |
|---|---|---|
| A0b | the random-intercept analysis | Random intercept |
| A1b | the on/off analysis | On/off, model SE |
| A2b | the robust on/off analysis | On/off, robust SE |
| A3b | the known-half-life analysis | Weighted, true $t_{1/2}$ |
| A4b | the selected-half-life analysis | Weighted, AIC $t_{1/2}$ |

The two groups are 'analyses with an on/off drug term' and 'analyses
with an exposure-weighted drug term'. The terms table notes that code
and data files use the old labels. Figure scripts that take legends from
data columns need a relabeling step.

b) **Reruns.** One batch, with a separate seed for every setting, is
running: the 24 dropout null settings, and the null settings at
$N = 300$ and 600. The dropout text (3.4.2) and the large-$N$ size text
wait for it. The report will be planning/null-rerun-separate-seeds.md.

c) **Terms and notation.** A 16-row terms table stays in the main text.
The notation table moves to the supplement. The review preferred to move
both.

d) **Judgment calls Q1 to Q16.** The recommended answer of section 8 is
adopted for each. Q12 keeps four numbered conclusions. The review
proposed one paragraph, and the plan's answer stands.

### 14.2 Additions from the review

**Correctness (fix before or during the cuts).**

- Conclusion 5 says the selected-half-life analysis leads in all but one
  dropout setting. It is below the robust on/off analysis in 8 of 12.
  Rewrite after the rerun.
- The $\rho = 0.9$ example called the largest gain is a loss. Correct
  it.
- The side analysis that selects on the interaction model is described
  but was never run. Delete the claim and the subsection.
- 'Five families' should be four. Check every count of families,
  settings and analyses.
- The large-$N$ size question belongs in the size section, not after the
  sample size. The Abstract and Conclusion 7 attribute it to the
  selected-half-life analysis in both discontinuation designs. Revise
  after the rerun.

**Mathematics.** The main text gets seven numbered displays: the outcome
equation, the decaying correlation in piecewise form (zero before first
exposure, $c_{bm}$ on drug, $c_{bm}\phi(t_{sd})$ off drug after first
exposure), the exponential decay, the estimand $\theta$, the analysis
model with $X$, $D_{bc}$, and the selection rule. The R formula display
is deleted. Three statements need adding or correcting:

- Every candidate half-life gives a model with the same number of
  parameters, so selection by AIC is maximum likelihood over the grid
  $\mathcal{T}$. Say so.
- The sample-size table is exactly proportional to $1/c_{bm}^2$. The
  statement that halving $c_{bm}$ quadruples $N$ follows from the fitted
  curve, not from separate simulations. Say so.
- The 'conditional mean' claim is restricted as the review describes.

The Weibull form, the root-mean-square form of $\kappa$, the dropout
hazards and the band probabilities move to the supplement.

**Floats, added to section 5.**

- Table 14 is deleted. Its coverage column is all dashes.
- Table 12 is never cited. It moves to the supplement.
- Figure 2 plots the random-intercept analysis although its caption says
  otherwise. Fix the caption or drop that analysis from the figure.
- A new Figure 1 shows the schedules of all paths of the three designs.
  The current Figure 1 shrinks.
- Figure 7 is empty because script 82 expects A1b to A4b and the data
  use A1 to A4. Decision D deletes it from the main text. If it is kept
  in the supplement, relabel and regenerate it.
- Floats are numbered in order of first citation. The captions of
  Tables S3 and S4 are fixed.

**Results order.** The Results follow the review's six sections, within
the budgets of section 7: size, power from modeling carryover, the cost
of selection and interval coverage, robustness (families 2 to 4 and the
extension designs in one summary table), the baseline row, and sample
size.

### 14.3 Conflict for the user

The review recommends the selected-half-life analysis only where a
half-life near or above one week is plausible in the Hybrid or OL+BDC
design, and the robust on/off analysis otherwise and in crossover
designs. Decision A recommends the selected-half-life analysis
everywhere. Section 5a of plan-02 already flagged a gain of about 1.1
points and the crossover preset's lack of identification for the
expectancy model. The rerun may change the evidence. This needs a
decision before the recommendation and conclusions are rewritten.

**Decision (2026-12-16).** Decision A stands: the paper recommends the
selected-half-life analysis everywhere. The text states two caveats with
their numbers: the average gain over the robust on/off analysis of about
1.1 power points, near zero in some designs, and the lack of
identification of the expectancy model in the crossover design. If the
rerun shows inflated size for this analysis at large $N$, the decision
is to be revisited.

### 14.4 Order of work, revised

1. Names of the analyses, with the figure scripts relabeled.
2. Settled cuts C1 to C19, and the corrections of 14.2.
3. Moves to the supplement under Q1 to Q16, with static references.
4. The seven displays, the new Figure 1 and the float renumbering.
5. Tightening to the budgets of section 7.
6. After the rerun: the dropout and size text, the recommendation
   under decision A or the conflict of 14.3, and the conclusions.
7. The abstract, then a recount on the basis of section 2.
