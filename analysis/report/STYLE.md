# Manuscript style: voice and terminology
*2026-10-27 17:32 PDT*

**Author.** pmsimstats team

**Scope.** Every manuscript under `analysis/report/` (papers 01 to
17). Symbols are governed by `NOTATION.md`; this file governs prose.
Where the two differ on a symbol, NOTATION.md wins. Where they
differ on a word, this file wins.

## 1. Voice

- Write short declarative sentences. One idea per sentence. Aim for
  15 to 20 words. Split any sentence over 30 words.
- Use standard American scientific prose. State the fact, the
  method, the result. Do not build up to a point; state it.
- No metaphors, no rhetorical questions, no "the price is", "buys",
  "earns its place", "travels with", "the natural suspect", "holds
  its size", "the cells that have lost their signal". Say what the
  number is and what it means.
- No em dashes. No semicolons joining clauses. No parentheses holding
  a clause; use a new sentence.
- Verbs: "we simulated", "the test rejected", "power fell". Prefer the
  active voice where the actor is the authors or the method.
- Numbers: give the value and its Monte Carlo standard error or the
  replicate count. Do not characterize a number ("small", "negligible")
  without the number beside it.
- Each Results subsection opens with what was done and what was
  found, in that order. No "What fails" / "Why" / "Remedy" headings;
  say "We extended the DGP to ..." and "Under the extension ...".

## 2. Framing of paper 01

Revised 2026-12-14. Paper 01 presents a generalized data-generating
process for simulating trials across designs and estimands. It draws
on background knowledge of the drug, the population, and the design,
and it is gated against covariance matrices that cannot exist. The
comparator is the conventional DGP of the statistics literature, not
any one published process. There is no failure or fix framing.

- Cite Hendrickson et al. (2020) only as a reference, like any other
  paper in the literature: for a specific idea (such as the
  decomposition of the response into components) or for parameter
  values. Do not write "the original DGP", "the extended DGP", or "the
  published process", and do not narrate their code.
- Name each option by what it does: "a correlation that is constant
  after first exposure", "a matrix that is repaired when not positive
  definite". Do not attribute options to a source.
- Call the recommended process "the refined DGP", defined on first use.
- Report the comparison tables as what each element of the DGP
  changes, with the numbers.

The rows of the terminology map below that point to "the original
..." or "the extended DGP" do not apply to paper 01; use the
descriptive terms above instead.

**Paper 01 vocabulary (2026-12-16).** Paper 01 departs from the map
below in these respects. The map still governs the other papers until
each is revised (see `02-carryover-sensitivity/planning/`).

- "Process" means one latent, additive part of the outcome: the drug
  response, the placebo response or the natural course. It replaces
  "component". Write "data-generating process" in full; do not use the
  abbreviation DGP. Do not call the recommended process "the refined
  DGP" (the bullet above is superseded for paper 01).
- "Gaussian" replaces "normal", except in "normal approximation" and
  "joint normality".
- "Natural course" names the third process ($TV$), in place of
  "time-varying component".
- Correlations: "serial correlation" (one process at two visits; its
  kernel is first-order autoregressive or compound symmetry);
  "same-visit cross-process correlation" ($c_1$); "lagged cross-process
  correlation" ($c_\times$) and the cross-process form (separable,
  decaying or constant); "correlation structure" for these together;
  "biomarker-response correlation"; "prognostic correlation".
- "Repeatable share" replaces "persistence": the share of a process
  variance that is the same at every visit for a participant.
- Senn's sources of variation (between treatments, between
  participants, participant-by-treatment interaction, within
  participants) name derived quantities only, never the process
  standard deviations.

## 3. Terminology map

Use the term on the right in prose. The term on the left may appear
only as a stored data label or code identifier, in backticks, and
must then be listed in the paper's glossary.

| Avoid | Use |
|---|---|
| coupling, biomarker coupling, $c_{bm}$ coupling | biomarker-response correlation; the correlation between the biomarker and the drug response |
| graded coupling, graded rule | decaying correlation; a correlation that decays after discontinuation at the carryover half-life |
| step coupling, step rule, published coupling rule | the original rule; constant correlation after first exposure |
| coupling gap | on/off correlation difference (the on-drug correlation minus the mean off-drug correlation) |
| ceiling, coupling ceiling, $c_{bm}^*$ | largest feasible correlation; feasibility bound |
| prognostic coupling | prognostic correlation (correlation of the biomarker with a component other than the drug response) |
| covariance binding, covariance moderation, covariance-based encoding | the correlation encoding of the interaction (define once: the interaction is a correlation between the biomarker and the drug response that is present on drug and absent off drug) |
| mean moderation | the mean-shift encoding |
| anchored carryover | carryover that decays from the last on-drug mean |
| the published recursion, compounding carryover | the original carryover rule (define) |
| the published process, RH's process | the original DGP |
| the refined process | the extended DGP (define once; keep "refined" only in code and data labels) |
| RH | Hendrickson et al.; after first use, "the original DGP" or "the original analysis" |
| separable AR(1), Kronecker | keep; define once as "the same first-order autoregressive correlation for every component, with a between-component correlation of $c_1$ times that autoregressive correlation at every lag" (corrected 2026-12-16: the between-component correlation is not constant across lags) |
| expectancy, expectancy response, PB | placebo response; placebo-response component; expectancy is acceptable when defined as the participant's probability of being on drug by design |
| natural course, natural history, TV | time-varying component |
| drug response, BR | drug-response component |
| gap-fill study | supplementary study |
| warp-speed bootstrap | single-resample bootstrap |
| strawman, straw-man stress test | stress test |
| calibration ratio $\kappa$ | keep with definition: mean model standard error divided by the empirical standard deviation of the estimates |
| oracle half-life | the true half-life (known to the analyst in that stage) |
| size restoration | the increase in power from correcting a conservative test |
| the four-fold interaction penalty | an interaction test needs about four times the sample of a main-effect test |
| process, machinery, construct, construction | DGP, design, correlation matrix, as appropriate (not paper 01, where "process" is a latent part of the outcome; see section 2) |
| stage closes with a decision | the stage ends with the choice made and the reason |
| prog-PB, prog-TV-const, prog-BL, prog-TV-grow | spell out on first use (a biomarker correlated with the placebo response, with the natural-history component, with baseline severity); keep the label in backticks only where the data use it |
| Hybrid design | keep; define on first use as open-label titration, blinded discontinuation, then a brief crossover |
| OL+BDC, CO | spell out on first use |
| E9, E9b | the paired-difference statistic; define |
| G1 to G9, E0, F1, F1A0B | keep as analysis codes; the table defining them is the glossary entry |

## 4. Glossary

Every manuscript carries a "Glossary" section before the
Abbreviations. It defines, in one sentence each, every term from the
"Avoid" column that still appears in a table or data label, every
analysis code, every design name, and every project-specific quantity
($c_{bm}$, the on/off correlation difference, the feasibility bound,
$\kappa$, the half-life policy value). The glossary is the only place
a project term may be explained; the prose uses the standard term.

## 5. Checks before rendering

- `grep -n -i "coupling\|ceiling\|graded\|anchored\|gap-fill\|warp\|strawman\|RH's\|refined process\|published process"` on the Rmd. Each hit must be in a code chunk, a backticked label, or the glossary.
- `perl tools/notation-lint.pl` clean.
- No sentence over 30 words in the Abstract.
