# Paper 02: plan to carry over the improvements made to paper 01
*2026-12-16 08:11 PST*

pmsimstats team

## 1 Purpose

Between 2026-12-09 and 2026-12-16 paper 01 changed in four ways. Its
numbers now come from gxn1. Its data-generating process was restated as a
sum of latent processes with their own clocks. Its abstract was rebuilt
around one message. Its vocabulary was made consistent, with a rule and a
lint list against shorthand. Paper 02 cites paper 01 as its companion for
the data-generating process and has had none of these changes. This plan
lists what paper 02 needs, in what order, and what must be decided first.
It changes no file.

## 2 Where paper 02 stands

The facts below come from reading the files on 2026-12-16 unless marked
otherwise.

- **Two sources.** `report.Rmd` (2,970 lines, 13 December) is a bullet
  outline with about 1,000 bullet lines. It is not tracked by git.
  `draft.Rmd` (3,378 lines, 10 December) is the tracked prose version. The
  two differ in about 3,500 lines. The README still calls `report.Rmd` the
  single maintained source, and its opening scope list (Architecture B,
  E2 against E3, 216 cells) predates the A0b to A4b refactor described at
  its end.
- **Code base.** The base grid, scenario families and most extension
  studies were run with `analysis/scripts/carryover-sensitivity/
  simulation-core.R` in pmsimstats-ng. Only the two block-dependent dropout
  variants were run in gxn1. Since 2026-12-14 new manuscript numbers come
  from gxn1 only.
- **Agreement with gxn1.** A gxn1 run of the 24 dropout cells agreed with
  the stored rejection rates on average (48 comparisons, mean difference
  $-0.0003$, largest $|z| = 2.27$). The stored null rates average about
  0.04 and the gxn1 rates about 0.05 (report lines 1529 to 1541). That
  difference is not explained.
- **gxn1 can run the analyses.** `analysis_preset()` in
  `gxn1/R/analysis-spec.R` has presets `a0b`, `a1b`, `a3b`, `a4b` and
  others, CR2 inference, and AIC selection of the half-life on the model
  without the interaction (`halflife = 'aic_null'`). Whether each preset
  matches the stored analysis of the same name was checked only for the
  dropout block.
- **Data-generating process.** Paper 02 uses a biomarker-response
  correlation of $c_{bm}\phi(t_{sd})$: full on drug, decaying after
  discontinuation, zero before first exposure. Paper 01's default is now the
  proportional profile, in which the correlation follows the drug-response
  mean and so rises with time on drug. Paper 02's rule appears to be paper
  01's decaying profile [verify against `spec_construct()`].
- **Effect size.** Paper 02 uses $c_{bm} = 0.45$ (34 places). Paper 01's
  examples use 0.25, and its feasibility bound is 0.618 under its settings.
  The bound for paper 02's designs under paper 01's process has not been
  computed.
- **Lint.** `notation-lint.pl` reports 3 uses of 'normal' and 4 of
  'reference distribution' in `report.Rmd`. The supplement is clean.
- **Counts of terms that paper 01 has since replaced or banned**
  (`report.Rmd`, then supplement): 'cell' 217 and 32; 'DGP' 18 and 2;
  'Part 1' or 'Part 2' 28; 'published' 36 and 3; 'Hendrickson' 21 and 2;
  'starting process' or 'starting analysis' 12 and 4; 'companion paper' 13
  and 1; 'patient' 67 and 5, against 'participant' 5; 'within-component'
  and 'cross-component' in the data-generating section.
- **Front and back matter.** The glossary is at the end (line 2713). There
  is no notation table or terms table at the start.

## 3 What paper 01 changed and what paper 02 needs

| Paper 01 change | State in paper 02 | Action |
|---|---|---|
| Numbers from gxn1 only | Mostly pmsimstats-ng | Rerun in gxn1 (section 4.2) |
| Proportional profile as default; $c_{bm}$ as the peak correlation | Decaying profile at 0.45 | Decide the profile and the value of $c_{bm}$ (section 6) |
| Anchored carryover only | Anchored | None |
| Non-positive-definite matrices refused | Refused | None |
| Pre-exposure setting (`pre_exposure`) in question | Correlation zero before exposure; drug-response variance before exposure not stated | Follow paper 01's decision |
| Hendrickson et al. cited only as a reference; no original against extended contrast | 'starting DGP', 'commit 58b32a9', 'published' | Decide whether the rule extends to paper 02 |
| Outcome as a sum of latent processes, each with a clock, curve, standard deviation, serial correlation and repeatable share | 'components', 'within-component', 'cross-component' | Restate the data-generating section in paper 01's terms and cite it |
| 'Data-generating process' in full; 'Gaussian'; 'natural course' | 'DGP', 'normal', 'natural history', 'time-varying' | Terminology pass (section 4.4) |
| Correlation names (story-12): serial correlation, same-visit and lagged cross-process correlations, correlation structure, prognostic correlations | 'within-component correlation', 'serial correlation' mixed | Same pass |
| Senn's variance components; repeatable share | Absent | Add one paragraph; it bears on the caveat that power values are upper bounds |
| Shorthand rule and lint list | 'cell', 'Part 1', 'starting analysis', 'set 1', 'companion paper' | Same pass |
| Notation and terms tables at the start | Glossary at the end | Move and extend |
| Abstract around one message, 250 words | Bullets, about 600 words | Rewrite (section 4.3) |
| Closed forms checked against Monte Carlo | None | Add a check where a closed form exists (section 4.5) |
| IMRaD numbering | Simulation design, Results, Discussion | Keep the ADEMP layout inside Methods; confirm top-level names |

## 4 Workstreams

### 4.1 Settle the source and the scope

1. Decide whether `report.Rmd` (bullets) or `draft.Rmd` (prose) is the
   source. The bullet file is newer and untracked. Commit whichever is kept
   before any edit, so changes can be reviewed against it.
2. Update the README scope list.
3. Settle the target journal. Abstract length, structure and the use of
   'participant' depend on it. `docs/legacy/60` planned *Trials* for papers
   01 and 02. Paper 01 has since moved to *Statistics in Medicine*.

### 4.2 Align the data-generating process and rerun in gxn1

This is the critical path. Every number in Results depends on it.

1. **Explain the null-rate difference.** Stored 0.04 against gxn1 0.05 in
   the dropout block. Compare one base-grid null cell in both engines with
   the same seed and 2,000 trials. Find the source before any rerun.
2. **Reproduce in gxn1 under paper 02's current process.** Run the base
   grid at a reduced replicate count, with the decaying profile and $c_{bm}
   = 0.45$, and compare with the stored rates within two Monte Carlo
   standard errors. This confirms that the gxn1 presets match A0b to A4b.
3. **Check feasibility.** Compute the feasibility bound for $c_{bm}$ in
   each design of paper 02 under paper 01's process, with gxn1.
4. **Decide the process** (section 6, decisions a and b).
5. **Run a timing pilot.** A4b refits the model over a grid of half-lives
   in each trial, so its cost dominates. Time one cell on a simulation host
   and estimate the full run before committing hosts.
6. **Rerun** the base grid, the scenario families and the extension
   studies in gxn1 on the simulation hosts, with seeds and versions
   recorded. Containers and local sessions do not give identical draws, so
   analyses compared trial by trial must run on the same platform.
7. **Regenerate** tables and figures through the existing scripts, pointed
   at the new output. Update `shared-data.R`.

If the proportional profile is adopted, the ranking of the analyses may
change. Under that profile the correlation rises with time on drug, which
neither the binary drug indicator nor the exposure-weighted predictor
models. Paper 02's results should be described only after the rerun.

### 4.3 Rebuild the abstract around one message

Draft the message first as two or three bullets, as was done for paper 01.
A candidate from the current Results: when the half-life is unknown, the
analysis that chooses it by AIC on the model without the interaction kept
its size and gained power over the binary indicator with CR2, mainly at
half-lives of a week or longer. The analysis still recovers only part of
the power that carryover removes, so the design must supply the rest. Fix
the message after the rerun, then write the abstract to the journal's
limit.

### 4.4 Terminology and shorthand pass

Apply paper 01's rules with exact-match scripts that write nothing if any
replacement fails.

- 'DGP' to 'data-generating process'. 'normal' to 'Gaussian', keeping
  'normal approximation' and 'joint normality'.
- 'component' to 'process' for $BR$, $PB$ and $TV$. 'natural history' and
  'time-varying' to 'natural course'.
- Correlation names as in story-12 of paper 01.
- 'cell' (249 uses) to 'setting', or to 'row' or 'entry' where a table is
  meant. 'The 30-cell grid' needs a defined name, for example 'the base
  grid of 30 settings'.
- 'Part 1' and 'Part 2' to plain descriptions: 'analyses that ignore
  carryover' and 'analyses that model carryover'.
- Analysis labels A0b to A4b: keep them, since they are defined in a table,
  but drop the suffix b if every analysis has the baseline row. Restate the
  meaning of a label when it is used more than one section from its
  definition.
- 'companion paper' to a citation of paper 01 by title.
- 'starting process', 'starting analysis', 'set 1', 'published' and
  'commit 58b32a9': depend on decision c.
- 'patient' or 'participant': one word throughout, matching paper 01.
- Add paper 02's recurring shorthand to the lint list once found.

### 4.5 Content carried over from paper 01

1. **Data-generating section.** Replace the four-point contrast with the
   starting process by a short statement of paper 01's process, with the
   settings that paper 02 uses and a citation.
2. **Notation and terms tables** at the start, consistent with paper 01's
   tables. Move the glossary entries into the terms table.
3. **Variance components.** One paragraph using Senn (2016). With a
   repeatable share of 0 for the drug response, the only stable individual
   response is the part the biomarker carries. This gives the reason for the
   current caveat that power values are upper bounds.
4. **Closed-form checks.** The likelihood-based analyses have no closed
   form. The paired-contrast estimator of the interaction does, and gxn1
   computes its expected value and variance. Report it beside A3b in the
   base grid as a check on the size of the attenuation that carryover
   causes.
5. **Cross-references to paper 01** by section title, checked after paper
   01 is final.

### 4.6 Prose

If the bullet file is the source, convert it to prose in the project voice
after the rerun and the terminology pass, one section at a time, keeping
every number as inline R. If the author writes the prose, provide the
bullets with the terminology already fixed.

### 4.7 Checks

After each workstream: render `report.Rmd` and `supplement.Rmd` with
`tools/render.sh`, count unresolved references in the PDF, run
`notation-lint.pl`, and keep the inline checks of the paired contrasts and
reproduced summaries (the `stopifnot` chunks) passing. Read the rendered
pages of any rewritten section.

## 5 Order

| Step | Work | Depends on | Rough cost |
|---|---|---|---|
| 1 | Decisions of section 6; source file committed | none | one session |
| 2 | Null-rate difference explained; gxn1 reproduction at reduced replicates; feasibility bounds | 1 | one to two sessions plus host time |
| 3 | Timing pilot, then full rerun on simulation hosts | 2 | host time unknown until the pilot |
| 4 | Terminology pass and tables (4.4, 4.5 items 1 to 3) | 1 | one session; can run during step 3 |
| 5 | Tables, figures and Results text regenerated from the rerun | 3 | one to two sessions |
| 6 | Message and abstract; Discussion and Conclusions revised | 5 | one session |
| 7 | Prose conversion, if chosen | 4, 5 | several sessions |
| 8 | Supplement, README, final checks | all | one session |

The terminology pass can start at once, because it does not depend on the
rerun. Results and the abstract should wait for it.

## 6 Decisions needed

a) **Profile of the biomarker-response correlation.** Keep paper 02's
decaying profile, which paper 01 still offers as an option, or move to
paper 01's default proportional profile. Keeping it limits the rerun to a
change of engine. Moving makes the two papers use one process, but may
change the ranking of the analyses.

b) **Value of $c_{bm}$.** Keep 0.45, or use paper 01's 0.25, or both. Paper 01
defines $c_{bm}$ as the largest biomarker-response correlation over the
trial, so the two papers' values should be defined the same way.

c) **Hendrickson et al.** Extend paper 01's rule, citing them only as a
reference, to paper 02. Paper 02 now contrasts its process with theirs and
names their commit.

d) **Source file.** Bullets or prose, and who writes the prose.

e) **Journal.** *Trials*, *Statistics in Medicine*, or another.

f) **Scope of the rerun.** Everything in gxn1, or the base grid and
scenario families in gxn1 with the extension studies kept from
pmsimstats-ng and labeled as such.

## 7 Evidence status

Inspected: the file sizes, dates, headings, term counts, the
data-generating section, the gxn1 analysis presets and the stated gxn1
agreement. Not checked: that the gxn1 presets reproduce A1b to A4b outside
the dropout block; the correspondence of paper 02's rule to paper 01's
decaying profile; the feasibility bound for paper 02's designs; the run
time of a full rerun.
