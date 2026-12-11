---
geometry: left=0.85in,top=0.8in,bottom=0.8in,right=0.85in
fontsize: 10pt
header-includes:
  - \linespread{1.15}
  - \setlength{\parskip}{0.3em}
---

# Submission readiness of the 17 manuscripts

*2026-12-10 17:54 PST*

**Author.** pmsimstats team

**Purpose.** This document states how far each of the 17 manuscripts
under `analysis/report/` is from journal submission as of 2026-12-10.
It records what blocks each paper and what clearing the block would
cost. It also judges the set as one body of work. It supersedes
`docs/75-manuscript-readiness-assessment-2026-11-09.md`, which covered
15 papers. Papers 16 and 17 appear in an assessment for the first time.

## Method and evidence

Six read-only audits ran in parallel, one per group of papers: 01 to
03, 04 to 06, 07 to 09, 10 to 12, 13 to 15 and 16 to 17. Each audit
followed `docs/66` and covered five dimensions: coherence (within the
paper and within the set of 17), accuracy, staleness, style and
readiness. The audits did not edit, rerun or render anything. They did
read stored `.rds` and `.csv` files, run `grep` and `git log`, and run
`perl tools/notation-lint.pl`. The full audit texts are scratch files in
the session scratchpad and are not part of the repository.

- **Referee reports.** Papers 01 to 14 have a referee report. Papers 15,
  16 and 17 have none. No new referee pass ran (the `--referee` flag was
  not given).
- **Evidence labels.** A number is 'verified' when the audit loaded the
  stored file and compared it. It is 'inspected' when the audit read
  source or a diff. It is 'inferred' when it follows from a pattern.
  Where this document says nothing, the claim is the audit agent's own
  report.
- **My own checks.** I confirmed four load-bearing claims directly. The
  `RESULTS-PENDING` marker at line 676 of paper 03 exists. The corrected
  study for paper 03 is stored in
  `analysis/data/latent-class-mixture-application/published/`. The
  published-set rerun for paper 10 is stored in
  `analysis/scripts/carryover-sensitivity/output/paper10-published/`.
  The working tree holds uncommitted changes to papers 01, 02 and 16.
  I did not recheck the other findings.
- **What was not done.** Journal author instructions were not checked.
  Literature attributions were not checked against the sources. Several
  hard-coded numbers were not recomputed, and the audit texts list them.
  Sentence counts come from a regular-expression splitter, so equation
  text inflates some counts.
- **Paper 01 moved during the audit.** Its `report.Rmd` was edited at
  17:44 and went from 934 to 924 lines. The style counts for paper 01
  use the 17:44 version. Other findings for paper 01 may describe the
  earlier text.

**Style precedence.** `STYLE.md` governs manuscript prose. Where
`STYLE.md` and `/use_rgtvoice` differ on a limit, the stricter limit
applies. Clause count and plain wording come before sentence length.
Style is rated 'major issues' when more than 10 percent of sentences
exceed 30 words, when any Abstract sentence exceeds 30 words, or when
avoided terms appear throughout the prose. This threshold is a rule of
thumb, not a standard. The scope line of `STYLE.md` still reads
'papers 01 to 14'. It is a stale side file, and this assessment applies
the file to all 17 papers.

## Grade scale

- **A** submittable after copy-edit.
- **B** minor revision.
- **C** major revision, no new simulation.
- **D** needs new or rerun simulation.
- **E** incomplete draft (results section empty or pending).

A grade in parentheses applies if an optional or contested analysis
turns out to be required. The grades are the assessors' judgment.

## Summary

Coherence is shown as internal/set. Each cell holds S (sound), m (minor
issues) or M (major issues).

| Paper | Short title | Target | Grade | Previous | Coher. | Acc. | Stale | Style | Effort to submit |
|---|---|---|---|---|---|---|---|---|---|
| 01 | DGP choices for crossover simulation | none (SiM assumed) | C (D) | B | m/M | S | m | M | 1 to 2 wk, plus 3 to 5 d if the ladder is run |
| 02 | Analyses under carryover | SiM | B | B | m/M | S | m | m | 4 to 6 d |
| 03 | Latent-class and mixture models | none | E | E | M/M | M | M | m | 1 to 1.5 wk, no new simulation |
| 04 | Main-effect pilot | SiM or Trials | B (D) | B (D) | m/m | S | m | m | 1 to 2 d, plus referee |
| 05 | Hybrid design sensitivity | SiM | D | D | m/m | S | m | m | 3 to 4 d, plus engine fix and rerun |
| 06 | Component decomposition | SiM | C (D) | C (D) | m/M | m | M | M | 7 to 10 d |
| 07 | Response-curve family | SiM note | B | B | m/m | m | m | M | about 1 d |
| 08 | Test-procedure choice | SiM | B | B | m/M | S | m | m | 1 to 2 d |
| 09 | Informative dropout by design | SiM or Trials | B (Trials), D (SiM) | B/D | m/m | S | m | m | 1 to 2 d |
| 10 | Interaction-test calibration | SiM (implied) | D | C (D) | S/M | M | M | m | 3 to 5 d, plus about 2 d for an A4b arm |
| 11 | Dual-channel DGP | SiM (assumed) | C | C | m/m | m | m | m | 2 to 3 d, plus about 1 d on the host |
| 12 | Closed-form design efficiency | SiM note | D | D/E | M/M | M | M | M | about 1 wk, or fold into 01 |
| 13 | Two-component DGP, drop PB | none | D | D/E | M/M | M | M | M | 3 to 4 d with 14, plus 2 to 4 host hours |
| 14 | Two-component DGP, drop TV | none | D | D | M/M | M | M | M | shared with 13 |
| 15 | Prognostic biomarker | none | C | D | m/M | m | m | m | 3 to 5 d, then referee |
| 16 | Missing-data process | none (SiM CSL) | C (D) | none | m/m | m | m | m | 1 to 2 wk |
| 17 | Analysis models beyond A4b | none | E | none | M/m | m | m | m | 1 to 2 wk after runs finish |

**Grades that changed since docs/75.**

- Paper 01 fell from B to C. It was rewritten on 2026-12-03 and 12-04
  and revised daily since. No referee has read this text, and a
  2026-12-06 review named ten major issues. The numbers reproduce. The
  recommended analysis (A4b) was not run across the matrix, and that
  point would move the grade to D if a referee requires it.
- Paper 10 fell from C (D) to D. A published-set rerun already stored
  in the repository gives a different answer to the question the paper
  asks (see paper 10 below).
- Paper 15 rose from D to C. The biomarker-by-time block that blocked
  it now runs and is stored, and 64 render-time claims hold.
- Paper 13 moves from D/E to D. The data path was repaired. The audit
  found four statements in its Conclusions that its own data contradict.
- Paper 12 is graded D, not D/E. Its results exist, so grade E does
  not apply. It has no Abstract, and its validation script cannot run
  on the stored file.
- Papers 16 and 17 are graded for the first time.

**Reconciliation.** I checked each proposed grade against the audit
findings. No grade contradicted its own findings. Two judgment calls
deserve notice. Paper 07 is graded B although style is rated major,
because the style defects are prose only and cost about a day. Paper 09
carries two grades because the venue is undecided and the audit judged
the paper adequate for a *Trials* methods note and thin for SiM.

**Re-referee.** The audits recommend a new referee pass for papers 01,
02 (short), 04, 05 (after the engine fix), 06 (after integrating the
published-set reruns), 07, 08, 09, 10 (after rewrite), 11 (short), 13
and 14 (after rewrite), 15, 16 and 17. Paper 03 should wait until its
Results are written. Paper 12 should wait for a rebuild.

## Paper-by-paper assessment

### Paper 01. Simulating crossover-type designs with anticipated carryover

The title page still carries an earlier title ('Two Architectures ...'),
and the title exists in four versions across the set. The Results are
current: the stored closed-form tables are dated 2026-12-10, and every
checked table reproduces (Table 1, Table 4, the treatment-effect biases
and the Section 6.3 sample sizes). The 2026-11-05 referee report reviewed
a manuscript that no longer exists.

Open items from the two reviews:

- The recommended analysis A4b was not run across the matrix (needs new
  simulation).
- The reporting checklist is untested.
- Two rho settings for planning were dropped, so planning rests on
  rho = 0.8.
- The manuscript carries a 'not for circulation' banner and three
  `[verify]` marks.
- It has no Declarations, no Glossary or Abbreviations and no code DOI.
  The Abstract has 307 words against a limit of 250.
- Hendrickson is named about 25 times, where `STYLE.md` asks for one
  citation in the Background.

The treatment-effect findings rest on a paired contrast that the authors
say they would not use. Narrowing the claim removes that risk. Running
the ladder removes it more convincingly. Grade C (D), judgment.

### Paper 02. Comparing analyses of the interaction under carryover

This is the most defensible of the first three papers. Every checked
number reproduces from stored with-row output. The recommendation is
limited to the test, the Hybrid design and a predictive-only biomarker.
The remaining defects are packaging:

- The Figure 8 caption says coverage 'was not recomputed with the
  baseline row'. Section 3.7 and Table 11 do compute it with the row.
- One sentence about a patient-specific trend in Section 4.1 refers to a
  family that was removed.
- Section 2.3 and the Table 1 caption disagree about whether the
  parameter values match the companion paper.
- The cover letter and title page describe an older paper, and the cover
  letter says 'do not send'.
- Declarations read 'To be completed'. The manuscript runs to about
  16,600 words and 55 pages. The Abstract has 353 words.
- The source is uncommitted, and it reads an untracked folder
  (`extensions-baseline/mco4/`).

Grade B, judgment. It needs a short second read after the restructure.

### Paper 03. Latent-class and mixture-model formulations

The unfinished part is done. The corrected study ran under the published
parameter set (null 2,000 replicates, alternative 1,000) and is committed
in `published/referee-rerun-null/` and `-alt/`. The manuscript reads a
path that does not exist, so it prints that the study 'has not
completed'. The `RESULTS-PENDING` marker remains at line 676.

The stored results do not match what the draft anticipated. The
single-resample bootstrap test rejects 0.088, 0.136 and 0.200 of true
nulls at N = 35, 70 and 140. The within-class Wald test rejects about a
quarter. The linear mixed model with CR2 holds its size (0.046 to 0.052)
and has the best power at N = 70. The paper also cites the 15.4% and
6.9% figures to paper 01, which no longer holds them. The remaining work
is writing, not simulation. Grade E, movable to C once the Results are
written from the stored runs. This is judgment.

### Paper 04. Main-effect pilot, N-of-1 versus parallel group

A small, correct pilot. Every Abstract number reproduces from job 45 and
the closed form. All eleven findings of the 2026-10-28 report are
addressed or partly addressed, and the RNG and inference statements now
match the code. The problems are outside the statistics:

- The cover letter describes the retracted study and addresses SiM. The
  title page gives a word count from 2026-05-08, and the README still
  says the tables are `RESULTS-PENDING`.
- The text narrates its own revision at five places.
- The venue is undecided (SiM or Trials).
- The contribution is narrow: the simulation confirms a known variance
  formula under a linear DGP.

The 10-28 report reviewed a superseded manuscript, so the pilot has never
been refereed. Grade B (D), judgment.

### Paper 05. Hybrid design sensitivity

A careful sensitivity study whose prose is generated from stored
artifacts. The Hybrid-versus-parallel-group findings reproduce (power
0.778 against 0.798). One structural defect is disclosed and unresolved:
the engine lacks the baseline-to-follow-up term. As a result, the
alternating design (Type I 0.094) and the crossover (0.148) are not
comparable with the Hybrid. The engine also compounds carryover, uses
c_1 = 0.1 and rho = 0.3, and the manuscript holds internal decision
notes. The power values under the variance sweep differ slightly from
the audit's recomputation (probably pooling of two blocks, inferred).
Grade D until the engine is fixed and the sweeps rerun. Narrowing the
paper to Hybrid versus parallel group would move it to C.

### Paper 06. Three-component decomposition

The argument is sound and better supported than in June. The identity
predicts the sign of the displacement on every design, and F1 removes it
within 2 MCSE in 21 of 22 corrected cells. The paper is not ready:

- Its stored results come from a fixture parameter set that `docs/70`
  judged unfounded. Published-set reruns are tracked and unused.
- It quotes a result of paper 07 that paper 07 has retracted, and it
  cites paper 03, which is incomplete.
- It runs to about 18,100 words against a limit near 8,000.
- 26.8% of its sentences exceed 30 words, and it holds seven rhetorical
  questions.
- It overlaps paper 15 on biomarker contamination and does not cite it.

Grade C (D). A Study 3 rerun or a c_1 = 0.2 requirement would move it to
D. Judgment.

### Paper 07. Response-curve family

The rebuild retracted the old headline, and the supported result is
clean: Gompertz and logistic agree in all 1,000 seeds, and tanh costs
about 0.010 power. Four defects remain. The pooled null MCSE of 0.0020
is about 0.004 once shared seeds are counted, so '6.7 standard errors
below nominal' is about 3.3. The discontinuation weeks (18 or 19) are
wrong against the driver (through week 18 and 17). The Discussion says
three on-drug visits at saturation, where the design has four. Avoided
terms such as 'covariance moderation' and 'natural-history' run through
the prose. Grade B, unchanged. Style is rated major because of the
vocabulary, which is a prose-only repair.

### Paper 08. Test-procedure choice

The numbers are sound and traced to stored output. The weak point is
the series. The mechanism sentence ('working-covariance calibration
defect') appears in the Abstract, the Conclusions and the cover letter,
and paper 10, which 08 cites for it, finds the opposite cause. The paper
still names G9 where the series now uses A4b. The side files are stale:
the cover letter and title page say five procedures where the manuscript
runs six, and the title page says 40 cells where the stored run has 56.
The author line differs between the title page and the Rmd. Grade B,
unchanged. A required A4b or F1 arm would move it to D.

### Paper 09. Informative dropout and design choice

The mechanism, estimand and numbers are correct and traceable. The paper
says plainly that it covers one parameter point. The Abstract has about
414 words. The title page says 500 null replicates where the run used
1,000. The cover letter has `[TODO]` reviewer slots. Paper 16 says paper
09 should cite it, and the edit has not been made. The paper does not use
the series' recommended analysis. Grade B for *Trials*, D for SiM.

### Paper 10. Interaction-test calibration

The paper repaired every point that text could repair on 2026-10-29. It
then fell behind the project. It reads the retired 'simcore2026' runs.
The published-set rerun is stored and unused. Against that rerun
(verified by the audit):

- Exact kappa with a correct mean is 1.042 (manuscript: 1.006).
- The fitted-mean kappa is 1.061, so mean misfit explains about a third
  of the excess and not most of it.
- CR2 size is 0.044, 0.043 and 0.044.
- Power at c_bm = 0.45 is 0.473, 0.551 and 0.474 (manuscript: 0.790,
  0.872 and 0.788).

The CR2 result is robust across both parameter sets. The explanatory
claim, which is the paper's contribution, is not. Paper 08 cites paper 10
for the opposite cause. The manuscript states that 'each run records the
git commit', but the stored field is empty, and it quotes paper 08's
older numbers. Grade D. Rewriting from the stored rerun costs 3 to 5
days, and an A4b arm adds about 2 days.

### Paper 11. Dual-channel DGP

The cleanest of papers 10 to 12. The rerun passes a draw-for-draw gate,
and every checked Abstract number reproduces (power 0.818 and 0.723 at
the Hybrid cell). The weaknesses are about contribution. Paper 01
Section 3.6 now states the same equivalence, and papers 13 and 14 cite
paper 11 as a 'third place' that paper 11 says it is not. The text
narrates its own revision and calls G9 the recommended analysis, which
papers 01 and 02 no longer do. The Abstract says the model 'matched every
combined cell within two MCSE'. That holds only for the size-calibrated
benchmark. Grade C.

### Paper 12. Closed-form design efficiency

Untouched since 2026-10-09. All ten referee findings are open. The
centered R-squared is -0.493 where the text says 95%. The validation
script filters a column that the stored file no longer has. The paper has
no Abstract, Glossary or declarations, and 41.9% of its sentences exceed
30 words. Paper 01 now carries an exact closed-form power result. Grade
D. The audit proposes folding the one open-label question into paper 01
and retiring this manuscript.

### Papers 13 and 14. Two-component DGPs

The two papers mirror each other. Paper 13 now reads its own grid, so
the Abstract and Section 3 are live. That exposed contradictions. Its
Conclusions and the Table 2 caption still carry paper 14's numbers.
Four statements are false against its own data: 'every cell exceeds
0.89' (minimum 0.790), 'sixfold' (2.1-fold), a Conclusion that cites
Type I rates of 0.061 and 0.021, and 'neither arm loses power' under CO.

Paper 14's numbers reproduce, but its premise is false. It says no
biomarker-TV parameter exists, and `c.bm.tv` and related parameters have
existed in `R/generateData.R` since 2026-10-22. Paragraphs copied from
paper 13 argue against its own choice. Both drivers use `c.cfct = 0.1`,
model-based standard errors and unpaired seeds. The mean-shift estimate
is biased 13 to 19% at the longest half-life. Both papers also depend on
a paper 01 comparison that no longer exists. Grade D for both. The audit
proposes merging them and rerunning once under c_1 = 0.2 with CR2 and
common seeds.

### Paper 15. Prognostic biomarker, two remedies

The conditions that docs/75 set for moving to C are met. The
biomarker-by-time block is stored and written up, and G10 and F1A0 were
refit under the trend pathway. All 64 render-time claims hold. Four
items remain. Conclusion 2 says the tests are inside the band at
N <= 70, while its own 5,000-replicate block has G9 above the band in
4 of 4 cells. The statements about papers 01 and 02 predate their
2026-12-08 to 12-10 revisions. The Abstract has about 600 words against
a limit of 250. Declarations, journal and seeds are open. Grade C. The
grade falls to D if the with-row analysis (A4b) must be run under the
placebo-response pathway at N = 280, because no such run exists.

### Paper 16. Missing outcome data in simulations of clinical trials

Every table reproduces. The weak points are scope and bookkeeping. The
title says 'clinical trials' and 'every design', and the validation
covers two designs and monotone dropout only. The Abstract quotes a
superseded 500-replicate run (-0.0003, maximum |z| 2.27), while the
stored 1,500-replicate rerun gives -0.00085 and 2.50. The text says
'power agrees' with Hendrickson's Figure 4, but 38 of 90 cells have
|z| above 2. The manuscript depends on an uncommitted rewrite and two
untracked CSVs, so a clean checkout fails. The simulation code lives in
the external gxn1 package. It packs a review, a software description, a
validation, an IPW study and a first doubly robust estimator into one
paper. Grade C (D). The grade is D if the 'trials in general' scope is
kept.

### Paper 17. Analysis models beyond the recommended analysis

This is a draft, not yet a paper. The Conclusions read 'Draft.
Conclusions wait for the cells'. It has no Discussion, Glossary,
Abbreviations or availability statement. The numbers that exist
reproduce. The slope factorial, GEE grid, measurement error and full
bootstrap are not finished, and the scripts for them are uncommitted. The
bootstrap and effects runs use different parameter sets without saying
so. The F-family run predates the stop-on-non-PD default, so its
prognostic null cells may have been repaired silently (inferred). The
with-row power gains rest on a noise-free generated baseline. Grade E.
It becomes C once the runs land and the scope is settled against papers
02, 10 and 15. It could also become a supplement to paper 02.

## Common to every paper

- **Placeholder author and contact.** 'Temperance Persons' appears in the
  title pages or cover letters of papers 01 to 06, 08, 09 and 12.
- **Declarations and code DOI.** Declarations read 'to be completed' or
  are absent in every paper. No paper has a code DOI.
- **Target journal.** Cover letters name SiM for papers 02, 05, 06, 07,
  08, 09 and 12 (paper 09 is also proposed for *Trials*, and paper 04
  names SiM or *Trials*). Papers 03, 13, 14, 15, 16 and 17 name none.
  The audits found agreement among cover letter, title page and README
  only for paper 12.
- **Stale side files.** The cover letters, title pages and READMEs of
  papers 01, 02, 04, 06, 08, 09 and 12 describe an earlier version of
  the manuscript.
- **Abstract length.** Papers 01, 02, 03, 07, 08, 09, 13, 14 and 15
  exceed 250 words. The Abstract word counts in the audits range from
  307 to about 600. Papers 10 and 11 (235 and 228 words) are within the
  limit. This assumes a 250-word limit for SiM, which was not checked.
- **Uncommitted work.** Papers 01, 02 and 16 have uncommitted source.
  Papers 02, 16 and 17 depend on untracked data or scripts.

## Cross-paper coherence across all 17 papers

### Disagreements in shared quantities

| Quantity | Values found | Which value fits |
|---|---|---|
| rho | 0.8 in 01 planning; 0.7 in 02, 06 to 11, 13 to 15, 17; 0.3 in 04 and 05 | 0.7 is the refined process. 04 and 05 use other DGPs, and 01 states 0.8 for planning |
| Cross-factor correlations | c_1 = 0.2 in 01, 02, 10, 11, 15; 0.1 and 0.05 in 05, 06, 08, 09; c_x = 0.1 in 13 and 14; not stated in 16 and 17 | c_1 = 0.2 is the refined process |
| Feasibility bound | 0.256 (01, compound symmetry); 0.480 (01, Hybrid, rho 0.7); 0.340 (01, rho 0.9) against 0.391 (02, rho 0.9); 0.456 to 0.552 (13, 14); 0.518 (15); 0.474 or 0.480 (CLAUDE.md) | Not checked. Design, half-life and c_x differ, and no paper states these alongside the number |
| Analysis half-life | 0.2 wk (04, 15 for F1); AIC grid {0.25, 0.5, 1, 2} (02, 15, 11); grid {0, 0.2, 0.5, 1, 2} (policy, 15 for F1A0B); 1 wk (06) | Policy is 0.2 wk fixed, and the policy grid for data-chosen values |
| OL+BDC power at N = 70, c_bm = 0.45 | 0.782 (07), 0.852 (08), 0.831 (09) | Settings differ (shift scaling, cross-component correlations, analysis model), and none of the three says so |
| Hybrid power at 1 wk, c_bm = 0.45 | 0.872 (10, retired set), 0.723 (11, with row), 0.551 (10, published rerun), 0.818 (11, mean shift) | One cell gives three values across parameter sets and encodings |
| Baseline-row analysis label | A4b (NOTATION.md, 02, 17); A5 (16 and docs/86 to 87); A6 (15) | The labels collide. In paper 15, A5 also means A4 plus expectancy terms |
| Analysis codes | A0b to A4b (01, 02); G codes (08, 10, 11, 12, 13, 14) | 02 dropped the G and E codes on 2026-12-09 |
| Cause of the test's conservatism | working covariance (02, 08); mean-model misfit (10, text); about a third (10, published rerun) | The published rerun is the latest evidence |

### Citation graph

The rows come from the audit reports. They list the links that failed
the check.

| Citing | Cited | Claim or issue | Status |
|---|---|---|---|
| 03 | 01 | 15.4% and 6.9% cross-architecture figures | Retired. The figures survive only in NOTATION.md Part 2 |
| 05 | 01 | encoding comparison in paper 01 | Contradicted. Paper 01 says it did not rerun it |
| 06 | 07 | within 2 MCSE; Type I 0.025 to 0.036 | Retracted headline |
| 06 | 03 | cited for a `pb_class_correlation` axis | Paper 03 is grade E, and the axis does not exist |
| 07 | 01 | multiplicative mean-shift form | Paper 01 no longer holds it |
| 08 | 10 | 'working-covariance defect' | Contradicted by paper 10 |
| 08 | 02 | G1, G6, G9, F1 codes | Retired. Paper 02 now uses A0b to A4b |
| 10 | 08 | kappa 1.10 to 1.16; size 0.02 to 0.03 | Stale. Paper 08 now reports 1.07 to 1.11 and 0.028 to 0.036 |
| 11 | 03 | responder mixture | Paper 03 is incomplete |
| 12 | 10 | RM-ANOVA formula | Paper 10 does not contain it |
| 12 | 01, 02, 10, 11 | retired titles | Stale |
| 13, 14 | 01 | 'central finding' | Paper 01 has no cross-architecture result |
| 13, 14 | 11 | paper 11 as the 'third place' | Paper 11 says it is not |
| 15 | 01 | 'recommended DGP', 'study 2' | Text no longer exists in paper 01 |
| 15 | 02 | A4 as the recommended analysis | Paper 02 recommends A4b |
| 16 | 09 | hand-off of dropout material | Paper 09 does not cite 16 |
| 17 | 02 | each cites the other | Mutual dependence of a draft on a paper in revision |

### Other set-level findings

- **Authority.** The set has no single paper that owns each headline
  claim. The encoding equivalence appears in 01 (Section 3.6) and 11. The
  CR2 remedy appears in 02, 08, 09, 10 and 17. Biomarker contamination
  appears in 06 and 15.
- **Retired terms.** The older vocabulary persists in 03, 05, 06, 07, 08,
  09, 10, 11, 12, 13, 14 and 15: 'covariance moderation', 'mean
  moderation', 'natural history', 'coupling', 'ceiling' and 'Architecture
  A/B'.
- **Bibliography.** The bib titles for papers 01, 02, 10 and 15 are stale
  in several papers.
- **Parameter-set transition.** Papers 03, 06 and 10 hold published-set
  reruns that the manuscripts do not read. Papers 13, 14, 05 and 06 run
  on drivers that set `c.cfct = 0.1`.
- **What the set lacks.** No paper establishes the recommended analysis
  (A4b or F1) under the DGP of papers 07, 08, 09, 10, 11 and 13 to 14.
  Each of those papers uses a historical or retired analysis.
- **What the set duplicates.** See the consolidation proposals.

## Cross-paper style

Rank order, plainest to densest, by the percentage of sentences over 30
words in the audits. The counts mix whole-file and prose-only measures,
so treat the ranking as approximate.

| Rank | Paper | Over 30 words | Over 35 | Style rating |
|---|---|---|---|---|
| 1 | 04 | 0.7% | 1 sentence | minor |
| 2 | 02 | 1.9% | 1.1% | minor |
| 2 | 16 | 1.9% | 8 raw | minor |
| 4 | 11 | 2.2% | 1.6% | minor |
| 5 | 01 | 2.4% (3.9% before the 17:44 edit) | 0.9% | major |
| 6 | 15 | 3.0% | 6 | minor |
| 7 | 10 | 3.7% | 1.1% | minor |
| 8 | 09 | 3.9% | 6 | minor |
| 9 | 08 | 4.8% | 8 | minor |
| 10 | 05 | 5.9% (prose 2.4%, generated text 18%) | 4 | minor |
| 11 | 07 | 8.5% | 9 | major |
| 12 | 17 | 8.8% raw | 6 raw | minor |
| 13 | 03 | 9.7% | 5.3% | minor |
| 14 | 13 | 15.1% | 25 | major |
| 14 | 14 | 15.1% | 19 | major |
| 16 | 06 | 26.8% | 18.9% | major |
| 17 | 12 | 41.9% | 32.3% | major |

- Paper 01 is rated major because its Abstract has a sentence of 45
  words, and it has no Glossary. Its sentence statistics are among the
  best in the set.
- Rhetorical questions appear in papers 01 and 06 (seven in paper 06).
  `STYLE.md` bans them.
- Glossaries are missing or incomplete in 01, 02 (placed after the
  Conclusions, with no Abbreviations), 07, 12, 13, 14, 16 and 17. Only
  paper 03 has the required order of Glossary before Abbreviations.
- 'Expectancy' is undefined in the glossaries of papers 07, 10, 11 and
  15. Papers 13 and 14 have no glossary.
- Revision history appears in the prose of papers 04, 05, 08, 10, 11 and
  17, and internal file names and job numbers appear in paper 02.
- Paper 12 uses British spellings ('artefact') in the manuscript and the
  title page. Paper 13 uses 'modelled', 'modelling', 'favours' and
  'licence'. Paper 14 has several British spellings as well.

## Recommended consolidation (proposals)

These are proposals for the authors to weigh. The audit agents
suggested them, and I have not tested them.

1. **Merge papers 13 and 14.** They share a design, a driver and a
   premise. Rerun once under c_1 = 0.2, CR2 and common seeds.
2. **Fold paper 12 into paper 01.** Paper 01 now holds an exact
   closed-form power result. The one open question (open-label precision)
   would fit its planning section.
3. **Settle paper 06 against paper 15.** Both study the same biomarker
   contamination under different parameter sets, and neither cites the
   other.
4. **Decide whether paper 11 stands alone.** Its central equivalence is
   now in paper 01 Section 3.6.
5. **Place paper 17.** Keep it as a supplement to paper 02 or finish it
   against papers 10 and 15 (which share its ground).
6. **Assign one owner to the CR2 and mean-misfit story.** Papers 08 and
   10 are the candidates. The other should cite the owner and drop its
   own mechanism sentence.
7. **Decide whether papers 09 and 16 share the dropout topic.** Paper 09
   should cite paper 16.

## Suggested order of work

1. **Settle the labels and side files first, since they affect every
   paper.** Fix one analysis-label scheme (A4b or another) in
   `NOTATION.md` and propagate it. Update the bib titles for papers 01,
   02, 10 and 15. Update the scope line of `STYLE.md` to 17 papers.
   Replace the placeholder author. Commit or discard the uncommitted
   source for papers 01, 02 and 16.
2. **Paper 02 (B).** Fix the Figure 8 caption, the orphaned sentence and
   Section 2.3, rewrite the cover letter and title page, and shorten the
   Abstract.
3. **Papers 07, 08 and 09 (B).** Correct the four paper 07 errors and
   the paper 08 mechanism sentence, and update the side files. Settle
   the paper 09 venue.
4. **Paper 04 (B).** Rewrite the cover letter, title page and README.
5. **Papers 11, 15 and 16 (C).** Remove revision narration from 11 and
   correct its recommended-analysis statement. Correct Conclusion 2 in
   15. Commit and re-scope 16.
6. **Paper 01 (C).** Resolve the banner, the three `[verify]` marks, the
   declarations and the table order. Decide whether to run the ladder.
7. **Paper 03 (E to C).** Repoint the chunk, write the Results from the
   stored runs and reframe the paper as a negative result.
8. **Paper 10 (D).** Rewrite from the published-set rerun and restate the
   mechanism. Add an A4b arm if time allows.
9. **Papers 13 and 14 (D), 05 (D), 06 (C (D)).** Merge 13 and 14 and
   rerun. Fix the paper 05 engine and rerun. Integrate the published-set
   reruns into 06 and shorten it.
10. **Papers 12 and 17.** Fold 12 into 01 or rebuild it. Wait for the runs
    in 17.

## Limitations of this assessment

- No new referee pass ran. For papers 15, 16 and 17 no referee has read
  the manuscript, so the grades rest on the audit agents' reading.
- The grades, the style thresholds and the effort estimates are
  judgment.
- The style ratings depend partly on the agents' reading of clause
  structure. They are inspected or inferred, not verified.
- Journal word limits and author instructions were not checked. The
  250-word Abstract limit is an assumption for SiM.
- Literature attributions were not checked against the sources in any
  paper.
- Some numbers were not recomputed: the repair count in paper 01
  Section 5.5, the Appendix C bounds in papers 13 and 14, the hard-coded
  numbers in the paper 05 Discussion, the correlation values in paper 06,
  and the inline-R values in paper 02. These match stored files by
  construction or were left unchecked.
- Whole-file and prose-only sentence counts are mixed in the style table.
- The citation graph lists the failed links the audits reported. It is
  not a complete graph.
- Paper 01 changed during the audit, and papers 01, 02, 16 and 17 have
  uncommitted work that may change after this date.
- I confirmed four findings directly and relied on the audit agents for
  the rest.
