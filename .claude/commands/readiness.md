---
description: Audit every manuscript under analysis/report/ for coherence (within and across papers), accuracy (numbers, claims, citations against stored results), staleness (referee findings, settings, side files against later commits) and readiness for journal submission (grade A-E); writes a dated docs/NN assessment in the docs/66 format
argument-hint: '[paper numbers, e.g. 01 02 15] [--referee]'
---

# Manuscript audit and submission readiness

Produce a paper-by-paper statement of how far each manuscript under
`analysis/report/NN-*/` is from journal submission, what blocks it,
and what it would cost to clear. Five dimensions are assessed for
every paper and then across the set:

- **Coherence**: the paper agrees with itself (abstract, methods,
  results, discussion, tables, figures, captions) and fits the full
  set of papers (currently 17, `01` to `17`) as one body of work:
  shared settings, definitions, named processes, headline numbers,
  scope boundaries and cross-citations agree, and `NOTATION.md`,
  `STYLE.md` and the project CLAUDE.md govern all of them.
- **Accuracy**: reported numbers match the stored results they come
  from, methods match the code that produced them, and claims are
  supported by the evidence shown.
- **Staleness**: referee findings, numbers, settings, citations and
  side files still describe the current state of the work.
- **Style**: the prose meets `analysis/report/STYLE.md` (voice,
  terminology map, glossary, framing of paper 01) and the
  `/use_rgtvoice` tone rules (standard American scientific tone, no
  complex sentences, no British words), and uses the same terms in
  every paper.
- **Readiness**: the submission package is complete and the grade
  below follows from the other four. This repeats the method of
`docs/legacy/66-manuscript-readiness-assessment.md` (2026-10-29). Read that
document first: its structure, grade scale and tone are the template.

Arguments: `$ARGUMENTS`

- Paper numbers (for example `01 02 15`) restrict the assessment to
  those papers. With none, assess every numbered folder.
- Cross-paper coherence is always judged against the full set, even
  when the paper list is restricted. Papers outside the list are not
  graded, but step 3d (register) and step 3e (set fit) are still run
  for them, in a read-only, lighter pass.
- `--referee` runs a full referee pass (the `review-manuscript`
  procedure) on any paper whose evidence base is stale (step 2).
  Without it, stale papers are graded from the evidence available and
  flagged as needing a re-referee. A referee pass is expensive; never
  run one without this flag.

## What this assessment does not do

- It does not edit any manuscript, driver or data file.
- It does not rerun simulations and does not render manuscripts.
- It does not commit. Report the output file and ask.

## Step 1. Inventory

1. Get the date: `date "+%Y-%m-%d %H:%M %Z"`.
2. List the paper folders: `ls -d analysis/report/[0-9][0-9]-*/`.
3. Find the most recent previous assessment:
   `ls docs/ | grep -i readiness`. Its grades are the baseline for
   the change column.
4. For each paper, record:
   - the manuscript source (`report.Rmd`, or the main `.Rmd`/`.tex`);
   - the newest `referee-report-*.md` in the folder and its date;
   - any remediation log, README, `title-page*`, `cover-letter*`;
   - commits touching the folder since that referee report:
     `git log --oneline --since=<report date> -- <folder>`;
   - the driver scripts, stored result files and figures the
     manuscript reads, with their last commit dates, and whether any
     is newer than the manuscript text that quotes it.
5. Read `analysis/report/NOTATION.md`, `analysis/report/STYLE.md`,
   `~/.claude/commands/use_rgtvoice.md` (the Tone section and the
   DO NOT list) and the project CLAUDE.md section on the refined
   process. These are the reference for the coherence, staleness and
   style checks.
6. Settle the style precedence once, and state it in the document.
   `STYLE.md` governs manuscripts: on terminology it wins over
   `NOTATION.md` and `/use_rgtvoice`, and it bans rhetorical
   questions, which `/use_rgtvoice` allows. Where the two disagree on
   a limit, apply the stricter one (`STYLE.md`: 15 to 20 words per
   sentence and a split above 30; `/use_rgtvoice`: about 25 words and
   a ceiling of 35). The user's standing test is clause count and
   plain wording before length: one idea per sentence, no stacked
   subordinate clauses, no glib or mood phrasing (for example
   'Unfortunately,' as an opener, 'must therefore', 'chiefly'), no
   stacked embedded questions. The `/use_rgtvoice` signature words and
   narrative signposts are not required in manuscripts and are never
   a reason to pass a sentence that fails the clause test. Abstracts
   are exempt from the signature-word style but not from the plain,
   no-clause standard. Note that the scope line of `STYLE.md` says
   'papers 01 to 14' while the set has 17; report this as a stale
   side file and apply `STYLE.md` to all 17.

## Step 2. Classify the evidence base for each paper

- **Current**: a referee report exists and the manuscript has not
  been rewritten since (commits after it are targeted fixes).
- **Stale**: no referee report, or the manuscript was substantially
  rewritten after the latest one (a restructure, a new framing, a
  rerun that replaced the results). Say which.

Separately, flag **content staleness** in any paper, whatever its
referee status: stored results or drivers newer than the prose that
quotes them, settings that predate the refined process, superseded
claims (for example the retired 'Architecture A/B' labels or the
'40-60% vs 8-13%' contrast), and companion-paper citations whose
status has changed.

## Step 3. Assess each paper

Delegate to subagents (`Agent`, `subagent_type: general-purpose`),
about three papers per agent so that a full run uses five agents.
Launch them in one message. Give each agent this brief, filled in:

> Assess the submission readiness of papers <list> in
> /Users/zenn/prj/res/36-pmsimstats-ng/pmsimstats-ng, using the
> method of docs/legacy/66-manuscript-readiness-assessment.md (read it).
> For each paper:
>
> 1. Read the manuscript source in full and its newest referee report
>    (<path>, <date>).
> 2. List every major finding of that report. For each, inspect the
>    commits since the report (`git log -p --since=<date> -- <folder>`)
>    and the current source. Mark it **addressed** only if the fix is
>    visible in the source or a commit diff, **partly open**, **open**,
>    or **disclosed only** (acknowledged in the text, not fixed). Cite
>    commit hashes.
> 3. Check for blockers: `RESULTS-PENDING` or `TODO` markers,
>    unresolved references, data files the Rmd reads that no longer
>    exist, stale DGP settings relative to the refined process in
>    CLAUDE.md (c_1 = 0.2, anchored carryover, stop on non-PD), and
>    citations of unpublished companion papers.
> 3a. **Accuracy.** Build a table of the headline numbers (abstract,
>    results text, tables, figure captions): the quoted value, where
>    it appears, the stored file and field it should come from, and
>    the value found there. Check at least every number in the
>    abstract and every table. Compare the stated simulation settings
>    (N, replicates, seed, half-lives, c_bm, design) with the driver
>    that produced the stored results. Check that each methods claim
>    matches the code path it names, that Monte Carlo error is
>    reported where power or Type I error is, and that conclusions do
>    not exceed the evidence (for example 'confirmatory' or
>    'pre-registered' language, which the project forbids). Check
>    citations: key resolves, the source says what is attributed to it.
> 3b. **Coherence within the paper.** Check abstract against results,
>    that each number appearing twice agrees, that table and figure
>    captions match their content, that notation follows `NOTATION.md`
>    (run `perl tools/notation-lint.pl <source>`), that terminology
>    follows `STYLE.md`, and that the title, scope statement and
>    discussion describe the same paper.
> 3c. **Staleness.** Check each stored result file's last commit date
>    against the prose that quotes it, and list any retired term,
>    superseded setting or outdated companion-paper status.
> 3d. **Cross-paper register.** Return the values this paper states
>    for shared quantities (coupling ceiling, carryover half-life
>    settings, analysis half-life policy, rho, c_1, N, replicate
>    counts, headline power and Type I error figures, named process
>    definitions), each with its location, so the synthesis step can
>    compare them across papers.
> 3e. **Fit within the set of 17.** Read the title and abstract of
>    every other paper in `analysis/report/[0-9][0-9]-*/`. State this
>    paper's scope in one sentence and its place in the set. List every
>    cross-citation (`@pmsimstats-paperNN` or equivalent), and for each
>    check that the cited paper exists, still makes the cited claim,
>    and is not itself superseded or incomplete. Flag claims this paper
>    makes that another paper contradicts or has retired, material
>    duplicated in another paper, and results the paper depends on that
>    belong to a paper not yet written. Check that the paper uses the
>    set's definitions of the named processes ('the published
>    process', 'the refined process') and the same names for the
>    architectures, analysis models (F1, F1A0B, M- prefixes) and
>    designs.
> 3f. **Style.** Apply `STYLE.md` and the `/use_rgtvoice` tone rules
>    (precedence as set in step 1, item 6) to the title, abstract,
>    every prose section, captions and the glossary:
>    (i) run the `STYLE.md` section 5 grep on the source and classify
>    each hit as code chunk, backticked label, glossary entry (allowed)
>    or prose (violation):
>    `grep -n -i "coupling\|ceiling\|graded\|anchored\|gap-fill\|warp\|strawman\|RH's\|refined process\|published process"`;
>    (ii) check prose against the terminology map in `STYLE.md`
>    section 3 (for example 'covariance moderation', 'mean moderation',
>    'natural course', 'PB', 'TV', 'BR', 'oracle half-life', 'size
>    restoration' in prose) and list each avoided term with its line;
>    (iii) check that a Glossary section precedes the Abbreviations and
>    defines every avoided term still in a table or label, every
>    analysis code and design name, and every project-specific
>    quantity;
>    (iv) check the Voice rules: no em dashes, no semicolons joining
>    clauses, no parentheses holding a clause, no metaphors or
>    rhetorical questions, no characterization of a number
>    ('small', 'negligible') without the number beside it, active
>    voice where the actor is the authors, Results subsections that
>    open with what was done and then what was found, and no
>    'What fails / Why / Remedy' headings;
>    (v) measure sentence length with a read-only script kept in the
>    scratchpad directory, not in the repo: report the count and
>    percentage of sentences over 30 words (the `STYLE.md` split
>    threshold) and over 35 words (the `/use_rgtvoice` ceiling), the
>    longest ten with their line numbers, and confirm that no Abstract
>    sentence exceeds 30 words;
>    (vi) sample at least ten prose paragraphs spread over Introduction,
>    Methods, Results and Discussion, and for each sentence with two or
>    more subordinate clauses, a nested parenthetical, or glib or mood
>    phrasing, quote it and give a one-sentence plain rewrite as a
>    suggestion only (do not edit);
>    (vii) check US English and the British word list in
>    `/use_rgtvoice` ('whilst', 'amongst', 'modelling', 'grey',
>    'behaviour', '-ise' endings, and the rest), allowing verbatim
>    quotations and reference titles;
>    (viii) check marketing or filler words ('powerful', 'novel',
>    'seamless', 'leverage' as a verb, 'delve', 'landscape' as a
>    metaphor), contractions in formal prose, and 'obviously',
>    'clearly' or 'simply' used in place of an explanation;
>    (ix) for paper 01 only, check the `STYLE.md` section 2 framing:
>    'the original DGP' and 'the extended DGP', each change described
>    as what it adds, Hendrickson et al. cited once in the Background,
>    and no editorializing about the original authors;
>    (x) check that the paper never calls the studies pre-registered,
>    pre-specified or confirmatory.
> 4. Check front matter and side files: target journal (and whether
>    the cover letter, title page and README agree on it and on the
>    title), author roster, declarations, data and code availability,
>    a code DOI, word count against the target journal's limit.
> 5. Rate coherence (internal and set separately), accuracy,
>    staleness and style each as sound, minor issues or major issues,
>    with the evidence for each rating. Rate style 'major issues' if
>    more than 10 percent of sentences exceed 30 words, if any
>    Abstract sentence exceeds 30 words, or if avoided terms appear in
>    prose throughout; this threshold is a rule of thumb, stated as
>    such.
> 6. Propose a grade on the scale below and an effort estimate, and
>    say what would move the grade.
>
> Do not edit, rerun or render anything. Reading stored results and
> running read-only commands (`Rscript -e` that only loads an .rds or
> .csv, `grep`, `git log`) is allowed and counts as verified. Label
> every claim verified (executed and observed), inspected (read in
> source or diff) or inferred. Return, per paper: short title, target
> journal, evidence base (current or stale, and why), the findings
> table with status, the accuracy table from 3a, the coherence,
> accuracy, staleness and style ratings, the style findings from 3f
> (grep hits by class, avoided terms with lines, sentence-length
> counts, the quoted sentences with suggested rewrites), the
> cross-paper register from 3d,
> other blockers, proposed grade, effort, and one paragraph of
> assessment in the voice of docs/66.

If `--referee` was given, run the `review-manuscript` procedure on
each stale paper first (one agent per paper; it writes a dated
`referee-report-YYYY-MM-DD.md` in the paper's folder), then assess
that paper against the new report.

When the agents return, check their grades against the scale and
against one another. Reconcile any grade that the agent's own
findings do not support, and say so in the text.

## Grade scale

- **A** submittable after copy-edit.
- **B** minor revision.
- **C** major revision, no new simulation.
- **D** needs new or rerun simulation.
- **E** incomplete draft (results section empty or pending).

A grade in parentheses, as in C (D), applies if an optional or
contested analysis turns out to be required. Grades are the
assessor's judgment and must be stated as such.

## Step 4. Cross-paper synthesis

- **Common to every paper**: blockers shared by all (authors,
  declarations, code DOI, and so on).
- **Cross-paper coherence (all 17 papers)**: compare the registers
  (3d) quantity by quantity and tabulate every disagreement, with the
  papers and locations involved and which value matches the stored
  results or `NOTATION.md`. Build the citation graph from the 3e
  reports (a table of citing paper, cited paper, claim, status) and
  list broken, circular, retired or forward-dependent links. Check
  that the set tells one story: each paper's scope, each headline
  claim and each recommended method appear once as the authority and
  elsewhere cite it; no two papers recommend different defaults; the
  papers that must be read together (for example 01, 02 and 11 on the
  architectures) do not contradict one another. State what the set
  lacks (a claim relied on but not established anywhere) and what it
  duplicates.
- **Cross-paper style**: tabulate, per paper, the sentence-length
  counts and the avoided-term hits, and rank the papers from the
  plainest to the densest prose. Check that the 17 papers use the
  same term for the same thing (for example the same name for the
  correlation encoding, the original and extended DGP, the
  half-life policy and each design), that each carries a Glossary,
  and that the glossaries do not define one term two ways. Flag
  side files that state style rules incorrectly, including the scope
  line of `STYLE.md`.
- **Cross-cutting findings**: inconsistent settings across papers,
  repeated arguments, companion citations to incomplete papers, stale
  side files. Mark each as checked or inferred.
- **Recommended consolidation**: merges or folds suggested by overlap
  in design, engine or argument. State that these are proposals.
- **Suggested order of work**: a numbered list, starting with the
  papers closest to submission.

## Step 5. Write the document

Write `docs/NN-manuscript-readiness-assessment-YYYY-MM-DD.md`, where
`NN` is the next free number in `docs/`. Follow docs/66:

- the YAML header of docs/66 (geometry, 10pt, line spread);
- title `Submission readiness of the N manuscripts`, then the
  timestamp line, then `**Author.** pmsimstats team`;
- **Purpose** (name the assessment this one supersedes);
- **Method and evidence** (which papers had a current referee report,
  which were stale, whether `--referee` ran, what was not done);
- the grade scale;
- a summary table:
  `| Paper | Short title | Target | Grade | Previous | Coherence |
  Accuracy | Staleness | Style | Effort to submit |` (the four middle
  columns hold sound, minor or major; Coherence covers both internal
  and fit within the set of 17, noted as `internal/set`, for example
  `sound/minor`), with all 17 rows present and any paper outside the
  requested list marked 'not graded';
- the paper-by-paper assessment, then the step 4 sections;
- **Limitations of this assessment** last.

Style: the document itself follows `analysis/report/STYLE.md`, the
`/use_rgtvoice` tone rules and the project CLAUDE.md (plain
declarative sentences, one idea per sentence, no complex sentences,
US English, no em dashes, 78-character lines; the studies are
exploratory, never pre-registered). Hold the assessment to the same
standard it applies to the papers. Run
`perl tools/notation-lint.pl` on the file, then render it from inside
`docs/` with `bash ../tools/render.sh <file>`.

## Step 6. Report

Give the user the summary table, the grades that changed since the
previous assessment and why, the papers flagged as needing a
re-referee, the number of accuracy mismatches, cross-paper
disagreements and style violations (avoided terms in prose and
sentences over 30 words) found, and the path of the new document. List what was not
checked. Do not commit unless asked.
