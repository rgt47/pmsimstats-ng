# Length of Statistics in Medicine Papers: Evidence from the Zotero Library
*2026-12-04 10:05 PST*

Author: pmsimstats team

## 0. Update: the official author guidelines (pasted by the user, 2026-12-04)

The user supplied the text of the Statistics in Medicine author guidelines
after the analysis below was done. It changes the status of the main
question.

- **Length.** The guidelines state **no word or page limit** for research
  articles. The only stated limits are an abstract of up to 250 words, a
  short title of up to 70 characters, and up to six keywords. The
  evidence below therefore describes what the journal publishes, and
  remains useful as a norm, but there is no stated cap that the draft
  exceeds.
- **Free Format submission.** The journal accepts any consistent
  format for manuscript and references at submission, and recommends a
  single PDF for review. The Wiley NJD LaTeX template (rticles format
  `sim`, class `WileyNJD-v5`) is recommended only for authors who want
  it. A trial render in that class was started and abandoned (a LaTeX
  error in the class on this machine, `\reserveinserts` undefined);
  nothing from it was kept. It is not needed for submission.
- **Reference style.** Free Format removes the numbered AMA requirement
  at submission. The draft's numbered style is consistent.
- **AI use.** Authors are expected to write the initial version of the
  manuscript themselves. AI may assist with language editing in later
  drafts, and any AI use for generating scientific content or
  preparing the manuscript must be described in the manuscript in
  reproducible detail. Much of the current draft was prepared with
  Claude. The authors must decide how to comply before submission.
  This is a policy question, not a formatting one.
- **Data and code.** Data supporting the results should be archived in
  a public repository, and the scripts used should be publicly archived
  where possible. Code and simulations that allow readers to use the
  methodology must be uploaded as 'Data Files'. The repository
  scripts and stored outputs are the natural material.
- **Other items.** Sponsor names and grant numbers, an ORCID iD for the
  submitting author, full address of the proofs author, a data
  accessibility statement, and figures in `.tiff` or `.eps` at 600 dpi
  or more (800 preferred) for graphs, with no tints and any symbol key
  inside the artwork. Tables on separate pages after the references
  apply to non-Free-Format files.
- **Tutorials in Biostatistics.** A separate article type for
  introductory tutorials; no length is stated.

### Draft against these points (checked 2026-12-04)

| Item | Status |
|---|---|
| Abstract at most 250 words | 250 words including the four structured labels; 246 without them. At the limit |
| No citation in the abstract | Verified, none |
| At most six keywords | Verified, six |
| Short title at most 70 characters | Not yet written; the full title is 119 characters |
| Sponsor and grant | Not in the draft |
| ORCID, address | Not in the draft |
| Data and code availability statement | Not in the draft |
| AI-use statement | Not in the draft; see above |
| Figures `.tiff` or `.eps` | Figures are PNG and PDF; PDF is vector, EPS conversion needed at acceptance |
| Draft banner and `[verify]` markers | Must be removed before submission |

## 1. Purpose and bottom line

Paper 01 (the refactor in `docs/81`) targets *Statistics in Medicine*
(SiM). The journal's author guidelines could not be fetched (HTTP 403), so
the analysis was done without them; section 0 records what they say
once the user pasted them. The guidelines state **no length limit**
for research articles. This note records an indirect estimate: how long SiM
papers in the project's Zotero library are, in printed pages, and what
that implies in words.

The main findings are as follows.

- The library holds 314 items whose publication title matches
  'Statistics in Medicine' (224 distinct titles with a usable page
  range).
- The median is 14.5 printed pages. Since 2020 the median is 20
  pages (n = 25), the 90th percentile 24, and the maximum 28.
- At 560 to 690 words per printed page, 20 pages is about 11,200 to
  13,800 words.
- The draft of paper 01 (commit 562dab32a) has about 12,300 words by
  a pandoc count. That is at or modestly above the range implied by
  the post-2020 median and below the implied 90th percentile.

This is evidence about what SiM publishes, not about what it
requires. It must not be cited as the journal's limit.

## 2. Method

### 2.1 Source and extraction

- Source: a copy of the Zotero SQLite database (`zotero.sqlite`),
  read-only. Items were selected by `publicationTitle LIKE
  '%Statistics in Medicine%'`, excluding deleted items
  (`00-extract-sim-items.sql`). The extraction was re-run on
  2026-12-04 and returned the same 314 item keys as the original
  working file.
- Page length is `last page - first page + 1` from the Zotero `pages`
  field when it has the form `a-b`. Items with no page field (15),
  an article-number field (4), or `n/a-n/a` (1) are excluded from
  the page statistics. No page range was longer than 60 pages, so no
  items were dropped as suspect.
- Duplicates (the same paper stored twice, for example a preprint
  and the version of record) were removed by the first 60
  alphanumeric characters of the lowercased title
  (`02-dedupe-by-era.R`). This leaves 240 titles, 224 with a page
  range.
- Tutorial or review status was flagged from the title only, with a
  regular expression (tutorial, in biostatistics, primer, guide,
  review, overview, introduction to). The flag is crude. It marks 11
  of the 294 page-range items before de-duplication.

### 2.2 Words per printed page

For items with a stored PDF, words were counted with `pdftotext` and
divided by the PDF page count (`03-words-per-page.R`). This was
possible for 15 rows (14 distinct PDFs; one 2019 paper appears
twice). Only 12 to 14 are usable depending on how the duplicate and a
33-page PDF of a 29-page paper (supplement appended) are treated, and
none was published after 2019.

### 2.3 Scripts and data

- Scripts: `analysis/scripts/quick-sim/journal-length/`
- Data: `analysis/data/quick-sim/journal-length/` (`sim-pages.csv`,
  `wpp.csv`)

The scripts read working files by bare name (`sim.tsv`, `att.tsv`)
and must be run from a directory that holds them. The extraction SQL
for `sim.tsv` was reconstructed and checked against the original
working file (same 314 keys); the original query text was not kept.

## 3. Results

### 3.1 Distribution of printed length

All page-range items, before de-duplication (n = 294):

| Percentile | 0 | 10 | 25 | 50 | 75 | 90 | 100 |
|---|---|---|---|---|---|---|---|
| Pages | 2 | 10 | 12 | 15 | 18 | 22 | 43 |

The mean is 15.5 pages.

After de-duplication (n = 224): median 14.5, mean 15.3, 10th
percentile 9, 90th percentile 22, maximum 43. The share at or below
15 pages is 58%, at or below 20 pages 85%, and at or below 25 pages
95%.

### 3.2 By era (de-duplicated)

| Era | n | Median | 75th | 90th | Max |
|---|---|---|---|---|---|
| to 1999 | 46 | 14 | 17.5 | 20.0 | 38 |
| 2000 to 2009 | 95 | 15 | 18.0 | 22.6 | 43 |
| 2010 to 2019 | 58 | 13 | 16.0 | 21.0 | 29 |
| 2020 onward | 25 | 20 | 21.0 | 24.0 | 28 |

Recent papers are longer. Whether this reflects a policy change,
the composition of this library (it is selected by project topic, and
the 2020 onward group is small), or journal typesetting is not
determined by these data.

### 3.3 Tutorials and reviews

Before de-duplication, items flagged by title as tutorial or review
(n = 11) had median 21 pages, 75th percentile 26, 90th percentile 28,
and maximum 43 (a 25-year Bayesian review, 2006). Unflagged items
(n = 283) had median 14, 90th percentile 21.8, and maximum 38 (the ICH
E9 guideline, 1999). The two recent long unflagged items are a
simulation-study tutorial (29 pages, 2019) and a minimization review
(27 pages, 2023), so the title flag misses some tutorial-type papers.
The data do not show that tutorials have a separate limit, only that
they run longer.

### 3.4 Words per page

Across the 15 rows, words per printed page had minimum 540, quartiles
560 and 656, median 610, and maximum 809. We used 560 to 690 words
per page as a working range. The year range of the sample is 1993 to
2019, so it may not describe the current two-column layout.

### 3.5 Translation to words

| Pages | At 560 words/page | At 690 words/page |
|---|---|---|
| 14.5 (overall median) | 8,100 | 10,000 |
| 20 (2020 onward median) | 11,200 | 13,800 |
| 24 (2020 onward 90th percentile) | 13,400 | 16,600 |

The draft of paper 01 has 12,281 words by `pandoc -t plain` on
`report.Rmd`. That count includes table text, equation source, and
figure captions, but not the reference list. It overstates prose
words and understates what typesetting adds (reference list, figures
occupy space). The figures (five, added in commit 562dab32a) take
space that a words-per-page figure from text-only counts does not
capture, so the translation is not exact in either direction.

## 4. Evidence status and limits

- **Verified** (ran the code): the page statistics, the
  de-duplication, the words-per-page figures, and the equality of the
  re-extracted key set with the original.
- **Inspected:** the title flag for tutorials was checked only by
  reading the 12 longest flagged titles.
- **Resolved by section 0:** the abstract cap is 250 words; no length
  limit is stated for research articles.
- **Selection:** the library is not a random sample of SiM. It
  reflects what the project cited, so topics and lengths may be
  unrepresentative. The era groups are uneven, and the 2020 onward
  group has 25 papers.
- **Page field:** the Zotero `pages` field may hold the page range of
  an online-first or Early View version. We did not check each item
  against the publisher.
- **Words per page:** small sample (12 to 14 PDFs), none after 2019,
  and the PDF may include supplementary pages.
- **Tutorial limit:** SiM may state a separate limit for tutorials.
  We could not confirm this.

## 5. What would settle the question

1. A stated limit would have settled the length question. None is
   given (section 0), so the Zotero figures serve only as a norm.
   An editor or reviewer may still object to length.
2. Rerun the analysis if new items are added to the library:

```bash
sqlite3 -readonly zotero-copy.sqlite \
  < analysis/scripts/quick-sim/journal-length/00-extract-sim-items.sql \
  > sim.tsv
Rscript analysis/scripts/quick-sim/journal-length/01-page-distribution.R
Rscript analysis/scripts/quick-sim/journal-length/02-dedupe-by-era.R
```

## 6. Related documents

- `docs/81-paper01-refactor-general-crossover-carryover.md`: the
  refactor of paper 01 and its length history (revisions 34 to 37).
