# Plan to organize analysis/report

*2026-12-14 08:06 PST*

Author: pmsimstats team. Status: proposal, nothing moved. Evidence:
inspected (directory listing, `git ls-files`, `git grep` counts). No
reference was followed into its target file unless stated.

## 1. What is there now

The directory holds 10 live papers, an archive, a share folder and 21
loose files and folders.

| Group | Items | State |
|---|---|---|
| Live papers | `01`, `02`, `18` to `25` | keep as they are |
| Archive | `archive/` (15 old papers) | created 2026-12-13 |
| Rendered copies | `share/`: 1,093 PDFs, 331 MB, 1,102 tracked files | 1,069 tracked `-wip` PDFs, 24 untracked |
| Shared sources | `sim-preamble.tex`, `references.bib`, `NOTATION.md`, `STYLE.md`, `BASE-SPEC.md`, `README.md` | in use |
| Mathematics | `compendium-mathematics.tex`, `.pdf` | in use, 26 files cite it |
| Notation extras | `notation_lite.md`, `notation_lite.pdf`, `NOTATION.pdf` | `notation_lite` has 0 references |
| Old planning | `morris-results-migration-plan.md`, `.pdf` | dated 2026-05-07, covers nine manuscripts, 1 reference (itself) |
| Old whitepaper outputs | `whitepaper-compendium-summary.md`, `.pdf`, `whitepaper-notation-audit.md`, `.pdf` | the audit is a stub (118 bytes); the summary has 3 references, all in archived or review text |
| Stray | `temp` (938 KB), `zotero-sync/` | `temp` is a pasted terminal transcript, tracked |
| Ignored | `.DS_Store` | gitignored |

Build artifacts inside each paper directory (`report.tex`, `report.log`)
are gitignored and are not clutter in git. `report.pdf` is tracked.

## 2. Principles

1. Papers 01 and 02 are not changed. Nothing inside their directories
   moves.
2. A file moves only if a search finds no live reference, or if the
   references are fixed in the same commit.
3. Every move is a `git mv`, so history is kept.
4. No renumbering of paper directories. The numbers `01`, `02`,
   `18` to `25` stay, because the gap marks the archived papers and
   many documents cite the numbers.
5. `sim-preamble.tex` stays at the top level. Every `report.Rmd`,
   including those of papers 01 and 02, loads it as
   `../sim-preamble.tex`, and 58 files mention it.

## 3. Proposed layout

```
analysis/report/
  01-..., 02-..., 18-... to 25-...      live papers
  README.md                             index and conventions
  sim-preamble.tex, references.bib      shared sources
  NOTATION.md, STYLE.md, BASE-SPEC.md   shared specifications
  compendium-mathematics.tex            mathematics reference
  share/                                rendered copies (pruned)
  archive/
    03-... to 17-...                    old papers (done)
    planning/                           old plans and audits (new)
```

Generated PDFs of the shared Markdown files (`NOTATION.pdf`,
`notation_lite.pdf`, `compendium-mathematics.pdf`) stay next to their
sources until a rule exists for them (item 5 in Section 5).

## 4. Steps, in order of risk

**Step A. No-reference removals (low risk).**

- `git rm temp`. It is a terminal transcript, not a document.
- Move `notation_lite.md` and `notation_lite.pdf` to
  `archive/planning/`. Zero references.
- Move `whitepaper-notation-audit.md` and `.pdf` to
  `archive/planning/`. It is a stub, and `NOTATION.md` and `README.md`
  mention it as a stub. Edit those two lines in the same commit.
- Move `morris-results-migration-plan.md` and `.pdf` to
  `archive/planning/`. It plans nine manuscripts that no longer exist
  as such.

**Step B. Moves that need reference fixes (medium risk).**

- Move `whitepaper-compendium-summary.md` and `.pdf` to
  `archive/planning/`. Update the 3 references.
- Move `zotero-sync/` to `archive/planning/zotero-sync/`, and update the
  one mention in `references.bib`. First check whether the missing
  references in it were imported into Zotero. I have not checked.

**Step C. Prune `share/` (the largest effect, needs a decision).**

`share/` holds 1,069 tracked work-in-progress PDFs, 331 MB. The
render wrapper writes one per render, so it grows with every render.
Proposal:

- Keep every PDF that is not marked `-wip`, and the latest `-wip` PDF
  of each live paper.
- Remove the other `-wip` PDFs from the working tree and from the git
  index with `git rm --cached` followed by deletion. They stay in git
  history.
- Delete the 24 untracked `-wip` PDFs of the current M papers except
  the latest of each.
- Rewrite `MANIFEST.md` rows only if the wrapper expects them. I have
  not read how it parses the file, so check `tools/render.sh` first.

This removes history from the working tree only. A later `git gc` or a
history rewrite is a separate decision and is not proposed.

**Step D. Index (low risk, after A to C).**

Rewrite `README.md`. It still lists `data/`, `figures/` and `tables/`
directories that do not exist here, and it describes nine manuscripts.
The new text lists the 10 live papers by number, the shared files and
the two folders `share/` and `archive/`.

## 5. Decisions needed

1. Step C scope: keep the latest `-wip` PDF per paper only, or the
   latest three.
2. Whether `archive/planning/` is the right home for the old plans, or
   whether they belong in `docs/legacy/`.
3. Whether `zotero-sync/` is still needed.
4. Whether `NOTATION.pdf` and `compendium-mathematics.pdf` stay
   tracked. They are generated from tracked sources.
5. Whether to add a rule that the wrapper prunes older `-wip` PDFs
   itself. That is a change to `tools/render.sh`, which is shared
   infrastructure, so I would not make it without your say.

## 6. Risks

- **Hidden references.** `git grep` finds text mentions only. A path
  built in code, such as `file.path(root, 'analysis/report', ...)`,
  would not match a literal search. Step A and B files had no hit in
  code, but I searched only for their names.
- **Other processes.** Other processes have uncommitted work in
  `share/` and staged renames in paper 01. Each commit must name its
  paths, and paper 01's staged renames stay out.
- **Pruning `share/`** cannot be undone without git history. The
  removed PDFs are recoverable from commits.
- **Render stamps.** Every rendered PDF carries a source path in its
  footer. Old PDFs show the old paper paths, which is correct for the
  commit they were made at.

## 7. Not in this plan

- Renumbering or renaming paper directories.
- Moving `NOTATION.md`. 56 files cite it.
- Any change to papers 01 and 02, or to `tools/render.sh`.
- Rewriting git history.
