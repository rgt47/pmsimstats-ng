# Disposition of the old numbered whitepapers
*2026-12-13 18:14 PST*

pmsimstats team

## Scope and evidence

This list assigns each numbered whitepaper in `docs/` to one of five
groups. It is taken from the disposition table in
`docs/planning/96-whitepaper-consolidation-plan.md`, Section 5.1 (inspected).
That table predates the drafts D1 to D10 and the decisions of
2026-12-11 and 2026-12-13.

Update, 2026-12-14: documents 24 to 95 and their PDFs were moved to
`docs/legacy/`, except 95, which went to `docs/reviews/`. The two
`pub_review_whitepaper_2026-12-0*.md` files also went to
`docs/reviews/`. Group C items were not sent to `docs/ops/` or
`docs/proposals/`. All of Group C is in `docs/legacy/`. Documents 96 to
108, including this one, are in `docs/planning/`. Three limits apply.

- Whether each draft covers its assigned sources is unverified.
- Live files cite many of these documents by number. We have not
  counted the citations, so the cost of moving each file is unknown.
- Decision 9 of `docs/96` says archive, not delete. The three 'delete'
  entries of the plan are therefore listed as archive.

## Group A. Content assigned to D1 to D10

Archive after the coverage check.

| Doc | Destination | Note from the plan |
|-----|-------------|--------------------|
| 24 | D3 base, D9 | Canonical over 31 |
| 25 | D3 | Sections 2 to 7 |
| 26 | D6 annex | CM has the better copy |
| 28 | D5 | Sections 5 and 6. 40% duplicated in 31 |
| 29 | D1 base | Lexicon. Apply the tau-squared fix from `appE` |
| 30 | D10 | Execution record only |
| 31 | D6, D3 | Parts I to III dropped |
| 32 | D3 | Rewrite against the 2026-10 definition |
| 34 | D4, D5 | Formula to D4. Schedule levers to D5 |
| 35 | D4 base | Derivation spine |
| 36 | D2, D3, D7, D10 | Sections 1 to 5 to D2. Section 6 to D7 |
| 37 | D4 base | Formulas become pointers to CM |
| 38 | D3 annex | Proposal, never simulated |
| 39 | D5 base | Update correlation to 0.7 |
| 40 | D5, D6 | Sections 2 to 7 to D5. Sections 8 to 10 to D6 |
| 41 | D6 base | Propositions 1 to 5 |
| 42 | D6 | Merge with `docs/45` Section 4.4 |
| 43 | D7, D10 | Dimensions to D7. Registry to D10 |
| 44 | D3 | Roadmap table |
| 45 | D6, D7 | Covariance study to D7 |
| 46 | D7 base | Protocol |
| 47 | D7 base | Rebase on rerun tables |
| 48 | D6, D7 | Symmetry screen to D7 |
| 49 | D6 | Residual-bias formula |
| 51 | D3 base | Rename to seventeen features |
| 53 | D2 base | Compounding recursion |
| 55 | D2 base | Step coupling |
| 56 | D6, D9 | Recipe to D9 |
| 57 | D8 base | Edit in place |
| 58 | D8 base | Edit in place |
| 61 | D10 errata | Note in D2 and D3 |
| 62 | D8 | F-family catalog and criteria |
| 63 | D4 | Plain-language section |
| 64 | D8 | Fix run-time arithmetic |
| 65 | D4, D7 | Boundary result to D4. Jobs 28 and 30 to D7 |
| 67 | D9 tutorial | Update to current A-series |
| 68 | D9, D5 | Resolve Tables 9 and 10 conflict |
| 69 | D9 | CSP 563 calibration |
| 76 | D9, D4 | Estimand and band width |
| 77, 86 | D6 | One baseline-row subsection |
| 78 | D4 | Estimand units |
| 79 | D6, D7 | Extension-study numbers harvested |
| 81 | D2 to D5, D10 | Durable parts only. Provisional |
| 84 | D9 base | gxn1 design and parity ladder |
| 85 | D5, D10 | Section 4 to D5 |
| 87 | D6 | Evidence sections only |
| 91 | D3 | Sections 5 to 7 |
| 92 | D3, D4 | Numbers harvested |
| 93 | D3 | Profile choice |
| 94 | D9, D10 | Design to D9. Status table to D10 |

## Group B. Superseded

Archive after harvest.

| Doc | Note |
|-----|------|
| 59 | Keep the CR register, redundancy map and gap list in D10 |
| 66 | Superseded by 95 |
| 75 | Superseded by 95 |

## Group C. Move to another home

| Doc | Destination in the plan |
|-----|-------------------------|
| 60 | `docs/ops/`. Findings of 2026-10-25 and 10-26 to D10 errata |
| 70 | Parameter sets to D10. Plan to `docs/ops/` |
| 71, 72, 73 | `docs/ops/`. Doc 72 leaves a pointer in D9 |
| 74 | Provenance facts and benchmarks to D10. Rest to `docs/ops/` |
| 80 | Archive. Executed plan |
| 82, 83 | Paper 01 workspace |
| 88, 89 | Archive. Superseded |
| 90 | `docs/proposals/`. New-paper proposal |
| 95 | `docs/reviews/`. Disagreement table to D10 |

## Group D. No action

Docs 27 and 33 are already in the paper workspaces and are not in
`docs/`. Numbers 50, 52 and 54 do not exist.

## Group E. Not covered by the plan

| Item | Status |
|------|--------|
| 96 | The consolidation plan. Keep |
| 97 | Manuscript consolidation plan. Not assessed |
| 98 to 106 | M-series outlines, rerun lists and the Group C run plan. Appear active |
| `pub_review_whitepaper_2026-12-02.md`, `2026-12-06.md` | Not assessed |

## Next steps

1. Check coverage of each Group A source by its draft.
2. Count live citations of each number, to set the cost of each move.
3. Assign groups C and E their homes, and decide whether `docs/ops/`,
   `docs/proposals/` are created. `docs/reviews/` already exists.
