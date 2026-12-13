# Check scripts for the consolidated whitepapers
*2026-12-12 09:32 PST*

These scripts reproduce the closed-form arithmetic and stored-file
summaries quoted in `docs/consolidated/d01` to `d09`. The pmsimstats team
wrote them during drafting on 2026-12-11 and 2026-12-12. They were copied
here from the drafting session so that each 'reproduced' label in the
drafts points to a file in the repository.

Run each script from the repository root:

```{.sh}
Rscript analysis/scripts/whitepaper-checks/d3-check.R
```

## Status

The copies differ from the originals in one way. The absolute prefix of
the author's checkout was removed, so file paths are relative to the
repository root.

Fourteen scripts were run from this location on 2026-12-12 and each exited
with status 0. That is a structural check. We did not compare their
printed output with the values in the drafts.

The seven `d07-*.R` scripts read the rerun in
`analysis/data/quick-sim/carryover-closed-form/strawman-stress-th02/`.
That folder was untracked on 2026-12-12. Their intermediate files now go
to `analysis/data/whitepaper-checks/d07/`, which the scripts create. Run
them in this order from the repository root: `d07-compare.R`,
`d07-mcnemar.R`, `d07-tables2.R`, `d07-annex.R`, `d07-gen.R`,
`d07-extra.R` and `d07-raw.R`. All seven exited with status 0 on
2026-12-12. The files they wrote in `out/` and `tables/` are byte
identical to those the drafting session produced.

One script was not run from this location. `d09-gxn1-check.R` loads the
gxn1 package from `~/prj/sfw/20-gxn1/gxn1`, which is a separate repository.

Line 10 of `d8h.R` sets both rates to 0.45. The ratio of 4.8 in D8 uses the
cell rates 0.352 and 0.500, so that line reproduces the 4.70 value and not
the 4.8 value.

## Scripts by document

| Script | Document | What it checks |
|---|---|---|
| `d01-check.R` | D1 | path clocks, exposure indicator, Gompertz fraction, MCSE grid |
| `d3-check.R` | D3 | Gompertz landmarks, carryover means, AR(1), coupling values |
| `d04-ledger-check.R` | D4 | coupling ceilings of the ledger |
| `d04-prog-check.R` | D4 | prognostic boundary values |
| `d04-matched2.R` | D4 | matched-correlation claim of `docs/92` item 19 |
| `d05-checks.R` | D5 | time parts and spacing optimum |
| `d05-fd.R` | D5 | spacing function f(d) |
| `d05-sep.R` | D5 | separable AR(1) bounds |
| `d05-cs.R` | D5 | compound-symmetry bounds |
| `d06-checks.R` | D6 | leak factors, MCSEs, losses, kappa |
| `d07-*.R` | D7 | rerun tables, McNemar counts, annex values |
| `d8h.R` | D8 | closed-form sizes and unpaired differences |
| `ws.R` | D8 | F1A0B decision rule of `docs/64` |
| `d09-check.R`, `d09-check2.R` | D9 | time parts, G tables, sample-size factors |
| `d09-gxn1-check.R` | D9 | gxn1 `closed_form()` values |

Table: Check scripts and the documents that cite them

## Limits

Each script was written for one draft and not for reuse. None has a test.
The drafts cite the scripts by file name. A later pass should add the
folder to each Reproduce section.
