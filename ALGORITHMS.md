# Algorithms and theory map

This package is a refactor of the exact research solver
`workspace/kronecker/verification/general_solver/q1_paper2_general.py`
from `Zhengshuji/q1-test-temp` at commit `a2b058f3` (879 lines), kept byte-identical in
`vendor/` as the migration baseline.

Theory source: `Zhengshuji/Minimal-Order-Functional-Observers`,
branch `restructure/atomic-results`, commit `985be03` (pin this commit; do not link `main`).

| Module | Main functions | Theory result |
|---|---|---|
| `core.py` | rational input, rank, row/null bases, observability matrix, compression | 00.01.01 (rank identity), 00.01.02 (compression) |
| `kronecker/reduction.py` | `observability_staircase`, `right_block_lengths`, coefficient systems | 03.01.01 (right blocks), 00.02.04 (structure bound) |
| `kronecker/selection.py` | strata, reference minors, independent representatives, root representatives | 03.02.01 (column selection), 03.02.02 (prefix) |
| `kronecker/sections.py` | allowed sections, profiles, splitting layers, dimensions, witness columns | 03.01.02 (subbundle), 03.02.01/03.02.02 |
| `kronecker/solver.py` | `lift`, `solve_full_rank`, `solve_paper_ii_slots` | 03.03.01 (minimum order), 03.03.02 (order conventions) |
| `verification.py` | independent (5a)/(5b) check | original conditions (00.01.02); Smith form |
| `bounds.py` | spectral lower bound | 01.03.02 (spectral bound) |

## Model names

| API model | Legacy mode | Theory |
|---|---|---|
| `row-slots` | `paper-ii` | original q1 row-slot model (03.03.01) |
| `row-full-rank` | `row-full-rank` | 03.03.02, first variant |
| `output-independent` | `output-independent` | 03.03.02, second variant |

The legacy name `paper-ii` is intentionally not exposed: a software package should not depend on
paper numbering.

## DEC / OPT / FIND

All three share one preprocessing (staircase → right blocks → section profiles → DP over
splitting degrees). `decide` and `optimize` stop at the reachable-dimension table; only `find`
performs witness recovery (`choose_columns`, `source_annihilator`, `lift`).

## Known scope limits

- The reduction requires `row(L0) ⊆ row[C; CA]`; otherwise `UnsupportedInputError`.
- `bounds` implements only the spectral bound; no FODC lower-bound code is imported.
- Bit complexity: the row-slot ledger is a candidate result (03.03.03/03.03.04), so the library
  claims exactness, not a polynomial-time guarantee.
