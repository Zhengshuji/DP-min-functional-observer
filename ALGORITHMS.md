# Algorithms and theory map

This package is a refactor of the exact research solver
`workspace/kronecker/verification/general_solver/q1_paper2_general.py`
from `Zhengshuji/q1-test-temp` at commit `a2b058f3` (blob SHA
`616390ce19fa6df6b5a20424b3be740913a84e8c`), kept in `vendor/` as the migration baseline.
A wheel of the legacy outputs is not shipped; `baseline/` records the commands and results.

Theory source: `Zhengshuji/Minimal-Order-Functional-Observers`,
branch `restructure/atomic-results`, commit `985be03`.  Links below point at that commit,
not at a moving branch.

| Module | Main functions | Theory result (pinned) |
|---|---|---|
| `core.py` | exact rational input, rank, row/null bases, observability matrix, compression | [00.01.01](https://github.com/Zhengshuji/Minimal-Order-Functional-Observers/blob/985be03/docs/%E6%88%90%E6%9E%9C/00.01.01_%E7%A7%A9%E6%81%92%E7%AD%89%E5%BC%8F.md), [00.01.02](https://github.com/Zhengshuji/Minimal-Order-Functional-Observers/blob/985be03/docs/%E6%88%90%E6%9E%9C/00.01.02_%E5%8E%8B%E7%BC%A9%E5%88%A4%E6%8D%AE%EF%BC%88%E4%BB%A3%E6%95%B0%E4%B8%8E%E8%B0%B1%E5%BD%A2%E5%BC%8F%EF%BC%89.md) |
| `kronecker/reduction.py` | `observability_staircase`, `right_block_lengths`, coefficient systems, kernel chains | [03.01.01](https://github.com/Zhengshuji/Minimal-Order-Functional-Observers/blob/985be03/docs/%E6%88%90%E6%9E%9C/03.01.01_%E5%8E%9F%E5%A7%8B%E5%8E%8B%E7%BC%A9%E4%B8%8E%E5%8F%B3%E5%9D%97%E6%8F%90%E5%8F%96.md), [00.02.04](https://github.com/Zhengshuji/Minimal-Order-Functional-Observers/blob/985be03/docs/%E6%88%90%E6%9E%9C/00.02.04_%E7%BB%93%E6%9E%84%E7%95%8C%E4%B8%8E%E6%8A%95%E5%BD%B1%E8%90%BD%E5%9C%A8%20S.md) |
| `kronecker/selection.py` | root strata, reference minors, independent representatives | [03.02.01](https://github.com/Zhengshuji/Minimal-Order-Functional-Observers/blob/985be03/docs/%E6%88%90%E6%9E%9C/03.02.01_%E5%9B%BA%E5%AE%9A%E5%88%86%E8%A3%82%E5%9E%8B%E7%9A%84%E9%80%89%E5%88%97%E5%88%A4%E6%8D%AE.md) |
| `kronecker/sections.py` — `profile`, `splitting_layers`, `dimensions` | section profiles and DP | [03.02.03](https://github.com/Zhengshuji/Minimal-Order-Functional-Observers/blob/985be03/docs/%E6%88%90%E6%9E%9C/03.02.03_%E5%8A%A8%E6%80%81%E8%A7%84%E5%88%92%E4%B8%8E%E5%8E%8B%E7%BC%A9.md) |
| `kronecker/sections.py` — `choose_columns`, `witness`; `solver.lift` | fixed-type selection and lifting | 03.02.01, [03.03.01](https://github.com/Zhengshuji/Minimal-Order-Functional-Observers/blob/985be03/docs/%E6%88%90%E6%9E%9C/03.03.01_%E8%A1%8C%E6%A7%BD%E6%A8%A1%E5%9E%8B%E7%9A%84%E6%9C%80%E5%B0%8F%E9%98%B6.md) |
| `kronecker/solver.py` — `analyze` / `recover_witness` | DEC/OPT stop before witness recovery | 03.02.03, 03.03.01 |
| `verification.py` | independent (5a)/(5b) check (Smith form) | original conditions, 00.01.02 |
| `bounds.py` | spectral lower bound | [01.03.02](https://github.com/Zhengshuji/Minimal-Order-Functional-Observers/blob/985be03/docs/%E6%88%90%E6%9E%9C/01.03.02_%E8%B0%B1%E4%B8%8B%E7%95%8C.md) |

## Model names

| API model | Legacy mode | Theory |
|---|---|---|
| `row-slots` | `paper-ii` | original q1 row-slot model (03.03.01) |
| `row-full-rank` | `row-full-rank` | 03.03.02, first variant |
| `output-independent` | `output-independent` | 03.03.02, second variant |

The legacy name `paper-ii` is not exposed.

## Observable-space necessary condition

The reduction uses

\[
\operatorname{row} L_0 \subseteq \mathcal O_C
:=\operatorname{row}\begin{bmatrix} C \\ CA \\ \vdots \\ CA^{n-1}\end{bmatrix},
\]

**not** `row[C; CA]`.  This is a necessary condition of (5a)+(5b), not an extra modelling
assumption:

Let \(\mathcal U=\ker\mathcal O_C\), which is \(A\)-invariant.  From (5a) write
\(LA=FL+GCA+JC\); on \(\mathcal U\) this gives \(LAu=FLu\), so \(L(\mathcal U)\) is
\(F\)-invariant.  If \(L(\mathcal U)\neq0\), take an eigenvector \(w\) of \(F|_{L(\mathcal U)}\)
with eigenvalue \(\lambda_0\) and \(u\in\mathcal U_{\mathbb C}\) with \(Lu=w\).  Then
\((\lambda_0L-LA)u=0\), \(Cu=CAu=0\), but \(Lu\neq0\), so the pencil kernel is strictly
larger than \(\ker[L;CA;C]\) — contradicting (5b).  Hence \(L(\mathcal U)=0\), i.e.
\(\operatorname{row}L\subseteq\mathcal O_C\), and in particular
\(\operatorname{row}L_0\subseteq\mathcal O_C\).

Consequently such inputs are reported as **infeasible** (`DEC=False`, `OPT`/`FIND` return
`None`), not as “unsupported”.  The statement is for the full complex spectrum; it does not
automatically apply to asymptotically stable observers only.

## DEC / OPT / FIND

`analyze()` performs staircase → right blocks → section profiles → DP and returns the
feasible spectrum.  `decide` and `optimize` use only that table.  `find` alone calls
`recover_witness()` (`choose_columns`, `source_annihilator`, `lift`).  The test
`test_dec_and_opt_do_not_recover_witness` disables `recover_witness` and checks that DEC/OPT
still complete.

## Known scope limits

- `bounds` implements only the spectral bound; no FODC lower-bound code is imported.
- Bit complexity: the row-slot ledger is a candidate theory result (03.03.03/03.03.04); the
  library claims exactness, not a polynomial-time guarantee.
- No observer matrix, Sylvester equation or pole placement yet (v0.2.0).
