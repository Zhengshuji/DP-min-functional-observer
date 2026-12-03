# DP-min-functional-observer

Exact minimum-order **functional observer** solver: given a linear system and prescribed
functional rows, compute the minimum number of observer rows and an exact rational witness,
using the Kronecker/row-space reduction and rational arithmetic (SymPy).

This is a **software** repository. The mathematical results, proofs and Lean development live
in [`Minimal-Order-Functional-Observers`](https://github.com/Zhengshuji/Minimal-Order-Functional-Observers);
see [ALGORITHMS.md](ALGORITHMS.md) for the module-to-result map.

## Install

```bash
git clone https://github.com/Zhengshuji/DP-min-functional-observer.git
cd DP-min-functional-observer
pip install -e .
```

Requires Python >= 3.10 and SymPy >= 1.12.

## Quick start

```python
import functional_observer as fo

A = [[0, 1, 0], [0, 0, 1], [0, 0, -1]]
C = [[1, 0, 0]]
L0 = [[0, 0, 1]]

result = fo.find(A, C, L0, model="output-independent")
print(result.q_min)          # 2
print(result.L)              # exact rational augmented functional
print(fo.verify(A, C, result.L).valid)   # True
```

More examples: `examples/quickstart.py`, `examples/paper_examples.py`.

## API

| Function | Meaning |
|---|---|
| `fo.decide(A, C, L0, q, model)` | DEC: is there an observer with exactly `q` rows? |
| `fo.optimize(A, C, L0, model)` | OPT: exact `q_min` and the full feasible order spectrum |
| `fo.find(A, C, L0, q=None, model)` | FIND: exact rational `L` (and `R`), verified against (5a)(5b) |
| `fo.lower_bound(A, C, L0)` | BOUND: proven lower bound (spectral; trivial when `s0 = 0`) |
| `fo.verify(A, C, L, model, L0)` | VERIFY: independent check of (5a), (5b) and model constraints |

Models:

- `row-slots` (default, the original q1 model): `L` has exactly `q` rows, dependent rows and
  zero padding are allowed; the feasible spectrum saturates upwards.
- `row-full-rank`: additionally `rank(L) = q`; the spectrum may have gaps.
- `output-independent`: additionally `rank([C; L]) = rank(C) + q`.

## What is exact and what is not

- All arithmetic is exact rational; floats are converted through their decimal string
  (`0.1 -> 1/10`), never approximated silently.
- `find` returns a witness that has been re-checked by an independent verifier: (5a), and (5b)
  for **every finite complex** `λ` via the Smith form of the pencil. Feasibility of a witness is
  not a proof of minimality; minimality relies on the DP theorem (see ALGORITHMS.md).
- Inputs whose prescribed rows are not contained in the observable space are reported as
  `UnsupportedInputError`, **not** as infeasible: the reduction's precondition is not proven
  equivalent to infeasibility.
- The end-to-end bit-complexity of the row-slot model is a *candidate* result in the theory
  repository; this library does not claim a polynomial-time guarantee for it.

## Status

v0.1.0: DEC / OPT / FIND / BOUND / VERIFY for the three row models. Actual observer matrices,
pole placement and Sylvester equations are planned for v0.2.0.

## Tests

```bash
python -m pytest -m "not slow"
```

The suite covers the 8-dimensional Paper II instance (`q_min = 4`, `q = 3` infeasible,
`q = 4` feasible, exact witness), the three models, independent verification, tamper rejection,
degenerate inputs and the acceptance example (`q_min = 2`).

## License

BSD-3-Clause. The license choice should be confirmed by the project owner before a public
release; the migrated research code originates from the author's own `q1-test-temp` repository.
