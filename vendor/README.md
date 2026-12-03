# General exact solver for the Paper II observer problem

## Requirements

```bash
python -m pip install sympy
```

The implementation uses exact rational arithmetic (`QQ` / `Q[t]`). Do not use
binary floating-point matrix entries. Integers and rational strings such as
`"-3/7"` are recommended. A decimal JSON number such as `0.1` is parsed as the
exact decimal rational `1/10`.

## Run

```bash
# Paper II appendix example: compute OPT and recover a minimum-order L
python q1_paper2_general.py --example

# DEC at a specified order
python q1_paper2_general.py --example --q 4
python q1_paper2_general.py --example --q 3

# Run the exact regression suite
python q1_paper2_general.py --self-test

# Solve a user-supplied JSON instance
python q1_paper2_general.py input.json --mode paper-ii --q 4
```

Input JSON schema:

```json
{
  "A": [["0", "1"], ["0", "0"]],
  "C": [["0", "1"]],
  "L0": [],
  "q": 1
}
```

`A` must be square. `C` and `L0` must have the same number of columns as `A`.
An empty matrix is written as `[]`; its column count is inferred from `A`.
The `q` field is optional and can be overridden by the command-line `--q`.

## Model modes

- `paper-ii` (default): exactly `q` row slots; dependent fixed rows are allowed
  and extra slots may be zero-padded. This is the Paper II row-slot convention.
- `row-full-rank`: all `q` rows of `L` must be linearly independent; `L0` must
  itself have independent rows.
- `output-independent`: additionally requires
  `rank([C; L]) = rank(C) + q`; hence `q <= n-rank(C)` and `[C;L0]` must have
  the corresponding independence.

The implementation checks the Paper II fixed-row hypothesis
`row(L0) subseteq O`, where `O = row([C; CA; ...; CA^(n-1)])`. If it fails,
the instance is rejected before the Kronecker stage.

## What is computed

1. Exact observability staircase and its rank increments.
2. Right minimal indices of the compressed row-pair pencil.
3. Rational standard coordinates from polynomial kernel chains.
4. Allowed-section spaces and their `(g(e), c(e), D(e))` profiles.
5. Splitting-degree dynamic programming and the feasible-order set.
6. Rational witness recovery by fixed-type selection and bounded line restrictions.
7. Verification of the original conditions:
   - `(5a)` by exact rational rank;
   - `(5b)` for every finite complex `lambda` by the Smith form over `Q[lambda]`.

`--output result.json` writes the feasible-order set, the recovered witness, and
its verification certificate as JSON.

## Scope and limitations

This is an exact-arithmetic research implementation of the Paper II pipeline,
not an optimized general-purpose control toolbox. It is intended for small and
medium exact-rational instances. SymPy expression swell can make larger inputs
expensive. The program does not claim that Python/SymPy realizes the paper's
polynomial bit-complexity bounds in practice. The mathematical correctness and
complexity claims remain those of the corresponding paper proofs; this program
is an executable exact prototype and regression harness.
