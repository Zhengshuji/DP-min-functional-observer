"""Exact rational input handling and elementary linear algebra."""

from __future__ import annotations

import math
from fractions import Fraction
from typing import Iterable, Optional

import sympy as sp
from sympy import Matrix, Poly, QQ, zeros

from .errors import InvalidInputError

t = sp.symbols("t")
lam = sp.symbols("lam")

MODELS = ("row-slots", "row-full-rank", "output-independent")


def as_rational(value):
    """Convert a scalar to an exact Rational, rejecting non-finite/non-rational data."""
    if isinstance(value, bool):
        raise InvalidInputError("booleans are not valid matrix entries")
    if isinstance(value, (int, Fraction, sp.Integer, sp.Rational)):
        return sp.Rational(value)
    if isinstance(value, float):
        if math.isnan(value) or math.isinf(value):
            raise InvalidInputError(f"non-finite entry {value!r}")
        return sp.Rational(str(value))
    if isinstance(value, str):
        try:
            result = sp.Rational(value.strip())
        except Exception as exc:  # noqa: BLE001 - normalize all parse errors
            raise InvalidInputError(f"cannot parse {value!r} as a rational") from exc
        return result
    if isinstance(value, sp.Float):
        if value.is_finite is False:
            raise InvalidInputError(f"non-finite entry {value!r}")
        return sp.Rational(str(value))
    raise InvalidInputError(
        f"entry {value!r} is not an exact rational (symbols, irrationals and "
        "complex numbers are rejected)"
    )


def as_matrix(data, name: str, ncols: Optional[int] = None) -> Matrix:
    """Unified matrix input: list of rows, MatrixBase, exact scalars only."""
    if isinstance(data, sp.MatrixBase):
        matrix = sp.Matrix(data)
    elif isinstance(data, (list, tuple)):
        if len(data) == 0:
            if ncols is None:
                raise InvalidInputError(f"cannot infer the number of columns of empty matrix {name}")
            return zeros(0, ncols)
        if any(not isinstance(row, (list, tuple)) for row in data):
            raise InvalidInputError(f"{name} must be a list of row lists")
        width = len(data[0])
        if any(len(row) != width for row in data):
            raise InvalidInputError(f"rows of {name} have inconsistent lengths")
        matrix = Matrix([[as_rational(x) for x in row] for row in data])
    else:
        raise InvalidInputError(f"{name} must be a matrix or a list of row lists")

    converted = matrix.applyfunc(as_rational)
    if ncols is not None and converted.cols != ncols:
        raise InvalidInputError(f"{name} must have {ncols} columns, got {converted.cols}")
    return converted


def matrix_from_data(data, name: str, ncols: Optional[int] = None) -> Matrix:
    """Backward-compatible alias of :func:`as_matrix`."""
    return as_matrix(data, name, ncols)


def row_basis(M: Matrix) -> Matrix:
    rows = M.rowspace()
    return Matrix.vstack(*rows) if rows else zeros(0, M.cols)


def columns(height: int, vectors: Iterable[Matrix]) -> Matrix:
    vectors = list(vectors)
    return Matrix.hstack(*vectors) if vectors else zeros(height, 0)


def rank(M: Matrix) -> int:
    return int(M.rank())


def qpoly(expr) -> Poly:
    return Poly(sp.expand(expr), t, domain=QQ)


def matrix_to_json(M: Matrix):
    return [[str(sp.cancel(M[i, j])) for j in range(M.cols)] for i in range(M.rows)]


def validate_input(A: Matrix, C: Matrix, L0: Matrix):
    if A.rows != A.cols:
        raise InvalidInputError(f"A must be square, got {A.rows}x{A.cols}")
    n = A.rows
    if C.cols != n or L0.cols != n:
        raise InvalidInputError("A, C, and L0 must have the same state dimension")
    if L0.rows > n:
        raise InvalidInputError(f"L0 has {L0.rows} rows, more than n={n}")
    return n


def validate_model(model: str) -> str:
    if model not in MODELS:
        raise InvalidInputError(f"unknown model {model!r}; expected one of {MODELS}")
    return model


def observability_matrix(A: Matrix, C: Matrix) -> Matrix:
    """Stack C, CA, ..., stopping when the rank no longer grows (iterative powers)."""
    n = A.rows
    current = C
    block = C
    best = rank(C)
    for _ in range(n):
        block = block * A
        nxt = current.col_join(block)
        r = rank(nxt)
        current = nxt
        if r == best:
            break
        best = r
    return current


def compress(A: Matrix, C: Matrix, L0: Matrix):
    """Compressed data N, H = L0 N, H_A = L0 A N and the row-pair M = [N | A N]."""
    n = A.rows
    constraints = C.col_join(C * A)
    N = columns(n, constraints.nullspace())
    H = L0 * N
    HA = L0 * A * N
    return {"N": N, "H": H, "HA": HA, "M": N.row_join(A * N),
            "W0": H.row_join(HA)}
