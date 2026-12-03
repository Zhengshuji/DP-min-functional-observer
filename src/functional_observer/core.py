from __future__ import annotations

from fractions import Fraction
from typing import Iterable, Optional

import sympy as sp
from sympy import Matrix, Poly, QQ, zeros

t = sp.symbols("t")
lam = sp.symbols("lam")


def as_rational(value):
    if isinstance(value, float):
        # JSON decimal numbers are interpreted as exact decimal rationals.
        return sp.Rational(str(value))
    return sp.Rational(str(value))


def matrix_from_data(data, name: str, ncols: Optional[int] = None) -> Matrix:
    if data is None:
        raise ValueError(f"Missing matrix {name}")
    if len(data) == 0:
        if ncols is None:
            raise ValueError(f"Cannot infer the number of columns of empty matrix {name}")
        return zeros(0, ncols)
    if not isinstance(data, list) or any(not isinstance(row, list) for row in data):
        raise ValueError(f"{name} must be a list of row lists")
    width = len(data[0])
    if any(len(row) != width for row in data):
        raise ValueError(f"Rows of {name} have inconsistent lengths")
    if ncols is not None and width != ncols:
        raise ValueError(f"{name} must have {ncols} columns, got {width}")
    return Matrix([[as_rational(x) for x in row] for row in data])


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
        raise ValueError(f"A must be square, got {A.rows}x{A.cols}")
    n = A.rows
    if C.cols != n or L0.cols != n:
        raise ValueError("A, C, and L0 must have the same state dimension")
    return n


# ---------------------------------------------------------------------------
# Observability staircase and right Kronecker minimal indices
# ---------------------------------------------------------------------------


def observability_matrix(A: Matrix, C: Matrix) -> Matrix:
    """Stack C, CA, ..., stopping when the rank no longer grows."""
    n = A.rows
    current = C
    best = rank(C)
    for k in range(1, n + 1):
        nxt = current.col_join(C * (A ** k))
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
