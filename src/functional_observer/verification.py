"""Independent verification of the original rank conditions (5a) and (5b).

This module deliberately does not call the Kronecker solver.  It reconstructs the
conditions from the original data and the candidate L, so a bug in the DP or in
the witness recovery cannot certify itself.  Verifying a witness proves
feasibility only; minimality is a separate theorem about the solver.
"""

from __future__ import annotations

from typing import Any, Dict, Optional

import sympy as sp
from sympy import Matrix, Poly, QQ

from .core import as_matrix, rank, validate_model
from .errors import InvalidInputError
from .results import VerificationResult

lam = sp.symbols("lam")


def _smith_rank_and_degree(pencil: Matrix):
    from sympy.matrices.normalforms import smith_normal_form

    smith = smith_normal_form(pencil, domain=QQ.poly_ring(lam))
    diagonal = [Poly(smith[i, i], lam, domain=QQ) for i in range(min(pencil.shape))]
    nonzero = [f for f in diagonal if not f.is_zero]
    return len(nonzero), [f.degree() for f in nonzero], [str(f.as_expr()) for f in nonzero]


def verify(
    A,
    C,
    L,
    model: str = "row-slots",
    L0=None,
    q: Optional[int] = None,
) -> VerificationResult:
    """Check (5a), (5b) for every finite complex lambda, and model rank constraints."""
    validate_model(model)
    A = as_matrix(A, "A")
    if A.rows != A.cols:
        raise InvalidInputError(f"A must be square, got {A.rows}x{A.cols}")
    n = A.rows
    C = as_matrix(C, "C", n)
    L = as_matrix(L, "L", n)
    L0m = None if L0 is None else as_matrix(L0, "L0", n)
    r0 = 0 if L0m is None else L0m.rows

    if q is not None:
        if isinstance(q, bool) or not isinstance(q, int):
            raise InvalidInputError(f"q must be an integer, got {q!r}")
        if q < r0:
            raise InvalidInputError(f"q={q} is smaller than r0={r0}")
        upper = n - rank(C) if model == "output-independent" else n
        if q > upper:
            raise InvalidInputError(f"q={q} exceeds the allowed upper bound {upper} for model {model}")
        if L.rows != q:
            return VerificationResult(False, False, False,
                                      {"error": f"L has {L.rows} rows, expected q={q}"})

    details: Dict[str, Any] = {"n": n, "q": L.rows, "model": model}
    CA, LA = C * A, L * A
    base = L.col_join(CA).col_join(C)
    extended = LA.col_join(L).col_join(CA).col_join(C)
    base_rank, extended_rank = rank(base), rank(extended)
    algebraic = base_rank == extended_rank
    details.update(rank_base=base_rank, rank_extended=extended_rank)

    pencil = (lam * L - LA).col_join(CA).col_join(C)
    normal_rank, degrees, factors = _smith_rank_and_degree(pencil)
    spectral = normal_rank == base_rank and all(d == 0 for d in degrees)
    details.update(pencil_normal_rank=normal_rank, smith_degrees=degrees, smith_factors=factors)

    prescribed = True
    if L0m is not None:
        prescribed = L.rows >= L0m.rows and L[: L0m.rows, :] == L0m
    details["prescribed_rows_preserved"] = bool(prescribed)

    rank_L = rank(L)
    if model == "row-full-rank":
        model_ok = rank_L == L.rows
    elif model == "output-independent":
        model_ok = rank(C.col_join(L)) == rank(C) + L.rows
    else:
        model_ok = True
    details.update(rank_L=rank_L, model_constraint=model_ok)

    valid = bool(algebraic and spectral and prescribed and model_ok)
    return VerificationResult(valid=valid, algebraic=bool(algebraic), spectral=bool(spectral), details=details)
