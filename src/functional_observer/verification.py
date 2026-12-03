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

from .core import as_rational, matrix_from_data, rank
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
) -> VerificationResult:
    """Check (5a), (5b) for every finite complex lambda, and model rank constraints."""
    n = A.rows if isinstance(A, Matrix) else len(A)
    A = A if isinstance(A, Matrix) else matrix_from_data(A, "A")
    C = C if isinstance(C, Matrix) else matrix_from_data(C, "C", n)
    L = L if isinstance(L, Matrix) else matrix_from_data(L, "L", n)
    if A.rows != A.cols or C.cols != n or L.cols != n:
        raise ValueError("A, C, L must share the state dimension")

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
    if L0 is not None:
        L0 = L0 if isinstance(L0, Matrix) else matrix_from_data(L0, "L0", n)
        prescribed = L.rows >= L0.rows and L[: L0.rows, :] == L0
    details["prescribed_rows_preserved"] = bool(prescribed)

    rank_L = rank(L)
    model_ok = True
    if model == "row-full-rank":
        model_ok = rank_L == L.rows
    elif model == "output-independent":
        model_ok = rank(C.col_join(L)) == rank(C) + L.rows
    details.update(rank_L=rank_L, model_constraint=model_ok)

    valid = bool(algebraic and spectral and prescribed and model_ok)
    return VerificationResult(valid=valid, algebraic=bool(algebraic), spectral=bool(spectral), details=details)
