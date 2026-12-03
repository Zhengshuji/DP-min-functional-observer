"""Order lower bounds for the functional-observer problem."""

from __future__ import annotations

from sympy import Matrix, zeros

from .core import matrix_from_data, rank, row_basis
from .results import BoundResult


def spectral_lower_bound(A, C, L0) -> BoundResult:
    """Spectral lower bound q >= r0 + max(0, a - s0 + 1) when s0 > 0.

    a  = rank([L0 N ; L0 A N])
    s0 = rank([L0 N | L0 A N])
    with N a basis of ker[C; C A].
    """
    A = A if isinstance(A, Matrix) else matrix_from_data(A, "A")
    n = A.rows
    C = C if isinstance(C, Matrix) else matrix_from_data(C, "C", n)
    L0 = L0 if isinstance(L0, Matrix) else matrix_from_data(L0, "L0", n)
    r0 = L0.rows

    constraints = C.col_join(C * A)
    N = Matrix.hstack(*constraints.nullspace()) if constraints.nullspace() else zeros(n, 0)
    H0 = L0 * N
    G0 = L0 * A * N
    a = rank(H0.col_join(G0))
    s0 = rank(H0.row_join(G0)) if H0.cols or G0.cols else 0

    if s0 == 0:
        lower = r0
        note = "s0 = 0: only the trivial bound q >= r0 is available"
    else:
        lower = r0 + max(0, a - s0 + 1)
        note = "spectral bound"
    return BoundResult(lower_bound=int(lower),
                       details={"r0": r0, "a": int(a), "s0": int(s0), "k": N.cols, "note": note})
