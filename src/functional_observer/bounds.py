"""Order lower bounds for the functional-observer problem."""

from __future__ import annotations

from sympy import Matrix

from .core import as_matrix, compress, rank
from .results import BoundResult


def spectral_lower_bound(A, C, L0) -> BoundResult:
    """Spectral lower bound q >= r0 + max(0, a - s0 + 1) when s0 > 0.

    a  = rank([L0 N ; L0 A N])
    s0 = rank([L0 N | L0 A N])
    with N a basis of ker[C; C A].
    """
    A = as_matrix(A, "A")
    n = A.rows
    C = as_matrix(C, "C", n)
    L0 = as_matrix(L0, "L0", n)
    r0 = L0.rows

    data = compress(A, C, L0)
    H, HA = data["H"], data["HA"]
    a = rank(H.col_join(HA))
    s0 = rank(H.row_join(HA))

    if s0 == 0:
        lower = r0
        note = "s0 = 0: only the trivial bound q >= r0 is available"
    else:
        lower = r0 + max(0, a - s0 + 1)
        note = "spectral bound"
    return BoundResult(lower_bound=int(lower),
                       details={"r0": r0, "a": int(a), "s0": int(s0),
                                "k": data["N"].cols, "note": note})
