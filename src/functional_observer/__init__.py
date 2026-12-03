"""Exact minimum-order functional-observer solver.

Public API::

    import functional_observer as fo
    fo.decide(A, C, L0, q=4)
    fo.optimize(A, C, L0)
    fo.find(A, C, L0)
    fo.lower_bound(A, C, L0)
    fo.verify(A, C, L)
"""

from .errors import InvalidInputError, UnsupportedInputError
from .api import (
    decide,
    find,
    lower_bound,
    optimize,
    verify,
)
from .results import (
    BoundResult,
    DecisionResult,
    OptimizationResult,
    VerificationResult,
    WitnessResult,
)

__version__ = "0.1.0"

__all__ = [
    "BoundResult",
    "DecisionResult",
    "InvalidInputError",
    "OptimizationResult",
    "UnsupportedInputError",
    "VerificationResult",
    "WitnessResult",
    "__version__",
    "decide",
    "find",
    "lower_bound",
    "optimize",
    "verify",
]
