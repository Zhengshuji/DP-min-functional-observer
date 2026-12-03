"""Public exception types."""

from __future__ import annotations


class InvalidInputError(ValueError):
    """The input violates the mathematical or API preconditions."""


class UnsupportedInputError(ValueError):
    """Deprecated: kept for backward compatibility.

    The Kronecker reduction's observable-space condition is a *necessary* condition
    (see ALGORITHMS.md), so the solver now reports those inputs as infeasible rather
    than unsupported.  The class remains so old code that catches it keeps working.
    """
