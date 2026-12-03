"""Public API: decide / optimize / find / lower_bound / verify."""

from __future__ import annotations

from typing import Optional

from sympy import Matrix, zeros

from .bounds import spectral_lower_bound as _spectral_bound
from .core import matrix_from_data, rank, validate_input
from .kronecker.reduction import observability_staircase
from .kronecker.solver import solve_full_rank, solve_paper_ii_slots
from .results import (
    BoundResult,
    DecisionResult,
    OptimizationResult,
    VerificationResult,
    WitnessResult,
)
from .verification import verify as _verify

MODELS = ("row-slots", "row-full-rank", "output-independent")


class InvalidInputError(ValueError):
    """The input violates the mathematical or API preconditions of the chosen model."""


class UnsupportedInputError(ValueError):
    """The input lies outside the proven scope of the Kronecker reduction.

    This is deliberately not reported as infeasibility: the reduction requires
    row(L0) inside the observable space, and the general case is not reduced yet.
    """


def _matrices(A, C, L0):
    A = A if isinstance(A, Matrix) else matrix_from_data(A, "A")
    if A.rows != A.cols:
        raise InvalidInputError("A must be square")
    n = A.rows
    C = C if isinstance(C, Matrix) else matrix_from_data(C, "C", n)
    L0 = L0 if isinstance(L0, Matrix) else matrix_from_data(L0, "L0", n)
    validate_input(A, C, L0)
    return A, C, L0


def _check_model_input(model, C, L0):
    if model not in MODELS:
        raise InvalidInputError(f"unknown model {model!r}; expected one of {MODELS}")
    if model == "row-full-rank" and rank(L0) != L0.rows:
        raise InvalidInputError("row-full-rank requires the prescribed rows L0 to be independent")
    if model == "output-independent" and rank(C.col_join(L0)) != rank(C) + L0.rows:
        raise InvalidInputError("output-independent requires rank([C;L0]) = rank(C) + r0")


def _check_supported(A, C, L0):
    observable, increments = observability_staircase(A, C)
    if rank(observable.col_join(L0)) != observable.rows:
        raise UnsupportedInputError(
            "row(L0) is not contained in the observable row space; "
            "the Kronecker reduction's precondition is not met, so this input is "
            "unsupported rather than proven infeasible"
        )
    return observable, increments


def _solve(A, C, L0, q, model):
    if model == "row-slots":
        return solve_paper_ii_slots(A, C, L0, q=q)
    return solve_full_rank(
        A, C, L0, q=q, independent_of_output=(model == "output-independent")
    )


def _check_q(q, r0, n, p, model):
    if q is None:
        return
    if q < r0:
        raise InvalidInputError(f"q={q} is smaller than the number r0={r0} of prescribed rows")
    upper = n - p if model == "output-independent" else n
    if q > upper:
        raise InvalidInputError(f"q={q} exceeds the allowed upper bound {upper} for model {model}")


def decide(A, C, L0, q: int, model: str = "row-slots") -> DecisionResult:
    """DEC: is there an observer of order exactly q?"""
    A, C, L0 = _matrices(A, C, L0)
    _check_model_input(model, C, L0)
    _check_supported(A, C, L0)
    _check_q(q, L0.rows, A.rows, rank(C), model)
    orders, witness = _solve(A, C, L0, q, model)
    return DecisionResult(feasible=witness is not None, q=q, model=model)


def optimize(A, C, L0, model: str = "row-slots") -> OptimizationResult:
    """OPT: the exact minimum order and the full feasible order spectrum."""
    A, C, L0 = _matrices(A, C, L0)
    _check_model_input(model, C, L0)
    _check_supported(A, C, L0)
    orders, _ = _solve(A, C, L0, None, model)
    return OptimizationResult(
        q_min=(min(orders) if orders else None),
        feasible_orders=tuple(orders),
        model=model,
    )


def find(A, C, L0, q: Optional[int] = None, model: str = "row-slots") -> WitnessResult:
    """FIND: construct an exact rational witness, at q or at the minimum order."""
    A, C, L0 = _matrices(A, C, L0)
    _check_model_input(model, C, L0)
    _check_supported(A, C, L0)
    _check_q(q, L0.rows, A.rows, rank(C), model)
    orders, L = _solve(A, C, L0, q, model)
    q_min = min(orders) if orders else None
    if L is None:
        return WitnessResult(q_min=q_min, q=None, L=None, R=None, model=model)
    report = _verify(A, C, L, model=model, L0=L0)
    if not report.valid:
        raise RuntimeError(
            "internal consistency failure: the recovered witness does not satisfy the "
            "original rank conditions; this is a solver bug, not an infeasible instance"
        )
    R = L[L0.rows:, :] if L.rows > L0.rows else zeros(0, A.rows)
    return WitnessResult(q_min=q_min, q=L.rows, L=L, R=R, model=model, verification=report)


def lower_bound(A, C, L0) -> BoundResult:
    """BOUND: a proven order lower bound (spectral bound; trivial bound when s0 = 0)."""
    A, C, L0 = _matrices(A, C, L0)
    return _spectral_bound(A, C, L0)


def verify(A, C, L, model: str = "row-slots", L0=None) -> VerificationResult:
    """VERIFY: independent check of (5a), (5b) and the model's rank constraint."""
    A = A if isinstance(A, Matrix) else matrix_from_data(A, "A")
    n = A.rows
    C = C if isinstance(C, Matrix) else matrix_from_data(C, "C", n)
    L0m = None if L0 is None else (L0 if isinstance(L0, Matrix) else matrix_from_data(L0, "L0", n))
    return _verify(A, C, L, model=model, L0=L0m)
