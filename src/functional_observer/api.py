"""公开接口：decide / optimize / find / lower_bound / verify。"""

from __future__ import annotations

from typing import Optional

from sympy import Matrix, zeros

from .bounds import spectral_lower_bound as _spectral_bound
from .core import MODELS, as_matrix, rank, validate_input, validate_model
from .errors import InvalidInputError, UnsupportedInputError
from .kronecker import solver
from .results import (
    BoundResult,
    DecisionResult,
    OptimizationResult,
    VerificationResult,
    WitnessResult,
)
from .verification import verify as _verify


def _matrices(A, C, L0):
    A = as_matrix(A, "A")
    n = A.rows
    C = as_matrix(C, "C", n)
    L0 = as_matrix(L0, "L0", n)
    validate_input(A, C, L0)
    return A, C, L0


def _check_q(q, r0, n, p, model, allow_none: bool = False):
    if q is None:
        if allow_none:
            return
        raise InvalidInputError("q 必须是整数（只有 find 允许 None）")
    if isinstance(q, bool) or not isinstance(q, int):
        raise InvalidInputError(f"q must be an integer, got {q!r}")
    if q < r0:
        raise InvalidInputError(f"q={q} 小于规定行数 r0={r0}")
    upper = n - p if model == "output-independent" else n
    if q > upper:
        raise InvalidInputError(f"q={q} 超过模型 {model} 的允许上界 {upper}")


def _check_model_input(model, C, L0):
    validate_model(model)
    if model == "row-full-rank" and rank(L0) != L0.rows:
        raise InvalidInputError("row-full-rank 要求规定行 L0 线性无关")
    if model == "output-independent" and rank(C.col_join(L0)) != rank(C) + L0.rows:
        raise InvalidInputError("output-independent 要求 rank([C;L0]) = rank(C) + r0")


def decide(A, C, L0, q: int, model: str = "row-slots") -> DecisionResult:
    """DEC：是否存在恰为 q 行的观测器？不构造见证。"""
    A, C, L0 = _matrices(A, C, L0)
    _check_model_input(model, C, L0)
    _check_q(q, L0.rows, A.rows, rank(C), model, allow_none=False)
    analysis = solver.analyze(A, C, L0, model)
    return DecisionResult(feasible=q in analysis.orders, q=q, model=model)


def optimize(A, C, L0, model: str = "row-slots") -> OptimizationResult:
    """OPT：精确最小阶与完整可行阶谱。不构造见证。"""
    A, C, L0 = _matrices(A, C, L0)
    _check_model_input(model, C, L0)
    analysis = solver.analyze(A, C, L0, model)
    return OptimizationResult(
        q_min=(min(analysis.orders) if analysis.orders else None),
        feasible_orders=tuple(analysis.orders),
        model=model,
    )


def find(A, C, L0, q: Optional[int] = None, model: str = "row-slots") -> WitnessResult:
    """FIND：构造精确有理见证；只有这个函数会恢复见证。"""
    A, C, L0 = _matrices(A, C, L0)
    _check_model_input(model, C, L0)
    _check_q(q, L0.rows, A.rows, rank(C), model, allow_none=True)
    analysis = solver.analyze(A, C, L0, model)
    q_min = min(analysis.orders) if analysis.orders else None
    if not analysis.orders:
        return WitnessResult(q_min=None, q=None, L=None, R=None, model=model)
    order = analysis.orders[0] if q is None else q
    L = solver.recover_witness(analysis, order)
    if L is None:
        return WitnessResult(q_min=q_min, q=None, L=None, R=None, model=model)
    report = _verify(A, C, L, model=model, L0=L0, q=order)
    if not report.valid:
        raise RuntimeError(
            "内部一致性失败：恢复出的见证不满足原始秩条件；这是求解器缺陷，"
            "不是该实例不可行"
        )
    R = L[L0.rows:, :] if L.rows > L0.rows else zeros(0, A.rows)
    return WitnessResult(q_min=q_min, q=L.rows, L=L, R=R, model=model, verification=report)


def lower_bound(A, C, L0) -> BoundResult:
    """BOUND：已证阶数下界（谱下界；s0 = 0 时退化为平凡下界）。"""
    A, C, L0 = _matrices(A, C, L0)
    return _spectral_bound(A, C, L0)


def verify(A, C, L, model: str = "row-slots", L0=None,
           q: Optional[int] = None) -> VerificationResult:
    """VERIFY：独立检查 (5a)、(5b) 与模型的秩约束。"""
    validate_model(model)
    A = as_matrix(A, "A")
    n = A.rows
    C = as_matrix(C, "C", n)
    L0m = None if L0 is None else as_matrix(L0, "L0", n)
    return _verify(A, C, L, model=model, L0=L0m, q=q)
