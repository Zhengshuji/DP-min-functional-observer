"""Unified result types for the public API."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Dict, Optional, Tuple

from sympy import Matrix


@dataclass(frozen=True)
class DecisionResult:
    feasible: bool
    q: int
    model: str


@dataclass(frozen=True)
class OptimizationResult:
    q_min: Optional[int]
    feasible_orders: Tuple[int, ...]
    model: str


@dataclass
class WitnessResult:
    q_min: Optional[int]
    q: Optional[int]
    L: Optional[Matrix]
    R: Optional[Matrix]
    model: str
    verification: Optional[Any] = None


@dataclass(frozen=True)
class BoundResult:
    lower_bound: int
    details: Dict[str, Any] = field(default_factory=dict)


@dataclass(frozen=True)
class VerificationResult:
    valid: bool
    algebraic: bool
    spectral: bool
    details: Dict[str, Any] = field(default_factory=dict)
