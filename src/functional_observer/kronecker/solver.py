"""Kronecker reduction: analysis (DEC/OPT) and witness recovery (FIND) are separate."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Dict, Optional, Tuple

import sympy as sp
from sympy import Matrix, zeros

from ..core import columns, rank, row_basis
from .reduction import (filtered_coefficient_chains, observability_staircase,
    right_block_lengths)
from .sections import Sections
from .selection import interpolated_determinant, rank_at_roots

t = sp.symbols("t")


@dataclass
class Analysis:
    """Everything DEC/OPT need, plus the payload FIND needs for recovery."""

    model: str
    n: int
    r0: int
    p: int
    orders: Tuple[int, ...]
    reason: str = ""
    independent_of_output: bool = False
    pinned: Optional[Matrix] = None
    output: Optional[Matrix] = None
    fixed: Optional[Matrix] = None
    realization: Optional[Matrix] = None
    N: Optional[Matrix] = None
    standard: Optional[Matrix] = None
    W0: Optional[Matrix] = None
    sections: Optional[Sections] = None
    feasible_by_order: Dict[int, Any] = field(default_factory=dict)
    kappa: int = 0
    pinned_basis: Optional[Matrix] = None
    basis_analysis: Optional["Analysis"] = None


def lift(realization: Matrix, pinned: Matrix, row_pairs: Matrix, q: int) -> Matrix:
    current = pinned
    images = current * realization

    for i in range(row_pairs.rows):
        image = row_pairs[i, :]
        if rank(images.col_join(image)) > rank(images):
            solution, parameters = realization.T.gauss_jordan_solve(image.T)
            current = current.col_join(solution.subs({p: 0 for p in parameters}).T)
            images = images.col_join(image)

    for kernel_vector in realization.T.nullspace():
        if current.rows == q:
            break
        enlarged = current.col_join(kernel_vector.T)
        if rank(enlarged) > current.rows:
            current = enlarged

    if current.rows != q or rank(current) != q:
        raise ArithmeticError("Could not lift the compressed subspace to the requested row rank")
    return current


def analyze_full_rank(A: Matrix, C: Matrix, pinned: Matrix,
                      independent_of_output: bool = False) -> Analysis:
    """Preprocess and DP; does not construct any witness."""
    n = A.rows
    output = row_basis(C) if independent_of_output else zeros(0, n)
    fixed = output.col_join(pinned)
    if rank(fixed) != fixed.rows:
        return Analysis(model="", n=n, r0=pinned.rows, p=rank(C), orders=(),
                        reason="the prescribed rows are not independent together with C")
    observable, increments = observability_staircase(A, C)
    if rank(observable.col_join(pinned)) != observable.rows:
        # Necessary condition: every feasible L has row(L) inside the observable space.
        return Analysis(model="", n=n, r0=pinned.rows, p=rank(C), orders=(),
                        reason="prescribed rows are not contained in the observable space")

    constraints = C.col_join(C * A)
    N = columns(n, constraints.nullspace())
    realization = N.row_join(A * N)
    environment = row_basis(observable * realization)
    lengths = right_block_lengths(increments)
    chains = filtered_coefficient_chains(
        environment[:, :N.cols].T, environment[:, N.cols:].T, max(lengths, default=-1)
    )
    recovered_lengths = tuple(sorted(len(chain) - 1 for chain in chains))
    if recovered_lengths != tuple(sorted(lengths)):
        raise ArithmeticError(
            f"Kernel-chain extraction mismatch: expected {lengths}, got {recovered_lengths}"
        )
    transform = columns(environment.rows, [v for chain in chains for v in chain])
    standard = transform.T * environment
    if standard.rows != environment.rows or rank(standard) != environment.rows:
        raise ArithmeticError("The extracted kernel chains do not form standard coordinates")

    W0 = pinned * realization
    coordinates = zeros(W0.rows, standard.rows)
    for i in range(W0.rows):
        solution, parameters = standard.T.gauss_jordan_solve(W0[i, :].T)
        coordinates[i, :] = solution.subs({p: 0 for p in parameters}).T

    sections = Sections(lengths, coordinates)
    kappa = sum(increments[:2]) - len(lengths) - output.rows
    s0 = rank(W0)
    feasible_by_order: Dict[int, Any] = {}
    for source_dim, degrees in sections.dimensions().items():
        lower = pinned.rows + source_dim - s0
        upper = min(source_dim + kappa, n - output.rows)
        for order in range(lower, upper + 1):
            feasible_by_order.setdefault(order, degrees)

    return Analysis(model="", n=n, r0=pinned.rows, p=rank(C),
                    orders=tuple(sorted(feasible_by_order)),
                    independent_of_output=independent_of_output, pinned=pinned,
                    output=output, fixed=fixed, realization=realization, N=N,
                    standard=standard, W0=W0, sections=sections,
                    feasible_by_order=feasible_by_order, kappa=kappa)


def analyze_slots(A: Matrix, C: Matrix, L0: Matrix) -> Analysis:
    """Row-slot model: dependent fixed rows and zero padding allowed."""
    n = A.rows
    pinned_basis = row_basis(L0)
    basis = analyze_full_rank(A, C, pinned_basis, independent_of_output=False)
    if not basis.orders:
        return Analysis(model="row-slots", n=n, r0=L0.rows, p=rank(C), orders=(),
                        reason=basis.reason, pinned=L0, pinned_basis=pinned_basis,
                        basis_analysis=basis)
    minimum_rows = L0.rows + (basis.orders[0] - pinned_basis.rows)
    orders = tuple(range(minimum_rows, n + 1))
    return Analysis(model="row-slots", n=n, r0=L0.rows, p=rank(C), orders=orders,
                    pinned=L0, pinned_basis=pinned_basis, basis_analysis=basis)


def analyze(A: Matrix, C: Matrix, L0: Matrix, model: str) -> Analysis:
    if model == "row-slots":
        return analyze_slots(A, C, L0)
    analysis = analyze_full_rank(A, C, L0,
                                  independent_of_output=(model == "output-independent"))
    analysis.model = model
    return analysis


def recover_witness(analysis: Analysis, order: int) -> Optional[Matrix]:
    """FIND only: construct the exact rational witness of the requested order."""
    if order not in analysis.orders:
        return None
    if analysis.model == "row-slots":
        basis = analysis.basis_analysis
        basis_witness = recover_witness(basis, basis.orders[0])
        minimum = analysis.pinned.col_join(basis_witness[analysis.pinned_basis.rows:, :])
        if order < minimum.rows:
            return None
        return minimum.col_join(zeros(order - minimum.rows, analysis.n))

    target_pairs = analysis.sections.witness(analysis.feasible_by_order[order]) * analysis.standard
    if rank(target_pairs.col_join(analysis.W0)) != target_pairs.rows:
        raise ArithmeticError("Recovered compressed row space does not contain the prescribed part")
    lifted = lift(analysis.realization, analysis.fixed, target_pairs,
                  order + analysis.output.rows)
    result = lifted[analysis.output.rows:, :]
    if result[:analysis.pinned.rows, :] != analysis.pinned:
        raise ArithmeticError("The original prescribed rows were not preserved")
    if rank(analysis.output.col_join(result)) != order + analysis.output.rows:
        raise ArithmeticError("The lifted observer does not have the required row rank")

    # The compressed pencil is built from N and A N, both stored in realization.
    H = result * analysis.realization[:, :analysis.N.cols]
    G = result * analysis.realization[:, analysis.N.cols:]
    if rank(G.col_join(H)) != rank(H):
        raise ArithmeticError("Compressed condition (5a) failed")
    target_rank = rank(H)
    independent_rows = list(H.T.rref()[1])
    independent_cols = list(H.rref()[1])
    reference = interpolated_determinant((t * H - G)[independent_rows, independent_cols])
    if reference.is_zero:
        raise ArithmeticError("Could not construct a nonzero pencil minor")
    if reference.degree() > 0 and rank_at_roots(t * H - G, reference.sqf_part()) != target_rank:
        raise ArithmeticError("Compressed condition (5b) failed at a finite algebraic frequency")
    return result


def solve_full_rank(A: Matrix, C: Matrix, pinned: Matrix, q=None,
                    independent_of_output: bool = False):
    """Backward-compatible wrapper: analyze + optional witness recovery."""
    analysis = analyze_full_rank(A, C, pinned, independent_of_output)
    if q is None:
        if not analysis.orders:
            return (), None
        return analysis.orders, recover_witness(analysis, analysis.orders[0])
    if q not in analysis.orders:
        return analysis.orders, None
    return analysis.orders, recover_witness(analysis, q)


def solve_paper_ii_slots(A: Matrix, C: Matrix, L0: Matrix, q=None):
    """Backward-compatible wrapper for the row-slot model."""
    analysis = analyze_slots(A, C, L0)
    if not analysis.orders:
        return (), None
    order = analysis.orders[0] if q is None else q
    if order not in analysis.orders:
        return analysis.orders, None
    return analysis.orders, recover_witness(analysis, order)
