from __future__ import annotations

import sympy as sp
from sympy import Matrix, zeros

t = sp.symbols("t")

from ..core import columns, rank, row_basis
from .reduction import (filtered_coefficient_chains, observability_staircase,
    right_block_lengths)
from .sections import Sections
from .selection import interpolated_determinant, rank_at_roots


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


def solve_full_rank(A: Matrix, C: Matrix, pinned: Matrix, q=None, independent_of_output=False):
    """Exact row-full-rank solver; optionally require [C;L] to be independent."""
    n = A.rows
    output = row_basis(C) if independent_of_output else zeros(0, n)
    fixed = output.col_join(pinned)
    if rank(fixed) != fixed.rows:
        return (), None

    observable, increments = observability_staircase(A, C)
    if rank(observable.col_join(pinned)) != observable.rows:
        return (), None

    constraints = C.col_join(C * A)
    N = columns(n, constraints.nullspace())
    realization = N.row_join(A * N)
    observable_images = observable * realization
    environment = row_basis(observable_images)
    lengths = right_block_lengths(increments)

    chains = filtered_coefficient_chains(
        environment[:, :N.cols].T,
        environment[:, N.cols:].T,
        max(lengths, default=-1),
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
    feasible_by_order = {}

    for source_dim, degrees in sections.dimensions().items():
        lower = pinned.rows + source_dim - rank(W0)
        upper = min(source_dim + kappa, n - output.rows)
        for order in range(lower, upper + 1):
            feasible_by_order.setdefault(order, degrees)

    orders = tuple(sorted(feasible_by_order))
    if not orders or (q is not None and q not in feasible_by_order):
        return orders, None

    order = orders[0] if q is None else q
    target_pairs = sections.witness(feasible_by_order[order]) * standard
    if rank(target_pairs.col_join(W0)) != target_pairs.rows:
        raise ArithmeticError("Recovered compressed row space does not contain the pinned part")

    lifted = lift(realization, fixed, target_pairs, order + output.rows)
    result = lifted[output.rows:, :]
    if result[:pinned.rows, :] != pinned:
        raise ArithmeticError("The original fixed rows were not preserved")
    if rank(output.col_join(result)) != order + output.rows:
        raise ArithmeticError("The lifted observer does not have the required row rank")

    # Independent compressed-model check, for every finite complex frequency.
    H = result * N
    G = result * A * N
    if rank(G.col_join(H)) != rank(H):
        raise ArithmeticError("Compressed condition (5a) failed")
    target_rank = rank(H)
    independent_rows = list(H.T.rref()[1])
    independent_cols = list(H.rref()[1])
    reference = interpolated_determinant(
        (t * H - G)[independent_rows, independent_cols]
    )
    if reference.is_zero:
        raise ArithmeticError("Could not construct a nonzero pencil minor")
    if reference.degree() > 0 and rank_at_roots(t * H - G, reference.sqf_part()) != target_rank:
        raise ArithmeticError("Compressed condition (5b) failed at a finite algebraic frequency")

    return orders, result


def solve_paper_ii_slots(A: Matrix, C: Matrix, L0: Matrix, q=None):
    """Paper II row-slot convention: dependent fixed slots and zero padding allowed."""
    n = A.rows
    pinned_basis = row_basis(L0)
    orders_basis, basis_witness = solve_full_rank(A, C, pinned_basis, q=None)
    if basis_witness is None:
        return (), None

    minimum = L0.col_join(basis_witness[pinned_basis.rows:, :])
    feasible_orders = tuple(range(minimum.rows, n + 1))
    if not feasible_orders or (q is not None and q not in feasible_orders):
        return feasible_orders, None

    chosen_order = feasible_orders[0] if q is None else q
    witness = minimum.col_join(zeros(chosen_order - minimum.rows, n))
    return feasible_orders, witness


# ---------------------------------------------------------------------------
# Original-condition verifier: exact (5a) and all finite complex lambda (5b)
# ---------------------------------------------------------------------------
