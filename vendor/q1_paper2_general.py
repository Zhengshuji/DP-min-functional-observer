#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""General exact-rational solver for the Paper II functional-observer model.

Requires: sympy >= 1.12

Input JSON:
  {"A": [[...]], "C": [[...]], "L0": [[...]], "q": 4}

Entries should preferably be integers or rational strings such as "-3/7".
Decimal JSON numbers are parsed as exact decimal rationals (e.g. 0.1 -> 1/10).

Modes:
  paper-ii             q row slots; dependent fixed rows and zero padding allowed.
  row-full-rank        all rows of L must be linearly independent.
  output-independent   additionally require rank([C;L]) = rank(C) + q.

The algorithm follows the exact prototype in workspace/kronecker/verification/verify_pinned_pipeline.py:
  observability staircase -> right minimal indices -> rational kernel-chain
  coordinates -> allowed-section profiles -> splitting-degree DP -> exact
  rational witness recovery. The final verifier checks the original (5a) and
  (5b); (5b) is certified for every finite complex lambda by the Smith form
  over Q[lambda].

This is an exact-arithmetic research implementation, not a high-performance
computer-algebra package. Its correctness relies on the Paper II model
hypotheses and the accompanying mathematical proofs.
"""

from __future__ import annotations

import argparse
import json
import sys
from collections import deque
from math import factorial, lcm
from pathlib import Path
from typing import Iterable, Optional

import sympy as sp
from sympy import Matrix, Poly, QQ, eye, zeros
from sympy.matrices.normalforms import smith_normal_form


# ---------------------------------------------------------------------------
# Paper II appendix example (the same exact input as the example-only script)
# ---------------------------------------------------------------------------

PAPER_II_EXAMPLE = {
    "A": [
        [0, 1, 0, 1, 0, 0, 0, 0],
        [0, -1, 1, 0, 0, 0, 0, -1],
        [1, 0, -1, 1, 0, 0, 1, -1],
        [-1, -1, 0, -2, 0, 0, 0, 0],
        [0, 0, 0, 0, -2, 0, 0, 1],
        [0, 0, 0, 0, 0, -2, 1, 0],
        [0, 0, 0, 0, 0, -1, -2, 1],
        [0, 0, 0, 0, 0, 0, 1, -2],
    ],
    "C": [
        [-2, -2, 2, -2, -1, 0, 1, -3],
        [0, 0, 1, 2, 2, 3, -1, -2],
    ],
    "L0": [
        [-2, -1, -2, -3, -1, 3, 2, 0],
        [1, -1, -2, 1, 0, 2, 0, 1],
    ],
}


t = sp.symbols("t")
lam = sp.symbols("lam")


# ---------------------------------------------------------------------------
# Exact input and matrix utilities
# ---------------------------------------------------------------------------

def as_rational(value):
    if isinstance(value, float):
        # JSON decimal numbers are interpreted as exact decimal rationals.
        return sp.Rational(str(value))
    return sp.Rational(str(value))


def matrix_from_data(data, name: str, ncols: Optional[int] = None) -> Matrix:
    if data is None:
        raise ValueError(f"Missing matrix {name}")
    if len(data) == 0:
        if ncols is None:
            raise ValueError(f"Cannot infer the number of columns of empty matrix {name}")
        return zeros(0, ncols)
    if not isinstance(data, list) or any(not isinstance(row, list) for row in data):
        raise ValueError(f"{name} must be a list of row lists")
    width = len(data[0])
    if any(len(row) != width for row in data):
        raise ValueError(f"Rows of {name} have inconsistent lengths")
    if ncols is not None and width != ncols:
        raise ValueError(f"{name} must have {ncols} columns, got {width}")
    return Matrix([[as_rational(x) for x in row] for row in data])


def row_basis(M: Matrix) -> Matrix:
    rows = M.rowspace()
    return Matrix.vstack(*rows) if rows else zeros(0, M.cols)


def columns(height: int, vectors: Iterable[Matrix]) -> Matrix:
    vectors = list(vectors)
    return Matrix.hstack(*vectors) if vectors else zeros(height, 0)


def rank(M: Matrix) -> int:
    return int(M.rank())


def qpoly(expr) -> Poly:
    return Poly(sp.expand(expr), t, domain=QQ)


def matrix_to_json(M: Matrix):
    return [[str(sp.cancel(M[i, j])) for j in range(M.cols)] for i in range(M.rows)]


def validate_input(A: Matrix, C: Matrix, L0: Matrix):
    if A.rows != A.cols:
        raise ValueError(f"A must be square, got {A.rows}x{A.cols}")
    n = A.rows
    if C.cols != n or L0.cols != n:
        raise ValueError("A, C, and L0 must have the same state dimension")
    return n


# ---------------------------------------------------------------------------
# Observability staircase and right Kronecker minimal indices
# ---------------------------------------------------------------------------

def observability_staircase(A: Matrix, C: Matrix):
    """Return a rational row basis of O=span{C,CA,...} and rank increments."""
    rows = zeros(0, A.rows)
    block = C
    increments = []
    for _ in range(A.rows):
        extended = rows.col_join(block)
        _, pivots = extended.T.rref()
        growth = len(pivots) - rows.rows
        if growth == 0:
            break
        rows = extended[list(pivots), :]
        increments.append(growth)
        block = block * A
    return rows, tuple(increments)


def right_block_lengths(increments):
    """Right minimal indices of the original row-pair pencil; no I_0 blocks."""
    lengths = []
    padded = (*increments[1:], 0)
    for j, (current, following) in enumerate(zip(increments, padded), start=1):
        if j >= 3:
            lengths.extend([j - 2] * (current - following))
    return tuple(lengths)


# ---------------------------------------------------------------------------
# Polynomial kernel chains: recover rational Kronecker block coordinates
# ---------------------------------------------------------------------------

def coefficient_system(H: Matrix, G: Matrix, degree: int) -> Matrix:
    rows, cols = H.shape
    equations = zeros(rows * (degree + 2), cols * (degree + 1))
    for j in range(degree + 1):
        start = j * cols
        equations[j * rows:(j + 1) * rows, start:start + cols] = -G
        equations[(j + 1) * rows:(j + 2) * rows, start:start + cols] = H
    return equations


def filtered_coefficient_chains(H: Matrix, G: Matrix, max_degree: int):
    """Extract all minimal-index chains from one truncated polynomial kernel."""
    if max_degree < 0 or H.cols == 0:
        return []

    width = H.cols
    _, independent_rows = H.row_join(G).T.rref()
    Hc = H[list(independent_rows), :]
    Gc = G[list(independent_rows), :]
    kernel = coefficient_system(Hc, Gc, max_degree).nullspace()
    by_degree = [[] for _ in range(max_degree + 1)]

    for vector in kernel:
        nonzero = [i for i, entry in enumerate(vector) if entry != 0]
        if not nonzero:
            continue
        last = max(nonzero) // width
        chain = [vector[i * width:(i + 1) * width, :] for i in range(last + 1)]
        by_degree[last].append(chain)

    previous_endpoints = zeros(width, 0)
    chains = []
    for candidates in by_degree:
        endpoints = previous_endpoints.row_join(
            columns(width, [chain[-1] for chain in candidates])
        )
        _, pivots = endpoints.rref()
        chains.extend(
            candidates[j - previous_endpoints.cols]
            for j in pivots if j >= previous_endpoints.cols
        )
        previous_endpoints = endpoints[:, list(pivots)]
    return chains


# ---------------------------------------------------------------------------
# Exact univariate polynomial and all-frequency rank utilities
# ---------------------------------------------------------------------------

def generic_specialization(M: Matrix) -> Matrix:
    """Integer specialization preserving zero/nonzero status of every minor."""
    if M.rows == 0 or M.cols == 0:
        return M
    polys = [qpoly(entry) for entry in M]
    coefficients = [coefficient for poly in polys for coefficient in poly.all_coeffs()]
    denominator = lcm(*[int(coefficient.q) for coefficient in coefficients]) if coefficients else 1
    height = max([abs(int(coefficient * denominator)) for coefficient in coefficients] or [1])
    degree = max([poly.degree() for poly in polys if not poly.is_zero] or [0])
    order = min(M.shape)
    bound = (order * (degree + 1) * max(1, height)) ** order
    point = bound + 2
    return Matrix(M.rows, M.cols, [denominator * poly.eval(point) for poly in polys])


def polynomial_pivots(M: Matrix):
    return generic_specialization(M).rref()[1]


def rank_strata(M: Matrix, squarefree: Poly):
    """Partition roots of squarefree polynomial by exact matrix rank (gcd splits)."""
    squarefree = squarefree.monic()
    if squarefree.degree() <= 0:
        return []
    entries = [
        [qpoly(M[i, j]).rem(squarefree) for j in range(M.cols)]
        for i in range(M.rows)
    ]
    pending = [(squarefree, entries, 0)]
    result = []

    while pending:
        factor, current, current_rank = pending.pop()
        pivot = next(
            ((i, j) for i, row in enumerate(current)
             for j, entry in enumerate(row) if not entry.is_zero),
            None,
        )
        if pivot is None:
            result.append((factor, current_rank))
            continue

        i, j = pivot
        common = factor.gcd(current[i][j])
        if common.degree() > 0:
            pending.append((common, [[entry.rem(common) for entry in row] for row in current], current_rank))
            factor = factor.exquo(common)
            if factor.degree() <= 0:
                continue
            current = [[entry.rem(factor) for entry in row] for row in current]

        inverse = current[i][j].invert(factor)
        reduced = []
        for row_index, row in enumerate(current):
            if row_index == i:
                continue
            multiplier = (row[j] * inverse).rem(factor)
            reduced.append([
                (entry - multiplier * current[i][column]).rem(factor)
                for column, entry in enumerate(row) if column != j
            ])
        pending.append((factor, reduced, current_rank + 1))

    return result


def rank_at_roots(M: Matrix, squarefree: Poly) -> int:
    strata = rank_strata(M, squarefree)
    return min((r for _, r in strata), default=rank(M))


def independent_representatives(labels, independent):
    """Matroid intersection by shortest augmenting paths (linear/partition)."""
    selected = set()
    ground = range(len(labels))
    while True:
        outside = [i for i in ground if i not in selected]
        parent = {i: None for i in outside if independent(selected | {i})}
        queue = deque(parent)
        owner = {labels[i]: i for i in selected}
        while queue:
            index = queue.popleft()
            if index in selected:
                adjacent = [
                    j for j in outside
                    if j not in parent and independent((selected - {index}) | {j})
                ]
            else:
                conflict = owner.get(labels[index])
                if conflict is None:
                    while index is not None:
                        selected.symmetric_difference_update({index})
                        index = parent[index]
                    break
                adjacent = [conflict] if conflict not in parent else []
            for neighbor in adjacent:
                parent[neighbor] = index
                queue.append(neighbor)
        else:
            return tuple(sorted(selected))
        if len(selected) == len(set(labels)):
            return tuple(sorted(selected))


# ---------------------------------------------------------------------------
# Polynomial determinants, quotient-ring ranks, and Pluecker defects
# ---------------------------------------------------------------------------

def interpolate_integer_nodes(values):
    """Newton interpolation at 0,...,D over Q."""
    result = Poly(0, t, domain=QQ)
    basis = Poly(1, t, domain=QQ)
    differences = list(values)
    for j in range(len(values)):
        result += basis * (differences[0] / factorial(j))
        differences = [b - a for a, b in zip(differences, differences[1:])]
        basis *= Poly(t - j, t, domain=QQ)
    return result


def minor_degree_bound(M: Matrix) -> int:
    row_degrees = [
        max([qpoly(entry).degree() for entry in row if entry != 0] or [0])
        for row in M.tolist()
    ]
    return sum(sorted(row_degrees, reverse=True)[:M.cols])


def interpolated_determinant(M: Matrix) -> Poly:
    bound = minor_degree_bound(M)
    return interpolate_integer_nodes([M.subs(t, j).det() for j in range(bound + 1)])


def reference_minor(frame: Matrix) -> Poly:
    row_indices = list(polynomial_pivots(frame.T))
    if len(row_indices) != frame.cols:
        raise ArithmeticError("Could not find a nonzero full-column minor")
    return interpolated_determinant(frame[row_indices, :])


def quotient_rank(M: Matrix, modulus: Poly) -> int:
    """Q-rank of M acting from Q[t]/(modulus)^cols to ^rows."""
    modulus = modulus.monic()
    degree = modulus.degree()
    rows, cols = M.shape
    if degree <= 0 or rows == 0 or cols == 0:
        return 0
    image_columns = []
    for j in range(cols):
        for power in range(degree):
            column = []
            for i in range(rows):
                residue = qpoly(M[i, j] * t**power).rem(modulus)
                column.extend(residue.nth(k) for k in range(degree))
            image_columns.append(column)
    return Matrix(
        rows * degree, cols * degree,
        lambda i, j: image_columns[j][i]
    ).rank()


def representatives_at_roots(M: Matrix, labels, count: int, squarefree: Poly) -> bool:
    """Check the partition-matroid representatives at every root, using gcd splits."""
    pending = [squarefree.monic()] if squarefree.degree() > 0 else []
    while pending:
        factor = pending.pop()
        cache = {}

        def independent(indices):
            key = tuple(sorted(indices))
            if key not in cache:
                if not key:
                    cache[key] = True
                else:
                    good = Poly(1, t, domain=QQ)
                    for piece, local_rank in rank_strata(M[:, list(key)], factor):
                        if local_rank == len(key):
                            good *= piece
                    if 0 < good.degree() < factor.degree():
                        raise SplitRoots((good, factor.exquo(good)))
                    cache[key] = good.degree() == factor.degree()
            return cache[key]

        try:
            if len(independent_representatives(labels, independent)) != count:
                return False
        except SplitRoots as split:
            pending.extend(split.factors)
    return True


class SplitRoots(Exception):
    def __init__(self, factors):
        self.factors = factors


def full_column_rank_everywhere(finite: Matrix, infinity: Matrix) -> bool:
    if finite.cols == 0:
        return True
    if infinity.rank() != finite.cols:
        return False
    minor = reference_minor(finite)
    return minor.degree() == 0 or rank_at_roots(finite, minor.sqf_part()) == finite.cols


# ---------------------------------------------------------------------------
# Allowed section spaces and splitting-degree dynamic programming
# ---------------------------------------------------------------------------

class Sections:
    def __init__(self, lengths, pinned_coordinates: Matrix):
        self.lengths = tuple(lengths)
        self.size = len(lengths)
        self.source_dim = sum(lengths) + self.size
        self.degree_sum = sum(lengths)
        self.offsets = []
        offset = 0
        for a in lengths:
            self.offsets.append(offset)
            offset += a + 1

        self.spaces = {}
        for e in range(max(lengths, default=-1) + 1):
            terms = [
                (i, p)
                for i, a in enumerate(lengths)
                for p in range(a - e + 1)
            ]
            equations = zeros(pinned_coordinates.rows * (e + 1), len(terms))
            for row in range(pinned_coordinates.rows):
                for h in range(e + 1):
                    equation_row = row * (e + 1) + h
                    for column, (block, power) in enumerate(terms):
                        equations[equation_row, column] = pinned_coordinates[
                            row, self.offsets[block] + power + h
                        ]
            self.spaces[e] = (terms, equations.nullspace())

    def evaluate(self, e, vectors, reversed_chart=False):
        terms = self.spaces[e][0]
        result = zeros(self.size, len(vectors))
        for j, vector in enumerate(vectors):
            for (block, power), coefficient in zip(terms, vector):
                exponent = self.lengths[block] - e - power if reversed_chart else power
                result[block, j] += coefficient * t**exponent
        return result

    def profile(self, e):
        vectors = self.spaces[e][1]
        finite = self.evaluate(e, vectors)
        reverse = self.evaluate(e, vectors, reversed_chart=True)
        selected = list(polynomial_pivots(finite))
        g = len(selected)
        if g == 0:
            return 0, 0, 0

        frame = finite[:, selected]
        reverse_frame = reverse[:, selected]
        delta = reference_minor(frame).monic()

        c = min(g, reverse.subs(t, 0).rank())
        if c and delta.degree() > 0:
            c = min(c, rank_at_roots(finite, delta.sqf_part()))

        finite_degree = 0 if delta.degree() == 0 else (
            g * delta.degree() - quotient_rank(frame, delta)
        )
        truncation = Poly(t ** (minor_degree_bound(reverse_frame) + 1), t, domain=QQ)
        infinity_order = g * truncation.degree() - quotient_rank(reverse_frame, truncation)
        determinant_degree = g * e + finite_degree + infinity_order
        return g, c, determinant_degree

    def splitting_layers(self):
        profiles = {e: self.profile(e) for e in self.spaces}
        layers = [[max(self.spaces, default=0)] + [-1] * self.degree_sum]
        for j in range(1, self.size + 1):
            following = [-1] * (self.degree_sum + 1)
            for total, last in enumerate(layers[-1]):
                if last < 0:
                    continue
                for e in range(last + 1):
                    g, c, D = profiles[e]
                    new_sum = total + e
                    if new_sum > self.degree_sum or c < j:
                        continue
                    if g == j and new_sum != D:
                        continue
                    following[new_sum] = max(following[new_sum], e)
            layers.append(following)
        return layers, profiles

    def dimensions(self):
        layers, _ = self.splitting_layers()
        terminals = {self.source_dim: (0, 0)}
        for j, layer in enumerate(layers[1:], start=1):
            for total, last in enumerate(layer):
                if last >= 0:
                    terminals[self.source_dim - total - j] = (j, total)

        dimensions = {}
        for source_dimension, (j, total) in terminals.items():
            reversed_degrees = []
            while j:
                e = layers[j][total]
                reversed_degrees.append(e)
                total -= e
                j -= 1
            dimensions[source_dimension] = tuple(reversed(reversed_degrees))
        return dict(sorted(dimensions.items()))

    def fixed_type_tight_columns(self, degrees, spaces):
        count = len(degrees)
        if count == 0:
            return []

        finite = Matrix.hstack(*(self.evaluate(e, v) for e, v in zip(degrees, spaces)))
        infinity = Matrix.hstack(*(
            self.evaluate(e, v, reversed_chart=True).subs(t, 0)
            for e, v in zip(degrees, spaces)
        ))
        tags = [(label, index) for label, space in enumerate(spaces) for index in range(len(space))]
        labels = [label for label, _ in tags]
        generic = generic_specialization(finite)

        def generic_representatives(matrix, groups):
            cache = {}

            def independent(indices):
                key = tuple(sorted(indices))
                if key not in cache:
                    cache[key] = len(key) == rank(matrix[:, list(key)])
                return cache[key]

            return independent_representatives(groups, independent)

        chosen = generic_representatives(generic, labels)
        if len(chosen) != count:
            return None

        at_infinity = independent_representatives(
            labels,
            lambda indices: rank(infinity[:, sorted(indices)]) == len(indices),
        )
        if len(at_infinity) != count:
            return None

        reference = reference_minor(finite[:, list(chosen)])
        if not representatives_at_roots(finite, labels, count, reference.sqf_part()):
            return None

        tight_labels = set()
        for label in range(count):
            copies = [i for i, group in enumerate(labels) if group == label]
            doubled = generic_representatives(
                generic.row_join(generic[:, copies]), labels + [count] * len(copies)
            )
            if len(doubled) == count:
                tight_labels.add(label)

        tight = [i for i in chosen if labels[i] in tight_labels]
        if tight and not full_column_rank_everywhere(finite[:, tight], infinity[:, tight]):
            return None
        return [tags[i] for i in tight]

    def fixed_type_feasible(self, degrees, spaces):
        return self.fixed_type_tight_columns(degrees, spaces) is not None

    def choose_columns(self, degrees):
        spaces = [list(self.spaces[e][1]) for e in degrees]
        tight = self.fixed_type_tight_columns(degrees, spaces)
        if tight is None:
            raise ArithmeticError("The DP accepted a splitting type rejected by fixed-type test")
        for label, index in tight:
            spaces[label] = [spaces[label][index]]

        largest = sorted(self.lengths, reverse=True)[:len(degrees)]
        minor_degree = sum(largest) - sum(degrees)
        bound = max(1, 2 * minor_degree)

        for i, space in enumerate(spaces):
            while len(space) > 1:
                for c in range(bound + 1):
                    trial = space[:-2] + [space[-2] + c * space[-1]]
                    spaces[i] = trial
                    if self.fixed_type_feasible(degrees, spaces):
                        space = trial
                        break
                else:
                    raise ArithmeticError("Bounded line restrictions lost every feasible choice")

        chosen = [space[0] for space in spaces]
        if chosen:
            finite = Matrix.hstack(*(
                self.evaluate(e, [v]) for e, v in zip(degrees, chosen)
            ))
            infinity = Matrix.hstack(*(
                self.evaluate(e, [v], reversed_chart=True).subs(t, 0)
                for e, v in zip(degrees, chosen)
            ))
            if not full_column_rank_everywhere(finite, infinity):
                raise ArithmeticError("Recovered columns are not independent on P^1")
        return chosen

    def source_annihilator(self, degrees, chosen):
        sections = []
        for e, vector in zip(degrees, chosen):
            for shift in range(e + 1):
                section = zeros(1, self.source_dim)
                for (block, power), coefficient in zip(self.spaces[e][0], vector):
                    section[0, self.offsets[block] + power + shift] = coefficient
                sections.append(section)
        equations = Matrix.vstack(zeros(0, self.source_dim), *sections)
        return columns(self.source_dim, equations.nullspace()).T

    def witness(self, degrees):
        return self.source_annihilator(degrees, self.choose_columns(degrees))


# ---------------------------------------------------------------------------
# Lift compressed row-pair subspaces to original observer rows
# ---------------------------------------------------------------------------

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

def verify_observer(A: Matrix, C: Matrix, L: Matrix, independent_of_output=False):
    CA = C * A
    LA = L * A
    base = L.col_join(CA).col_join(C)
    extended = LA.col_join(L).col_join(CA).col_join(C)
    base_rank = rank(base)
    extended_rank = rank(extended)
    condition_5a = base_rank == extended_rank

    pencil = (lam * L - LA).col_join(CA).col_join(C)
    smith = smith_normal_form(pencil, domain=QQ.poly_ring(lam))
    diagonal = [
        Poly(smith[i, i], lam, domain=QQ)
        for i in range(min(pencil.shape))
    ]
    nonzero = [factor for factor in diagonal if not factor.is_zero]
    normal_rank = len(nonzero)
    condition_5b = (
        normal_rank == base_rank
        and all(factor.degree() == 0 for factor in nonzero)
    )

    output_rank = rank(C)
    output_independent = rank(C.col_join(L)) == output_rank + L.rows
    return {
        "rank_base": base_rank,
        "rank_extended": extended_rank,
        "condition_5a": condition_5a,
        "pencil_normal_rank": normal_rank,
        "condition_5b_all_finite_complex_lambda": condition_5b,
        "smith_nonzero_invariant_factors": [str(f.as_expr()) for f in nonzero],
        "rank_L": rank(L),
        "output_independent": output_independent,
        "requested_output_independence": independent_of_output,
    }


# ---------------------------------------------------------------------------
# High-level DEC / OPT / FIND API
# ---------------------------------------------------------------------------

def solve_instance(A: Matrix, C: Matrix, L0: Matrix, q=None, mode="paper-ii"):
    n = validate_input(A, C, L0)
    r0 = L0.rows
    p = rank(C)
    if r0 > n:
        raise ValueError(f"L0 has {r0} row slots, but n={n}")
    if q is not None:
        if q < r0:
            raise ValueError(f"q={q} is smaller than the number r0={r0} of fixed row slots")
        upper_q = n - p if mode == "output-independent" else n
        if q > upper_q:
            raise ValueError(f"q={q} exceeds the allowed upper bound {upper_q} for mode {mode}")

    observable, increments = observability_staircase(A, C)
    fixed_in_observable = rank(observable.col_join(L0)) == observable.rows
    if not fixed_in_observable:
        return {
            "mode": mode,
            "feasible_orders": [],
            "q_min": None,
            "requested_q": q,
            "dec": False if q is not None else None,
            "witness": None,
            "reason": "The fixed rows are not contained in the observable row space O.",
            "observability_rank": observable.rows,
            "observability_increments": list(increments),
        }

    if mode == "paper-ii":
        orders, L = solve_paper_ii_slots(A, C, L0, q)
        independent_of_output = False
    elif mode == "row-full-rank":
        if rank(L0) != L0.rows:
            return {
                "mode": mode, "feasible_orders": [], "q_min": None,
                "requested_q": q, "dec": False if q is not None else None,
                "witness": None,
                "reason": "The row-full-rank model requires the fixed rows of L0 to be independent.",
            }
        orders, L = solve_full_rank(A, C, L0, q=q, independent_of_output=False)
        independent_of_output = False
    elif mode == "output-independent":
        if rank(C.col_join(L0)) != p + L0.rows:
            return {
                "mode": mode, "feasible_orders": [], "q_min": None,
                "requested_q": q, "dec": False if q is not None else None,
                "witness": None,
                "reason": "The output-independent model requires [C;L0] to have rank rank(C)+r0.",
            }
        orders, L = solve_full_rank(A, C, L0, q=q, independent_of_output=True)
        independent_of_output = True
    else:
        raise ValueError("mode must be paper-ii, row-full-rank, or output-independent")

    q_min = orders[0] if orders else None
    requested = q if q is not None else q_min
    dec = (q in orders) if q is not None else None

    result = {
        "mode": mode,
        "feasible_orders": list(orders),
        "q_min": q_min,
        "requested_q": requested,
        "dec": dec,
        "witness": None,
        "reason": None if orders else "No feasible observer exists in this model.",
        "observability_rank": observable.rows,
        "observability_increments": list(increments),
        "right_minimal_indices": list(right_block_lengths(increments)),
    }

    if L is not None:
        if L.rows != requested:
            raise ArithmeticError(f"Witness has {L.rows} rows, expected {requested}")
        if L[:r0, :] != L0:
            raise ArithmeticError("FIND did not preserve L0 in its original row slots")
        verification = verify_observer(A, C, L, independent_of_output=independent_of_output)
        if not verification["condition_5a"] or not verification["condition_5b_all_finite_complex_lambda"]:
            raise ArithmeticError(f"Original conditions failed: {verification}")
        if mode == "row-full-rank" and verification["rank_L"] != L.rows:
            raise ArithmeticError("The row-full-rank requirement failed")
        if independent_of_output and not verification["output_independent"]:
            raise ArithmeticError("The output-independence requirement failed")
        result["witness"] = matrix_to_json(L)
        result["verification"] = verification
    return result


# ---------------------------------------------------------------------------
# CLI and self-tests
# ---------------------------------------------------------------------------

def load_instance(path: Path):
    data = json.loads(path.read_text(encoding="utf-8"))
    A = matrix_from_data(data["A"], "A")
    n = A.cols
    C = matrix_from_data(data.get("C", []), "C", n)
    L0 = matrix_from_data(data.get("L0", []), "L0", n)
    return A, C, L0, data.get("q")


def run_self_tests():
    # Paper II appendix instance: q_min=4, and exact original-pencil verification.
    A = matrix_from_data(PAPER_II_EXAMPLE["A"], "A")
    C = matrix_from_data(PAPER_II_EXAMPLE["C"], "C", A.cols)
    L0 = matrix_from_data(PAPER_II_EXAMPLE["L0"], "L0", A.cols)
    result = solve_instance(A, C, L0, mode="paper-ii")
    assert result["q_min"] == 4
    assert result["verification"]["condition_5a"]
    assert result["verification"]["condition_5b_all_finite_complex_lambda"]

    # A single right block has a nontrivial exact-order gap in row-full-rank mode.
    shift = Matrix([[0, 0, 0, 0], [1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0]])
    C1 = eye(4)[[3], :]
    orders, witness = solve_full_rank(shift, C1, zeros(0, 4))
    assert orders == (0, 1, 3, 4)
    assert witness is not None

    # Dependent fixed slots are accepted in Paper II's row-slot convention.
    repeated = eye(4)[[3, 3], :]
    orders, witness = solve_paper_ii_slots(shift, C1, repeated, q=4)
    assert orders == (2, 3, 4)
    assert witness is not None and witness.rows == 4
    assert witness[:2, :] == repeated

    # Output-independent exact-order spectrum remains distinct from row slots.
    shift2 = Matrix([[0, 0], [1, 0]])
    A2 = sp.diag(shift, shift2)
    C2 = eye(6)[[3, 5], :]
    L02 = eye(6)[[4], :]
    orders, witness = solve_full_rank(A2, C2, L02, independent_of_output=True)
    assert orders == (1, 4)
    assert witness is not None
    checked = verify_observer(A2, C2, witness, independent_of_output=True)
    assert checked["condition_5a"] and checked["condition_5b_all_finite_complex_lambda"]
    assert checked["output_independent"]

    # Similarity covariance: a dense rational change of state coordinates must
    # preserve the optimum and still produce a valid rational witness.
    P = eye(8) + sp.ones(8)
    A_sim, C_sim, L0_sim = P * A * P.inv(), C * P.inv(), L0 * P.inv()
    sim_result = solve_instance(A_sim, C_sim, L0_sim, mode="paper-ii")
    assert sim_result["q_min"] == 4
    assert sim_result["verification"]["condition_5b_all_finite_complex_lambda"]

    # Exercise the genuinely multicolumn selector: allowed section spaces can
    # have dimension > 1, so FIND must use the fixed-type selection procedure.
    for lengths, pinned in [
        ((2, 1), zeros(0, 5)),
        ((3, 1, 1), zeros(0, 8)),
        ((2, 2, 0), Matrix([[1] * 7])),
    ]:
        section_model = Sections(lengths, pinned)
        for splitting_type in set(section_model.dimensions().values()):
            recovered = section_model.witness(splitting_type)
            assert rank(recovered) == recovered.rows

    # A reducible squarefree modulus with both nonreal and real roots exercises
    # the exact gcd-splitting rank stratification.
    f = Poly((t**2 + 1) * (t - 2), t, domain=QQ)
    test_matrix = Matrix([[t**2 + 1, 0], [0, t - 2]])
    assert rank_at_roots(test_matrix, f) == 1
    return True


def main(argv=None):
    parser = argparse.ArgumentParser(description="Exact Paper II functional-observer DEC/OPT/FIND solver")
    parser.add_argument("input", nargs="?", type=Path, help="JSON file containing A, C, L0, and optionally q")
    parser.add_argument("--example", action="store_true", help="run the Paper II appendix example")
    parser.add_argument("--self-test", action="store_true", help="run built-in exact regression tests")
    parser.add_argument(
        "--mode", choices=["paper-ii", "row-full-rank", "output-independent"],
        default="paper-ii", help="choose the row model (default: paper-ii)",
    )
    parser.add_argument("--q", type=int, default=None, help="requested observer order; omit to compute OPT")
    parser.add_argument("--output", type=Path, default=None, help="write the full result and witness as JSON")
    args = parser.parse_args(argv)

    if args.self_test:
        run_self_tests()
        print("PASS: Paper II example, similarity covariance, multicolumn section selection, exact root strata, row-model regressions")
        return 0

    if args.example:
        data = PAPER_II_EXAMPLE
        A = matrix_from_data(data["A"], "A")
        C = matrix_from_data(data["C"], "C", A.cols)
        L0 = matrix_from_data(data["L0"], "L0", A.cols)
        input_q = None
    elif args.input is not None:
        A, C, L0, input_q = load_instance(args.input)
    else:
        parser.error("provide an input JSON file, --example, or --self-test")

    q = args.q if args.q is not None else input_q
    result = solve_instance(A, C, L0, q=q, mode=args.mode)

    print(f"mode = {result['mode']}")
    print(f"n = {A.rows}, rank(C) = {rank(C)}, r0 = {L0.rows}")
    print(f"observability rank = {result.get('observability_rank')}")
    print(f"rank increments = {result.get('observability_increments')}")
    print(f"right minimal indices = {result.get('right_minimal_indices')}")
    print(f"feasible orders = {result['feasible_orders']}")
    print(f"q_min = {result['q_min']}")

    if q is not None:
        print(f"DEC(q={q}) = {result['dec']}")
    if result.get("reason"):
        print(f"reason: {result['reason']}")
    if result.get("witness") is not None:
        print("FIND witness L =")
        sp.pprint(Matrix([[as_rational(x) for x in row] for row in result["witness"]]))
        verification = result["verification"]
        print("verification:")
        print(f"  rank([L;CA;C]) = {verification['rank_base']}")
        print(f"  rank([LA;L;CA;C]) = {verification['rank_extended']}")
        print(f"  (5a) = {verification['condition_5a']}")
        print(f"  pencil normal rank = {verification['pencil_normal_rank']}")
        print(f"  nonzero Smith factors = {verification['smith_nonzero_invariant_factors']}")
        print(f"  (5b) for every finite complex lambda = {verification['condition_5b_all_finite_complex_lambda']}")

    if args.output is not None:
        args.output.write_text(json.dumps(result, indent=2, ensure_ascii=False), encoding="utf-8")
        print(f"Wrote result JSON: {args.output}")

    if q is not None and not result["dec"]:
        return 1
    if result.get("witness") is None and result["q_min"] is None:
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
