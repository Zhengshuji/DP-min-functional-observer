from __future__ import annotations

from collections import deque
from math import factorial, lcm

import sympy as sp
from sympy import Matrix, Poly, QQ, zeros

from ..core import qpoly, rank

t = sp.symbols("t")


def generic_specialization(M: Matrix) -> Matrix:
    """整数特化，保持所有子式的零/非零状态（避免符号消元）。"""
    """整点特化：保持每个子式的零/非零状态不变。"""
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
    """多项式矩阵的通用主元列（在特化点取 rref）。"""
    return generic_specialization(M).rref()[1]


def rank_strata(M: Matrix, squarefree: Poly):
    """按无平方多项式的根做精确秩分层（gcd 分裂）。"""
    """用精确矩阵秩划分无平方多项式的根（gcd 分裂）。"""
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
    """在 squarefree 的每个根处取最小秩；无分层时返回一般秩。"""
    strata = rank_strata(M, squarefree)
    if strata:
        return min(r for _, r in strata)
    return rank(M)


def independent_representatives(labels, independent):
    """划分拟阵的独立代表（最短增广路）；返回下标元组或 None。"""
    """用最短增广路做拟阵交（线性/划分型）。"""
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
# 多项式行列式、商环秩与 Plücker 缺陷
# ---------------------------------------------------------------------------


def interpolate_integer_nodes(values):
    """整数点插值成有理多项式（Newton 形式）。"""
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
    """子式次数的保守上界（用于 ∞ 处截断）。"""
    row_degrees = [
        max([qpoly(entry).degree() for entry in row if entry != 0] or [0])
        for row in M.tolist()
    ]
    return sum(sorted(row_degrees, reverse=True)[:M.cols])


def interpolated_determinant(M: Matrix) -> Poly:
    """对多项式矩阵的行列式做精确插值。"""
    bound = minor_degree_bound(M)
    return interpolate_integer_nodes([M.subs(t, j).det() for j in range(bound + 1)])


def reference_minor(frame: Matrix) -> Poly:
    """取参考子式并首一化。"""
    row_indices = list(polynomial_pivots(frame.T))
    if len(row_indices) != frame.cols:
        raise ArithmeticError("找不到非零的满列子式")
    return interpolated_determinant(frame[row_indices, :])


def quotient_rank(M: Matrix, modulus: Poly) -> int:
    """商环 Q[t]/(modulus) 上的秩（Schur 消元）。"""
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
    """在每个根处检查独立代表；失败时抛 SplitRoots。"""
    """在每个根处用 gcd 分裂检查划分拟阵的独立代表。"""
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
    """在 P^1 上（有限图卡 + ∞）逐点检查满列秩。"""
    if finite.cols == 0:
        return True
    if infinity.rank() != finite.cols:
        return False
    minor = reference_minor(finite)
    return minor.degree() == 0 or rank_at_roots(finite, minor.sqf_part()) == finite.cols


# ---------------------------------------------------------------------------
# 允许截面空间与分裂度动态规划
# ---------------------------------------------------------------------------
