from __future__ import annotations

import sympy as sp
from sympy import Matrix, Poly, QQ, zeros

from ..core import columns, rank
from .selection import (full_column_rank_everywhere, generic_specialization,
    independent_representatives, minor_degree_bound, polynomial_pivots, quotient_rank,
    rank_at_roots, rank_strata, reference_minor, representatives_at_roots)

t = sp.symbols("t")


class Sections:
    def __init__(self, lengths, pinned_coordinates: Matrix):
        """由右块长度与规定行坐标构造允许截面空间。"""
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
        """把截面参数在次数 e 处取值；reversed_chart 使用 ∞ 处的反向坐标。"""
        terms = self.spaces[e][0]
        result = zeros(self.size, len(vectors))
        for j, vector in enumerate(vectors):
            for (block, power), coefficient in zip(terms, vector):
                exponent = self.lengths[block] - e - power if reversed_chart else power
                result[block, j] += coefficient * t**exponent
        return result

    def profile(self, e):
        """返回 (g, c, D)：截面秩、有限/∞ 联合秩、行列式次数（03.02.03）。"""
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
        """按分裂度做动态规划分层，返回 layers 与各次数的 profile。"""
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
        """把 DP 终端回溯为“源维数 → 分裂型”的字典（03.02.03）。"""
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
        """固定分裂型的紧列选择；对应 03.02.01 的充要判据。"""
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
        """判断给定分裂型是否存在处处独立的列。"""
        return self.fixed_type_tight_columns(degrees, spaces) is not None

    def choose_columns(self, degrees):
        """在可行分裂型上选列，并做有界超平面限缩。"""
        spaces = [list(self.spaces[e][1]) for e in degrees]
        tight = self.fixed_type_tight_columns(degrees, spaces)
        if tight is None:
            raise ArithmeticError("DP 接受了被固定型检验拒绝的分裂型")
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
                    raise ArithmeticError("有界线限制丢失了全部可行选择")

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
                raise ArithmeticError("恢复出的列在 P^1 上不独立")
        return chosen

    def source_annihilator(self, degrees, chosen):
        """由选中列恢复压缩行空间的湮灭子。"""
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
        """FIND 的压缩见证：选列 + 湮灭子（不提升回原始行）。"""
        return self.source_annihilator(degrees, self.choose_columns(degrees))


# ---------------------------------------------------------------------------
# 把压缩行对子空间提升回原始观测器行
# ---------------------------------------------------------------------------
