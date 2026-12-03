"""精确有理输入与基础线性代数。"""

from __future__ import annotations

import math
from fractions import Fraction
from typing import Iterable, Optional

import sympy as sp
from sympy import Matrix, Poly, QQ, zeros

from .errors import InvalidInputError

t = sp.symbols("t")
lam = sp.symbols("lam")

MODELS = ("row-slots", "row-full-rank", "output-independent")


def as_rational(value):
    """把标量转成精确有理数；拒绝非有限或非有理的数据。"""
    if isinstance(value, bool):
        raise InvalidInputError("布尔值不能作为矩阵元素")
    if isinstance(value, (int, Fraction, sp.Integer, sp.Rational)):
        return sp.Rational(value)
    if isinstance(value, float):
        if math.isnan(value) or math.isinf(value):
            raise InvalidInputError(f"非有限元素 {value!r}")
        return sp.Rational(str(value))
    if isinstance(value, str):
        try:
            result = sp.Rational(value.strip())
        except Exception as exc:  # noqa: BLE001 - normalize all parse errors
            raise InvalidInputError(f"无法把 {value!r} 解析为有理数") from exc
        return result
    if isinstance(value, sp.Float):
        if value.is_finite is False:
            raise InvalidInputError(f"非有限元素 {value!r}")
        return sp.Rational(str(value))
    raise InvalidInputError(
        f"元素 {value!r} 不是精确有理数（符号、无理数、复数一律拒绝）"
    )


def as_matrix(data, name: str, ncols: Optional[int] = None) -> Matrix:
    """统一的矩阵输入：行列表或 MatrixBase，元素必须是精确标量。"""
    if isinstance(data, sp.MatrixBase):
        matrix = sp.Matrix(data)
    elif isinstance(data, (list, tuple)):
        if len(data) == 0:
            if ncols is None:
                raise InvalidInputError(f"空矩阵 {name} 无法推断列数")
            return zeros(0, ncols)
        if any(not isinstance(row, (list, tuple)) for row in data):
            raise InvalidInputError(f"{name} 必须是行列表")
        width = len(data[0])
        if any(len(row) != width for row in data):
            raise InvalidInputError(f"{name} 各行长度不一致")
        matrix = Matrix([[as_rational(x) for x in row] for row in data])
    else:
        raise InvalidInputError(f"{name} must be a matrix or a list of row lists")

    converted = matrix.applyfunc(as_rational)
    if ncols is not None and converted.cols != ncols:
        raise InvalidInputError(f"{name} 必须有 {ncols} 列，实际 {converted.cols} 列")
    return converted


def matrix_from_data(data, name: str, ncols: Optional[int] = None) -> Matrix:
    """兼容旧接口的别名，等价于 :func:`as_matrix`。"""
    return as_matrix(data, name, ncols)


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
        raise InvalidInputError(f"A 必须是方阵，实际 {A.rows}x{A.cols}")
    n = A.rows
    if C.cols != n or L0.cols != n:
        raise InvalidInputError("A、C、L0 的状态维数必须一致")
    if L0.rows > n:
        raise InvalidInputError(f"L0 有 {L0.rows} 行，超过 n={n}")
    return n


def validate_model(model: str) -> str:
    if model not in MODELS:
        raise InvalidInputError(f"未知模型 {model!r}；可选值为 {MODELS}")
    return model


def observability_matrix(A: Matrix, C: Matrix) -> Matrix:
    """依次堆叠 C, CA, ...，秩不再增长时停止（用递推乘法而非矩阵幂）。"""
    n = A.rows
    current = C
    block = C
    best = rank(C)
    for _ in range(n):
        block = block * A
        nxt = current.col_join(block)
        r = rank(nxt)
        current = nxt
        if r == best:
            break
        best = r
    return current


def compress(A: Matrix, C: Matrix, L0: Matrix):
    """压缩数据：N、H = L0 N、H_A = L0 A N，以及行对 M = [N | A N]。"""
    n = A.rows
    constraints = C.col_join(C * A)
    N = columns(n, constraints.nullspace())
    H = L0 * N
    HA = L0 * A * N
    return {"N": N, "H": H, "HA": HA, "M": N.row_join(A * N),
            "W0": H.row_join(HA)}
