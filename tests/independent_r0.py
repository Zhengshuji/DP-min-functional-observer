"""q = r0 的完备独立判定。

当 q = r0 时没有自由行，L 必须等于 L0，可行性只是一个固定矩阵的检查。
因此这个子情形可以做到**完备**：直接检查 (5a) 与全部有限复 λ 的 (5b)。

本模块不导入 functional_observer，自行构造矩阵并用 SymPy 的 Smith 形判定，
用来给 DEC 在 q = r0 处提供一条真正独立的对照路径。
"""

from __future__ import annotations

from sympy import Matrix, Poly, QQ, symbols
from sympy.matrices.normalforms import smith_normal_form

lam = symbols("lam")


def decide_r0(A, C, L0) -> bool:
    """返回 L = L0 是否满足原始 (5a)(5b)。"""
    A = Matrix(A)
    C = Matrix(C)
    L0 = Matrix(L0) if len(L0) else Matrix.zeros(0, A.cols)
    CA = C * A
    LA = L0 * A

    base = L0.col_join(CA).col_join(C)
    extended = LA.col_join(L0).col_join(CA).col_join(C)
    if base.rank() != extended.rank():
        return False

    pencil = (lam * L0 - LA).col_join(CA).col_join(C)
    smith = smith_normal_form(pencil, domain=QQ.poly_ring(lam))
    diagonal = [Poly(smith[i, i], lam, domain=QQ) for i in range(min(smith.shape))]
    nonzero = [f for f in diagonal if not f.is_zero]
    return len(nonzero) == base.rank() and all(f.degree() == 0 for f in nonzero)
