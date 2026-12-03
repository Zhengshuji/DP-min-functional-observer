"""小规模独立网格搜索。

用途：在很小的实例上，独立于 Kronecker DP 的搜索过程，直接枚举候选 L 的有理条目
并检查原始 (5a)(5b)。注意它复用仓库的 core（矩阵/秩）与 verification（Smith 验证），
因此只独立于 DP，不独立于这些基础组件。它可以发现 DP 的“假阴性”（漏掉某个可行的阶），但**不是完备判定**：
只搜索有限网格，找不到可行阶不能证明不可行。因此它只作为测试辅助，不进入公开 API。
"""

from __future__ import annotations

from itertools import product

from sympy import Matrix

from functional_observer.core import as_matrix, rank
from functional_observer.verification import verify

DEFAULT_VALUES = (-1, 0, 1)


def grid_min_order(A, C, L0, qmax: int, values=DEFAULT_VALUES):
    """返回网格内找到的最小可行阶与见证；找不到返回 None。

    只检查 row-slots 模型（L 恰有 q 行，允许相关/补零）。
    """
    A = as_matrix(A, "A")
    n = A.rows
    C = as_matrix(C, "C", n)
    L0 = as_matrix(L0, "L0", n)
    r0 = L0.rows
    CA = C * A

    for q in range(r0, qmax + 1):
        free = q - r0
        for entries in product(values, repeat=free * n):
            L = L0.col_join(Matrix(free, n, list(entries))) if free else L0
            base = L.col_join(CA).col_join(C)
            extended = (L * A).col_join(L).col_join(CA).col_join(C)
            if rank(extended) != rank(base):
                continue
            report = verify(A, C, L, model="row-slots", L0=L0, q=q)
            if report.valid:
                return q, L
    return None
