from __future__ import annotations

from sympy import Matrix, zeros

from ..core import columns, rank


def observability_staircase(A: Matrix, C: Matrix):
    """返回 O=span{C,CA,...} 的有理行基与秩增量。"""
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
    """原始行对铅笔的右最小指数；不含 I_0 块。"""
    lengths = []
    padded = (*increments[1:], 0)
    for j, (current, following) in enumerate(zip(increments, padded), start=1):
        if j >= 3:
            lengths.extend([j - 2] * (current - following))
    return tuple(lengths)


# ---------------------------------------------------------------------------
# 多项式核链：恢复有理 Kronecker 块坐标
# ---------------------------------------------------------------------------


def coefficient_system(H: Matrix, G: Matrix, degree: int) -> Matrix:
    """由 H、G 与次数 d 构造系数方程组（核链提取用）。"""
    rows, cols = H.shape
    equations = zeros(rows * (degree + 2), cols * (degree + 1))
    for j in range(degree + 1):
        start = j * cols
        equations[j * rows:(j + 1) * rows, start:start + cols] = -G
        equations[(j + 1) * rows:(j + 2) * rows, start:start + cols] = H
    return equations


def filtered_coefficient_chains(H: Matrix, G: Matrix, max_degree: int):
    """从截断多项式核中提取全部最小指数链。"""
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
# 精确一元多项式与全频秩工具
# ---------------------------------------------------------------------------
