"""独立小规模网格 oracle 的一致性测试。

oracle 不完备：只检查 {-1,0,1} 网格。它能抓到 DP 漏掉的可行阶（假阴性），
但“网格内找不到”不等于不可行。
"""

import pytest

import functional_observer as fo
from independent_oracle import grid_min_order

CASES = [
    # (名称, A, C, L0, qmax)
    ("observable_2", [[0, 1], [0, 0]], [[1, 0]], [[0, 1]], 2),
    ("unobservable_2", [[0, 0], [0, 0]], [[1, 0]], [[0, 1]], 2),
    ("acceptance_3", [[0, 1, 0], [0, 0, 1], [0, 0, -1]], [[1, 0, 0]], [[0, 0, 1]], 2),
]


@pytest.mark.parametrize("name,A,C,L0,qmax", CASES, ids=[c[0] for c in CASES])
def test_grid_oracle_never_finds_order_below_dp(name, A, C, L0, qmax):
    opt = fo.optimize(A, C, L0)
    found = grid_min_order(A, C, L0, qmax)
    if found is not None:
        q, L = found
        assert opt.q_min is not None and opt.q_min <= q
        assert fo.verify(A, C, L, L0=L0, q=q).valid


def test_grid_oracle_finds_known_minimum():
    q, L = grid_min_order([[0, 1], [0, 0]], [[1, 0]], [[0, 1]], 2)
    assert q == 1
    assert fo.verify([[0, 1], [0, 0]], [[1, 0]], L, L0=[[0, 1]], q=1).valid


def test_grid_oracle_agrees_with_unobservable_necessity():
    # row(L0) 不在可观测空间，网格里也不应出现可行 L。
    assert grid_min_order([[0, 0], [0, 0]], [[1, 0]], [[0, 1]], 2) is None
