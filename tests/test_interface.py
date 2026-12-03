import pytest

import functional_observer as fo
from functional_observer.kronecker import solver


A3 = [[0, 1, 0], [0, 0, 1], [0, 0, -1]]
C3 = [[1, 0, 0]]
L03 = [[0, 0, 1]]


def test_dec_and_opt_do_not_recover_witness(monkeypatch):
    """即使禁用见证恢复，DEC/OPT 也必须能完成。"""
    def boom(*args, **kwargs):
        raise AssertionError("DEC/OPT 不应调用见证恢复")

    monkeypatch.setattr(solver, "recover_witness", boom)
    assert fo.decide(A3, C3, L03, 2).feasible
    assert fo.optimize(A3, C3, L03).q_min == 2
    with pytest.raises(AssertionError):
        fo.find(A3, C3, L03)


def test_unobservable_fixed_rows_are_infeasible():
    # row(L0) 不在可观测空间内：必要条件失败。
    A, C, L0 = [[0, 0], [0, 0]], [[1, 0]], [[0, 1]]
    assert fo.optimize(A, C, L0).q_min is None
    assert not fo.decide(A, C, L0, 1).feasible
    assert fo.find(A, C, L0).L is None


def test_invalid_q_above_n():
    with pytest.raises(fo.InvalidInputError):
        fo.decide(A3, C3, L03, 4)


def test_decide_rejects_none():
    with pytest.raises(fo.InvalidInputError):
        fo.decide(A3, C3, L03, None)


def test_dependent_fixed_rows_are_infeasible_in_full_rank_model():
    # 行满秩模型下，相关的规定行不可能补成 q 行独立行：答案是 False，而不是输入错误。
    A, C, L0 = [[0, 0], [0, 0]], [[1, 0]], [[0, 1], [0, 1]]
    assert fo.optimize(A, C, L0, model="row-full-rank").q_min is None
    assert not fo.decide(A, C, L0, 2, model="row-full-rank").feasible
    assert fo.find(A, C, L0, model="row-full-rank").L is None


def test_output_dependent_fixed_rows_are_infeasible():
    # rank[C;L0] < p + r0 时，输出独立模型不可能成立。
    A, C, L0 = [[0, 0], [1, 0]], [[1, 0]], [[1, 0], [0, 0]]
    assert fo.optimize(A, C, L0, model="output-independent").q_min is None
