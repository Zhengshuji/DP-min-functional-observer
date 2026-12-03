import pytest

import functional_observer as fo
from functional_observer.kronecker import solver


A3 = [[0, 1, 0], [0, 0, 1], [0, 0, -1]]
C3 = [[1, 0, 0]]
L03 = [[0, 0, 1]]


def test_dec_and_opt_do_not_recover_witness(monkeypatch):
    """DEC/OPT must work even when witness recovery is disabled."""
    def boom(*args, **kwargs):
        raise AssertionError("witness recovery must not be called by DEC/OPT")

    monkeypatch.setattr(solver, "recover_witness", boom)
    assert fo.decide(A3, C3, L03, 2).feasible
    assert fo.optimize(A3, C3, L03).q_min == 2
    with pytest.raises(AssertionError):
        fo.find(A3, C3, L03)


def test_unobservable_fixed_rows_are_infeasible():
    # row(L0) is not contained in the observable space: a necessary condition fails.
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
