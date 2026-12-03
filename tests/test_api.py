import pytest
from sympy import Matrix, Rational

import functional_observer as fo


A3 = [[0, 1, 0], [0, 0, 1], [0, 0, -1]]
C3 = [[1, 0, 0]]
L03 = [[0, 0, 1]]


def test_result_types():
    opt = fo.optimize(A3, C3, L03)
    assert isinstance(opt, fo.OptimizationResult)
    dec = fo.decide(A3, C3, L03, opt.q_min)
    assert isinstance(dec, fo.DecisionResult) and dec.feasible
    res = fo.find(A3, C3, L03)
    assert isinstance(res, fo.WitnessResult)
    assert isinstance(res.verification, fo.VerificationResult)


def test_three_models_agree_on_toy_system():
    for model in ("row-slots", "row-full-rank", "output-independent"):
        res = fo.find(A3, C3, L03, model=model)
        assert res.q_min == 2
        assert res.verification.valid


def test_models_have_different_spectra():
    slots = fo.optimize(A3, C3, L03, model="row-slots")
    oi = fo.optimize(A3, C3, L03, model="output-independent")
    assert slots.feasible_orders == (2, 3)
    assert oi.feasible_orders == (2,)


def test_find_at_larger_order_pads_rows():
    res = fo.find(A3, C3, L03, q=3, model="row-slots")
    assert res.q == 3
    assert res.verification.valid
    assert res.R.rows == 2  # one fixed row + two free rows


def test_find_infeasible_returns_no_witness():
    res = fo.find(A3, C3, L03, q=1, model="row-slots")
    assert res.L is None and res.q is None
    assert res.q_min == 2


def test_lower_bound():
    bound = fo.lower_bound(A3, C3, L03)
    assert isinstance(bound, fo.BoundResult)
    assert bound.lower_bound <= 2


def test_invalid_q():
    with pytest.raises(fo.InvalidInputError):
        fo.decide(A3, C3, L03, q=0)


def test_unsupported_input_is_not_infeasible():
    # L0's row is not in the observable space row[C; CA].
    with pytest.raises(fo.UnsupportedInputError):
        fo.optimize([[0, 0], [0, 0]], [[1, 0]], [[0, 1]])


def test_verify_rejects_tampered_witness():
    # Same number of rows as a valid witness, but the second row breaks (5b).
    bad = Matrix([[0, 0, 1], [1, 0, 0]])
    report = fo.verify(A3, C3, bad, L0=L03)
    assert not report.valid
    assert report.algebraic and not report.spectral
