import pytest
from sympy import Matrix

import functional_observer as fo


A3 = [[0, 1, 0], [0, 0, 1], [0, 0, -1]]
C3 = [[1, 0, 0]]
L03 = [[0, 0, 1]]


def test_verify_good_witness():
    res = fo.find(A3, C3, L03)
    report = fo.verify(A3, C3, res.L, L0=L03)
    assert report.valid
    assert report.algebraic and report.spectral
    assert report.details["prescribed_rows_preserved"]


def test_verify_rejects_wrong_fixed_rows():
    res = fo.find(A3, C3, L03)
    bad = Matrix(res.L)
    bad[0, 0] += 1
    report = fo.verify(A3, C3, bad, L0=L03)
    assert not report.valid
    assert not report.details["prescribed_rows_preserved"]


def test_verify_output_independent_constraint():
    res = fo.find(A3, C3, L03, model="output-independent")
    assert res.verification.valid
    # Dropping to a dependent row must violate the model constraint.
    bad = Matrix([[1, 0, 0]])
    report = fo.verify(A3, C3, bad, model="output-independent")
    assert not report.valid
    assert not report.details["model_constraint"]


def test_verify_is_independent_of_solver():
    """A hand-built L that satisfies (5a)(5b) but was never produced by find()."""
    L = Matrix([[0, 0, 1], [0, 1, 0]])
    report = fo.verify(A3, C3, L, L0=L03)
    assert report.algebraic and report.spectral and report.valid


def test_verify_enforces_q_at_most_n():
    # n = 1, q = 2 is outside the original row-slot range.
    L = Matrix([[1], [0]])
    with pytest.raises(fo.InvalidInputError):
        fo.verify([[0]], [[1]], L, L0=[[1]], q=2)


def test_verify_rejects_non_square_A():
    with pytest.raises(fo.InvalidInputError):
        fo.verify([[1, 2]], [[1]], [[1]])


def test_verify_q_bool_rejected():
    with pytest.raises(fo.InvalidInputError):
        fo.verify(A3, C3, [[0, 0, 1]], q=True)
