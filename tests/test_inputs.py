import json
import pathlib

import pytest
from sympy import Float, ImmutableMatrix, Matrix, Rational

import functional_observer as fo
from functional_observer.core import as_matrix, as_rational


def test_float_and_immutable_inputs_are_exact():
    M = fo.core.as_matrix(ImmutableMatrix([[0.1, 1], [0, Rational(3, 10)]]), "A")
    assert M[0, 0] == Rational(1, 10)
    assert M[1, 1] == Rational(3, 10)
    assert as_rational(Float("0.25")) == Rational(1, 4)
    with pytest.raises(fo.InvalidInputError):
        as_rational(float("nan"))
    with pytest.raises(fo.InvalidInputError):
        as_matrix([[Float("nan")]], "A", 1)


def test_symbolic_entries_rejected():
    from sympy import symbols

    x = symbols("x")
    with pytest.raises(fo.InvalidInputError):
        as_matrix([[x]], "A", 1)


def test_verify_rejects_unknown_model():
    A3 = [[0, 1, 0], [0, 0, 1], [0, 0, -1]]
    C3 = [[1, 0, 0]]
    with pytest.raises(fo.InvalidInputError):
        fo.verify(A3, C3, [[0, 0, 1]], model="output-independant")


def test_decide_rejects_bool_and_float_q():
    A3 = [[0, 1, 0], [0, 0, 1], [0, 0, -1]]
    C3 = [[1, 0, 0]]
    L03 = [[0, 0, 1]]
    for bad in (True, 2.0):
        with pytest.raises(fo.InvalidInputError):
            fo.decide(A3, C3, L03, bad)


def test_two_level_infrastructure():
    d = json.loads((pathlib.Path(__file__).parent / "data" / "fernando_2026b.json").read_text(encoding="utf-8"))
    assert fo.optimize(d["A"], d["C"], d["L0"]).q_min == 4


def test_verify_expected_order():
    A3 = [[0, 1, 0], [0, 0, 1], [0, 0, -1]]
    C3 = [[1, 0, 0]]
    L = [[0, 0, 1], [0, 1, 1]]
    assert fo.verify(A3, C3, L, q=2).valid
    bad = fo.verify(A3, C3, L, q=3)
    assert not bad.valid and "expected q" in bad.details.get("error", "")
