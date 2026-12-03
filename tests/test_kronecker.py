import json
from pathlib import Path

import pytest

import functional_observer as fo
from functional_observer.core import matrix_from_data

DATA = Path(__file__).parent / "data"


def load(name):
    return json.loads((DATA / name).read_text(encoding="utf-8"))


def test_fernando_2026b_spectrum():
    d = load("fernando_2026b.json")
    opt = fo.optimize(d["A"], d["C"], d["L0"])
    assert opt.q_min == 4
    assert opt.feasible_orders == (4, 5, 6, 7, 8)


def test_fernando_2026b_dec():
    d = load("fernando_2026b.json")
    assert not fo.decide(d["A"], d["C"], d["L0"], 3).feasible
    assert fo.decide(d["A"], d["C"], d["L0"], 4).feasible


def test_fernando_2026b_find_is_verified():
    d = load("fernando_2026b.json")
    res = fo.find(d["A"], d["C"], d["L0"])
    assert res.q_min == 4 and res.q == 4
    assert res.L.rows == 4
    assert res.verification.valid
    assert res.verification.algebraic and res.verification.spectral


def test_acceptance_3dim_output_independent():
    d = load("acceptance_3dim.json")
    res = fo.find(d["A"], d["C"], d["L0"], model="output-independent")
    assert res.q_min == 2
    assert res.q == 2
    assert res.verification.valid
