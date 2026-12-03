import json
from pathlib import Path

import pytest
from sympy import Matrix

import functional_observer as fo
from functional_observer.core import rank

DATA = Path(__file__).parent / "data"
MODELS = ("row-slots", "row-full-rank", "output-independent")


def load(name):
    return json.loads((DATA / name).read_text(encoding="utf-8"))


def test_fernando_2026a_invariants():
    d = load("fernando_2026a.json")
    A, C, L0 = Matrix(d["A"]), Matrix(d["C"]), Matrix(d["L0"])
    obs = Matrix.vstack(*[C * A ** k for k in range(A.rows)])
    assert obs.rank() == d["invariants"]["observability_rank"] == 7
    assert rank(C) == d["invariants"]["rank_C"] == 2
    assert rank(C.col_join(L0)) == d["invariants"]["rank_CL0"] == 4
    assert fo.lower_bound(d["A"], d["C"], d["L0"]).lower_bound == d["invariants"]["lower_bound"] == 3


@pytest.mark.parametrize("model", MODELS)
def test_fernando_2026a_consistency(model):
    d = load("fernando_2026a.json")
    A, C, L0 = d["A"], d["C"], d["L0"]
    opt = fo.optimize(A, C, L0, model=model)
    assert opt.feasible_orders
    assert list(opt.feasible_orders) == sorted(opt.feasible_orders)
    upper = 8 - 2 if model == "output-independent" else 8
    for q in range(2, upper + 1):
        dec = fo.decide(A, C, L0, q, model=model)
        assert dec.feasible == (q in opt.feasible_orders)
        if not dec.feasible:
            continue
        res = fo.find(A, C, L0, q=q, model=model)
        assert res.L is not None and res.L.rows == q
        assert res.L[:2, :] == Matrix(L0)
        assert res.verification.valid


def test_fernando_2026b_output_independent():
    d = load("fernando_2026b.json")
    opt = fo.optimize(d["A"], d["C"], d["L0"], model="output-independent")
    assert opt.q_min == 4
    assert all(q <= 8 - 2 for q in opt.feasible_orders)
    res = fo.find(d["A"], d["C"], d["L0"], q=4, model="output-independent")
    assert res.verification.valid
